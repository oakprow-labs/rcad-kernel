"""Tests of release.py and of the order and rights of the jobs in release.yml."""

import contextlib
import copy
import http.client
import io
import json
import os
import pathlib
import subprocess
import sys
import tempfile
import unittest
import urllib.error
from unittest import mock

import yaml

sys.dont_write_bytecode = True
import first_publish as fp  # noqa: E402
import release  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
RELEASE, CI = (yaml.safe_load((HERE.parent / name).read_text()) for name in ("release.yml", "ci.yml"))
JOBS = RELEASE["jobs"]
ON = RELEASE[True]  # YAML 1.1 reads the key `on` as true.

ENVIRONMENT = {
    "name": "crates-io",
    "can_admins_bypass": False,
    "protection_rules": [
        {"type": "branch_policy"},
        {"type": "required_reviewers", "reviewers": [{"type": "User", "reviewer": {"login": "gpullela"}}]},
    ],
    "deployment_branch_policy": {"protected_branches": False, "custom_branch_policies": True},
}
POLICIES = {"total_count": 1, "branch_policies": [{"name": "v*", "type": "tag"}]}
OURS = {"users": [{"kind": "user", "login": "gpullela"}]}


def package(name, needs=(), version="1.2.0", publish=None):
    dependencies = [
        {"name": need, "kind": None, "req": "^1.2.0", "source": None, "path": f"/w/{need}"} for need in needs
    ]
    return {"id": f"id-{name}", "name": name, "version": version, "publish": publish, "dependencies": dependencies}


def metadata(*packages):
    return {"workspace_members": [p["id"] for p in packages], "packages": list(packages)}


# `top` needs `middle`, which needs `base`; the names sort the other way round.
CHAIN = metadata(package("a-top", ["b-middle"]), package("b-middle", ["c-base"]), package("c-base"))


class CratesIo:
    """crates.io with canned answers: a JSON value, a status or an exception for each path."""

    def __init__(self, answers):
        self.answers, self.asked = answers, []

    def open(self, request, timeout):
        assert request.get_method() == "GET" and timeout <= 60
        self.agent = request.get_header("User-agent")
        path = request.full_url.removeprefix("https://crates.io/api/v1/crates/")
        self.asked.append(path)
        answer = self.answers.get(path, 404)
        if isinstance(answer, Exception):
            raise answer
        if isinstance(answer, int) and answer >= 300:
            raise urllib.error.HTTPError(request.full_url, answer, "x", {}, None)
        body = answer if isinstance(answer, bytes) else json.dumps(answer).encode()
        response = io.BytesIO(body)
        response.status = answer if isinstance(answer, int) else 200
        return response


def there(*names, version=None):
    """The answers for crates of ours, with `version` published if one is given."""
    answers = {}
    for name in names:
        answers[name] = {"crate": {"name": name}}
        answers[f"{name}/owners"] = OURS
        if version:
            answers[f"{name}/{version}"] = {"version": {"num": version}}
    return answers


class Quiet(unittest.TestCase):
    def setUp(self):
        self.pauses = []
        patch = mock.patch("time.sleep", self.pauses.append)
        patch.start()
        self.addCleanup(patch.stop)
        self.output = io.StringIO()
        redirect = contextlib.redirect_stdout(self.output)
        redirect.__enter__()
        self.addCleanup(redirect.__exit__, None, None, None)


class Crates(unittest.TestCase):
    def test_each_crate_comes_after_the_ones_it_needs(self):
        self.assertEqual(release.crates(CHAIN), ("1.2.0", ["c-base", "b-middle", "a-top"]))

    def test_a_dev_dependency_with_a_version_counts_and_one_by_path_only_does_not(self):
        base = package("base", ["user"])
        base["dependencies"][0]["kind"] = "dev"
        self.assertEqual(release.crates(metadata(base, package("user")))[1], ["user", "base"])
        base["dependencies"][0]["req"] = "*"
        self.assertEqual(release.crates(metadata(base, package("user", ["base"])))[1], ["base", "user"])
        base["dependencies"][0]["kind"] = None
        self.assertEqual(release.crates(metadata(base, package("user")))[1], ["user", "base"])

    def test_only_members_that_crates_io_may_have_are_released(self):
        found = metadata(
            package("open"), package("named", publish=["crates-io"]),
            package("closed", publish=[]), package("elsewhere", publish=["other"]),
        )
        found["packages"].append(package("outside"))
        self.assertEqual(release.crates(found)[1], ["named", "open"])

    def test_what_cannot_be_released_is_refused(self):
        cases = {
            "nothing to publish": metadata(package("closed", publish=[])),
            "two versions": metadata(package("a"), package("b", version="1.2.1")),
            "a circle": metadata(package("a", ["b"]), package("b", ["a"])),
            "a bad name": metadata(package("a b")),
            "a bad version": metadata(package("a", version="1.2.0/../x")),
        }
        for name, found in cases.items():
            with self.subTest(name), self.assertRaises(fp.Refused):
                release.crates(found)

    def test_the_workspace_gives_the_order_written_in_the_release_steps(self):
        root = HERE.parents[2]
        found = subprocess.run(
            ["cargo", "metadata", "--no-deps", "--format-version", "1"],
            cwd=root, check=True, capture_output=True, text=True,
        )
        _, order = release.crates(json.loads(found.stdout))
        text = (root / "docs" / "RELEASING.md").read_text()
        listed = [line.split("`")[1] for line in text.splitlines() if line[:1].isdigit() and ". `rcad-" in line]
        self.assertEqual(sorted(order), sorted(listed))
        needs = {
            p["name"]: {d["name"] for d in p["dependencies"] if d["req"] != "*"}
            for p in json.loads(found.stdout)["packages"]
        }
        for names in (order, listed):
            for place, name in enumerate(names):
                with self.subTest(name):
                    self.assertEqual(needs[name] & set(names[place:]), set())


class Tag(unittest.TestCase):
    def test_the_tag_is_v_and_the_version(self):
        release.check_tag("v1.2.0", CHAIN)
        release.check_tag("v1.2.0-alpha.1", metadata(package("a", version="1.2.0-alpha.1")))

    def test_any_other_tag_is_refused(self):
        for tag in ("1.2.0", "v1.2", "v1.2.1", "v1.2.0-rc.1", "V1.2.0", "v1.2.0\n", "vv1.2.0", ""):
            with self.subTest(tag=tag), self.assertRaises(fp.Refused):
                release.check_tag(tag, CHAIN)


class Environment(unittest.TestCase):
    def refused(self, change_environment=None, change_policies=None):
        environment, policies = copy.deepcopy(ENVIRONMENT), copy.deepcopy(POLICIES)
        if change_environment:
            change_environment(environment)
        if change_policies:
            change_policies(policies)
        with self.assertRaises(fp.Refused):
            release.check_environment(environment, policies)

    def test_owner_reviewed_and_version_tags_only_passes(self):
        release.check_environment(ENVIRONMENT, POLICIES)

    def test_no_rules_or_no_answer_is_refused(self):
        for environment in ({}, {"protection_rules": [], "deployment_branch_policy": None}, {"message": "Not Found"}):
            with self.subTest(environment=environment), self.assertRaises(fp.Refused):
                release.check_environment(environment, POLICIES)
        with self.assertRaises(fp.Refused):
            release.check_environment(ENVIRONMENT, {})

    def test_reviewers_must_be_the_owner_and_nobody_else(self):
        owner = ENVIRONMENT["protection_rules"][1]["reviewers"]
        other = {"type": "User", "reviewer": {"login": "someone"}}
        team = {"type": "Team", "reviewer": {"slug": "gpullela"}}
        self.refused(lambda e: e["protection_rules"].pop())
        for reviewers in ([], [other], [team], owner + [other]):
            with self.subTest(reviewers=reviewers):
                self.refused(lambda e: e["protection_rules"][1].update(reviewers=reviewers))

    def test_administrators_must_not_pass_the_rules_by(self):
        self.refused(lambda e: e.update(can_admins_bypass=True))
        self.refused(lambda e: e.pop("can_admins_bypass"))

    def test_the_tag_rule_must_be_v_alone(self):
        self.refused(lambda e: e.update(deployment_branch_policy=None))
        self.refused(lambda e: e["deployment_branch_policy"].update(protected_branches=True))
        self.refused(lambda e: e["deployment_branch_policy"].update(custom_branch_policies=False))
        for policies in (
            [],
            [{"name": "main", "type": "branch"}],
            [{"name": "v*", "type": "branch"}],
            [{"name": "*", "type": "tag"}],
            [{"name": "v*"}],
            [{"name": "v*", "type": "tag"}, {"name": "main", "type": "branch"}],
        ):
            with self.subTest(policies=policies):
                self.refused(change_policies=lambda p: p.update(branch_policies=policies, total_count=len(policies)))
        self.refused(change_policies=lambda p: p.update(total_count=2))


class Published(Quiet):
    def ask(self, answers, name="ours", version="1.2.0"):
        self.site = CratesIo(answers)
        return release.is_published(name, version, self.site.open)

    def test_a_version_is_there_or_not_and_a_missing_crate_is_neither(self):
        self.assertIs(self.ask(there("ours")), False)
        self.assertEqual(self.site.asked, ["ours", "ours/owners", "ours/1.2.0"])
        self.assertIn("https://github.com/", self.site.agent)
        self.assertIs(self.ask(there("ours", version="1.2.0")), True)
        self.assertIs(self.ask(there("ours", version="1.1.0")), False)
        self.assertIsNone(self.ask({}))

    def test_a_crate_that_is_not_ours_is_refused(self):
        someone = {"kind": "user", "login": "someone"}
        for users in ([], [someone], [{"kind": "team", "login": "gpullela"}], [{"kind": "user"}]):
            with self.subTest(users=users), self.assertRaises(fp.Refused):
                self.ask({**there("ours"), "ours/owners": {"users": users}})
        both = {"users": [someone, *OURS["users"]]}
        self.assertIs(self.ask({**there("ours"), "ours/owners": both}), False)

    def test_a_crate_whose_name_is_only_alike_is_refused(self):
        with self.assertRaises(fp.Refused):
            self.ask({**there("ours"), "ours": {"crate": {"name": "Ours"}}})

    def test_no_clear_answer_is_never_read_as_not_there(self):
        unclear = (
            204, 301, 302, 403, 410, 429, 500, 503, b"", b"<html>", b"[]", b"{}", b"\xff",
            urllib.error.URLError("no network"), TimeoutError(), ConnectionResetError(),
            http.client.BadStatusLine("x"), http.client.IncompleteRead(b"{"),
        )
        for path in ("ours", "ours/owners", "ours/1.2.0"):
            for answer in unclear:
                with self.subTest(path=path, answer=answer), self.assertRaises(fp.Refused):
                    self.ask({**there("ours", version="1.2.0"), path: answer})
        with self.assertRaises(fp.Refused):
            self.ask({**there("ours"), "ours/owners": 404})
        with self.assertRaises(fp.Refused):
            self.ask({**there("ours"), "ours/1.2.0": {"version": {"num": "1.2.1"}}})

    def test_it_asks_at_most_once_a_second(self):
        self.ask(there("ours"))
        self.assertEqual(len(self.pauses), len(self.site.asked))
        self.assertGreaterEqual(min(self.pauses), 1)


class Plan(Quiet):
    def plan(self, answers):
        self.site = CratesIo(answers)
        return release.plan(CHAIN, self.site.open)

    def test_what_is_not_out_yet_is_published_in_order(self):
        self.assertEqual(self.plan(there("a-top", "b-middle", "c-base")), ["c-base", "b-middle", "a-top"])
        answers = there("a-top", "b-middle") | there("c-base", version="1.2.0")
        self.assertEqual(self.plan(answers), ["b-middle", "a-top"])

    def test_nothing_is_left_when_every_version_is_out(self):
        self.assertEqual(self.plan(there("a-top", "b-middle", "c-base", version="1.2.0")), [])

    def test_missing_crates_stop_the_run_and_are_all_named(self):
        with self.assertRaises(fp.Refused) as caught:
            self.plan(there("c-base"))
        for word in ("a-top", "b-middle", "First publish"):
            self.assertIn(word, str(caught.exception))
        self.assertNotIn("c-base", str(caught.exception))


class Publish(Quiet):
    def publish(self, names, answers, codes=()):
        self.commands, codes = [], list(codes)

        def run(command):
            self.commands.append(command)
            return subprocess.CompletedProcess(command, codes.pop(0) if codes else 0)

        self.site = CratesIo(answers)
        release.publish(names, CHAIN, self.site.open, run)

    def uploads(self, *names):
        return [["cargo", "publish", "-p", name, "--no-verify"] for name in names]

    def test_uploads_the_planned_crates_in_order(self):
        answers = there("a-top", "b-middle", "c-base")
        self.publish(["a-top", "c-base", "b-middle"], answers)
        self.assertEqual(self.commands, self.uploads("c-base", "b-middle", "a-top"))
        self.publish(["b-middle"], answers)
        self.assertEqual(self.commands, self.uploads("b-middle"))

    def test_a_second_run_skips_what_is_out(self):
        answers = there("a-top", "b-middle") | there("c-base", version="1.2.0")
        self.publish(["c-base", "b-middle", "a-top"], answers)
        self.assertEqual(self.commands, self.uploads("b-middle", "a-top"))
        self.publish(["c-base"], answers)
        self.assertEqual(self.commands, [])

    def test_each_crate_is_asked_about_right_before_its_upload(self):
        site = CratesIo(there("a-top", "b-middle", "c-base"))
        asked = []

        def run(command):
            asked.append(site.asked[-1])
            return subprocess.CompletedProcess(command, 0)

        release.publish(["c-base", "b-middle", "a-top"], CHAIN, site.open, run)
        self.assertEqual(asked, ["c-base/1.2.0", "b-middle/1.2.0", "a-top/1.2.0"])

    def test_a_failed_upload_stops_the_rest(self):
        with self.assertRaises(fp.Refused) as caught:
            self.publish(["c-base", "b-middle", "a-top"], there("a-top", "b-middle", "c-base"), [0, 101])
        self.assertEqual(self.commands, self.uploads("c-base", "b-middle"))
        self.assertIn("Re-run failed jobs", str(caught.exception))

    def test_what_was_not_planned_or_is_not_clear_uploads_nothing(self):
        answers = there("a-top", "b-middle", "c-base")
        for names, found in (
            ([], answers),
            (["other"], answers),
            (["c-base", "other"], answers),
            (["--allow-dirty"], answers),
            (["c-base"], {}),
            (["c-base"], {**answers, "c-base/1.2.0": 503}),
        ):
            with self.subTest(names=names), self.assertRaises(fp.Refused):
                self.publish(names, found)
            self.assertEqual(self.commands, [])


class Command(Quiet):
    def run_main(self, arguments, answers, found=CHAIN):
        with tempfile.TemporaryDirectory() as folder:
            files = {name: pathlib.Path(folder, name) for name in ("GITHUB_OUTPUT", "GITHUB_STEP_SUMMARY")}
            env = {name: str(path) for name, path in files.items()}
            opener = mock.Mock(open=CratesIo(answers).open)
            with (
                mock.patch.dict(os.environ, env),
                mock.patch("sys.stdin", io.StringIO(json.dumps(found))),
                mock.patch("urllib.request.build_opener", return_value=opener) as build,
            ):
                code = release.main(arguments)
            if build.called:
                build.assert_called_with(fp.NoRedirect)
            return code, *(path.read_text() if path.exists() else "" for path in files.values())

    def test_the_plan_is_handed_on_and_shown(self):
        code, output, summary = self.run_main(["plan"], there("a-top", "b-middle", "c-base"))
        self.assertEqual((code, output), (0, "crates=c-base b-middle a-top\n"))
        self.assertIn("c-base", summary)

    def test_nothing_left_passes_and_says_so(self):
        code, output, summary = self.run_main(["plan"], there("a-top", "b-middle", "c-base", version="1.2.0"))
        self.assertEqual((code, output), (0, "crates=\n"))
        self.assertIn("Nothing to publish", summary)

    def test_a_refusal_fails_the_step_and_hands_nothing_on(self):
        code, output, _ = self.run_main(["plan"], {})
        self.assertEqual((code, output), (1, ""))
        self.assertIn("::error::", self.output.getvalue())

    def test_a_wrong_tag_or_command_fails(self):
        self.assertEqual(self.run_main(["tag", "v1.2.0"], {})[0], 0)
        for arguments in (["tag", "v9.9.9"], ["tag"], ["publish"], ["unknown"], []):
            with self.subTest(arguments=arguments):
                self.assertEqual(self.run_main(arguments, {})[0], 1)


def steps(job):
    return JOBS[job]["steps"]


def commands(job):
    return "\n".join(step.get("run", "") for step in steps(job))


class ReleaseWorkflow(unittest.TestCase):
    ENVIRONMENT_CHECK = "release.py environment"

    def test_it_starts_on_a_version_tag_or_by_hand_only(self):
        self.assertEqual(ON, {"push": {"tags": ["v*"]}, "workflow_dispatch": None})

    def test_publish_needs_every_check_and_the_dry_run(self):
        self.assertEqual(set(JOBS), {"guard", "plan", "dry-run", "publish"})
        self.assertEqual(JOBS["plan"]["needs"], "guard")
        self.assertEqual(JOBS["dry-run"]["needs"], "plan")
        self.assertEqual(JOBS["publish"]["needs"], ["plan", "dry-run"])
        for name, job in JOBS.items():
            with self.subTest(name):
                # A status function would let a job run after a failed one.
                for function in ("always(", "failure(", "cancelled(", "success("):
                    self.assertNotIn(function, str(job.get("if", "")))
                self.assertNotIn("continue-on-error", job)

    def test_only_a_pushed_tag_with_something_left_reaches_publish(self):
        self.assertEqual(JOBS["plan"]["outputs"], {"crates": "${{ steps.plan.outputs.crates }}"})
        self.assertEqual([step["id"] for step in JOBS["plan"]["steps"] if "id" in step], ["plan"])
        self.assertEqual(JOBS["dry-run"]["if"], "needs.plan.outputs.crates != ''")
        self.assertEqual(
            JOBS["publish"]["if"],
            "github.event_name == 'push' && github.ref_type == 'tag' && needs.plan.outputs.crates != ''",
        )

    def test_the_dry_run_and_the_publish_take_the_same_crates(self):
        planned = "${{ needs.plan.outputs.crates }}"
        [dry] = [s for s in steps("dry-run") if "cargo publish" in s.get("run", "")]
        self.assertEqual(dry["env"], {"CRATES": planned})
        self.assertEqual(steps("publish")[-1]["env"]["CRATES"], planned)

    def test_the_dry_run_names_each_crate_and_uploads_nothing(self):
        [dry] = [s for s in steps("dry-run") if "cargo publish" in s.get("run", "")]
        with tempfile.TemporaryDirectory() as folder:
            fake = pathlib.Path(folder, "cargo")
            fake.write_text('#!/bin/sh\necho "$@"\n')
            fake.chmod(0o755)
            done = subprocess.run(
                ["bash", "-e", "-c", dry["run"]], capture_output=True, text=True, check=True,
                env={"PATH": f"{folder}:{os.environ['PATH']}", "CRATES": "rcad-numeric rcad-fit"},
            )
        self.assertEqual(done.stdout, "publish --dry-run -p rcad-numeric -p rcad-fit\n")

    def test_rights_are_given_job_by_job(self):
        self.assertEqual(RELEASE["permissions"], {})
        self.assertEqual(
            {name: job["permissions"] for name, job in JOBS.items()},
            {
                "guard": {"contents": "read", "actions": "read"},
                "plan": {"contents": "read"},
                "dry-run": {"contents": "read"},
                "publish": {"contents": "read", "actions": "read", "id-token": "write"},
            },
        )

    def test_only_publish_names_the_environment(self):
        self.assertEqual({n: j["environment"] for n, j in JOBS.items() if "environment" in j}, {"publish": "crates-io"})

    def test_the_only_token_is_the_short_lived_one_and_only_the_upload_sees_it(self):
        text = (HERE.parent / "release.yml").read_text()
        self.assertNotIn("secrets.", text)
        self.assertNotIn("secrets[", text)
        *before, auth, upload = steps("publish")
        self.assertTrue(auth["uses"].startswith("rust-lang/crates-io-auth-action@"))
        self.assertEqual(upload["env"]["CARGO_REGISTRY_TOKEN"], f"${{{{ steps.{auth['id']}.outputs.token }}}}")
        self.assertIn("release.py publish", upload["run"])
        self.assertEqual(text.count("crates-io-auth-action@"), 1)
        self.assertEqual(text.count("CARGO_REGISTRY_TOKEN"), 1)
        self.assertNotIn("cargo publish", "\n".join(commands(job) for job in ("guard", "plan", "publish")))

    def test_the_environment_is_checked_before_and_after_the_wait(self):
        for job in ("guard", "publish"):
            [check] = [s for s in steps(job) if self.ENVIRONMENT_CHECK in s.get("run", "")]
            self.assertIn("environments/crates-io\"", check["run"])
            self.assertNotIn("if", check)
            # Only a run by hand, which cannot publish, goes on without it.
            allowed = "${{ github.event_name == 'workflow_dispatch' }}" if job == "guard" else None
            self.assertEqual(check.get("continue-on-error"), allowed)

    def test_no_other_step_may_fail_unseen_or_be_skipped(self):
        for name in JOBS:
            for step in steps(name):
                run = step.get("run", "")
                with self.subTest(job=name, step=step.get("name")):
                    if self.ENVIRONMENT_CHECK not in run:
                        self.assertNotIn("continue-on-error", step)
                    if "if" in step:
                        self.assertEqual(name, "guard")
                        expected = "push" if "release.py tag" in run else "workflow_dispatch"
                        self.assertEqual(step["if"], f"github.event_name == '{expected}'")
        guard = commands("guard")
        for check in ("release.py tag", "refs/heads/main", "--is-ancestor", "branch=main&event=push&status=success"):
            self.assertIn(check, guard)

    def test_the_checks_and_the_plan_run_exactly_these_commands(self):
        # Whole texts: a looser query, a lower bound or `|| true` would let a check pass that must refuse.
        script = "python3 .github/workflows/scripts/release.py"
        crates = f"cargo metadata --no-deps --format-version 1 | {script}"
        environment = f"""\
api="repos/$GITHUB_REPOSITORY/environments/crates-io"
gh api "$api" > "$RUNNER_TEMP/environment.json"
gh api "$api/deployment-branch-policies" > "$RUNNER_TEMP/policies.json"
{script} environment "$RUNNER_TEMP/environment.json" "$RUNNER_TEMP/policies.json"
"""
        ci_passed = """\
commit=$(git rev-parse HEAD)
n=$(gh api "repos/$GITHUB_REPOSITORY/actions/workflows/ci.yml/runs?head_sha=$commit&branch=main&event=push&status=success" --jq '.total_count')
test "$n" -ge 1
"""
        expected = {
            "guard": [
                "python3 -B -m unittest test_release",
                f'{crates} tag "$GITHUB_REF_NAME"',
                'test "$GITHUB_REF" = refs/heads/main',
                "git merge-base --is-ancestor HEAD origin/main",
                ci_passed,
                environment,
            ],
            "plan": [f"{crates} plan"],
            "publish": [environment, f"{crates} publish $CRATES"],
        }
        for job, runs in expected.items():
            with self.subTest(job):
                self.assertEqual([step["run"] for step in steps(job) if "run" in step], runs)

    def test_a_pipe_that_fails_fails_its_step(self):
        for name in JOBS:
            for step in steps(name):
                if "|" in step.get("run", ""):
                    with self.subTest(job=name, step=step["name"]):
                        # GitHub adds pipefail only when the shell is named.
                        self.assertEqual(step["shell"], "bash")

    def test_actions_are_pinned_and_nothing_is_cached_or_kept(self):
        for name, job in JOBS.items():
            self.assertLessEqual(job["timeout-minutes"], 60)
            for step in steps(name):
                uses = step.get("uses", "")
                with self.subTest(job=name, uses=uses):
                    self.assertNotIn("cache", uses)
                    if uses:
                        self.assertRegex(uses, r"^[\w./-]+@[0-9a-f]{40}$")
                    if "actions/checkout" in uses:
                        self.assertIs(step["with"]["persist-credentials"], False)

    def test_the_guard_can_see_all_of_main(self):
        checkout = next(step for step in steps("guard") if "actions/checkout" in step.get("uses", ""))
        self.assertEqual(checkout["with"]["fetch-depth"], 0)

    def test_a_running_release_is_never_cancelled(self):
        self.assertIs(RELEASE["concurrency"]["cancel-in-progress"], False)
        # A rehearsal must not take the place of a release that waits.
        self.assertIn("github.event_name", RELEASE["concurrency"]["group"])

    def test_the_checks_are_tested_before_they_are_used_and_in_ci(self):
        runs = [step.get("run", "") for step in steps("guard")]
        [tested] = [n for n, run in enumerate(runs) if "unittest" in run and "test_release" in run]
        self.assertLess(tested, min(n for n, run in enumerate(runs) if "scripts/release.py" in run))
        ci = [s for s in CI["jobs"]["check"]["steps"] if "unittest" in s.get("run", "")]
        self.assertEqual([s["run"].split()[-2:] for s in ci], [["test_first_publish", "test_release"]])


class Documents(unittest.TestCase):
    def test_no_page_says_that_nothing_is_released(self):
        root = HERE.parents[2]
        for name in ("README.md", "SECURITY.md", "CONTRIBUTING.md", "docs/RELEASING.md", "docs/usage.md"):
            # Joined lines: the sentence may wrap anywhere.
            text = " ".join((root / name).read_text(encoding="utf-8").split()).lower()
            for claim in ("nothing is published", "none is released", "crates are unpublished"):
                with self.subTest(page=name, claim=claim):
                    self.assertNotIn(claim, text)


if __name__ == "__main__":
    unittest.main()
