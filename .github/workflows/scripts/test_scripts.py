"""Tests of the scripts in this folder and of the jobs that use them."""

import copy
import datetime
import json
import os
import pathlib
import re
import subprocess
import sys
import tempfile
import tomllib
import unittest

import yaml

HERE = pathlib.Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE))
import queue_proof  # noqa: E402
import repeat_tests  # noqa: E402

REPO = "oakprow-labs/rcad-kernel"
HEAD, OTHER_HEAD, BASE = "a" * 40, "b" * 40, "c" * 40
TREE, OTHER_TREE = "d" * 40, "e" * 40
NOW = datetime.datetime(2026, 12, 24, 12, 0, tzinfo=datetime.timezone.utc)
LINK = f"https://github.com/{REPO}/actions/runs/7"
CI, NIGHTLY = (yaml.safe_load((HERE.parent / name).read_text())
               for name in ("ci.yml", "nightly.yml"))
JOBS = CI["jobs"]
# The jobs that a proof lets the queue skip.
SKIPPED_ON_PROOF = {"test", "test-windows", "test-i686", "test-release", "build"}

RUN = {
    "id": 7,
    "path": ".github/workflows/ci.yml",
    "event": "pull_request",
    "head_sha": HEAD,
    "status": "completed",
    "conclusion": "success",
    "run_attempt": 1,
    "created_at": "2026-12-24T11:00:00Z",
    "repository": {"full_name": REPO},
    "head_repository": {"full_name": REPO},
}
RUN_JOBS = [
    {"name": "test (ubuntu-latest)", "conclusion": "success"},
    {"name": f"tested tree {TREE}", "conclusion": "success"},
]
# The queue run that asks.
QUEUE_RUN = {"id": 9, "run_attempt": 1, "head_commit": {"tree_id": TREE}}


def answers(runs=(RUN,), jobs=RUN_JOBS, queue=(QUEUE_RUN,), **changes):
    """What GitHub answers: a head commit's runs, a run's jobs, the queue's runs."""
    runs = [{**copy.deepcopy(run), **changes} for run in runs]
    return {
        "runs": {"total_count": len(runs), "workflow_runs": runs},
        "jobs": {"total_count": len(jobs), "jobs": jobs},
        "queue": {"total_count": len(queue), "workflow_runs": list(queue)},
    }


def ask(found, now=NOW):
    def api(path):
        kind = "jobs" if "/jobs?" in path else "queue" if "merge_group" in path else "runs"
        if isinstance(found[kind], Exception):
            raise found[kind]
        return found[kind]

    return queue_proof.proof(REPO, HEAD, TREE, QUEUE_RUN["id"], now, api)


class Proof(unittest.TestCase):
    def test_a_first_attempt_that_passed_on_these_files_is_proof(self):
        self.assertEqual(ask(answers()), LINK)

    def test_a_queue_run_on_other_files_is_no_doubt(self):
        other = {**QUEUE_RUN, "id": 8, "head_commit": {"tree_id": OTHER_TREE}}
        self.assertEqual(ask(answers(queue=[QUEUE_RUN, other])), LINK)

    def test_a_run_counts_for_exactly_six_hours(self):
        created = datetime.datetime(2026, 12, 24, 11, 0, tzinfo=datetime.timezone.utc)
        second = datetime.timedelta(seconds=1)
        limit = datetime.timedelta(hours=6)
        self.assertEqual(ask(answers(), created), LINK)
        self.assertEqual(ask(answers(), created + limit), LINK)
        for now in (created - second, created + limit + second):
            with self.subTest(now=now), self.assertRaises(queue_proof.Doubt):
                ask(answers(), now)

    def test_every_doubt_is_no_proof(self):
        fork = {"full_name": "someone/rcad-kernel"}
        tested = RUN_JOBS[1]
        cut = answers()
        cut["jobs"]["total_count"] = 3
        doubts = {
            "no run": answers(runs=[]),
            "two runs": answers(runs=[RUN, RUN]),
            "other repository": answers(repository=fork),
            "head in a fork": answers(head_repository=fork),
            "other workflow": answers(path=".github/workflows/nightly.yml"),
            "other event": answers(event="push"),
            "other head": answers(head_sha=OTHER_HEAD),
            "failed": answers(conclusion="failure"),
            "cancelled": answers(conclusion="cancelled"),
            "still running": answers(status="in_progress", conclusion=None),
            "running again": answers(status="in_progress"),
            "passed on a second attempt": answers(run_attempt=2),
            "docs only, so nothing recorded": answers(jobs=RUN_JOBS[:1]),
            "record skipped": answers(jobs=[{**tested, "conclusion": "skipped"}]),
            "record of other files": answers(
                jobs=[{**tested, "name": f"tested tree {OTHER_TREE}"}]
            ),
            "record without a hash": answers(jobs=[{**tested, "name": "tested tree "}]),
            "two records": answers(jobs=[tested, tested]),
            "two records of different files": answers(
                jobs=[tested, {**tested, "name": f"tested tree {OTHER_TREE}"}]
            ),
            "job list cut short": cut,
            "queued before on these files": answers(queue=[QUEUE_RUN, {**QUEUE_RUN, "id": 8}]),
            "queue run started again": answers(queue=[{**QUEUE_RUN, "run_attempt": 2}]),
            "only an earlier queue run listed": answers(queue=[{**QUEUE_RUN, "id": 8}]),
            "no queue run listed": answers(queue=[]),
        }
        for name, found in doubts.items():
            with self.subTest(name), self.assertRaises(queue_proof.Doubt):
                ask(found)

    def test_an_answer_that_cannot_be_read_is_no_proof(self):
        broken = {
            "runs not listed": {**answers(), "runs": {"message": "Not Found"}},
            "runs not an object": {**answers(), "runs": []},
            "no date": answers(created_at=None),
            "bad date": answers(created_at="yesterday"),
            "bad id": answers(id="7/../8"),
            "jobs not listed": {**answers(), "jobs": {}},
            "error on the runs": {**answers(), "runs": OSError("502")},
            "error on the jobs": {**answers(), "jobs": OSError("502")},
            "queue runs not listed": {**answers(), "queue": {"message": "Not Found"}},
            "queue run without a commit": answers(queue=[{**QUEUE_RUN, "head_commit": None}]),
            "error on the queue runs": {**answers(), "queue": OSError("502")},
        }
        for name, found in broken.items():
            with self.subTest(name), self.assertRaises(Exception):
                ask(found)


class Repository:
    """A small git repository on a branch dev, in a folder that the test removes."""

    def __init__(self, test):
        folder = tempfile.TemporaryDirectory()
        test.addCleanup(folder.cleanup)
        self.dir = pathlib.Path(folder.name)
        self.path = self.dir / "repo"
        self.path.mkdir()
        self.git("init", "-q", "-b", "dev")

    def git(self, *args):
        settings = ["-c", "user.name=t", "-c", "user.email=t@t", "-c", "commit.gpgsign=false",
                    "-c", "core.hooksPath=/dev/null"]
        done = subprocess.run(["git", *settings, *args], cwd=self.path, check=True,
                              capture_output=True, text=True)
        return done.stdout.strip()

    def commit(self, name, text):
        file = self.path / name
        file.parent.mkdir(parents=True, exist_ok=True)
        file.write_text(text)
        self.git("add", name)
        self.git("commit", "-qm", name)


class ProofStep(unittest.TestCase):
    """The step as CI runs it, on a small repository and with a made-up gh."""

    def setUp(self):
        self.repo = Repository(self)
        self.dir, self.git = self.repo.dir, self.repo.git
        self.repo.commit("base", "base")
        self.git("checkout", "-q", "-b", "pull")
        self.repo.commit("change", "change")
        self.git("checkout", "-q", "dev")
        # So the merge holds other files than the pull request's head.
        self.repo.commit("landed", "landed")
        self.git("merge", "-q", "--no-ff", "-m", "merge", "pull")

    def answer(self, tree, **changes):
        created = datetime.datetime.now(datetime.timezone.utc) - datetime.timedelta(minutes=5)
        return answers(
            jobs=[{"name": f"tested tree {tree}", "conclusion": "success"}],
            queue=[{**QUEUE_RUN, "head_commit": {"tree_id": tree}}],
            head_sha=self.git("rev-parse", "pull"),
            created_at=created.strftime("%Y-%m-%dT%H:%M:%SZ"),
            **changes,
        )

    def step(self, found, base="HEAD^1", gh=None):
        for name in ("runs", "jobs", "queue"):
            (self.dir / name).write_text(json.dumps(found[name]))
        fake = self.dir / "gh"
        fake.write_text(gh or f'#!/bin/sh\ncase "$*" in *"/jobs?"*) cat "{self.dir}/jobs" ;; '
                              f'*merge_group*) cat "{self.dir}/queue" ;; '
                              f'*) cat "{self.dir}/runs" ;; esac\n')
        fake.chmod(0o755)
        output = self.dir / "output"
        output.write_text("")
        done = subprocess.run(
            [sys.executable, str(HERE / "queue_proof.py")], cwd=self.repo.path, text=True,
            capture_output=True, check=True,
            env={**os.environ, "PATH": f"{self.dir}:{os.environ['PATH']}",
                 "GITHUB_REPOSITORY": REPO, "GITHUB_OUTPUT": str(output),
                 "GITHUB_RUN_ID": str(QUEUE_RUN["id"]),
                 "BASE_SHA": self.git("rev-parse", base)},
        )
        return output.read_text(), done.stdout

    def test_the_link_is_the_output_only_with_proof(self):
        tree = self.git("rev-parse", "HEAD^{tree}")
        output, log = self.step(self.answer(tree))
        self.assertEqual(output, f"proof={LINK}\n")
        self.assertIn(LINK, log)

        twice = answers(queue=[{**QUEUE_RUN, "id": number, "head_commit": {"tree_id": tree}}
                               for number in (9, 8)])
        full = {
            "other files": self.step(self.answer(OTHER_TREE)),
            "failed run": self.step(self.answer(tree, conclusion="failure")),
            "other base": self.step(self.answer(tree), base="pull"),
            "queued before": self.step({**self.answer(tree), "queue": twice["queue"]}),
            "gh fails": self.step(self.answer(tree), gh="#!/bin/sh\necho HTTP 502 >&2\nexit 1\n"),
            "not JSON": self.step(self.answer(tree), gh="#!/bin/sh\necho '<html>'\n"),
        }
        self.repo.commit("more", "not a merge")
        full["not a merge commit"] = self.step(self.answer(tree))
        for name, (output, log) in full.items():
            with self.subTest(name):
                self.assertEqual(output, "")
                self.assertIn("Full test run", log)


class RepeatedTests(unittest.TestCase):
    def test_a_file_selects_the_tests_of_its_own_module(self):
        cases = {
            "crates/construct/tests/loft.rs": ("construct", "test", "(r#)?loft::"),
            "crates/nurbs/tests/surface/main.rs": ("nurbs", "test", "(r#)?surface::"),
            "crates/nurbs/tests/surface/ends.rs": ("nurbs", "test", "(r#)?surface::(r#)?ends::"),
            "crates/test-bodies/src/cells/mod.rs": ("test-bodies", "lib", "(r#)?cells::"),
            "crates/kernel/src/boolean/tests.rs": ("kernel", "lib", "(r#)?boolean::(r#)?tests::"),
            "crates/shape-checks/src/lib.rs": ("shape-checks", "lib", ""),
        }
        for path, (crate, kind, module) in cases.items():
            package = crate if crate in ("shape-checks", "test-bodies") else f"rcad-{crate}"
            with self.subTest(path):
                self.assertEqual(
                    repeat_tests.filterset(path),
                    f"package(={package}) & kind({kind}) & test(/^{module}/)",
                )

    def test_the_package_in_the_filter_is_the_one_in_the_manifest(self):
        for folder, manifest in manifests().items():
            with self.subTest(folder):
                self.assertIn(
                    f"package(={manifest['package']['name']}) &",
                    repeat_tests.filterset(f"crates/{folder}/src/lib.rs"),
                )

    def test_every_file_runs_and_a_failure_does_not_stop_the_rest(self):
        ran = []

        def run(path):
            ran.append(path)
            return {"a": 0, "b": 100, "c": 4, "d": 101}[path]

        self.assertEqual(
            repeat_tests.repeat(["a", "b", "c", "d"], run, lambda: 0), (["b", "d"], ["c"], [])
        )
        self.assertEqual(ran, ["a", "b", "c", "d"])

    def test_no_file_starts_once_the_time_is_used_up(self):
        clock = iter([0, 0, 299.9, 300, 300.1]).__next__
        ran = []

        def run(path):
            ran.append(path)
            return 0

        self.assertEqual(
            repeat_tests.repeat(["a", "b", "c", "d"], run, clock), ([], [], ["c", "d"])
        )
        self.assertEqual(ran, ["a", "b"])

    def step(self, repo, cargo_exit):
        """The step as CI runs it, with a made-up cargo that lists its arguments."""
        cargo = repo.dir / "cargo"
        cargo.write_text(f'#!/bin/sh\necho "cargo $*"\nexit {cargo_exit}\n')
        cargo.chmod(0o755)
        return subprocess.run(
            [sys.executable, str(HERE / "repeat_tests.py")], cwd=repo.path, text=True,
            capture_output=True, env={**os.environ, "PATH": f"{repo.dir}:{os.environ['PATH']}"},
        )

    def test_the_step_repeats_what_the_pull_request_adds_or_changes(self):
        test = "#[test]\nfn t() {}\n"
        repo = Repository(self)
        for name in ("old", "changed", "removed"):
            repo.commit(f"crates/fit/tests/{name}.rs", test + f"// {name}\n")
        repo.git("checkout", "-q", "-b", "pull")
        repo.commit("crates/fit/tests/changed.rs", test + "// again\n")
        repo.commit("crates/fit/tests/new.rs", test)
        repo.commit("crates/fit/tests/support/mod.rs", "pub fn help() {}\n")
        repo.commit("docs/new.rs", test)
        repo.git("rm", "-q", "crates/fit/tests/removed.rs")
        repo.git("commit", "-qm", "remove")
        repo.git("checkout", "-q", "dev")
        repo.commit("crates/fit/tests/not_ours.rs", test)
        repo.git("merge", "-q", "--no-ff", "-m", "merge", "pull")

        done = self.step(repo, 0)
        self.assertEqual(done.returncode, 0, done.stderr)
        runs = [line for line in done.stdout.splitlines() if line.startswith("cargo ")]
        self.assertEqual([line.partition("test(/")[2] for line in runs],
                         ["^(r#)?new::/)", "^(r#)?changed::/)"])
        self.assertTrue(all("--stress-count 10" in line for line in runs))
        self.assertIn("no test of its own: crates/fit/tests/support/mod.rs", done.stdout)

        done = self.step(repo, 100)
        self.assertEqual(done.returncode, 1)
        self.assertIn("::error::", done.stdout)

        done = self.step(repo, 4)
        self.assertEqual(done.returncode, 0, done.stderr)
        self.assertIn("Repeated 10 times: 0 of 2 test files.", done.stdout)
        self.assertIn("::warning::Not repeated, no test in it runs here: crates/fit/tests/new.rs",
                      done.stdout)


def manifests():
    """The manifest of each crate, by the name of its folder."""
    crates = HERE.parents[2] / "crates"
    return {
        path.parent.name: tomllib.loads(path.read_text())
        for path in sorted(crates.glob("*/Cargo.toml"))
    }


class PublishSetUp(unittest.TestCase):
    PUBLISHED = (
        "numeric", "geometry", "records", "nurbs", "topology",
        "fit", "construct", "intersect", "kernel",
    )

    def test_the_nine_crates_carry_the_prefix_and_may_be_published(self):
        crates = manifests()
        for folder in self.PUBLISHED:
            with self.subTest(folder):
                self.assertEqual(crates[folder]["package"]["name"], f"rcad-{folder}")
                self.assertIs(crates[folder]["package"]["publish"], True)

    def test_every_other_crate_may_not_be_published(self):
        root = tomllib.loads((HERE.parents[2] / "Cargo.toml").read_text())
        self.assertIs(root["workspace"]["package"]["publish"], False)
        for folder, manifest in manifests().items():
            if folder in self.PUBLISHED:
                continue
            with self.subTest(folder):
                self.assertEqual(manifest["package"]["name"], folder)
                self.assertEqual(manifest["package"]["publish"], {"workspace": True})

    def test_no_published_crate_needs_test_support_from_the_registry(self):
        root = tomllib.loads((HERE.parents[2] / "Cargo.toml").read_text())
        shared = root["workspace"]["dependencies"]
        for folder in self.PUBLISHED:
            manifest = manifests()[folder]
            for name in ("shape-checks", "test-bodies"):
                with self.subTest(folder, dependency=name):
                    self.assertNotIn(name, manifest.get("dependencies", {}))
                    spec = manifest.get("dev-dependencies", {}).get(name)
                    if spec is None:
                        continue
                    if spec.get("workspace"):
                        spec = shared[name]
                    self.assertIn("path", spec)
                    self.assertNotIn("version", spec)

    def test_cargo_deny_accepts_the_published_crates_and_nothing_wider(self):
        settings = tomllib.loads((HERE.parents[2] / "deny.toml").read_text())
        own = settings["licenses"]["exceptions"]
        self.assertEqual(
            sorted((entry["crate"], entry["allow"]) for entry in own),
            sorted((f"rcad-{folder}", ["AGPL-3.0-only"]) for folder in self.PUBLISHED),
        )
        self.assertNotIn("AGPL-3.0-only", settings["licenses"]["allow"])
        # A dev-dependency named by path only would count as a wildcard.
        self.assertEqual(settings["bans"]["wildcards"], "deny")
        self.assertIs(settings["bans"]["allow-wildcard-paths"], True)

    def test_the_names_in_the_mutation_settings_are_packages(self):
        settings = (HERE.parents[2] / ".cargo" / "mutants.toml").read_text()
        packages = {manifest["package"]["name"] for manifest in manifests().values()}
        named = re.findall(r"profile\.dev\.package\.([\w-]+)\.", settings)
        self.assertEqual(set(named) - packages, set())


class Workflow(unittest.TestCase):
    def test_only_the_test_and_build_jobs_can_be_skipped_on_proof(self):
        asks = {name for name, job in JOBS.items() if "outputs.proof" in str(job.get("if", ""))}
        self.assertEqual(asks, SKIPPED_ON_PROOF)

    def test_the_record_waits_for_every_job_that_can_be_skipped(self):
        waits = set(JOBS["tested"]["needs"])
        self.assertLessEqual(SKIPPED_ON_PROOF | {"changes", "check", "deny", "gate"}, waits)
        # A status function here would let the job run after a skipped or
        # failed one.
        self.assertEqual(JOBS["tested"]["if"], "github.event_name == 'pull_request'")

    def test_only_a_merge_into_dev_looks_for_proof(self):
        [step] = [s for s in JOBS["changes"]["steps"] if s.get("id") == "proof"]
        self.assertEqual(
            step["if"], "github.event.merge_group.base_ref == 'refs/heads/gpullela/dev'"
        )

    def test_the_repeat_step_can_see_what_the_pull_request_changed(self):
        [checkout] = [s for s in JOBS["test"]["steps"] if "actions/checkout" in s.get("uses", "")]
        self.assertEqual(checkout["with"], {"fetch-depth": 2})

    def gate(self, job, results, proof="", event="merge_group", code="true"):
        step = JOBS[job]["steps"][0]
        needs = {name: {"result": results.get(name, "success")} for name in JOBS[job]["needs"]}
        env = {**step["env"], "NEEDS": json.dumps(needs), "CODE": code, "PROOF": proof}
        return subprocess.run(
            ["bash", "-e", "-c", step["run"]], capture_output=True, text=True,
            env={**os.environ, **env, "GITHUB_REPOSITORY": REPO, "GITHUB_EVENT_NAME": event,
                 "GITHUB_SERVER_URL": "https://github.com"},
        )

    def test_the_dev_gate_takes_a_skipped_test_only_with_proof(self):
        skipped = {"test": "skipped", "test-release": "skipped", "test-i686": "skipped"}
        done = self.gate("gate", skipped, LINK)
        self.assertEqual(done.returncode, 0, done.stdout)
        self.assertEqual(done.stdout.count(LINK), 3)
        self.assertEqual(self.gate("gate", {}).returncode, 0)
        self.assertEqual(self.gate("gate", skipped, code="false").returncode, 0)

        refused = {
            "no proof": self.gate("gate", skipped),
            "proof on a pull request": self.gate("gate", skipped, LINK, event="pull_request"),
            "other repository": self.gate("gate", skipped, LINK.replace("rcad-kernel", "x")),
            "not a link": self.gate("gate", skipped, "true"),
            "more than a link": self.gate("gate", skipped, LINK + " x"),
            "check skipped": self.gate("gate", {**skipped, "check": "skipped"}, LINK),
            "test failed": self.gate("gate", {"test": "failure"}, LINK),
            "test cancelled": self.gate("gate", {"test": "cancelled"}, LINK),
        }
        for name, done in refused.items():
            with self.subTest(name):
                self.assertEqual(done.returncode, 1)

    def test_the_main_gate_takes_no_proof(self):
        for job in ("test-windows", "build"):
            self.assertEqual(self.gate("gate-main", {job: "skipped"}, LINK).returncode, 1)

    def test_a_queue_run_restores_caches_but_saves_none(self):
        caches = [step for job in JOBS.values() for step in job["steps"]
                  if "rust-cache" in step.get("uses", "")]
        self.assertTrue(caches)
        for step in caches:
            self.assertEqual(step.get("with", {}).get("save-if"),
                             "${{ github.event_name != 'merge_group' }}")
            self.assertNotIn("if", step)
            self.assertNotIn("lookup-only", step["with"])


# What nextest 0.9.152 prints for a repeated run, by its source and its own
# tests: a failed test is named when it fails and again after the summary.
FAILED_ROUNDS = """\
 Stress test iteration 1/10 (00:00:00 elapsed so far, 10 iterations remaining)
        FAIL [   0.005s] [ 1/10] (  12/5201) nurbs::main surface::ends_meet
  stdout ───

    thread panicked at crates/nurbs/tests/surface.rs:7:5
 TERMINATING [>600.000s] [ 1/10] (─────────) fit loft::tests::holds
     TIMEOUT [ 600.012s] [ 1/10] (5201/5201) fit loft::tests::holds
 Stress test [ 601.000s] iteration 1/10: 5201 tests run: 5199 passed, 1 failed, 1 timed out
     SIGSEGV [   0.005s] [ 2/10] (   3/5201) nurbs::main surface::ends_meet
 FAIL + LEAK [   1.005s] [10/10] (   3/5201) nurbs::main surface::ends_meet
────────────
     Summary [1201.000s] 10/10 stress run iterations: 7 passed, 3 failed
        FAIL [   0.005s] [ 1/10] (  12/5201) nurbs::main surface::ends_meet
     TIMEOUT [ 600.012s] [ 1/10] (5201/5201) fit loft::tests::holds
     SIGSEGV [   0.005s] [ 2/10] (   3/5201) nurbs::main surface::ends_meet
 FAIL + LEAK [   1.005s] [10/10] (   3/5201) nurbs::main surface::ends_meet
"""
PASSED_ROUNDS = """\
 Stress test iteration 1/10 (00:00:00 elapsed so far, 10 iterations remaining)
 Stress test [  63.683s] iteration 1/10: 5201 tests run: 5201 passed, 0 skipped
     Summary [ 640.000s] 10/10 stress run iterations: 10 passed
"""


def nightly_issue(number=7, state="open", **changes):
    """An issue as GitHub lists it, by default the one that the report opened."""
    return {"number": number, "state": state, "user": {"login": "github-actions[bot]"},
            "body": "Reports.\n\n<!-- nightly-issue -->", **changes}


class Nightly(unittest.TestCase):
    JOBS = NIGHTLY["jobs"]
    TESTS = {"sweeps", "repeats", "mutants"}
    # What the expressions in the steps stand for, unless a test says otherwise.
    VALUES = {
        "github.token": "t",
        "github.run_id": 7,
        "inputs.seed": "",
        "inputs.scale": "",
        "needs.prepare.outputs.sha": "",
        "needs.prepare.outputs.seed": 7,
        "needs.prepare.outputs.scale": 20,
        "needs.prepare.outputs.last_good": "",
        "needs.prepare.outputs.pr_base": "",
        "needs.prepare.outputs.mut_base": "",
    }

    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.dir = pathlib.Path(folder.name)
        self.output = self.dir / "output"

    def step(self, job, values=(), number=-1, tools=(), cwd=None, **env):
        """A step as CI runs it, with made-up tools. An expression without a value is an error."""
        for tool, script in dict(tools).items():
            (self.dir / tool).write_text("#!/bin/sh\n" + script)
            (self.dir / tool).chmod(0o755)
        job = self.JOBS[job]
        step = job["steps"][number]
        self.output.write_text("")
        values = {**self.VALUES, **dict(values)}

        def fill(text):
            return re.sub(r"\$\{\{ (.+?) \}\}", lambda found: str(values[found[1]]), str(text))

        settings = {**NIGHTLY["env"], **job.get("env", {}), **step.get("env", {})}
        return subprocess.run(
            ["bash", "-e", "-c", fill(step["run"])], capture_output=True, text=True,
            cwd=cwd or self.dir,
            env={**os.environ, "PATH": f"{self.dir}:{os.environ['PATH']}",
                 "RUNNER_TEMP": str(self.dir), "GITHUB_OUTPUT": str(self.output),
                 "GITHUB_REPOSITORY": REPO, "GITHUB_SERVER_URL": "https://github.com",
                 "GIT_CONFIG_GLOBAL": os.devnull,
                 **{name: fill(text) for name, text in settings.items()}, **env},
        )

    def test_every_job_that_tests_can_hold_back_the_tag_and_is_reported(self):
        self.assertEqual(set(self.JOBS) - {"prepare", "tag", "mark-scanned", "report"}, self.TESTS)
        self.assertEqual(set(self.JOBS["tag"]["needs"]), self.TESTS | {"prepare"})
        self.assertEqual(set(self.JOBS["report"]["needs"]), set(self.JOBS) - {"report"})

    def test_no_job_that_tests_can_pass_without_its_tests(self):
        new_commit = "needs.prepare.outputs.skip != 'true'"
        for name in self.TESTS:
            job = self.JOBS[name]
            with self.subTest(name):
                self.assertEqual(job["if"], new_commit)
                for part in (job, *job["steps"]):
                    self.assertNotIn("continue-on-error", part)
                self.assertEqual(
                    [step["if"] for step in job["steps"] if "if" in step],
                    ["steps.diff.outputs.run == 'true'"] if name == "mutants" else [],
                )
        self.assertEqual(self.JOBS["report"]["if"], f"${{{{ !cancelled() && {new_commit} }}}}")

    def test_every_job_that_tests_checks_out_the_commit_that_gets_the_tag(self):
        for name in self.TESTS:
            with self.subTest(name):
                [checkout] = [step for step in self.JOBS[name]["steps"]
                              if "actions/checkout" in step.get("uses", "")]
                self.assertEqual(checkout["with"]["ref"], "${{ needs.prepare.outputs.sha }}")

    def test_the_sweeps_run_every_crate_and_fail_with_nextest(self):
        swept = []
        for entry in self.JOBS["sweeps"]["strategy"]["matrix"]["include"]:
            values = {f"matrix.{name}": text for name, text in entry.items()}
            for code in (0, 100):
                done = self.step("sweeps", values,
                                 tools={"cargo": f'echo "cargo $*"\nexit {code}\n'})
                self.assertEqual(done.returncode, code)
            self.assertEqual(
                done.stdout.splitlines()[-1],
                "cargo nextest run --release --all-features "
                f"--config-file {self.dir}/nextest.toml {entry['crates']}",
            )
            swept += entry["crates"].replace("-p ", "").split()
        packages = [manifest["package"]["name"] for manifest in manifests().values()]
        self.assertEqual(sorted(swept), sorted(packages))

    def test_no_setting_repeats_a_failed_test_or_leaves_tests_out(self):
        for setting in ("retries", "default-filter"):
            self.assertNotIn(setting, str([self.JOBS["sweeps"], self.JOBS["mutants"]]))
        # nextest reads these settings from the environment too.
        self.assertNotIn("NEXTEST_", str(NIGHTLY))

    def test_a_mutation_run_passes_only_when_it_was_completed(self):
        shards = self.JOBS["mutants"]["strategy"]["matrix"]["shard"]
        self.assertEqual(shards, list(range(len(shards))))
        # By the exit codes of cargo-mutants 27.1.0: 0, 2 and 3 end a full run.
        for code in (0, 1, 2, 3, 4, 5, 6, 70, 101):
            with self.subTest(code=code):
                done = self.step("mutants",
                                 {"matrix.shard": 1, "strategy.job-total": len(shards)},
                                 tools={"cargo": f'echo "cargo $*"\nexit {code}\n'})
                self.assertEqual(done.returncode, 0 if code in (0, 2, 3) else 1)
                self.assertIn(f"cargo mutants --in-diff {self.dir}/nightly.diff "
                              f"--shard 1/{len(shards)} ", done.stdout)

    def test_the_mutation_checks_are_left_out_only_without_a_change_to_library_code(self):
        steps = self.JOBS["mutants"]["steps"]
        [number] = [n for n, step in enumerate(steps) if step.get("id") == "diff"]
        repo = Repository(self)
        repo.commit("crates/fit/src/lib.rs", "one")
        repo.commit("crates/fit/tests/new.rs", "two")
        repo.commit("crates/fit/src/deep/in.rs", "three")
        first, second, third = repo.git("rev-list", "--reverse", "HEAD").split()

        def diff(base, sha):
            return self.step("mutants", {"needs.prepare.outputs.mut_base": base,
                                         "needs.prepare.outputs.sha": sha}, number, cwd=repo.path)

        for base, sha, run in ((first, second, "false"), (second, third, "true")):
            self.assertEqual(diff(base, sha).returncode, 0)
            self.assertEqual(self.output.read_text(), f"run={run}\n")
        self.assertNotEqual(diff("f" * 40, third).returncode, 0)

    def test_a_night_is_left_out_only_when_its_commit_has_the_last_tag(self):
        prepare = self.JOBS["prepare"]
        self.assertEqual(NIGHTLY["env"]["DEV"], "gpullela/dev")
        self.assertEqual(prepare["steps"][0]["with"], {"ref": "${{ env.DEV }}", "fetch-depth": 0})
        for name, value in prepare["outputs"].items():
            self.assertEqual(value, f"${{{{ steps.p.outputs.{name} }}}}")
        repo = Repository(self)

        def commit(name, *tags):
            repo.commit(name, name)
            for tag in tags:
                repo.git("tag", "--no-sign", tag)
            return repo.git("rev-parse", "HEAD")

        def outputs(event="schedule"):
            done = self.step("prepare", cwd=repo.path, GITHUB_EVENT_NAME=event, GITHUB_RUN_ID="7")
            self.assertEqual(done.returncode, 0, done.stderr)
            found = dict(line.split("=", 1) for line in self.output.read_text().splitlines())
            self.assertEqual(found["sha"], repo.git("rev-parse", "HEAD"))
            return found["last_good"], found["mut_base"], found["skip"]

        first = commit("one")
        self.assertEqual(outputs(), ("", first, "false"))
        good = commit("two", "nightly-good-2026-12-24")
        self.assertEqual(outputs(), (good, first, "true"))
        self.assertEqual(outputs("workflow_dispatch"), (good, first, "false"))
        scanned = commit("three", "nightly-mutants-scanned-2026-12-25")
        self.assertEqual(outputs(), (good, scanned, "false"))
        commit("four")
        self.assertEqual(outputs(), (good, scanned, "false"))

    def test_a_tag_marks_the_tested_commit_and_never_moves(self):
        repo = Repository(self)
        for name in ("one", "two", "three"):
            repo.commit(name, name)
        first, second, _ = repo.git("rev-list", "--reverse", "HEAD").split()
        date = 'case "$*" in "-u +%F") echo 2026-12-24 ;; "-u +%H%M") echo 0340 ;; esac\n'
        for job, prefix in (("tag", "nightly-good"), ("mark-scanned", "nightly-mutants-scanned")):
            for sha in (first, first, second):
                done = self.step(job, {"needs.prepare.outputs.sha": sha}, tools={"date": date},
                                 cwd=tempfile.mkdtemp(dir=self.dir), GITHUB_REPOSITORY="repo",
                                 GITHUB_SERVER_URL=f"file://{repo.dir}")
                self.assertEqual(done.returncode, 0, done.stderr)
            with self.subTest(job):
                tags = repo.git("tag", "-l", f"{prefix}-*", "--format",
                                "%(refname:short) %(objecttype) %(objectname)")
                self.assertEqual(tags.splitlines(), [f"{prefix}-2026-12-24 commit {first}",
                                                     f"{prefix}-2026-12-24-0340 commit {second}"])
        self.assertEqual(len(repo.git("tag").split()), 4)

    def runs(self, job, **changes):
        """Whether a job that makes a tag runs, by its own condition."""
        values = {
            "needs.prepare.outputs.skip": "false",
            "github.event_name": "schedule",
            "github.run_attempt": 1,
            "github.ref": "refs/heads/main",
            "github.event.repository.default_branch": "main",
            **{f"needs.{job}.result": "success" for job in self.TESTS},
            **changes,
        }
        condition = re.sub(r"\b(?:needs|github)\.[\w.-]+", lambda name: repr(values[name[0]]),
                           self.JOBS[job]["if"].strip("${} "))
        # Only the operators and the function that the condition uses today.
        return eval(condition.replace("&&", "and").replace("||", "or"),
                    {"__builtins__": {}, "format": str.format})

    def test_a_night_is_good_only_when_every_job_passed_on_the_first_try(self):
        self.assertTrue(self.runs("tag"))
        for job in self.TESTS:
            for result in ("failure", "cancelled", "skipped"):
                with self.subTest(job=job, result=result):
                    self.assertFalse(self.runs("tag", **{f"needs.{job}.result": result}))
        # A re-run keeps the event and the branch of the scheduled run.
        self.assertFalse(self.runs("tag", **{"github.run_attempt": 2}))
        self.assertFalse(self.runs("tag", **{"github.event_name": "workflow_dispatch"}))
        self.assertFalse(self.runs("tag", **{"github.ref": "refs/heads/other"}))
        self.assertFalse(self.runs("tag", **{"needs.prepare.outputs.skip": "true"}))

    def test_only_a_completed_mutation_run_of_a_night_moves_the_mutation_scope(self):
        self.assertTrue(self.runs("mark-scanned"))
        for change in ({"needs.mutants.result": "failure"}, {"needs.mutants.result": "cancelled"},
                       {"needs.mutants.result": "skipped"}, {"github.ref": "refs/heads/other"},
                       {"github.event_name": "workflow_dispatch"},
                       {"needs.prepare.outputs.skip": "true"}):
            with self.subTest(change):
                self.assertFalse(self.runs("mark-scanned", **change))

    def test_the_repeats_are_the_suite_of_the_linux_job_ten_times(self):
        job = self.JOBS["repeats"]
        # The count reads plain text.
        self.assertEqual(NIGHTLY["env"]["CARGO_TERM_COLOR"], "never")
        [suite] = [s["run"] for s in JOBS["test"]["steps"] if s.get("name") == "Test"]
        self.assertIn(f"{suite} --retries 0 --stress-count 10 --status-level fail 2>&1",
                      job["steps"][-1]["run"].replace("\\\n  ", ""))
        self.assertEqual(
            job["env"], {k: v for k, v in CI["env"].items() if k.startswith("CARGO_PROFILE_")}
        )

    def repeats(self, printed, code):
        (self.dir / "printed").write_text(printed)
        return self.step("repeats", tools={"cargo": f'cat "{self.dir}/printed" >&2\nexit {code}\n'})

    def test_the_repeats_name_each_failed_test_and_how_often_it_failed(self):
        # Before 0.9.148 nextest gave 0 when the last round passed.
        for code in (100, 0):
            with self.subTest(code=code):
                done = self.repeats(FAILED_ROUNDS, code)
                self.assertNotEqual(done.returncode, 0)
                self.assertEqual(
                    [line for line in done.stdout.splitlines() if line.startswith("::error::")],
                    ["::error::Failed 3 of 10 times: nurbs::main surface::ends_meet",
                     "::error::Failed 1 of 10 times: fit loft::tests::holds"],
                )

    def test_the_repeats_pass_only_when_nextest_passes(self):
        done = self.repeats(PASSED_ROUNDS, 0)
        self.assertEqual(done.returncode, 0, done.stderr)
        self.assertNotIn("::error::", done.stdout)
        self.assertEqual(self.repeats("error: could not compile\n", 101).returncode, 101)

    def report_step(self, log, conclusion="failure", tag="nightly-mutants-scanned-1",
                    event="schedule", commit="HEAD", job="repeats",
                    issues=(nightly_issue(),), lookup=0):
        """The report when a job with this log ended so, on a commit with this tag."""
        repo = Repository(self)
        for name, mark in (("before", "nightly-good-2026-12-23"), ("now", tag)):
            repo.commit(name, name)
            repo.git("tag", "--no-sign", mark)
        sha = commit and repo.git("rev-parse", commit)
        stamp = "2026-12-24T03:40:00.0000000Z "
        (self.dir / "log").write_text("".join(f"{stamp}{line}\n" for line in log))
        jobs = [{"id": number, "name": name, "conclusion": end, "html_url": "https://example.com"}
                for number, (name, end) in enumerate(
                    [(job, conclusion), ("prepare", "success"), ("tag", "skipped"),
                     ("report", None)])]
        (self.dir / "jobs").write_text(json.dumps({"jobs": jobs}))
        (self.dir / "issues").write_text(json.dumps(list(issues)))
        [state] = [i["state"] for i in issues if i["number"] == 7] or ["open"]
        summary, calls = self.dir / "summary", self.dir / "calls"
        summary.write_text("")
        calls.write_text("")
        gh = f"""echo "$*" >>"{calls}"
            case "$*" in
            *"/jobs?"*) jq -r "$4" "{self.dir}/jobs" ;;
            *"/logs"*) cat "{self.dir}/log" ;;
            *"/issues?"*) [ {lookup} = 0 ] || exit {lookup}; jq -r "$5" "{self.dir}/issues" ;;
            *"/issues -f "*) echo 12 ;;
            "issue view"*) echo {state.upper()} ;;
            esac\n"""
        done = self.step("report", {"needs.prepare.outputs.sha": sha}, tools={"gh": gh},
                         cwd=repo.path, GITHUB_EVENT_NAME=event, GITHUB_STEP_SUMMARY=str(summary))
        return done, summary.read_text()

    def report(self, log, *args, **kwargs):
        """What the report says."""
        done, summary = self.report_step(log, *args, **kwargs)
        self.assertEqual(done.returncode, 0, done.stderr)
        return summary

    def issue_calls(self, **night):
        """What a night does with issues, a fully green one unless said otherwise."""
        night = {"log": [], "conclusion": "success", "tag": "nightly-good-2026-12-24", **night}
        done, _ = self.report_step(**night)
        self.assertEqual(done.returncode, 0, done.stdout + done.stderr)
        calls = (self.dir / "calls").read_text().splitlines()
        return [call for call in calls if re.search(r"^issue |/issues(\?| -f |/\d)", call)]

    def assert_calls(self, calls, *starts):
        self.assertEqual(len(calls), len(starts), calls)
        for call, start in zip(calls, starts):
            self.assertTrue(call.startswith(start), f"{call!r} does not start with {start!r}")

    LOOKUP = f"api --paginate repos/{REPO}/issues?state=all&per_page=100 "
    COMMENTS = f"api --paginate repos/{REPO}/issues/7/comments?per_page=100 "
    CREATE = f"api repos/{REPO}/issues -f title=Nightly CI -f body="
    SURVIVOR = ["SURVIVED missed crates/fit/src/lib.rs:1:1: replace f with ()"]
    BAD_NIGHTS = (
        {"conclusion": "failure", "tag": "nightly-mutants-scanned-1"},
        {"conclusion": "success", "log": SURVIVOR, "job": "mutants (0/3)",
         "tag": "nightly-good-2026-12-24"},
    )

    def test_a_green_night_without_an_issue_posts_and_creates_nothing(self):
        self.assert_calls(self.issue_calls(issues=()), self.LOOKUP)

    def test_a_green_night_closes_an_open_issue(self):
        self.assert_calls(self.issue_calls(), self.LOOKUP, "issue view 7 ",
                          "issue comment 7 ", "issue close 7 ")

    def test_a_green_night_leaves_a_closed_issue(self):
        calls = self.issue_calls(issues=(nightly_issue(state="closed"),))
        self.assert_calls(calls, self.LOOKUP, "issue view 7 ")

    def test_a_bad_night_without_an_issue_creates_it_and_comments(self):
        for night in self.BAD_NIGHTS:
            with self.subTest(night.get("job", night["conclusion"])):
                calls = self.issue_calls(issues=(), **night)
                created = (self.dir / "calls").read_text()
                self.assertIn("<!-- nightly-issue -->", created)
                calls = [call for call in calls if call.startswith(("api ", "issue "))]
                self.assert_calls(calls, self.LOOKUP, self.CREATE,
                                  self.COMMENTS.replace("/7/", "/12/"),
                                  "issue comment 12 ", "issue view 12 ")

    def test_a_bad_night_updates_the_issue_and_reopens_a_closed_one(self):
        for night in self.BAD_NIGHTS:
            for state, reopen in (("open", ()), ("closed", ("issue reopen 7 ",))):
                with self.subTest(night.get("job", night["conclusion"]), state=state):
                    calls = self.issue_calls(issues=(nightly_issue(state=state),), **night)
                    self.assert_calls(calls, self.LOOKUP, self.COMMENTS, "issue comment 7 ",
                                      "issue view 7 ", *reopen)

    def test_only_the_oldest_issue_that_the_nightly_opened_is_its_own(self):
        others = (
            nightly_issue(number=1, user={"login": "someone"}),
            nightly_issue(number=2, pull_request={"url": "u"}),
            nightly_issue(number=3, body="Nightly CI"),
            nightly_issue(number=4, body=None),
        )
        calls = self.issue_calls(issues=(nightly_issue(number=9), *others, nightly_issue()))
        self.assert_calls(calls, self.LOOKUP, "issue view 7 ",
                          "issue comment 7 ", "issue close 7 ")
        self.assert_calls(self.issue_calls(issues=others), self.LOOKUP)

    def test_a_failed_lookup_is_an_error_and_creates_no_issue(self):
        for night in ({"conclusion": "success", "tag": "nightly-good-2026-12-24"},
                      {"conclusion": "failure"}):
            with self.subTest(night.get("job", night["conclusion"])):
                done, _ = self.report_step([], lookup=1, **night)
                self.assertNotEqual(done.returncode, 0)
                self.assertIn("::error::could not list the issues", done.stdout)
                calls = (self.dir / "calls").read_text()
                self.assertNotIn(self.CREATE, calls)
                self.assertNotRegex(calls, "(?m)^issue ")

    def test_a_manual_run_looks_for_the_issue_only_on_a_bad_night(self):
        self.assertEqual(self.issue_calls(event="workflow_dispatch"), [])
        calls = self.issue_calls(event="workflow_dispatch", conclusion="failure")
        self.assert_calls(calls, self.LOOKUP, self.COMMENTS, "issue comment 7 ", "issue view 7 ")

    def test_the_report_reads_no_setting(self):
        self.assertNotIn("vars.", str(NIGHTLY))

    def test_the_report_names_a_repeated_test_once_with_its_count(self):
        counted = "Failed 3 of 10 times: nurbs::main surface::ends_meet"
        comment = self.report([*FAILED_ROUNDS.splitlines(), f"##[error]{counted}"])
        self.assertEqual(comment.count(counted), 1)
        self.assertNotIn("FAIL [", comment)

    def test_the_report_lists_the_failures_so_far_when_the_count_is_missing(self):
        line = FAILED_ROUNDS.splitlines()[1]
        self.assertIn(line.strip(), self.report([line]))

    def test_the_report_lists_a_job_that_was_cancelled_or_timed_out(self):
        for conclusion in ("cancelled", "timed_out"):
            with self.subTest(conclusion):
                comment = self.report([], conclusion)
                self.assertIn("Nightly run failed on", comment)
                self.assertEqual(
                    [line for line in comment.splitlines() if line.startswith("- [")],
                    [f"- [`repeats`](https://example.com): {conclusion}"],
                )

    def test_only_a_night_whose_commit_has_the_tag_closes_the_issue(self):
        # With a depth of 0 the checkout fetches the tags too.
        self.assertEqual(self.JOBS["report"]["steps"][0]["with"]["fetch-depth"], 0)
        good = "nightly-good-2026-12-24"
        for change in ({}, {"tag": good, "event": "workflow_dispatch"}):
            self.assertIn("The issue stays as it is", self.report([], "success", **change))
        calls = self.dir / "calls"
        self.assertNotIn("issue ", calls.read_text())
        self.assertNotIn("stays as it is", self.report([], "success", tag=good))
        self.assertIn("issue close 7 ", calls.read_text())

    def test_a_night_that_chose_no_commit_is_reported(self):
        comment = self.report([], commit="")
        self.assertIn("did not get as far as choosing a commit", comment)
        self.assertIn("- `nightly-good` tag: `none`\n", comment)

    def test_the_report_names_the_tag_of_the_commit(self):
        # Also when a re-run skipped the tag job, or a job failed on the re-run.
        survivor = ["SURVIVED missed crates/fit/src/lib.rs:1:1: replace f with ()"]
        for log, conclusion, job in ((survivor, "success", "mutants (0/3)"),
                                     ([], "failure", "repeats")):
            with self.subTest(conclusion):
                self.assertIn("- `nightly-good` tag: `none`\n",
                              self.report(log, conclusion, job=job))
                self.assertIn("- `nightly-good` tag: `nightly-good-2026-12-24`\n",
                              self.report(log, conclusion, tag="nightly-good-2026-12-24", job=job))


if __name__ == "__main__":
    unittest.main()
