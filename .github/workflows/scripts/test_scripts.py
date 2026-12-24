"""Tests of the scripts in this folder and of the jobs that use them."""

import copy
import datetime
import json
import os
import pathlib
import subprocess
import sys
import tempfile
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
JOBS = yaml.safe_load((HERE.parent / "ci.yml").read_text())["jobs"]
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
            with self.subTest(path):
                self.assertEqual(
                    repeat_tests.filterset(path),
                    f"package(={crate}) & kind({kind}) & test(/^{module}/)",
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


if __name__ == "__main__":
    unittest.main()
