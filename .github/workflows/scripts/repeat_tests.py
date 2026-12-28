"""Runs the tests of the test files a pull request adds or changes ten more times.

A flaky test should show here, before the merge: the merge queue may skip its
own run. No file is started after BUDGET seconds; the log names every file that
was left out, and why.
"""

import pathlib
import subprocess
import sys
import time

COUNT = 10
BUDGET = 300
# The crate folders whose package has the folder's name. The others add "rcad-".
TEST_SUPPORT = ("shape-checks", "test-bodies")
# nextest's exit code when no test ran: all are ignored, or not for this system.
NO_TESTS_RUN = 4


def changed(status):
    """The crates' Rust files that the merged pull request added (A) or changed (M)."""
    done = subprocess.run(
        ["git", "diff", "--name-only", "--no-renames", "-z", f"--diff-filter={status}",
         "HEAD^1", "HEAD", "--", ":(glob)crates/*/tests/**/*.rs", ":(glob)crates/*/src/**/*.rs"],
        check=True, capture_output=True, text=True,
    )
    return done.stdout.split("\0")[:-1]


def filterset(path):
    """The nextest filter for the tests in a file, which its module path names."""
    _, crate, folder, *modules = path.removesuffix(".rs").split("/")
    if modules[-1] in ("main", "mod", "lib"):
        modules.pop()
    kind = {"tests": "test", "src": "lib"}[folder]
    prefix = "".join(f"(r#)?{module}::" for module in modules)
    package = crate if crate in TEST_SUPPORT else f"rcad-{crate}"
    return f"package(={package}) & kind({kind}) & test(/^{prefix}/)"


def run(path):
    print(f"::group::{COUNT} times: {path}", flush=True)
    done = subprocess.run(
        ["cargo", "nextest", "run", "--workspace", "--all-features", "--profile", "ci",
         "--stress-count", str(COUNT), "-E", filterset(path)]
    )
    print("::endgroup::", flush=True)
    return done.returncode


def repeat(paths, run, clock):
    """The files that failed, those where no test ran, and those the time did not allow."""
    start = clock()
    failed, idle, late = [], [], []
    for path in paths:
        if clock() - start >= BUDGET:
            late.append(path)
            continue
        code = run(path)
        if code == NO_TESTS_RUN:
            idle.append(path)
        elif code != 0:
            failed.append(path)
    return failed, idle, late


def main():
    paths = changed("A") + changed("M")
    tests = [path for path in paths if "#[test]" in pathlib.Path(path).read_text()]
    failed, idle, late = repeat(tests, run, time.monotonic)
    repeated = len(tests) - len(idle) - len(late)
    print(f"Repeated {COUNT} times: {repeated} of {len(tests)} test files.")
    for path in paths:
        if path not in tests:
            print(f"Not repeated, no test of its own: {path}")
    for path in idle:
        print(f"::warning::Not repeated, no test in it runs here: {path}")
    for path in late:
        print(f"::warning::Not repeated, the {BUDGET} s were used up: {path}")
    for path in failed:
        print(f"::error::The repeated run of {path} failed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
