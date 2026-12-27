"""Did the pull request's own CI run already pass on exactly these files?

A merge queue run asks this before it tests a merge. With proof, the step's
output `proof` is the link of that run, and the queue skips the tests. Any
doubt, error or timeout leaves the output empty, and the queue runs them all.

A pull request's run records what it tested in the name of its last job:
"tested tree <hash>", the git tree hash of the merge it checked out.
"""

import datetime
import json
import os
import subprocess

RECORD = "tested tree "
# The same files can give another result with a new stable Rust, runner image or
# dependency release (Cargo.lock is not in the repository).
MAX_AGE = datetime.timedelta(hours=6)


class Doubt(Exception):
    pass


def require(what, got, want):
    if got != want:
        raise Doubt(f"{what}: {got!r}, not {want!r}")


def proof(repo, head, tree, queue_run, now, api):
    """The link of the run that passed on `tree`; raises when in doubt."""
    runs = f"repos/{repo}/actions/workflows/ci.yml/runs"
    found = api(f"{runs}?event=pull_request&head_sha={head}&per_page=100")
    require("pull request runs on this head commit", found["total_count"], 1)
    run = found["workflow_runs"][0]
    require("repository", run["repository"]["full_name"], repo)
    require("repository of the branch", run["head_repository"]["full_name"], repo)
    require("workflow", run["path"], ".github/workflows/ci.yml")
    require("event", run["event"], "pull_request")
    require("head commit", run["head_sha"], head)
    require("status", run["status"], "completed")
    require("conclusion", run["conclusion"], "success")
    # A run that passed on a second attempt may have hidden a flaky test.
    require("attempt", run["run_attempt"], 1)
    age = now - datetime.datetime.fromisoformat(run["created_at"])
    if not datetime.timedelta(0) <= age <= MAX_AGE:
        raise Doubt(f"the run started {age} ago, and the limit is {MAX_AGE}")

    number = int(run["id"])
    listed = api(f"repos/{repo}/actions/runs/{number}/jobs?per_page=100")
    require("jobs listed", len(listed["jobs"]), listed["total_count"])
    records = [
        (job["name"], job["conclusion"])
        for job in listed["jobs"]
        if job["name"].startswith(RECORD)
    ]
    require("recorded files", records, [(RECORD + tree, "success")])

    # An earlier queue run on these files may have failed on a flaky test. This
    # looks at the last 100 queue runs.
    queued = [
        (run["id"], run["run_attempt"])
        for run in api(f"{runs}?event=merge_group&per_page=100")["workflow_runs"]
        if run["head_commit"]["tree_id"] == tree
    ]
    require("queue runs on these files, and their attempts", queued, [(queue_run, 1)])
    return f"https://github.com/{repo}/actions/runs/{number}"


def output_of(*command):
    done = subprocess.run(command, check=True, capture_output=True, text=True, timeout=20)
    return done.stdout


def main():
    # Fails unless this is one pull request's branch merged into the base.
    base, head = output_of("git", "rev-parse", "HEAD^@").split()
    require("first parent", base, os.environ["BASE_SHA"])
    link = proof(
        os.environ["GITHUB_REPOSITORY"],
        head,
        output_of("git", "rev-parse", "HEAD^{tree}").strip(),
        int(os.environ["GITHUB_RUN_ID"]),
        datetime.datetime.now(datetime.timezone.utc),
        lambda path: json.loads(output_of("gh", "api", path)),
    )
    with open(os.environ["GITHUB_OUTPUT"], "a") as output:
        output.write(f"proof={link}\n")
    print(f"::notice::Tests skipped: they passed on the same files in {link}")


if __name__ == "__main__":
    try:
        main()
    except Exception as why:
        print(f"::notice::Full test run, no proof: {type(why).__name__}: {why}")
