# 394. The merge queue skips tests that passed on the same files

Status: accepted, 2026-12-24.

## Context

The merge queue tests every pull request again, merged with `gpullela/dev`. Often nothing else has landed in between, and the queue tests exactly the files that the pull request's own run has just passed. Of the 114 queue runs from 2026-12-15 to 2026-12-24, 10:00 UTC, 24 failed, and none of them on a test.

The owner asked how to skip these runs and still catch a flaky test. The workflow is a protected file, so the change is the owner's to approve with this PR.

## Decision

- **The proof is a tree hash.** Git's tree hash covers the content of every file, the workflow file included. The same hash means the same code in the repository and the same list of jobs. It does not cover the Rust release, the runner image or the releases of dependencies, since `Cargo.lock` is not in the repository. The 6-hour limit is for those.
- **A pull request's run records the hash in the name of its last job, `tested tree <hash>`.** The job needs every job that the queue may skip, and `check`, `deny` and `dev gate`. GitHub skips a job when one it needs failed or was skipped, so a docs-only run records nothing.
- **The queue run looks the record up and skips the tests only when nothing is in doubt.** There must be exactly one pull request run for the head commit. It must be from this repository and workflow, have passed on its first attempt, have started at most 6 hours ago, and hold exactly one record, with the same hash. Every other case, an error included, is a full run.
- **`check`, `deny` and `dev gate` always run.** The gate accepts a skipped test job only in the queue and only with the link of the run, which it prints. `main gate` accepts no proof, and merges into `main` are always tested.
- **First attempts only, in the pull request and in the queue.** A run that passed on a re-run may have hidden a flaky test. The same goes for files that the queue has tested before: the queue looks at the tree hashes of its last 100 runs, and tests everything if one of them had the same files or if the run itself was started again. This does not catch everything: a new commit, even an empty one, starts at a first attempt again, so a flaky failure on the commit before it can be left behind.
- **The Linux job of a pull request runs the tests of each added or changed file ten more times**, with nextest's `--stress-count`. No file is started after 5 minutes, and the log names what was left out. A file with no test that can run on Linux is named in a warning too. A single failure fails the job.
- **The scripts and their tests are in `.github/workflows/scripts/`,** so that the rule on protected files covers them.

## Rejected

All of these are the author's own.

- An artifact that holds the hash. It gives the same trust as a job name, and it needs an upload step, storage and a time when it expires.
- A cache entry that holds the hash. A queue run can read caches only from its own branch, the base branch and `main`, so it cannot see one from the pull request.
- Comparing commit ids. The queue makes a new merge commit each time, so they never match.
- Working out from the run's time what `gpullela/dev` was then, with no record. It is a guess when two merges land close together.
- A signed record (GitHub's attestations). It is harder to fake, but it needs one more action and more write permissions. docs/enhancements.md has it as an option.
- Waiting in the queue for a pull request's run that is not finished. It makes the rule longer, and it is not needed when a pull request is queued after its whole run is green.
- Automatic retries for flaky tests. They turn a failure green and hide the fault.
- Repeating the whole suite ten times in every pull request. It would add about 11 minutes to each run. This belongs in the nightly run.

## Consequences

- Estimate: about 50 of those 114 queue runs would have skipped their tests. The lookup, run on GitHub's real answers with the record worked out from git, skipped 52. Measured: the jobs that a skip leaves out took 17 to 19 minutes of runner time in each of the first four queue runs with PR #388, and `dev gate` passed after a median of 202 seconds. With a skip, the estimate is about 70 seconds.
- A flaky test gets one run less before a merge. The repeats cover new and changed tests, not doctests, which nextest does not run, and not an old test that other code made flaky.
  Revisit: if a flaky test reaches `gpullela/dev`; remove the `proof` step of the `changes` job in .github/workflows/ci.yml, and every queue run is a full one again. Cheap.
- A pull request that goes into the queue again on the same files gets a full run, also when its first try stopped for a reason other than a test. That was 1 of the 114.
  Revisit: if that is common; count only earlier queue runs that failed on a test. Cheap.
- The 6 hours are a choice. In the runs measured, every pull request that met the other rules was queued well within it.
  Revisit: if a new release of Rust or of a dependency breaks `gpullela/dev` unnoticed, or if many runs are refused as too old; change `MAX_AGE` in .github/workflows/scripts/queue_proof.py. Cheap.
- The repeats are estimated at a median of 14 seconds per pull request, and at most about 2 minutes, over the last 30 merges.
  Revisit: if the log often names files that were left out; raise `BUDGET` in .github/workflows/scripts/repeat_tests.py. Cheap.
- A pull request that is queued while its Windows jobs still run gets a full queue run.
  Revisit: if that is common; let the lookup wait for the run. Cheap.
- Someone who can push branches could fake the record without a trace in the diff. docs/enhancements.md says how, and what would prevent it.
  Revisit: if someone who is not trusted with CI gets push access; sign the record, or turn the skip off.

Sources: queue and pull request runs of CI from 2026-12-14 to 2026-12-24, read through the GitHub API, for example [run 51559633954](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51559633954) (job times), the [CI run of commit 3d44b9d8](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51693175578) (the test names used to check the file filter), and the first four queue runs with PR #388, [51687796033](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51687796033), [51687797478](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51687797478), [51688261213](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51688261213) and [51688427363](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51688427363); GitHub Docs, [using jobs](https://docs.github.com/en/actions/how-tos/write-workflows/choose-what-workflows-do/use-jobs) (a job whose need was skipped is skipped), [contexts](https://docs.github.com/en/actions/reference/workflows-and-actions/contexts) (`needs` in a job's name), [workflows](https://docs.github.com/en/actions/concepts/workflows-and-actions/workflows) (a run uses the workflow file of its own commit), [events](https://docs.github.com/en/actions/reference/workflows-and-actions/events-that-trigger-workflows) (what a pull request run and a queue run check out), [workflow jobs API](https://docs.github.com/en/rest/actions/workflow-jobs), [check runs API](https://docs.github.com/en/rest/checks/runs), [dependency caching](https://docs.github.com/en/actions/reference/workflows-and-actions/dependency-caching) (which runs can read a cache) and [attestations](https://docs.github.com/en/actions/concepts/security/artifact-attestations); nextest, [stress tests](https://nexte.st/docs/features/stress-tests/) and [filtersets](https://nexte.st/docs/filtersets/reference/); [PR #208](https://github.com/oakprow-labs/rcad-kernel/pull/208) and [its decisions entry](0208-merge-queue-on-dev-branch.md).
