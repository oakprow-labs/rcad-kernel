# 398. The nightly run repeats the whole suite ten times

Status: accepted, 2026-12-24.

## Context

Since #394, the merge queue can skip its tests when the pull request's own run passed on the same files. A pull request repeats only the tests of the files it adds or changes. So an old test that becomes flaky because other code changed gets fewer chances to show. The owner asked how to skip the queue's tests and still catch flaky ones.

Queue runs also saved cargo caches that no later run could read. On 2026-12-24 they were 4.4 of the repository's 10.9 GB, and GitHub's limit is 10 GB.

The workflows are protected files, so these changes are the owner's to approve with this PR.

## Decision

- **A new nightly job, `repeats`, runs the whole suite ten times** with nextest's `--stress-count`, on the commit that the other nightly jobs test. The command and the build settings are those of the Linux job in CI. There are no retries, and one failure in any round fails the job. Doctests are not repeated, and a night with nothing new since the last good one runs nothing.
- **The `nightly-good` tag needs this job.** So one failure holds back the next PR into `main` until a later night passes. That night sets the tag whether or not the test was fixed.
- **Only the first attempt of a scheduled night can set the tag.** A re-run of the failed jobs keeps the event and the branch of the night, so until now it could set the tag the same day, after a flaky test had passed on the second try. The report closes the nightly issue only when the commit has its tag. It looks for the tag itself.
- **The log ends with each failed test and how often it failed.** The job counts them from what nextest prints, and fails if it finds one, whatever nextest's exit code is. Before 0.9.148, nextest gave 0 when only an earlier round had failed.
- **It is one job, with a limit of 45 minutes.** Ten rounds and the build take about 13 minutes by CI's times. In four of the five nights so far the mutation checks took over an hour, so two jobs would not end the night sooner.
- **It has no cache step.** The two runs measured without a cache built in 100 and 104 s. The 37 with one took 62 to 104 s, and the last 17 of them 85 s on average. The two had no cache because they were on a new Rust release.
- **Tests in .github/workflows/scripts/test_scripts.py cover the lines of nightly.yml that lead to a tag**, the older ones too. They run the shell code of the steps with made-up tools.
- **Merge queue runs save no caches.** They can still restore those of `main`, which fit only the Rust release they were made with.

## Rejected

- Saving caches only on `main`. It frees the most space, but a second push to a pull request would no longer find the cache of the first. From the entry of PR #388 in docs/enhancements.md, which this PR takes out.
- Leaving the caches as they were. Over the limit, GitHub deletes the caches that were read longest ago, and those can be `main`'s. From the same entry.

The rest are the author's own.

- Reporting a flaky test without holding back the tag. It could then reach a release with nobody having looked at it.
- Letting a re-run set the tag when `repeats` had passed on the first attempt and another job was run again. It would save a day after a broken runner. But the sweeps run the tests as well, so a flaky one could still get through there.
- Taking the result of the `tag` job for the report, as proof that the commit has its tag. Running one job of a tagged night again skips the `tag` job, and the report would then say that there is no tag.
- Holding back the tag until a named flaky test is fixed. It needs a list of open failures that outlives the night, and a person to clear it. docs/enhancements.md has it as an option.
- nextest's retries, which mark a test as flaky and let the run pass. They only see a test that fails in the one normal run.
- Two jobs of five rounds. They would end a night without code changes about 5 minutes sooner, and build everything twice.
- Repeating the suite on Windows and 32-bit Linux as well. No queue run from 2026-12-15 to 2026-12-24 failed on a test there. docs/enhancements.md has it as an option.
- Reading the failures from nextest's JUnit file or JSON output. The JUnit file covers repeated runs, but the job would need a nextest config of its own, as the sweeps have, and a script to read the XML. It was not tried. The JSON output is experimental.
- Putting the counting code in a script file. The night takes its workflow from `main` and its files from `gpullela/dev`, so the two could be of different versions.

## Consequences

- GitHub runs the schedule with the workflow file on `main`, so the job starts with the first night after the next release.
- A failure in the ten rounds holds up a release by at least a day, but not until the test is fixed. A test that fails once in 100 runs passes the next night about nine times in ten, and the commit then gets its tag. So someone has to act on the report.
  Revisit: if a flaky test reaches a release this way; let the `tag` job in .github/workflows/nightly.yml wait until the issues of known flaky tests are closed. docs/enhancements.md has this and another option. Cheap.
  Revisit: if a harmless test holds up releases often; take `repeats` out of the list and the condition of the `tag` job in .github/workflows/nightly.yml. Cheap.
- A night that fails for another reason, such as a broken runner, also costs a day, because a re-run sets no tag.
  Revisit: if that happens often; take `github.run_attempt == 1` out of the condition of the `tag` job in .github/workflows/nightly.yml. Cheap.
- A test that fails once in 100 runs shows in about one night in ten.
  Revisit: if a flaky test reaches CI after quiet nights; raise `--stress-count` in the `repeats` job. Each round adds about a minute. Cheap.
- The slowest round in the last 39 pull request runs would make the job about 27 minutes long.
  Revisit: if it comes near 45 minutes; raise the limit, or split the rounds over two jobs. Cheap.
- nextest stops a test that hangs after 10 minutes in each round. If one hangs in about four rounds or more, the job reaches its 45 minutes first and ends without the count. The tag is still held back, and nextest's own `TIMEOUT` lines are in the log.
- The names in the last lines depend on the form of nextest's output. If that changes, a failure still fails the job, and nextest's own lines still name the test.
  Revisit: if a failed night names no test in its last lines; change the pattern in the `repeats` job. Cheap.
- The nightly report is posted only when the repository variable `NIGHTLY_ISSUE` is set. It was not on any of the first five nights, and the report job failed each time. The names are then only in the run's log, and the first ten on its page.
- After a new Rust release, queue runs build without a cache until the next push to `main`. That is so since CI moved to Rust 1.101.0 on 2026-12-24, by the logs of the eight queue runs from then to 2026-12-25 05:00 UTC. It would be the same without this PR, because no later run could read what a queue run saved.
- A new crate must be added to the sweeps in .github/workflows/nightly.yml, a protected file, or the `check` job fails. CI's own test groups already have that rule.
  Revisit: if it gets in the way of new crates; take the list of crates out of the test of the sweeps. The ten rounds run every crate anyway. Cheap.
- With the queue's caches gone, about 6.4 GB would be left, by the sizes of 2026-12-24.
  Revisit: if the total comes near 10 GB again; save caches only on `main`, through `save-if` in .github/workflows/ci.yml. Cheap.

Sources: the Linux job of 39 pull request runs of CI from 2026-12-21 to 2026-12-24, read through the GitHub API, for example [run 51602806970](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51602806970) (on Rust 1.101.0, no cache found in any of its 13 cache steps), [run 51609222667](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51609222667) (the other one without a cache) and [run 51590528158](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51590528158); the five nightly runs from 2026-12-20 to 2026-12-24, for example [run 51568301099](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51568301099); the cache lines in the logs of twelve queue runs, for example [run 51559633954](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51559633954) (before the new Rust release) and [run 51688261213](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51688261213) (after it); nextest, [stress tests](https://nexte.st/docs/features/stress-tests/), [changelog](https://nexte.st/changelog/) (0.9.148, exit code of stress runs), and the [source of 0.9.152](https://github.com/nextest-rs/nextest/tree/cargo-nextest-0.9.152) (form of the output); [rust-cache](https://github.com/Swatinem/rust-cache/tree/d1527c8f67ef9af357290475d4af4b0fab8f12e0) (`save-if`); GitHub Docs, [dependency caching](https://docs.github.com/en/actions/reference/workflows-and-actions/dependency-caching) (which runs can read a cache, the limit, what is deleted first), [re-running jobs](https://docs.github.com/en/actions/how-tos/manage-workflow-runs/re-run-workflows-and-jobs) (a re-run keeps the branch and runs the dependent jobs again), [contexts](https://docs.github.com/en/actions/reference/workflows-and-actions/contexts) (`github.run_attempt`) and [events](https://docs.github.com/en/actions/reference/workflows-and-actions/events-that-trigger-workflows) (the schedule runs on the default branch); a queue run that kept its event on the second attempt, [run 51534906336](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51534906336); GitHub community, [discussion 26680](https://github.com/orgs/community/discussions/26680) (at most ten error lines of a step on the page).

Edit (2026-12-26): PR #430. The report no longer reads `NIGHTLY_ISSUE`. It finds the issue that it opened itself, and opens one on a bad night if there is none. So what Consequences says about the variable no longer holds once this change is on `main`.

Edit (2026-12-27): PR #464. A round has grown from about one minute to almost five, so ten rounds no longer fit in 45 minutes. The limit of the `repeats` job is now 120 minutes. The times in Decision and Consequences are those of 2026-12-24. The new limit counts once this change is on `main`.
