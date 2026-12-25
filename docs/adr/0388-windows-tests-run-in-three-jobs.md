# 388. Windows tests run in three jobs

Status: accepted, 2026-12-24.

## Context

PR #195 split the Windows tests into five jobs by crate group and added a step that kept Windows Defender off the build. In the runs of 2026-12-23 and 2026-12-24 the five jobs together took about 540 s of runner time per run, and the longest about 165 s. Each job spends about 35 s outside its tests, on setup, tools and cache. `fit` and `records` spend only 30 to 35 s on the tests themselves.

The owner asked for the Windows time to be looked at. No test may be dropped or run less often, and only GitHub's standard runners may be used. The workflow is a protected file, so the change is the owner's to approve with this PR.

## Decision

- **Three Windows jobs: `nurbs`, `construct` and `topology`.** `records` and `numeric` join the `nurbs` group, which already builds with the same crate features.
- **`fit` runs in the `nurbs` job, in a test step and a doctest step of its own.** Built together with the group, it would get `geometry` with its `serde` feature on, which it does not have today. The two steps run even when the group's tests fail, so `fit` still reports its own result.
- **One cargo command per step.** Windows steps run in PowerShell, which reports only the last command's exit code. Two commands in one step could hide a failure of the first.
- **The merged job keeps the name `nurbs`.** The name is part of the cache key, so `main`'s saved cache still matches.
- **The check that every crate is in a group counts a group only if its job has a test step and a doctest step for it.** Without that, crates listed under the new `alone` key could pass the check in a job that has no steps for them.
- **The Defender step is removed.** This reverses that part of PR #195. GitHub's Windows image already turns real-time scanning off and excludes both drives. The step took about 6 s per job.

## Rejected

- Two Windows jobs. PR #196 tried that on 2026-12-13 (commit 7772acbf) and undid it three minutes later (commit 57420802), because CI took 2:19 from start to end instead of 1:30. PR #195's table shows what set that time: the macOS tests, which the same commit had put in one job. That does not apply here, since macOS is not touched. The Windows times of the trial do count against two jobs. They used less runner time, 207 and 186 s in the two attempts, against 391, 358 and 364 s in the runs with five jobs before and after. But the longest Windows job took 121 and 96 s, against 96, 80 and 85 s. At today's size, two jobs would take about 190 s each even if split evenly (an estimate), longer than the longest of the five now. With three, `construct` is expected to stay the longest in most runs, so the wait does not grow in the median; worked out from 36 past runs, the merged job would be the longest in 3 to 9 of them, by at most 22 s.

The rest are the author's own.

- `fit` in the group's own command. It would build with a feature it does not have today.
- Two cargo commands in one step, for the exit code reason above.
- A new name for the merged job. No cache would match it until the next push to `main`.
- Moving `geometry` out of `construct` as well. Worked out from the job times of 38 past runs, it would change the longest job by a median of 0 to 1 s, and it saves no runner time.
- Keeping the Defender step in case the image changes. It costs time in every job, and its absence can only slow a build down, not fail it.

## Consequences

- Estimated saving: 85 to 110 s of runner time per run, 70 to 95 s from the jobs and about 17 s from the step. The wait for Windows gets about 6 s shorter. The PR's own runs show the real numbers.
- A compile error in the merged group's tests also hides the results of `records` and `numeric` in that Windows run. If a test in the group fails, their doctests are skipped too. They have none today.
  Revisit: if that hides failures in practice; give them steps of their own through the entry's `alone` key in .github/workflows/ci.yml. Cheap.
- `construct` is the longest Windows job.
  Revisit: if it becomes the slowest job of a run by much; move `geometry` into the `nurbs` group in .github/workflows/ci.yml. Cheap.
- The build relies on GitHub's image to keep the scanning off. Its Windows 11 Arm images cannot do that.
  Revisit: if the compile times of `construct` and `topology` jump, or `windows-latest` moves to another image; put the step back in .github/workflows/ci.yml. Cheap.
- Merge queue runs still save caches that no later run can read. docs/enhancements.md has the options.

Sources: job times and logs of the CI runs from 2026-12-23 06:29 to 2026-12-24 09:51 UTC, read through the GitHub API, for example [run 51559633954](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51559633954); [PR #195](https://github.com/oakprow-labs/rcad-kernel/pull/195) and [its decisions entry](0195-ci-runs-nextest-by-crate-group.md); [PR #196](https://github.com/oakprow-labs/rcad-kernel/pull/196); the trial, [commit 7772acbf](https://github.com/oakprow-labs/rcad-kernel/commit/7772acbf9ceec866f3f24fad6dc7693758a0741b) with [run 49187573928](https://github.com/oakprow-labs/rcad-kernel/actions/runs/49187573928) (two attempts), and [commit 57420802](https://github.com/oakprow-labs/rcad-kernel/commit/57420802c1d1a4ca8b1d9a5a886be726a83dbdff); the runs with five jobs around it, [49187019793](https://github.com/oakprow-labs/rcad-kernel/actions/runs/49187019793) (two attempts) and [49188047540](https://github.com/oakprow-labs/rcad-kernel/actions/runs/49188047540); the image's [Defender script](https://github.com/actions/runner-images/blob/main/images/windows/scripts/build/Configure-WindowsDefender.ps1) and [issue 14326](https://github.com/actions/runner-images/issues/14326), where the image's maintainers checked live Windows Server 2022 and 2025 runners; GitHub Docs, [workflow syntax](https://docs.github.com/en/actions/reference/workflows-and-actions/workflow-syntax) (exit codes in PowerShell steps) and [dependency caching](https://docs.github.com/en/actions/reference/workflows-and-actions/dependency-caching) (which runs can read a cache); [rust-cache](https://github.com/Swatinem/rust-cache/tree/d1527c8f67ef9af357290475d4af4b0fab8f12e0) (what the cache key contains).

Edit (2026-12-24): PR #394 measured the saving in the merge queue. In the first four queue runs with three Windows jobs, #388's own and the next three, those jobs took 384 to 456 s of runner time, with a median of 426 s. In the 14 queue runs before them on the same day that passed on the first attempt, the five jobs took 428 to 621 s, with a median of 541 s. That is about 115 s less per run; the estimate was 85 to 110 s. The longest Windows job did not get shorter: its median is about 168 s before and after. CI moved to Rust 1.101.0 that day, so the four runs after, but only one of the 14 before, had no saved cache. The five runs with five jobs that passed on that Rust release, one of the queue and four of pull requests, took 564 to 626 s. Four runs are few, so these are rough figures. Sources: job times through the GitHub API; after, runs [51687796033](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51687796033), [51687797478](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51687797478), [51688261213](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51688261213) and [51688427363](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51688427363); before, the queue runs from [51480323017](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51480323017) to [51644439438](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51644439438), and the pull request runs [51602806970](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51602806970), [51609222667](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51609222667), [51643807415](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51643807415) and [51664398442](https://github.com/oakprow-labs/rcad-kernel/actions/runs/51664398442).

Edit (2026-12-24): merge queue runs no longer save caches, and the entry in docs/enhancements.md is gone. See the decisions entry of PR #PRNUM.
