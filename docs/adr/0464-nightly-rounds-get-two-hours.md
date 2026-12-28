# 464. The nightly rounds of the suite get two hours, and the mutation checks twelve jobs

Status: proposed, 2026-12-27.

## Context

The nightly run repeats the whole suite ten times to find flaky tests (docs/adr/0398-the-suite-passes-ten-times-each-night.md). On 2026-12-27 its first scheduled run was cut off at its limit of 45 minutes. Nine rounds of 6,775 tests had passed, each in 281 to 288 seconds, and the build had taken 2 minutes. All ten would have taken about 50. On 2026-12-24 a round took about a minute.

The mutation checks were cut off too. On `main` three jobs had 1,234 mutants each. A run by hand with the six jobs of ADR 0434 had 3,989 mutants in all, and none of the six finished in 5 hours.

## Decision

The limit of the `repeats` job is 120 minutes. After the build that leaves more than 11 minutes for each round.

The mutation checks run in twelve jobs, each with its limit of 300 minutes.

## Rejected

- Fewer rounds. A rare failure would be seen less often. The author's own.
- Two jobs of five rounds. The report adds up failures out of ten from one log, and the mutation checks mostly end later anyway. ADR 0398 names it as an option.
- No limit of its own. GitHub's default is six hours, so a job that hangs would hold the night up for that long.
- Twenty mutation jobs. GitHub's free plan runs at most twenty jobs at a time, so every pull request would wait for hours. The author's own.

## Consequences

- GitHub runs the schedule with the workflow file on `main`, so the limit and the twelve jobs count from the next release on. Until then the suite has to finish ten rounds in 45 minutes.
- nextest stops a test that hangs after 10 minutes in each round. If one hangs in every round, the job still ends in time, with the count, as long as the test starts within the first minute and a half or so of a round. If it starts later, the job can reach its limit first and end without the count.
  Revisit: if a round comes near 10 minutes; split the rounds over two jobs. Cheap.
- With twelve jobs, a night leaves room for about eight others at the same time, and for fewer while its sweeps and rounds run, so checks of pull requests can wait while it runs.
  Revisit: if that gets in the way; use fewer jobs once a night covers one day's work. Cheap.
- The number of jobs was not tried on a full backlog before this was written.
  Revisit: if a job takes over 250 minutes; add jobs. Cheap.

Sources: [run 52095480556](https://github.com/oakprow-labs/rcad-kernel/actions/runs/52095480556); GitHub Docs, [workflow syntax](https://docs.github.com/en/actions/reference/workflows-and-actions/workflow-syntax) (`timeout-minutes`, default 360) and [limits of Actions](https://docs.github.com/en/actions/reference/limits) (jobs at the same time).

Edit (2026-12-28): PR #PRNUM. Twelve jobs were tried on a full backlog of 4,110 mutants ([run 52180691768](https://github.com/oakprow-labs/rcad-kernel/actions/runs/52180691768)): nine finished, in 3 to 5 hours, and three were cut off at 5. The ten rounds passed in 40 minutes. There are now sixteen jobs.
