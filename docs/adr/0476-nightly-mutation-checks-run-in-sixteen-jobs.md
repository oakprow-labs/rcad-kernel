# 476. The nightly mutation checks run in sixteen jobs

Status: proposed, 2026-12-28. Updates ADR 0464.

## Context

ADR 0464 split the mutation checks over twelve jobs, untried on a full backlog. A run by hand then had 4,110 mutants, about 343 to a job. Nine jobs finished, in 3 to 5 hours. Three were cut off at their limit of 300 minutes. A mutant in `kernel` that no test catches takes about 9 minutes, because the whole suite of `kernel` runs for it.

## Decision

Sixteen jobs, each with its limit of 300 minutes. By the times of that run, the slowest then takes about 4 hours.

## Rejected

- A longer limit with twelve jobs. GitHub stops a job after 6 hours, so it adds an hour at most, and the three that were cut off had an unknown rest. The author's own.
- Twenty jobs. It is all that GitHub's free plan runs at a time. The author's own.
- Fewer mutants, or fewer tests for each. Less would be checked.

## Consequences

- While a night runs, at most four other jobs run beside it, and none while its sweeps and rounds run too. Checks of pull requests wait.
  Revisit: if that gets in the way once a night covers one day's work; use fewer jobs in `.github/workflows/nightly.yml`. Cheap.
- Like ADR 0464, it counts from the next release on, because the schedule uses the file on `main`.

Sources: [run 52180691768](https://github.com/oakprow-labs/rcad-kernel/actions/runs/52180691768); GitHub Docs, [limits of Actions](https://docs.github.com/en/actions/reference/limits).
