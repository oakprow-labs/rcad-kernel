# 470. The mutation checks build three more crates optimised

Status: accepted, 2026-12-27.

## Context

The nightly's mutation jobs were cut off at 5 hours on 2026-12-27, with three jobs and, in a run by hand, with six. A survivor in `intersect` took about 6 minutes, nearly all of it that crate's tests, which ran unoptimised. The times below were measured once on an 8-core Linux box without debug info: rebuilds in elapsed time, tests in CPU time.

## Decision

`.cargo/mutants.toml` builds `fit`, `intersect` and `construct` at `opt-level` 1 as well. Their own tests then take about a third of the CPU time. Each rebuild takes 4 to 6 seconds longer.

## Rejected

- `kernel` too. Its tests would take 282 seconds of CPU time in place of 406, but its rebuild 18 seconds in place of 5, once for each mutant. That the two cancel is an estimate: it rests on most mutants being caught early in the tests, and a survivor alone would be quicker with it. The author's own.
- Fewer tests for each mutant, or fewer mutants. Survivors would be missed. The author's own.
- A longer limit. GitHub ends a job after six hours in any case.

## Consequences

- The scheduled night reads this file from `gpullela/dev`, so it counts from the next night on, without a release.
- Whether a backlog fits still depends on its size and on the number of jobs.
  Revisit: if the jobs are cut off again; raise the number of jobs in .github/workflows/nightly.yml. Cheap.

Sources: [run 52095480556](https://github.com/oakprow-labs/rcad-kernel/actions/runs/52095480556), [run 52140570764](https://github.com/oakprow-labs/rcad-kernel/actions/runs/52140570764); GitHub Docs, [limits of Actions](https://docs.github.com/en/actions/reference/limits) (six hours for a job).
