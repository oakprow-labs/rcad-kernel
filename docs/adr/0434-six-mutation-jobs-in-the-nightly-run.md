# 434. Six mutation jobs in the nightly run

Status: proposed, 2026-12-26.

## Context

The scheduled run 51934133303 checked 2738 mutants in three jobs of at most 300 minutes. Two finished in 204 and 216 minutes. The third, on a slower runner, was stopped at the limit, so the commit got no `nightly-good` tag. ADR 0422 says to add shards when one takes over 250 minutes.

## Decision

- Six shards, each with the same 300 minute limit. A runner about half as fast then still has room.
- The number of shards comes from the matrix (`strategy.job-total`), so that the job names and the command cannot disagree.

## Rejected

- A limit of 360 minutes, the most that [GitHub allows](https://docs.github.com/en/actions/reference/limits). It gains one hour once, and the work grows with each release.
- Letting a job that runs out of time pass. Mutants would go unchecked and the tag would say less (the author's own).

## Consequences

- Each extra job pays for its own setup and first test run, about 5 minutes.
- It counts only once the file is on `main`, which the scheduled run reads.

Revisit: a shard takes over 250 minutes again; add to the list of shards in `.github/workflows/nightly.yml`. Cheap.

## Sources

- https://github.com/oakprow-labs/rcad-kernel/actions/runs/51934133303
- docs/adr/0422-optimise-lower-crates-for-mutation-checks.md

Edit (2026-12-27): PR #464. Six jobs were not enough either: a run by hand of 3989 mutants ([run 52140570764](https://github.com/oakprow-labs/rcad-kernel/actions/runs/52140570764)) was cut off in all six. There are now twelve.
