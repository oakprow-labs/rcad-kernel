# 480. The nightly file went to main in a PR of its own

Status: accepted, 2026-12-28.

## Context

GitHub runs the nightly schedule with the file on `main`, on the head of `gpullela/dev`. After PR #477 renamed the crates on `gpullela/dev`, the sweeps of the file on `main` named packages that no longer exist. It also stopped the ten rounds of the suite at 45 minutes, and [run 52216826243](https://github.com/oakprow-labs/rcad-kernel/actions/runs/52216826243) needed 45 minutes and 25 seconds. So no scheduled night could pass. `main gate` asks for the `nightly-good-*` tag that only such a night makes, so nothing could get into `main`.

## Decision

- The owner merged PR #479 into `main`: `nightly.yml` as it is on `gpullela/dev`, and nothing else.
- He merged it before `main gate` had run; it could only fail, for want of the tag. `check` had failed: three tests in `main`'s `test_scripts.py` fit only the old file. The macOS and Ubuntu tests had not finished; they test the code of `main`, which the PR did not change.
- This is an exception for one PR. PRs into `main` still come from `gpullela/dev`.

## Rejected

- A `nightly-good` tag made by hand after a green run by hand. Scheduled nights would stay red until the release, and the tag would not come from the usual process.
- Taking the rename back until after the release. The 45-minute limit would still stop the night, and the crates could not be published with the release (the author's own).

## Consequences

- `check` is red on `main` until the next release brings the new crate names and script tests.
- Before a change of package names, or of the time the suite needs, lands on `gpullela/dev`, `main`'s `nightly.yml` has to be able to run it.
  Revisit: if this comes up again; the nightly could read its crate groups and limits from a file on `gpullela/dev`. Cheap, but it counts only from a release on.
