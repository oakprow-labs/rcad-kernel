# 451. Main merged back after 0.8.0

Status: accepted, 2026-12-27.

## Context

`main` took release 0.8.0 from `gpullela/dev` by a merge commit (#450), which is not on `gpullela/dev`.

## Decision

The branch for this pull request starts at `main`, which already holds all of `gpullela/dev`. No file differs, so there was nothing to resolve.

## Rejected

Leaving the merge commit out of `gpullela/dev`: the next release would then list it as a commit that dev does not have.

## Consequences

The freeze for 0.8.0 ends when this is in.

Revisit: if releases stop using merge commits; the step then falls away.
