# 481. Release 9 is 0.9.0

Status: accepted, 2026-12-28.

## Context

Release N into `main` is `0.N.0` ([ADR 0342](0342-release-6-is-0-6-0.md)). Since release 8 the boolean became public and the crates were renamed `rcad-<crate>`.

## Decision

- The workspace version is 0.9.0, and so are the path dependencies on our own crates.
- The test count in `docs/STATUS.md` is read from the merge queue run of the frozen commit c0f68c20.
- Two stale entries of `docs/enhancements.md` are corrected in the release PR.

## Rejected

- 0.8.1: the release brings new public API and breaking changes, and patch numbers are for fixes between releases. The author's own.

## Consequences

- Nothing is tagged or published by this PR.

Revisit: if the owner numbers the release differently; change the workspace version, the path dependencies and the changelog heading before the release.
