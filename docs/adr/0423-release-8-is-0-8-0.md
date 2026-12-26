# 423. Release 8 is 0.8.0

Status: accepted, 2026-12-26.

## Context

Release N into `main` is `0.N.0` ([ADR 0342](0342-release-6-is-0-6-0.md)). Since release 7, tasks were finished that `docs/PROGRESS.md` and the README still showed as missing. The stress test of the frozen commit 3636ad5a found two limits that no entry recorded.

## Decision

- The workspace version is 0.8.0.
- `docs/PROGRESS.md`, its maps and the README's generated parts are brought up to date in the release PR.
- The two limits go into `docs/enhancements.md` and are not fixed before the release: neither is a wrong answer for an ordinary body.

## Rejected

Both alternatives are the author's own.

- 0.7.1: the release brings new public API, stricter checks and a licence change, and patch numbers are for fixes between releases.
- Fixing the two limits during the freeze: the changed code would need its stress test again, for cases that are rare.

## Consequences

- An outer loop with arcs can still take a hole that lies outside it, and the solid passes the checks. ADR 0395 and `docs/enhancements.md` say so.

Revisit: if the owner numbers the release differently; change the workspace version, the path dependencies and the changelog heading before the release.
