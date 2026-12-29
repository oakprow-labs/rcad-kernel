# 486. The documentation fix after release 9 is 0.9.1

Status: accepted, 2026-12-29.

## Context

The nine crates went out as 0.9.0 with a README that said none was released yet. A published version cannot be changed, so the package pages keep that text until a newer version is out. Since `v0.9.0` only documentation, workflows and the scripts of the workflows have changed.

## Decision

- The workspace version and the path dependencies on our own crates are 0.9.1.
- All nine crates get the new version together, as [ADR 0484](0484-later-versions-go-out-through-trusted-publishing-after-a.md) has it.
- The changelog lists 0.9.1 as a patch of release 9.

## Rejected

- Waiting for 0.10.0: the package pages would be wrong until then. The author's own.
- 0.10.0 now: release N is `0.N.0` ([ADR 0342](0342-release-6-is-0-6-0.md)), and no public API has changed. The author's own.

## Consequences

- This tags and publishes nothing.

Revisit: if code lands before the release; then the changelog section says so, or the version becomes 0.10.0. Cheap until the version is published.
