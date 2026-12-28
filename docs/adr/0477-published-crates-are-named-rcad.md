# 477. The published crates are named rcad-<crate>

Status: proposed, 2026-12-28.

## Context

Several of the folder names belong to other owners on crates.io ([ADR 0348](0348-crate-metadata-for-crates-io.md)). The owner decided the names: package `rcad-<crate>`, library `rcad_<crate>`, for numeric, geometry, records, nurbs, topology, fit, construct, intersect and kernel. On 2026-12-28 crates.io answered 404 for all nine.

## Decision

- The folders stay. `[workspace.dependencies]` gives each crate its short name as an alias, so the source of dependents does not change. A crate's own tests, examples and doctests write `rcad_<crate>`.
- The nine set `publish = true`. The workspace default stays `false`, so test support and any new crate is unpublished unless set otherwise.
- `shape-checks` and `test-bodies` are named by path, without a version, so `cargo publish` leaves them out.
- `deny.toml` has a licence exception for each of the nine, and allows path dependencies without a version where cargo-deny permits them ([its docs](https://embarkstudios.github.io/cargo-deny/checks/bans/cfg.html)).
- The examples in README.md and docs/usage.md keep the short names for dependencies, with a note saying what a project outside the repository writes.
- Nothing is published.

## Rejected

- Keeping the library names short (`[lib] name = "geometry"` in package `rcad-geometry`). No source would change, but callers would get library names as general as `geometry`, `kernel` or `fit`, which can clash with other crates in their build.
- One single crate. It would need one name only, but gives up the layers that the crate boundaries enforce (the author's own reasoning).
- Renaming the folders to `rcad-<crate>`. It moves every file and breaks links in earlier decisions, for nothing a caller sees (the author's own reasoning).

## Consequences

- Callers write `rcad_kernel` instead of `kernel`.
- Changing a package name after the first publish means a new crate on crates.io.
- Some tests in a published package do not build from the package alone (docs/enhancements.md).
  Revisit: copied examples cause trouble, or the first publish is near; run README.md and docs/usage.md as doctests in a place that has no short names, and write `rcad_` throughout.
