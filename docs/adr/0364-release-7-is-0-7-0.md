## PR #364 — 2026-12-22

The next release into `main` is numbered Release 7, workspace version 0.7.0, following the rule that Release N is `0.N.0` ([PR-342](0342-release-6-is-0-6-0.md)). Rejected: 0.6.1, because the release brings new public API and one breaking change (`HalfEdgeRecord` gains `collapsed_side`, [PR-362](0362-save-markers-on-halfedge-records.md)), and patch numbers are for fixes between releases. The STATUS.md test count is taken from this PR's own CI run, not carried forward.

`intersect` is listed as an existing crate in the README and usage.md, described only by what is public today: a curve with a plane or a cylinder, and the surface-surface result types. Rejected (author's own): naming the result checker, which lives in the crate's tests, and adding a doctest example to usage.md, which would need an `intersect` dev-dependency on `topology` in a docs-only change.

Revisit: if GP numbers the release differently, change `[workspace.package] version`, the path-dependency requirements and the CHANGELOG heading (cheap before the release). When surface-surface intersection is public or usage.md gets an `intersect` example, add the dev-dependency in `crates/topology/Cargo.toml` and extend the guide.

The licence sentence in `docs/design.md` and the header comment of `deny.toml` now match PolyForm Shield, in the wording proposed in [PR-361](https://github.com/oakprow-labs/rcad-kernel/pull/361). Both files are protected; GP approved the two edits on 2026-12-23. The allow list in `deny.toml` is unchanged. Rejected (author's own): a separate PR for them, which would cost another CI and queue run during the freeze.
