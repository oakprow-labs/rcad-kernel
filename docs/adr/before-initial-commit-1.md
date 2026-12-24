## Before the initial commit (1) — 2026-09-13

Chose to nest crates under `crates/` rather than the repo root, and to
declare `version`/`edition`/`publish` once in `[workspace.package]` with
each crate inheriting via `.workspace = true`. Rejected declaring these
per-crate, which duplicates across the ~7 crates the workspace will
eventually hold.

`cargo-deny`'s `[licenses] private = { ignore = true }` does not exempt a
crate just for being a local workspace member — it keys off `publish =
false` in the crate's manifest. Set `publish = false` on `[workspace.package]`
explicitly rather than assuming workspace membership implies "private" to
the tool. Confirmed by installing `cargo-deny` locally and re-running
`cargo deny check licenses` before and after: the `private.ignore` setting
alone left all three crates failing as unlicensed.

Edit (2026-12-12): This entry is not about PR #11, which added 2D curves and
has its own entry below. It came with the repository's initial commit, before
PRs were numbered here.

Edit (2026-12-14): Retitled from "PR #11" to mark it as a decision from before the initial commit; the text above is unchanged.

