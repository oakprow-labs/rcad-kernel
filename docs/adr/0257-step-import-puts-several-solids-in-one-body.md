## PR #257 — 2026-12-15

Several `MANIFOLD_SOLID_BREP`s, or several `SHELL_BASED_SURFACE_MODEL`s, listed by one representation import as one body with a shell each, and export writes one item per shell. Rejected (author's own alternatives, no source): merging all pieces into one shell, which loses shell ids and the round trip; and importing each piece as its own body, which breaks the one-file-one-body API.
Revisit: if callers want each piece as its own body; add an import option. That is cheap and adds to the API without breaking it.

A shell used by two items, or twice in one item, is refused: the first gives `MultipleBodies`, the second `MultipleShells`. Rejected: reading the shell once silently, which hides a malformed file; and treating the second use as a second shell, which duplicates face ids.

A solid beside a sheet, or pieces held by different representations, stay `MultipleBodies`. Rejected: guessing how to group pieces across representations.

`ExportError::MultipleShells` is kept although export no longer returns it, because removing a public variant is breaking. Revisit: remove or deprecate it in the next release that makes breaking changes.

One surface model listing several distinct shells is accepted and imports as several shells. Export writes one item per shell, so such a file does not round-trip item for item.

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/257; plan task V2 at https://github.com/oakprow-labs/rcad-kernel/blob/6ef9fc304c506e005cbf60e5e97c003c7437878f/docs/plan.md?plain=1#L1250; crates/step/src/import/model.rs:197 (`MultipleBodies`); crates/step/src/import/model.rs:288 (`MultipleShells`); crates/step/src/error.rs:84 (`ExportError::MultipleShells`, kept and no longer returned); docs/design.md:630-631 (one shell per body until separate pieces have a mapping, the rule this changes); ISO 10303-42 (docs/design.md:1061, B-rep entity definitions). The rejected merge into one shell, import as separate bodies, silent single read, second-shell reading and cross-representation grouping are the author's own, no source.
