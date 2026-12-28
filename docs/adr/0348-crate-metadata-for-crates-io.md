## PR #348 — 2026-12-21

Crate metadata for crates.io readiness (GP asked for all three repositories). Added description, keywords, categories, repository and readme through the workspace; `publish = false` and all names unchanged. Rejected: adding `rust-version` now, since no older compiler was tried (author's own reasoning), and writing the README install section before the names are decided.
- Finding recorded for the rename decision: crates.io already holds `geometry`, `numeric`, `kernel`, `construct`, `fit`, `intersect` and `records` under other owners, so the current names cannot be published or even dry-run. A Cargo-only `rcad-*` rename (package names, dependency `package =` keys, `[lib] name`) needs no source change, plus path-only dev-dependencies to break the `geometry`/`shape-checks` cycle for cargo's publish ordering. Sources: crates.io index lookups on 2026-12-21; the dry-run result in a scratch copy.
  Revisit: the rename is GP's call; the cost is the Cargo manifests only, as above.

Edit (2026-12-28): PR #PRNUM does the rename ([ADR PRNUM](PRNUM-published-crates-are-named-rcad.md)). It costs more than the manifests, because the library names change too: the tests, examples and doctests of each crate name it `rcad_<crate>`.
