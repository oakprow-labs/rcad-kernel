## PR #330 — 2026-12-19

The next release into `main` is numbered Release 5, workspace version 0.5.0. Chosen because release 4 already merged to `main` as #277 on 2026-12-15 (its CHANGELOG section exists there), and the versions rule says Release N is `0.N.0`. Rejected: keeping 0.4.0 and calling this "Release 4 again" (two different states of `main` would share a number); a patch version 0.4.1 (it brings new API, and the plan's rule reserves patch numbers for fixes between releases). Revisit: if GP numbers it differently; change `[workspace.package] version` and the path-dependency requirements in the root and three crate `Cargo.toml` files, and the CHANGELOG heading.

The test count in STATUS.md is the sum of CI's nextest summary (4381) and the doctest results (82) on the development branch at ff59bf9, taken from the merge-queue run of #329; this PR changes no code.
