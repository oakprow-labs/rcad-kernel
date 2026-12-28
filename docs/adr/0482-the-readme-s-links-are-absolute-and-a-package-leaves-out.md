# 482. The README's links are absolute, and a package leaves out what it cannot build

Status: accepted, 2026-12-28.

## Context

The nine published packages carry the root `README.md`. None carried `NOTICE`, the README's relative links did not work from a package page, and `rcad-topology` declared an example that needs `test-bodies`, which is never published.

## Decision

- Each published crate's folder links to the root `NOTICE`, as it does to `LICENSE`.
- Every link in the README is absolute, to `main`. Pictures load from `raw.githubusercontent.com`.
- `rcad-topology` leaves `examples/make_bodies.rs` and `examples/shared/bodies.rs` out of its package.

## Rejected

- A separate README per crate: nine files to keep true, too much for a fix during a freeze. The author's own.
- Recording the example as a known limit only: `exclude` removes it cleanly. The author's own.
- Links to `HEAD` or to a version's tag: a tag would have to change at each release and does not exist before it. The author's own.

## Consequences

Read on another branch, the README shows the pages and pictures of `main`. A file that is new on a branch has no working link until it reaches `main`; the tests check only that it exists in the checkout.

Revisit: a crate gets its own README; the links would go back to relative in the root one, in `README.md` and `crates/topology/tests/package_contents.rs`.

## Sources

`docs/RELEASING.md`, `docs/readme-guide.md`, `crates/topology/tests/package_contents.rs`.
