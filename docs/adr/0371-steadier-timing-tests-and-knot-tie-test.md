## PR #371 — 2026-12-23

Chosen: a timing-ratio test times one large body between two halves of 16 small ones, so that both sides last about as long, and passes or fails when 5 rounds agree (25 without debug assertions), with a limit of 23. Rejected (the author's own): the fastest of several interleaved runs at each size, as before, since a short run fits in a quiet moment that no long run fits in, and the ratio reached 33 under load; a wider limit, which moves towards the cubic 64; CPU time of the thread, which `std` does not offer, so it needs a dependency or `unsafe`; `#[ignore]`.
Revisit: either test fails on a busy machine with ratios near 23; change `LIMIT` or `MAJORITY` in crates/topology/tests/growth.rs. Cheap.

Chosen: the tie between two feet that only rounding lets through is tested through `NurbsSurface::nearest_point`, with two sheets creased by 2^-36 at a knot line. Rejected (the author's own): an inline test of `trusted()`, since the public API reaches it.

Sources: `assert_quadratic` in crates/topology/tests/growth.rs; `check_coincidence` in crates/topology/src/validate.rs; `trusted()` in crates/nurbs/src/nearest_point_surface.rs; `HALVINGS` in crates/topology/src/collapsed.rs and docs/decisions/PR-359.md; `meeting` in crates/intersect/src/curve_surface/cylinder.rs; the timing failures were first noted in [PR #368](https://github.com/oakprow-labs/rcad-kernel/pull/368).
