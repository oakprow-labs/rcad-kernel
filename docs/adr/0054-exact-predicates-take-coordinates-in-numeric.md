## PR #54 — 2026-12-12

Phase 2's exact decisions are new functions in `numeric` that take
coordinates: orientation, and vertex coincidence. `Tolerance`'s helpers stay
`f64` for tolerant modeling. Rejected: `Tolerance` as the only seam for
exactness, because its helpers receive values already rounded. Extent,
parallel-axes and full-turn checks stay tolerant on purpose.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/54; docs/design.md:340-358 (exact orientation and vertex coincidence, Shewchuk filter and expansion stages); docs/design.md:372-377 (`Tolerance` helpers stay `f64`, rejected `Tolerance` as the only seam); docs/design.md:1072 (Shewchuk citation); crates/numeric/src/orientation.rs:66 `orient2d` and :103 `orient3d`; crates/numeric/src/coincidence.rs:37 `coincident`; crates/numeric/src/tolerance.rs:144 `is_zero` and :164 `is_parallel`
