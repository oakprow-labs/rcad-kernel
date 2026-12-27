## PR #175 — 2026-12-13

P4-6, spline tests for `tangent_mismatch`. The spline sphere halves are exact rational quadratic patches, so the oracle is the closed-form sphere, not a fit; rejected fitted patches, whose own error would set the bound. Agreement with `find_surface_creases` uses a surface against itself across its creased knot line, so both measures see the same two one-sided normals.


Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/175; the spline sphere tests at crates/nurbs/tests/tangent_mismatch.rs:207 (`globe` at :233); `find_surface_creases` at crates/nurbs/src/crease.rs:224; `tangent_mismatch` at crates/geometry/src/tangent_mismatch.rs:146; rational B-spline surfaces at docs/design.md:462. The rejected fitted patches are the author's own, no source.
