## PR #158 — 2026-12-13

P4-5 part 2, finding surface creases.
- A surface crease is the angle between one-sided unit normals, the largest over fixed samples. Rejected: the angle between one-sided `S_u`, which flags a pure shear of the parameters. Rejected: sampling only at knots or net corners, which misses a fold that dies out along the line. Rejected: adaptive refinement, whose answer depends on a stopping rule.
- Limit: a crease between samples is not seen; `CREASE_SAMPLES_PER_SPAN` (8) is public so the limit can be stated.
- An undefined normal skips its sample and is counted in `skipped`. Rejected: an error, since spline spheres and cones have poles on their break lines.
- The undefined rule is the shared `normal_is_undefined` with a caller-supplied `NormalScale`. Rejected: a private `16 EPS` rule on unit partials, which would disagree with task 29 and P4-6 near a pole.

Edit (2026-12-13): the rejected `S_u` angle is what design.md's "one-sided tangents" means for a surface; the owner kept one-sided normals. Detection is on `dyn Surface`, as for curves (PR #154). Rejected: `NurbsSurface` only, which surfaces stored as other types could not use. The limit of fixed samples is in enhancements.md.
Revisit: if a real crease is missed between samples; raising `CREASE_SAMPLES_PER_SPAN` is cheap and keeps the API, adaptive refinement changes results.

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/158; find_surface_creases in crates/nurbs/src/crease.rs:224 (CREASE_SAMPLES_PER_SPAN at :167, SurfaceCreases with skipped at :193-198, normal_is_undefined use at :237); trait Surface at crates/geometry/src/surface.rs:11 (dyn Surface); design.md "one-sided tangents" at docs/design.md:559 (the rejected S_u angle); the limit and the rejected adaptive refinement at docs/enhancements.md:1467 (A surface crease between samples, option 2); PR #154 at https://github.com/oakprow-labs/rcad-kernel/pull/154. The rejected knot-only sampling, error for poles, private EPS rule and NurbsSurface-only detection are the author's own, no source.
