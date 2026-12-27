## PR #173 — 2026-12-13

P4-6 `tangent_mismatch`.
- The gap is taken at equal path parameter; rejected nearest point, which needs phase 5's search and hides paths that disagree.
- A gap is measured, never an error; rejected task 29's `BoundaryGap` below the tolerance, which would make the figure useless where it is wanted (patches moved apart).
- A sample with an undefined normal is left out of the angle only and counted in `skipped`; its gap counts. Rejected: leaving it out of both, which hides a gap at a pole or apex. plan.md says only "left out and counted", so this is our reading of it.
- A path with no direction is compared, not skipped as in task 29; the angle does not use the path's direction.
- Normal sense comes from the interior sides, b flipped when `a.interior == b.interior`; rejected flipping when the dot product is negative, which calls a fold smooth.
- The angle is `atan2(|n_a x n_b|, n_a . n_b)` on unit normals; rejected `acos`, which gives 0 for 1e-11 and loses accuracy near pi.
- The sampler of task 29 is shared (`pub(crate)`, derivative order an argument: 1 here, 2 for task 29); rejected copying it, and asking for order 2, which fails where only a second derivative overflows.
- One function returns both numbers; rejected two functions, which would sample twice and could disagree.
Revisit (undefined normals): if a consumer needs `compared` to mean the same for the gap and the angle; change `tangent_mismatch` in crates/geometry/src/tangent_mismatch.rs to count gap samples apart, and the tests that check `compared + skipped`. Cheap.
Revisit (names): `tangent_mismatch` and `TangentMismatch` are provisional until the owner confirms them; renaming touches lib.rs, the module, the tests, usage.md and STATUS.md. Cheap before a release, breaking after.

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/173; `tangent_mismatch` at crates/geometry/src/tangent_mismatch.rs:146; `skipped` at :172; the `a.interior == b.interior` flip at :178; the `atan2` angle at :183; the shared sampler `for_each_sample` with an order argument at crates/geometry/src/boundary.rs:453, called with order 2 by `curvature_mismatch` at :181; task 29 at docs/plan.md:424 and P4-6 at docs/plan.md:1400, whose wording "left out and counted" the entry quotes. The rejected nearest point, `acos`, flipping on a negative dot product, copying the sampler, two functions, and order 2 are the author's own, no source.
