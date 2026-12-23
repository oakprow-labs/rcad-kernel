## PR #353 — 2026-12-21

P5-16, part 2: a circle or ellipse against a cylinder is solved in `crates/intersect` (`curve_surface/cylinder.rs`, `trig.rs`). The placeholder test `a_circle_with_a_cylinder_is_not_solved_yet` is removed with GP's approval. Rejected: keeping it renamed for another unsupported pair, since `a_curve_that_is_not_a_line_circle_or_ellipse_is_unsupported` already covers the error.
Known limits are in docs/enhancements.md.

Edit (2026-12-21): after an independent review, two rules of the solver changed.

- An exact zero has no sign. `sign_changes` in `trig.rs` passes over a cut where the function is exactly zero and looks between the cuts on either side; before, the sign change was lost, and an ellipse with a flat peak could come back `Empty` though it crossed the cylinder twice. Rejected (the author's own): counting zero as positive, which makes a touch of zero from below into two roots.
- A stretch that stays under the tolerance is judged as a whole, by the sides the curve is on before and after it: opposite sides give one `Transversal` at the middle root, the same side gives one `Tangent` at the stationary point furthest towards the carrier or past it. So a cylinder that osculates an ellipse is one crossing, and a flat peak whose stationary points split is one touch. Where an end of the curve cuts the stretch, only the roots inside the domain count, and the rule for ends in PR-322 applies to what is left. Rejected (the author's own): one `Tangent` for each stationary point under the tolerance, the first version, which reported a crossing as two touches and broke the parity that inside and outside tests need; and merging points by their distance from each other, which cannot tell a crossing from a touch.

Revisit: if P5-22 needs every root of such a stretch; change `meeting` in `cylinder.rs`. It is a change of behaviour for callers but not of any type.

Sources: PR-322.md (the merge rule and the rule for ends); docs/design.md, "Dynamic range"; `crates/intersect/src/curve_surface/trig.rs` (`sign_changes`), `cylinder.rs` (`meetings`, `meeting`); tests in `crates/intersect/tests/curve_conic_cylinder_flat.rs`. No other kernel's code was read.

Edit (2026-12-23): PR #PRNUM changes how the part of a stretch that an end of the curve cuts short is judged. A whole stretch is judged as before. For the part inside the domain, in this order:
- If the whole stretch is a touch (the curve is on the same side before and after it) and its nearest approach, the stationary point furthest towards the carrier or past it, is on the part, the part is one `Tangent` there.
- Otherwise, if the curve crosses the carrier an odd number of times on the part, it is one `Transversal` at the middle root.
- Otherwise it is one `Tangent` at the stationary point on the part that is furthest towards the carrier or past it, from the side the curve is on before the whole stretch if that is a touch, even if the part starts past the wall, and from the side it is on at the start of the part if the stretch is a crossing. A part with no stationary point has no point but the end.

Edit (2026-12-23): before PR #PRNUM, any stationary point on the part of a touch made it a `Tangent`, even if the curve came nearer past the end, and otherwise an even number of roots gave no point. That was left to the end, which now may be off the patch and then stands for nothing (docs/adr/0322-curve-surface-intersection-is-one-function.md, its edit of the same date). The seam of a closed curve cuts nothing short: the parts on its two sides are judged as one. The code is `meeting` in `crates/intersect/src/curve_surface/cylinder.rs`.
