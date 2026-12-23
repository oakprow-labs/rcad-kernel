## PR #353 — 2026-12-21

P5-16, part 2: a circle or ellipse against a cylinder is solved in `crates/intersect` (`curve_surface/cylinder.rs`, `trig.rs`). The placeholder test `a_circle_with_a_cylinder_is_not_solved_yet` is removed with GP's approval. Rejected: keeping it renamed for another unsupported pair, since `a_curve_that_is_not_a_line_circle_or_ellipse_is_unsupported` already covers the error.
Known limits are in docs/enhancements.md.

Edit (2026-12-21): after an independent review, two rules of the solver changed.

- An exact zero has no sign. `sign_changes` in `trig.rs` passes over a cut where the function is exactly zero and looks between the cuts on either side; before, the sign change was lost, and an ellipse with a flat peak could come back `Empty` though it crossed the cylinder twice. Rejected (the author's own): counting zero as positive, which makes a touch of zero from below into two roots.
- A stretch that stays under the tolerance is judged as a whole, by the sides the curve is on before and after it: opposite sides give one `Transversal` at the middle root, the same side gives one `Tangent` at the stationary point furthest towards the carrier or past it. So a cylinder that osculates an ellipse is one crossing, and a flat peak whose stationary points split is one touch. Where an end of the curve cuts the stretch, only the roots inside the domain count, and the rule for ends in PR-322 applies to what is left. Rejected (the author's own): one `Tangent` for each stationary point under the tolerance, the first version, which reported a crossing as two touches and broke the parity that inside and outside tests need; and merging points by their distance from each other, which cannot tell a crossing from a touch.

Revisit: if P5-22 needs every root of such a stretch; change `meeting` in `cylinder.rs`. It is a change of behaviour for callers but not of any type.

Sources: PR-322.md (the merge rule and the rule for ends); docs/design.md, "Dynamic range"; `crates/intersect/src/curve_surface/trig.rs` (`sign_changes`), `cylinder.rs` (`meetings`, `meeting`); tests in `crates/intersect/tests/curve_conic_cylinder_flat.rs`. No other kernel's code was read.
