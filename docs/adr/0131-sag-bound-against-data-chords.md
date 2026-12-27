## PR #131 — 2026-12-13

Task 32, second part: the bound between points.
- The claim is two numbers: `max_residual`, exact at the data points, and a separate bound between them. The bound is against the chords of the data, since there is no source curve to measure against. Rejected: making the tolerance hold on the bound too, since a coarse sampling of a curved edge would then never meet any tolerance, whatever the fit.
  Revisit: if design.md's "convex-hull bound between them" is meant to be part of success; it is one line in the loop.
- The bound is the largest distance from a chord to the control points of the curve's Bezier pieces, found from blossoms by the de Boor triangle (Ramshaw, "Blossoms are polar forms", 1989; The NURBS Book, ch. 5), with weights as a weighted mean at each step. Rejected: the B-spline control polygon of the span, which is looser and mixes in data far from the interval; inserting knots in a copy of the curve until each piece is Bezier (`insert_knot`), which copies the curve for every insertion and can fail on weights far apart; and dense sampling, which is not a bound.
- Points at one parameter are replaced by their mean. Rejected: a chord for each of them, which has no meaning where the curve takes one value.
- The generic core is private and the two public functions are one for each point type. Rejected: a public function on rows, since no caller has rows for it and it needs the weights.

Edit (2026-12-13): the weights of a piece carry an exponent of their own, so any weights a curve can have give a right bound. Rejected: scaling them by one power of two, since they can be further apart than an `f64` holds; an error for such weights; and making the wide numbers of `nurbs` public.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/131; docs/design.md:515 (the convex-hull bound between the points); docs/design.md:1090-1091 (Piegl & Tiller, The NURBS Book, de Boor); crates/fit/src/sag.rs:34 (`curve_sag_bound`) and :50 (`curve_sag_bound_2d`); crates/fit/src/sag.rs:121-122 (de Boor recurrence, Ramshaw's blossom, as cited in the entry); crates/fit/src/sag.rs:191-195 (weights carry their own exponent); crates/nurbs/src/curve.rs:125 (`insert_knot`, the rejected route). The rejected options are the author's own, with no source.
