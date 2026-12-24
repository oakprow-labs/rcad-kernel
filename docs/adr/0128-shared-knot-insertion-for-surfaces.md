## PR #128 — 2026-12-13

Task 28, second PR: knots and constant-parameter curves of surfaces.
- Curves and surfaces insert knots through one function, which refines any number of control polygons on the same knots. Rejected: a second copy of the step for surfaces, which could drift from the curve's rules for clamping and weights.
- Weights are scaled by 2^52 over the whole net or not at all. Rejected: scaling each line of the net on its own, as for a lone curve, which changes the surface, since the lines are blended with each other's weights.
  Revisit: with PR #106's rule, if a limit on the weight ratio is set.
- A curve at a constant parameter is found by inserting the parameter until it has full multiplicity, and taking the control points there. Rejected: de Boor's algorithm on each line, returning its weight too. It touches only the rows that act, but is a second place for the clamping and scaling rules, which keep a flat patch flat and equal weights equal.
  Revisit: if these curves are made in a hot loop; cut each line to the rows that act first.
- At an end of the domain the curve is the side of the net, with nothing computed. Rejected: the same path as inside, since a knot cannot be inserted at an end.
- A collapsed side gives a curve that stays at one point. Rejected: an error, since the surface is valid there.
- Two methods for each operation, `_u` and `_v`. The curve methods are named for the parameter held constant. Rejected: one method with a direction argument, which needs a new public enum and reads worse where the direction is fixed.
  Revisit: if callers loop over both directions.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/128; the one shared knot-insertion function, crates/nurbs/src/insert.rs:45 (used by crates/nurbs/src/curve.rs:125 and crates/nurbs/src/surface.rs:162 and :169); Boehm's rule and de Boor's step, The NURBS Book ch. 5, at crates/nurbs/src/insert.rs:1-2, and Piegl & Tiller, The NURBS Book, docs/design.md:1090; whole-net 2^52 scaling, crates/nurbs/src/insert.rs:8 and :41 and crates/nurbs/src/surface.rs:153; `curve_at_u` and `curve_at_v`, crates/nurbs/src/surface.rs:186 and :193, with the end and collapsed-side rules at :177-181. The rejected options are the author's own, with no source.
