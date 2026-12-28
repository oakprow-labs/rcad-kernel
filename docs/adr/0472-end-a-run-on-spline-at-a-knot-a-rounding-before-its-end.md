# 472. End a run-on spline at a knot that is a rounding before its end

Status: accepted, 2026-12-28.

## Context

An arc of a closed curve can run past the end of the curve's domain. Its fitted splines are then cut in two, and the first part is joined on a turn later (`crates/kernel/src/arc_edges.rs`). Where the arc ends at a knot, rounding can put the end one or two ulps past the knot. A turn on, doubles are further apart, both become one number, and `join` refuses with `KnotsCollide`. The boolean then told `Unsolved` with no entities, for a plain oblique cut of a cylinder whose seam is at a knot of the p-curve on its wall. The knots are at fractions of a turn, so round angles meet it.

## Decision

- The part past the end stops at the first knot before its end that the join would move to the same number as the end, if there is one. `end_past_turn` uses the same sum as the join, and no tolerance.
- The edge keeps its range. The end of the spline moves by a rounding of its parameter.
- It holds for p-curves and for curves in space.

## Rejected

All are the author's own.

- Letting `NurbsCurve::join` drop a knot that collides: its documentation promises `KnotsCollide`, and other callers rely on every knot being kept.
- Taking every end within some distance of a knot as the knot: it needs a limit, and moves ends that work today.
- Moving the start of the ellipse away from the seam: the same meeting would happen at other angles.
- Trying again with a slightly turned operand: it changes what the caller gave.

## Consequences

- An end a few roundings past a knot that does not round onto it still leaves a very short knot span. The cuts tried there had the right volume.
- `split_sections_at` in `construct` can refuse a match point for the same reason. It is left as a typed error: docs/enhancements.md, "A match point a rounding past a knot can fail a loft".

Revisit: if a very short knot span is found to harm a later step; take an end within a few roundings of a knot as the knot, in `shapes_of` in `crates/kernel/src/arc_edges.rs`, where the range of the curve and both p-curves is set. Cheap, and no API changes.

Revisit: if `NurbsCurve2::join` comes to move knots by another formula; `end_past_turn` repeats the sum of `moved` in `crates/nurbs/src/join.rs` and has to change with it. The unit test in `crates/kernel/src/arc_edges/tests.rs` should show it.

## Sources

- crates/kernel/src/arc_edges.rs (`end_past_turn`, `across_end`, `curve_across_end`).
- crates/nurbs/src/join.rs (`moved`, `move_knots`).
- crates/construct/src/sections/smooth.rs (`start_parameter`), which takes a start near a knot as the knot.
- docs/adr/0442-split-faces-along-open-chains.md, which has the arcs run past the end of their curve.
