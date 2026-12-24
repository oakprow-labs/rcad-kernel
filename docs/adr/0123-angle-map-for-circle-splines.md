## PR #123 — 2026-12-13

Task P4-1, first half.
- The parameter of a circle's spline is the spline's, and `AngleMap` gives the angle. Rejected: keeping the angle, which no rational curve can do; and converting one curve of an edge alone, which leaves its p-curves up to 0.016 rad away (0.8 mm at 50 mm radius).
  Revisit: never for exact splines.
- Equal arcs, at most four. Rejected: quarter turns and a remainder, which makes the arcs unequal, so that the map's first derivative jumps at the last join, and can leave a sliver; and three arcs a turn, or degree 5 for a full turn, against the plan's quarter-turn rule.
  Revisit: if fewer knots are wanted on lofted circles.
- A full turn closes to rounding, not bit for bit. Rejected: copying the first control point to the last, which needs a rule for what a full turn is and makes the end differ from `Circle::evaluate`.
  Revisit: P4-2 or P4-9, if either needs exact closure.
- The corner of an arc comes from its two end directions, and the map is measured from the nearer join. Rejected: the middle angle, which rounds to a coarser grid and moved the radius by 346 EPSILON at 8185 rad (2 now); and the bisector form of the map, which loses all digits beside a join.
- `AngleMap` is a small `Copy` type with both directions as methods, and `joins()` is public. Rejected: two free functions taking a range, which must check on each call that it is at most a turn, and `geometry` keeps that check private.
  Revisit: when G3 adds `from_ellipse`.
- The map is only once differentiable at an interior join. The fit in P4-26a needs a break at each, and S7's bound on the second derivative must be taken arc by arc. No plan change is needed.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/123; docs/plan.md:1329-1334 (P4-1, quarter-turn rule at 1334); crates/nurbs/src/analytic.rs:69 `from_circle`; crates/nurbs/src/angle_map.rs:26 `AngleMap`, :66 `joins`, :75 `angle_at`, :98 `parameter_at`; crates/geometry/src/circle.rs:107 `Circle::evaluate` (the end the full-turn closure must not differ from); crates/geometry/src/parameter_range.rs:61 `check_at_most_full_turn` (private to the crate); docs/plan.md:890 and :900 (P4-26a and S7, the fit); docs/plan.md:945 (G3, `from_ellipse`); docs/plan.md:1346 (P4-2) and :1448 (P4-9), the closure revisit. The rejected options are the author's own, with no source.
