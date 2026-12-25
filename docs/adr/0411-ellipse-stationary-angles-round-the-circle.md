# 411. Search an ellipse's stationary angles round the circle, with no end at TAU

Status: accepted, 2026-12-25.

## Context

`Ellipse::nearest_point` found the roots of the slope of the distance by changes of sign over `[0, TAU]`. The `f64` `TAU` is about 2.4e-16 short of a turn. A root in that gap, or within rounding below angle 0, had a positive slope at 0 and a negative one at `TAU`, so it was lost, and an arc holding angle 0 inside it got a far point.

## Decision

- The grid cells and the monotone pieces between the extrema of the slope close up round the circle. The last of each joins the first.
- A cell or piece that holds angle 0 is searched at negative and positive angles about 0, where an `f64` resolves a rounding error. A piece across 0 is split there, so a point exactly on the axis keeps the root 0.
- The slope is evaluated once at each extremum and both neighbouring pieces use that sign. `bisect` takes the sign at its lower end from the caller, so shifting a piece by a turn cannot change it.

The other searches in `geometry` do not have this loss: the grid-line crossings in `boundary.rs` are bracketed between real domain ends; the torus `axis_distances`, the circle, cone, sphere and torus bounding-box peaks and the circle, cylinder, cone, sphere and torus `nearest_point` use closed-form angles plus the domain ends; `side.rs` retries derivative orders and searches for no root. Other crates were not examined.

## Rejected

- Adding angle 0 (or the four quarter angles) to the candidates: it fixes the reported point, not a root near the seam that is not exactly at a quarter angle. The author's own.
- Widening the search past `TAU` by a small margin: the margin would be a new threshold, and angles near `TAU` resolve only to about 9e-16. The author's own.
- Moving the seam to another angle, such as `[-PI, PI]`: it moves the same loss to that angle. The author's own.
- Solving the quartic in closed form: a larger change that this loss does not need. It remains an option in docs/enhancements.md for the missed pair near a cusp.

## Consequences

- On a full-turn domain, a foot just below angle 0 is reported as `TAU` or just under it, not as the start. The point and distance are the same.
- The piece that closes the circle is searched last, not first, so in an exact tie between two feet the other one may be chosen. This needs a tolerance below rounding, such as `f64::MIN_POSITIVE`; the distance is the same.
- The limit of the 64-cell grid near an evolute cusp is unchanged.

Revisit: if the stationary points are solved in closed form; `stationary_angles` in crates/geometry/src/nearest_point.rs would be replaced, and crates/geometry/tests/nearest_point_seam.rs stays as its check. Cheap to reverse.

## Sources

- crates/geometry/src/nearest_point.rs (`stationary_angles`, `bisect`)
- crates/geometry/tests/nearest_point_seam.rs

