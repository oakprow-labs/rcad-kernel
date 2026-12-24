## PR #258 — 2026-12-15

Nearest point is a set of inherent methods (`nearest_point`) on `Line`, `Circle`, `Ellipse`, `Plane` and `Cylinder`. Rejected: new required methods on the `Curve` and `Surface` traits, which would break implementors of released traits.
Revisit: if the traits gain default methods or are sealed, the methods could move there, and callers of the inherent methods keep working.

Results clamp to the shape's domain, and angles shift by whole turns into the domain given. Rejected (author's own alternative): an out-of-domain error, which is useless for a nearest query.

A point whose distance from an axis or centre is `<=` the linear tolerance returns `GeometryError::AmbiguousNearest`. So a point exactly at the tolerance is ambiguous. Rejected (author's own alternative): `<`.
Revisit: if the tolerance policy elsewhere settles on strict comparisons. That is cheap: one comparison and its boundary tests.

An ellipse point within the tolerance of the major axis and strictly inside the evolute segment (|x| < (a^2-b^2)/a), or at the centre, returns `AmbiguousNearest`, because two feet are equally near. Rejected (orchestrator's own alternative): the smaller parameter wins, which would hide a discontinuity from callers.

The ellipse finds every stationary point of the squared distance: sign changes of its derivative's derivative on a 64-cell grid, then bisection. The best candidate is chosen among those that fit the domain, plus the domain's ends. Rejected: a quarter-ellipse root find for the global foot only, which needs special handling of zero coordinates and does not give the local minima that arcs need. The method is derived from first principles; no source.
Revisit: the grid can miss a stationary pair near an evolute cusp (docs/enhancements.md). A closed-form quartic solve would remove that limit, a contained change in nearest_point.rs.

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/258; plan task P5-4 at https://github.com/oakprow-labs/rcad-kernel/blob/504e79ba5b3f5015376dc80188875881fe57cef3/docs/plan.md?plain=1#L1874; inherent methods at crates/geometry/src/nearest_point.rs:93 (`Line`), :114 (`Plane`), :146 (`Circle`), :174 (`Cylinder`), :268 (`Ellipse`); `clamp` at :55 and `shift_into` at :68; `AmbiguousNearest` at crates/geometry/src/error.rs:71; circle axis test at crates/geometry/src/nearest_point.rs:139; ellipse tolerance and evolute test at :295-302; 64-cell grid at :199 (`CELLS`), `stationary_angles` at :229, `bisect` at :202; limit at docs/enhancements.md:2833. No paper is cited. The rejected trait methods, out-of-domain error, strict comparison, smaller-parameter rule and quarter-ellipse root find are the author's or orchestrator's own, no source.
