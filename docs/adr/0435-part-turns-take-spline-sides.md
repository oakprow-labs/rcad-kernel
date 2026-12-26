# 435. Part turns take spline sides, and caps share a corner on the axis

Status: proposed, 2026-12-26.

## Context

This is the rest of P4-26 after the full turns with an edge on the axis (ADR 0407): part turns, and full turns of several edges clear of the axis. A part turn can meet the axis at one corner of a spline with no edge along it, which lines never do.

## Decision

- **A part turn with splines is the same stack of one layer as with lines.** A corner beside a spline goes round on a spline made from its circle over the angle of the turn, so its parameter is the surface's `u` and nothing is fitted. Other corners keep a `Circle`.
- **At a corner that stays on the axis between two edges that move, the two caps share the vertex.** No operator draws an edge to a point, so the end cap's edge past the corner is taken out, the upright is removed, and the edge and cap are made again from the start's vertex (`share_staying_corners`).
- **A pole of a part turn is a marker on the side** at the start or the end of its `u` range (`add_part_poles`).
- **A profile of several edges clear of the axis is a ring stack** whose first edge is there again at the end, as for one closed spline.
- **A spline's p-curve on the caps moves to the axis with its end.** Without this, an end one ulp inside the linear tolerance left the two p-curves of a cap over the tolerance apart by rounding.
- **A part turn across a gap from a spline to a line that starts on the axis is refused with the line's own error.** It builds no body.

## Rejected

All are the author's own; no source gives them, except where one is named.

- A `Circle` upright beside a spline, with a fitted p-curve on the spline side. docs/plan.md leaves fitting to P4-26a.
- Refusing a part turn of a profile that meets the axis at one corner of a spline. The solid is valid, because the two caps only share a point.
- Leaving the cap's p-curve as the profile has it and accepting the refusal one ulp inside the tolerance. A full turn of the same profile is built.
- A new error that names the gap. It needs a new public variant for a case that only a profile made with a looser tolerance, or a gap close to the tolerance, can reach.

## Consequences

- P4-26 is complete. A spline beside a `Cylinder` is still `UnsupportedSide` until P4-26a.
- A part turn across such a gap gives an error that does not name the gap (docs/enhancements.md).

Revisit: the error across a gap, if callers meet it; `Turn::new` in `crates/kernel/src/revolve.rs`. Adding a variant to the non-exhaustive `RevolveError` breaks no caller.

## Sources

- docs/plan.md, P4-26 and P4-26a; docs/design.md, collapsed sides.
- [ADR 0407](0407-a-pole-is-added-to-the-stack-of-a-full-turn.md), [PR 385](0385-part-turns-are-layered-solids-with-arcs-as-uprights.md) and [PR 386](0386-take-out-what-is-on-the-axis-after-the-layered-build.md).
- Tests: crates/kernel/tests/revolve_spline_sides.rs.
- No other kernel was consulted.

Edit (2026-12-26): P4-26a builds a spline next to a line along the axis, so that is no longer `UnsupportedSide`.
