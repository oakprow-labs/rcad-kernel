# 408. A sharp section is a layer and the last section may be a point

Status: accepted, 2026-12-25.

## Context

P4-29 asks that a sharp section be an extra layer and that a point end have one vertex, no cap and a marker on each side face. ADR 0402 made `loft_solid` and `loft_sheet` refuse every sharp section and every point by name until this task. `construct::loft_sections` already splits a loft into pieces at the sharp sections and marks a point at an end (`collapsed.v_end`). `build_layered` already builds rings of edges stacked in layers with the Euler operators, and the topology crate has `CollapsedSideMarker` for the corner of a side that has shrunk to a point. This part builds a sharp section anywhere between the ends and a point at the last section. A point at the first section, and points at both ends, are the second part.

## Decision

- A sharp flag survives lining up. After the curve sections are lined up (a point has no curve, so line-up sees the curve sections only), the points are put back and the flag of each section is kept. In a ruled loft the sections between are creases already, so the flag changes nothing there.
- Each piece that `loft_sections` returns is one layer of the body, fitted on its own. A sharp section between two pieces is a ring with edges: it ends one layer and starts the next. A degree that is given has to fit the shortest piece (`InvalidDegree` otherwise), and pieces of different degrees may join in one body.
- `LoftError::SharpSection` now refuses only a sharp first or last section, where there is nothing to split on one side. `PointSection` now refuses a point that is not the last section. Both stay `#[non_exhaustive]`, with their struct fields. The first wrong section is named, in index order, as before. Their messages say 'section {n} is sharp but is at an end of the loft' and 'section {n} is a point which is not supported there'. Indices of line-up errors count curve sections only, as `loft_sections` does.
- A point end goes through the one layered routine. `LayeredRing::apex(point, markers)`, crate-private, is a ring with one point and no edges, with a marker for each side of the last layer. `Tube::check` accepts it only as the last ring of a stack that has no holes, and expects a marker count equal to the segments. `add_apex_layer` makes the first upright with `make_edge_vertex` to the point, then cuts each further side off the old face with `make_edge_face`, one upright after another. The old face stays as the last side. No face is made past the point, so a solid has no end cap and is still a solid.
- The marker of side `i` sits on the twin of upright `i`'s riser, that is on the halfedge that starts after the corner. Its path is the line `v = v_domain.end()` over the side's `u_domain`, run from its end to its start (`reversed = true`). Markers are set last, because an operator refuses to touch the corner of a marker (`CornerHasMarker`).
- The report names the point's vertex once, as `RingVertex { ring }` of the last ring, with every position as its request, since a report has one entry for each entity. That ring has no `RingEdge` entries and the report has no `EndCap` entry.
- The cap surface given for a point end is not read. The loft passes a side's surface as a stand-in, and a loft with no sides is `NoSegments`.
- A stack with holes cannot end at a point: the check refuses it with `WrongCount`.

## Rejected

All rejected options are the author's own; no source gives them.

- Building the point as a ring and then taking it out after the layered build, as ADR 0386 does for the axis of a revolution. No operator merges the vertices of a ring while keeping the sides apart, so the sides would lose their separate faces.
- A second builder only for pointed lofts. It would repeat the rings, the report and the face senses, and the two would drift.
- n coincident vertices with zero-length edges at the point. That gives n vertices and n edges at the point and not the plan's cone with V=2, E=2, F=2, and a zero-length edge has no direction.
- One report entry for each position of the point. A report holds one entry for each entity, so the second entry would replace the first.
- Passing construct's `SharpEndSection` and `InnerPointSection` through as the loft's errors. Line-up errors would then come before them, and the 'first wrong section is named' order of the loft's checks would be lost.
- Making `LayeredRing::apex` public now. It adds public API, and no caller outside the crate asks for it. It is in docs/enhancements.md.

## Consequences

- A cone is V=2, E=2, F=2 and a pyramid on n segments is V=n+1, E=2n, F=n+1 (a sheet has F=n). With one sharp section the faces double.
- A caller that matched `SharpSection` on a middle section, or `PointSection` on the last section, sees a built body now. That is what ADR 0402 announced.
- `Body::invert` keeps the markers and flips them by itself, so a loft that is turned stays right.
- Revisit: a caller outside the crate that needs its own pointed stack; make `LayeredRing::apex` and a public marker constructor public in crates/kernel/src/layered.rs. The two types are `#[non_exhaustive]`, so that breaks no one.
- Revisit: if a report with one entry per position is wanted for the apex, a report entry would have to hold several entities in crates/kernel/src/report.rs, which changes its record shape.

## Sources

Lines are as of [2552451](https://github.com/oakprow-labs/rcad-kernel/tree/2552451), a commit of this branch.

- docs/plan.md:1555-1562 (P4-29), 1309 (P4-14), 1399 (P4-19), 1439 (P4-21) and 1542-1553 (P4-28).
- [ADR 0402](0402-lofted-bodies-take-loft-sections-and-always-face-out.md) (the refusals) and [ADR 0386](0386-take-out-what-is-on-the-axis-after-the-layered-build.md), line 11 (taking out what is on the axis).
- crates/construct/src/loft.rs:217-222 (the errors of `loft_sections`), 237 (`loft_sections`) and 405-407 (`collapsed`).
- crates/topology/src/entities.rs:55-65 (`CollapsedSideMarker`).
- crates/kernel/src/layered.rs:78 (`LayeredRing::apex`), 125 (`Tube::check`) and 672 (`add_apex_layer`); crates/kernel/src/loft.rs:364 (`fit`) and 688 (`point_ring`).
- No other kernel was consulted.

Edit (2026-12-25): PR #PRNUM. A point at the first section is built now, and so is a point at each end; `LayeredRing::apex` is accepted as the first ring of a stack as well as the last. The marker of a start point is on the up-halfedge `risers[0][(i+1) % n]`, along v = 0, `reversed = false`. `PointSection` now refuses only a point between the ends, and its message changed from "section {n} is a point which is not supported there" to "section {n} is a point but is not at an end of the loft". Error indices from lining up and from `make_compatible` count curve sections only, so they are one lower than the given index after a first point.
