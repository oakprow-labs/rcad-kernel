# 409. A loft may start at a point, and a smooth loft from point to point has no ring edges

Status: accepted, 2026-12-25.

## Context

Part 1 of P4-29 let a loft end at a point (last section) and take sharp sections. docs/plan.md also names a point at the first section, and a point at each end with one section and with two sections between (the plan's boundary). docs/design.md (degenerate boundaries) says a collapsed side is a marker on the halfedge, not an edge, which part 1 already uses for the end. Part 1 refused a first point with `PointSection`, as ADR 0402 planned, so that the first point could be added without a new function. The builder had a lone-vertex end only. Nothing says where the markers of a start point sit, which way they run, what happens to a smooth loft between two points, or what the line-up errors count after a first point. The errors of `make_compatible` already count the curve sections after a first point, which docs/enhancements.md records from P4-14, part 2.

## Decision

- **A first point is built like a last one:** one vertex, no edges, no cap. The report names the vertex as `RingVertex` of ring 0 for every position, and has no `RingEdge` of ring 0 and no `StartCap`.
- **The marker of side i at the start is on the up-halfedge `risers[0][(i+1) % n]`, runs forward along v = 0 and has `reversed = false`.** The end keeps its markers on `twin(riser)`, along v = 1, `reversed = true`. Markers are set last, since the operators refuse to touch a marked corner. Side `i` of the report is the face over segment `i`: it is bounded by upright `i`, upright `i + 1` and edge `i` of the ring at its other end, if there is one, and the tests check that for each side. The p-curve of each side's upright and ring edge is that of the segment it is over, which the tests check with segments whose domains start in different places.
- **The builder starts a stack from a lone vertex (`add_start_layer`).** `make_vertex_face_shell` gives the point, `add_tube` draws the first upright from it, and the shell's first face is the last side, so its surface is the last side's. If the end of the layer is a ring, it is closed past the first upright and sides 0 to n-2 are cut with `make_edge_face` from the point out to each head, so each upright's curve runs from the earlier ring to the later one, as in every other layer. A start that is a point needs a layer: `check` refuses a stack without one with the count error of a missing layer ("0 points of ring 1, expected n"), where it used to panic in `build_layered`.
- **A layer from a point to a point has no ring edges.** The sides are lunes: V = 2, E = n, F = n, for a solid and for a sheet. A smooth point-to-point loft is one layer and neither end of it has edges: `Drawn.rings` is empty at both ends. `rings()` in crates/kernel/src/loft.rs still returns the two point rows, which `finish` turns into the vertices of ring 0 and of the last ring with `point_ring`. `build_layered` accepts a ring that is a point at the start alone, and a start point with holes is refused by `check` ("1 points of ring 0, expected 0").
- **`PointSection` is returned only for a point between the ends.** Its text is now "section {n} is a point but is not at an end of the loft", where it was "section {n} is a point which is not supported there".
- **Error indices after a first point.** A point is left out of lining up and out of making the segments compatible, so the `index` of an error from either counts the curve sections only, and is one less than the given one after a first point. This covers `ConstructError` from `line_up_sections` and the `make_compatible` errors that `loft_sections` passes on, such as `UnequalEndWeights`. Errors that name the section as given are `LoftError::ShortSegment` and `LoftError::Cap`, and `SectionsTooClose` from `loft_sections`. The documentation says so. The report of the body is not affected: its positions are those of the first section that is not a point.
- **The check for open sections covers every section of every piece,** because a first point row is closed on its own and a smooth point-to-point loft has no curve ring.
- **Two points that are less than the linear tolerance apart (`<`) are `EndsCoincide`.** The check stops at `<`: at the tolerance and over it the points are not refused for that reason. The test puts them in the plane of the base, so what it sees there is `NoInside`. Under, at and just over the tolerance are all tested.
- **The tests of round pointed bodies other than a plain cone take their volume from topology (`Body::volume`).** The independent measure in `test-bodies` takes the integrand of a full circle's side for a linear one when the reference vertex is on the axis, as a point at the start is, so the part of the volume that it measures that way comes out at 2*sqrt(2)/pi of its value. A plain cone is right by it, because its side is straight from the point and the field is zero there: 4*pi for 4*pi. A cone on a cylinder measures 23.88 for 8*pi (0.950), and two cones 22.63 for 8*pi (0.900). PR #407 records the limit in docs/enhancements.md; the fix is not part of this PR and is being built as a separate one.

## Rejected

All are the author's own; no source gives them.

- Building the stack from the end and mirroring it, which would need every curve and p-curve reversed and a second set of rules.
- Cutting the sides of a start apex from the ring to the point, so that each upright's curve would run the wrong way, against the rule that a curve runs from the earlier ring to the later one.
- A start cap on a degenerate ring, which would make a face with no area and a loop that touches itself.
- Mapping the line-up error indices back to the given sections, which needs the kernel to rewrite the index in each `ConstructError` variant that carries one. The shift by one is documented instead. For the `make_compatible` errors alone the mapping is one `map_err` in `loft_sections`, which docs/enhancements.md marks as the recommended option. This PR leaves it undone: it changes `construct`, which this PR does not otherwise touch, and on its own it would leave the line-up errors counting differently from the compatibility errors.
- Forcing a ring between two points by making the inner sections sharp, which changes the fitted surface of a smooth loft.
- Refusing a smooth loft from point to point. It is a valid body: two vertices, one edge and one face for a circle.
- A panic-free `build_layered` by checking `layers[0]` there, instead of counting the missing layer in `check`. The lists of a missing layer are counted in `check` for every other tube, so the one rule is kept in one place.
- Fixing the measuring oracle in this PR, which changes the last bits of measured results and can move other tests. It gets its own PR.

## Consequences

- The refusal is narrowed and no caller of the bodies breaks. ADR 0402 said the refusals can be lifted later.
- A first point and a last point are two uses of one rule, so a loft that is turned round gives the same body. The tests cover both orders and both senses of the base.
- Error indices differ from the given ones after a first point, for lining up and for `make_compatible`. Mapping them back is possible later and breaks no caller, as the indices would only become more exact.
- A cone on a cylinder and two cones, which have a point at the start, are not measured by the independent oracle until it is fixed (PR #407 records it in docs/enhancements.md). A plain cone is.

Revisit: line-up and `make_compatible` error indices that count the given sections, if callers read them against the sections they passed; `ConstructError` in `crates/construct` and `fit` in `crates/kernel/src/loft.rs`. Cheap: it changes numbers in errors, not their shape.

Revisit: a ring between two points for a smooth loft, if callers need one edge to hang a feature on; `add_start_layer` in `crates/kernel/src/layered.rs`. Adding a ring changes the topology of lofts that are built today, so it would not be cheap after a release.

## Sources

- docs/plan.md, P4-29 (the point at the first section and the boundary with points at both ends).
- docs/design.md, degenerate boundaries (collapsed side as a marker on the halfedge).
- docs/enhancements.md, "`make_compatible` errors from a loft count curve sections, not the whole row" (P4-14, part 2).
- ADR 0402 (the loft bodies, whose refusal of a first point this lifts); [ADR 0408](0408-sharp-loft-sections-and-a-point-at-the-end.md) (part 1 of P4-29: sharp sections and a point at the end); ADR 0351 (marker on a halfedge); ADR 0360 (the area measure of a collapsed side, a follow-up to P4-19, which this relies on for the volume of a pointed body); ADRs 0350, 0356 and 0357 (the layered builder).
- crates/kernel/src/layered.rs: `add_start_layer`, `add_apex_layer`, `add_tube`, `build_layered`, `check`, `Drawn::on_sides`, `point_vertex`.
- crates/kernel/src/loft.rs: `fit`, `points_at_ends`, `point_ring`, `check_shape`, `rings`, `finish`.
- crates/construct/src/loft.rs: `point_row` and the documentation of `loft_sections` on points and error indices; crates/construct/src/compatible.rs (`make_compatible`, `UnequalEndWeights`).
- crates/topology/src/euler.rs (`make_edge_face`) and crates/topology/src/body.rs (`set_collapsed_side`).
- crates/test-bodies/src/measure.rs (`integrate`), for the oracle's limit.
- Tests: crates/kernel/tests/loft_point_start.rs, crates/kernel/tests/loft_point.rs, crates/kernel/src/layered/tests.rs.
- No other kernel was consulted.
