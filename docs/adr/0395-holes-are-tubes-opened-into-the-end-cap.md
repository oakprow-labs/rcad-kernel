# 395. Holes are tubes opened into the end cap

Status: accepted, 2026-12-24.

## Context

P4-23 extrudes profiles with holes. The plan asks for a tunnel for each hole through P4-20's genus operator, written in the layered builder so that sweeps get it too. It does not say what a sheet from such a profile is. This is the whole task.

## Decision

- **The outer loop and the holes are the same thing in `layered.rs`: a tube of rings with sides between them.** One routine draws both.
- **A tunnel is a blind hole that is then opened.** A bridge edge leads from the outer ring to the hole's first point on the start cap, the hole's ring is closed there, and its layers are built down to a floor that lies on the end cap's surface. `kill_edge_make_hole` takes the bridge away, and `kill_face_make_handle` joins the floor into the end cap. Every step is an Euler operator.
- **A hole's ring runs clockwise seen from the end**, as design.md has inner loops, so ring direction times motion still points out of the material. The wall of a round hole is a `Cylinder` with `same_sense` false.
- **A hole has as many layers as the outer loop.** A missing layer is `LayeredError::WrongCount` with 0 found.
- **The report counts the edges of holes on after those of the outer loop**, hole by hole in the order of `profile.holes()`, with the same roles, as PR 384 decided. `ExtrudeError::Side { segment }` counts the same way.
- **A sheet from a profile with holes is one sheet body with one open shell for each loop.** The outer loop's shell comes first and keeps its ID; the holes follow in order. The front of every wall is the side that is outside the solid.
- **`LayeredGeometry::with_hole` is private to the crate.** Only the extrusion needs it today.
- **`ExtrudeError::Holes` stays and is no longer returned.** The variant has landed on the development branch.
- **The finished body is still checked with `validate_geometry`.** For a solid that finds a hole that reaches past the caps, which are wider than the outer loop by twice the linear tolerance. Holes that cross or contain each other are not looked for, as a profile that crosses itself is not.
- **Revolved profiles with holes stay `RevolveError::Holes`.** PR 385 left them to this task, but the plan's text for it is about extrusions only.

## Rejected

Apart from removing the caps of a sheet one by one, which PR 356 rejected, these are the author's own.

- Refusing a sheet from a profile with holes. The walls are well defined, and the caller would have to extrude each loop and match the reports.
- One body for each loop of a sheet. The result type would differ from the solid's, and one profile would no longer give one body.
- A new role, or a field for the hole, in `LayeredRole`. The running number already names the edge, and a new field would change what callers match on.
- A public `with_hole` now. No task needs it from outside the crate, and it would fix the shape of its arguments.
- A hole with fewer layers than the outer loop, which is a pocket and not a tunnel.
- Leaving the bridge as a slit edge between the two loops. It puts an edge on the cap that is not in the profile, used twice by the same face.
- Subtracting a solid for each hole. Booleans are not built yet, and the walls are already known exactly.
- Removing the two caps of a sheet one after the other with `Body::remove_face`. PR 356 rejected it in favour of `Body::remove_faces`.
- Removing `ExtrudeError::Holes` without asking, although no release has it.

## Consequences

- A plate with `k` holes has genus `k`. P4-30's sweeps can use the same tubes.
- P4-25's rings need nothing private from here. The tube routine could be shared if a ring is built as a stack whose last ring is joined to its first.
- docs/enhancements.md has two new entries: "No revolved profile with holes" and "Only the crate itself can give a layered body holes".

Revisit: whether `with_hole` is public; when a caller outside the crate builds rings with holes. In `crates/kernel/src/layered.rs`, with a field for the hole on `WrongCount` and `TooFewSegments`. Cheap, since it only adds.

Revisit: whether `ExtrudeError::Holes` is removed; if the owner says so, in `crates/kernel/src/extrude.rs`. Free before the next release, a breaking change after it.

Revisit: a sheet as one body; if callers turn out to want one for each loop. Not cheap after a release, because the result would change. A function beside `extrude_sheet` would be the way.

Revisit: revolved part turns with holes; with P4-26 or when a caller asks, in `crates/kernel/src/revolve.rs`. Cheap: `Motion::with_hole` already adds a hole to a stack of one layer, and what is left is the radii of the hole's corners and a refusal near the axis.

## Sources

Lines as of 3570911.

- https://github.com/oakprow-labs/rcad-kernel/pull/395
- docs/plan.md:1423 (P4-20), :1471-1478 (P4-23), :1494-1499 (P4-25), :1564-1572 (P4-30)
- docs/design.md:87 (inner loops wind clockwise), :306 (KFMRH, for a hole through a solid)
- crates/topology/src/genus.rs:53 `kill_face_make_handle`; crates/topology/src/euler.rs:399 `kill_edge_make_hole`; crates/topology/src/boundary.rs:155 `remove_faces`
- Mäntylä, *An Introduction to Solid Modeling* (1988), as cited in docs/design.md and `genus.rs`
- docs/adr: 0241 (the genus operator works within one shell), 0350 (the layered builder), 0356 (layered sheets), 0384 (extrusion and its numbering), 0385 (part turns)
- Tests: crates/kernel/tests/extrude_holes.rs, crates/kernel/tests/extrude_holes_boundaries.rs, crates/kernel/src/layered/tests.rs
- No other kernel's code was read.

Edit (2026-12-26): the caps are wider than the outer loop by twice the linear tolerance only where that loop is made of lines. For an arc they take in its whole circle, and for a spline its control points, so a hole outside an outer loop with arcs or splines, but still on the caps, is not found.
