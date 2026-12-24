## PR #81 — 2026-12-12

Task 35.
- Stable IDs travel in entity names, as `rcad:<n>`, on every entity made from a kernel entity: `VERTEX_POINT`, `EDGE_CURVE`, `ORIENTED_EDGE`, `EDGE_LOOP`/`VERTEX_LOOP`, `ADVANCED_FACE`, the shell. Geometry, bounds and the product entities stay unnamed. Rejected: empty names, which make STEP useless as persistence for anything that refers to entities by ID, since a re-import would give every entity a new one. IDs are unique across entity kinds, so the number alone is enough; the prefix keeps them apart from names a foreign tool wrote.
  Revisit: if foreign readers show the names as clutter, or import meets files whose IDs collide with a model's own, make the names an export option and have import fall back to fresh IDs.
- Output order: faces by stable ID; each loop from its halfedge with the lowest ID; vertices, edges and curves where a face first uses them (the writer allows backward references only). Rejected: arena order, which changes when slots are reused, and a file-wide sort by ID, which would put every vertex first and make a face's entities far from the face.
  Revisit: if two bodies with equal IDs and links must give equal files whatever their creation order, canonicalise by traversal from the lowest face ID instead of using IDs at all.
- A shell is open when all its faces lie on one surface that cannot enclose a volume alone (a plane or a cylinder), and is then a `SHELL_BASED_SURFACE_MODEL` on an `OPEN_SHELL`; otherwise a `MANIFOLD_SOLID_BREP`. Rejected: a boundary test, since every edge has two halfedges so no shell here has a boundary; and a signed-volume test, which needs integrals over every surface. The rule is a match with no catch-all, so adding a sphere or torus stops compilation until its case is decided. design.md says "closed" without saying how the halfedge structure shows it; this is the reading taken.
  Revisit: when a one-sided open shell can be built, or a surface that closes on itself exists (sphere, torus): use a real boundary test, then.
- Both faces of a two-sided sheet are written, each with its own `same_sense`. Rejected: writing only the front face, which is what most readers expect of an open shell, but loses the back face and would import as a different body.
  Revisit: if readers reject coincident faces in an `OPEN_SHELL`.
- An open body is a `MANIFOLD_SURFACE_SHAPE_REPRESENTATION` and a closed one an `ADVANCED_BREP_SHAPE_REPRESENTATION`, since the latter's items are limited to solids. Not checked against a reader.
  Revisit: if a reader wants `SHAPE_REPRESENTATION` for surface models.
- Shapes are read through their records, only in `step/src/shapes.rs`, so task 23a moves one module. A shape with no record is `ExportError::NoRecord`, naming the edge or face that holds it. Rejected: skipping it, which would write a file with a hole in it. A body with no shell, or several, is refused too; voids have no mapping yet.
  Revisit: when voids matter, `MANIFOLD_SOLID_BREP` becomes `BREP_WITH_VOIDS` for extra shells.
- `ExportOptions` carries the time stamp and the uncertainty, so output is reproducible and the exporter reads no clock. Entities have no per-entity tolerance yet, so there is nothing to take the largest of (task 34's rule).
  Revisit: when per-entity tolerances exist, pass them through `context_uncertainty`.
- `StableId::get()` is added to `topology`. Rejected: reading the number out of `Debug` output.
- One `PLANE` or `CYLINDRICAL_SURFACE` entity per face, even where faces share a surface. Rejected for now: sharing by pointer, which saves a few lines and adds an identity rule.
  Revisit: if files with many faces on one surface grow large.
- Negative zero is written as `0.0` in points and directions. It is a rounding artefact of frames, and made golden files differ for no reason.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/81; docs/design.md:628-629 and :642 (STEP mapping; an open shell is now decided by free halfedges, crates/step/src/export.rs:128-130, so the one-surface rule is gone); docs/design.md:664-665 (`rcad:<n>` names); crates/step/src/export.rs:177 (names), :184 (negative zero), :27 (`time_stamp`), :570 (`MANIFOLD_SURFACE_SHAPE_REPRESENTATION`); crates/topology/src/stable_id.rs:23 (`StableId::get`); crates/step/src/shapes.rs:91 and :129 and crates/step/src/error.rs:89 (`NoRecord`); crates/step/src/context.rs:51 (`context_uncertainty`). The rejected options are the author's own.
