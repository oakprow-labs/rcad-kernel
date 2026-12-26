# 405. New vertices join by validate's rule and loosen only as far as needed

Status: accepted, 2026-12-25.

## Context

P5-22 makes the vertices of a boolean from the points where the edges of one operand meet the faces of the other, and from the old vertices. The plan gives the joining rule and leaves the details of position, tolerance and naming.

## Decision

- Two points coincide as `validate()` has it: strictly closer than the larger of their tolerances. Every pair of a joined set must coincide, else `AmbiguousVertices`.
- A vertex takes the old position of the first operand, else of the second, else the least of its computed points by x, y, z, which does not depend on the order of the operands.
- Its stored tolerance is the largest stored on its old vertices, raised to just over the distance to any point or edge end that it would not otherwise cover. Where the rounded distance passes the growth limit but the limit itself covers the point, the limit is stored. Over the growth limit is `ToleranceExceeded`.
- `AmbiguousVertices` and `ToleranceExceeded` name the old vertices involved, or the edges and faces where there is none.
- The guard band is checked between any vertex with something of the first operand and any with something of the second. Two vertices of one operand were already checked by `check_operands`.
- No second check of neighbours follows a loosened vertex: the guard band is wider than the growth limit, so it covers it.

## Rejected

- Averaging positions: docs/plan.md, P5-22.
- Merging a chain that is not transitive: docs/plan.md, T2.
- A tolerance of the distance plus each old vertex's own tolerance, which loosens vertices over rounding: the author's own.
- Taking the position of the first computed point, which depends on the order of the operands: the author's own.
- Refusing on the rounded distance alone, which turns away a point that a tolerance at the limit covers: the author's own.

## Consequences

- Vertices come out in the order of their positions.
- `AmbiguousVertices` can list edges and faces, although its field is called `vertices`.

Revisit: a later task needs positions that are closer to the true crossing than the least point; change `position` in `crates/kernel/src/new_vertices/merge.rs`. Cheap to reverse, as nothing is public or saved.

## Sources

- docs/plan.md, P5-22 and T2.
- docs/design.md, "Boolean operations" and the tolerance tiers.
- `check_vertex_ends` in `crates/topology/src/geometric.rs`.
