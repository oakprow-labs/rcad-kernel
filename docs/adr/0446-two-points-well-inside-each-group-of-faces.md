# 446. A group of faces is asked about at two points at least 16 tolerances inside its largest faces

Status: proposed, 2026-12-27.

## Context

P5-28 asks for the connected groups of faces of each split operand, bounded by the new arcs, one well-inside point of each to test against the other solid, and a second that must agree. The plan does not say what "well inside" is, how such a point is found on a face with any loops, or what happens to a piece that has none. This is the first of two parts. The test against the other solid and the table of what each operation keeps are the second.

## Decision

- Two faces are in one group if they share an edge that is not an arc. Sharing only a vertex does not connect them.
- Each arc must have two different groups beside it, else `OneSided`. The boundary of the other body comes through at an arc, so one side of it is inside and the other outside.
- A point is well inside a face if it is at least 16 tolerances (`>=`) from every edge and vertex of the face. An edge or a vertex that stores a larger tolerance counts in that one.
- 16, because a sheet that crosses the face at an arc at 4 degrees or more is then over the tolerance away from the point. A strip has to be 32 tolerances wide, well below the 100 that features must be apart.
- The point is searched for in (u, v), from the middle of the box around the loops, by halving boxes across their longer side. The clearance changes by no more than the distance between two places, so a box that cannot hold a point well inside, or one twice as clear as the best so far, is dropped. When no box is left, the best is at least half as clear as any point of the face.
- The search looks at 4096 places at most if it finds none, and stops at 256 once it has one.
- The two points are on the two largest faces of the group that have one. If only one face has one, the second is searched for in that face, with the first point as one more thing to keep 16 tolerances away from.
- A group without two points is `NoInsidePoint`, with the names of its faces and how many points were found. A face on neither a plane nor a cylinder is `UnsupportedSurface`.
- A piece is named by the face that was split, and a face with no arc by its own ID, as it may have parents from an earlier operation.
- Nothing is public.

## Rejected

All are the author's own.

- Half the guard band, 50 tolerances, as the threshold: a triangle with legs just over the guard band has no point that far in, so features that are allowed would be refused.
- The tolerance itself: next to an arc the other body can be within the tolerance of such a point.
- The centroid of the corners, or of the area: it can be outside the face, or in a hole.
- The middle of a chord from the middle of an edge: it can be close to another edge, and nothing says how good it is. It is kept in docs/enhancements.md as a further start for long strips.
- Always looking for the greatest clearance: a long strip would take as many steps as it is longer than wide, for nothing.
- The faces in the order of their IDs: a sliver beside a shallow cut could be asked about although a large face is in the same group.
- Taking a single point where there is no room for two: the plan wants two that agree.
- Moving on without an error where an arc has one group on both sides: one of its sides would get a wrong answer.

## Consequences

- The kind of the arc does not matter: closed curves, holes and seams need no rule of their own.
- A body that no arc is on is one group for each shell.
- A group of slivers only is refused, and so is one disc with a radius of 20 tolerances. A strip over about a thousand times as long as wide, and not along `u` or `v`, may be refused although it has such a point. Limits: docs/enhancements.md, "Groups of faces: thin and small ones are refused, and the search for a point in one is limited".
- All faces of a group are measured, to find the largest.

Revisit: if real models meet `NoInsidePoint`; start the search from more places, or ask for less from a loose edge, in `crates/kernel/src/face_groups/inside.rs`. Cheap, nothing is public or saved.

Revisit: when booleans take more than planes and cylinders; `Outline::of` in the same file needs the most that a step in (u, v) moves on each new surface. A few lines for each.

Revisit: when an edge of one body may lie in a face of the other (P5-37); an arc along such an edge can have one side of the other body on both sides, and `check_sides` in `crates/kernel/src/face_groups.rs` must allow it. Cheap.

## Sources

- docs/plan.md, P5-1, P5-26 to P5-30 and P5-37; docs/design.md, "Boolean operations" and the 100x guard band; docs/drafts/phase-5.md, section 5.
- docs/adr/0303-boolean-results-are-sewn-not-rebuilt.md, docs/adr/0403-a-point-is-in-a-solid-by-the-first-ray-not-in-doubt.md, docs/adr/0442-split-faces-along-open-chains.md, docs/adr/0443-join-holes-before-a-face-falls-apart.md and docs/adr/0445-place-holes-where-a-face-is-split.md.
- crates/kernel/src/split_faces.rs, crates/kernel/src/locate.rs (`foot_on`, `crosses_oddly`), crates/kernel/src/new_vertices.rs (the guard band).
- The search is worked out here from the bound on how fast the clearance changes. No paper or implementation was consulted, and no other kernel's code was read.
