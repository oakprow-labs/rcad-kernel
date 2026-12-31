# 452. Both operands are cut open along the arcs, and the kept sides are sewn in pairs

Status: proposed, 2026-12-27.

## Context

P5-29 puts the faces that a boolean keeps into one body, by P5-1's method, sewing. The plan says that each arc must have no kept sides or exactly two, running opposite ways, and that four is `NonManifoldResult`. It does not say how the dropped faces are taken out, what happens where more than two arcs meet at a vertex, or how two parts of a result that touch in one point are found. `validate` accepts two vertices at one place, so such a result would come back with no error. This is the first of two parts. The history, with the rule for which entity is which, is the second.

## Decision

- **Every arc is cut first, in a copy of each operand, and the dropped faces are removed after.** Each group of faces is then a shell of its own that shares no vertex with another, so taking faces out never leaves two free sides starting at one vertex.
- **The cut is made from the side that is kept.** `cut_edge` leaves the vertices with that side, so a vertex of an operand that stays in the result keeps its ID, however many arcs meet there.
- **The sides are counted before anything is changed.** One of each operand, running opposite ways once a turned-over face is counted as turned, is sewn. None is dropped. Two of each is `NonManifoldResult`, naming the two operand faces of the arc. Anything else, two of one operand included, is `Unpaired`.
- **The edge of an arc in the result is that of the first operand.** Both are new and have the same curve; the history is told from the one that stays.
- **Every face must have a choice, and faces that share an edge that is no arc must have the same one,** else `NoChoice` or `Torn`.
- **A new vertex may be in the result once.** After sewing, the vertices that came from it are counted, and a kept face that it lies inside with no vertex counts as one more. Two or more is `NonManifoldResult`, naming what is there in each operand: its vertex, else its edges, else its faces.
- **Which faces a new vertex is inside is what the new vertex lists.** It can be farther from such a face than any one tolerance: its own to where an edge meets the face, and that edge's from there (PR 410). Of a face that was split, every piece within the sum of the two counts. A face within that reach that is not listed does not count.
- **Where a vertex of each operand become one, that of the first operand stays,** at its own position, which is the position the new vertex was given. It gets the tolerance worked out for the new vertex, which can be more than either stored. Its ID is provisional: the second part gives it a new one that records both.
- **A cavity is not refused here.** It is a shell that is inside out. P5-30 looks at the sign of each shell.
- **Whether an operand's vertex is kept is asked of what that operand brought into the body.** Operands may take their IDs from two unrelated sources, and one number can then name a vertex of each.
- **Operands with IDs from two unrelated sources mostly get the error of `copy_from`, where something of both is kept.** An operand of which nothing is kept is not copied, so its IDs do not matter, whichever of the two it is.

## Rejected

All are the author's own.

- Removing the dropped faces from the split operand and sewing after, with no cut. Where four arcs meet at a vertex, `remove_faces` refuses with `PinchedBoundary`, also for a union that is a good solid.
- Finding the sides to sew by position. The arcs already say which sides pair, and PR 307 rejected the same for sewing.
- Finding parts that touch by looking for two vertices at one place in the finished body. It misses a corner that rests inside a face, where there is only one vertex.
- Measuring the new vertex against every kept face, at the session's tolerance or at the one that the new vertex stores. Both miss a corner whose edges store a tolerance, and give a body that touches itself with no error.
- Of a face that was split, taking only the piece nearest to the point. Where the point is that near an arc, the nearest piece need not be the one that the edge met, and a wrong pick gives a wrong body with no error.
- Refusing every new vertex with no arc before a choice is made. A subtraction of a body that only rests on the other is a good result.
- Inverting the second operand before it is split. The steps before would have to know the operation, and names and IDs would not be simpler.
- Copying the second operand with new IDs where the sources are unrelated. What is kept whole must keep its ID.
- Looking an operand's vertex up in the joined body by its ID alone. With unrelated sources a dropped vertex finds one of the other operand, and a good result is refused as touching itself.
- Refusing unrelated sources before any work. It would refuse results that are right, and be a new cause in a public enum.

## Consequences

- P5-30 gets a closed body whose shells may include one that is inside out.
- The second part gets the edge of each arc and the vertex of each new vertex.
- The second part must say which operand an ID is of: with unrelated sources the number alone does not tell, in the account and in what a refusal names.
- An edge that the other operand only touches at a point stays cut in two in the result.
- A result can be refused where a loose corner rests on a dropped piece of a face, within reach of a kept piece of it.
- A vertex that only its own stored tolerance puts on a face, with no edge that reaches it, counts as apart, as PR 410 has it.
- Each operand is copied up to three times.
- Limits: docs/enhancements.md, "Putting a boolean's result together: touching points, cavities, IDs and copies".

Revisit: if booleans of large bodies are slow; take the dropped faces out before the cut where no vertex has more than two arcs, in `Part::cut` and `Part::only` of `crates/kernel/src/assemble.rs`. Cheap: nothing public depends on it.

Revisit: if a good result is refused at a loose corner near an arc; have `NewVertex` keep the points where its edges meet each face, and look for the piece from those in `Assembly::keeps_face_at` of the same file. Cheap.

Revisit: if callers often have bodies from sources of their own; refuse them in `check_operands`, or give the second operand new IDs and record the old ones, in `Joined::new` of the same file. Before release this is cheap; after it, a new refusal breaks callers whose operands pass today.

Revisit: when an arc may be an existing edge (P5-37) or faces may lie on each other (P5-38); two kept sides of one operand can then be right, and `Assembly::pairs` in the same file must allow them. Cheap.

Revisit: when solids may have cavities (V1, P5-48); nothing changes here, only what P5-30 refuses.

## Sources

- docs/plan.md, P5-1, P5-7, P5-29, P5-30, P5-37 and P5-38; docs/design.md, "Identity through an operation".
- [PR 303](0303-boolean-results-are-sewn-not-rebuilt.md): the result is sewn. [PR 307](0307-sew-edges-takes-caller-chosen-survivors.md) and [PR 308](0308-cut-edge-inverts-sewing.md): sewing, the cut, and which vertices each keeps.
- [PR 410](0410-new-vertices-where-edges-meet-faces.md): the new vertices, their positions and tolerances, and how far one can be from a face that it lists. [PR 432](0432-new-arcs-are-pieces-cut-at-the-new-vertices-and-judged-at.md): the arcs. [PR 447](0447-a-table-says-which-groups-are-kept.md): the choice for each group.
- crates/topology/src/boundary.rs (`remove_faces`), crates/topology/src/cut.rs (`cut_edge`), crates/topology/src/sew.rs (`sew_edges`), crates/topology/src/two_bodies.rs (`copy_from`), crates/kernel/src/new_vertices.rs (`describe`), crates/kernel/src/new_vertices/merge.rs (`position`, `covering`).
- Tests: crates/kernel/src/assemble/tests.rs and crates/kernel/src/assemble/tests/.
- No other kernel was consulted.

Edit (2026-12-27): the second part of P5-29 renames the entry of docs/enhancements.md that "Consequences" names to "Putting a boolean's result together: touching points, cavities, IDs, roles and copies".

Edit (2026-12-31): PR #PRNUM takes the Revisit on P5-38. Beside faces that are on one another, two kept sides of the first operand are right: that arc is not cut in the first operand and nothing is sewn there. It is still cut in the second. Any other two sides of one operand stay `Unpaired`.
