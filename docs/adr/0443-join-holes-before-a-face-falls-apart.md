# 443. Holes are joined to the loop that is split before a face falls apart

Status: proposed, 2026-12-26.

## Context

Part 1 of P5-25 ([ADR 0442](https://github.com/oakprow-labs/rcad-kernel/blob/f7ac368c76da32394c3075d74475416cda18ea1c/docs/adr/0442-split-faces-along-open-chains.md)) refused every face with holes. The plan asks for a chain between two loops of one face. MEF leaves the other loops of a face where they are, so a face that is split too early can keep a hole that belongs to the new piece. An arc can also start and end on one hole, and MEF does not know which of the two loops it makes is still a hole.

## Decision

- The arcs of a face are added in two passes. First those that split nothing: an arc to a new vertex (MEV), and an arc between two loops (MEKH). Then the arcs with both ends on one loop (MEF). So all holes that chains join are joined while everything is on one face, whatever order the arcs come in.
- MEKH makes its edge run from the kept loop to the hole. Where the arc's curve runs from the hole to the outer loop, the edge is made against it and then replaced by one that runs with it, as ADR 0442 has it for MEV.
- When an arc splits the loop of a hole, the new face gets the loop with the larger signed area in (u, v), or the smaller one if the normal of the surface points into the solid. The two areas add up to the hole's, so they differ by at least the area of the hole, however thin the new piece is. The sign of the difference must be certain beyond rounding (`SignedArea::winding`), else `SidesUnclear`.
- A face that falls apart while it has a hole that no chain joins to the loop that is split is `FaceHasHoles`. One hole may be split by itself while the outer loop is untouched and there is no other hole: what is left of it stays a hole of the old face.
- A single chain between two loops joins them, and the face stays whole. It is then a `LooseChain`, as is every arc with one piece on both sides.
- One arc from a corner back to itself stays `ClosedAtCorner`.
- Nothing is public.

## Rejected

- Adding the arcs in the order they come, and moving a hole to the other piece afterwards: `topology` has no operator for that, and P5-26 gives the rule for placing holes. The author's own.
- Adding chains that reach the outer loop first and splitting as they come: a hole that a later chain joins to the new piece would still be on the old one. The author's own.
- Judging the new loop by the sign of its own area: a piece about as thin as the tolerance can have an area of the wrong sign, because the ends of its edges are only within the tolerance of their vertices. The author's own.
- Accepting a single chain between two loops as a result: an arc of two boundaries has the other solid on one side only, so one piece cannot be on both. The author's own.
- Guessing the piece for a hole that no chain joins: it can be wrong without an error ([ADR 0442](https://github.com/oakprow-labs/rcad-kernel/blob/f7ac368c76da32394c3075d74475416cda18ea1c/docs/adr/0442-split-faces-along-open-chains.md)).
- Splitting along one arc from a corner to itself here: a clockwise arc and one on the loop of a hole each need their own case, and P5-26 makes closed curves with a closed MEF anyway ([docs/plan.md](https://github.com/oakprow-labs/rcad-kernel/blob/f7ac368c76da32394c3075d74475416cda18ea1c/docs/plan.md), P5-26).

## Consequences

- A plate cut through its holes, a tube cut along, and a box over the edge of a hole are split. A cut that misses a hole of a face that falls apart waits for P5-26.
- The area rule knows lines, circles, ellipses and splines in (u, v). Any other p-curve on the loop of a hole that an arc splits is `SidesUnclear`.
- Limits: [docs/enhancements.md](https://github.com/oakprow-labs/rcad-kernel/blob/f7ac368c76da32394c3075d74475416cda18ea1c/docs/enhancements.md), "Split faces: what is refused, and what is only checked at the ends of an arc".

Revisit: when P5-26 places holes; let `close` in `crates/kernel/src/split_faces.rs` split a face with other holes and place them afterwards, instead of `FaceHasHoles`. Cheap, nothing is public or saved.

## Sources

- [docs/plan.md](https://github.com/oakprow-labs/rcad-kernel/blob/f7ac368c76da32394c3075d74475416cda18ea1c/docs/plan.md), P5-25, P5-26, P5-28 and P5-29.
- [docs/adr/0442-split-faces-along-open-chains.md](https://github.com/oakprow-labs/rcad-kernel/blob/f7ac368c76da32394c3075d74475416cda18ea1c/docs/adr/0442-split-faces-along-open-chains.md).
- [crates/topology/src/euler.rs](https://github.com/oakprow-labs/rcad-kernel/blob/f7ac368c76da32394c3075d74475416cda18ea1c/crates/topology/src/euler.rs) (`make_edge_kill_hole`, `make_edge_face`, `kill_edge_face`), [crates/geometry/src/signed_area.rs](https://github.com/oakprow-labs/rcad-kernel/blob/f7ac368c76da32394c3075d74475416cda18ea1c/crates/geometry/src/signed_area.rs), [crates/topology/src/validate.rs](https://github.com/oakprow-labs/rcad-kernel/blob/f7ac368c76da32394c3075d74475416cda18ea1c/crates/topology/src/validate.rs) (`winding`).
- The Euler operators are after Mäntylä, An Introduction to Solid Modeling (1988), as crates/topology/src/euler.rs cites it.
- No other kernel's code was read.

(Already in the branch: a paragraph "Edit (2026-12-26): PR #443 ..." at the end of docs/adr/0442-split-faces-along-open-chains.md. The PR script fills in the number.)

Edit (2026-12-26): PR #PRNUM places the holes that no chain joins, as the `Revisit` line has it. `FaceHasHoles` is left for a hole whose side is not certain. The bound of the signed areas now also has what the gaps between p-curves at the corners can change, so a curve about as thin as those is `SidesUnclear`.
