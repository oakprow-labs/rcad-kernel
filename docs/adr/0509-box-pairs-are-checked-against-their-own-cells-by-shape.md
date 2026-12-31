# 509. Box pairs are checked against their own cells, by shape

Status: proposed, 2026-12-31.

## Context

P5-40 asks for all 2197 relations of two upright boxes through the public boolean, with cells as the oracle. The internal test `assemble/tests/end_to_end.rs` runs the same pairs through `run` and compares volume, area, lumps, genus and points, using the cells of `test-bodies`.

## Decision

- `crates/kernel/tests/box_pairs.rs` has an oracle of its own that uses nothing from the kernel or from `test-bodies`. Its cells lie between the ends of the two boxes.
- A result is refused as non-manifold if the filled or the empty cells round some point do not hold together through faces, else as a cavity if an empty cell cannot be reached from outside.
- A face is a connected stretch of boundary squares on the same faces of the two boxes. So the outline of an overlap stays (ADR 506). A tool that only stands on the target of a subtraction adds no face outline (ADR 505), and its edges are not sources of the target's edges.
- A vertex is where face outlines meet or turn, at a corner of a box, or where an edge of one box meets an edge of the other (docs/usage.md, Booleans).
- Shapes are compared as sets: vertex places, the two ends of each edge, and the corners of each loop of each face. The report's sources of each face and edge are compared too. The sources of vertices, what new edges and vertices are made from, and the parents stored in the body are left to the tests of the history.
- Turned boxes and other units are run for every 37th relation.

## Rejected

- Using `test_bodies::cells`: it is shared with the tests already there, so one mistake would pass both (the author's own).
- Comparing only counts of faces, edges and vertices: a wrong face in the right number would pass (the author's own).
- Whole turned sets of 2197: they do not fit the time the new tests may take (the author's own).
- Changing the internal end-to-end test: it stays beside the new one (CLAUDE.md, "Tests that go away").

## Consequences

- The tests make 13182 upright calls. They took 19 to 28 s in a debug build on a busy shared machine.
- The oracle holds only for boxes along the lattice axes.
- Revisit: the tests get too slow for CI; run the swapped order of union and intersection for a sample only, in the relation loop of `box_pairs.rs`. That is cheap and changes no API.
- Revisit: a merge of the faces on one plane (P5-53) is made part of the boolean; the face rule of the oracle would then join squares whatever faces they are on.

## Sources

docs/plan.md P5-40; docs/usage.md, Booleans; ADR 505; ADR 506; `crates/kernel/src/assemble/tests/end_to_end.rs`; `crates/kernel/tests/box_pairs.rs`. No other kernel was consulted.
