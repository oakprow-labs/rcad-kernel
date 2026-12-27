## PR #22 — 2026-12-12

`kill_edge_make_hole` makes a hole of the part its halfedge runs to. Rejected:
working out which part is inside, which needs geometry.

A hole moves to another face by joining it to a loop, splitting the face and
cutting it free. Rejected: a separate operator to move one, which would repeat
what these three already do.

No operator changes the genus, so a hole through a solid cannot be built yet.
Rejected: adding Mäntylä's KFMRH here, which is outside the task and not needed
by the box or the cylinder.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/22; the part-becomes-hole choice is `kill_edge_make_hole` at crates/topology/src/euler.rs:373, with its caller-chooses doc at euler.rs:366-367; moving a hole by its loop is tested at crates/topology/tests/euler.rs:1000 (`a_hole_moves_to_the_new_face_by_way_of_its_loop`); the operator set (KEMH and inverses) is docs/design.md:274; KFMRH is named at docs/design.md:306 and as P4-20 in docs/plan.md:1651-1652; Mäntylä (1988), docs/design.md:1070. The rejected inside-part test and the separate move operator have no source (the author's own).

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/22; the part-becomes-hole choice is `kill_edge_make_hole` at crates/topology/src/euler.rs:373, with its caller-chooses doc at crates/topology/src/euler.rs:366-367; moving a hole by its loop is tested at crates/topology/tests/euler.rs:1000 (`a_hole_moves_to_the_new_face_by_way_of_its_loop`); the operator set (KEMH and inverses) is docs/design.md:274; KFMRH is named at docs/design.md:306 and as P4-20 in docs/plan.md:1651-1652; Mäntylä (1988), docs/design.md:1070. The rejected inside-part test and the separate move operator have no source (the author's own).
