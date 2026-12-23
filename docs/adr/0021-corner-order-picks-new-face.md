## PR #21 — 2026-12-12

`make_edge_face` returns the halfedge on the new face, so the order of its
corners decides which side is new. Rejected: always the old face's side, where
undoing the split would need the twin. Expensive to reverse, since every caller
depends on it.

A split can put the new face on another surface, given a p-curve for each
halfedge that moves. Rejected: always sharing the surface, which needs a
separate operator to change it before solids with faces on different surfaces
can be built.

Holes stay with the old face when it is split. Rejected: sorting them between
the two, which needs geometry that operators do not look at.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/21; returned halfedge on the new face and corner order, crates/topology/src/euler.rs:221 (doc of `make_edge_face`, signature at :239); new face on another surface with p-curves, crates/topology/src/euler.rs:230-231 and :239; p-curves stored per halfedge, docs/design.md:253-262; Euler operators (Mäntylä), docs/design.md:271-275 and reference docs/design.md:1070 (Mäntylä, An Introduction to Solid Modeling, 1988); holes stay with the old face, crates/topology/src/euler.rs:223-224. The rejected options (always the old face's side; always sharing the surface; sorting holes by geometry) have no source: the rejected option is the author's own, no source.
