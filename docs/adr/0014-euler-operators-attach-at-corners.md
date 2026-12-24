## PR #14 — 2026-12-11

Euler operators attach edges at a `Corner`: a loop's lone vertex, or the start
of a given halfedge. Rejected: naming only the vertex, which is ambiguous once
it has two edges. Expensive to reverse, since every caller names corners.

`make_edge_vertex` only adds a vertex with no other edges. Rejected:
Mäntylä's general form, which splits a vertex and shares out its edges. That
moves the ends of edges whose curves are already fixed.

Operators do not check geometry. Rejected: checking that curves and p-curves
meet their vertices, which needs a tolerance in every operator and repeats what
`validate()` has to do anyway.

An operator that fails partway removes what it added. Rejected: leaving the
body for `validate()` to reject, which loses the caller's model.

Edit (2026-12-12): `validate()` does not check geometry either: it checks
links, counts, connectivity, finite positions and coincidence, not that curves
and p-curves meet their vertices. Nothing checks that yet. The reason to keep
it out of the operators still holds; where it should live instead is open.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/14; crates/topology/src/euler.rs:40 (`Corner`) and :16 (`EdgeGeometry`); euler.rs:149 (`make_edge_vertex`); Mäntylä, An Introduction to Solid Modeling (1988), cited at docs/design.md:1070 and for the operators at docs/design.md:274, for the rejected general form; euler.rs:7-8 (module docs, structure not geometry); crates/topology/src/validate.rs:168 (`validate`) and :209 (`validate_structure`); euler.rs:677 (`running_out_of_ids_partway_changes_nothing`). The rejected alternatives for the geometry check and for the rollback are the author's own, no source.

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/14; crates/topology/src/euler.rs:40 (`Corner`) and :16 (`EdgeGeometry`); crates/topology/src/euler.rs:149 (`make_edge_vertex`); Mäntylä, An Introduction to Solid Modeling (1988), cited at docs/design.md:1070 and for the operators at docs/design.md:274, for the rejected general form; crates/topology/src/euler.rs:7-8 (module docs, structure not geometry); crates/topology/src/validate.rs:168 (`validate`) and :209 (`validate_structure`); crates/topology/src/euler.rs:677 (`running_out_of_ids_partway_changes_nothing`). The rejected alternatives for the geometry check and for the rollback are the author's own, no source.
