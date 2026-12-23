## PR #36 — 2026-12-12

The cylinder's rims are closed edges, one vertex each, made by closed MEFs;
the side is the first face. Rejected: splitting each rim into two arcs at a
second vertex, which avoids closed edges but doubles the rim edges, and the
operators already handle closed edges.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/36; crates/topology/src/euler.rs:227 (`make_edge_face` doc: the two corners can be the same, and the edge is then closed); crates/topology/tests/cylinder.rs:146-149 (`build`: closed edges round the lone vertex and at the top of the seam); docs/design.md:274 (Mäntylä's MVFS, MEV, MEF operators); docs/design.md:1070 (Mäntylä, *An Introduction to Solid Modeling* (1988)); docs/design.md:441-443 (the cylinder as the smallest shape that exercises the stack). The rejected option is the author's own, with no source.

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/36; crates/topology/src/euler.rs:227 (`make_edge_face` doc, signature at :239: the two corners can be the same, and the edge is then closed); crates/topology/tests/cylinder.rs:146-149 (`build`: closed edges round the lone vertex and at the top of the seam); docs/design.md:274 (Mäntylä's MVFS, MEV, MEF operators); docs/design.md:1070 (Mäntylä, *An Introduction to Solid Modeling* (1988)); docs/design.md:441-443 (the cylinder as the smallest shape that exercises the stack). The rejected option is the author's own, with no source.
