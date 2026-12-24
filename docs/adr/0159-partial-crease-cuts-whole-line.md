## PR #159 — 2026-12-13

P4-5 part 3, cutting surfaces at creases.
- A partial crease cuts its whole line. Rejected: cutting a part of a line, which leaves pieces that are not rectangles in the parameters.
- Surface cuts return `out[i][j]`, strips in `u` each cut in `v`. Rejected: a flat list, which loses the neighbours' indices.
- `split_at_u` and `split_at_v` insert the knot to full multiplicity and cut the net. Rejected: restricting twice, which would not share a row bit for bit.

Edit (2026-12-13): `split_at_u` and `split_at_v` use task 28's `insert_knot_u` and `insert_knot_v`; with the owner's OK, P4-5's dependency line in plan.md now names 28.
Revisit: a partial crease cutting its whole line, when trimmed or non-rectangular faces exist; `split_at_creases` in `crates/nurbs/src/crease.rs` would cut only the covered range, which changes its return type and its callers. The `out[i][j]` grid is cheap to reverse: a flat list is a wrapper over it.

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/159; split_at_creases at crates/nurbs/src/crease.rs:314 (cuts whole lines at :330 and :340, out[i][j] grid built at :335-345); split_at_u at crates/nurbs/src/surface_split.rs:19 and split_at_v at :42; insert_knot_u at crates/nurbs/src/surface.rs:161 and insert_knot_v at :168; the dependency line naming 28 at docs/plan.md:1398 (task 28 at :414). The rejected cutting of part of a line, flat list and restricting twice are the author's own, no source.
