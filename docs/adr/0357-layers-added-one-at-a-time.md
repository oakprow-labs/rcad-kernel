## PR #357 — 2026-12-22

P4-21, part 2: a capped solid can have several layers. `LayeredGeometry::with_layer(sides, end)` adds one past the end, and the end cap closes the new end. Sheets, and rings of one or two edges, follow in their own PRs, so the task's box stays open.
- Layers are added one at a time to a solid that already has one, so there is always a layer and always one more ring than layers. Rejected: a constructor that takes a list of rings and a list of sides, which needs an error for no layers and one for lists that do not match. Rejected: changing the arguments of `solid`, which breaks a name already in use.
  Revisit: if a caller has its rings in one list and has to take it apart; a second constructor can be added without breaking callers.
- The ring between two layers has the p-curves of the finished stack: its `along` p-curves are on the next layer's sides, not on the end cap. Rejected: `with_layer` taking new p-curves for the ring it covers, which gives the same ring twice.
- Each layer keeps its own side faces, even where two layers have one surface. Rejected: merging them, which would make the counts and the roles depend on the geometry.
  Revisit: not cheap once an operation relies on one face for each segment and layer; a caller can give one layer instead.
- The builder does not look at the order of the rings. A stack that folds back passes `validate` and `validate_geometry`, and its volume can be positive, so the doc comment asks for the rings in order. Rejected: checking it here, because the builder is not told which way the stack goes.
  Revisit: when a check that a body does not cross itself exists; docs/enhancements.md has the entry.
- Layers that meet only within a tolerance are for the caller to loosen, on the vertices and edges of the ring between them, after the build. Rejected: a tolerance argument here, since the builder makes no geometric check.

Sources (lines as of 4be02b6): docs/plan.md:1439-1459 (P4-21); docs/plan.md:1542-1553 (P4-28, one layer for each pair of sections); docs/plan.md:773 (whether a body crosses itself waits for phase 5); docs/decisions/PR-350.md (part 1); crates/topology/src/euler.rs:149 and :239 (the two operators each layer uses); crates/construct/src/loft.rs:34 (the `with_*` form); crates/kernel/tests/layered_stack.rs:152 (the stack that folds back). The rejected options are the author's own, with no source.
