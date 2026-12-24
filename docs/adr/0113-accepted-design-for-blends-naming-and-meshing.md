## PR #113 — 2026-12-13

The owner accepted the recommendations for the features phase and phases 6 and 7. design.md has the full text.
- **IDs:** a trimmed face is a piece and gets a new ID, even when one piece is left; a moved face keeps its ID. Rejected: keeping the ID of a single piece, since a slightly wider cut would then change the names.
- **Torus:** the tube may reach or pass the ring radius when the domain stays on the outer part. Rejected: refusing it, which refuses ordinary pins; and a spline there. This replaces the rule in G7, G10 and P4-27.
- **Crates:** `blend`, `history`, `tessellate` and `mesh-files`. Rejected: blend surfaces and the tree inside `kernel`, and mesh files inside `tessellate`.
- **Blends** are built from their contact curves. Rejected: booleans with a wedge, which lose precision where surfaces are tangent.
- **Persistent naming:** a reference stores what made the entity, and an unclear one is an error. Rejected: scoring the best match, which can't tell when it is wrong.
- **Steady IDs:** the document gives a known name its old ID back on replay. Rejected: new IDs on every replay, which discard every mesh and selection.
- **Saved document:** its own versioned format that holds the steps. Rejected: the debug JSON, which promises no stability; and STEP, which doesn't carry the steps.
- **Meshing** runs on the CPU in `f64`. Rejected: compute shaders, which work in `f32` and can't share edge points exactly.
  Revisit: if the CPU proves too slow for display.
- **Mesh tolerance** has no default. Rejected: picking one now, which is hard to change later.
- **STL** is an error when `f32` would move a point by more than the limit. Rejected: only reporting it.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/113; docs/design.md:200-210 (IDs: trimmed face is a piece, moved face keeps its ID); docs/design.md:400-404 (torus tube radius; refusing and a spline rejected); docs/design.md:937-945 (crates blend, history, tessellate, mesh-files); docs/design.md:714-722 (persistent naming, scoring rejected); docs/design.md:731-736 (steady IDs); docs/design.md:603-611 (saved document); docs/design.md:826-829 (blends, wedge rejected); docs/design.md:896-901 (CPU f64 meshing, revisit); docs/design.md:133-138 (no default mesh tolerance); docs/design.md:906-909 (STL f32 limit); docs/plan.md:1024-1028 (G7), :1060 (G10), :1765 (P4-27). Rejected options not cited above are the author's own, no source.

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/113; docs/design.md:200-210 (IDs: trimmed face is a piece, moved face keeps its ID); docs/design.md:400-404 (torus tube radius; refusing and a spline rejected); docs/design.md:937-945 (crates blend, history, tessellate, mesh-files); docs/design.md:714-722 (persistent naming, scoring rejected); docs/design.md:731-736 (steady IDs); docs/design.md:603-611 (saved document); docs/design.md:826-829 (blends, wedge rejected); docs/design.md:896-901 (CPU f64 meshing, revisit); docs/design.md:133-138 (no default mesh tolerance); docs/design.md:906-909 (STL f32 limit); docs/plan.md:1024-1028 (G7), :1060 (G10), :1765 (P4-27); docs/design.md:961-966 (crate layout rejections).
