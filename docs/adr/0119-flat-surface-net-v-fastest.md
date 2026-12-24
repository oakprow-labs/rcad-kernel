## PR #119 — 2026-12-13

Task 27, construction and points of surfaces.
- The control net is one flat list, with `v` fastest. Rejected: nested lists, which can be ragged and need an allocation a row; and `u` fastest, where a row in `v` is not one slice.
  Revisit: before surfaces are saved (task 28); after that the order is in files.
- A surface is a struct of its own over shared private functions. Rejected: one generic core for curves and surfaces, since a surface has two knot vectors and exists only in 3D.
- Points are evaluated in `v` and then in `u`, always. Rejected: the cheaper direction first, which would change the bits when degrees are exchanged, for at most a factor of two.
- There is no `control_point(i, j)` yet. Rejected for now: adding it without a caller.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/119; crates/nurbs/src/surface.rs:64 (NurbsSurface, its own struct), :45-47 (flat net, v fastest), :226 (local_row), :250 (de Boor in v then u); crates/nurbs/src/deboor.rs:95 (shared loop run); no control_point accessor exists in crates/nurbs/src; docs/plan.md:401 (task 27). Rejected options not cited above are the author's own, no source.
