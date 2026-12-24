## PR #211 — 2026-12-13

Task P4-10, part c: ruled surfaces.
A ruled surface is always a `NurbsSurface`, degree 1 in `v` over `[0, 1]`, `v = 0` the first curve. Rejected: a `Plane` for two coplanar lines or a `Cylinder` or `Cone` for two circles, which makes the type depend on a planarity test (P4-Q8 in drafts/phase-4.md, a draft recommendation, also says splines always); `v` over a distance, since two curves have no one distance. This follows design.md (about line 520): the input's type picks the surface, and a spline's shape is not recognised afterwards.
Revisit: if a caller needs a `Plane` or `Cone` from a ruled surface; detect it in a separate function beside `ruled_surface` in `crates/construct/src/ruled.rs`, with no change to `ruled_surface`; cheap.
Two curves that coincide are not refused. Rejected: a new error in `ruled_surface`, since P4-13 and P4-28 hold the tolerance and context to check that sections are apart (enhancements.md).
Prior art: ruled surfaces as in Piegl and Tiller, The NURBS Book (the chapter on construction of common surfaces, recalled, not opened). Nothing taken from another kernel.
The function is `ruled_surface`. Rejected: `ruled`, a bare adjective beside `extrude_line` and `revolve_spline`.

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/211; docs/design.md:520-527 (the input's type picks the surface; a spline's shape is not recognised afterwards); crates/construct/src/ruled.rs:9 `RuledSurface` and :26 `ruled_surface`; docs/drafts/phase-4.md:1028 (P4-Q8, a draft recommendation: splines always); docs/enhancements.md:2165 (coincident curves, checks left to P4-13 and P4-28); docs/design.md:1090 (Piegl and Tiller, The NURBS Book). The rejected Plane or Cylinder by planarity test, v over a distance, and the name `ruled` are the author's own, no source.
