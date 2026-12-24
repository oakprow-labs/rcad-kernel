## PR #103 — 2026-12-12

Design decisions for the work before and through phases 4 and 5, and the features phase. The owner accepted them; the wording of design.md and plan.md is approved separately. Details are in docs/drafts/.
- **Goal:** at least comparable to other kernels, open ones above all, with correctness still first. A typed error for an unsupported case is a stage, and names the task that lifts it. Rejected: permanent refusals.
  Revisit: per case, when its task is planned.
- **Plan size:** plan.md takes 23a, the body-kind tasks and phase 4's first version with what it waits for. Rejected: adding every drafted task now, since later sizes depend on code that doesn't exist.
  Revisit: at the end of each phase.
- **Extrude and revolve keep exact shapes** where the type exists: planes and cylinders now, more as surfaces are added. Rejected: always NURBS, one code path but a box would lose its planes.
  Revisit: if the special cases multiply; the change is in the construction code only.
- **A revolved profile mixing lines and splines** keeps the cylinder and fits the shared edge's p-curve on the spline side. Rejected: making the whole revolution NURBS.
  Revisit: if fitted p-curves prove too loose there.
- **A collapsed loft side** is a marker on the loop corner, which the winding check follows. Rejected: a zero-area face, and an edge with no twin; and skipping the marker, which makes a full sphere's loop degenerate.
  Revisit: costly, since records hold it.
- **Lofts are strict about section counts,** with a helper that splits sections at given points, and later automatic matching whose choice the caller sees. Rejected: guessing inside the loft, which can twist a surface unnoticed.
  Revisit: cheap; the helpers sit on top.
- **Intersection curves** are exact where a closed form exists, else fitted NURBS with the error as the edge's tolerance. Rejected: a procedural curve type, which every algorithm and file format would have to support.
  Revisit: if refinement is needed; the parent faces are recorded, so a curve can be recomputed.
- **Tolerance per vertex and edge,** compared at the larger, growing to about 10 times the tolerance of the model worked on (for an import, the import's). Rejected: measuring from the kernel default, which leaves an imported body no room; and 100 times, which is the guard band itself.
  Revisit: the 10 is provisional until tried on real files.
- **A boolean consumes its operands;** whole faces and edges keep their IDs, and pieces get new ones and record their parents. Rejected: operands that survive, which puts one ID on two live entities (PR #12).
  Revisit: costly once the feature tree binds to IDs.
- **Boolean results are sewn along imprints,** after a short comparison with building shells from known counts. Operands are always validated. Rejected: trusting callers, since the kernel is called over FFI.
  Revisit: after that comparison; validation, if profiles show it matters.
- **Crates:** `construct` and `intersect` do geometry, `kernel` builds bodies. Rejected: everything in `kernel`.
  Revisit: cheap until the crates are published.
- **Formats:** the roadmap leads to AP242, and every new shape must round-trip through it. AP214 is read and written, AP203 read only, STL and 3MF written. Rejected: writing AP203 now, since its required data can't be confirmed from free sources whose terms allow it; IGES; mesh import.
  Revisit: AP203 output when such a source, or a purchase the owner approves, exists.
- **Import repair** is a separate step that reports every change, and strict import stays. Rejected: healing on import, which changes geometry silently; and mesh repair.
  Revisit: if real files need repairs outside its list.
- **A features phase** (chamfers, fillets, offsets, draft, shelling) sits between booleans and the feature tree, and face offsets work on imported bodies. Rejected: after the feature tree, which would have nothing to replay.
  Revisit: its tasks are provisional until phase 5 is done.
- **Basic tessellation and STL come early,** for planes and cylinders, beside phase 4. Rejected: waiting for phase 7, with no way to look at results until then.
  Revisit: if it takes review time that phase 4 needs.
- The merged text for design.md's rendering section is a proposal and not decided here.

Edit (2026-12-13): PR #113 decides the CPU method, the mesh rules and the mesh files for design.md's rendering section. The render layer is still open.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/103; docs/design.md:1042 (the entity tolerance growth limit, provisionally 10x); crates/step/src/context.rs:6 (the AP242 schema name, for the roadmap toward AP242); https://github.com/oakprow-labs/rcad-kernel/pull/12 (stable IDs, cited by the entry for operands keeping IDs); https://github.com/oakprow-labs/rcad-kernel/pull/113 (the later decision on the rendering section, named in the entry's Edit); crates/construct and crates/kernel exist in the checkout, crates/intersect does not yet. The AP214 and AP203 choices differ from docs/design.md:29 and :619, which say neither is supported; the entry's other rejected options are the author's own, no source.
