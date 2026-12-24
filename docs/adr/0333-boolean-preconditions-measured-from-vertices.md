## PR #333 — 2026-12-19

P5-19, the preconditions of a boolean. Sources: docs/drafts/phase-5.md Q3 (lines 772-778) and Q7; docs/design.md lines 706-711. The choices below where the draft is silent are the author's own.

**Extent of the model:** the longest side of the axis-aligned box around every vertex of both bodies, compared with `<=` against 1e11 tolerances. Rejected: the box diagonal (needs a `sqrt`, so exactly 1e11 cannot be tested exactly); the distance from the origin (that is `transform`'s rule and depends on placement). Revisit: if curved faces matter, use per-edge and per-face bounds; the limit is in docs/enhancements.md; change `Tolerance::max_extent` and the extent helper in `kernel`.

**Guard band:** vertices are paired within one operand, lower stable ID named first, because the contract's "first is of the first operand" cannot apply to two vertices of one body. The first pair found in a sweep by x is reported. Vertices that coincide (each widened by its stored tolerance, compared at the larger) are skipped. The band is `guard_band()` of the options' tolerance, strictly more than 100 tolerances. Rejected: reporting the closest pair (a full search for no benefit). Revisit: if callers need the closest pair; replace the sweep with a nearest-pair search in the same function.

**Shared IDs:** compared within vertex, edge and face. Rejected: across all six entity kinds, since IDs are unique across kinds within one source, so a collision across sources shows in the same kind. Revisit: cross-kind collisions between unrelated sources.

**Comparison:** `within_or_at(a, b, Tolerance)` mirrors `coincident` and takes a `Tolerance`. Rejected: a bare `f64` limit, which would bypass the tolerance rules.

**Check order:** sheet kind, stored tolerance over the growth limit, geometric validity, shared IDs, size, guard band; first operand before second inside each step. The tolerance check runs before validity so the cause is named rather than reported as a structure error.
