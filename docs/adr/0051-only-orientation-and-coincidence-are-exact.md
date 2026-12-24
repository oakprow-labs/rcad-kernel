## PR #51 — 2026-12-12

Phase 2 makes orientation and vertex coincidence exact from coordinates, and
leaves extent, parallel and full-turn checks as tolerant `f64` comparisons.
Rejected: exactness behind `Tolerance` alone, as the old task 16 had it, since
its helpers receive values already rounded. Each exact predicate lands with the
corpus update it causes. Rejected: separate predicate and corpus tasks, which
cannot both pass CI.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/51; docs/design.md:342-353 (exact orient2d and orient3d, our own implementation); docs/design.md:355-359 (exact vertex coincidence); crates/numeric/src/orientation.rs:66 and :103 (orient2d, orient3d); crates/numeric/src/tolerance.rs:144, :155 and :164 (is_zero, eq_within, is_parallel, which receive values already rounded); docs/plan.md:195-200 (why Tolerance alone cannot be exact, and why each predicate lands with its corpus update). Rejected options not cited above are the author's own, no source.

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/51; docs/design.md:342-353 (exact orient2d and orient3d, our own implementation); docs/design.md:355-359 (exact vertex coincidence); crates/numeric/src/orientation.rs:66 and :103 (orient2d, orient3d); crates/numeric/src/tolerance.rs:144, :155 and :164 (is_zero, eq_within, is_parallel, which receive values already rounded); docs/plan.md:195-200 (why Tolerance alone cannot be exact, and why each predicate lands with its corpus update); the PR body (task 15 rejects `Tolerance` as the only seam; design.md states both contradictory phrasings).
