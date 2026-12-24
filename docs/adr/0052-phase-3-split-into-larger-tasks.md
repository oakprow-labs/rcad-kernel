## PR #52 — 2026-12-12

Phase 3 is decomposed early into 13 larger tasks, under the owner's waiver of
the 20-30 minute review limit during the alpha push. Rejected: the brief's 23
smaller candidate tasks. Degree elevation moves to phase 4. Rejected: phase 3,
since fitting takes its degree from the caller and only lofts need matching
degrees. Work runs in parallel bundles, each followed by a breaker pass before
its dependants start. Rejected: strictly serial tasks with review as the only
check.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/52; docs/plan.md:146-148 (how phases 2 and 3 run, parallel bundles with a breaker pass); docs/plan.md:173-177 (wave table); docs/plan.md:286-288 (owner's waiver of the review limit); docs/design.md:463-466 (degree elevation arrives in phase 4, fitting takes its degree from the caller). Rejected options not cited above are the author's own, no source.

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/52; docs/plan.md:146-148 (how phases 2 and 3 run, parallel bundles with a breaker pass); docs/plan.md:173-177 (wave table); docs/plan.md:286-288 (owner's waiver of the review limit); docs/design.md:463-466 (degree elevation arrives in phase 4, fitting takes its degree from the caller). The rejected 23 smaller tasks and strictly serial tasks are the author's own, no source.
