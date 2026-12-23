## PR #105 — 2026-12-12

plan.md takes the shared tasks that phase 4's first version waits for, from docs/drafts/tracks.md.
- The tasks keep their draft labels (B1, T1, S3). Rejected: continuing plan.md's numbers, since the drafts refer to these tasks hundreds of times and every reader would need a table to match them.
  Revisit: cheap until tasks are done and cited in merged PRs.
- B7, which replaces the two-sided sheets, goes in although phase 4 doesn't wait for it, so that the body-kind work ends without two ways to store a sheet. Rejected: leaving it in the drafts.
- S6 reads only patches bounded by constant-parameter edges, and fits the p-curve of an edge that runs along one with another parameter, such as a circle shared with a cylinder. Rejected: an exact line there, which is the right path at the wrong parameter; and trimmed patches now, which need phase 5's nearest-point search.
  Revisit: when phase 5 has that search; trimmed patches become a task of their own.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/105; docs/plan.md:886-913 (S6: an edge with another parameter is fitted as a p-curve, and trimmed patches wait for phase 5's nearest-point code); docs/design.md:253-256 (the p-curve terms, with Parasolid's SP-curve name); docs/design.md:260-262 (a p-curve shares its edge's parameter, which is the reason an exact line is wrong there); docs/plan.md:689 and docs/drafts/tracks.md:273 (B7); docs/drafts/tracks.md:3 (the draft labels). The rejected numbering and the rejected leaving of B7 in the drafts have no source (the rejected option is the author's own, no source).
