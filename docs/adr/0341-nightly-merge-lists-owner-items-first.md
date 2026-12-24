## PR #341 — 2026-12-19

Nightly 2026-12-19 into `gpullela/dev`: the task PRs #333 to #340. The decisions for each are in their own `docs/decisions/PR-N.md`; this PR adds none of its own. Chosen: merge the nightly as one PR, with GP's items listed at the top of its description. Rejected: opening each task PR into `gpullela/dev` separately (author's own: one PR keeps a single review and a single CI run on the combined head).

Revisit: if one task in the nightly is rejected, revert its merge commit on `gpullela/dev`; cheap, no format change.
