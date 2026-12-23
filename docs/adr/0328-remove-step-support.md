## PR #328 — 2026-12-19

STEP support is removed from rcad-kernel ahead of release 4 (GP, 2026-12-19). The whole `step` crate (Part 21 reader and writer, export and import, its tests and golden files) is removed from the workspace, CI, README and docs. The code stays in git history: the last dev commit that has it is 1486936. STEP support is not on the current roadmap.

Rejected: keeping the crate behind a cargo feature or as an excluded workspace member (the code would still ship in the tree).

Plan, design and docs: the STEP track and "X. STEP files" sections of `docs/plan.md` and the STEP section of `docs/design.md` are reduced to one line. The plan tasks that were only about STEP (B5, B6, S4 to S6, G9 to G11, T3, V2, P4-31) are deleted; tasks that mentioned STEP in passing (B7, S7, G4, G8, P4-32, P5-12, P5-31 and others) are reworded. P4-32 and P5-31 now check saving and loading in place of the removed round trip, and their dependencies on the removed tasks are dropped. The same scrub was applied to the drafts, `docs/enhancements.md`, `docs/test-changes.md`, `docs/PROGRESS.md` (its STEP rows are gone, so the score and the README status table and pictures were regenerated), `SECURITY.md` and `CONTRIBUTING.md` (GP, 2026-12-19). Three scrub agents did the edits; they changed docs only. Earlier `docs/decisions/` files are append-only and were left as they are. `CHANGELOG.md` and `docs/STATUS.md` are written at release and are not touched here. Over-reach to check: the draft `docs/drafts/tracks.md` also lost the done task G8 (seam placement), and the phase-6 draft lost the "import as a feature" idea.

CI: `.github/workflows/` drops `-p step` from the test groups, renames the Windows `step` matrix entry to `records`, and removes the nightly `step-golden` job. The guard's lost-test check is allowed for this PR only (entries in /data/rcad/GUARD-ALLOW, GP, 2026-12-19). GP approved these edits.

Revisit: to bring STEP back, restore it from history with a normal PR (`git checkout 1486936 -- crates/step`, then the workspace member and CI lines).
