## PR #267 — 2026-12-15

S8 stays unticked until loops follow marker paths of every p-curve type; its sub-items S8a and S8b get their own ticked boxes (GP, 2026-12-15). Rejected: ticking S8 with the curved marker paths left to P4-19 and [docs/enhancements.md](../enhancements.md), as [PR #266](0266-spline-loops-judged-by-signed-area.md) did. P4-19 covers only `Line2` markers, so S8's "of any type" would not be met. Cheap to reverse: one box in [plan.md](../plan.md).

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/267; docs/plan.md:1255 (S8, "of any type"); docs/plan.md:1627 and :1629 (P4-19 covers only `Line2` markers); crates/topology/src/validate.rs:705 (`winding`) and :733 (the `Line2` marker arm); docs/enhancements.md:2906 (Marker paths of other types in the winding check); https://github.com/oakprow-labs/rcad-kernel/pull/266 (the PR that ticked S8, the rejected option).

Edit (2026-12-27): PR #PRNUM judges curved marker paths, so S8 is ticked. See the file of that PR.
