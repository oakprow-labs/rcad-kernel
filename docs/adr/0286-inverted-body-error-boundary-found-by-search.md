## PR #286 — 2026-12-15

Chose to cover the inverted body's whole-target rule (#280, fixed in #285) at its own summed error, by a float-neighbour search between a failing (3e-9) and a meeting (1e-8) target, rather than at a fixed hand-picked target. Rejected restoring #285's dropped case (the inverted body meeting 3e-9): its faces sum to about 5.6e-9, so the rule does not promise it, and `assert_whole_best` keeps it as a failure. The search pins the `<=` boundary wherever the sum lands, so it does not need updating if the quadrature changes (the author's own reasoning).

Revisit: if the quadrature's error for this body moves outside 3e-9..1e-8; widen the bracket in crates/topology/tests/volume.rs. Cheap to change: test only.

Sources: issue https://github.com/oakprow-labs/rcad-kernel/issues/280; PR #285 and its body; crates/topology/tests/volume.rs (`assert_whole_best`, `assert_flip`).
