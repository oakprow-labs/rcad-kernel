## PR #100 — 2026-12-12

- The test files are built from the golden cylinder by editing its text. Rejected: a new golden file, which would fix one position of the hole, where the risk is in how the position relates to the seam; and building the body with Euler operators and exporting it, which would test import only against our own exporter.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/100; crates/step/tests/import_holes.rs:13 (the golden cylinder file read by include_str!) and :20 (the `edit` helper that builds the test files from its text); the rejected Euler-operator option rests on docs/design.md:274 (Euler operators, "Mäntylä's MVFS, MEV, MEF, KEMH"), cited in docs/design.md:1070 as Mäntylä, An Introduction to Solid Modeling (1988); the rejected new-golden-file option has no source (the rejected option is the author's own, no source).
