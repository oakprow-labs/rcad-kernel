## PR #127 — 2026-12-13

Test gaps from the stress test of 88de55b.
- An arc with the wrong `same_sense` stays accepted on import, and is recorded in enhancements.md. Rejected: a check in import alone, which would repeat part of S3b and not cover planes.
  Revisit: when S3 or S8 is done; import can then run them.
- The fault that takes the lowest ID for `last_id` gets no test, since loading moves past every ID in the record anyway. Rejected: asserting the field, which pins a value nothing reads.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/127; docs/enhancements.md:1754 (the wrong-sense arc limit); crates/step/src/import/model.rs:498 and :507 (`same_sense` read from an `EDGE_CURVE` and used to pick the curve's ends); docs/plan.md:840 (S3b) and docs/plan.md:1242 (S8), the tasks named in the Revisit; crates/step/src/import/assemble.rs:299 (`last_id` taken as the largest ID). The rejected options are the author's own, with no source.

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/127; docs/enhancements.md:1754 (the wrong-sense arc limit); crates/step/src/import/model.rs:495 (`EDGE_CURVE`), :498 and :507 (`same_sense` read from it and used to pick the curve's ends); docs/plan.md:840 (S3b) and docs/plan.md:1242 (S8), the tasks named in the Revisit; crates/step/src/import/assemble.rs:299 (`last_id` taken as the largest ID). The rejected options are the author's own, with no source.
