## PR #140 — 2026-12-13

Task 33, last part: the hard-input corpus for fitting. Task 33 is complete.
- Cases record the current answer, wrong ones included, beside the right one worked from how the input was built. Rejected: recording only cases the fits get right, which hides the limits; and `#[should_panic]` or ignored tests for the wrong ones, which would not notice a change.
- A recorded number is rewritten with a reason in this file, never loosened. Numbers from sampling or a cancellation have a tolerance stated beside them. Rejected: one wide tolerance for all.
- The corpus follows the algorithms, where design.md asks for it first, since tasks 31 and 32 were done. Rejected: moving it to phase 4, where lofts need these cases.
  Revisit: lofts and booleans, whose corpora come before the code.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/140; crates/fit/tests/corpus_hard_inputs.rs:1-10 (module doc: wrong answers recorded beside the right ones, a changed number is a finding, not a test to loosen); crates/fit/tests/corpus_hard_inputs.rs:28 `close` (the tolerance check); docs/design.md:1024-1026 ("Corpus before algorithm", booleans and lofts). Rejected options not cited above are the author's own, no source.

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/140; crates/fit/tests/corpus_hard_inputs.rs:1-10 (module doc: wrong answers recorded beside the right ones, a changed number is a finding, not a test to loosen); crates/fit/tests/corpus_hard_inputs.rs:28 `close` (the tolerance check); docs/design.md:1024-1026 ("Corpus before algorithm", booleans and lofts); docs/plan.md:479 (task 33 holds the corpus). The rejected recording only right cases, should_panic or ignored tests and one wide tolerance are the author's own, no source.
