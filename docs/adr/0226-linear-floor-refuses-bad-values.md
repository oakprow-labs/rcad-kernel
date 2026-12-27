## PR #226 — 2026-12-13

T1, part 1. `Tolerance::with_linear_at_least` returns a `Result` and refuses a value that is not positive and finite, even one below the tolerance; a larger value is used as given and a smaller or equal one gives back `self`, so the result is always one of the inputs. Rejected: an infallible helper that treats bad input as the session's, which hides a corrupt value; an `Option<f64>` parameter, which mixes "absent" into a numeric helper.
Revisit: if every caller already holds a checked value; make it infallible in crates/numeric/src/tolerance.rs. Cheap, a signature change.

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/226; `Tolerance::with_linear_at_least` crates/numeric/src/tolerance.rs:111, refusing with `ToleranceError::NotPositiveFinite` at :113 (declared at :64); behaviour tests crates/numeric/tests/tolerance_at_least.rs. The rejected infallible helper and `Option<f64>` parameter are the author's own, no source.
