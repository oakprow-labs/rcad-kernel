## PR #237 — 2026-12-14

P4-13 part 1: `Parameterization::parameters_from_distances` in `fit`. No alternative was recorded at the time.
- P4-13 computes the parameters across sections once for all segments, from distances it measures itself between sections (rows of weighted points), so `fit` takes the distances. `Parameterization::parameters` (points) now measures the steps and calls it, so there is one weighing, summing and normalising routine, and the two cannot differ in the last bit.
- A distance that is NaN or negative is the new `FitError::InvalidDistance { index }`; zero or `-0.0` is `RepeatedPoint` at the point after it; infinite is `Overflow`; no distances is `TooFewPoints { count: 1 }`. Existing variants are reused where the point-based call gave them.
Revisit (names): `parameters_from_distances` and `InvalidDistance` are provisional until the owner confirms them; renaming touches crates/fit/src/parameters.rs and error.rs, the tests, usage.md and construct's loft.rs. Cheap before a release, breaking after.

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/237; crates/fit/src/parameters.rs:77 (`parameters_from_distances`), :52 (`parameters`) and :132 (the call to it); crates/fit/src/error.rs:19 (`InvalidDistance`) and :17 (`RepeatedPoint`). The names are the author's own, no source. No rejected option is recorded, so none is cited.
