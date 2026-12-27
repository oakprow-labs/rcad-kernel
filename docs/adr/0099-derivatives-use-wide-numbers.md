## PR #99 — 2026-12-12

- Derivatives run on numbers with a separate exponent where the local weights are over 2^100 apart, or where `f64` overflows on the way. Rejected: keeping the 2^-969 limit, which let wrong answers through; refusing each order that underflows, which also refuses right ones; and wide numbers for every curve, which are slower for no gain.
  Revisit: if the switch at 2^-100 shows up in a profile; it is one constant in `nurbs/src/shared.rs`.
- The derivative steps are written once over a private trait with two implementations, `f64` and `Wide`. Rejected: a second copy of the steps, as points have, since these are long and the copies could drift apart.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/99; crates/nurbs/src/shared.rs:56 (`FAST_RATIO_MIN`, the 2^-100 switch); crates/nurbs/src/wide.rs:51 (`Wide`) and crates/nurbs/src/wide.rs:6 (`Real`, the private trait); crates/nurbs/src/deboor.rs:64 (`Weight`) and crates/nurbs/src/deboor.rs:78 (`impl Weight for Wide`); docs/enhancements.md:1361 ("Derivatives where one weight dominates", citing PR #99 at :1384). The 2^-969 limit is removed since (no 969 in crates/nurbs/src). The rejected options (refusing each underflowing order, wide numbers for every curve, a second copy of the steps) have no source and are the author's own.
