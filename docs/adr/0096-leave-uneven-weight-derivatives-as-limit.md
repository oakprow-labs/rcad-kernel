## PR #96 — 2026-12-12

- Wrong high-order derivatives for weights over about 250 decades apart are recorded as a limit. Rejected: carrying the derivative sums with a wide exponent, for weights no operation makes; and refusing each order that underflows, which also refuses some that are right today.
  Revisit: if a real curve has such weights, or derivatives of order 5 and up are used on imported curves.
- The whole-turn shift of a hole in a cylinder face stays untested. Rejected: building a holed cylinder for it now, which no operation makes yet.
  Revisit: when an operation or an imported file gives a cylinder face a hole.

Edit (2026-12-12): the wrong high-order derivatives are fixed in PR #99, not left as a limit.

Edit (2026-12-12): a hole in a cylinder face is now tested (PR #100), since other systems' files have them whether or not an operation here makes them.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/96; derivative code crates/nurbs/src/shared.rs:212 (`derivatives`) and crates/nurbs/src/shared.rs:238 (`derivatives_in`); limit text docs/enhancements.md:1361 ("Derivatives where one weight dominates"); wrong-derivative fix https://github.com/oakprow-labs/rcad-kernel/pull/99; hole test https://github.com/oakprow-labs/rcad-kernel/pull/100; the rejected options (carrying wide-exponent sums, refusing each underflowing order, and building a holed cylinder now) have no source and are the author's own.
