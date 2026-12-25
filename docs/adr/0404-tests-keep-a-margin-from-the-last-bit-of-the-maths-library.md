# 404. Give tests that hung on the maths library's last bits a margin

Status: accepted, 2026-12-25.

## Context

Run with the last bits of sines, `atan2` and `hypot` changed, 79 tests failed for some ways of changing them. Most ask for exact bits or sit exactly at a threshold. Six, one of them found apart from that run, had a bound under one ulp, an end of a seam to the bit, an input decided by rounding, or a value close to its limit. Another platform's maths library gives such results, so those could turn red at a release. This changes tests and docs only.

## Decision

- **Bounds under one ulp are widened to two ulps.** `4e-16` near pi, which asked for the exact float, is `4 EPSILON`. The angles checked to the bit do not change.
- **A point on the seam may be either end, to `EPS`.** One float inside either end is as right.
- **Cases that stalled by the last bits are replaced by ones that stall for every way of moving them,** or that sit well away from their limit.
- **The thin lens is built without sines.** From radius 1e8 the spline of a circle was rounded by more than the lens is thick. Rational quadratics worked out from points give the same lens with every maths library.
- **Tests that ask for exact bits, or sit exactly at a threshold, are left.** They pass when each result stays within 0.7 of a float's gap from the true value and `hypot` scales by powers of two.
- **`docs/design.md` says that each shell of a solid has a positive volume** (owner, decision 8 of #397).

## Rejected

These are the author's own.

- Giving all 79 a margin. Tests of a boundary would no longer test at it.
- Running the tests with a fixed maths library. It hides what another platform gives.
- Leaving the tests as they were and fixing them when macOS turns red. It would be found at a release.
- Removing the lens test for large radii. The new loop keeps it to 1e16.

## Consequences

Revisit: if a test rightly needs exact bits, name it as one in `docs/test-changes.md`; the change is in that test only.
