# 473. Find the meeting segments of two loops through a tree of boxes

Status: accepted, 2026-12-28.

## Context

`loops_cross` compared every segment of one loop's polyline with every segment of the other's. A polyline has about `pi * sqrt(r / T)` segments to a turn, so two wide crossing cylinders did not finish in 480 s. The answer, `true`, `false` or the first error, must not change.

## Decision

A binary tree of closed boxes is built over the segments of the second loop, in the polyline's own order. Each segment of the first loop, in order, is looked up in it, lower indices first. Only pairs whose boxes are not apart reach `segments_meet`, so they come in the order of the old double loop. The boxes are not widened, as `segments_meet` uses no tolerance. A side of a box that is NaN at both ends is unbounded. The old loop stays as a test-only oracle.

## Rejected

- Sorting the segments by one coordinate and sweeping (the task's suggestion). It hands pairs over in another order, so all candidates would have to be collected and sorted again to keep the first answer, and one coordinate prunes poorly where segments run across it. The author's own.
- Only testing the boxes of the two whole loops first. In the measured cases one loop's box holds the other's (the outer loop, cut by the seam, and a hole inside it), so this test would have skipped nothing. The author's own.
- Widening the boxes by the tolerance. The exact test has none. The author's own.

## Consequences

- The search costs about `n log m` for polylines whose neighbouring segments are near one another. It is still quadratic where most boxes of one loop overlap most of the other's.
- The tree is built at each call.
- Revisit: a profile that shows `loops_cross` itself again; a sweep or a two-tree descent can replace `any_meet` in `crates/kernel/src/locate/pairs.rs`, checked by the same oracle. Cheap to reverse.

## Sources

- `crates/kernel/src/locate.rs`, `segments_meet` and `loops_cross`.
- `crates/kernel/src/locate/pairs/tests.rs`.
