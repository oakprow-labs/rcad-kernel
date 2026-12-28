# 458. Boxes are tested end to end in every relation, with the slow measure on a sample

Status: accepted, 2026-12-27.

## Context

P5-32 asks for every relation of two boxes in which no faces, edges or vertices touch, through `run`, along the axes and turned, against cells, identities, membership and the round trip. It does not say how a touching pair is told, how often the independent measure of P5-9 is used, or what is asked of the pairs that touch.

## Decision

- **A pair touches if no axis holds the two apart and some end of the second box is at an end of the first.** That leaves 930 pairs that do not touch: the 2197 - 11³ = 866 held apart, and the 4³ = 64 that cross or nest with all ends different.
- **Every non-touching pair is run at every placement,** all three operations in both orders: along the axes, and turned and moved at units of 0.125, 1 and 1000 mm.
- **A touching pair may give the right body or a typed refusal.** Today each call is refused as `EdgeOnFace`, and the tests pin that: 0 bodies and 6 refusals for each pair. P5-37 and P5-38 will change these numbers.
- **The areas and Euler characteristics of the two differences add up to those of the two boxes; their volumes add up to that less twice what is in both.**
- **Every body is saved and loaded, and the kernel's volume and area are compared before and after. The independent measure is used on about one in 32.**
- **The round trip compares no measure of a body with no face.**

## Rejected

All are the author's own.

- The independent measure on every result. A part of 116 pairs then takes about a minute in a debug build.
- Running only the 216 pairs whose ends all differ. It leaves out the pairs that are apart and have faces on one plane.
- Accepting any refusal of a touching pair without saying which. A change in what is refused would pass unseen.
- Membership only at random points of a cube round both boxes. Few points fall in a small result, so most are drawn from the cells of the two boxes.

## Consequences

- The new tests add about 5.5 minutes of CPU time in a debug build.
- Limits: docs/enhancements.md, "Boxes end to end: what the tests leave out".

Revisit: if the independent measure gets fast, or a fault shows that only it would find; change `MEASURED` in `crates/kernel/src/assemble/tests/end_to_end.rs`. Cheap.

Revisit: when P5-37 or P5-38 give bodies for touching pairs; change the counts that `assert_touching` asserts in the same file, and say so in docs/test-changes.md. Cheap.

## Sources

- docs/plan.md, P5-10, P5-20, P5-30, P5-31 and P5-32; docs/drafts/phase-5.md, section 6; [PR 449](0449-compare-saved-bodies-from-test-bodies.md), where the comparison of a saved body lives.
- crates/kernel/src/boolean/run.rs, crates/test-bodies/src/cells.rs, crates/kernel/tests/round_trip.rs.
- No other kernel was consulted.
