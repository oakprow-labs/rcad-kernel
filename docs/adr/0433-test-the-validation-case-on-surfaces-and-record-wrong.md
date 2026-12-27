# 433. Test the validation case on surfaces and record wrong answers as they are

Status: accepted, 2026-12-26.

## Context
P4-33 asks for design.md's validation case and a corpus of hard inputs with their current answers, as task 14b did. `loft_with_ends` meets a neighbour with G2, but `loft_solid` and `loft_sheet` take no end derivatives.

## Decision
- G2 is asserted on `construct`'s surfaces. The body is built from the same sections with the end free.
- The neighbour and the circle it shares with the loft are fitted splines without weights, because a weighted circle among unweighted sections leaves a crease.
- `across` is 1, so the two surfaces run at about the same speed. The answer at 0.5, where the loft passes its apex, is recorded too.
- A case whose answer is wrong asserts today's answer, says it is wrong and names its entry in docs/enhancements.md.

## Rejected
- Adding end derivatives to `LoftBodyOptions` here: the task is tests, fixtures and docs (the author's own).
- A rational circle as the shared edge: the surface between the sections then has a crease (the author's own, from the measured case).
- Asserting the right answer and ignoring the failing test: an ignored test stops watching (the author's own).

## Consequences
- A fix to any recorded answer changes its test, and docs/test-changes.md then says why.
- Revisit: `loft_solid` takes end derivatives; add the G2 body to `crates/kernel/tests/validation_case.rs`. Cheap to reverse.

## Sources
- docs/design.md, "NURBS and free-form surfaces".
- docs/plan.md, tasks 14b and P4-33.
- crates/construct/src/loft_ends.rs, crates/kernel/src/loft.rs.
