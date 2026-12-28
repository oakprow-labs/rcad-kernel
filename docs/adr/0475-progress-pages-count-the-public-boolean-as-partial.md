# 475. The progress pages count the public boolean as partial

Status: accepted, 2026-12-28.

## Context

The README and docs/PROGRESS.md were read before `kernel::boolean` (ADR 0465) and several ticked tasks.

## Decision

- Union, intersection and subtraction is partial: planes and cylinders that cross cleanly are done; P5-36 to P5-43 and P5-72 are open.
- The boolean steps are verified: P5-18 is ticked, and the public tests check results against closed-form volumes.
- The contract types are verified: the public refusal tests check hand-built cases.
- Free halfedges and body kind (B7), loop winding (S8) and fitted p-curves (S7) are verified.
- Tolerance per vertex and edge is verified. The row waited on T3, STEP import and export, which left the plan with STEP.

## Rejected

- Calling the boolean done: touching and shared faces are refused, and so are other surfaces.
- Calling it broken for the near miss in docs/enhancements.md, "Random pairs and chains": the volumes differ by less than the tolerance times the area. It is named under Known gaps. The author's own.
- Ticking M1: docs/plan.md is the owner's, and two of its items lack a full test.

## Consequences

- The score is 67%.

Revisit: if a near miss is found that gives a wrong body beyond the tolerance; mark the row broken in docs/PROGRESS.md. Cheap.

Revisit: P5-36 to P5-43 and P5-72; the row becomes verified when they are done. Cheap.
