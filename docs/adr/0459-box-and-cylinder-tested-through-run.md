# 459. Test a box and a cylinder through run, with a flush boss left to the touching tasks

Status: accepted, 2026-12-27.

## Context

P5-33 asks for a blind hole, a through hole, a boss and a cut at an angle, with closed-form volumes and genus. A boss or hole drawn flush with a face has faces on one plane, which the pipeline does not take before P5-37 and P5-38.

## Decision

- A boss and a blind hole are a drum that starts inside the box and leaves by one face. A through hole goes past both faces.
- Flush drums are tested to give `EdgeOnFace`, never a body.
- The tests sit with the assembly tests, in `crates/kernel/src/assemble/tests/box_drum.rs`, and call `run`.
- The history of each result in the main scenes is compared with a tally worked out by hand.
- A fitted p-curve is within the tolerance of its edge. So where a scene has one, a volume is held to a bound chosen for its scale, not a proven one: the tolerance times the area of the cut face, and an area to the tolerance times the length of the cut curve, both in the units of the model. Other measures are held to 1e-9 of the size of the operands.
- The measured round trip of P5-9 runs for the square cuts along the model's axes. The others compare the kernel's volume and area before and after loading.

## Rejected

- Holding a fitted measure to the tolerance over the scale, as a part of the size of both operands (the author's own): the large box makes the bound larger than the volumes it checks, up to several times the whole value at small scales.
- Counting the task as blocked until flush faces are taken (the author's own): the entry's dependencies end at P5-32.
- Integration tests in `crates/kernel/tests/` (the author's own): `run` is private to the crate.
- The measured round trip on every result (the author's own): it is slow in a debug build.

## Consequences

- P5-37 and P5-38 will change the flush-drum test from a refusal to a body.
- A wall gap between the tolerance and the guard band is pinned as accepted (PR 410's limit).

Revisit: if the guard band is to refuse near misses between edges and faces; change the wall-gap test in `box_drum.rs` together with `new_vertices`.

## Sources

- docs/plan.md, P5-33, P5-37 and P5-38.
- docs/adr/0410-new-vertices-where-edges-meet-faces.md.
- crates/kernel/src/boolean/run.rs.

Edit (2026-12-31): PR #506 answers flat faces that are flush, but the flush drum stays refused, because its rim is a curved edge that lies in the face. A later part of P5-38 takes such edges.

Edit (2026-12-31): PR #PRNUM answers the flush drum: a boss that stands on a face, a hole as deep as the box and a blind hole that starts at the face give bodies. "Flush drums are tested to give `EdgeOnFace`" now holds only for a drum that is in the face by its stored tolerance alone.
