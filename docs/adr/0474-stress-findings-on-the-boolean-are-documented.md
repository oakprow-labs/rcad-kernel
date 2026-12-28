# 474. Stress findings on the boolean are documented, and P5-18 is done

Status: accepted, 2026-12-28.

## Context

A stress test of the public boolean at 4660fbb5 found three limits that the docs stated wrongly or not at all: refusals at shallow crossings away from any vertex, volumes far from the origin after an oblique cut, and the default measure target on large bodies. P5-18 was also to be ticked if each oracle and boundary of its text had a test. One was missing: no `locate_in_face` test used P5-9's integral.

## Decision

- Document all three limits with figures measured on this branch. No library code changes.
- For shallow crossings, recommend cutting a curve at a vertex up to the tolerance over the sine of the crossing angle, capped, with a rule for two close curves.
- For a volume far from the origin, tell callers to move a copy of the body home before measuring.
- For large bodies, record a relative target as the recommended option. No public name is chosen.
- Add one test that compares the area counted by `locate_in_face` on a grid with `test_bodies::measure::face_integral`, on a face with a hole and a curved side. The bound is `4 h (L + k h)`, for cells of side `h` and `k` loops of total length `L`: a piece of a loop no longer than `h` meets at most four cells.
- Tick P5-18.

## Rejected

- Reading `Body::face_area` as "P5-9's integral": P5-9 is the measure in test support, which shares no code with `topology` (docs/plan.md, P5-9).
- The bound `L h` that the older area test in the same file uses, for the new test: it does not follow from counting the cells that the outline meets. The author's own.
- Fixing any of the limits in this change. The author's own.

## Consequences

- The limits stay until a task takes them up (docs/enhancements.md).
- The bound is about a quarter of the face's area, so the new test catches faults of about the size of the hole or more. Smaller ones are left to the tests at the tolerance.

Revisit: if the test is too slow or too coarse; change the grid in crates/kernel/tests/locate.rs, with the hole kept large enough that each planted fault still fails. Cheap.

## Sources

- docs/plan.md, P5-9 and P5-18.
- docs/enhancements.md, "New arcs" and "The error of a measure does not cover p-curves that are off their edges"; docs/adr/0432.
- crates/kernel/src/new_arcs.rs, `Pair::cuts`; crates/kernel/src/locate.rs, `locate_in_face`; crates/test-bodies/src/measure.rs, `volume` and `face_integral`; crates/topology/src/measure.rs, `MeasureOptions`.
- No other kernel's code was read.
