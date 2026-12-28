# 478. The two measures are compared about the same point

Status: accepted, 2026-12-28.

## Context

M1 asks that `topology`'s area and volume and the independent measure in `test-bodies` (P5-9) check each other on boolean results. `topology` measures a volume about the origin of the model, and P5-9 about the first vertex of the body. Where a p-curve is off its edge, by less than the edge's tolerance, the two points give two volumes, and the error of `topology` does not cover it. That is a known limit: "The error of a measure does not cover p-curves that are off their edges" in docs/enhancements.md. In a sweep run by hand (radius 1 and 10, two leans, 32 directions, three operations), 340 of 384 oblique cuts disagreed without a move.

## Decision

- The test moves a copy of each result with `Body::transform`, so that the vertex P5-9 measures from is at the origin, and compares the volumes there. An area depends on no point and is compared where the body is.
- The allowed difference is the error `topology` returns plus P5-9's stated relative 1e-10, compared with `<=`. Nothing else is allowed for. All 384 cuts of that sweep then agreed, the worst at 0.05 of what is allowed. The test keeps five of the cuts.
- "On every boolean result" is read as every result of the test's cases, by all three operations, and not a check inside every boolean test.
- "Random boxes cut from integer tetrahedra" stays read as random tetrahedra with integer corners, as in ADR 0263. The reason given there, that nothing could cut yet, is out of date. The reading holds because such a tetrahedron's volume is a determinant over six in exact integers.

## Rejected

- Comparing about the origin of the model with a wider bound. The bound would have to grow with the tolerance, the size of the cut and the distance from the origin, and would hide real faults of that size. The author's own.
- Changing `topology` to measure about a point near the body now. It changes public results, and the enhancements entry leaves that to the owner.
- Putting the sliver lens in the test with an allowance of its own. Both measures are past their errors there, so it would check nothing. Its numbers are in the enhancements entry instead. The author's own.

## Consequences

- The test does not see an error of `volume` that only shows away from the origin. The far-origin tests of `topology` compare with closed forms, on bodies whose p-curves are on their edges.
- Revisit: if `topology` comes to measure about a point near the body; then drop the move in `crates/kernel/tests/measure_agrees.rs`. Cheap.

Sources: `volume` in `crates/topology/src/measure.rs` and in `crates/test-bodies/src/measure.rs`; ADR 0263; ADR 0264; docs/enhancements.md.
