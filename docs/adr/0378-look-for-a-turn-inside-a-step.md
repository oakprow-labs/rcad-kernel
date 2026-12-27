# 378. Look for a turn inside a step when splitting a p-curve at surface breaks

Status: accepted, 2026-12-23.

## Context

`face_area` and `face_volume` split each p-curve where it crosses a `u` or a `v` break of the surface. `crossings` (crates/topology/src/measure.rs) looks for the crossings in 16 equal steps, by a change of side between the ends of a step. A p-curve that crossed a break and came back within one step was not split there, and the error did not always show it: a parabola that crosses at 0.26 and 0.30 left the area off by 2.0e-5, returned as `Ok` with an error of 2.2e-15 in `v` and 4.4e-15 in `u`.

This was option 1 of the entry "Area error is an estimate, and surface breaks inside a p-curve can be missed" in docs/enhancements.md. PR 373 found the case and left it for a later branch.

## Decision

- **A turn is looked for in each step, by bisection where the derivative of the coordinate changes sign.** If the turn is on the other side of the break from the ends of the step, each side of it is searched for a crossing. The turns are found once for each step and coordinate, and used for every break.
- **A turn exactly on the break is not a crossing.** The comparison is exact, with no tolerance. The p-curve stays on one side, so nothing bends, and the result keeps its bits. One ulp past the break is two crossings.
- **A step whose ends are on opposite sides is searched as before.** With one turn it has one crossing, and the result keeps its bits.
- **A slope of exactly zero at one end of a step counts as either sign.** A p-curve that starts level can still turn within its first step. A slope of zero at both ends is taken to have no turn. That is right for a side at constant `u` or `v`, and for a spline of degree 3 or less, which cannot turn over such a step: the four control values of a cubic are then equal in pairs. A spline of degree 4 or more can, and that turn is missed.
- **The slope at the end of a piece is taken from before it.** At a corner of the p-curve the plain derivative is the one after it, which belongs to the next piece.

## Rejected

All are the author's own.

- More steps. It moves the limit and does not remove it, and every p-curve pays for it.
- Splitting at every turn, whether or not it is past a break. It would change results that are right and take more evaluations of the surface.
- Splitting at a turn that is exactly on the break, as is done at the end of a step. It would be harmless, but it changes bits and adds a piece for nothing.
- Finding every turn from the control points of the p-curve. It would be complete for splines, but `Curve2` does not give control points. It is now option 2 of the entry in docs/enhancements.md.
- Searching for the lowest point by values alone. It needs no derivative, but values are flat near a turn, so rounding hides where it is.

## Consequences

- A line, an arc of a circle or an ellipse, and a spline of degree 2 cannot turn twice within a step, or once in a step that is level at both ends, so their crossings are all found, up to rounding. For a spline of degree 2 this follows from the variation diminishing property with positive weights.
- **Still missed: a coordinate that turns twice within one step,** which only a spline of degree 3 or more can do. A cubic that crosses a break three times within one step is off by 7.1e-7, returned as `Ok` with an error of 4.2e-15.
- **Also missed: a coordinate that is level at both ends of a step and turns once between them,** which only a spline of degree 4 or more can do. A quartic that does so and crosses a break twice there is off by 3.3e-9, returned as `Ok` with an error of 3.9e-15. The entry in docs/enhancements.md gives both faces in full.
- On 1,500 random rational quadratics, 9,000 area measurements in all, 1,548 results were outside their error and 219 missed their target before, and none after. That is what this sample gave, not a guarantee: for a side that is not polynomial the error is an estimate, the change between two counts of points. In 3,000 more measurements with weights from 0.05 to 7, 3 were outside their error, all at a target of 1e-3. They are not missed crossings: on surfaces with no breaks 6 of 3,000 were outside, and all 6,000 results are the same to the bit without this change. These were one-off probes and are not in the repository.
- Of 1,000 measurements with sides of degree 1 to 5, all kept their bits and their evaluations of the surface except the two of one face of degree 5, which had missed its target and now reaches it.
- Finding the turns takes more evaluations of the p-curve. In a debug build the time went up by about 1% with straight sides, 8% with degree 2 and 5% with degree 3. A surface with no breaks costs nothing more.
- A p-curve that lies along a break took no more evaluations of the surface than before, in 32 cases with polynomial and rational splines.

Revisit: a real face whose p-curve turns twice within a step, or once in a step that is level at both ends; take option 2 of the entry in docs/enhancements.md. Cheap: `crossings` is one private function.

Revisit: a p-curve type that is costly to differentiate; look for turns only where a break is within reach of the step. Cheap.

## Sources

- The entry "Area error is an estimate, and surface breaks inside a p-curve can be missed" in [docs/enhancements.md](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/docs/enhancements.md).
- Breaks at the end of a step: [docs/adr/0373-split-p-curves-at-step-end-breaks.md](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/docs/adr/0373-split-p-curves-at-step-end-breaks.md).
- The area integral: [docs/decisions/PR-249.md](https://github.com/oakprow-labs/rcad-kernel/blob/445513a13f0cafbc2e57bbce6cfcb5d6aed799fa/docs/decisions/PR-249.md). The volume integral: [docs/decisions/PR-263.md](https://github.com/oakprow-labs/rcad-kernel/blob/445513a13f0cafbc2e57bbce6cfcb5d6aed799fa/docs/decisions/PR-263.md).
- Derivatives from one side: crates/geometry/src/curve2.rs (`Curve2::derivatives_from`) and crates/geometry/src/side.rs. Weights are positive: crates/nurbs/src/shared.rs (`check_points`).
- Tests: crates/topology/tests/area_break_turns.rs and crates/topology/tests/area_break_turns_exact.rs.
- No other kernel was consulted.
