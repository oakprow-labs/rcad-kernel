# 373. Split a p-curve at a surface break that is at the end of a step

Status: accepted, 2026-12-23.

## Context

`face_area` and `face_volume` integrate along each p-curve and split it where it crosses a `v` break of the surface. `crossings` (crates/topology/src/measure.rs) looks for the crossings in 16 equal steps, by a change of sign. It missed a break exactly at the end of a step: a flat face of area 1 with breaks at 0.25 and 0.3125 was returned as 0.1 with an error of 6e-16.

The fix was listed as option 4 of the entry "Area error is an estimate, and surface breaks inside a p-curve can be missed" in docs/enhancements.md before this PR, which removes that option and renumbers the rest. PR 360 found the fault and left it for a PR of its own.

## Decision

- **The end of a step that is exactly on a `v` break is a place to split.**
- **The comparison is exact, with no tolerance.** If rounding moves the p-curve off the break at a step's end, the two sides differ in sign in the step before or after it, and bisection finds the crossing.
- **A p-curve on the break at all 17 ends is taken to lie along it and is not split.** This is a choice about cost, not about the result: `dv` is zero there, so 16 pieces would cost more and add nothing, and no test depends on it. A side on the break for only a part of its length has knots where it joins and leaves, and is already split there.
- **The last step ends at the p-curve's own end.** `from + (to - from)` can round past it: over `[-1, 0.1]` it gives 0.10000000000000009, and the measure failed with `ParameterOutOfDomain`.

## Rejected

All are the author's own.

- Splitting only if the p-curve is on opposite sides before and after the step's end. A split at a touch is harmless, and two crossings at neighbouring ends would need a rule of their own.
- A tolerance round the break. It needs a size and would change results that are right.
- Splitting a p-curve that lies along the break at every step's end. The value is the same, for more work.
- Clamping each parameter to the domain, for the last step. It hides the reason.

## Consequences

- Faces with no `v` break at the end of a step keep every bit of their results. Where there is one, the last bits can change, and wrong results become right. Faces that failed with `ParameterOutOfDomain` at the last step now give a result, wherever the break is.
- **Found and not fixed here: two crossings of one `v` break inside one step** are still missed, and the error may not show it (off by 2.0e-5 with an error of 2.2e-15). docs/enhancements.md said that the error reports poor convergence there; it now gives the measured cases and recommends looking for a turn of `v` inside a step.
- **Found in review and not fixed here: p-curves are not split at the surface's `u` breaks at all.** A flat triangle of area 0.471875 is returned as `Ok(0.5)` with an error of 3.0e-15. It was so before this PR. docs/enhancements.md recommends splitting there the way `v` breaks are, on a follow-up branch.

Revisit: a p-curve type that joins a break without listing it in `breaks()`; bisect for where it joins in `crossings`. Cheap.

Revisit: a real face that crosses a break twice inside one step, or the next change to `crossings`. Cheap: it is one private function.

## Sources

- The entry "Area error is an estimate, and surface breaks inside a p-curve can be missed" in [docs/enhancements.md](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/docs/enhancements.md), and [as it was before this PR](https://github.com/oakprow-labs/rcad-kernel/blob/445513a13f0cafbc2e57bbce6cfcb5d6aed799fa/docs/enhancements.md).
- The area integral: [docs/decisions/PR-249.md](https://github.com/oakprow-labs/rcad-kernel/blob/445513a13f0cafbc2e57bbce6cfcb5d6aed799fa/docs/decisions/PR-249.md).
- The volume integral: [docs/decisions/PR-263.md](https://github.com/oakprow-labs/rcad-kernel/blob/445513a13f0cafbc2e57bbce6cfcb5d6aed799fa/docs/decisions/PR-263.md).
- Where the fault was found: [docs/decisions/PR-360.md](https://github.com/oakprow-labs/rcad-kernel/blob/445513a13f0cafbc2e57bbce6cfcb5d6aed799fa/docs/decisions/PR-360.md).
- What a p-curve lists as breaks: crates/geometry/src/curve2.rs (`Curve2::breaks`) and crates/nurbs/src/shared.rs (`breaks`, every distinct interior knot).
- Tests: crates/topology/tests/area_surface_breaks.rs.
- No other kernel was consulted.

Edit (2026-12-24): PR #377 splits p-curves at the `u` breaks too, by the same rule, so the flat triangle above now comes out as 0.471875. Two crossings of one break inside one step are still missed, in `u` and `v`.

Edit (2026-12-24): PR #PRNUM finds two crossings of one break inside one step when the p-curve turns once there and is not level at both ends of the step. The cases still missed are in docs/enhancements.md.
