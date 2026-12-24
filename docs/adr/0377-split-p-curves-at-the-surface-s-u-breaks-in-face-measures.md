# 377. Split p-curves at the surface's u breaks in face measures

Status: accepted, 2026-12-23.

## Context

`face_area` and `face_volume` integrate `F(u, v) dv` along the loops, where `F` is the integral of the integrand along `u`. `F` bends where the p-curve crosses a `v` break of the surface, and also where it crosses a `u` break while `v` changes. P-curves were cut only at the `v` breaks. On a flat triangle of area 0.471875 the result was `Ok(0.5)` with an error of 3.0e-15.

## Decision

- **A p-curve is cut at the surface's `u` breaks by the rule already used for its `v` breaks:** 16 equal steps, bisection in a step whose ends are on opposite sides, and a cut at a step's end that is exactly on the break. `crossings` takes the distance from the break as a function, so there is one rule for both.
- **The cut is made in `Piece::new`, for ordinary sides and markers' paths alike.** Every face, shell and body measure goes through it. Ordinary sides needed it. A marker's path needed it only where it slants in (u, v): `S_u x S_v` is zero on it, so the bend is of second order, and a target of 1e-12 was not reached with 128 points. A seam at constant `u` crosses no `u` break. On a slanted seam the bends of the two sides cancel, provided both are cut alike.
- **The inner integral is skipped where `dv` is exactly 0.** A side at constant `v` adds nothing, but would be cut at every `u` break it crosses. Without the skip, spline squares and triangles with up to 15 breaks each way took up to 2.3 times the evaluations of the surface. With it, the test bodies take 0.50 to 0.95 times what they took before at the default options (target 1e-6, at most 1024 points), with the same bits.

## Rejected

All are the author's own, with no source.

- **Leaving out the `u` cuts on a side whose `v` is the same at all 17 step ends.** `v` can still move between them, and the bend would be missed.
- **Treating a step as on the break when both its ends are within a few roundings of it.** It would avoid extra cuts on a spline p-curve that lies along a break. It needs a bound on the rounding of `evaluate`, which grows with the degree, and only cost is at stake.
- **Cutting ordinary sides only, not markers' paths.** A slanted path then misses tight targets.

## Consequences

- Results change only where a side meets a `u` break while `v` changes. Elsewhere value and error are the same to the last bit.
- A surface that fails or overflows only along a side at constant `v` no longer fails the measure.
- A slanted side is cut at every `u` and `v` break it crosses, so its cost grows with the breaks. With 15 equally spaced breaks each way (area, a target of 1e-3, at most 128 points), 200 random slanted quads and triangles took 1.3 to 3.2 times the evaluations they took before, a strip 0.03 high across the whole of `u` 8.5 times, and a thin sliver 15 times: their long sides cross every `u` break and no `v` break. These are the ranges measured, not limits. At 1e-9, 40 of the quads and triangles took 0.63 times or less, and nearly all missed that target before.
- A spline p-curve lying along a `u` break took 0.5 to 12.4 times the evaluations it took before, with 0 to 16 interior knots, equally or unevenly spaced (area, targets of 1e-3 to 1e-12, at most 128 points). Rounding puts it on either side of the break, and each piece between its knots can be cut up to 16 times, so the cost can grow with the knots. 12.4 is the most measured, not a limit.
  Revisit: if faces split along knot lines with spline p-curves become slow to measure; add the rounding rule above to `crossings`. Cheap.
- Two crossings of one break inside a single step are still missed, in `u` and in `v`.
  Revisit: in the next branch; look for a turn of the coordinate inside a step, in `crossings`. Cheap.

## Sources

- [crates/topology/src/measure.rs](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/crates/topology/src/measure.rs): `plan`, `Piece::new`, `crossings`, `LoopPlan::integrate`.
- Tests: [area_u_breaks.rs](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/crates/topology/tests/area_u_breaks.rs) and [area_u_breaks_exact.rs](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/crates/topology/tests/area_u_breaks_exact.rs).
- [docs/enhancements.md](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/docs/enhancements.md), "Area error is an estimate, and surface breaks inside a p-curve can be missed".
- The rule for `v` breaks: [docs/adr/0373-split-p-curves-at-step-end-breaks.md](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/docs/adr/0373-split-p-curves-at-step-end-breaks.md).
- Earlier decisions: [PR #249](https://github.com/oakprow-labs/rcad-kernel/pull/249) (Green's theorem and the error estimate), [PR #263](https://github.com/oakprow-labs/rcad-kernel/pull/263) (volume), [PR #351](https://github.com/oakprow-labs/rcad-kernel/pull/351) (collapsed-side markers).
- The evaluation counts were measured for this PR with temporary counters in `measure.rs` and in a surface that counts its calls. Neither is committed. No other kernel was consulted.

Edit (2026-12-24): PR #PRNUM finds two crossings of one break inside one step when the p-curve turns once there and is not level at both ends of the step. A step can then be cut twice, so a piece can be cut up to 32 times at one break, not 16. The cases still missed are in docs/enhancements.md.
