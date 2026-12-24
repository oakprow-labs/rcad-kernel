# 375. An end of a curve counts only if it is on the patch

Status: accepted, 2026-12-23.

## Context

`intersect_curve_surface` gives one point for each stretch of a curve that stays under the tolerance from a plane or a cylinder. PR #322 let an end of the curve on such a stretch replace that point if the end was under the tolerance from the carrier, the whole plane or cylinder. The patch was tested only afterwards. An end past the edge of the patch, by a long way or by a rounding error, therefore replaced the crossing beside it and was then dropped, and the crossing was lost. A line that starts 5e-7 mm above a plane, falls 1e-6 mm per mm and crosses the patch 0.5 mm along gave `Empty` when the patch began at 0.3 mm, at a tolerance of 1e-6 mm.

`docs/enhancements.md` recorded this for rounding only (PR #353). The solvers also relied on the end: they gave no point for some stretches that an end cuts short.

## Decision

- An end is a point of the result, and stands for its stretch, only if it is less than the tolerance from the patch. The comparison is strict, like every other. An end that is off the patch replaces nothing.
- An end that is on the patch replaces the point of its stretch, whether or not that point is on the patch, and takes its contact. It is `Tangent` if there is none.
- The part of a stretch beside an end is judged in this order:
  1. It is one `Tangent` if the whole stretch is a touch whose nearest approach is on the part.
  2. Otherwise it is one `Transversal` if the curve crosses an odd number of times on the part.
  3. Otherwise it is one `Tangent` where the curve turns back furthest towards the carrier or past it. If it does not turn back, the part has no point but the end.
- The two ends of a closed circle or ellipse are one point, at the start's parameter, or at the end's if only the end is on the patch. A curve is closed if its ends are less than the tolerance apart. Its seam cuts no stretch short, and both sides of it are measured from the end that is within the tolerance.
- On a plane, an arc that is not closed keeps a crossing more than half a turn from its touch, because that crossing is beside the arc's other end.
- Each point where a circle or an ellipse turns back is measured once, for the solver and for the ends.

## Rejected

- Leaving it as a known limit, option 2 of the enhancements entry that this replaces. The entry covered only rounding, but the edge of a patch can be anywhere on the stretch.
- Taking the part beside an end for a touch whenever the curve turns back on it. This was the rule of PR #353 and of the first version on this branch, replaced in commit 5fe87f5. It hides a crossing on the part when the curve comes nearer past the end.
- Measuring each side of the seam from its own end, the first version on this branch, replaced in commit c767003. Rounding can put one end within the tolerance and not the other, and the crossing was then a second point beside the seam.
- Measuring the turning points again for the ends, replaced in commit b20f1fa. At another turn the value can fall on the other side of the tolerance, and a touch was reported twice.
- Reporting an end that is near the carrier but off the patch, so that it could go on standing for the crossing. It breaks the rule of PR #322 that every point is under the tolerance from the patch. This one is the author's own, reasoned and not tried.
- Letting a touch, too, stand for its crossings only if it is on the patch. Put off, not refused: it must first be settled what contact a crossing has when the one it was merged with is off the patch.

## Consequences

- Answers change for some callers; no name or type does. Crossings that were lost are found, and an end that cuts a stretch short can change between `Tangent` and `Transversal`.
- A touch that is off the patch is still dropped with the crossings it stands for (`docs/enhancements.md`).
  Revisit: if P5-22 cuts an edge that leaves a surface's domain while it grazes the surface; give `Root` in `curve_surface.rs` the crossings of its stretch, and let `finish` fall back on them. It changes answers, not types.
- An arc that is short of a turn by less than the tolerance, with its crossing in the missing piece, has a `Tangent` at its seam (`docs/enhancements.md`).
  Revisit: if a caller counts the crossings of a closed edge whose curve is not quite a whole turn; move such a root to the nearer end, in `placed` in `cylinder.rs` and in the angles in `plane.rs`. Cheap.

Sources: [PR #322](https://github.com/oakprow-labs/rcad-kernel/pull/322) (the rule for ends and the patch test), [PR #324](https://github.com/oakprow-labs/rcad-kernel/pull/324) (closed curves) and [PR #353](https://github.com/oakprow-labs/rcad-kernel/pull/353) (stretches on a cylinder), whose decisions entries each have an edit of this date; commits [5fe87f5](https://github.com/oakprow-labs/rcad-kernel/commit/5fe87f5bf1d84f243befc40cfd21b55d962f580d), [c767003](https://github.com/oakprow-labs/rcad-kernel/commit/c7670036ba2c376f0315c0a746aa254bf076117d) and [b20f1fa](https://github.com/oakprow-labs/rcad-kernel/commit/b20f1fac0304997a3c651be9c7682474b5cc2d78); `finish`, `farthest` and `Conic::is_closed` in [crates/intersect/src/curve_surface.rs](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/crates/intersect/src/curve_surface.rs), `meeting` in [cylinder.rs](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/crates/intersect/src/curve_surface/cylinder.rs) and `conic` in [plane.rs](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/crates/intersect/src/curve_surface/plane.rs); tests in [crates/intersect/tests/curve_band_ends.rs](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/crates/intersect/tests/curve_band_ends.rs); [docs/enhancements.md](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/docs/enhancements.md). No other kernel's code was read.
