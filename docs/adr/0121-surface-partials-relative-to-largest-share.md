## PR #121 — 2026-12-13

Task 27, partials, normal and `Surface` for surfaces.
- The partials are taken relative to the control point with the largest share `N_i M_j w_ij`. Rejected: the first point, as curves do; the largest basis product without the weight, which has larger errors with uneven weights; and the evaluated point, which is rounded, so a collapsed side would no longer give exact zeros.
  Revisit: if curves want it too, since it changes their bits (enhancements.md).
- The weights are divided by the largest that acts, so a common factor changes no bit. Rejected: using them as given.
- `normal` refuses only an exact zero partial or a sine of 16 EPSILON or less; the trait's default `checked_normal` is task 21's rule. Rejected: task 21's rule inside `normal`, which has no tolerance or face size, so a default would be a hidden modelling choice; and refusing only an exact zero, which returns noise as a direction. This is not the angle test that task 21 rejected: it asks whether a direction has digits, not whether a face is degenerate.
  Revisit: if a real surface is refused that `checked_normal` accepts.
- The unit vectors are crossed, not the partials. Rejected: crossing the partials, which can underflow or overflow for a tiny or huge parameterization.
- The normal at a collapsed side is an error. Rejected: its limit from higher partials, which differs with the direction of approach, and the trait asks for the error.
  Revisit: phase 4, if a loft's point end needs it.
- A partial that overflows fails the whole request. Rejected: returning the finite ones, since the trait says never fewer partials than asked.
- Until the next PR, weights more than 2^100 apart give `Overflow`. Rejected: a wrong number from the fast path.
- The box is the box of the control points. Rejected: sampling, which misses extremes; and Bezier pieces, which need knot insertion.
  Revisit: after knot insertion for surfaces.
- Prior art: the formulas are from Piegl and Tiller, *The NURBS Book*, chapters 3 and 4. No other kernel's code was read.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/121; crates/nurbs/src/surface.rs:361 (partials_in), :378 (share, the largest N_i M_j w_ij), :322-323 and :371 (weights divided by the largest); :39 and :567-580 (normal, PARALLEL_SINE, unit vectors crossed); crates/geometry/src/surface.rs:99 (checked_normal); crates/nurbs/src/surface.rs:584 (box of control points) with crates/nurbs/src/curve.rs:229 (control_box); crates/nurbs/src/surface.rs:346 and :352 (Piegl and Tiller, The NURBS Book, ch. 3 and 4); docs/enhancements.md:1366-1368 (curves and the largest share). Rejected options not cited above are the author's own, no source.

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/121; crates/nurbs/src/surface.rs:361 (partials_in), :378 (share, the largest N_i M_j w_ij), :322-323 and :371 (weights divided by the largest); :39 and :567-580 (normal, PARALLEL_SINE, unit vectors crossed); crates/geometry/src/surface.rs:99 (checked_normal); crates/nurbs/src/surface.rs:584 (box of control points) with crates/nurbs/src/curve.rs:229 (control_box); crates/nurbs/src/surface.rs:346 and :352 (Piegl and Tiller, The NURBS Book, ch. 3 and 4); docs/enhancements.md:1366-1368 (curves and the largest share); docs/plan.md:301 (task 21's rule); crates/geometry/src/surface.rs:34-35 (never fewer partials than requested), :49 (error on a degenerate normal). The rejected largest basis product without the weight, the evaluated point, weights as given, refusing only an exact zero, crossing the partials, a wrong number from the fast path, sampling and Bezier pieces are the author's own, no source.
