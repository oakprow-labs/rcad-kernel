# 406. Measure the closed-form p-curve of an intersection curve, and fit on a turn about its path

Status: accepted, 2026-12-25.

## Context

Task P5-12 gives an intersection curve its p-curve on a plane or a cylinder, with the 3D error. `closed_form_pcurve` does not check that the curve is on the surface, and `fit_pcurve` adds no turn across a cylinder's seam.

## Decision

- `intersection_pcurve` is crate-private. P5-13 to P5-15 call it.
- The closed form of `geometry` is taken where there is one. Its error is bounded: at the two ends for a line, where the difference is affine; for a circle or an ellipse, where it is `a + b cos t + c sin t`, at 65 samples plus `h^2/8 sqrt(|D'|^2 + |D''|^2)`.
- A bound of at most `64 EPSILON` times the size of the shapes is rounding and is reported as 0.0 (`<=`). The size is the distance of the farthest sampled point of the curve from the world origin, plus that of the surface frame's origin, plus that of the curve's own centre for a circle or an ellipse.
- A closed form whose bound is over the tolerance's linear value is refused. At it, it is accepted (`<=`). It is the bound that is compared, not the true error: for a circle or an ellipse the bound can be up to about 0.17% above it.
- Otherwise the curve is fitted by `fit_pcurve` without a map, with `PcurveLimits::new` of the linear tolerance, and its bound is the error.
- On a cylinder the fit is always on a stand-in with the same frame, radius and `v`, whose `u` is one turn about the middle of the path. The path is on the lowest turn that has none of it before the start of the patch's `u`; a start within 1e-9 rad before it counts as in it (`<=`).
- A closed form keeps the turn that `geometry` gives it. Readers take `u` modulo a turn ([ADR 0315](0315-intersection-result-holds-curves-and-points.md)).

## Rejected

- A second copy of the closed forms (docs/plan.md, P5-12; G4's decision).
- An exact cosine p-curve type (docs/plan.md, P5-12; docs/design.md chose fitting).
- Reporting 0.0 for every closed form without looking. The author's own: a curve within tolerance of its surface would carry an error smaller than the truth.
- Fitting when the closed form is over the tolerance. The author's own: the plan has the fit only where there is no closed form (docs/enhancements.md).
- Splitting a curve at the seam (ADR 0315).
- Using the patch itself when it holds the path, and a stand-in only otherwise. The author's own: two paths through the code for the same p-curve.

## Consequences

- No public name. `intersect` depends on `fit`.
- A closed form's `v`, and its `u` and `v` on a plane, are not held to the patch's domain; the producer clips the curve.
- A closed form's p-curve and a fitted one can be on different turns.
- The fit's errors and the refusal are a crate-private type. P5-13 decides what a caller of `intersect` sees.

Revisit: if P5-13's lines or circles are refused although within tolerance of both surfaces; fit them when the closed form is over, in `crates/intersect/src/pcurve.rs`. A few lines.

Revisit: if a curve that winds more than once has to be fitted; let `fit_pcurve` choose the turn, as an option on `PcurveLimits`. It adds public API to `fit`.

## Sources

- docs/plan.md, P5-12; docs/design.md, "Intersection curves".
- [ADR 0315](0315-intersection-result-holds-curves-and-points.md), [ADR 0392](0392-fit-a-p-curve-with-a-bound-of-at-most-twice-its-error.md), [ADR 0393](0393-hold-a-fitted-p-curve-inside-its-surface-domain.md).
- Code: crates/intersect/src/pcurve.rs; crates/geometry/src/pcurve.rs; crates/fit/src/pcurve_fit.rs.
- No other kernel's code was read.

Edit (2026-12-25): PR #PRNUM. Three additions for the circles and ellipses of a plane with a cylinder. A closed form whose bound is over the tolerance while none of its samples is, is measured again at 1024 times the samples, and refused only if the bound is still over. An ellipse that goes past the patch's heights by more than rounding is fitted on a cylinder taller by twice the tolerance at each end, and its `v` is then drawn in to the patch's heights, with the move added to the error. For a patch shorter than the tolerance, the stand-in is built with the patch's height as its tolerance.
