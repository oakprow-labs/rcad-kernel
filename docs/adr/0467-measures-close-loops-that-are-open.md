# 467. Close loops that are open in (u, v) when measuring

Status: accepted, 2026-12-27.

## Context

`Body`'s areas and volumes are sums of `F dv` along the p-curves of each loop. Where one p-curve ends away from where the next starts, the step was left out, and the value was wrong with a small error. A boolean of bodies that miss each other by under a tolerance makes such steps, and `validate` and `validate_geometry` allow them. `test_bodies::measure` had the same blind spot.

## Decision

- Both measures also integrate along the straight (u, v) segment from each p-curve's end to the next one's start. The two implementations share no code.
- A step of more than half a domain is taken less a whole turn if the surface closes on itself in that parameter: the two ends of the domain are no farther apart (`<=`) than 1/1024 of the way from one end to the middle, looked at along the middle of the other domain.
- A step that goes round is cut, along the step and along its inner integrals, at the ends of the domain and at the surface's breaks a turn to either side.
- A join with no step in `v` adds nothing and is skipped.
- In `topology`, a step of at most (`<=`) 2^-30 of the domain in both `u` and `v` is integrated with two points. Every longer step takes the rule of the sides.
- `Measure::error` keeps its meaning and gains no term. What the error does not cover is documented.
- `signed_shell_volume` leaves the loops as they are, since its cone is built over the p-curves.
- The oracle cuts its inner integral at the surface's `u` breaks and at the ends of its domain.

## Rejected

- A closure term in the error (option 1 of the earlier enhancements entry, from M1a): it leaves the value wrong.
- Refusing the body in `validate()` (option 2 of the same entry): it refuses bodies that are within tolerance.
- Snapping p-curves on import (option 3 of the same entry): a boolean's result is not imported.
- Measuring shells and bodies about a nearby point (ADR 0263, option 2 of "Volume far from the origin loses accuracy"): a shell would no longer be the exact sum of its faces, which tests require.
- Taking a turn off every large step without asking whether the surface closes (the author's own): wrong on an open surface.
- Asking that at the join (the author's own): at a collapsed side every two places are one point.
- Two points for a step short in `v` alone, or of up to 1/1024 of the domain (the author's own): the value is the same at every doubling, so the estimate cannot see what it misses; a step long in `u` was off by up to 4e-2 mm3 with an error of 3e-12 (measured in review).
- The full rule for every step (the author's own): curved bodies were up to about 70% slower, for steps that are rounding.

## Consequences

- Values change for bodies whose p-curves do not meet; some change in the last bit where the step is rounding.
- Faces still do not quite meet where p-curves are off their edges. A volume takes that times the distance from the origin: see "The error of a measure does not cover p-curves that are off their edges" in docs/enhancements.md.
- The size 2^-30 is not pinned by a test: the tests also pass with 1/1024 in its place, as long as it is asked of both `u` and `v`.
- A missing collapsed-side marker is now closed by the segment, except where the path is more than half a turn of a surface that closes on itself.
- Revisit: if the error must cover off-edge p-curves, or booleans give fitted edges (P5-30); measure shells about a nearby point in crates/topology/src/measure.rs, or add the slivers. A change to public results, not cheap to reverse once relied on.

## Sources

- docs/enhancements.md, the two entries named above; docs/adr/0263-volume-measured-about-model-origin.md; M1a, issue #279.
- Green's theorem: https://en.wikipedia.org/wiki/Green%27s_theorem
