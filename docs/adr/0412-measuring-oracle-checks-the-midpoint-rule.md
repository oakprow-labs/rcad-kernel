# 412. Check the midpoint rule with the Gauss sum, and floor the tolerance by the coordinates' rounding

Status: accepted, 2026-12-25.

## Context

`test_bodies::measure` returned the midpoint rule when it and the rules over its two halves gave the same bits ([ADR 0264](0264-test-measure-shares-no-code-with-library.md)). The three samples of a full turn can fall on one symmetry of the circle: the knots of a spline circle, or θ = π/2, π and 3π/2. Areas, fluxes, moments and solid angles came out wrong or did not converge.

The tolerance was taken from the integrals alone. Where the integrand cancels (a field that lies in a surface, a thin body far from the origin) they are smaller than the rounding in them, and halving ran until the time budget ended.

The field of a solid angle has no bound at its point. On a tilted face that holds the point, the height over the face is rounding, and divided by r³ next to the point it is arbitrarily large.

## Decision

- The midpoint value is the result only if the two halves add up to it and the Gauss sum of the 8 first pieces agrees: `|midpoint - sum| <= max(64 eps * ∫|f|, floor)`. Otherwise the adaptive rule runs.
- No integral is asked for less than `max(64 eps, 4 eps * far / across)` times a scale. `far` is the largest coordinate and `across` the distance over the vertices and edge middles, both of the whole body.
- For area, volume and `face_integral` the scale is the integral, round the same loops, of `|f(p, |n| x)| + |f(p, |n| y)| + |f(p, |n| z)|`, leaving out values that are not finite. For a flux this is at least the field's length times the area element, so it does not vanish when the flux does.
- For a solid angle the scale is 4π. Nothing singular is sampled for it.
- A solid angle's integrand is 0 where `|(p - x) · n̂| <= 64 eps * magnitude`, `magnitude` being the largest coordinate of the point and the vertices.

## Rejected

- Asking for a fourth sample placed unevenly, the option recommended in P4-26's enhancements entry, and sampling the shortcut off the knots, option 1 and recommended in P4-29's (as it stands at commit 51efab4c): a few more points can also be flat or symmetric, with no integral behind them. The Gauss sum is already computed.
- Cutting the first pieces at the surface's knots (option 2 of the same entry): does not cover an analytic surface or a function with the same symmetry.
- Dropping the midpoint rule (ADR 0264): an integer box is then no longer exact with `==`.
- Raising only the relative tolerance by the coordinates' rounding (the author's own, tried first): a cancelling integral has nothing for it to be relative to.
- Stopping when halving no longer shrinks the difference (the author's own): rounding can shrink by chance, and a narrow feature may not.
- The turned integrand as the scale of a solid angle too (the author's own, tried): a sample next to the point made the floor huge, and every other face stopped at its first estimate.
- Leaving out the faces whose surface holds the point (the author's own): a curved surface can pass through the point and still be seen from it elsewhere.

## Consequences

- Linear integrals cost the 40 first samples as well as 3. Area, volume and `face_integral` pass over each face once more for the floor, with three calls of the function at each point.
- `face_integral` calls its function with normals that are not the surface's. A function that is large but finite there makes the result less accurate.
- A few totals move in the last bits.
- The floor is made for measures of the whole body. `face_integral` of a face that is small beside its body can have a floor under its own rounding and time out (docs/enhancements.md).
- The oracle reports no error bound. Far from the origin its accuracy is limited by the coordinates' rounding.
- A feature narrower than the first samples can still be missed, and splines with many knots can miss 1e-10 (docs/enhancements.md).
- Revisit: such a feature is met, a function that is not linear in the normal makes the floor too high, or another field with a singularity on the body is integrated; `integrate`, `weighted` and `rounding_of` in `measure.rs`. Cheap to reverse: test support only.

## Sources

- [Gauss-Legendre quadrature, Wikipedia](https://en.wikipedia.org/wiki/Gauss%E2%80%93Legendre_quadrature). The thresholds are the author's own.

---

Paragraph to append to docs/adr/0264-test-measure-shares-no-code-with-library.md:

Edit (2026-12-25): PR #412 changes the early return and the tolerance. Two midpoint rules with the same bits are no longer enough: the Gauss sum of the first pieces must agree too, because all three samples of a full turn can fall on one symmetry of a circle. No integral is asked for less than a floor taken from the coordinates' rounding over the size of the whole body, and a solid angle takes nothing from a surface whose tangent plane holds the point to within rounding. See docs/adr for PR #412.
