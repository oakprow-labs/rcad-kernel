# 389. A local curve from three-point tangents, limited at sharp turns

Status: accepted, 2026-12-24.

## Context

`interpolate_curve` solves one system for all points, and its curvature is continuous. Between very unevenly spaced points it can bulge or turn back, whatever the parameterization. Case C1 of the hard-input corpus records the bulge for uniform, centripetal and chord-length parameters. Uneven spacing is not the only cause: case C3 is a hairpin with steps of about 1, 1 and 1, and with the default parameters the curve goes past its turn. On 500 random polygons with steps from 1e-3 to 1e3, measured once and not kept as a test, the cubic with the default parameters strayed further than a quarter of the gap on about 20% of the pieces, and by up to 1.3 gaps. A caller with such points had no curve that passes through them and stays near them.

No document gives names for this, and docs/design.md says that the parameterization is the caller's choice, defaulting to centripetal.

## Decision

- **Two new functions, `interpolate_curve_local` and `interpolate_curve_local_2d`.** "Local" is the usual word for a curve built piece by piece from nearby points, against one system for all of them. The suffix `_2d` comes last, as in `approximate_curves_shared_2d`.
- **A cubic Bezier piece for each step,** with every inner knot twice. A double knot in a cubic is always C1, so the derivative is continuous by construction.
- **The tangent at an inner point is that of the parabola through it and its two neighbours,** with chord-length parameters. The end pieces are parabolas.
- **Where the points turn by more than 90 degrees, the weight of the two directions is limited** so that the tangent has no part pointing back along either. With `c` the cosine of the turn, the weight of the direction after is kept in `[-c / (1 - c), 1 / (1 - c)]`. At `c = 0` those limits are 0 and 1, so the tangent does not jump there. `c` is limited to `[-1, 0]`, since rounding puts it below -1 on many exact turn-backs.
- **Chord length is fixed.** This departs from docs/design.md, "Parameterization is the caller's choice". The promise does not require it: centripetal parameters keep it too (see Rejected). The reason is accuracy. A chord is close to the length of the arc over it, so on uneven points of a smooth shape the error still falls by about 8 for each doubling. With centripetal parameters it falls by about 4. Chord length also keeps a level run of close points level: case C1 dips by 1.5e-7, against 1.0e-4.
- **The promise is a quarter of the gap, moving only forward,** to a rounding error of the whole length and of the largest coordinate. It is not "cannot overshoot": at a sharp corner the curve leaves the range of the points by up to that much.
- **A step's length is taken from the knots,** `(t[i+1] - t[i])` times the total. The knots hold rounded parameters. With the distance itself the curve misses its points by a rounding error of the whole length: 5e-13 for 10,000 random points in a box 2 wide, against 3e-16 this way.

Why the promise holds:

- The limit gives `T . e >= 0` along both unit directions `e` at an inner point, and `|T| <= 1`. Along its own chord an inner piece's derivative then has the Bezier values `s0`, `3 - s0 - s1` and `s1`, with `s0` and `s1` in [0, 1], so it is never negative.
- The two middle control points are at most `h/3` from the chord, for a gap of `h`, so the curve is at most `(3/4)(h/3) = h/4` from it.
- An end piece moves along its chord at a speed that goes evenly from `2 - s` to `s`, and has the same bound.

## Rejected

Names:

- `interpolate_curve_shape_preserving`. SciPy uses the word for its PCHIP interpolator, which works on one coordinate at a time. This curve can leave the range of its points.
- `interpolate_curve_monotone`. It would promise that each coordinate only rises or falls with the data, which does not hold here.
- `interpolate_curve_bessel` or `interpolate_curve_catmull_rom`, after the rule for the tangents. The limit at sharp turns makes it another curve, and a better rule would leave the name wrong.
- `interpolate_curve_chord_length`. The smooth curve with chord-length parameters is a different curve.

Methods. Unless a source is named, the option and the numbers are the author's own:

- **The same tangents with centripetal parameters,** which is the centripetal Catmull-Rom curve. It keeps the same promise with no limit at sharp turns. Yuksel, Schaefer and Keyser prove that it never moves back within a piece, that it stays within a quarter of the gap, and that boxes square to the segments hold it. It is also the better curve beside a very short step. With a step a thousandth as long and square to it at one end, and going straight on at the other, a long inner piece bends by 0.0045 of its length, against 0.148 here, and a first or last piece by 0.0077, against 0.250. An inner piece with such steps to the same side at both ends bends as much as an end piece. Rejected for its accuracy: its tangent halves the turn whatever the two steps are, so on uneven points of a smooth curve the error falls by 4 for each doubling, not 8. At 128 steps along a sine, alternately 1 and 3 long, it is 3.2e-4 against 1.0e-5 here. On case C1 it dips by 1.0e-4, against 1.5e-7.
- **The same tangents with chord-length parameters and no limit,** the chordal Catmull-Rom curve. The same paper proves the quarter for it, but only from the infinite line through the two points, and says itself that this does not bound the distance from the segment. At a turn back it goes past the point, by up to an eighth of the gap in an end piece.
- **An argument for the parameterization.** `Parameterization` takes exponents from 0 to 1. With the limit, the promise held for exponents from 1/2 to 1 on 6,000 random polygons. The paper has a quarter or less for the distance there, and an eighth at 2/3. Below 1/2 there is no bound: at 0.4 the curve strayed by up to 3.8 gaps. So the argument would have to refuse half of what the type allows, for a choice that no caller has asked for. It can be added later without breaking anybody.
- **Tangents weighted by how much the neighbours turn,** from five points. The direction before gets the weight `|e[i+1] - e[i]| + d` and the direction after `|e[i-1] - e[i-2]| + d`, over their sum, with a missing turn counted as 0. Straight runs stay straighter: with `d = 1e-11`, C1 dips by 3.5e-13. But at a corner between two straight runs only `d` keeps the weights from being 0/0, so rounding decides: moving such a corner to 1e6 from the origin turned a unit tangent by up to 0.65, against 3e-10 here at a step of 1. A larger `d` only trades one for the other: at 1e-8 it is 3.5e-10 and 0.009. The rule also bulges twice as far on a U of three equal steps (0.25 against 0.125).
- **A monotone cubic for each coordinate.** It depends on the axes, and it must stop at a hairpin.
- **Other knots or another default for `interpolate_curve`.** It would move every loft.

## Consequences

- The error falls by about 8 for each doubling of smooth points. For evenly spaced ones that of `interpolate_curve` falls by 16 or more: at 128 steps along a sine, 5.3e-6 against 4.6e-8.
- The curvature jumps at each point, and a closed row of points has a kink where it closes (docs/enhancements.md).
- A tangent follows a short step beside a long one. The paper calls this the least favorable property of chordal parameters. Two points closer than the model's tolerance can bend the curve by the whole quarter, so the docs say to merge them first.
- Where a narrow hairpin turns at a single point, with sides of length `l` whose far ends are `h` apart, the curvature is `8 l / h^2` along a side that ends there, `16 l / h^2` along one that goes on straight, and `24 l / h^2` along one that turns back again.
- Lofts still use the smooth interpolation (docs/enhancements.md).

Revisit: the tangent rule, if callers need it straighter beside a short step; `inner_tangent` in `crates/fit/src/local_interpolation.rs`. Cheap for the API, but every curve made with it moves a little.

Revisit: the fixed parameterization, if callers mostly bring points a hair apart that they cannot merge, where centripetal parameters do better, or if one needs the curve at given parameters, as a loft would; a further function that takes them, with a promise of its own. Adding one breaks nobody. Changing the spacing of these functions would move every curve made with them.

Revisit: the names, before the first release that carries them. Not cheap after: callers break.

## Sources

Lines are as of 8c5120f.

- docs/design.md:510 (the parameterization is the caller's choice); docs/plan.md, task 33 (the hard-input corpus).
- crates/fit/src/local_interpolation.rs:41 and :49 (the two functions), :59 (`local_cubic`), :74 (the step from the knots), :89 (`tangents`), :108 (`inner_tangent`).
- crates/fit/tests/local_interpolation.rs; crates/fit/tests/corpus_hard_inputs.rs:58 (case C1, uneven spacing) and :170 (case C3, the hairpin).
- Earlier decisions: [PR 87](0087-fit-uses-banded-qr-solver.md) (the parameterization and its default) and [PR 118](0118-interpolation-knots-average-parameters.md) (the smooth curve's knots).
- C. Yuksel, S. Schaefer, J. Keyser, "Parameterization and Applications of Catmull-Rom Curves", Computer-Aided Design, 2011, sections 3 (no cusp), 4 (the distance, for each exponent) and 6.3 (short edges): https://people.engr.tamu.edu/schaefer/research/cr_cad.pdf
- M. S. Floater, "On the deviation of a parametric cubic spline interpolant from its data polygon", 2007, section 1, which reports the same difference for the smooth cubic spline: fourth order with chordal parameters, and second at best with centripetal ones: https://www.mn.uio.no/math/english/people/aca/michaelf/papers/spline_param.pdf
- The three-point tangent and its names (Bessel, Overhauser), from documentation: https://splines.readthedocs.io/euclidean/catmull-rom-non-uniform.html
- Names in other libraries, from their documentation only: "Local Cubic Interpolation", only C1 and nearer to the polyline, in the GUL manual, https://gul.sourceforge.net/viewdog-manual/node25.html; "shape-preserving" in SciPy, https://docs.scipy.org/doc/scipy/reference/interpolate.html; `interpolate_curve` in NURBS-Python, https://nurbs-python.readthedocs.io/en/5.x/module_fitting.html
- No other kernel's code was read.
