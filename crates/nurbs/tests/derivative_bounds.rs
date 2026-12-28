//! Behavioural tests for `derivative_bounds`, on curves in space and in the
//! plane: numbers at least as large as the length of every derivative up to
//! order 4, from the control points alone.
//!
//! The oracles share nothing with the code under test:
//!
//! - dense sampling (10^4 to 10^5 points) through the `Curve` and `Curve2`
//!   traits, at every break from both sides;
//! - the bound's formula worked in exact fractions (Python `fractions`, the
//!   norms at 60 digits), pasted below with the data it came from;
//! - closed forms, such as the start derivative of a Bezier curve.
//!
//! A comparison with a sampled value allows a relative slack of 1e-12, as the
//! bounds hold to rounding.

use geometry::{Curve, Curve2, Point2, Point3, Side};
use rcad_nurbs::{KnotVector, NurbsCurve, NurbsCurve2, NurbsError};

const SLACK: f64 = 1e-12;

/// The bounds, or the lengths of the derivatives at one parameter: entry `k`
/// is for order `k`, and entry 0 for the distance from the origin.
type Lengths = [f64; 5];

// ---- helpers ----

struct Rng(u64);

impl Rng {
    /// splitmix64, so the tests are deterministic and need no crate.
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 31;
        (z >> 11) as f64 / (1u64 << 53) as f64
    }

    fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.next()
    }
}

fn curve(degree: usize, knots: &[f64], points: &[[f64; 3]], weights: &[f64]) -> NurbsCurve {
    let knots = KnotVector::new(degree, knots.to_vec()).unwrap();
    let points = points.iter().map(|&[x, y, z]| Point3::new(x, y, z));
    NurbsCurve::new(knots, points.collect(), weights.to_vec()).unwrap()
}

fn plane_curve(degree: usize, knots: &[f64], points: &[[f64; 2]], weights: &[f64]) -> NurbsCurve2 {
    let knots = KnotVector::new(degree, knots.to_vec()).unwrap();
    let points = points.iter().map(|&[u, v]| Point2::new(u, v));
    NurbsCurve2::new(knots, points.collect(), weights.to_vec()).unwrap()
}

/// The same knots and weights, with every control point replaced.
fn with_points(c: &NurbsCurve, f: impl Fn(Point3) -> [f64; 3]) -> NurbsCurve {
    let points: Vec<[f64; 3]> = c.control_points().iter().map(|&p| f(p)).collect();
    curve(c.degree(), c.knots().as_slice(), &points, c.weights())
}

fn moved(c: &NurbsCurve, by: [f64; 3]) -> NurbsCurve {
    with_points(c, |p| [p.x + by[0], p.y + by[1], p.z + by[2]])
}

fn scaled(c: &NurbsCurve, by: f64) -> NurbsCurve {
    with_points(c, |p| [p.x * by, p.y * by, p.z * by])
}

/// Entry by entry to a relative 1e-12, or to 1e-13 of the largest entry for
/// one that is zero or nearly so.
fn assert_same(a: &[f64], b: &[f64], what: &str) {
    assert_eq!(a.len(), b.len(), "{what}");
    let top = a.iter().chain(b).fold(0.0_f64, |m, x| m.max(x.abs()));
    for (k, (x, y)) in a.iter().zip(b).enumerate() {
        let allowed = SLACK * x.abs().max(y.abs()) + 1e-13 * top;
        assert!((x - y).abs() <= allowed, "{what}: entry {k}: {x} and {y}");
    }
}

fn space_lengths(c: &NurbsCurve, t: f64, side: Side) -> Lengths {
    let d = c.derivatives_from(t, 4, side).unwrap();
    std::array::from_fn(|k| match k {
        0 => (d.point() - Point3::new(0.0, 0.0, 0.0)).length(),
        _ => d.get(k).unwrap().length(),
    })
}

fn plane_lengths(c: &NurbsCurve2, t: f64, side: Side) -> Lengths {
    let d = c.derivatives_from(t, 4, side).unwrap();
    std::array::from_fn(|k| match k {
        0 => d.point().u.hypot(d.point().v),
        _ => d.get(k).unwrap().length(),
    })
}

/// The largest length of each derivative at `n + 1` even parameters over
/// `knots`' domain, and on both sides of every break.
fn sampled_max(
    knots: &KnotVector,
    breaks: &[f64],
    n: usize,
    lengths: impl Fn(f64, Side) -> Lengths,
) -> Lengths {
    let (start, end) = (knots.domain().start(), knots.domain().end());
    let mut top = [0.0_f64; 5];
    let mut visit = |t: f64, side: Side| {
        for (top, length) in top.iter_mut().zip(lengths(t, side)) {
            *top = top.max(length);
        }
    };
    for i in 0..n {
        visit(start + (end - start) * (i as f64 / n as f64), Side::After);
    }
    visit(end, Side::Before);
    for &t in breaks {
        visit(t, Side::Before);
        visit(t, Side::After);
    }
    top
}

fn assert_covers(bounds: Lengths, sampled: Lengths, what: &str) {
    for (k, (bound, length)) in bounds.iter().zip(sampled).enumerate() {
        assert!(
            length <= bound * (1.0 + SLACK),
            "{what}: order {k}: sampled {length} over the bound {bound}"
        );
    }
}

fn check(c: &NurbsCurve, n: usize, what: &str) {
    let sampled = sampled_max(c.knots(), &c.breaks(), n, |t, side| {
        space_lengths(c, t, side)
    });
    assert_covers(c.derivative_bounds().unwrap(), sampled, what);
}

fn check_plane(c: &NurbsCurve2, n: usize, what: &str) {
    let sampled = sampled_max(c.knots(), &c.breaks(), n, |t, side| {
        plane_lengths(c, t, side)
    });
    assert_covers(c.derivative_bounds().unwrap(), sampled, what);
}

// ---- the shapes used ----

const BEZIER2: [f64; 6] = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
const TWO_SPAN_CUBIC: [f64; 9] = [0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
/// Degree 2, C0 at `t = 1`.
const C0_QUADRATIC: [f64; 8] = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0];

/// Its first derivative control point is the longest at every order: see
/// `a_quartic_bezier_has_its_longest_derivative_control_points`.
fn quartic() -> NurbsCurve {
    curve(
        4,
        &[0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        &[
            [0.0, 0.0, 0.0],
            [1.0, 3.0, 3.0],
            [3.0, 2.0, 1.0],
            [3.0, 0.0, 3.0],
            [1.0, 0.0, 2.0],
        ],
        &[1.0; 5],
    )
}

fn rational_quadratic() -> NurbsCurve {
    curve(
        2,
        &BEZIER2,
        &[[0.0, 0.0, 0.0], [2.0, 3.0, 0.0], [4.0, 0.0, 0.0]],
        &[1.0, 0.5, 1.0],
    )
}

/// A quarter of the unit circle, exact.
fn quarter_circle() -> NurbsCurve {
    curve(
        2,
        &BEZIER2,
        &[[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
        &[1.0, 0.5_f64.sqrt(), 1.0],
    )
}

/// Two quadratic spans of different lengths, polynomial.
fn two_span_quadratic() -> NurbsCurve {
    curve(
        2,
        &[0.0, 0.0, 0.0, 1.0, 3.0, 3.0, 3.0],
        &[
            [0.0, 0.0, 0.0],
            [3.0, 4.0, 0.0],
            [6.0, 0.0, 5.0],
            [9.0, 4.0, 0.0],
        ],
        &[1.0; 4],
    )
}

fn rational_cubic() -> NurbsCurve {
    curve(
        3,
        &TWO_SPAN_CUBIC,
        &[
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [3.0, 3.0, 1.0],
            [5.0, 1.0, 2.0],
            [6.0, 0.0, 0.0],
        ],
        &[1.0, 2.0, 0.5, 3.0, 1.0],
    )
}

fn c0_quadratic(weights: [f64; 5]) -> NurbsCurve {
    curve(
        2,
        &C0_QUADRATIC,
        &[
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [2.0, 0.0, 1.0],
            [3.0, -2.0, 0.0],
            [4.0, 0.0, 2.0],
        ],
        &weights,
    )
}

fn c0_rational() -> NurbsCurve {
    c0_quadratic([1.0, 0.7, 2.0, 0.4, 1.5])
}

/// Degree 5, C0 at `t = 1` and with a simple knot at 2.5, so that each order
/// up to 4 meets control points that belong to no span.
fn quintic(weights: [f64; 12]) -> NurbsCurve {
    let mut knots = vec![0.0; 6];
    knots.extend([1.0; 5]);
    knots.push(2.5);
    knots.extend([4.0; 6]);
    curve(
        5,
        &knots,
        &[
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [2.0, -1.0, 1.0],
            [3.0, 1.0, 2.0],
            [4.0, 0.0, 0.0],
            [5.0, 3.0, -1.0],
            [6.0, 1.0, 1.0],
            [7.0, 2.0, 0.0],
            [8.0, 0.0, 3.0],
            [9.0, -2.0, 1.0],
            [10.0, 1.0, 0.0],
            [12.0, 0.0, 1.0],
        ],
        &weights,
    )
}

const QUINTIC_WEIGHTS: [f64; 12] = [1.0, 2.0, 1.0, 0.5, 1.0, 3.0, 1.0, 0.75, 1.0, 2.0, 1.0, 1.0];

fn shapes() -> Vec<(&'static str, NurbsCurve)> {
    vec![
        ("quartic", quartic()),
        ("two-span quadratic", two_span_quadratic()),
        ("rational quadratic", rational_quadratic()),
        ("quarter circle", quarter_circle()),
        ("rational cubic", rational_cubic()),
        ("C0 quadratic", c0_quadratic([1.0; 5])),
        ("C0 rational quadratic", c0_rational()),
        ("quintic", quintic([1.0; 12])),
        ("rational quintic", quintic(QUINTIC_WEIGHTS)),
    ]
}

// ---- exact values ----

/// By hand, from the control points `(0,0,0), (1,3,3), (3,2,1), (3,0,3),
/// (1,0,2)`. The control points of the derivatives, in order of `i`:
///
/// - order 1, `4 (P(i+1) - P(i))`: `(4,12,12)`, of squared length 304, then
///   shorter ones;
/// - order 2, `12` times the second differences: the first is
///   `12 (1,-4,-5)`, of squared length 144 * 42 = 6048;
/// - order 3, `24` times the third differences: the first is
///   `24 (-3,3,9)`, of squared length 576 * 99 = 57024;
/// - order 4, the only one: `24 (3,0,-16)`, of squared length 576 * 265 =
///   152640.
///
/// The control point furthest from the origin is `(1,3,3)`, at `sqrt(19)`.
#[test]
fn a_quartic_bezier_has_its_longest_derivative_control_points() {
    let expected = [19.0_f64, 304.0, 6048.0, 57024.0, 152640.0].map(f64::sqrt);
    assert_same(
        &quartic().derivative_bounds().unwrap(),
        &expected,
        "quartic",
    );
}

/// The same fact through the trait: a clamped curve's derivative at its start
/// is the first of its control points.
#[test]
fn the_bound_is_the_start_derivative_when_the_first_control_point_is_the_longest() {
    let at_start = space_lengths(&quartic(), 0.0, Side::After);
    let bounds = quartic().derivative_bounds().unwrap();
    for k in 1..=4 {
        assert!(
            (bounds[k] - at_start[k]).abs() <= SLACK * at_start[k],
            "order {k}: {} and {}",
            bounds[k],
            at_start[k]
        );
    }
}

#[test]
fn a_line_has_only_a_first_derivative() {
    // Over [0, 2] from the origin to (6,8,0): C' = (3,4,0).
    let line = curve(
        1,
        &[0.0, 0.0, 2.0, 2.0],
        &[[0.0, 0.0, 0.0], [6.0, 8.0, 0.0]],
        &[1.0, 1.0],
    );
    let bounds = line.derivative_bounds().unwrap();
    assert_same(&bounds[..2], &[10.0, 5.0], "line");
    assert_eq!(bounds[2..], [0.0; 3]);
}

/// Python `fractions`: the weights over their largest, the points relative to
/// the middle of their box, the control points of each derivative by
/// differencing, and `b_k = (a_k + sum_i binom(k, i) omega_i b_(k-i)) /
/// w_min`, with the norms at 60 digits.
#[test]
fn the_bounds_are_the_formula_worked_in_fractions() {
    for (name, c, expected) in [
        (
            "two-span quadratic",
            two_span_quadratic(),
            [9.848857801796104, 10.0, 11.86966254317657, 0.0, 0.0],
        ),
        (
            "rational quadratic",
            rational_quadratic(),
            [
                4.0,
                17.041594578792296,
                96.16637831516918,
                781.4974048365226,
                8559.972318256241,
            ],
        ),
        (
            "rational cubic",
            rational_cubic(),
            [
                6.0,
                144.0,
                7852.405882309075,
                635040.8177688011,
                68548778.4116462,
            ],
        ),
        (
            "quintic",
            quintic([1.0; 12]),
            [
                12.041594578792296,
                16.583123951777,
                101.9803902718557,
                602.9925372672534,
                2173.29243315298,
            ],
        ),
        (
            "rational quintic",
            quintic(QUINTIC_WEIGHTS),
            [
                12.041594578792296,
                216.93388596238842,
                9691.73552064352,
                637815.877096722,
                55947086.56979193,
            ],
        ),
    ] {
        let bounds = c.derivative_bounds().unwrap();
        for k in 0..5 {
            assert!(
                (bounds[k] - expected[k]).abs() <= SLACK * expected[k],
                "{name}: order {k}: {} and {}",
                bounds[k],
                expected[k]
            );
        }
    }
}

// ---- dense sampling ----

#[test]
fn no_sampled_derivative_is_over_the_bound() {
    for (name, c) in shapes() {
        check(&c, 50_000, name);
    }
}

#[test]
fn the_bound_covers_both_sides_of_a_c0_knot() {
    for (name, c) in [
        ("C0 quadratic", c0_quadratic([1.0; 5])),
        ("C0 rational quadratic", c0_rational()),
        ("quintic", quintic([1.0; 12])),
        ("rational quintic", quintic(QUINTIC_WEIGHTS)),
    ] {
        let bounds = c.derivative_bounds().unwrap();
        let [before, after] =
            [Side::Before, Side::After].map(|side| c.derivatives_from(1.0, 1, side).unwrap());
        // Without a jump there would be nothing to cover.
        let jump = (before.get(1).unwrap() - after.get(1).unwrap()).length();
        assert!(jump > 0.1, "{name}: a jump of {jump}");
        for side in [Side::Before, Side::After] {
            assert_covers(bounds, space_lengths(&c, 1.0, side), name);
        }
    }
}

#[test]
fn the_bounds_hold_for_random_curves_of_degree_one_to_six() {
    let mut rng = Rng(7);
    for case in 0..48 {
        let degree = 1 + case % 6;
        // Up to 4 interior knots, each repeated 1 to `degree` times.
        let mut knots = vec![0.0; degree + 1];
        let mut at = 0.0;
        for _ in 0..case % 5 {
            at += rng.range(0.2, 1.5);
            let repeats = 1 + (rng.next() * degree as f64) as usize % degree;
            knots.extend(vec![at; repeats]);
        }
        knots.extend(vec![at + rng.range(0.2, 1.5); degree + 1]);
        let n = knots.len() - degree - 1;
        let points: Vec<[f64; 3]> = (0..n)
            .map(|_| std::array::from_fn(|_| rng.range(-9.0, 9.0)))
            .collect();
        let rational = case % 2 == 1;
        let weights: Vec<f64> = (0..n)
            .map(|_| if rational { rng.range(0.1, 4.0) } else { 1.0 })
            .collect();
        let c = curve(degree, &knots, &points, &weights);
        check(&c, 10_000, &format!("case {case}, degree {degree}"));
    }
}

// ---- curves in the plane ----

const PLANE_POINTS: [[f64; 2]; 5] = [[0.0, 0.0], [1.0, 2.0], [3.0, 3.0], [5.0, 1.0], [6.0, 0.0]];

#[test]
fn the_bounds_hold_for_a_plane_curve() {
    let cubic = plane_curve(
        3,
        &TWO_SPAN_CUBIC,
        &PLANE_POINTS,
        &[1.0, 2.0, 0.5, 3.0, 1.0],
    );
    check_plane(&cubic, 50_000, "plane cubic");
    let c0 = plane_curve(2, &C0_QUADRATIC, &PLANE_POINTS, &[1.0, 0.7, 2.0, 0.4, 1.5]);
    check_plane(&c0, 50_000, "plane C0 quadratic");
}

#[test]
fn a_plane_curve_has_the_bounds_of_the_same_curve_in_space() {
    let weights = [1.0, 2.0, 0.5, 3.0, 1.0];
    let in_space = PLANE_POINTS.map(|[u, v]| [u, v, 0.0]);
    assert_eq!(
        plane_curve(3, &TWO_SPAN_CUBIC, &PLANE_POINTS, &weights).derivative_bounds(),
        curve(3, &TWO_SPAN_CUBIC, &in_space, &weights).derivative_bounds(),
    );
}

// ---- invariances ----

/// The shifts are powers of two and the points small whole numbers, so the
/// moved points are exact.
#[test]
fn moving_a_curve_leaves_its_derivative_bounds_alone() {
    let by = [1_048_576.0, -262_144.0, 524_288.0];
    for (name, c) in shapes() {
        let here = c.derivative_bounds().unwrap();
        let there = moved(&c, by).derivative_bounds().unwrap();
        assert_eq!(here[1..], there[1..], "{name}");
        // Entry 0 is a distance from the origin, which does change.
        assert!(there[0] > 1.0e6, "{name}");
    }
}

/// A bound taken from the absolute coordinates would lose the digits of the
/// small differences.
#[test]
fn a_small_curve_far_from_the_origin_keeps_its_bounds() {
    let shift = [1_048_576.0; 3];
    // With uneven weights the bounds depend a little on the point the control
    // points are taken relative to, and that is rounded to 2^-33 out there,
    // 1e-7 of the curve's size.
    for (name, c, slack) in [
        ("quartic", quartic(), 0.0),
        ("rational cubic", rational_cubic(), 1e-6),
    ] {
        let far = moved(&scaled(&c, 1e-3), shift);
        // The move rounds the points, so compare with the curve as it was
        // stored, moved back exactly.
        let near = moved(&far, shift.map(|x| -x));
        let (far, near) = (
            far.derivative_bounds().unwrap(),
            near.derivative_bounds().unwrap(),
        );
        for k in 1..=4 {
            assert!(
                (far[k] - near[k]).abs() <= slack * near[k],
                "{name}: order {k}: {} and {}",
                far[k],
                near[k]
            );
        }
    }
}

#[test]
fn scaling_the_points_scales_every_entry() {
    for by in [2.5_f64, -3.0, 1e-3, 1e6] {
        for (name, c) in shapes() {
            let expected = c.derivative_bounds().unwrap().map(|b| b * by.abs());
            assert_same(
                &scaled(&c, by).derivative_bounds().unwrap(),
                &expected,
                &format!("{name} by {by:e}"),
            );
        }
    }
}

#[test]
fn a_reversed_curve_has_the_same_bounds() {
    for (name, c) in shapes() {
        assert_same(
            &c.reversed().unwrap().derivative_bounds().unwrap(),
            &c.derivative_bounds().unwrap(),
            name,
        );
    }
}

// ---- dynamic range ----

#[test]
fn the_bounds_hold_from_a_thousandth_of_a_millimetre_to_a_kilometre() {
    for by in [1e-3, 1.0, 1e6] {
        for (name, c) in shapes() {
            check(&scaled(&c, by), 5_000, &format!("{name} by {by:e}"));
        }
    }
}

// ---- errors ----

#[test]
fn a_derivative_too_large_for_an_f64_is_an_overflow() {
    // The ends are 3.4e308 apart.
    let line = curve(
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[[-1.7e308, 0.0, 0.0], [1.7e308, 0.0, 0.0]],
        &[1.0, 1.0],
    );
    assert_eq!(line.derivative_bounds(), Err(NurbsError::Overflow));
    let parabola = plane_curve(
        2,
        &BEZIER2,
        &[[-1.7e308, 0.0], [0.0, 0.0], [1.7e308, 0.0]],
        &[1.0; 3],
    );
    assert_eq!(parabola.derivative_bounds(), Err(NurbsError::Overflow));
}
