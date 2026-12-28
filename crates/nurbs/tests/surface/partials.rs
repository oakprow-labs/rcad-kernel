//! Partial derivatives of every order, against closed forms and exact values.

use super::fixtures::*;
use geometry::{
    GeometryError, MAX_DERIVATIVE_ORDER, Point3, Side, Surface, SurfaceDerivatives, Vector3,
};
use rcad_nurbs::{KnotVector, NurbsSurface};
use std::f64::consts::FRAC_PI_2;

fn get(d: &SurfaceDerivatives, i: usize, j: usize) -> Vector3 {
    d.get(i, j).unwrap()
}

/// Every `(i, j)` with `1 <= i + j <= order`.
fn orders(order: usize) -> impl Iterator<Item = (usize, usize)> {
    (1..=order).flat_map(|n| (0..=n).map(move |j| (n - j, j)))
}

fn factorial(n: usize) -> f64 {
    (1..=n).map(|k| k as f64).product()
}

/// The `k`-th derivative of [`arc_point`] in `t`. It is
/// `c / conj(c) + (1 - c / conj(c)) / (1 + conj(c) t)`, so for `k >= 1` it has
/// `(1 - c / conj(c)) (-1)^k k! conj(c)^k / (1 + conj(c) t)^(k + 1)`.
fn arc_derivative(phi: f64, t: f64, k: usize) -> Complex {
    if k == 0 {
        return arc_point(phi, t);
    }
    let c = arc_constant(phi);
    let conj = Complex(c.0, -c.1);
    let ratio = c.div(conj);
    let z = Complex(1.0 + conj.0 * t, conj.1 * t);
    let mut value = Complex(1.0 - ratio.0, -ratio.1).div(z);
    for n in 1..=k {
        let Complex(x, y) = value.mul(conj).div(z);
        value = Complex(-(n as f64) * x, -(n as f64) * y);
    }
    value
}

impl Sphere {
    /// The derivatives of the two arcs at fractions `(t, w)` of the domains,
    /// in the surface's own parameters.
    fn factors(&self, (t, w): (f64, f64), i: usize, j: usize) -> (Complex, Complex) {
        let along = |phi: f64, (a, b): (f64, f64), t: f64, k: usize| {
            let chain = (b - a).powi(k as i32);
            let Complex(x, y) = arc_derivative(phi, t, k);
            Complex(x / chain, y / chain)
        };
        (
            along(self.phi.0, self.du, t, i),
            along(self.phi.1, self.dv, w, j),
        )
    }
}

#[test]
fn every_partial_of_a_sphere_matches_its_closed_form() {
    for case in sphere_cases() {
        let s = case.surface();
        // An arc's rounded weights carry an error that grows as its angle
        // shrinks.
        let limit = 5e-15 / (case.phi.0.min(1.0) * case.phi.1.min(1.0));
        for ((u, v), place) in case.samples() {
            let d = s.derivatives(u, v, MAX_DERIVATIVE_ORDER).unwrap();
            for (i, j) in orders(MAX_DERIVATIVE_ORDER) {
                let (xy, rz) = case.factors(place, i, j);
                let z = if i == 0 { rz.1 } else { 0.0 };
                let want = Vector3::new(rz.0 * xy.0, rz.0 * xy.1, z) * case.r;
                let size = case.r * xy.abs() * rz.abs();
                let off = (get(&d, i, j) - want).length() / (size * (i + j) as f64);
                assert!(off <= limit, "{case:?} ({i}, {j}) at ({u}, {v}): {off:e}");
            }
        }
    }
}

// `S . S = r^2`, differentiated. Each sum is compared with the size of the
// factors in it, which at the pole is not that of `S_u` itself.
#[test]
fn a_sphere_keeps_its_distance_from_the_centre() {
    for case in sphere_cases() {
        let s = case.surface();
        for ((u, v), place) in case.samples() {
            let d = s.derivatives(u, v, 2).unwrap();
            let p = d.point();
            let p = Vector3::new(p.x, p.y, p.z);
            let size = |i, j| {
                let (xy, rz) = case.factors(place, i, j);
                case.r * xy.abs() * rz.abs()
            };
            for (i, j) in [(1, 0), (0, 1)] {
                let off = p.dot(get(&d, i, j)).abs() / (case.r * size(i, j));
                assert!(off <= 5e-15, "{case:?} ({i}, {j}) at ({u}, {v}): {off:e}");
            }
            for (a, b) in [((1, 0), (1, 0)), ((1, 0), (0, 1)), ((0, 1), (0, 1))] {
                let second = (a.0 + b.0, a.1 + b.1);
                let sum =
                    get(&d, a.0, a.1).dot(get(&d, b.0, b.1)) + p.dot(get(&d, second.0, second.1));
                let of = size(a.0, a.1) * size(b.0, b.1) + case.r * size(second.0, second.1);
                let off = sum.abs() / of;
                assert!(off <= 5e-15, "{case:?} {second:?} at ({u}, {v}): {off:e}");
            }
        }
    }
}

// With `n = i + j` and `g_n` the `n`-th derivative of `12 / t` at
// `t = 1 + u + v`, Leibniz's rule gives every partial of `12 (1, u, v) / t`.
#[test]
fn weights_that_do_not_separate_give_the_right_mixed_partials() {
    let s = reciprocal();
    for k in 0..17 * 17 {
        let (u, v) = (grid((0.0, 1.0), k / 17, 16), grid((0.0, 1.0), k % 17, 16));
        let d = s.derivatives(u, v, MAX_DERIVATIVE_ORDER).unwrap();
        let g = |n: usize| {
            let sign = if n.is_multiple_of(2) { 12.0 } else { -12.0 };
            sign * factorial(n) / (1.0 + u + v).powi(n as i32 + 1)
        };
        for (i, j) in orders(MAX_DERIVATIVE_ORDER) {
            let n = (i + j) as f64;
            let (g, below) = (g(i + j), g(i + j - 1));
            let want = Vector3::new(g, u * g + i as f64 * below, v * g + j as f64 * below);
            let off = (get(&d, i, j) - want).length() / (g.abs() + n * below.abs());
            assert!(off <= 2e-15 * n, "({i}, {j}) at ({u}, {v}): {off:e}");
        }
    }
}

type Row = (usize, usize, [f64; 3]);

// Exact values for `net(1, 1)`: on the same inputs, in rational arithmetic, the
// sums over the net were expanded about `(u, v)` as power series in two
// variables, from truncated Taylor polynomials of the basis functions, and
// divided as series. That shares no method with the code under test.

#[rustfmt::skip]
const INSIDE: [Row; 9] = [
    (1, 0, [6.3298196774048625, 2.113032148341891, 0.45221813661167554]),
    (0, 1, [0.6364563665580157, 3.6553182456060034, 0.5263457760901666]),
    (2, 0, [-2.972419634878751, 4.816363861522253, -8.847614478440661]),
    (1, 1, [1.3214277977330462, 2.2111606538453366, 3.160748231263584]),
    (0, 2, [0.1408021711944752, -0.14986890676733292, -1.369204618712632]),
    (3, 0, [24.166740109823746, -42.80596995794636, 20.0924466166439]),
    (2, 1, [-27.703326384280224, -7.555597343707839, -5.061090207674114]),
    (1, 2, [-2.3983819365481422, -7.238680036755754, 5.114039244079509]),
    (0, 3, [-0.5750830098136845, -3.327134928190451, -0.5132508436193407]),
];

/// At both knots, from `After` in each parameter.
#[rustfmt::skip]
const KNOT: [Row; 9] = [
    (1, 0, [3.4588888888888887, -0.09333333333333334, 0.9422222222222222]),
    (0, 1, [0.23777777777777778, 3.92, 1.6711111111111112]),
    (2, 0, [65.02755555555555, -15.829333333333333, 48.867555555555555]),
    (1, 1, [1.9508148148148148, -0.1991111111111111, -0.07585185185185185]),
    (0, 2, [-1.7860740740740741, 2.7093333333333334, -1.1282962962962964]),
    (3, 0, [-444.99184197530866, 80.01611851851852, -285.1625086419753]),
    (2, 1, [-96.53127901234568, -33.79579259259259, -153.68090864197532]),
    (1, 2, [0.5600395061728395, -17.03063703703704, -20.280256790123456]),
    (0, 3, [0.7947851851851852, -12.6208, -3.553659259259259]),
];

/// What changes there from `Before` in `u`. The knot is double and the degree
/// 3, so the first partial is continuous.
#[rustfmt::skip]
const KNOT_BEFORE_U: [Row; 3] = [
    (2, 0, [-59.91762962962963, -10.104888888888889, 28.41125925925926]),
    (3, 0, [-222.5065086419753, -12.96877037037037, 15.912454320987655]),
    (2, 1, [62.43207901234568, -21.583644444444445, -26.71755061728395]),
];

/// What changes there from `Before` in `v`.
#[rustfmt::skip]
const KNOT_BEFORE_V: [Row; 3] = [
    (0, 2, [-0.30903703703703705, -59.21066666666667, 16.45985185185185]),
    (1, 2, [-0.9206518518518518, 98.98477037037037, -151.9653925925926]),
    (0, 3, [-6.220325925925926, -59.25546666666666, -58.6221037037037]),
];

/// At the corner where `u` ends and `v` starts.
#[rustfmt::skip]
const CORNER: [Row; 9] = [
    (1, 0, [7.5, 0.0, 0.0]),
    (0, 1, [10.0, 56.0, 24.0]),
    (2, 0, [-69.0, 0.0, -80.0]),
    (1, 1, [98.0, -56.0, -24.0]),
    (0, 2, [-263.5, -1456.0, -642.0]),
    (3, 0, [-728.3333333333334, 0.0, -554.6666666666666]),
    (2, 1, [2270.6666666666665, -1904.0, 250.66666666666666]),
    (1, 2, [-2251.5, 3248.0, 1410.0]),
    (0, 3, [10326.0, 57120.0, 25128.0]),
];

/// `KNOT` with some rows changed.
fn knot_with(changes: &[Row]) -> Vec<Row> {
    let change = |row: &Row| changes.iter().find(|c| (c.0, c.1) == (row.0, row.1));
    KNOT.iter().map(|r| *change(r).unwrap_or(r)).collect()
}

#[test]
fn partials_match_exact_values_from_each_side() {
    use Side::{After, Before};
    let s = net(1.0, 1.0);
    let mut cases = vec![
        ((0.75, 0.5), (After, After), KNOT.to_vec()),
        ((0.75, 0.5), (Before, After), knot_with(&KNOT_BEFORE_U)),
        ((0.75, 0.5), (After, Before), knot_with(&KNOT_BEFORE_V)),
        ((1.5, 0.0), (Before, After), CORNER.to_vec()),
    ];
    for sides in [
        (After, After),
        (After, Before),
        (Before, After),
        (Before, Before),
    ] {
        cases.push(((0.3125, 1.125), sides, INSIDE.to_vec()));
    }
    for ((u, v), sides, rows) in cases {
        let d = s.derivatives_from(u, v, 3, sides.0, sides.1).unwrap();
        for (i, j, [x, y, z]) in rows {
            let largest = x.abs().max(y.abs()).max(z.abs());
            let off = (get(&d, i, j) - Vector3::new(x, y, z)).length() / largest;
            assert!(off <= 1e-14, "({i}, {j}) at ({u}, {v}), {sides:?}: {off:e}");
        }
    }
}

#[test]
fn partials_of_a_saddle_are_right_at_any_degrees() {
    for (p, q) in SADDLE_DEGREES {
        let s = saddle(p, q);
        // Differencing multiplies rounding by about the degree squared.
        let second = 1e-14 * (p.max(q) * p.max(q)) as f64;
        for (u, v) in saddle_samples() {
            let d = s.derivatives(u, v, 2).unwrap();
            for (i, j, want, limit) in [
                (1, 0, Vector3::new(1.0, 0.0, v), 2e-14),
                (0, 1, Vector3::new(0.0, 1.0, u), 2e-14),
                (2, 0, Vector3::ZERO, second),
                (1, 1, Vector3::new(0.0, 0.0, 1.0), second),
                (0, 2, Vector3::ZERO, second),
            ] {
                let off = (get(&d, i, j) - want).length();
                assert!(off <= limit, "{p}, {q}: ({i}, {j}) at ({u}, {v}): {off:e}");
            }
        }
    }
    assert!(
        saddle(25, 25)
            .derivatives(0.7, 1.3, MAX_DERIVATIVE_ORDER)
            .is_ok()
    );
}

#[test]
fn partials_past_the_eighth_are_right_at_high_degrees() {
    // (u, v, u^12 v^11) as one polynomial piece: of the z coordinates only the
    // last is not 0.
    let (p, q) = (12, 11);
    let z = |i, j| if (i, j) == (p, q) { 1.0 } else { 0.0 };
    let points = (0..=p)
        .flat_map(|i| (0..=q).map(move |j| (i, j)))
        .map(|(i, j)| Point3::new(i as f64 / p as f64, j as f64 / q as f64, z(i, j)))
        .collect();
    let (ku, kv) = (piece(p, (0.0, 1.0)), piece(q, (0.0, 1.0)));
    let s = NurbsSurface::new(ku, kv, points, vec![1.0; (p + 1) * (q + 1)]).unwrap();
    // The k-th derivative of t^n at t, and at 1, where it is largest.
    let power = |n: usize, k: usize, t: f64| {
        if k > n {
            return (0.0, 0.0);
        }
        let most = factorial(n) / factorial(n - k);
        (most * t.powi((n - k) as i32), most)
    };
    for (u, v) in [(0.75, 0.625), (0.3, 0.4), (1.0, 1.0), (0.0, 0.9)] {
        let d = s.derivatives(u, v, MAX_DERIVATIVE_ORDER).unwrap();
        for (i, j) in orders(MAX_DERIVATIVE_ORDER) {
            let ((a, most_a), (b, most_b)) = (power(p, i, u), power(q, j, v));
            let off = (get(&d, i, j).z - a * b).abs();
            let limit = 1e-13 * most_a * most_b;
            assert!(off <= limit, "({i}, {j}) at ({u}, {v}): {off:e}, {limit:e}");
        }
    }
}

#[test]
fn the_point_is_the_same_at_every_order_and_side() {
    let s = net(1.0, 1.0);
    for u in [0.0, 0.4, 0.75, 1.5] {
        for v in [0.0, 0.5, 1.1, 2.0] {
            let point = s.evaluate(u, v).unwrap();
            assert_eq!(s.point_at(u, v), Ok(point));
            for order in 0..=MAX_DERIVATIVE_ORDER {
                assert_eq!(s.derivatives(u, v, order).unwrap().point(), point);
                for (us, vs) in allowed_sides(u, v) {
                    let d = s.derivatives_from(u, v, order, us, vs).unwrap();
                    assert_eq!(
                        d.point(),
                        point,
                        "order {order}, ({u}, {v}), {us:?}, {vs:?}"
                    );
                    assert_eq!(d.get(order + 1, 0), None);
                }
            }
        }
    }
    for requested in [MAX_DERIVATIVE_ORDER + 1, usize::MAX] {
        let want = Err(GeometryError::UnsupportedDerivativeOrder { requested, max: 16 });
        assert_eq!(s.derivatives(0.4, 1.1, requested), want);
        let from = s.derivatives_from(0.4, 1.1, requested, Side::After, Side::Before);
        assert_eq!(from, want);
    }
}

/// The sides of `(u, v)` that stay in the domain of `net(1, 1)`.
fn allowed_sides(u: f64, v: f64) -> Vec<(Side, Side)> {
    let of = |t: f64, end: f64| {
        let sides = [(Side::Before, t > 0.0), (Side::After, t < end)];
        sides.into_iter().filter(|s| s.1).map(|s| s.0)
    };
    of(u, 1.5)
        .flat_map(|a| of(v, 2.0).map(move |b| (a, b)))
        .collect()
}

#[test]
fn a_side_that_leaves_its_domain_is_an_error() {
    use Side::{After, Before};
    let s = net(1.0, 1.0);
    let leaves = |parameter, side| Err(GeometryError::SideOutOfDomain { parameter, side });
    for (end, out, back) in [(0.0, Before, After), (1.5, After, Before)] {
        assert_eq!(
            s.derivatives_from(end, 1.0, 1, out, After),
            leaves(end, out)
        );
        assert!(s.derivatives_from(end, 1.0, 1, back, After).is_ok());
    }
    for (end, out, back) in [(0.0, Before, After), (2.0, After, Before)] {
        assert_eq!(
            s.derivatives_from(1.0, end, 1, After, out),
            leaves(end, out)
        );
        assert!(s.derivatives_from(1.0, end, 1, After, back).is_ok());
    }
}

#[test]
fn the_arguments_are_checked_in_the_stated_order() {
    use Side::{After, Before};
    let s = net(1.0, 1.0);
    let (du, dv) = (s.u_domain(), s.v_domain());
    let outside = |parameter, domain| GeometryError::ParameterOutOfDomain { parameter, domain };
    let error = |u, v, us, vs| s.derivatives_from(u, v, 17, us, vs).unwrap_err();
    match error(f64::NAN, 5.0, After, After) {
        GeometryError::ParameterOutOfDomain { parameter, domain } => {
            assert!(parameter.is_nan() && domain == du);
        }
        other => panic!("{other:?}"),
    }
    let side = |parameter, side| GeometryError::SideOutOfDomain { parameter, side };
    assert_eq!(error(1.5, 5.0, After, After), side(1.5, After));
    assert_eq!(error(1.5, 5.0, Before, After), outside(5.0, dv));
    assert_eq!(error(1.5, 0.0, Before, Before), side(0.0, Before));
    let order = GeometryError::UnsupportedDerivativeOrder {
        requested: 17,
        max: 16,
    };
    assert_eq!(error(1.5, 0.0, Before, After), order);
    // Without sides.
    assert_eq!(s.derivatives(-1.0, 5.0, 17), Err(outside(-1.0, du)));
    assert_eq!(s.derivatives(1.0, 5.0, 17), Err(outside(5.0, dv)));
    assert_eq!(s.evaluate(1.0, 5.0), Err(outside(5.0, dv)));
}

#[test]
fn interior_knots_are_breaks_and_the_plain_partials_are_after_them() {
    let s = net(1.0, 1.0);
    assert_eq!((s.u_breaks(), s.v_breaks()), (vec![0.75], vec![0.5]));
    let smooth = arcs(1.0, (FRAC_PI_2, 1.0), (0.0, 1.0), (0.0, 1.0));
    assert_eq!((smooth.u_breaks(), smooth.v_breaks()), (vec![], vec![]));
    for (u, v, us, vs) in [
        (0.75, 0.5, Side::After, Side::After),
        (1.5, 2.0, Side::Before, Side::Before),
        (1.5, 0.5, Side::Before, Side::After),
        (0.75, 2.0, Side::After, Side::Before),
    ] {
        let from: Result<_, _> = s.derivatives_from(u, v, 3, us, vs);
        assert_eq!(s.derivatives(u, v, 3), from, "({u}, {v})");
    }
}

/// Of degree 2 by 2 over the unit square, with control points
/// `(x_i, x_j, x_i x_j)` for `x = 0, 1, 3`, the last weight `w`, its two
/// neighbours `c w` and the others `large`. At (1, 1) its first partials are
/// `k (1, 0, 3)` and `k (0, 1, 3)` with `k = 4 (c w / w)`.
fn uneven(large: f64, w: f64, c: f64) -> (NurbsSurface, f64) {
    let x = [0.0, 1.0, 3.0];
    let points = (0..9).map(|k| Point3::new(x[k / 3], x[k % 3], x[k / 3] * x[k % 3]));
    let mut weights = vec![large; 9];
    weights[8] = w;
    weights[5] = c * w;
    weights[7] = c * w;
    let unit = || piece(2, (0.0, 1.0));
    let s = NurbsSurface::new(unit(), unit(), points.collect(), weights).unwrap();
    (s, 4.0 * (c * w / w))
}

fn check_uneven(large: f64, w: f64, c: f64) {
    let (s, k) = uneven(large, w, c);
    let d = s.derivatives(1.0, 1.0, 1).unwrap();
    for (i, j, want) in [
        (1, 0, Vector3::new(k, 0.0, 3.0 * k)),
        (0, 1, Vector3::new(0.0, k, 3.0 * k)),
    ] {
        let off = (get(&d, i, j) - want).length() / want.length();
        assert!(off <= 1e-13, "{large:e}, {w:e}, {c}: ({i}, {j}) {off:e}");
    }
}

// On both sides of every limit, with weights that have no influence there.
#[test]
fn a_huge_weight_with_no_influence_does_not_matter() {
    let limit = (-100.0_f64).exp2();
    for (large, w, c) in [
        (1.0, 1e-30, 1.5),
        (1.0, (-99.0_f64).exp2(), 1.0),
        (1.0, limit.next_up(), 1.0),
        (1.0, limit, 1.0),
        (1.0, limit.next_down(), 1.0),
        (f64::MAX, SUB, 1.0),
        (f64::MAX, SUB, 3.0),
    ] {
        check_uneven(large, w, c);
    }
}

/// A rational curve `X`, in one coordinate, with its derivatives at a
/// parameter: the exact values of the tests in `wide_derivatives.rs`, worked
/// out in rational arithmetic.
struct Line {
    knots: KnotVector,
    xs: &'static [f64],
    weights: &'static [f64],
    at: f64,
    side: Side,
    want: &'static [f64],
}

fn lines() -> [Line; 3] {
    [
        // Each order divides by the span's length, so the small weights' part
        // is out of range by order 7.
        Line {
            knots: piece(8, (0.0, 1e6)),
            xs: &[
                -352.334, 301.869, 71.764, -884.002, -925.009, -860.289, -150.962, -752.396,
                254.866,
            ],
            weights: &[
                1.0, 3e-292, 3e-292, 3e-292, 3e-292, 3e-292, 3e-292, 3e-292, 3e-292,
            ],
            at: 1e6,
            side: Side::Before,
            want: &[
                0.008058095999999999,
                9.0086976e-08,
                9.80937552e-13,
                8.189705999999999e-18,
                4.952017056e-23,
                2.2601845727999997e-28,
                7.6006252223999996e-34,
                -8.160768e+250,
            ],
        },
        // A very short span.
        Line {
            knots: piece(3, (0.0, 1.2591116069967207e-198)),
            xs: &[0.0, 1.0, 3.0, -2.0],
            weights: &[2.36e167, 4.0e-264, 2.6e-161, 2.5e-247],
            at: 0.0,
            side: Side::After,
            want: &[
                4.0383598518642735e-233,
                1.2508504674845464e69,
                5.960633484118796e267,
            ],
        },
        // An interior knot.
        Line {
            knots: knots(3, &[0.0, 0.0, 0.0, 0.0, 5e5, 1e6, 1e6, 1e6, 1e6]),
            xs: &[0.0, 1.0, 3.0, -2.0, 5.0],
            weights: &[1.0, 2e-280, 3e-290, 1e-300, 4e-310],
            at: 7e5,
            side: Side::After,
            want: &[
                9.999999980166667e-15,
                6.666666642333333e-20,
                6.666666631222223e-25,
                8.888888826814815e-30,
                1.4814814686666667e-34,
                2.962962932395062e-39,
            ],
        },
    ]
}

// `(X(u), v^2, X(u) v^2)` at `v = 1/2`, and the same with `u` and `v`
// exchanged. In the last line `X` is far below 1, and the derivatives of
// `X v^2` cancel from terms of size 1, so only those of `X` are checked.
#[test]
fn weights_and_spans_out_of_the_range_of_an_f64_give_right_partials() {
    for (n, line) in lines().iter().enumerate() {
        for exchanged in [false, true] {
            let (count, squares) = (line.xs.len(), [0.0, 0.0, 1.0]);
            let (mut points, mut weights) = (Vec::new(), Vec::new());
            for k in 0..3 * count {
                let (i, j) = if exchanged {
                    (k % count, k / count)
                } else {
                    (k / 3, k % 3)
                };
                let (x, y) = (line.xs[i], squares[j]);
                points.push(Point3::new(x, y, x * y));
                weights.push(line.weights[i]);
            }
            let (across, half) = (piece(2, (0.0, 1.0)), Side::After);
            let top = line.want.len();
            let d = if exchanged {
                let s = NurbsSurface::new(across, line.knots.clone(), points, weights).unwrap();
                s.derivatives_from(0.5, line.at, top, half, line.side)
            } else {
                let s = NurbsSurface::new(line.knots.clone(), across, points, weights).unwrap();
                s.derivatives_from(line.at, 0.5, top, line.side, half)
            }
            .unwrap();
            for (i, j) in orders(top).filter(|&(i, _)| i > 0) {
                let got = if exchanged {
                    get(&d, j, i)
                } else {
                    get(&d, i, j)
                };
                let x = line.want[i - 1];
                let near = |got: f64, want: f64| {
                    let off = (got / want - 1.0).abs();
                    assert!(
                        off < 1e-11,
                        "{n}, {exchanged}: ({i}, {j}) {got:e}, not {want:e}"
                    );
                };
                if j == 0 {
                    near(got.x, x);
                } else {
                    assert!(
                        got.x.abs() <= 1e-11 * x.abs(),
                        "{n}: ({i}, {j}) {:e}",
                        got.x
                    );
                }
                if n < 2 && j <= 2 {
                    near(got.z, x * [0.25, 1.0, 2.0][j]);
                }
            }
        }
    }
}

// The second partial in `u` holds the ratio of the first row's weight to the
// last one's, 1e400, which no `f64` can.
#[test]
fn a_partial_past_the_range_is_an_overflow() {
    let x = [0.0, 1.0, 3.0];
    let points = (0..6).map(|k| Point3::new(x[k / 2], (k % 2) as f64, 0.0));
    let weights = [1e300, 1.5e-100, 1e-100].map(|w| [w, w]).concat();
    let (u, v) = (piece(2, (0.0, 1.0)), piece(1, (0.0, 1.0)));
    let s = NurbsSurface::new(u, v, points.collect(), weights).unwrap();
    let d = s.derivatives(1.0, 0.5, 1).unwrap();
    assert!((get(&d, 1, 0) - Vector3::new(6.0, 0.0, 0.0)).length() <= 1e-12);
    assert!((get(&d, 0, 1) - Vector3::new(0.0, 1.0, 0.0)).length() <= 1e-12);
    assert!(s.normal(1.0, 0.5).is_ok());
    assert_eq!(s.derivatives(1.0, 0.5, 2), Err(GeometryError::Overflow));
}

#[test]
fn the_highest_degrees_and_order_work_with_a_tiny_weight() {
    let s = saddle(25, 25);
    let mut weights = s.weights().to_vec();
    // It acts on the first span of each parameter.
    weights[5 * s.v_knots().control_point_count() + 5] = 1e-300;
    let (u, v) = (s.u_knots().clone(), s.v_knots().clone());
    let s = NurbsSurface::new(u, v, s.control_points().to_vec(), weights).unwrap();
    assert!(s.derivatives(0.3, 0.6, MAX_DERIVATIVE_ORDER).is_ok());
}

// The weights are divided by their largest, so a power of two leaves every
// digit alone.
#[test]
fn a_common_factor_on_the_weights_changes_no_partial() {
    let plain = net(1.0, 1.0);
    for e in [-900, -300, 300, 900] {
        let s = net_with_weights(scaled_weights(e));
        for k in 0..13 * 13 {
            let (u, v) = (grid((0.0, 1.5), k / 13, 12), grid((0.0, 2.0), k % 13, 12));
            let (a, b) = (s.derivatives(u, v, 3), plain.derivatives(u, v, 3));
            let (a, b) = (a.unwrap(), b.unwrap());
            for (i, j) in orders(3) {
                assert_eq!(a.get(i, j), b.get(i, j), "2^{e}: ({i}, {j}) at ({u}, {v})");
            }
        }
    }
}

// Even weights, but the two sides are further apart than an `f64` reaches, so
// their difference overflows before it is divided by the span.
#[test]
fn a_difference_past_the_range_does_not_overflow_on_the_way() {
    let points = [
        (-f64::MAX, 0.0),
        (-f64::MAX, 1.0),
        (f64::MAX, 0.0),
        (f64::MAX, 1.0),
    ]
    .map(|(x, y)| Point3::new(x, y, 0.0));
    let one = || piece(1, (0.0, 1e3));
    let s = NurbsSurface::new(one(), one(), points.to_vec(), vec![1.0; 4]).unwrap();
    let d = s.derivatives(500.0, 500.0, 1).unwrap();
    let (su, sv) = (get(&d, 1, 0), get(&d, 0, 1));
    let want = 2.0 * (f64::MAX / 1e3);
    assert!((su.x - want).abs() <= 1e-15 * want, "{su:?}");
    assert_eq!((su.y, su.z), (0.0, 0.0));
    assert!(
        (sv - Vector3::new(0.0, 1e-3, 0.0)).length() <= 1e-18,
        "{sv:?}"
    );
}

// As for a curve: `S_u` at the start is `2 (P1 - P0) / end`, and a last row of
// weight 1e-200 sends the work to wide numbers.
#[test]
fn a_partial_at_the_top_of_the_range_is_right_and_past_it_an_overflow() {
    for last_weight in [1.0, 1e-200] {
        let slope = |x: f64, end: f64| {
            let points = [0.0, x / 2.0, 0.0]
                .into_iter()
                .flat_map(|x| [Point3::new(x, 0.0, 0.0), Point3::new(x, 1.0, 0.0)]);
            let weights = vec![1.0, 1.0, 1.0, 1.0, last_weight, last_weight];
            let (u, v) = (piece(2, (0.0, end)), piece(1, (0.0, 1.0)));
            let s = NurbsSurface::new(u, v, points.collect(), weights).unwrap();
            s.derivatives(0.0, 0.5, 1).map(|d| get(&d, 1, 0).x)
        };
        let max = f64::MAX;
        assert_eq!(slope(max.next_down(), 1.0), Ok(max.next_down()));
        assert_eq!(slope(max, 1.0), Ok(max));
        let over = slope(max, 1.0_f64.next_down());
        assert_eq!(over, Err(GeometryError::Overflow));
    }
}
