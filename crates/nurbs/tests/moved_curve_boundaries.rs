//! Boundary tests for `Curve::moved` on `NurbsCurve` (G1, part 2): a control
//! point at the overflow edge, breaks at repeated knots, the ends of the
//! domain, the derivative orders at and past `MAX_DERIVATIVE_ORDER`, and the
//! precision bounds at the top of the stated range and just over it.
//!
//! A NURBS moves by moving its control points and keeping its knots and
//! weights, so the moved curve has the same degree, knots, weights, domain and
//! breaks to the bit.
//!
//! Overflow constants, derived in exact arithmetic (Python `fractions`):
//! `MAX / 2 + MAX / 2 = MAX` exactly; `next_up(MAX / 2) + MAX / 2` is
//! `MAX + 2^970 = 2^1024 - 2^970`, halfway between `MAX` and `2^1024`, and
//! ties go to the even mantissa, which is `2^1024 = inf`. `2^970` is half an
//! ulp of `MAX`.
//!
//! The error is always the unit variant `GeometryError::Overflow`: it names no
//! control point, so which index overflows first cannot be seen, and tests do
//! not depend on it. (`NurbsError` never arises: the moved points are finite
//! when the move succeeds, and the move builds no new knot vector.)
//! `InvalidDirection` from the rebuild of a moved frame is unreachable for a
//! valid `Frame`, so it is not tested.
//!
//! The precision bounds use the spec's `T_k`: with `T_0 = |t.origin| +
//! max|P_i|`, `D_k = prod_{j<k} 2 (p - j) / delta` for the smallest non-zero
//! knot span `delta`, `T_k = D_k T_0` for equal weights, and
//! `T_k = rho (D_k T_0 + sum_{j=1..k} C(k, j) D_j T_{k-j})` otherwise, `rho`
//! the largest weight over the smallest. Every bound comparison is `<=`.

use geometry::{
    Curve, Frame, GeometryError, MAX_DERIVATIVE_ORDER, Point3, RigidTransform, Side, Vector3,
};
use numeric::Tolerance;
use rcad_nurbs::{KnotVector, NurbsCurve};
use std::sync::Arc;

const EPS: f64 = f64::EPSILON;
const MAX: f64 = f64::MAX;

type Moved = Arc<dyn Curve + Send + Sync>;

/// `2^970`, half an ulp of `f64::MAX`.
fn half_ulp_of_max() -> f64 {
    f64::from_bits((1023u64 + 970) << 52)
}

fn frame(origin: [f64; 3], z: [f64; 3], x_hint: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(origin[0], origin[1], origin[2]),
        Vector3::new(z[0], z[1], z[2]),
        Vector3::new(x_hint[0], x_hint[1], x_hint[2]),
        Tolerance::default(),
    )
    .unwrap()
}

fn translation(t: [f64; 3]) -> RigidTransform {
    RigidTransform::new(frame(t, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]))
}

/// `X = (0, 1, 0)`, `Y = (-1, 0, 0)`, `Z = (0, 0, 1)`, all exact.
fn quarter_turn(t: [f64; 3]) -> RigidTransform {
    RigidTransform::new(frame(t, [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]))
}

fn tilted(t: [f64; 3]) -> RigidTransform {
    RigidTransform::new(frame(t, [1.0, 2.0, 3.0], [-3.0, 1.0, 0.5]))
}

fn at(axis: usize, value: f64) -> [f64; 3] {
    let mut c = [0.0; 3];
    c[axis] = value;
    c
}

fn p(c: [f64; 3]) -> Point3 {
    Point3::new(c[0], c[1], c[2])
}

fn coords(p: Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

fn length(c: [f64; 3]) -> f64 {
    Vector3::new(c[0], c[1], c[2]).length()
}

fn distance(a: Point3, b: Point3) -> f64 {
    (a - b).length()
}

fn up(x: f64) -> f64 {
    x.next_up()
}

fn down(x: f64) -> f64 {
    x.next_down()
}

fn knots(degree: usize, k: &[f64]) -> KnotVector {
    KnotVector::new(degree, k.to_vec()).unwrap()
}

/// A cubic Bezier segment on `[0, 1]` with the four given control points.
fn bezier(points: [[f64; 3]; 4], weights: [f64; 4]) -> NurbsCurve {
    NurbsCurve::new(
        knots(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]),
        points.map(p).to_vec(),
        weights.to_vec(),
    )
    .unwrap()
}

/// Four points at the origin, but for `points[index]`, at `value` on `axis`.
fn bezier_with_one_at(index: usize, axis: usize, value: f64) -> NurbsCurve {
    let mut points = [[0.0; 3]; 4];
    points[index] = at(axis, value);
    bezier(points, [1.0; 4])
}

fn moved(curve: &dyn Curve, t: &RigidTransform) -> Moved {
    curve
        .moved(t)
        .unwrap_or_else(|e| panic!("moved failed with {e:?}"))
}

fn overflows(curve: &dyn Curve, t: &RigidTransform) {
    assert_eq!(curve.moved(t).err(), Some(GeometryError::Overflow));
}

fn as_nurbs(c: &Moved) -> &NurbsCurve {
    c.as_any()
        .downcast_ref::<NurbsCurve>()
        .expect("a NurbsCurve")
}

// ---- a control point at the overflow edge ----

#[test]
fn a_control_point_at_max_half_moves_to_exactly_max_at_every_index_and_axis() {
    for index in 0..4 {
        for axis in 0..3 {
            for sign in [1.0, -1.0] {
                let half = sign * (MAX / 2.0);
                let original = bezier_with_one_at(index, axis, half);
                let m = moved(&original, &translation(at(axis, half)));
                let n = as_nurbs(&m);
                // The point at `index` reaches MAX; the others, at the
                // origin, reach MAX / 2 (the translation alone).
                for (i, q) in n.control_points().iter().enumerate() {
                    let expected = if i == index { sign * MAX } else { half };
                    assert_eq!(coords(*q), at(axis, expected), "index {index} point {i}");
                }
                assert_eq!(n.weights(), original.weights());
                assert_eq!(n.knots().as_slice(), original.knots().as_slice());
                assert_eq!(n.degree(), original.degree());
            }
        }
    }
}

#[test]
fn a_control_point_one_ulp_past_max_half_overflows_at_every_index() {
    for index in 0..4 {
        for axis in 0..3 {
            for sign in [1.0, -1.0] {
                let half = sign * (MAX / 2.0);
                let over = sign * (MAX / 2.0).next_up();
                // The point past the edge, the move at it.
                let original = bezier_with_one_at(index, axis, over);
                overflows(&original, &translation(at(axis, half)));
                // The point at the edge, the move one ulp past it.
                let original = bezier_with_one_at(index, axis, half);
                overflows(&original, &translation(at(axis, over)));
            }
        }
    }
}

#[test]
fn which_control_point_overflows_first_is_not_reported() {
    // Points 1 and 3 both overflow, then only 3, then only 1, then all four:
    // the same unit error each time.
    let half = MAX / 2.0;
    let over = (MAX / 2.0).next_up();
    let t = translation([half, 0.0, 0.0]);
    for past in [
        [false, true, false, true],
        [false, false, false, true],
        [false, true, false, false],
        [true; 4],
    ] {
        let mut points = [[0.0; 3]; 4];
        for (i, &is_past) in past.iter().enumerate() {
            points[i][0] = if is_past { over } else { half };
        }
        let original = bezier(points, [1.0; 4]);
        assert_eq!(original.moved(&t).err(), Some(GeometryError::Overflow));
    }
}

#[test]
fn a_control_point_tie_at_half_an_ulp_of_max_overflows_and_one_ulp_below_does_not() {
    let tie = half_ulp_of_max();
    let original = bezier_with_one_at(2, 1, MAX);
    overflows(&original, &translation([0.0, tie, 0.0]));
    let m = moved(&original, &translation([0.0, down(tie), 0.0]));
    // Index 2 stays at MAX; the others, at 0, reach `down(tie)`.
    let points = as_nurbs(&m).control_points();
    assert_eq!(points[2].y, MAX);
    assert_eq!(points[0].y, down(tie));
}

#[test]
fn a_control_point_overflow_through_a_rotation() {
    // Quarter turn: (x, 0, 0) goes to (0, x, 0). The point at x = MAX/2 plus
    // the move's y = MAX/2 gives (0, MAX, 0); one ulp more in either overflows.
    let half = MAX / 2.0;
    let over = (MAX / 2.0).next_up();
    let original = bezier_with_one_at(1, 0, half);
    let m = moved(&original, &quarter_turn([0.0, half, 0.0]));
    assert_eq!(coords(as_nurbs(&m).control_points()[1]), [0.0, MAX, 0.0]);
    overflows(&original, &quarter_turn([0.0, over, 0.0]));
    overflows(
        &bezier_with_one_at(1, 0, over),
        &quarter_turn([0.0, half, 0.0]),
    );
}

#[test]
fn a_rational_curve_keeps_its_weights_to_the_bit_at_the_edge() {
    let half = MAX / 2.0;
    let weights = [1.0, 2.5, 0.125, 1e-3];
    let original = bezier([[half, 0.0, 0.0], [0.0; 3], [0.0; 3], [0.0; 3]], weights);
    let m = moved(&original, &translation([half, 0.0, 0.0]));
    let n = as_nurbs(&m);
    assert_eq!(n.weights(), &weights);
    assert_eq!(coords(n.control_points()[0]), [MAX, 0.0, 0.0]);
}

// ---- breaks at repeated knots ----

/// Degree 3 with interior knots of multiplicity 3 (at 1) and 1 (at 2), on
/// `[0, 3]`: 8 control points, weights not all equal. At `u = 1` the curve
/// is only `C^0`.
fn repeated_knot_curve() -> NurbsCurve {
    let k = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0];
    let points = [
        [0.0, 0.0, 0.0],
        [1.0, 2.0, 0.0],
        [2.0, 2.0, 1.0],
        [3.0, 0.0, 1.0],
        [4.0, -2.0, 0.0],
        [5.0, -2.0, 2.0],
        [6.0, 0.0, 2.0],
        [7.0, 1.0, 0.0],
    ];
    let weights = [1.0, 2.0, 0.5, 1.0, 1.5, 1.0, 0.75, 1.0];
    NurbsCurve::new(knots(3, &k), points.map(p).to_vec(), weights.to_vec()).unwrap()
}

#[test]
fn breaks_at_repeated_knots_are_unchanged() {
    let original = repeated_knot_curve();
    assert_eq!(original.breaks(), vec![1.0, 2.0]);
    for t in [
        RigidTransform::IDENTITY,
        translation([1e3, -2e3, 5e2]),
        quarter_turn([1.0, 2.0, 3.0]),
        tilted([1e6, 0.0, 0.0]),
    ] {
        let m = moved(&original, &t);
        // `==` on the lists: the same values, to the bit, in the same order.
        assert_eq!(m.breaks(), original.breaks());
        assert_eq!(m.breaks(), vec![1.0, 2.0]);
        let n = as_nurbs(&m);
        assert_eq!(n.knots().as_slice(), original.knots().as_slice());
        assert_eq!(n.weights(), original.weights());
        assert_eq!(m.domain(), original.domain());
    }
}

#[test]
fn a_break_stays_a_kink_and_a_simple_knot_stays_smooth() {
    // One-sided derivatives differ at the triple knot (u = 1) before and
    // after the move; at the simple knot (u = 2) both sides exist and agree
    // to within rounding.
    let original = repeated_knot_curve();
    let m = moved(&original, &tilted([1e3, 0.0, 0.0]));
    for c in [&original as &dyn Curve, &*m] {
        let before = c.derivatives_from(1.0, 1, Side::Before).unwrap();
        let after = c.derivatives_from(1.0, 1, Side::After).unwrap();
        assert_ne!(before.get(1), after.get(1));
        assert!(distance(before.point(), after.point()) <= 1e-9);
        let before = c.derivatives_from(2.0, 1, Side::Before).unwrap();
        let after = c.derivatives_from(2.0, 1, Side::After).unwrap();
        let (b, a) = (before.get(1).unwrap(), after.get(1).unwrap());
        assert!((b - a).length() <= 1e-9 * (1.0 + a.length()));
    }
}

// ---- domain ends ----

/// Curves with non-zero domain starts, polynomial and rational.
fn curves() -> Vec<(&'static str, NurbsCurve)> {
    let shifted = NurbsCurve::new(
        knots(3, &[-1.0, -1.0, -1.0, -1.0, 0.5, 2.0, 2.0, 2.0, 2.0]),
        [
            [0.0, 0.0, 0.0],
            [1.0, 3.0, 0.0],
            [2.0, -1.0, 2.0],
            [3.0, 2.0, 1.0],
            [4.0, 0.0, 0.0],
        ]
        .map(p)
        .to_vec(),
        vec![1.0, 2.0, 1.0, 0.5, 1.0],
    )
    .unwrap();
    vec![
        (
            "bezier",
            bezier(
                [[0.0; 3], [1.0, 2.0, 0.0], [2.0, 2.0, 1.0], [3.0, 0.0, 1.0]],
                [1.0; 4],
            ),
        ),
        ("repeated knots", repeated_knot_curve()),
        ("shifted domain", shifted),
    ]
}

fn transforms() -> Vec<(&'static str, RigidTransform)> {
    vec![
        ("identity", RigidTransform::IDENTITY),
        ("translation", translation([1e3, -2e3, 5e2])),
        ("quarter turn", quarter_turn([0.0; 3])),
        ("tilted", tilted([10.0, 20.0, 30.0])),
        ("tilted far", tilted([1e6, 0.0, 0.0])),
    ]
}

#[test]
fn evaluate_at_the_start_and_end_of_the_domain_succeeds() {
    for (name, c) in curves() {
        for (tname, t) in transforms() {
            let m = moved(&c, &t);
            let d = c.domain();
            assert_eq!(m.domain(), d, "{name} / {tname}");
            for u in [d.start(), d.end()] {
                assert!(c.evaluate(u).is_ok());
                assert!(m.evaluate(u).is_ok(), "{name} / {tname} at {u}");
            }
        }
    }
}

#[test]
fn evaluate_one_step_outside_the_domain_fails_as_the_original_does() {
    for (name, c) in curves() {
        for (tname, t) in transforms() {
            let m = moved(&c, &t);
            let d = c.domain();
            for u in [down(d.start()), up(d.end())] {
                let expected = GeometryError::ParameterOutOfDomain {
                    parameter: u,
                    domain: d,
                };
                assert_eq!(c.evaluate(u).err(), Some(expected));
                assert_eq!(m.evaluate(u).err(), Some(expected), "{name} / {tname}");
            }
        }
    }
}

#[test]
fn one_sided_derivatives_at_the_ends_fail_or_succeed_as_the_original_does() {
    // `Before` at the start and `After` at the end leave the domain.
    for (name, c) in curves() {
        let m = moved(&c, &tilted([1.0, 2.0, 3.0]));
        let d = c.domain();
        for (u, side) in [
            (d.start(), Side::Before),
            (d.end(), Side::After),
            (d.start(), Side::After),
            (d.end(), Side::Before),
        ] {
            let original = c.derivatives_from(u, 2, side);
            let got = m.derivatives_from(u, 2, side);
            assert_eq!(original.is_ok(), got.is_ok(), "{name} {side:?} at {u}");
            if let (Err(a), Err(b)) = (&original, &got) {
                assert_eq!(a, b);
                assert_eq!(*a, GeometryError::SideOutOfDomain { parameter: u, side });
            }
        }
        // And one step outside, either side.
        for u in [down(d.start()), up(d.end())] {
            for side in [Side::Before, Side::After] {
                assert_eq!(
                    m.derivatives_from(u, 1, side).err(),
                    c.derivatives_from(u, 1, side).err(),
                    "{name}"
                );
            }
        }
    }
}

#[test]
fn derivatives_at_order_0_2_and_max_answer_as_the_original_does() {
    for (name, c) in curves() {
        for (tname, t) in transforms() {
            let m = moved(&c, &t);
            let d = c.domain();
            let mid = d.start() + d.length() / 2.0;
            for u in [d.start(), mid, d.end()] {
                for order in [0, 2, MAX_DERIVATIVE_ORDER] {
                    let original = c.derivatives(u, order);
                    let got = m.derivatives(u, order);
                    assert_eq!(
                        original.is_ok(),
                        got.is_ok(),
                        "{name}/{tname} order {order} at {u}: {:?} vs {:?}",
                        original.as_ref().err(),
                        got.as_ref().err()
                    );
                    match (original, got) {
                        (Ok(_), Ok(got)) => {
                            for k in 1..=order {
                                assert!(got.get(k).is_some());
                            }
                            assert!(got.get(order + 1).is_none());
                        }
                        (Err(a), Err(b)) => assert_eq!(a, b),
                        _ => unreachable!(),
                    }
                }
            }
        }
    }
}

#[test]
fn derivatives_one_past_the_maximum_order_fail_as_the_original_does() {
    let past = MAX_DERIVATIVE_ORDER + 1;
    let expected = GeometryError::UnsupportedDerivativeOrder {
        requested: past,
        max: MAX_DERIVATIVE_ORDER,
    };
    for (name, c) in curves() {
        for (tname, t) in transforms() {
            let m = moved(&c, &t);
            let d = c.domain();
            for u in [d.start(), d.end()] {
                assert_eq!(c.derivatives(u, past).err(), Some(expected));
                assert_eq!(
                    m.derivatives(u, past).err(),
                    Some(expected),
                    "{name}/{tname}"
                );
            }
        }
    }
}

// ---- precision at the top of the stated range, and just over it ----

fn max_point_magnitude(c: &NurbsCurve) -> f64 {
    c.control_points()
        .iter()
        .map(|q| length(coords(*q)))
        .fold(0.0, f64::max)
}

/// The smallest non-zero knot span.
fn smallest_span(c: &NurbsCurve) -> f64 {
    c.knots()
        .as_slice()
        .windows(2)
        .map(|w| w[1] - w[0])
        .filter(|&s| s > 0.0)
        .fold(f64::INFINITY, f64::min)
}

/// `D_k = prod_{j<k} 2 (p - j) / delta`.
fn d_k(degree: usize, delta: f64, k: usize) -> f64 {
    (0..k)
        .map(|j| 2.0 * degree.saturating_sub(j) as f64 / delta)
        .product()
}

/// `T_k` of the spec for `k <= 2`, with weight ratio `rho` (1 for equal
/// weights).
fn t_k(degree: usize, delta: f64, rho: f64, t0: f64, k: usize) -> f64 {
    let d = |j| d_k(degree, delta, j);
    if rho == 1.0 {
        // Equal weights: `T_k = D_k T_0`.
        return d(k) * t0;
    }
    match k {
        0 => t0,
        1 => rho * (d(1) * t0 + d(1) * t0),
        2 => rho * (d(2) * t0 + 2.0 * d(1) * t_k(degree, delta, rho, t0, 1) + d(2) * t0),
        _ => unreachable!(),
    }
}

fn check_curve_precision(c: &NurbsCurve, t: &RigidTransform, claim_1e7: bool) {
    let m = moved(c, t);
    let d = c.domain();
    let mid = d.start() + d.length() / 2.0;
    let t0 = length(coords(t.frame().origin())) + max_point_magnitude(c);
    let (w_max, w_min) = c
        .weights()
        .iter()
        .fold((0.0f64, f64::INFINITY), |(hi, lo), &w| {
            (hi.max(w), lo.min(w))
        });
    let rho = w_max / w_min;
    let delta = smallest_span(c);
    for u in [d.start(), mid, d.end()] {
        let expected = t.apply_point(c.evaluate(u).unwrap()).unwrap();
        let err = distance(m.evaluate(u).unwrap(), expected);
        let bound = 32.0 * EPS * t0;
        assert!(err <= bound, "u={u}: {err:e} > {bound:e}");
        if claim_1e7 {
            assert!(err <= 1e-7, "u={u}: {err:e} > 1e-7");
        }
        for k in 1..=2 {
            let original = c.derivatives(u, k).unwrap().get(k).unwrap();
            let expected = t.apply_vector(original).unwrap();
            let got = m.derivatives(u, k).unwrap().get(k).unwrap();
            let err = (got - expected).length();
            let bound = 32.0 * EPS * t_k(c.degree(), delta, rho, t0, k);
            assert!(err <= bound, "order {k} at u={u}: {err:e} > {bound:e}");
        }
    }
}

/// A cubic Bezier with points up to 1e3 from the origin, polynomial or
/// rational, at `place`.
fn scaled_bezier(place: [f64; 3], rational: bool) -> NurbsCurve {
    let at_place = |q: [f64; 3]| [place[0] + q[0], place[1] + q[1], place[2] + q[2]];
    bezier(
        [
            at_place([0.0, 0.0, 0.0]),
            at_place([300.0, 900.0, -200.0]),
            at_place([-400.0, 500.0, 1000.0]),
            at_place([800.0, -300.0, 100.0]),
        ],
        if rational {
            [1.0, 3.0, 0.5, 2.0]
        } else {
            [1.0; 4]
        },
    )
}

#[test]
fn moved_nurbs_curves_meet_the_precision_bound_at_the_top_of_the_range() {
    for place in [[0.0; 3], [1e6, 0.0, 0.0]] {
        for move_by in [[1e6, 0.0, 0.0], [-1e6, 0.0, 0.0], [0.0, 1e6, 0.0]] {
            for rational in [false, true] {
                let c = scaled_bezier(place, rational);
                check_curve_precision(&c, &tilted(move_by), true);
            }
        }
    }
}

#[test]
fn moved_nurbs_curves_meet_the_ulp_bound_just_over_the_top_of_the_range() {
    // 1e6 + one ulp, and 2e6: past the stated range, still within the bound.
    for by in [1e6f64.next_up(), 2e6] {
        for place in [[0.0; 3], [1e6, 0.0, 0.0]] {
            for move_by in [[by, 0.0, 0.0], [-by, 0.0, 0.0]] {
                for rational in [false, true] {
                    let c = scaled_bezier(place, rational);
                    check_curve_precision(&c, &tilted(move_by), false);
                }
            }
        }
    }
}

#[test]
fn a_curve_far_out_moved_back_to_the_origin_is_exact_for_integer_data() {
    // Integer control points and translation: no rounding anywhere, `==`.
    let far = [1e6, 0.0, 0.0];
    let original = bezier(
        [
            [far[0], 0.0, 0.0],
            [far[0] + 1.0, 2.0, 0.0],
            [far[0] + 2.0, 2.0, 1.0],
            [far[0] + 3.0, 0.0, 1.0],
        ],
        [1.0; 4],
    );
    let m = moved(&original, &translation([-1e6, 0.0, 0.0]));
    let points: Vec<[f64; 3]> = as_nurbs(&m)
        .control_points()
        .iter()
        .map(|q| coords(*q))
        .collect();
    assert_eq!(
        points,
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [2.0, 2.0, 1.0],
            [3.0, 0.0, 1.0]
        ]
    );
}
