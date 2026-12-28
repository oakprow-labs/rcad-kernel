//! Construction, and points against closed forms, exact values, the curves
//! along the sides, and sums of logarithms.

use super::fixtures::*;
use geometry::{ParameterRange, Point3};
use rcad_nurbs::{KnotVector, NurbsCurve, NurbsError, NurbsSurface};

/// The error of `net`'s knots with these points and weights.
fn refused(points: &[Point3], weights: &[f64]) -> NurbsError {
    let (u, v, ..) = net_parts(1.0, 1.0);
    NurbsSurface::new(u, v, points.to_vec(), weights.to_vec()).unwrap_err()
}

#[test]
fn the_parts_read_back_unchanged() {
    let (u, v, points, weights) = net_parts(1.0, 1.0);
    let s = net(1.0, 1.0);
    assert_eq!((s.u_degree(), s.v_degree()), (3, 2));
    assert_eq!((s.u_knots(), s.v_knots()), (&u, &v));
    assert_eq!(s.control_points(), points);
    assert_eq!(s.weights(), weights);
    assert_eq!(s.u_domain(), ParameterRange::new(0.0, 1.5).unwrap());
    assert_eq!(s.v_domain(), ParameterRange::new(0.0, 2.0).unwrap());
    // Only the product of the two counts is checked.
    assert!(NurbsSurface::new(v, u, points, weights).is_ok());
}

#[test]
fn a_wrong_number_of_points_or_weights_is_an_error() {
    let (_, _, points, weights) = net_parts(1.0, 1.0);
    let more_points = [&points[..], &points[..1]].concat();
    for (points, found) in [(&points[..23], 23), (&more_points, 25), (&[], 0)] {
        let expected = 24;
        assert_eq!(
            refused(points, &weights),
            NurbsError::ControlPointCountMismatch { expected, found }
        );
    }
    let more_weights = [&weights[..], &weights[..1]].concat();
    for (weights, found) in [(&weights[..23], 23), (&more_weights, 25), (&[], 0)] {
        let expected = 24;
        assert_eq!(
            refused(&points, weights),
            NurbsError::WeightCountMismatch { expected, found }
        );
    }
}

#[test]
fn a_bad_coordinate_or_weight_is_an_error_at_its_index() {
    let (_, _, points, weights) = net_parts(1.0, 1.0);
    // (2, 1) is the first of the two bad ones.
    let index = 2 * 4 + 1;
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for at in [
            Point3::new(bad, 0.0, 0.0),
            Point3::new(0.0, bad, 0.0),
            Point3::new(0.0, 0.0, bad),
        ] {
            let mut points = points.clone();
            points[index] = at;
            points[index + 3] = at;
            assert_eq!(
                refused(&points, &weights),
                NurbsError::NonFinitePoint { index }
            );
        }
    }
    for bad in [0.0, -0.0, -1.0, -SUB, f64::NAN, f64::INFINITY] {
        let mut weights = weights.clone();
        weights[index] = bad;
        weights[index + 3] = -2.0;
        match refused(&points, &weights) {
            NurbsError::InvalidWeight { index: i, weight } => {
                assert_eq!((i, weight.to_bits()), (index, bad.to_bits()));
            }
            other => panic!("{bad}: {other:?}"),
        }
    }
    for good in [SUB, f64::MAX] {
        let mut weights = weights.clone();
        weights[index] = good;
        assert_eq!(net_with_weights(weights).weights()[index], good);
    }
}

#[test]
fn the_checks_run_in_the_stated_order() {
    let (_, _, points, weights) = net_parts(1.0, 1.0);
    let mut bad_point = points.clone();
    bad_point[7] = Point3::new(0.0, f64::NAN, 0.0);
    let mut bad_weight = weights.clone();
    bad_weight[3] = 0.0;
    let expected = 24;
    assert_eq!(
        refused(&bad_point[..23], &bad_weight[..22]),
        NurbsError::ControlPointCountMismatch {
            expected,
            found: 23
        }
    );
    assert_eq!(
        refused(&bad_point, &bad_weight[..22]),
        NurbsError::WeightCountMismatch {
            expected,
            found: 22
        }
    );
    assert_eq!(
        refused(&bad_point, &bad_weight),
        NurbsError::NonFinitePoint { index: 7 }
    );
}

// A surface of degree 1 by 1 passes through every control point, at the knots.
#[test]
fn v_runs_fastest_in_the_net() {
    let points: Vec<Point3> = (0..15)
        .map(|k| Point3::new(f64::from(k), f64::from(k * k), -f64::from(k)))
        .collect();
    let s = NurbsSurface::new(
        knots(1, &[0.0, 0.0, 1.0, 2.0, 2.0]),
        knots(1, &[0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]),
        points.clone(),
        (0..15).map(|k| 1.0 + 0.3 * f64::from(k % 4)).collect(),
    )
    .unwrap();
    for i in 0..3 {
        for j in 0..5 {
            assert_eq!(
                s.point_at(i as f64, j as f64).unwrap(),
                points[i * 5 + j],
                "({i}, {j})"
            );
        }
    }
}

#[test]
fn corners_are_the_corner_control_points() {
    let uneven = |k: i32| [SUB, f64::MAX, 1.0, 1e-300, 1e200, 3.0 * SUB, 1e-151][k as usize % 7];
    for weights in [
        net_parts(1.0, 1.0).3,
        (0..24).map(uneven).collect(),
        vec![f64::MAX; 24],
        vec![SUB; 24],
    ] {
        let s = net_with_weights(weights);
        let p = s.control_points();
        for ((u, v), want) in [
            ((0.0, 0.0), p[0]),
            ((0.0, 2.0), p[3]),
            ((1.5, 0.0), p[20]),
            ((1.5, 2.0), p[23]),
        ] {
            assert_eq!(s.point_at(u, v).unwrap(), want);
        }
    }
}

#[test]
fn each_side_is_the_curve_of_its_control_points() {
    let s = net(1.0, 1.0);
    let side = |knots: &KnotVector, indices: Vec<usize>| {
        let points = indices.iter().map(|&k| s.control_points()[k]).collect();
        let weights = indices.iter().map(|&k| s.weights()[k]).collect();
        NurbsCurve::new(knots.clone(), points, weights).unwrap()
    };
    let along_u = |j: usize| side(s.u_knots(), (0..6).map(|i| i * 4 + j).collect());
    let along_v = |i: usize| side(s.v_knots(), (0..4).map(|j| i * 4 + j).collect());
    for k in 0..=96 {
        let (u, v) = (grid((0.0, 1.5), k, 96), grid((0.0, 2.0), k, 96));
        assert_eq!(s.point_at(u, 0.0), along_u(0).point_at(u), "v = 0, {u}");
        assert_eq!(s.point_at(u, 2.0), along_u(3).point_at(u), "v = 2, {u}");
        assert_eq!(s.point_at(0.0, v), along_v(0).point_at(v), "u = 0, {v}");
        assert_eq!(s.point_at(1.5, v), along_v(5).point_at(v), "u = 1.5, {v}");
    }
}

// From rational arithmetic on the same inputs: the basis functions from their
// recurrence, the sums over the net, and one division, all without rounding.
#[test]
fn points_match_exact_values() {
    let s = net(1.0, 1.0);
    for ((u, v), want) in [
        (
            (0.3125, 1.125),
            [2.7773984938571727, 6.438053340394179, 2.884969900309594],
        ),
        ((0.75, 0.5), [5.420833333333333, 4.55, 1.7333333333333334]),
        ((1.5, 0.0), [10.125, 0.0, 2.5]),
    ] {
        let p = s.point_at(u, v).unwrap();
        for (got, want) in [p.x, p.y, p.z].into_iter().zip(want) {
            assert!((got - want).abs() <= 1e-14, "({u}, {v}): {got}, not {want}");
        }
    }
}

#[test]
fn a_product_of_two_arcs_is_on_the_sphere() {
    for case in sphere_cases() {
        let s = case.surface();
        for ((u, v), (t, w)) in case.samples() {
            let Complex(x, y) = arc_point(case.phi.0, t);
            let Complex(c, z) = arc_point(case.phi.1, w);
            let want = Point3::new(case.r * c * x, case.r * c * y, case.r * z);
            let off = apart(s.point_at(u, v).unwrap(), want);
            assert!(off <= 4e-15 * case.r, "{case:?} at ({u}, {v}): {off:e}");
        }
    }
}

#[test]
fn greville_points_give_the_parameters_at_any_degrees() {
    for (p, q) in SADDLE_DEGREES {
        let s = saddle(p, q);
        for (u, v) in saddle_samples() {
            let off = apart(s.point_at(u, v).unwrap(), Point3::new(u, v, u * v));
            assert!(off <= 1e-14, "degrees {p}, {q} at ({u}, {v}): {off:e}");
        }
    }
}

#[test]
fn a_parameter_outside_its_own_domain_is_an_error() {
    let s = net(1.0, 1.0);
    let (du, dv) = (s.u_domain(), s.v_domain());
    let outside = |d: ParameterRange| {
        [
            d.start().next_down(),
            d.end().next_up(),
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ]
    };
    let check = |u: f64, v: f64, bad: f64, of: ParameterRange| match s.point_at(u, v) {
        // Bits, so that NaN equals itself.
        Err(NurbsError::ParameterOutOfDomain { parameter, domain }) => {
            assert_eq!((parameter.to_bits(), domain), (bad.to_bits(), of));
        }
        other => panic!("({u}, {v}): {other:?}"),
    };
    for u in outside(du) {
        check(u, 1.0, u, du);
        for v in outside(dv) {
            check(1.0, v, v, dv);
            // Both bad: `u` is checked first.
            check(u, v, u, du);
        }
    }
    for u in [0.0, 1.5] {
        assert!(s.point_at(u, 1.0).is_ok());
    }
    for v in [0.0, 2.0] {
        assert!(s.point_at(1.0, v).is_ok());
    }
    // Inside the other's domain only.
    check(1.75, 1.75, 1.75, du);
    assert!(s.point_at(1.25, 1.75).is_ok());
}

// Control point (0, 3) acts for `u` in [0, 0.75] and `v` in [0.5, 2].
#[test]
fn a_control_point_acts_only_on_its_own_spans() {
    let (u_knots, v_knots, mut points, weights) = net_parts(1.0, 1.0);
    points[3] = Point3::new(50.0, -60.0, 70.0);
    let (s, moved) = (
        net(1.0, 1.0),
        NurbsSurface::new(u_knots, v_knots, points, weights).unwrap(),
    );
    for (u, v) in [(1.0, 0.25), (0.25, 0.25), (1.0, 1.0)] {
        assert_eq!(s.point_at(u, v), moved.point_at(u, v), "({u}, {v})");
    }
    assert_ne!(s.point_at(0.25, 1.0), moved.point_at(0.25, 1.0));
}

/// `log2` of each Bernstein polynomial of degree `p` at `0 < t < 1`.
fn log_bernstein(p: usize, t: f64) -> Vec<f64> {
    let mut binom = 1.0_f64;
    (0..=p)
        .map(|i| {
            let log = binom.log2() + i as f64 * t.log2() + (p - i) as f64 * (1.0 - t).log2();
            binom = binom * (p - i) as f64 / (i + 1) as f64;
            log
        })
        .collect()
}

// The oracle adds logarithms, subtracts the largest sum, and only then turns
// them back into numbers, so nothing in it can underflow. Its error is about
// 2000 ulps of 1, from logarithms as large as 2000.
#[test]
fn weights_over_the_whole_range_are_weighed_correctly() {
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut unit = move || {
        // xorshift64*; the top 53 bits as a number in [0, 1).
        state ^= state >> 12;
        state ^= state << 25;
        state ^= state >> 27;
        (state.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 11) as f64 / 9_007_199_254_740_992.0
    };
    let mut tried = 0;
    for case in 0..20_000 {
        let (p, q) = (1 + case % 4, 1 + case / 4 % 4);
        let count = (p + 1) * (q + 1);
        let points: Vec<Point3> = (0..count)
            .map(|_| {
                let x = 2.0 * unit() - 1.0;
                Point3::new(x, -x, 2.0 * unit() - 1.0)
            })
            .collect();
        let weights: Vec<f64> = (0..count)
            .map(|_| (2097.0 * unit() - 1074.0).exp2().clamp(SUB, f64::MAX))
            .collect();
        let mut parameter = |kind: usize| match kind {
            0 => unit(),
            1 => (-1074.0 * unit()).exp2(),
            _ => 1.0 - (-53.0 * unit()).exp2(),
        };
        let (u, v) = (parameter(case / 16 % 3), parameter(case / 48 % 3));
        if !(u > 0.0 && u < 1.0 && v > 0.0 && v < 1.0) {
            continue;
        }
        tried += 1;
        let (bu, bv) = (log_bernstein(p, u), log_bernstein(q, v));
        let logs: Vec<f64> = (0..count)
            .map(|k| bu[k / (q + 1)] + bv[k % (q + 1)] + weights[k].log2())
            .collect();
        let top = logs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let (mut sum, mut x, mut z) = (0.0, 0.0, 0.0);
        for (log, c) in logs.iter().zip(&points) {
            let share = (log - top).exp2();
            sum += share;
            x += share * c.x;
            z += share * c.z;
        }
        let want = Point3::new(x / sum, -x / sum, z / sum);
        let s =
            NurbsSurface::new(piece(p, (0.0, 1.0)), piece(q, (0.0, 1.0)), points, weights).unwrap();
        let off = apart(s.point_at(u, v).unwrap(), want);
        assert!(off <= 1e-11, "({u:e}, {v:e}), off by {off:e}: {s:?}");
    }
    assert!(tried > 19_000, "{tried}");
}

fn net_samples() -> impl Iterator<Item = (f64, f64)> {
    (0..=24).flat_map(|i| (0..=24).map(move |j| (grid((0.0, 1.5), i, 24), grid((0.0, 2.0), j, 24))))
}

// The smallest weight of the net is 0.5, so at 2^-499 it is 2^-500, the
// smallest that is handled in `f64`, where a power of two changes no digit.
#[test]
fn a_common_factor_on_the_weights_changes_nothing() {
    let plain = net(1.0, 1.0);
    for e in [-499, -300, 300, 1020] {
        let s = net_with_weights(scaled_weights(e));
        for (u, v) in net_samples() {
            assert_eq!(s.point_at(u, v), plain.point_at(u, v), "2^{e}, ({u}, {v})");
        }
    }
    for e in [-501, -520, -900] {
        let s = net_with_weights(scaled_weights(e));
        for (u, v) in net_samples() {
            let off = apart(s.point_at(u, v).unwrap(), plain.point_at(u, v).unwrap());
            assert!(off <= 1e-13, "2^{e}, ({u}, {v}): {off:e}");
        }
    }
    // One weight on either side of the switch.
    let limit = (-500.0_f64).exp2();
    let want = plain.point_at(1.25, 0.25).unwrap();
    for w in [limit.next_down(), limit, limit.next_up()] {
        let mut weights = scaled_weights(-499);
        assert_eq!(weights[5 * 4], limit);
        weights[5 * 4] = w;
        let off = apart(
            net_with_weights(weights).point_at(1.25, 0.25).unwrap(),
            want,
        );
        assert!(off <= 1e-13, "{w:e}: {off:e}");
    }
}

// Eight times each weight of the net is a whole number, so these are exact.
#[test]
fn subnormal_weights_keep_their_ratios() {
    let plain = net(1.0, 1.0);
    let s = net_with_weights(plain.weights().iter().map(|w| 8.0 * w * SUB).collect());
    for (u, v) in net_samples() {
        let off = apart(s.point_at(u, v).unwrap(), plain.point_at(u, v).unwrap());
        assert!(off <= 1e-13, "({u}, {v}): {off:e}");
    }
}

// At a single knot of a quadratic, only two rows have a basis value other
// than 0.
#[test]
fn a_huge_weight_with_no_influence_changes_nothing() {
    let surface = |weights: Vec<f64>| {
        let points = (0..12)
            .map(|k| f64::from(k * k % 11) / 11.0)
            .map(|x| Point3::new(x, 1.0 - x * x, x * x * x))
            .collect();
        NurbsSurface::new(
            knots(2, &[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]),
            piece(2, (0.0, 1.0)),
            points,
            weights,
        )
        .unwrap()
    };
    // Small weights in the ratio of these, down to a few of the smallest
    // subnormal, where an `f64` has no digits left for a blend.
    let ratio = |k: u32| f64::from(1 + k * k % 5);
    let plain = surface((0..12).map(ratio).collect());
    for small in [1e-300, SUB] {
        let mut weights: Vec<f64> = (0..12).map(|k| small * ratio(k)).collect();
        weights[9..].fill(f64::MAX);
        let uneven = surface(weights);
        for j in 0..=20 {
            let v = grid((0.0, 1.0), j, 20);
            let off = apart(
                uneven.point_at(0.5, v).unwrap(),
                plain.point_at(0.5, v).unwrap(),
            );
            assert!(off <= 1e-13, "{small:e} at {v}: {off:e}");
        }
    }
}

// At the last corner parameters, the first rows and columns are still among
// the ones the span uses, but have a basis value of 0. Every row has to be
// looked at to see that some weights need a wider type.
#[test]
fn a_huge_first_row_or_column_changes_nothing_at_the_far_side() {
    let surface = |weights: [f64; 9]| {
        let points = (0..9)
            .map(|k| f64::from(k * k % 11) / 11.0)
            .map(|x| Point3::new(x, 1.0 - x * x, x * x * x))
            .collect();
        let one = || piece(2, (0.0, 1.0));
        NurbsSurface::new(one(), one(), points, weights.to_vec()).unwrap()
    };
    let ratios: [f64; 9] = std::array::from_fn(|k| (1 + k * k % 5) as f64);
    let plain = surface(ratios);
    for small in [1e-300, SUB] {
        let huge_where = |huge: fn(usize) -> bool| {
            surface(std::array::from_fn(|k| {
                if huge(k) { f64::MAX } else { small * ratios[k] }
            }))
        };
        let (row, column) = (huge_where(|k| k < 3), huge_where(|k| k % 3 == 0));
        for i in 0..=20 {
            let t = grid((0.0, 1.0), i, 20);
            for (uneven, (u, v)) in [(&row, (1.0, t)), (&column, (t, 1.0))] {
                let got = uneven.point_at(u, v).unwrap();
                let off = apart(got, plain.point_at(u, v).unwrap());
                assert!(off <= 1e-13, "{small:e} at ({u}, {v}): {off:e}");
            }
        }
    }
}
