//! Boundary cases of `derivative_bounds`: the orders at and just above the
//! degree, a weight one ulp away from the others, weights and knots at the ends
//! of their range, and coordinates near the largest `f64`.
//!
//! The case at a threshold, the one just under and the one just over are made
//! with `f64::next_down` and `f64::next_up`. Expected values are worked by hand
//! in whole numbers: the control points of the derivatives of a Bezier curve of
//! degree `p` are `Q[k][i] = (p - k + 1) (Q[k-1][i+1] - Q[k-1][i])`, and for a
//! polynomial curve entry `k` is the longest `Q[k][i]`.

use geometry::{Curve, Point2, Point3, Side};
use rcad_nurbs::{KnotVector, MAX_DEGREE, NurbsCurve, NurbsCurve2, NurbsError};

/// The relative slack for rounding.
const SLACK: f64 = 1e-12;

/// The smallest positive `f64`.
const SUB: f64 = 5e-324;

/// The degrees tried against the orders 1 to 4: under, at and over the
/// highest order.
const DEGREES: std::ops::RangeInclusive<usize> = 1..=5;

fn bezier_knots(degree: usize) -> KnotVector {
    let mut knots = vec![0.0; degree + 1];
    knots.extend(vec![1.0; degree + 1]);
    KnotVector::new(degree, knots).unwrap()
}

fn points(p: &[[f64; 3]]) -> Vec<Point3> {
    p.iter().map(|&[x, y, z]| Point3::new(x, y, z)).collect()
}

/// One Bezier span of the given degree.
fn bezier(degree: usize, weights: &[f64]) -> NurbsCurve {
    let polygon: &[[f64; 3]] = match degree {
        1 => &[[0.0, 0.0, 0.0], [3.0, 4.0, 12.0]],
        2 => &[[0.0, 0.0, 0.0], [1.0, 2.0, 0.0], [2.0, 0.0, 1.0]],
        _ => &[
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [3.0, -1.0, 2.0],
            [4.0, 1.0, 1.0],
            [6.0, 0.0, -1.0],
            [7.0, 3.0, 0.0],
        ][..=degree],
    };
    NurbsCurve::new(bezier_knots(degree), points(polygon), weights.to_vec()).unwrap()
}

/// The bounds of the line from `(from, 0, 0)` to `(to, 0, 0)`.
fn line_along_x(from: f64, to: f64) -> Result<[f64; 5], NurbsError> {
    let ends = points(&[[from, 0.0, 0.0], [to, 0.0, 0.0]]);
    NurbsCurve::new(bezier_knots(1), ends, vec![1.0; 2])
        .unwrap()
        .derivative_bounds()
}

fn assert_finite_or_overflow(bounds: Result<[f64; 5], NurbsError>, what: &str) {
    match bounds {
        Ok(bounds) => assert!(
            bounds.iter().all(|b| b.is_finite() && *b >= 0.0),
            "{what}: {bounds:?}"
        ),
        Err(error) => assert_eq!(error, NurbsError::Overflow, "{what}"),
    }
}

// ---- orders against the degree ----

/// Threshold: order `k` against the degree `p`, for equal weights. The bound
/// is positive for `k <= p` and exactly 0 for `k > p`. Equal weights other than
/// 1, down to the smallest there is, give the same bits: over their largest,
/// each is exactly 1.
#[test]
fn equal_weights_make_the_orders_above_the_degree_exactly_zero() {
    for degree in DEGREES {
        let with = |w: f64| {
            bezier(degree, &vec![w; degree + 1])
                .derivative_bounds()
                .unwrap()
        };
        let bounds = with(1.0);
        for (k, &bound) in bounds.iter().enumerate().skip(1) {
            if k <= degree {
                assert!(bound > 0.0, "degree {degree}, order {k}: {bound}");
            } else {
                assert_eq!(bound, 0.0, "degree {degree}, order {k}");
            }
        }
        for w in [2.5, 1e-3, 1e6, SUB, f64::MAX] {
            assert_eq!(with(w), bounds, "degree {degree}, weight {w:e}");
        }
    }
}

/// With one weight different, the quotient rule brings in the lower orders.
#[test]
fn one_different_weight_makes_every_order_positive() {
    for degree in DEGREES {
        for at in 0..=degree {
            for other in [2.0, 0.5, 1.0_f64.next_up(), 1.0_f64.next_down()] {
                let mut weights = vec![1.0; degree + 1];
                weights[at] = other;
                let bounds = bezier(degree, &weights).derivative_bounds().unwrap();
                assert!(
                    bounds.iter().all(|&b| b > 0.0),
                    "degree {degree}, weight {at} = {other}: {bounds:?}"
                );
            }
        }
    }
}

/// The bounds do not jump where the curve stops being polynomial.
#[test]
fn a_weight_one_ulp_away_changes_the_bounds_by_rounding_only() {
    for degree in DEGREES {
        let equal = bezier(degree, &vec![1.0; degree + 1])
            .derivative_bounds()
            .unwrap();
        for at in 0..=degree {
            for other in [1.0_f64.next_up(), 1.0_f64.next_down()] {
                let mut weights = vec![1.0; degree + 1];
                weights[at] = other;
                let near = bezier(degree, &weights).derivative_bounds().unwrap();
                for k in 0..5 {
                    assert!(
                        (near[k] - equal[k]).abs() <= SLACK * (1.0 + equal[k]),
                        "degree {degree}, weight {at} = {other}, order {k}: {} and {}",
                        near[k],
                        equal[k]
                    );
                }
            }
        }
    }
}

/// The squared length of the longest control point of each derivative, by
/// hand and checked with Python `fractions`:
///
/// - degree 1: `(3,4,12)`, squared 169;
/// - degree 2: `2 (1,2,0)` and `2 (1,-2,1)`, squared 20 and 24; then
///   `2 (0,-4,1)`, squared 68;
/// - degree 3: squared 45, 153, 54; 1080, 1260; 4644;
/// - degree 4: squared 80, 272, 96, 144; 4320, 5040, 1584; 74304, 41472;
///   224064;
/// - degree 5: squared 125, 425, 150, 225, 275; 12000, 14000, 4400, 10400;
///   464400, 259200, 248400; 5601600, 3528000. Its fifth derivative is not
///   bounded.
#[test]
fn a_polynomial_bezier_has_its_longest_derivative_control_points() {
    let squared: [[f64; 4]; 5] = [
        [169.0, 0.0, 0.0, 0.0],
        [24.0, 68.0, 0.0, 0.0],
        [153.0, 1260.0, 4644.0, 0.0],
        [272.0, 5040.0, 74304.0, 224064.0],
        [425.0, 14000.0, 464400.0, 5601600.0],
    ];
    for degree in DEGREES {
        let bounds = bezier(degree, &vec![1.0; degree + 1])
            .derivative_bounds()
            .unwrap();
        for k in 1..=4 {
            let expected = squared[degree - 1][k - 1].sqrt();
            assert!(
                (bounds[k] - expected).abs() <= SLACK * expected,
                "degree {degree}, order {k}: {} and {expected}",
                bounds[k]
            );
        }
    }
}

/// At the highest degree, the curve `(t, 0, 0)`: its control points are even,
/// and its derivatives above the first are 0. The control points are rounded,
/// so the bounds are 0 to rounding only.
#[test]
fn the_highest_degree_is_bounded() {
    let p = MAX_DEGREE;
    let even: Vec<[f64; 3]> = (0..=p).map(|i| [i as f64 / p as f64, 0.0, 0.0]).collect();
    let line = NurbsCurve::new(bezier_knots(p), points(&even), vec![1.0; p + 1]).unwrap();
    let bounds = line.derivative_bounds().unwrap();
    assert!((bounds[1] - 1.0).abs() <= SLACK, "{bounds:?}");
    // 25 * 24 * 23 * 22 = 303600 times 2^4 roundings of 1.1e-16 is 5.4e-10.
    assert!(bounds[2..].iter().all(|&b| b < 1e-9), "{bounds:?}");
}

// ---- a break ----

/// The break is at 1. The bound holds at it from each side, and one ulp to
/// either side of it.
#[test]
fn the_bounds_hold_at_a_break_and_one_ulp_from_it() {
    for weights in [[1.0; 5], [1.0, 2.0, 0.7, 1.5, 1.0]] {
        let c = NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap(),
            points(&[
                [0.0, 0.0, 0.0],
                [1.0, 2.0, 0.0],
                [2.0, -1.0, 1.0],
                [3.0, 1.0, 2.0],
                [4.0, 0.0, 0.0],
            ]),
            weights.to_vec(),
        )
        .unwrap();
        let bounds = c.derivative_bounds().unwrap();
        for d in [
            c.derivatives_from(1.0, 4, Side::Before).unwrap(),
            c.derivatives_from(1.0, 4, Side::After).unwrap(),
            c.derivatives(1.0_f64.next_down(), 4).unwrap(),
            c.derivatives(1.0_f64.next_up(), 4).unwrap(),
        ] {
            for (k, &bound) in bounds.iter().enumerate().skip(1) {
                let length = d.get(k).unwrap().length();
                assert!(length <= bound * (1.0 + SLACK), "order {k}: {length}");
            }
        }
    }
}

// ---- weights ----

/// A uniform scale of the weights leaves a rational curve alone, at any size
/// of the weights.
#[test]
fn scaling_all_weights_leaves_every_entry_alone() {
    let weights = [1.0, 2.0, 0.5, 3.0, 1.0];
    let expected = bezier(4, &weights).derivative_bounds().unwrap();
    for by in [1e-300, 1e-100, 3.0, 1e100, 1e307] {
        let bounds = bezier(4, &weights.map(|w| w * by))
            .derivative_bounds()
            .unwrap();
        for k in 0..5 {
            assert!(
                (bounds[k] - expected[k]).abs() <= SLACK * expected[k],
                "by {by:e}, order {k}: {} and {}",
                bounds[k],
                expected[k]
            );
        }
    }
}

/// A line of length 13 with weights 1 and `w <= 1` is `13 w t / (1 - (1 - w) t)`
/// along itself. Its derivative of order `k` is longest at `t = 1`, where it is
/// `13 k! (1 - w)^(k-1) / w^k`, and the bound is exactly that.
#[test]
fn a_rational_line_has_its_largest_derivatives() {
    for w in [0.75, 0.5, 1e-3, 1e-20, 1e-76] {
        for weights in [[1.0, w], [w, 1.0]] {
            let bounds = bezier(1, &weights).derivative_bounds().unwrap();
            let mut expected = 13.0 / w;
            for (k, bound) in bounds.iter().enumerate().skip(1) {
                assert!(
                    (bound - expected).abs() <= SLACK * expected,
                    "{weights:?}, order {k}: {bound:e} and {expected:e}"
                );
                expected *= (k + 1) as f64 * (1.0 - w) / w;
            }
        }
    }
}

/// The fourth derivative of that line is 3.1e306 long at `w = 1e-76` and
/// 3.1e310 at 1e-77, which no `f64` holds. So it goes on, never NaN, to weights
/// whose ratio is subnormal and then 0.
#[test]
fn weights_too_far_apart_are_an_overflow() {
    for weights in [
        [1.0, 1e-77],
        [1e-77, 1.0],
        [1.0, 1e-200],
        [1.0, f64::MIN_POSITIVE],
        [1.0, SUB],
        [f64::MAX, SUB],
        [SUB, f64::MAX],
    ] {
        assert_eq!(
            bezier(1, &weights).derivative_bounds(),
            Err(NurbsError::Overflow),
            "{weights:?}"
        );
    }
}

/// A curve that stays at one point has no derivative, whatever its weights:
/// over the largest, the last two pairs have a weight that is subnormal and
/// one that is 0.
#[test]
fn a_curve_at_one_point_has_zero_derivatives() {
    for weights in [[1.0, 1.0], [1.0, 3.0], [1.0, SUB], [f64::MAX, SUB]] {
        let c = NurbsCurve::new(
            bezier_knots(1),
            points(&[[0.0, 0.0, -7.0]; 2]),
            weights.to_vec(),
        )
        .unwrap();
        assert_eq!(c.derivative_bounds(), Ok([7.0, 0.0, 0.0, 0.0, 0.0]));
        let c = NurbsCurve2::new(
            bezier_knots(1),
            vec![Point2::new(0.0, -5.0); 2],
            weights.to_vec(),
        )
        .unwrap();
        assert_eq!(c.derivative_bounds(), Ok([5.0, 0.0, 0.0, 0.0, 0.0]));
    }
}

/// Threshold: the size of the curve against 0, where the derivatives vanish.
/// Just over it, from the smallest `f64` there is, they do not, and neither do
/// they for a line of one ulp away from the origin.
#[test]
fn a_curve_of_any_size_above_zero_has_a_derivative() {
    for x in [SUB, f64::MIN_POSITIVE, 1e-300, 1e-12, 1e-9] {
        assert_eq!(line_along_x(0.0, x), Ok([x, x, 0.0, 0.0, 0.0]), "{x:e}");
    }
    let next = 1.0_f64.next_up();
    assert_eq!(
        line_along_x(1.0, next),
        Ok([next, f64::EPSILON, 0.0, 0.0, 0.0])
    );
}

// ---- knots ----

/// Two knots one ulp apart: the derivative over that span is huge but has a
/// bound, and where the two control points are one there is none of it.
#[test]
fn knots_one_ulp_apart_are_not_a_fault() {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0_f64.next_up(), 2.0, 2.0]).unwrap();
    let polyline = |third: [f64; 3]| {
        NurbsCurve::new(
            knots.clone(),
            points(&[[0.0; 3], [1.0, 0.0, 0.0], third, [2.0, 1.0, 0.0]]),
            vec![1.0; 4],
        )
        .unwrap()
        .derivative_bounds()
        .unwrap()
    };
    // 1 mm over 2^-52.
    assert_eq!(polyline([1.0, 1.0, 0.0])[1], 4_503_599_627_370_496.0);
    // From (1,0,0) to (2,1,0) over nearly 1.
    let bound = polyline([1.0, 0.0, 0.0])[1];
    assert!((bound - 2.0_f64.sqrt()).abs() <= SLACK, "{bound}");
}

/// Two knots a subnormal step apart: a step of 1 mm over it has no `f64`
/// bound, and no step at all is not 0 over 0.
#[test]
fn a_subnormal_span_overflows_only_if_the_curve_moves_over_it() {
    let knots = KnotVector::new(1, vec![-1.0, -1.0, 0.0, SUB, 1.0, 1.0]).unwrap();
    let polyline = |third: [f64; 3]| {
        NurbsCurve::new(
            knots.clone(),
            points(&[[0.0; 3], [1.0, 0.0, 0.0], third, [2.0, 0.0, 0.0]]),
            vec![1.0; 4],
        )
        .unwrap()
        .derivative_bounds()
    };
    assert_eq!(polyline([1.0, 1.0, 0.0]), Err(NurbsError::Overflow));
    assert_eq!(polyline([1.0, 0.0, 0.0]), Ok([2.0, 1.0, 0.0, 0.0, 0.0]));
}

// ---- large coordinates ----

/// Threshold: the derivative of the line from `(-x, 0, 0)` to `(x, 0, 0)` is
/// `2x` long, an `f64` for `x <= MAX / 2`. Just over that no `f64` is a bound.
#[test]
fn the_bound_of_a_line_at_the_largest_f64() {
    let half = f64::MAX / 2.0;
    for x in [half.next_down(), half] {
        assert_eq!(line_along_x(-x, x), Ok([x, 2.0 * x, 0.0, 0.0, 0.0]));
    }
    let x = half.next_up();
    assert_eq!(line_along_x(-x, x), Err(NurbsError::Overflow));
}

/// Threshold: two ends whose sum is `f64::MAX`. Over that the sum is no `f64`,
/// but the middle between the ends and all the bounds still are.
#[test]
fn a_line_on_one_side_near_the_largest_f64_has_bounds() {
    let half = f64::MAX / 2.0;
    for sign in [1.0, -1.0] {
        for x in [half.next_down(), half, half.next_up(), f64::MAX] {
            assert_eq!(
                line_along_x(sign * x, sign * x),
                Ok([x, 0.0, 0.0, 0.0, 0.0])
            );
        }
        let from = f64::MAX / 1.2;
        let length = f64::MAX - from;
        let bounds = line_along_x(sign * from, sign * f64::MAX).unwrap();
        assert_eq!(bounds[0], f64::MAX);
        assert!((bounds[1] - length).abs() <= SLACK * length, "{bounds:?}");
        assert_eq!(bounds[2..], [0.0; 3]);
    }
}

/// Entry 0 is a bound too. A point at `(x, x, 0)` is `sqrt(2) x` from the
/// origin, which no `f64` holds for `x = MAX`, though the curve stays there and
/// has no derivative. At half that it does.
#[test]
fn a_curve_too_far_from_the_origin_is_an_overflow() {
    let at = |x: f64| {
        NurbsCurve::new(bezier_knots(1), points(&[[x, x, 0.0]; 2]), vec![1.0; 2])
            .unwrap()
            .derivative_bounds()
    };
    assert_eq!(at(f64::MAX), Err(NurbsError::Overflow));
    let bounds = at(f64::MAX / 2.0).unwrap();
    assert!(bounds[0].is_finite() && bounds[0] > f64::MAX / 2.0);
    assert_eq!(bounds[1..], [0.0; 4]);
}

/// Coordinates of `f64::MAX / 4` and of `f64::MAX`, of both signs: the answer
/// is finite or `Overflow`, never NaN and never a panic.
#[test]
fn coordinates_near_the_largest_f64() {
    let quarter = f64::MAX / 4.0;
    for degree in DEGREES {
        for size in [quarter.next_down(), quarter, quarter.next_up(), f64::MAX] {
            let zigzag: Vec<[f64; 3]> = (0..=degree)
                .map(|i| {
                    let x = if i % 2 == 0 { size } else { -size };
                    [x, -x, if i == 1 { size } else { 0.0 }]
                })
                .collect();
            for rational in [false, true] {
                let weight = |i: usize| if rational { 1.0 + i as f64 } else { 1.0 };
                let c = NurbsCurve::new(
                    bezier_knots(degree),
                    points(&zigzag),
                    (0..=degree).map(weight).collect(),
                )
                .unwrap();
                assert_finite_or_overflow(
                    c.derivative_bounds(),
                    &format!("degree {degree}, size {size:e}, rational {rational}"),
                );
            }
        }
    }
}
