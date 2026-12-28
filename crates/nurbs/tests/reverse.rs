//! Reversing a curve on its own domain: `C_rev(t) = C(a + b - t)`.
//!
//! The oracles are control points and knots worked out by hand, the original
//! curve at mirrored parameters, and the curve reversed twice. Which knots
//! collide is decided by rounding to an `f64`, worked out by hand.

use geometry::{Curve, Curve2, Point2, Point3, Vector3};
use rcad_nurbs::{KnotVector, NurbsCurve, NurbsCurve2, NurbsError};

const POINT: f64 = 1e-12;

fn curve(degree: usize, knots: &[f64], p: &[[f64; 3]], weights: &[f64]) -> NurbsCurve {
    let knots = KnotVector::new(degree, knots.to_vec()).unwrap();
    let points = p.iter().map(|&[x, y, z]| Point3::new(x, y, z)).collect();
    NurbsCurve::new(knots, points, weights.to_vec()).unwrap()
}

/// A degree-1 curve over `[0, 1]` with one interior knot, on three points.
fn with_interior_knot(knot: f64) -> NurbsCurve {
    curve(
        1,
        &[0.0, 0.0, knot, 1.0, 1.0],
        &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
        &[1.0; 3],
    )
}

fn distance(a: Point3, b: Point3) -> f64 {
    (a - b).length()
}

#[test]
fn a_line_of_two_pieces_is_reversed_as_worked_out_by_hand() {
    // Over [0, 3], so a + b - t = 3 - t. On [0, 1] the curve goes (0,0,0) to
    // (2,0,0); on [1, 3] from there to (2,4,0), at (0, 2, 0) a unit.
    let c = curve(
        1,
        &[0.0, 0.0, 1.0, 3.0, 3.0],
        &[[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 4.0, 0.0]],
        &[1.0, 1.0, 1.0],
    );
    let r = c.reversed().unwrap();
    assert_eq!(r.knots().as_slice(), &[0.0, 0.0, 2.0, 3.0, 3.0]);
    assert_eq!(
        r.control_points(),
        &[
            Point3::new(2.0, 4.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(0.0, 0.0, 0.0)
        ]
    );
    assert_eq!(r.weights(), &[1.0, 1.0, 1.0]);
    // r(0.5) = c(2.5) = (2,0,0) + (1.5 / 2) (0,4,0); r(2.5) = c(0.5).
    assert_eq!(r.point_at(0.5).unwrap(), Point3::new(2.0, 3.0, 0.0));
    assert_eq!(r.point_at(2.5).unwrap(), Point3::new(1.0, 0.0, 0.0));
    // The ends are the other ends, exactly.
    assert_eq!(r.point_at(0.0).unwrap(), Point3::new(2.0, 4.0, 0.0));
    assert_eq!(r.point_at(3.0).unwrap(), Point3::new(0.0, 0.0, 0.0));
    // The direction of travel turns round: c'(2.5) = (0,2,0).
    let d = r.derivatives(0.5, 1).unwrap().get(1).unwrap();
    assert_eq!(d, Vector3::new(0.0, -2.0, 0.0));
}

#[test]
fn a_quadratic_gets_its_knots_points_and_weights_worked_out_by_hand() {
    // Over [0, 4], a + b = 4: the interior 1 and 1.5 go to 3 and 2.5.
    let c = curve(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.5, 4.0, 4.0, 4.0],
        &[
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [3.0, 3.0, 1.0],
            [4.0, 1.0, 2.0],
            [6.0, 0.0, 0.0],
        ],
        &[1.0, 2.0, 0.5, 1.5, 1.0],
    );
    let r = c.reversed().unwrap();
    assert_eq!(
        r.knots().as_slice(),
        &[0.0, 0.0, 0.0, 2.5, 3.0, 4.0, 4.0, 4.0]
    );
    let mut want = c.control_points().to_vec();
    want.reverse();
    assert_eq!(r.control_points(), want.as_slice());
    assert_eq!(r.weights(), &[1.0, 1.5, 0.5, 2.0, 1.0]);
    assert_eq!(r.domain(), c.domain());
}

#[test]
fn the_end_knots_are_copied_and_the_others_rounded() {
    // 0.1 + 0.7 is 0.7999999999999999 in f64, so a knot k goes to that minus
    // k, rounded: 0.3 to 0.49999999999999994 and 0.5 to 0.29999999999999993.
    let c = curve(
        2,
        &[0.1, 0.1, 0.1, 0.3, 0.5, 0.7, 0.7, 0.7],
        &[
            [0.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [2.0, 0.0, 0.0],
            [3.0, 1.0, 0.0],
            [4.0, 0.0, 0.0],
        ],
        &[1.0, 2.0, 3.0, 4.0, 5.0],
    );
    let r = c.reversed().unwrap();
    assert_eq!(
        r.knots().as_slice(),
        &[
            0.1,
            0.1,
            0.1,
            0.29999999999999993,
            0.49999999999999994,
            0.7,
            0.7,
            0.7
        ]
    );
    assert_eq!(r.domain(), c.domain());
}

#[test]
fn multiplicities_are_kept() {
    // Interior knot 1 twice and 2 once, over [0, 3]: they go to 2 and 1 twice.
    let c = curve(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 3.0, 3.0, 3.0],
        &[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [2.0, 1.0, 0.0],
            [3.0, 0.0, 0.0],
            [4.0, 1.0, 0.0],
            [5.0, 0.0, 0.0],
        ],
        &[1.0; 6],
    );
    let r = c.reversed().unwrap();
    assert_eq!(
        r.knots().as_slice(),
        &[0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0]
    );
}

struct Random(u64);

impl Random {
    fn unit(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Over `[-2, 3]` with interior knots -1.25, 0.5 (twice, if the degree is
/// above 1) and 1.75. Each is a multiple of 2^-2, so the mirror image
/// `1 - k` is exact.
fn random_curve(random: &mut Random, degree: usize) -> NurbsCurve {
    let mut knots = vec![-2.0; degree + 1];
    knots.push(-1.25);
    knots.push(0.5);
    if degree > 1 {
        knots.push(0.5);
    }
    knots.push(1.75);
    knots.extend(vec![3.0; degree + 1]);
    let n = knots.len() - degree - 1;
    let mut value = || (random.unit() - 0.5) * 8.0;
    let points = (0..n)
        .map(|_| Point3::new(value(), value(), value()))
        .collect();
    let weights = (0..n).map(|_| 0.2 + 4.8 * random.unit()).collect();
    NurbsCurve::new(KnotVector::new(degree, knots).unwrap(), points, weights).unwrap()
}

#[test]
fn the_reversed_curve_is_the_original_at_mirrored_parameters() {
    let mut random = Random(0x2545_f491_4f6c_dd1d);
    for degree in [1, 2, 3, 5, rcad_nurbs::MAX_DEGREE] {
        let c = random_curve(&mut random, degree);
        let r = c.reversed().unwrap();
        let (a, b) = (c.domain().start(), c.domain().end());
        assert_eq!(r.domain(), c.domain());
        for i in 0..=40 {
            let t = a + (b - a) * f64::from(i) / 40.0;
            let got = r.point_at(t).unwrap();
            let want = c.point_at(a + b - t).unwrap();
            assert!(distance(got, want) <= POINT, "degree {degree} at {t}");
        }
        // The ends are exactly the other ends, and the derivative turns round.
        assert_eq!(r.point_at(a).unwrap(), *c.control_points().last().unwrap());
        assert_eq!(r.point_at(b).unwrap(), c.control_points()[0]);
        let t = 0.125;
        let got = r.derivatives(t, 2).unwrap();
        let want = c.derivatives(a + b - t, 2).unwrap();
        let scale = 1.0 + want.get(2).unwrap().length();
        assert!((got.get(1).unwrap() + want.get(1).unwrap()).length() <= POINT * scale);
        assert!((got.get(2).unwrap() - want.get(2).unwrap()).length() <= POINT * scale);
    }
}

#[test]
fn reversing_twice_gives_the_original_when_the_knots_are_exact() {
    let mut random = Random(0x9e37_79b9_7f4a_7c15);
    for degree in [1, 2, 4, rcad_nurbs::MAX_DEGREE] {
        let c = random_curve(&mut random, degree);
        assert_eq!(c.reversed().unwrap().reversed().unwrap(), c);
    }
}

#[test]
fn reversing_twice_moves_a_knot_by_rounding_only() {
    let c = curve(
        2,
        &[0.1, 0.1, 0.1, 0.3, 0.5, 0.7, 0.7, 0.7],
        &[
            [0.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [2.0, 0.0, 0.0],
            [3.0, 1.0, 0.0],
            [4.0, 0.0, 0.0],
        ],
        &[1.0, 2.0, 3.0, 4.0, 5.0],
    );
    let twice = c.reversed().unwrap().reversed().unwrap();
    assert_eq!(twice.control_points(), c.control_points());
    assert_eq!(twice.weights(), c.weights());
    // Each of the two roundings is at most half an ulp of a value below 0.7.
    for (a, b) in twice.knots().as_slice().iter().zip(c.knots().as_slice()) {
        assert!((a - b).abs() <= f64::EPSILON * 0.7, "{a} against {b}");
    }
}

/// `[0, t, 1]`: the knot goes to `1 - t`, rounded, which is `1` when `t` is
/// no more than half the gap below 1, a tie going to the even 1.0.
#[test]
fn a_knot_whose_mirror_lands_on_the_end_is_refused_exactly_at_the_halfway_point() {
    let half = 2f64.powi(-54);
    let up = f64::from_bits(half.to_bits() + 1);
    // At the halfway point 1 - 2^-54: ties to even, which is 1.
    assert_eq!(
        with_interior_knot(half).reversed(),
        Err(NurbsError::KnotsCollide {
            first: 0.0,
            second: half
        })
    );
    // One ulp above: rounds to 1 - 2^-53, below 1.
    let r = with_interior_knot(up).reversed().unwrap();
    assert_eq!(
        r.knots().as_slice(),
        &[0.0, 0.0, 1.0 - 2f64.powi(-53), 1.0, 1.0]
    );
    // And well above, which is exact.
    let r = with_interior_knot(2f64.powi(-53)).reversed().unwrap();
    assert_eq!(
        r.knots().as_slice(),
        &[0.0, 0.0, 1.0 - 2f64.powi(-53), 1.0, 1.0]
    );
}

/// Over `[0, 1]`, 0.3 and its two successors all go to 0.7 rounded, since
/// above 0.5 the doubles are twice as far apart as below. The third successor
/// is far enough.
#[test]
fn knots_one_and_two_ulps_apart_that_meet_after_reversal_are_an_error() {
    let t1 = 0.3_f64;
    let next = |x: f64| f64::from_bits(x.to_bits() + 1);
    let (t2, t3, t4) = (next(t1), next(next(t1)), next(next(next(t1))));
    let two_knots = |a: f64, b: f64| {
        curve(
            1,
            &[0.0, 0.0, a, b, 1.0, 1.0],
            &[
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [0.0, 1.0, 0.0],
            ],
            &[1.0; 4],
        )
    };
    for (second, name) in [(t2, "one ulp"), (t3, "two ulps")] {
        assert_eq!(
            two_knots(t1, second).reversed(),
            Err(NurbsError::KnotsCollide { first: t1, second }),
            "{name}"
        );
    }
    let r = two_knots(t1, t4).reversed().unwrap();
    let k = r.knots().as_slice();
    assert!(k[2] < k[3], "{k:?}");
    assert_eq!(k[3], 1.0 - t1);
    assert_eq!(k[2], 1.0 - t4);
    // Two ulps apart where the mirror is as fine: 0.4 and its successor.
    let t = 0.4;
    assert!(two_knots(t, next(t)).reversed().is_ok());
}

#[test]
fn a_collision_is_reported_for_the_first_pair_in_ascending_order() {
    // Two pairs collide: 0 with the knot at 2^-54, and 0.3 with its
    // successor. The lower pair is named.
    let t1 = 0.3_f64;
    let t2 = f64::from_bits(t1.to_bits() + 1);
    let c = curve(
        1,
        &[0.0, 0.0, 2f64.powi(-54), t1, t2, 1.0, 1.0],
        &[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ],
        &[1.0; 5],
    );
    assert_eq!(
        c.reversed(),
        Err(NurbsError::KnotsCollide {
            first: 0.0,
            second: 2f64.powi(-54)
        })
    );
}

#[test]
fn a_p_curve_is_reversed_the_same_way() {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 3.0, 3.0]).unwrap();
    let c = NurbsCurve2::new(
        knots,
        vec![
            Point2::new(0.0, 0.0),
            Point2::new(2.0, 0.0),
            Point2::new(2.0, 4.0),
        ],
        vec![1.0, 2.0, 4.0],
    )
    .unwrap();
    let r = c.reversed().unwrap();
    assert_eq!(r.knots().as_slice(), &[0.0, 0.0, 2.0, 3.0, 3.0]);
    assert_eq!(r.weights(), &[4.0, 2.0, 1.0]);
    assert_eq!(
        r.control_points(),
        &[
            Point2::new(2.0, 4.0),
            Point2::new(2.0, 0.0),
            Point2::new(0.0, 0.0)
        ]
    );
    // r(2.5) = c(0.5), on the first segment: weights 1 and 2 at (0.5, 0.5),
    // so (0.5 * (0,0) + 1.0 * (2,0)) / 1.5 = (4/3, 0).
    let got = r.evaluate(2.5).unwrap();
    assert!(
        (got.u - 4.0 / 3.0).abs() <= 1e-15 && got.v == 0.0,
        "{got:?}"
    );
    assert_eq!(r.reversed().unwrap(), c);
}

#[test]
fn a_p_curve_with_knots_that_collide_is_an_error() {
    let half = 2f64.powi(-54);
    let knots = KnotVector::new(1, vec![0.0, 0.0, half, 1.0, 1.0]).unwrap();
    let c = NurbsCurve2::new(
        knots,
        vec![
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 0.0),
            Point2::new(1.0, 1.0),
        ],
        vec![1.0; 3],
    )
    .unwrap();
    assert_eq!(
        c.reversed(),
        Err(NurbsError::KnotsCollide {
            first: 0.0,
            second: half
        })
    );
}

#[test]
fn the_error_says_which_knots() {
    let text = NurbsError::KnotsCollide {
        first: 0.5,
        second: 0.75,
    }
    .to_string();
    assert!(text.contains("0.5") && text.contains("0.75"), "{text}");
}

#[test]
fn the_upper_end_knot_is_copied_not_computed() {
    // Over [-2, -1.8], (a + b) - a rounds to -1.7999999999999998, not -1.8, so
    // only a copied end gives back the domain exactly.
    let c = curve(
        1,
        &[-2.0, -2.0, -1.8, -1.8],
        &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
        &[1.0, 1.0],
    );
    assert_ne!((-2.0_f64 + -1.8) - -2.0, -1.8);
    let r = c.reversed().unwrap();
    assert_eq!(r.knots().as_slice(), &[-2.0, -2.0, -1.8, -1.8]);
}

/// `a + b` is rounded in the binade of the larger end, which is coarser than
/// the knots near the smaller one. A knot one ulp inside `b` mirrors to one ulp
/// inside `a`, and mirroring that back lands on `b`: the first reversal works,
/// the second is refused. Reversing twice is not always possible.
#[test]
fn a_reversed_curve_can_refuse_to_reverse_again() {
    let (a, b): (f64, f64) = (-0.0014, -0.000924992443806253);
    let c = curve(
        1,
        &[a, a, b.next_down(), b, b],
        &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
        &[1.0; 3],
    );
    let once = c.reversed().unwrap();
    let inner = a.next_up();
    assert_eq!(once.knots().as_slice(), &[a, a, inner, b, b]);
    assert_eq!(
        once.reversed().unwrap_err(),
        NurbsError::KnotsCollide {
            first: a,
            second: inner
        }
    );
}
