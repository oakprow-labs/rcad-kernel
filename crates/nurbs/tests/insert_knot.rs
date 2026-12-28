//! Knot insertion: the curve keeps its shape and its derivatives, and only
//! its control points and knots change.
//!
//! Three kinds of oracle: control points worked out by hand, the original
//! curve at equal parameters, and, for a knot inserted up to the degree, the
//! point of the curve itself, which must become a control point.

use geometry::{Curve, Curve2, Point2, Point3, Side};
use rcad_nurbs::{KnotVector, MAX_DEGREE, NurbsCurve, NurbsCurve2, NurbsError};

const SUB: f64 = 5e-324;

struct Random(u64);

impl Random {
    fn unit(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }

    fn between(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.unit()
    }
}

fn curve(degree: usize, knots: &[f64], points: &[[f64; 3]], weights: &[f64]) -> NurbsCurve {
    NurbsCurve::new(
        KnotVector::new(degree, knots.to_vec()).unwrap(),
        points
            .iter()
            .map(|&[x, y, z]| Point3::new(x, y, z))
            .collect(),
        weights.to_vec(),
    )
    .unwrap()
}

/// Knots over `[-2, 3]` with a double knot at 0 from degree 2 up.
fn random_curve(random: &mut Random, degree: usize, size: f64) -> NurbsCurve {
    let mut knots = vec![-2.0; degree + 1];
    knots.push(-1.25);
    knots.extend(vec![0.0; degree.min(2)]);
    knots.push(1.5);
    knots.extend(vec![3.0; degree + 1]);
    let n = knots.len() - degree - 1;
    let points: Vec<_> = (0..n)
        .map(|_| [(); 3].map(|()| random.between(-size, size)))
        .collect();
    let weights: Vec<_> = (0..n).map(|_| random.between(0.2, 5.0)).collect();
    curve(degree, &knots, &points, &weights)
}

fn distance(a: Point3, b: Point3) -> f64 {
    (a.x - b.x).hypot(a.y - b.y).hypot(a.z - b.z)
}

#[test]
fn a_quadratic_gets_the_control_points_worked_out_by_hand() {
    let c = curve(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[[0.0, 0.0, 0.0], [4.0, 8.0, 0.0], [8.0, 0.0, 4.0]],
        &[1.0; 3],
    );
    let once = c.insert_knot(0.25, 1).unwrap();
    assert_eq!(
        once.knots().as_slice(),
        [0.0, 0.0, 0.0, 0.25, 1.0, 1.0, 1.0]
    );
    assert_eq!(
        once.control_points(),
        [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 2.0, 0.0),
            Point3::new(5.0, 6.0, 1.0),
            Point3::new(8.0, 0.0, 4.0),
        ]
    );
    assert_eq!(once.weights(), [1.0; 4]);
}

/// Weights 1, 3, 1 at 1/2: both new weights are 2, and the middle point's
/// share of each is 3/4.
#[test]
fn a_rational_quadratic_gets_the_weights_worked_out_by_hand() {
    let c = curve(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[[0.0, 0.0, 0.0], [4.0, 8.0, 0.0], [8.0, 0.0, 4.0]],
        &[1.0, 3.0, 1.0],
    );
    let once = c.insert_knot(0.5, 1).unwrap();
    assert_eq!(once.weights(), [1.0, 2.0, 2.0, 1.0]);
    assert_eq!(once.control_points()[1], Point3::new(3.0, 6.0, 0.0));
    assert_eq!(once.control_points()[2], Point3::new(5.0, 6.0, 1.0));
}

#[test]
fn shape_and_derivatives_are_unchanged() {
    let mut random = Random(0x9e37_79b9_7f4a_7c15);
    for size in [1e-3, 1.0, 1e4] {
        for degree in 1..=6 {
            let c = random_curve(&mut random, degree, size);
            for at in [-1.9, -1.25, 0.7, 1.5, 2.999] {
                for times in 1..=degree - c.knots().multiplicity(at) {
                    let fine = c.insert_knot(at, times).unwrap();
                    assert_eq!(
                        fine.knots().multiplicity(at),
                        c.knots().multiplicity(at) + times
                    );
                    assert_eq!(fine.domain(), c.domain());
                    for i in 0..=40 {
                        let u = -2.0 + 5.0 * f64::from(i) / 40.0;
                        let (a, b) = (c.point_at(u).unwrap(), fine.point_at(u).unwrap());
                        assert!(
                            distance(a, b) <= 1e-13 * size,
                            "size {size} degree {degree} at {at} x{times} u {u}"
                        );
                        let a = c.derivatives(u, 3).unwrap();
                        let b = fine.derivatives(u, 3).unwrap();
                        for k in 1..=3 {
                            let (x, y) = (a.get(k).unwrap(), b.get(k).unwrap());
                            // A narrow new span divides by its length once
                            // per order, and 2.999 leaves one of 0.001.
                            let narrow = if at == 2.999 { 1e3_f64 } else { 1e1 };
                            let allowed = 1e-11 * size * narrow.powi(k as i32);
                            assert!(
                                (x - y).length() <= allowed,
                                "size {size} degree {degree} at {at} x{times} u {u} order {k}: {x:?} {y:?}"
                            );
                        }
                    }
                }
            }
        }
    }
}

/// The new knot is a break, but nothing jumps there.
#[test]
fn both_sides_of_the_new_knot_agree() {
    let c = random_curve(&mut Random(5), 3, 1.0);
    let fine = c.insert_knot(0.7, 3).unwrap();
    assert!(fine.breaks().contains(&0.7));
    let want = c.derivatives(0.7, 2).unwrap();
    for side in [Side::Before, Side::After] {
        let got = fine.derivatives_from(0.7, 2, side).unwrap();
        for k in 1..=2 {
            let d = got.get(k).unwrap() - want.get(k).unwrap();
            assert!(d.length() < 1e-10, "{side:?} order {k}: {d:?}");
        }
    }
}

#[test]
fn a_knot_as_often_as_the_degree_puts_the_curves_point_among_the_control_points() {
    let mut random = Random(11);
    for degree in [1, 2, 3, 7, MAX_DEGREE] {
        let c = random_curve(&mut random, degree, 10.0);
        let fine = c.insert_knot(0.7, degree).unwrap();
        let first = fine.knots().as_slice().partition_point(|&k| k < 0.7);
        let p = fine.control_points()[first - 1];
        assert!(
            distance(p, c.point_at(0.7).unwrap()) < 1e-12,
            "degree {degree}"
        );
    }
}

#[test]
fn control_points_out_of_the_knots_reach_are_kept_bit_for_bit() {
    let c = random_curve(&mut Random(3), 3, 1.0);
    // Knots -2 x4, -1.25, 0 x2, 1.5, 3 x4: 0.7 is in span 6, which is acted
    // on by points 3 to 6. Points 0 to 3 stay, and so do 6 and 7.
    let fine = c.insert_knot(0.7, 1).unwrap();
    let (old, new) = (c.control_points(), fine.control_points());
    assert_eq!(new.len(), old.len() + 1);
    assert_eq!(new[..=3], old[..=3]);
    assert_eq!(new[7..], old[6..]);
    assert_eq!(fine.weights()[..=3], c.weights()[..=3]);
    assert_eq!(fine.weights()[7..], c.weights()[6..]);
}

/// A coordinate that all control points share stays exactly that, so a curve
/// in a plane `z = c` does not leave it, and equal weights stay equal.
#[test]
fn shared_coordinates_and_weights_stay_exact() {
    let mut random = Random(17);
    for _ in 0..200 {
        let (z, w) = (random.between(-1e3, 1e3), random.between(1e-3, 1e3));
        let points: Vec<_> = (0..4).map(|i| [f64::from(i), random.unit(), z]).collect();
        let c = curve(
            3,
            &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            &points,
            &[w; 4],
        );
        let fine = c.insert_knot(random.between(0.01, 0.99), 3).unwrap();
        assert!(fine.control_points().iter().all(|p| p.z == z));
        assert!(fine.weights().iter().all(|&x| x == w));
    }
}

#[test]
fn zero_times_gives_the_same_curve() {
    let c = random_curve(&mut Random(23), 3, 1.0);
    assert_eq!(c.insert_knot(0.7, 0).unwrap(), c);
    assert_eq!(c.insert_knot(0.0, 0).unwrap(), c);
}

#[test]
fn a_knot_can_reach_the_degree_and_no_further() {
    // 0 is a double knot of this cubic.
    let c = random_curve(&mut Random(29), 3, 1.0);
    assert_eq!(c.insert_knot(0.0, 1).unwrap().knots().multiplicity(0.0), 3);
    assert_eq!(c.insert_knot(0.7, 3).unwrap().knots().multiplicity(0.7), 3);
    for (at, times, multiplicity) in [
        (0.0, 2, 4),
        (0.7, 4, 4),
        (0.0, usize::MAX, usize::MAX),
        (0.7, usize::MAX, usize::MAX),
    ] {
        assert_eq!(
            c.insert_knot(at, times),
            Err(NurbsError::InteriorMultiplicityTooHigh {
                knot: at,
                multiplicity,
                max: 3
            })
        );
    }
}

/// The ends already hold all the knots they may. The nearest numbers inside
/// are accepted.
#[test]
fn only_the_inside_of_the_domain_takes_a_knot() {
    let c = random_curve(&mut Random(31), 3, 1.0);
    for times in [0, 1] {
        for at in [-2.0, 3.0] {
            assert_eq!(
                c.insert_knot(at, times),
                Err(NurbsError::KnotNotInside {
                    knot: at,
                    domain: c.domain()
                })
            );
        }
        for at in [(-2.0_f64).next_down(), 3.0_f64.next_up(), f64::INFINITY] {
            assert_eq!(
                c.insert_knot(at, times),
                Err(NurbsError::KnotNotInside {
                    knot: at,
                    domain: c.domain()
                })
            );
        }
        assert!(matches!(
            c.insert_knot(f64::NAN, times),
            Err(NurbsError::KnotNotInside { .. })
        ));
    }
    for at in [(-2.0_f64).next_up(), 3.0_f64.next_down()] {
        for times in 1..=3 {
            let fine = c.insert_knot(at, times).unwrap();
            for i in 0..=20 {
                let u = -2.0 + 0.25 * f64::from(i);
                let d = distance(c.point_at(u).unwrap(), fine.point_at(u).unwrap());
                assert!(d < 1e-13, "at {at} x{times} u {u}: {d}");
            }
        }
    }
}

/// Weights of any size, as evaluation allows. Subnormal ones have few digits,
/// so a blend of them could not be stored as it is: all weights are scaled
/// up together, which leaves the curve alone.
#[test]
fn tiny_huge_and_uneven_weights_keep_the_shape() {
    let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let points = [[0.0, 1.0, 0.0], [1.0, 3.0, 0.0], [2.0, -1.0, 5.0], [3.0; 3]];
    let max = f64::MAX;
    for weights in [
        [SUB, 2.0 * SUB, SUB, 3.0 * SUB],
        [SUB, 1.0, 3.0 * SUB, 1.0],
        [max, max, max, max],
        [max, max / 3.0, max, max / 7.0],
        [1e-300, 1e300, 1e-300, 1.0],
        [f64::MIN_POSITIVE, max, 1.0, f64::MIN_POSITIVE],
    ] {
        let c = curve(3, &knots, &points, &weights);
        for at in [0.3, 1e-9, 0.999] {
            for times in 1..=3 {
                let fine = c.insert_knot(at, times).unwrap();
                for i in 0..=50 {
                    let u = f64::from(i) / 50.0;
                    let d = distance(c.point_at(u).unwrap(), fine.point_at(u).unwrap());
                    assert!(d < 1e-12, "{weights:?} at {at} x{times} u {u}: {d}");
                }
            }
        }
    }
}

/// With `SUB` and `f64::MAX` in one curve there is no room to scale. It fails
/// only where a new weight would lose digits.
#[test]
fn weights_too_far_apart_to_store_a_blend_are_an_error() {
    let knots = [0.0, 0.0, 0.5, 1.0, 1.0];
    let points = [[0.0; 3], [1.0; 3], [2.0; 3]];
    let c = curve(1, &knots, &points, &[SUB, 2.0 * SUB, f64::MAX]);
    assert_eq!(c.insert_knot(0.2, 1), Err(NurbsError::WeightsTooFarApart));
    // Between the last two the blend is about MAX / 2.
    let fine = c.insert_knot(0.75, 1).unwrap();
    assert_eq!(fine.weights()[..2], [SUB, 2.0 * SUB]);
}

#[test]
fn control_points_near_the_largest_number_do_not_overflow() {
    let m = f64::MAX;
    let c = curve(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[[m, -m, m], [m, m, m], [m, -m, -m]],
        &[1.0, 0.3, 7.0],
    );
    for i in 1..100 {
        let fine = c.insert_knot(f64::from(i) / 100.0, 2).unwrap();
        assert!(fine.control_points().iter().all(|p| p.x == m));
    }
}

#[test]
fn a_curve_in_a_parameter_plane_works_the_same() {
    let c3 = random_curve(&mut Random(37), 3, 1.0);
    let flat = |c: &NurbsCurve| -> Vec<Point2> {
        let points = c.control_points().iter();
        points.map(|p| Point2::new(p.x, p.y)).collect()
    };
    let c2 = NurbsCurve2::new(c3.knots().clone(), flat(&c3), c3.weights().to_vec()).unwrap();
    let (fine2, fine3) = (
        c2.insert_knot(0.7, 2).unwrap(),
        c3.insert_knot(0.7, 2).unwrap(),
    );
    assert_eq!(fine2.knots(), fine3.knots());
    assert_eq!(fine2.weights(), fine3.weights());
    assert_eq!(fine2.control_points(), flat(&fine3));
    assert!(fine2.breaks().contains(&0.7));
    assert!(c2.insert_knot(3.0, 1).is_err());
}

/// Weights that are all the same need no scaling, however small: a blend of
/// them is one of them.
#[test]
fn equal_subnormal_weights_stay_as_they_are() {
    let c = curve(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[[0.0; 3], [1.0; 3], [2.0; 3]],
        &[SUB; 3],
    );
    for times in 1..=2 {
        let fine = c.insert_knot(0.5, times).unwrap();
        assert!(fine.weights().iter().all(|&w| w.to_bits() == SUB.to_bits()));
    }
}

/// The share of the old point on the far side of the new knot is far below
/// the smallest normal number, and still counts beside a weight that makes
/// up for it.
#[test]
fn a_share_too_small_for_a_normal_number_still_counts_in_the_weight() {
    let (low, high) = (-3.0f64, 1e-300f64);
    let u = high.next_down();
    // `u` is just under the end: the first point has a share of about 1e-316.
    let (w0, w1) = (1e16, 1e-300);
    let c = curve(1, &[low, low, high, high], &[[0.0; 3], [1.0; 3]], &[w0, w1]);
    let fine = c.insert_knot(u, 1).unwrap();
    let want = (w0 * (high - u) + w1 * (u - low)) / (high - low);
    let got = fine.weights()[1];
    assert!(((got - want) / want).abs() < 1e-14, "{got:e} {want:e}");
}

/// A share of a point that takes more digits than a subnormal weight has:
/// the point moves by the share, whatever the weights are called.
#[test]
fn the_blend_of_points_does_not_depend_on_how_small_equal_weights_are() {
    let w = 1e-322;
    let c = curve(1, &[0.0, 0.0, 1.0, 1.0], &[[0.0; 3], [1.0; 3]], &[w, w]);
    let fine = c.insert_knot(0.33, 1).unwrap();
    assert_eq!(fine.weights(), [w; 3]);
    let x = fine.control_points()[1].x;
    assert!((x - 0.33).abs() < 1e-15, "{x}");
}
