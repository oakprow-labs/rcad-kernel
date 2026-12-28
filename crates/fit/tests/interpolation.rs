//! Behavioural tests for interpolation: knots worked out by hand, data met
//! at every point, polynomials and splines recovered, and every refusal at
//! its bound.
//!
//! `degree - 1` derivatives are accepted at an end when the knots are made
//! here, and `degree` when they are given (`<=` both times). `degree + 1`
//! conditions are enough. A residual exactly at its limit passes (`<=`),
//! which is tested beside the code.

use crate::support;

use geometry::{Curve, Point2, Point3, Vector2, Vector3};
use nurbs::{KnotVector, MAX_KNOT, NurbsError};
use rcad_fit::{
    EndCondition, FitError, INTERPOLATION_RESIDUAL_MAX, Parameterization,
    interpolate_control_points, interpolate_curve, interpolate_curve_2d, interpolation_knots,
    least_squares_control_points,
};
use support::{Random, column_bits, naive_spline};

const EPS: f64 = f64::EPSILON;

fn column(values: &[f64]) -> Vec<[f64; 1]> {
    values.iter().map(|&v| [v]).collect()
}

/// `count` increasing parameters from `start`, with gaps of `lo` to `hi`.
fn random_parameters(random: &mut Random, count: usize, start: f64, lo: f64, hi: f64) -> Vec<f64> {
    let mut at = start;
    (0..count)
        .map(|i| {
            if i > 0 {
                at += random.between(lo, hi);
            }
            at
        })
        .collect()
}

// ---- knots ----

#[test]
fn knots_are_averages_of_the_parameters() {
    let t = [0.0, 1.0, 2.0, 4.0, 8.0];
    let cases: [(usize, usize, usize, &[f64]); 5] = [
        // (1 + 2 + 4) / 3.
        (3, 0, 0, &[7.0 / 3.0]),
        // (0 + 1 + 2) / 3, (1 + 2 + 4) / 3, (2 + 4 + 8) / 3.
        (3, 1, 1, &[1.0, 7.0 / 3.0, 14.0 / 3.0]),
        // The end parameter counts once more at one end only.
        (3, 1, 0, &[1.0, 7.0 / 3.0]),
        (2, 0, 0, &[1.5, 3.0]),
        // A polyline has its knots at the points.
        (1, 0, 0, &[1.0, 2.0, 4.0]),
    ];
    for (degree, s, e, interior) in cases {
        let k = interpolation_knots(degree, &t, s, e).unwrap();
        assert_eq!(k.degree(), degree);
        assert_eq!(k.control_point_count(), 5 + s + e);
        let u = k.as_slice();
        let inner = u.len() - degree - 1;
        assert!(u[..=degree].iter().all(|&u| u == 0.0));
        assert!(u[inner..].iter().all(|&u| u == 8.0));
        assert_eq!(inner - degree - 1, interior.len());
        for (found, wanted) in u[degree + 1..inner].iter().zip(interior) {
            assert!((found - wanted).abs() <= 2.0 * EPS * wanted, "{u:?}");
        }
    }
}

#[test]
fn the_domain_is_that_of_the_parameters() {
    let t = [-0.1, 0.3, 0.7, 1.1, 1.3];
    let d = interpolation_knots(3, &t, 2, 1).unwrap().domain();
    assert_eq!((d.start(), d.end()), (-0.1, 1.3));
}

#[test]
fn an_average_that_rounds_to_an_end_is_refused() {
    // The only interior knot is (1 + 1 + second) / 3. With the second
    // parameter an ulp above 1 it rounds to 1.
    assert_eq!(
        interpolation_knots(3, &[1.0, 1.0 + EPS, 2.0], 2, 0),
        Err(FitError::Nurbs(NurbsError::NotClamped))
    );
    let k = interpolation_knots(3, &[1.0, 1.0 + 2.0 * EPS, 2.0], 2, 0).unwrap();
    assert_eq!(k.as_slice()[4], 1.0 + EPS);
}

#[test]
fn parameters_reach_at_most_the_largest_knot() {
    let k = interpolation_knots(1, &[-MAX_KNOT, 0.0, MAX_KNOT], 0, 0).unwrap();
    assert_eq!(k.domain().end(), MAX_KNOT);
    for t in [
        [0.0, 1.0, MAX_KNOT.next_up()],
        [(-MAX_KNOT).next_down(), 0.0, 1.0],
        [0.0, 1.0, f64::MAX],
    ] {
        assert!(matches!(
            interpolation_knots(1, &t, 0, 0),
            Err(FitError::Nurbs(NurbsError::KnotOutOfRange { .. }))
        ));
        assert!(matches!(
            interpolation_knots(2, &t, 1, 1),
            Err(FitError::Nurbs(NurbsError::KnotOutOfRange { .. }))
        ));
    }
    // Sums of these overflow.
    let huge = [-f64::MAX, -1.7e308, -1.6e308, 1.6e308, 1.7e308, f64::MAX];
    assert!(matches!(
        interpolation_knots(3, &huge, 2, 2),
        Err(FitError::Nurbs(NurbsError::KnotOutOfRange { .. }))
    ));
}

#[test]
fn parameters_ulps_apart_give_sorted_knots_or_a_named_refusal() {
    let mut random = Random::new(0x31);
    let (mut made, mut refused) = (0, 0);
    for round in 0..20_000 {
        let degree = 1 + round % 25;
        let count = degree + 1 + round % 7;
        let start = [1.0, -1.0, 0.1, -MAX_KNOT, MAX_KNOT.next_down().next_down()][round % 5];
        let mut at: f64 = start;
        let t: Vec<f64> = (0..count)
            .map(|i| {
                if i > 0 {
                    at = at.next_up();
                    if random.between(0.0, 1.0) < 0.3 {
                        at = at.next_up();
                    }
                }
                at
            })
            .collect();
        let s = (random.between(0.0, 3.0) as usize).min(degree - 1);
        let e = (random.between(0.0, 3.0) as usize).min(degree - 1);
        match interpolation_knots(degree, &t, s, e) {
            Ok(k) => {
                made += 1;
                assert_eq!(k.control_point_count(), count + s + e);
                // Each knot lies within the parameters it is the mean of.
                let mut tau = vec![t[0]; s];
                tau.extend(&t);
                tau.extend(vec![t[count - 1]; e]);
                for (j, &u) in k.as_slice()[degree + 1..tau.len()].iter().enumerate() {
                    assert!(tau[j + 1] <= u && u <= tau[j + degree]);
                }
            }
            Err(FitError::Nurbs(NurbsError::NotClamped | NurbsError::KnotOutOfRange { .. })) => {
                refused += 1;
            }
            Err(other) => panic!("{other:?}"),
        }
    }
    assert!(made > 1000 && refused > 1000, "{made} {refused}");
}

#[test]
fn faulty_parameters_are_named() {
    let knots = |t: &[f64]| interpolation_knots(1, t, 0, 0);
    assert_eq!(
        knots(&[0.0, 1.0, 1.0, 2.0]),
        Err(FitError::RepeatedParameter { index: 2 })
    );
    assert!(knots(&[0.0, 1.0, 1.0f64.next_up(), 2.0]).is_ok());
    assert_eq!(
        knots(&[0.0, 1.0, 1.0f64.next_down(), 2.0]),
        Err(FitError::ParametersNotSorted { index: 2 })
    );
    assert_eq!(
        knots(&[-0.0, 0.0, 1.0]),
        Err(FitError::RepeatedParameter { index: 1 })
    );
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for index in 0..3 {
            let mut t = [0.0, 1.0, 2.0];
            t[index] = bad;
            assert_eq!(knots(&t), Err(FitError::NonFiniteParameter { index }));
        }
    }
    // The first faulty index wins, whatever the fault.
    assert_eq!(
        knots(&[0.0, 0.0, f64::NAN]),
        Err(FitError::RepeatedParameter { index: 1 })
    );
    assert_eq!(
        knots(&[1.0, 0.0, 0.0]),
        Err(FitError::ParametersNotSorted { index: 1 })
    );
}

// ---- counts ----

#[test]
fn a_curve_needs_one_condition_more_than_its_degree() {
    let t = [0.0, 1.0, 2.0, 3.0];
    assert!(interpolation_knots(3, &t, 0, 0).is_ok());
    assert_eq!(
        interpolation_knots(3, &t[..3], 0, 0),
        Err(FitError::TooFewConditions {
            count: 3,
            needed: 4
        })
    );
    assert!(interpolation_knots(3, &t[..3], 1, 0).is_ok());
    assert!(interpolation_knots(3, &t[..3], 0, 1).is_ok());
    assert!(interpolation_knots(3, &t[..2], 1, 1).is_ok());
    assert_eq!(
        interpolation_knots(3, &t[..1], 2, 2),
        Err(FitError::TooFewPoints { count: 1 })
    );
    assert_eq!(
        interpolation_knots(3, &[], 2, 2),
        Err(FitError::TooFewPoints { count: 0 })
    );
}

#[test]
fn two_points_and_two_tangents_give_the_hermite_cubic() {
    let (p0, p1) = (Point3::new(1.0, 2.0, 3.0), Point3::new(4.0, 0.0, -1.0));
    let (d, e) = (Vector3::new(3.0, -3.0, 6.0), Vector3::new(1.5, 0.0, 9.0));
    let curve = interpolate_curve(3, &[0.0, 1.0], &[p0, p1], &[d], &[e]).unwrap();
    // P0, P0 + D/3, P1 - E/3, P1.
    let wanted = [
        p0,
        Point3::new(2.0, 1.0, 5.0),
        Point3::new(3.5, 0.0, -4.0),
        p1,
    ];
    for (c, w) in curve.control_points().iter().zip(wanted) {
        for (c, w) in [(c.x, w.x), (c.y, w.y), (c.z, w.z)] {
            assert!((c - w).abs() <= 4.0 * EPS * 5.0);
        }
    }
    assert_eq!(curve.knots().len(), 8);
}

#[test]
fn an_end_takes_one_derivative_fewer_than_the_degree() {
    let t: Vec<f64> = (0..8).map(f64::from).collect();
    for degree in 1..=3 {
        let most = degree - 1;
        assert!(interpolation_knots(degree, &t, most, 0).is_ok());
        assert!(interpolation_knots(degree, &t, 0, most).is_ok());
        assert!(interpolation_knots(degree, &t, most, most).is_ok());
        let error = FitError::TooManyDerivatives {
            count: degree,
            max: most,
        };
        assert_eq!(interpolation_knots(degree, &t, degree, 0), Err(error));
        assert_eq!(interpolation_knots(degree, &t, 0, degree), Err(error));
        // The start is looked at first.
        assert_eq!(interpolation_knots(degree, &t, degree, 9), Err(error));
    }
}

#[test]
fn the_degree_is_one_to_twenty_five() {
    let t: Vec<f64> = (0..27).map(f64::from).collect();
    for degree in [0, 26] {
        assert_eq!(
            interpolation_knots(degree, &t, 0, 0),
            Err(FitError::Nurbs(NurbsError::InvalidDegree { degree }))
        );
        // Before anything else is looked at.
        assert_eq!(
            interpolation_knots(degree, &[], 99, 99),
            Err(FitError::Nurbs(NurbsError::InvalidDegree { degree }))
        );
    }
    assert!(interpolation_knots(1, &t[..2], 0, 0).is_ok());
    assert!(interpolation_knots(25, &t[..26], 0, 0).is_ok());
    assert_eq!(
        interpolation_knots(25, &t[..25], 0, 0),
        Err(FitError::TooFewConditions {
            count: 25,
            needed: 26
        })
    );
}

#[test]
fn of_two_faults_in_the_knots_the_first_in_order_is_reported() {
    assert_eq!(
        interpolation_knots(3, &[f64::NAN], 3, 0),
        Err(FitError::TooFewPoints { count: 1 })
    );
    assert_eq!(
        interpolation_knots(5, &[0.0, f64::NAN], 5, 0),
        Err(FitError::TooManyDerivatives { count: 5, max: 4 })
    );
    assert_eq!(
        interpolation_knots(5, &[0.0, f64::NAN], 1, 0),
        Err(FitError::TooFewConditions {
            count: 3,
            needed: 6
        })
    );
    assert_eq!(
        interpolation_knots(1, &[0.0, f64::MAX, f64::MAX], 0, 0),
        Err(FitError::RepeatedParameter { index: 2 })
    );
}

// ---- the data is met ----

/// A walk in unit-sized coordinates with steps of 0.1 to 1.
fn walk<const K: usize>(random: &mut Random, count: usize) -> Vec<[f64; K]> {
    let mut at = [0.0; K];
    (0..count)
        .map(|_| {
            let size = 10f64.powf(random.between(-1.0, 0.0));
            for v in &mut at {
                *v += size * random.between(-1.0, 1.0);
            }
            at
        })
        .collect()
}

#[test]
fn every_point_in_space_is_met() {
    let mut random = Random::new(0x32);
    for degree in [1, 2, 3, 5] {
        for count in (degree + 1).max(4)..=60 {
            let points: Vec<Point3> = walk(&mut random, count)
                .into_iter()
                .map(|[x, y, z]| Point3::new(x, y, z))
                .collect();
            let t = Parameterization::CENTRIPETAL.parameters(&points).unwrap();
            let curve = interpolate_curve(degree, &t, &points, &[], &[]).unwrap();
            assert_eq!(curve.degree(), degree);
            assert_eq!(
                curve.knots(),
                &interpolation_knots(degree, &t, 0, 0).unwrap()
            );
            assert!(curve.weights().iter().all(|&w| w == 1.0));
            let size = points
                .iter()
                .flat_map(|p| [p.x.abs(), p.y.abs(), p.z.abs()])
                .fold(0.0, f64::max);
            for (&t, p) in t.iter().zip(&points) {
                let q = curve.point_at(t).unwrap();
                for (p, q) in [(p.x, q.x), (p.y, q.y), (p.z, q.z)] {
                    assert!((p - q).abs() <= 2e-12 * size, "degree {degree}: {p} {q}");
                }
            }
            assert_eq!(curve.control_points()[0], points[0]);
            assert_eq!(curve.control_points()[count - 1], points[count - 1]);
        }
    }
}

#[test]
fn every_point_in_the_plane_is_met() {
    let mut random = Random::new(0x33);
    for degree in [1, 2, 3, 5] {
        for count in (degree + 1).max(4)..=60 {
            let points: Vec<Point2> = walk(&mut random, count)
                .into_iter()
                .map(|[u, v]| Point2::new(u, v))
                .collect();
            let t = Parameterization::CENTRIPETAL
                .parameters_2d(&points)
                .unwrap();
            let curve = interpolate_curve_2d(degree, &t, &points, &[], &[]).unwrap();
            assert_eq!(
                curve.knots(),
                &interpolation_knots(degree, &t, 0, 0).unwrap()
            );
            assert!(curve.weights().iter().all(|&w| w == 1.0));
            let size = points
                .iter()
                .flat_map(|p| [p.u.abs(), p.v.abs()])
                .fold(0.0, f64::max);
            for (&t, p) in t.iter().zip(&points) {
                let q = curve.point_at(t).unwrap();
                for (p, q) in [(p.u, q.u), (p.v, q.v)] {
                    assert!((p - q).abs() <= 2e-12 * size, "degree {degree}: {p} {q}");
                }
            }
            assert_eq!(curve.control_points()[0], points[0]);
            assert_eq!(curve.control_points()[count - 1], points[count - 1]);
        }
    }
}

#[test]
fn derivatives_in_the_plane_are_in_order() {
    // (t, t^3) from its ends: value, first and second derivative at 0 and 2.
    let curve = interpolate_curve_2d(
        4,
        &[0.0, 2.0],
        &[Point2::new(0.0, 0.0), Point2::new(2.0, 8.0)],
        &[Vector2::new(1.0, 0.0), Vector2::new(0.0, 0.0)],
        &[Vector2::new(1.0, 12.0)],
    )
    .unwrap();
    for i in 0..=16 {
        let t = f64::from(i) / 8.0;
        let p = curve.point_at(t).unwrap();
        assert!((p.u - t).abs() <= 1e-14 && (p.v - t * t * t).abs() <= 1e-14);
    }
}

// ---- what is known is recovered ----

/// The `order`-th derivative at `t` of the polynomial with these
/// coefficients, the constant first, by Horner's rule.
fn polynomial(coefficients: &[f64], order: usize, t: f64) -> f64 {
    let mut value = 0.0;
    for (i, c) in coefficients.iter().enumerate().skip(order).rev() {
        let factor: f64 = (0..order).map(|d| (i - d) as f64).product();
        value = value * t + factor * c;
    }
    value
}

#[test]
fn a_polynomial_of_the_degree_is_reproduced() {
    // Only one spline meets the conditions and the polynomial does, so it is
    // the answer whatever the knots.
    let mut random = Random::new(0x34);
    for degree in 1..=5usize {
        for s in 0..degree {
            for e in 0..degree {
                let fewest = (degree + 1).saturating_sub(s + e).max(2);
                for count in fewest..=fewest + 10 {
                    let raw = random_parameters(&mut random, count, 0.0, 1.0, 4.0);
                    let t: Vec<f64> = raw.iter().map(|t| t / raw[count - 1]).collect();
                    let c: Vec<Vec<f64>> = (0..3)
                        .map(|_| (0..=degree).map(|_| random.between(-1.0, 1.0)).collect())
                        .collect();
                    let at = |order, t| {
                        [
                            polynomial(&c[0], order, t),
                            polynomial(&c[1], order, t),
                            polynomial(&c[2], order, t),
                        ]
                    };
                    let vector = |order, t| {
                        let [x, y, z] = at(order, t);
                        Vector3::new(x, y, z)
                    };
                    let points: Vec<Point3> = t
                        .iter()
                        .map(|&t| {
                            let [x, y, z] = at(0, t);
                            Point3::new(x, y, z)
                        })
                        .collect();
                    let starts: Vec<_> = (1..=s).map(|order| vector(order, 0.0)).collect();
                    let ends: Vec<_> = (1..=e).map(|order| vector(order, 1.0)).collect();
                    let curve = interpolate_curve(degree, &t, &points, &starts, &ends).unwrap();
                    for i in 0..=200 {
                        let u = f64::from(i) / 200.0;
                        let p = curve.point_at(u).unwrap();
                        for (found, wanted) in [p.x, p.y, p.z].into_iter().zip(at(0, u)) {
                            assert!(
                                (found - wanted).abs() <= 2e-13,
                                "degree {degree}, {count} points, {s} and {e}: {found} {wanted}"
                            );
                        }
                    }

                    let k = curve.knots().as_slice();
                    let last = k.len() - 1 - degree;
                    let size = curve
                        .control_points()
                        .iter()
                        .flat_map(|p| [p.x.abs(), p.y.abs(), p.z.abs()])
                        .fold(0.0, f64::max);
                    for (at, span, wanted) in [
                        (0.0, k[degree + 1] - k[0], &starts),
                        (1.0, k[last] - k[last - 1], &ends),
                    ] {
                        let found = curve.derivatives(at, degree).unwrap();
                        for (i, w) in wanted.iter().enumerate() {
                            let order = i + 1;
                            let factor: f64 = (0..order).map(|d| (degree - d) as f64).product();
                            let tol = 32.0 * EPS * size * factor / span.powi(order as i32);
                            let v = found.get(order).unwrap();
                            for (v, w) in [(v.x, w.x), (v.y, w.y), (v.z, w.z)] {
                                assert!((v - w).abs() <= tol, "order {order}: {v} {w}");
                            }
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn a_known_spline_is_recovered_from_one_sample_per_control_point() {
    let mut random = Random::new(0x35);
    for count in 4..=40 {
        let t = random_parameters(&mut random, count, -2.0, 0.3, 1.2);
        let k = interpolation_knots(3, &t, 0, 0).unwrap();
        let control: Vec<[f64; 2]> = (0..count)
            .map(|_| [random.between(-1.0, 1.0), random.between(-1.0, 1.0)])
            .collect();
        let rows: Vec<[f64; 2]> = t
            .iter()
            .map(|&t| naive_spline(k.as_slice(), 3, &control, t))
            .collect();
        let found = interpolate_control_points(&k, &t, &rows, &[], &[]).unwrap();
        for (f, c) in found.iter().zip(&control) {
            assert!((f[0] - c[0]).abs() <= 1e-13 && (f[1] - c[1]).abs() <= 1e-13);
        }
        assert_eq!(column_bits(&found[..1], 0), column_bits(&rows[..1], 0));
    }
}

#[test]
fn each_column_is_interpolated_on_its_own() {
    let mut random = Random::new(0x36);
    let t = random_parameters(&mut random, 12, 0.0, 0.3, 1.2);
    let k = interpolation_knots(3, &t, 1, 0).unwrap();
    let rows: Vec<[f64; 3]> = (0..12)
        .map(|_| [random.between(-1.0, 1.0), random.between(-1e3, 1e3), 0.7])
        .collect();
    let slope = [[1.0, 2.0, 0.0]];
    let all = interpolate_control_points(&k, &t, &rows, &slope, &[]).unwrap();
    for d in 0..3 {
        let alone: Vec<[f64; 1]> = rows.iter().map(|r| [r[d]]).collect();
        let one = interpolate_control_points(&k, &t, &alone, &[[slope[0][d]]], &[]).unwrap();
        assert_eq!(column_bits(&all, d), column_bits(&one, 0));
    }
    assert_eq!(all.len(), 13);
    assert!(all.iter().all(|c| c[2] == 0.7));
}

// ---- given knots ----

#[test]
fn given_knots_need_one_control_point_per_condition() {
    let t = [0.0, 0.4, 0.5, 0.7, 1.0];
    let y = column(&[0.0, 1.0, 0.0, 1.0, 0.0]);
    let with = |interior: &[f64]| {
        let mut k = vec![0.0; 4];
        k.extend(interior);
        k.extend([1.0; 4]);
        KnotVector::new(3, k).unwrap()
    };
    let d = [[1.0]];
    assert!(interpolate_control_points(&with(&[0.5]), &t, &y, &[], &[]).is_ok());
    assert!(interpolate_control_points(&with(&[0.4, 0.6]), &t, &y, &d, &[]).is_ok());
    for (interior, expected) in [(&[][..], 4), (&[0.4, 0.6][..], 6)] {
        assert_eq!(
            interpolate_control_points(&with(interior), &t, &y, &[], &[]),
            Err(FitError::ConditionCountMismatch { expected, found: 5 })
        );
    }
    assert_eq!(
        interpolate_control_points(&with(&[0.5]), &t, &y, &d, &d),
        Err(FitError::ConditionCountMismatch {
            expected: 5,
            found: 7
        })
    );
}

#[test]
fn given_knots_take_degree_derivatives_at_an_end() {
    // (t^3) on [0, 1] with a knot at 1/2, from every derivative at 0.
    let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let t = [0.0, 1.0];
    let y = column(&[0.0, 1.0]);
    let d = [[0.0], [0.0], [6.0], [0.0]];
    let c = interpolate_control_points(&k, &t, &y, &d[..3], &[]).unwrap();
    for i in 0..=8 {
        let u = f64::from(i) / 8.0;
        let [v] = naive_spline(k.as_slice(), 3, &c, u);
        assert!((v - u * u * u).abs() <= 1e-15 * 4.0, "{v}");
    }
    let error = Err(FitError::TooManyDerivatives { count: 4, max: 3 });
    assert_eq!(interpolate_control_points(&k, &t, &y, &d, &[]), error);
    assert_eq!(interpolate_control_points(&k, &t, &y, &[], &d), error);
}

#[test]
fn the_parameters_must_span_the_domain_exactly() {
    let t = [0.5, 1.0, 2.0, 3.0];
    let y = column(&[0.0, 1.0, 0.0, 1.0]);
    let k = interpolation_knots(3, &t, 0, 0).unwrap();
    let fit = |t: [f64; 4]| interpolate_control_points(&k, &t, &y, &[], &[]);
    assert!(fit(t).is_ok());
    for start in [0.5f64.next_up(), 0.5f64.next_down()] {
        for end in [3.0, 4.0] {
            assert_eq!(
                fit([start, 1.0, 2.0, end]),
                Err(FitError::EndParameterMismatch {
                    parameter: start,
                    knot: 0.5
                })
            );
        }
    }
    for end in [3.0f64.next_up(), 3.0f64.next_down()] {
        assert_eq!(
            fit([0.5, 1.0, 2.0, end]),
            Err(FitError::EndParameterMismatch {
                parameter: end,
                knot: 3.0
            })
        );
    }
    for (t, knot) in [
        ([f64::NAN, 1.0, 2.0, 3.0], 0.5),
        ([0.5, 1.0, 2.0, f64::NAN], 3.0),
    ] {
        assert!(matches!(
            fit(t),
            Err(FitError::EndParameterMismatch { parameter, knot: k })
                if parameter.is_nan() && k == knot
        ));
    }
}

#[test]
fn inner_parameters_are_checked_against_the_knots() {
    let k = interpolation_knots(1, &[0.0, 1.0, 2.0, 3.0], 0, 0).unwrap();
    let y = column(&[0.0, 1.0, 0.0, 1.0]);
    let fit = |a, b| interpolate_control_points(&k, &[0.0, a, b, 3.0], &y, &[], &[]);
    // A repeated parameter leaves a function with none of its own.
    assert_eq!(fit(1.0, 1.0), Err(FitError::SchoenbergWhitney { basis: 2 }));
    assert_eq!(
        fit(2.0, 1.0),
        Err(FitError::ParametersNotSorted { index: 2 })
    );
    assert_eq!(
        fit(1.0, 3.5),
        Err(FitError::ParameterOutOfDomain {
            index: 2,
            parameter: 3.5
        })
    );
}

#[test]
fn of_two_faults_in_an_interpolation_the_first_in_order_is_reported() {
    let nan = f64::NAN;
    let k = interpolation_knots(1, &[0.0, 1.0, 2.0], 0, 0).unwrap();
    let fit = |t: &[f64], y: &[f64], starts: &[[f64; 1]], ends: &[[f64; 1]]| {
        interpolate_control_points(&k, t, &column(y), starts, ends).unwrap_err()
    };
    let d = [[nan]; 3];
    assert_eq!(
        fit(&[0.0], &[], &[], &[]),
        FitError::PointCountMismatch {
            parameters: 1,
            points: 0
        }
    );
    assert_eq!(
        fit(&[0.0], &[0.0], &d, &[]),
        FitError::TooFewPoints { count: 1 }
    );
    assert_eq!(fit(&[], &[], &[], &[]), FitError::TooFewPoints { count: 0 });
    assert_eq!(
        fit(&[0.0, 2.0], &[0.0; 2], &d[..2], &d),
        FitError::TooManyDerivatives { count: 2, max: 1 }
    );
    assert_eq!(
        fit(&[nan, 2.0], &[nan; 2], &[], &[]),
        FitError::ConditionCountMismatch {
            expected: 3,
            found: 2
        }
    );
    assert_eq!(
        fit(&[0.0, 1.0, 2.5], &[nan; 3], &[], &[]),
        FitError::EndParameterMismatch {
            parameter: 2.5,
            knot: 2.0
        }
    );
    assert_eq!(
        fit(&[0.0, 0.0, 2.0], &[nan; 3], &[], &[]),
        FitError::NonFinitePoint { index: 0 }
    );
    assert_eq!(
        fit(&[0.0, 2.0], &[0.0; 2], &d[..1], &[]),
        FitError::NonFiniteStart { order: 1 }
    );
    assert_eq!(
        fit(&[0.0, 2.0], &[0.0; 2], &[], &d[..1]),
        FitError::NonFiniteEnd { order: 1 }
    );
    assert_eq!(
        fit(&[0.0, 1.0, 2.0], &[1e308, -1e308, 0.0], &[], &[]),
        FitError::Overflow
    );
}

#[test]
fn the_curves_check_the_counts_then_the_knots_then_the_points() {
    let p = Point3::new(f64::NAN, 0.0, 0.0);
    let q = Point2::new(f64::NAN, 0.0);
    let mismatch = FitError::PointCountMismatch {
        parameters: 1,
        points: 2,
    };
    assert_eq!(
        interpolate_curve(0, &[0.0], &[p, p], &[], &[]).unwrap_err(),
        mismatch
    );
    assert_eq!(
        interpolate_curve_2d(0, &[0.0], &[q, q], &[], &[]).unwrap_err(),
        mismatch
    );
    let repeated = FitError::RepeatedParameter { index: 1 };
    assert_eq!(
        interpolate_curve(1, &[0.0, 0.0], &[p, p], &[], &[]).unwrap_err(),
        repeated
    );
    assert_eq!(
        interpolate_curve_2d(1, &[0.0, 0.0], &[q, q], &[], &[]).unwrap_err(),
        repeated
    );
    let point = FitError::NonFinitePoint { index: 0 };
    assert_eq!(
        interpolate_curve(1, &[0.0, 1.0], &[p, p], &[], &[]).unwrap_err(),
        point
    );
    assert_eq!(
        interpolate_curve_2d(1, &[0.0, 1.0], &[q, q], &[], &[]).unwrap_err(),
        point
    );
    // Derivatives count towards the knots, each at its own end.
    let v = Vector3::new(1.0, 0.0, 0.0);
    let points = [Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)];
    assert_eq!(
        interpolate_curve(3, &[0.0, 1.0], &points, &[v; 3], &[v; 4]).unwrap_err(),
        FitError::TooManyDerivatives { count: 3, max: 2 }
    );
    assert!(interpolate_curve(3, &[0.0, 1.0], &points, &[v; 2], &[]).is_ok());
    assert!(interpolate_curve(3, &[0.0, 1.0], &points, &[], &[v; 2]).is_ok());
}

// ---- a missed row ----

#[test]
fn a_row_that_is_missed_is_an_error() {
    // Two parameters `g` apart whose values differ by 0.3 force control
    // points about 0.3 / g in size, and the residual is some ulps of those. At 1e-3 that
    // is far under the limit of 1e-12 whatever the maths library, and at 1e-7 far over it.
    // At 1e-4 it was close enough to the limit to hang on the last bit of a `hypot`.
    let fit = |g: f64| {
        let t = [0.0, 0.2, 0.5, 0.5 + g, 0.8, 1.0];
        let k = interpolation_knots(3, &t, 0, 0).unwrap();
        let y = column(&[0.0, 1.0, 0.0, 0.3, 1.0, 0.0]);
        interpolate_control_points(&k, &t, &y, &[], &[])
    };
    assert!(fit(1e-3).is_ok());
    match fit(1e-7).unwrap_err() {
        FitError::NotInterpolated {
            index,
            residual,
            limit,
        } => {
            assert!((1..5).contains(&index));
            assert_eq!(limit, INTERPOLATION_RESIDUAL_MAX);
            assert!(residual > limit && residual < 1e-8, "{residual}");
        }
        other => panic!("{other:?}"),
    }
    assert!(matches!(
        fit(1e-15),
        Err(FitError::RankDeficient { column, .. }) if (1..5).contains(&column)
    ));
    assert_eq!(INTERPOLATION_RESIDUAL_MAX, 1e-12);
}

#[test]
fn a_miss_that_rounding_hides_is_an_error() {
    // With few free control points, the rounding of the solution and of the
    // residual can cancel: here the plain residual is exactly 0, while the
    // curve misses the third point by 4e-6.
    let t = [0.0, 0.538, 0.538 + 1e-11, 1.0];
    let u = [0.0, 0.0, 0.8_f64.next_down(), 1.0];
    let points = u.map(|u| Point2::new(u, 0.0));
    let found = interpolate_curve_2d(2, &t, &points, &[], &[]);
    assert!(
        matches!(found, Err(FitError::NotInterpolated { .. })),
        "{found:?}"
    );

    // Whatever is accepted goes through its points.
    let mut random = Random::new(27);
    let (mut accepted, mut refused) = (0, 0);
    for i in 0..4000 {
        let gap = 10f64.powf(random.between(-11.0, -1.0));
        let a = random.between(0.2, 0.7);
        let t = [0.0, a, a + gap, 1.0];
        let k = interpolation_knots(2 + i % 2, &t, 0, 0).unwrap();
        let y = column(&[
            0.0,
            random.between(-1.0, 1.0),
            random.between(-1.0, 1.0),
            1.0,
        ]);
        match interpolate_control_points(&k, &t, &y, &[], &[]) {
            Ok(c) => {
                accepted += 1;
                for (&t, y) in t.iter().zip(&y) {
                    let [at] = naive_spline(k.as_slice(), k.degree(), &c, t);
                    // Twice the limit: this sum is rounded too.
                    let miss = (at - y[0]).abs();
                    assert!(
                        miss <= 2.0 * INTERPOLATION_RESIDUAL_MAX,
                        "{gap:e}: {miss:e}"
                    );
                }
            }
            Err(FitError::NotInterpolated { .. } | FitError::RankDeficient { .. }) => refused += 1,
            Err(other) => panic!("{other}"),
        }
    }
    assert!(accepted > 500 && refused > 500, "{accepted} and {refused}");
}

#[test]
fn the_first_row_missed_is_named() {
    let t = [0.0, 0.2, 0.3, 0.3 + 1e-9, 0.5, 0.7, 0.7 + 1e-9, 1.0];
    let y = column(&[0.0, 1.0, 0.0, 0.3, 1.0, 0.0, 0.4, 0.0]);
    let k = interpolation_knots(3, &t, 0, 0).unwrap();
    let end = EndCondition::Fixed {
        position: [0.0],
        derivatives: &[],
    };
    let c = least_squares_control_points(&k, &t, &y, end, end).unwrap();
    // Rows missed by far more than rounding can hide. The last is well after
    // the first.
    let missed: Vec<_> = (0..t.len())
        .filter(|&i| (naive_spline(k.as_slice(), 3, &c, t[i])[0] - y[i][0]).abs() > 1e-11)
        .collect();
    assert!(missed.len() > 2, "{missed:?}");
    let found = interpolate_control_points(&k, &t, &y, &[], &[]);
    assert!(
        matches!(found, Err(FitError::NotInterpolated { index, .. }) if index <= missed[0]),
        "{found:?}, {missed:?}"
    );
}

#[test]
fn a_large_column_does_not_hide_a_miss_in_another() {
    let t = [0.0, 0.2, 0.5, 0.5 + 1e-7, 0.8, 1.0];
    let y = [0.0, 1.0, 0.0, 0.3, 1.0, 0.0];
    let rows: Vec<_> = t.iter().zip(y).map(|(&t, y)| [y, 1e6 * t]).collect();
    let k = interpolation_knots(3, &t, 0, 0).unwrap();
    let found = interpolate_control_points(&k, &t, &rows, &[], &[]);
    assert!(
        matches!(found, Err(FitError::NotInterpolated { limit, .. })
            if limit == INTERPOLATION_RESIDUAL_MAX),
        "{found:?}"
    );
}

#[test]
fn an_end_derivative_sets_the_limit_like_one_at_the_start() {
    // Every value is 0, so only the control point that the derivative fixes
    // gives the limit a size.
    let t = [0.0, 1.0, 2.5, 3.0, 4.0];
    let y = column(&[0.0; 5]);
    for (start, end) in [(1, 0), (0, 1)] {
        let k = interpolation_knots(3, &t, start, end).unwrap();
        let (start, end) = (&[[1.0]][..start], &[[1.0]][..end]);
        let found = interpolate_control_points(&k, &t, &y, start, end);
        assert!(found.is_ok(), "{found:?}");
    }
}

#[test]
fn a_residual_too_large_to_measure_is_an_overflow() {
    // The Bezier points through 0, y, -y, 0 at thirds are 0, 4.5 y, -4.5 y,
    // 0, so a control point and a row can be 5.5 y apart.
    let t = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0];
    let k = interpolation_knots(3, &t, 0, 0).unwrap();
    let fit = |y: f64| {
        let rows = column(&[0.0, y, -y, 0.0]);
        let end = EndCondition::Fixed {
            position: [0.0],
            derivatives: &[],
        };
        (
            interpolate_control_points(&k, &t, &rows, &[], &[]),
            least_squares_control_points(&k, &t, &rows, end, end),
        )
    };
    let (interpolated, solved) = fit(3.5e307);
    assert!(solved.is_ok());
    assert_eq!(interpolated, Err(FitError::Overflow));
    let (interpolated, solved) = fit(3e307);
    assert_eq!(interpolated, solved);
    assert!(solved.is_ok());
}

#[test]
fn the_limit_follows_each_column_whatever_the_size_and_place() {
    // All y are 0 but for the start tangent, whose control point sets the
    // limit for y.
    let t = [0.0, 1.0, 2.5, 3.0, 4.0];
    for shift in [0.0, 1e6] {
        for scale in [1e-6, 1.0, 1e6] {
            let points: Vec<Point3> = t
                .iter()
                .map(|t| Point3::new(t * scale + shift, shift, 0.0))
                .collect();
            let tangent = Vector3::new(scale, scale, 0.0);
            let curve = interpolate_curve(3, &t, &points, &[tangent], &[]).unwrap();
            assert!(
                curve
                    .control_points()
                    .iter()
                    .all(|c| c.z.to_bits() == 0.0f64.to_bits())
            );
            let found = curve.derivatives(0.0, 1).unwrap().get(1).unwrap();
            let tol = 32.0 * EPS * 3.0 * (shift + 10.0 * scale);
            assert!((found.x - scale).abs() <= tol && (found.y - scale).abs() <= tol);
        }
    }
}

#[test]
fn errors_say_what_is_wrong() {
    for (error, text) in [
        (
            FitError::NonFiniteParameter { index: 3 },
            "parameter 3 is not finite",
        ),
        (
            FitError::RepeatedParameter { index: 3 },
            "parameter 3 equals the one before it",
        ),
        (
            FitError::TooFewConditions {
                count: 3,
                needed: 4,
            },
            "3 points and derivatives are too few; the degree needs 4",
        ),
        (
            FitError::ConditionCountMismatch {
                expected: 5,
                found: 4,
            },
            "the knots need 5 points and derivatives, found 4",
        ),
        (
            FitError::EndParameterMismatch {
                parameter: 0.5,
                knot: 0.0,
            },
            "the parameters must start and end where the knots do, \
             but one end is at 0.5 and its knot at 0",
        ),
        (
            FitError::NotInterpolated {
                index: 2,
                residual: 0.5,
                limit: 0.25,
            },
            "the curve misses row 2 by 0.5, more than 0.25",
        ),
    ] {
        assert_eq!(error.to_string(), text);
    }
}
