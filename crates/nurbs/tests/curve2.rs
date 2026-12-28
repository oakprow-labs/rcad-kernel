//! `NurbsCurve2`, the p-curve: the same checks and evaluation as
//! `NurbsCurve`, in the (u, v) parameter space.

use geometry::{Curve, Curve2, Point2, Point3};
use rcad_nurbs::{KnotVector, NurbsCurve, NurbsCurve2, NurbsError};

fn knots(degree: usize, k: &[f64]) -> KnotVector {
    KnotVector::new(degree, k.to_vec()).unwrap()
}

#[test]
fn construction_checks_counts() {
    let k = knots(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
    let p = |n: usize| vec![Point2::new(0.0, 0.0); n];
    assert!(NurbsCurve2::new(k.clone(), p(3), vec![1.0; 3]).is_ok());
    for n in [2, 4] {
        assert_eq!(
            NurbsCurve2::new(k.clone(), p(n), vec![1.0; 3]),
            Err(NurbsError::ControlPointCountMismatch {
                expected: 3,
                found: n
            })
        );
        assert_eq!(
            NurbsCurve2::new(k.clone(), p(3), vec![1.0; n]),
            Err(NurbsError::WeightCountMismatch {
                expected: 3,
                found: n
            })
        );
    }
}

#[test]
fn weights_must_be_strictly_positive_and_finite() {
    let make = |w: f64| {
        NurbsCurve2::new(
            knots(1, &[0.0, 0.0, 1.0, 1.0]),
            vec![Point2::new(0.0, 0.0), Point2::new(1.0, 1.0)],
            vec![1.0, w],
        )
    };
    assert!(make(f64::MIN_POSITIVE).is_ok());
    assert!(make(f64::from_bits(1)).is_ok());
    for bad in [0.0, -0.0, -f64::MIN_POSITIVE, f64::NAN, f64::INFINITY] {
        assert!(
            matches!(make(bad), Err(NurbsError::InvalidWeight { index: 1, .. })),
            "{bad}"
        );
    }
}

#[test]
fn control_points_must_be_finite() {
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for p in [Point2::new(bad, 0.0), Point2::new(0.0, bad)] {
            assert_eq!(
                NurbsCurve2::new(
                    knots(1, &[0.0, 0.0, 1.0, 1.0]),
                    vec![Point2::new(0.0, 0.0), p],
                    vec![1.0, 1.0],
                ),
                Err(NurbsError::NonFinitePoint { index: 1 })
            );
        }
    }
}

#[test]
fn accessors_return_what_was_given_exactly() {
    let pts = vec![Point2::new(0.1, 0.2), Point2::new(1e-300, 1e300)];
    let c = NurbsCurve2::new(knots(1, &[3.0, 3.0, 4.5, 4.5]), pts.clone(), vec![0.3, 7.0]).unwrap();
    assert_eq!(c.control_points(), pts.as_slice());
    assert_eq!(c.weights(), &[0.3, 7.0]);
    assert_eq!(c.degree(), 1);
    assert_eq!(c.knots().as_slice(), &[3.0, 3.0, 4.5, 4.5]);
    assert_eq!((c.domain().start(), c.domain().end()), (3.0, 4.5));
    assert_eq!(Curve2::domain(&c), c.domain());
}

#[test]
fn points_and_derivatives_match_the_model_space_curve_bit_for_bit() {
    // Both types share one evaluator, so the same data gives the same bits.
    let k = knots(3, &[0.0, 0.0, 0.0, 0.0, 0.3, 0.3, 1.0, 1.0, 1.0, 1.0]);
    let xy = [
        (0.0, 0.0),
        (1.0, 2.0),
        (2.5, -1.0),
        (3.0, 0.5),
        (4.0, 0.0),
        (5.0, 1.0),
    ];
    let w = vec![1.0, 0.4, 2.0, 1.3, 0.9, 1.0];
    let c3 = NurbsCurve::new(
        k.clone(),
        xy.iter().map(|&(x, y)| Point3::new(x, y, 0.0)).collect(),
        w.clone(),
    )
    .unwrap();
    let c2 = NurbsCurve2::new(k, xy.iter().map(|&(x, y)| Point2::new(x, y)).collect(), w).unwrap();
    assert_eq!(c2.breaks(), vec![0.3]);
    for i in 0..=20 {
        let u = f64::from(i) / 20.0;
        let p3 = c3.point_at(u).unwrap();
        let p2 = c2.point_at(u).unwrap();
        assert_eq!((p3.x, p3.y), (p2.u, p2.v));
        let d3 = c3.derivatives(u, 6).unwrap();
        let d2 = c2.derivatives(u, 6).unwrap();
        for k in 1..=6 {
            let (a, b) = (d3.get(k).unwrap(), d2.get(k).unwrap());
            assert_eq!((a.x, a.y, a.z), (b.u, b.v, 0.0));
        }
    }
}

#[test]
fn evaluation_outside_the_domain_is_an_error() {
    let c = NurbsCurve2::new(
        knots(1, &[0.0, 0.0, 1.0, 1.0]),
        vec![Point2::new(0.0, 0.0), Point2::new(1.0, 1.0)],
        vec![1.0, 1.0],
    )
    .unwrap();
    for u in [0.0f64.next_down(), 1.0f64.next_up(), f64::NAN] {
        assert!(matches!(
            c.point_at(u),
            Err(NurbsError::ParameterOutOfDomain { .. })
        ));
    }
    assert_eq!(c.point_at(0.0).unwrap(), Point2::new(0.0, 0.0));
    assert_eq!(c.point_at(1.0).unwrap(), Point2::new(1.0, 1.0));
}
