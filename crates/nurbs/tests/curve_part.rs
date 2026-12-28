//! `Curve::restricted` and `Curve2::restricted` on splines: the same curve at the same
//! parameters. A range equal to the domain inserts no knot, so it matches the
//! original bit for bit; inside, the oracle is the original at equal
//! parameters to within rounding.

use geometry::{Curve, Curve2, GeometryError, ParameterRange, Point2, Point3};
use numeric::Tolerance;
use rcad_nurbs::{KnotVector, NurbsCurve, NurbsCurve2};

/// The rounding allowed between two ways to the same point, for a curve of
/// unit size, as in `split_restrict`.
const POINT: f64 = 1e-13;

fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

fn tol() -> Tolerance {
    Tolerance::default()
}

const KNOTS: [f64; 10] = [0.0, 0.0, 0.0, 0.0, 1.0, 2.5, 4.0, 4.0, 4.0, 4.0];

fn curve() -> NurbsCurve {
    let points = [
        [0.0, 0.0, 0.0],
        [1.0, 2.0, 0.5],
        [2.0, -1.0, 1.0],
        [3.5, 1.0, -0.5],
        [4.0, 0.0, 2.0],
        [5.0, 2.0, 1.0],
    ];
    NurbsCurve::new(
        KnotVector::new(3, KNOTS.to_vec()).unwrap(),
        points
            .iter()
            .map(|&[x, y, z]| Point3::new(x, y, z))
            .collect(),
        vec![1.0, 2.0, 0.5, 1.5, 1.0, 3.0],
    )
    .unwrap()
}

fn curve2() -> NurbsCurve2 {
    let points = [
        [0.0, 0.0],
        [1.0, 2.0],
        [2.0, -1.0],
        [3.5, 1.0],
        [4.0, 0.0],
        [5.0, 2.0],
    ];
    NurbsCurve2::new(
        KnotVector::new(3, KNOTS.to_vec()).unwrap(),
        points.iter().map(|&[u, v]| Point2::new(u, v)).collect(),
        vec![1.0, 2.0, 0.5, 1.5, 1.0, 3.0],
    )
    .unwrap()
}

fn samples(r: ParameterRange) -> Vec<f64> {
    let mut u: Vec<f64> = (0..33)
        .map(|i| r.start() + r.length() * i as f64 / 32.0)
        .collect();
    u[0] = r.start();
    u[32] = r.end();
    u
}

fn assert_near(a: Point3, b: Point3, at: f64) {
    assert!((a - b).length() < POINT, "at {at}: {a:?} vs {b:?}");
}

#[test]
fn a_range_equal_to_the_domain_matches_bit_for_bit() {
    let c = curve();
    let part = c.restricted(c.domain(), tol()).unwrap();
    assert_eq!(part.domain(), c.domain());
    for u in samples(c.domain()) {
        assert_eq!(part.evaluate(u), c.evaluate(u), "at {u}");
        assert_eq!(part.derivatives(u, 2), c.derivatives(u, 2), "at {u}");
    }
    let c2 = curve2();
    let part2 = c2.restricted(c2.domain()).unwrap();
    for t in samples(c2.domain()) {
        assert_eq!(part2.evaluate(t), c2.evaluate(t), "at {t}");
    }
}

#[test]
fn parts_agree_with_the_original_across_and_between_knots() {
    let c = curve();
    for r in [
        range(0.0, 1.0),
        range(1.0, 2.5),
        range(0.5, 3.0),
        range(2.5, 4.0),
        range(1.25, 1.75),
    ] {
        let part = c.restricted(r, tol()).unwrap();
        assert_eq!(part.domain(), r);
        for u in samples(r) {
            assert_near(part.evaluate(u).unwrap(), c.evaluate(u).unwrap(), u);
        }
        assert_eq!(part.evaluate(r.start()), c.evaluate(r.start()));
    }
}

#[test]
fn a_pcurve_part_agrees_with_the_original() {
    let c = curve2();
    for r in [range(0.0, 1.0), range(0.5, 3.0), range(2.5, 4.0)] {
        let part = c.restricted(r).unwrap();
        assert_eq!(part.domain(), r);
        for t in samples(r) {
            let (a, b) = (part.evaluate(t).unwrap(), c.evaluate(t).unwrap());
            assert!(
                (a.u - b.u).abs() < POINT && (a.v - b.v).abs() < POINT,
                "at {t}"
            );
        }
    }
}

#[test]
fn an_end_one_ulp_outside_the_domain_is_an_error_naming_that_end() {
    let (c, c2) = (curve(), curve2());
    let d = c.domain();
    let below = d.start().next_down();
    let above = d.end().next_up();
    assert_eq!(
        c.restricted(range(below, 1.0), tol()).err(),
        Some(GeometryError::ParameterOutOfDomain {
            parameter: below,
            domain: d
        })
    );
    assert_eq!(
        c.restricted(range(1.0, above), tol()).err(),
        Some(GeometryError::ParameterOutOfDomain {
            parameter: above,
            domain: d
        })
    );
    assert_eq!(
        c2.restricted(range(below, 1.0)).err(),
        Some(GeometryError::ParameterOutOfDomain {
            parameter: below,
            domain: d
        })
    );
    assert_eq!(
        c2.restricted(range(1.0, above)).err(),
        Some(GeometryError::ParameterOutOfDomain {
            parameter: above,
            domain: d
        })
    );
}

// Lengths are measured in mm, so only the 3D curve has a tolerance to meet.
// A straight spline from the origin to (1, 0, 0) over [0, 1]: the point
// inserted at `u` is `(1 - u) * 0 + u * 1`, exactly `u`, so the control
// polygon of a part from 0 is exactly its parameter length.
#[test]
fn a_length_of_exactly_the_tolerance_is_accepted_and_just_under_is_not() {
    let t = tol().linear();
    let line = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
        vec![1.0, 1.0],
    )
    .unwrap();
    assert!(line.restricted(range(0.0, t), tol()).is_ok());
    assert!(line.restricted(range(0.0, t.next_up()), tol()).is_ok());
    let under = t.next_down();
    assert_eq!(
        line.restricted(range(0.0, under), tol()).err(),
        Some(GeometryError::ExtentBelowTolerance { extent: under })
    );
}

#[test]
fn a_part_keeps_the_spline_type() {
    let (c, c2) = (curve(), curve2());
    let part = c.restricted(range(0.5, 3.0), tol()).unwrap();
    let spline = part.as_any().downcast_ref::<NurbsCurve>().unwrap();
    assert_eq!(spline, &c.restrict(range(0.5, 3.0)).unwrap());
    let part2 = c2.restricted(range(0.5, 3.0)).unwrap();
    let spline2 = part2.as_any().downcast_ref::<NurbsCurve2>().unwrap();
    assert_eq!(spline2, &c2.restrict(range(0.5, 3.0)).unwrap());
}

#[test]
fn a_part_of_a_part_is_a_part_of_the_original() {
    let c = curve();
    let twice = c
        .restricted(range(0.5, 3.5), tol())
        .unwrap()
        .restricted(range(1.25, 2.75), tol())
        .unwrap();
    assert_eq!(twice.domain(), range(1.25, 2.75));
    for u in samples(range(1.25, 2.75)) {
        assert_near(twice.evaluate(u).unwrap(), c.evaluate(u).unwrap(), u);
    }
}

// A closed spline has its two ends at one point, so the distance between the
// ends of a part says nothing about its length: the whole curve must pass.
#[test]
fn a_closed_spline_over_its_whole_domain_is_accepted() {
    let square = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0],
    ];
    let c = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0]).unwrap(),
        square
            .iter()
            .map(|&[x, y, z]| Point3::new(x, y, z))
            .collect(),
        vec![1.0; 5],
    )
    .unwrap();
    assert_eq!(c.evaluate(0.0), c.evaluate(3.0));
    let part = c.restricted(c.domain(), tol()).unwrap();
    for u in samples(c.domain()) {
        assert_eq!(part.evaluate(u), c.evaluate(u), "at {u}");
    }
}

// The control polygon is never shorter than the curve, so it is the length
// checked: a part is refused only where the curve is surely too short. Near
// u = 1 this curve moves more than 1 mm per unit of u.
#[test]
fn a_curved_part_is_measured_by_its_control_polygon() {
    let t = tol().linear();
    let c = curve();
    assert!(c.restricted(range(1.0, 1.0 + t), tol()).is_ok());
    let tiny = c.restricted(range(1.0, 1.0 + t / 4.0), tol());
    assert!(matches!(
        tiny,
        Err(GeometryError::ExtentBelowTolerance { extent }) if extent < t
    ));
}

// A p-curve's length is in the surface's parameters, not mm, so it has no
// floor: any range in the domain is a part.
#[test]
fn a_pcurve_part_has_no_length_floor() {
    let c2 = curve2();
    let r = range(1.0, 1.0f64.next_up());
    assert_eq!(c2.restricted(r).unwrap().domain(), r);
}

#[test]
fn weights_too_far_apart_to_store_are_an_overflow() {
    const SUB: f64 = 5e-324;
    let knots = KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.5, 1.0, 1.0]).unwrap();
    let weights = vec![SUB, 2.0 * SUB, 1.0, f64::MAX];
    let c = NurbsCurve::new(
        knots.clone(),
        (0..4)
            .map(|i| Point3::new(f64::from(i), f64::from(i), f64::from(i)))
            .collect(),
        weights.clone(),
    )
    .unwrap();
    assert_eq!(
        c.restricted(range(0.2, 1.0), tol()).err(),
        Some(GeometryError::Overflow)
    );
    let c2 = NurbsCurve2::new(
        knots,
        (0..4)
            .map(|i| Point2::new(f64::from(i), f64::from(i)))
            .collect(),
        weights,
    )
    .unwrap();
    assert_eq!(
        c2.restricted(range(0.2, 1.0)).err(),
        Some(GeometryError::Overflow)
    );
}

// The domain is checked before the weights, so an end outside is reported as
// such even where the weights would also fail.
#[test]
fn an_end_outside_is_reported_before_the_weights() {
    const SUB: f64 = 5e-324;
    let c = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.5, 1.0, 1.0]).unwrap(),
        (0..4)
            .map(|i| Point3::new(f64::from(i), 0.0, 0.0))
            .collect(),
        vec![SUB, 2.0 * SUB, 1.0, f64::MAX],
    )
    .unwrap();
    let above = 1.0f64.next_up();
    assert_eq!(
        c.restricted(range(0.2, above), tol()).err(),
        Some(GeometryError::ParameterOutOfDomain {
            parameter: above,
            domain: range(0.0, 1.0)
        })
    );
}

// `NurbsCurve::new` checks no length, so a spline shorter than the tolerance
// exists, and its whole domain is refused like any other range.
#[test]
fn a_spline_shorter_than_the_tolerance_is_refused_whole() {
    let t = tol().linear();
    let tiny = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![Point3::new(0.0, 0.0, 0.0), Point3::new(t / 2.0, 0.0, 0.0)],
        vec![1.0, 1.0],
    )
    .unwrap();
    assert_eq!(
        tiny.restricted(tiny.domain(), tol()).err(),
        Some(GeometryError::ExtentBelowTolerance { extent: t / 2.0 })
    );
}
