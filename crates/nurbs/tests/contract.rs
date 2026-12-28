//! The shared contract checks from `shape-checks`, run on NURBS curves in
//! model space and in parameter space, at sizes from a micrometre to ten
//! metres and parameter scales from 1e-3 to 1e3, with breaks of every
//! multiplicity.

use geometry::{
    BoundingBox, Curve, Curve2, CurveDerivatives, GeometryError, ParameterRange, Point2, Point3,
    Side, Vector3,
};
use rcad_nurbs::{KnotVector, NurbsCurve, NurbsCurve2};
use shape_checks::{check_curve, curve_fault};
use std::any::Any;

/// Shape size and parameter scale, as in the shape-checks spline tests.
const SIZES: [(f64, f64); 7] = [
    (1.0, 1.0),
    (1e-3, 1.0),
    (1e4, 1.0),
    (1.0, 1e-3),
    (1.0, 1e3),
    (1e-3, 1e3),
    (1e4, 1e-3),
];

/// Orders checked against finite differences. Rational derivatives never
/// vanish, so each of these is a real check, not a comparison of zeros.
///
/// Higher orders are checked against closed forms in `derivatives.rs`. Here,
/// from order 8, a finite difference on the short pieces of the cubic below
/// is less accurate than the derivative it checks: at `u = 1.75 - ulp`,
/// `C^(8)` is within 1.5e-15 of exact rational arithmetic on the same data,
/// while the difference is off by 1.8e-7 of it and the checks allow 1.6e-7.
const ORDER: usize = 6;

/// A shape defined on unit sizes: degree, knots, points and weights.
struct Design {
    degree: usize,
    knots: Vec<f64>,
    points: Vec<[f64; 3]>,
    weights: Vec<f64>,
}

fn designs() -> Vec<Design> {
    let half = (1.0f64).tan();
    vec![
        // The exact rational arc of 2 rad.
        Design {
            degree: 2,
            knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            points: vec![
                [1.0, 0.0, 0.0],
                [1.0, half, 0.0],
                [2.0f64.cos(), 2.0f64.sin(), 0.0],
            ],
            weights: vec![1.0, 1.0f64.cos(), 1.0],
        },
        // A rational cubic with interior knots of multiplicity 1, 2 and 3.
        Design {
            degree: 3,
            knots: vec![
                0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.75, 1.75, 1.75, 2.0, 2.0, 2.0, 2.0,
            ],
            points: vec![
                [0.0, 0.0, 0.0],
                [0.3, 0.8, 0.1],
                [0.9, 1.0, -0.2],
                [1.2, 0.4, 0.3],
                [1.5, -0.3, 0.6],
                [1.6, 0.2, 0.2],
                [1.9, 0.7, -0.1],
                [2.2, 0.5, 0.0],
                [2.5, 0.0, 0.4],
                [2.6, -0.5, 0.2],
            ],
            weights: vec![1.0, 2.0, 0.5, 1.5, 0.8, 3.0, 1.0, 0.6, 2.2, 1.0],
        },
        // A rational quintic, interior knots of multiplicity 1 and 4.
        Design {
            degree: 5,
            knots: vec![
                0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5,
            ],
            points: vec![
                [0.0, 0.0, 0.0],
                [0.2, 0.5, 0.0],
                [0.5, 0.7, 0.3],
                [0.8, 0.6, 0.5],
                [1.0, 0.2, 0.4],
                [1.1, -0.2, 0.1],
                [1.3, -0.4, -0.2],
                [1.5, -0.1, -0.3],
                [1.6, 0.3, 0.0],
                [1.8, 0.5, 0.2],
                [2.0, 0.4, 0.1],
            ],
            weights: vec![1.0, 0.7, 1.4, 2.0, 0.9, 1.0, 1.3, 0.5, 1.1, 1.6, 1.0],
        },
    ]
}

fn build(d: &Design, size: f64, param: f64) -> NurbsCurve {
    NurbsCurve::new(
        KnotVector::new(d.degree, d.knots.iter().map(|k| k * param).collect()).unwrap(),
        d.points
            .iter()
            .map(|p| Point3::new(p[0] * size, p[1] * size, p[2] * size))
            .collect(),
        d.weights.clone(),
    )
    .unwrap()
}

fn build2(d: &Design, size: f64, param: f64) -> NurbsCurve2 {
    NurbsCurve2::new(
        KnotVector::new(d.degree, d.knots.iter().map(|k| k * param).collect()).unwrap(),
        d.points
            .iter()
            .map(|p| Point2::new(p[0] * size, p[1] * size))
            .collect(),
        d.weights.clone(),
    )
    .unwrap()
}

#[test]
fn nurbs_curves_meet_the_curve_contract_at_any_size() {
    for d in designs() {
        for (size, param) in SIZES {
            let c = build(&d, size, param);
            // The box is the control points' box, which the curve need not
            // reach: allow the whole shape's extent.
            check_curve(&c, ORDER, 3.0 * size);
        }
    }
}

#[test]
fn nurbs_p_curves_meet_the_curve_contract_at_any_size() {
    for d in designs() {
        for (size, param) in SIZES {
            let c = build2(&d, size, param);
            check_curve(&Flat(&c), ORDER, 3.0 * size);
        }
    }
}

#[test]
fn a_curve_that_hid_its_breaks_would_fail_the_checks() {
    // The checks find the jump at an unlisted knot, so passing above means
    // the breaks were listed and the one-sided limits were right.
    let d = &designs()[1];
    for (size, param) in SIZES {
        let c = build(d, size, param);
        assert!(
            curve_fault(&Unbroken(&c), ORDER, 3.0 * size).is_some(),
            "size {size} param {param}"
        );
    }
}

#[test]
fn the_box_holds_the_control_points_and_no_more() {
    for d in designs() {
        let c = build(&d, 2.0, 1.0);
        let b = c.bounding_box().unwrap();
        let pts = c.control_points();
        for p in pts {
            assert!(b.contains(*p));
        }
        let lo = |f: fn(&Point3) -> f64| pts.iter().map(f).fold(f64::MAX, f64::min);
        let hi = |f: fn(&Point3) -> f64| pts.iter().map(f).fold(f64::MIN, f64::max);
        assert_eq!(b.min(), Point3::new(lo(|p| p.x), lo(|p| p.y), lo(|p| p.z)));
        assert_eq!(b.max(), Point3::new(hi(|p| p.x), hi(|p| p.y), hi(|p| p.z)));
    }
}

/// Lifts a 2D curve to `z = 0`, so that the checks every `Curve` must pass
/// run on it. Its box is the control points' box, as `NurbsCurve` has.
struct Flat<'a>(&'a NurbsCurve2);

fn lift(d: geometry::Curve2Derivatives, order: usize) -> Result<CurveDerivatives, GeometryError> {
    let point = Point3::new(d.point().u, d.point().v, 0.0);
    CurveDerivatives::from_fn(point, order, |k| {
        d.get(k)
            .map_or(Vector3::new(f64::NAN, f64::NAN, f64::NAN), |v| {
                Vector3::new(v.u, v.v, 0.0)
            })
    })
}

impl Curve for Flat<'_> {
    fn moved(
        &self,
        _: &geometry::RigidTransform,
    ) -> Result<std::sync::Arc<dyn geometry::Curve + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not moved in this test")
    }

    // It borrows, so it can't be `self`. No record, as for any unknown shape.
    fn as_any(&self) -> &dyn Any {
        &()
    }

    fn domain(&self) -> ParameterRange {
        Curve2::domain(self.0)
    }

    fn evaluate(&self, t: f64) -> Result<Point3, GeometryError> {
        Curve2::evaluate(self.0, t).map(|p| Point3::new(p.u, p.v, 0.0))
    }

    fn derivatives(&self, t: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        lift(Curve2::derivatives(self.0, t, order)?, order)
    }

    fn derivatives_from(
        &self,
        t: f64,
        order: usize,
        side: Side,
    ) -> Result<CurveDerivatives, GeometryError> {
        lift(Curve2::derivatives_from(self.0, t, order, side)?, order)
    }

    fn breaks(&self) -> Vec<f64> {
        Curve2::breaks(self.0)
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        let lift = |p: &Point2| Point3::new(p.u, p.v, 0.0);
        let pts = self.0.control_points();
        pts.iter().try_fold(
            BoundingBox::from_corners(lift(&pts[0]), lift(&pts[0]))?,
            |b, p| Ok(b.union(BoundingBox::from_corners(lift(p), lift(p))?)),
        )
    }

    fn restricted(
        &self,
        _: geometry::ParameterRange,
        _: numeric::Tolerance,
    ) -> Result<std::sync::Arc<dyn Curve + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

/// A curve that reports no breaks and evaluates every derivative from the
/// `After` side.
struct Unbroken<'a>(&'a NurbsCurve);

impl Curve for Unbroken<'_> {
    fn moved(
        &self,
        _: &geometry::RigidTransform,
    ) -> Result<std::sync::Arc<dyn geometry::Curve + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not moved in this test")
    }

    // It borrows, so it can't be `self`. No record, as for any unknown shape.
    fn as_any(&self) -> &dyn Any {
        &()
    }

    fn domain(&self) -> ParameterRange {
        self.0.domain()
    }

    fn evaluate(&self, u: f64) -> Result<Point3, GeometryError> {
        self.0.evaluate(u)
    }

    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        self.0.derivatives(u, order)
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        self.0.bounding_box()
    }

    fn restricted(
        &self,
        _: geometry::ParameterRange,
        _: numeric::Tolerance,
    ) -> Result<std::sync::Arc<dyn Curve + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not restricted in this test")
    }
}
