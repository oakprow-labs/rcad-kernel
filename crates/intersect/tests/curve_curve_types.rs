//! The types of a curve with curve result, and what is refused.

use crate::curve_curve_support::{binary, can, floor, round, segment};
use crate::curve_roots::{BINARY, JUST_UNDER, level_plane};
use crate::fixtures::{frame, range, tol};
use geometry::{Curve, ParameterRange, Point3, Sphere, Surface};
use intersect::{
    Contact, CurveCurveIntersection, CurveCurvePoint, CurveOverlap, IntersectError,
    intersect_curve_curve,
};
use nurbs::NurbsCurve;

#[test]
fn no_points_and_no_stretches_is_an_empty_result() {
    let result = CurveCurveIntersection::from_parts(vec![], vec![]);
    assert!(result.is_empty());
    assert!(result.points().is_empty());
    assert!(result.overlaps().is_empty());
}

#[test]
fn a_result_lists_its_points_and_stretches() {
    let point = CurveCurvePoint::new(Point3::new(1.0, 0.0, 0.0), 1.0, 2.0, Contact::Tangent);
    let stretch = CurveOverlap::new(range(0.0, 1.0), range(2.0, 3.0), false);
    for (points, overlaps) in [
        (vec![point.clone()], vec![]),
        (vec![], vec![stretch.clone()]),
    ] {
        let result = CurveCurveIntersection::from_parts(points.clone(), overlaps.clone());
        assert!(!result.is_empty());
        assert_eq!(result.points(), &points[..]);
        assert_eq!(result.overlaps(), &overlaps[..]);
    }
    assert_eq!((point.parameter_first, point.parameter_second), (1.0, 2.0));
    assert_eq!(point.contact, Contact::Tangent);
    assert_eq!(stretch.range_first, range(0.0, 1.0));
    assert_eq!(stretch.range_second, range(2.0, 3.0));
    assert!(!stretch.same_direction);
}

fn refused(a: &dyn Curve, b: &dyn Curve, on: &dyn Surface) -> IntersectError {
    let first = intersect_curve_curve(a, b, on, binary()).unwrap_err();
    let second = intersect_curve_curve(b, a, on, binary()).unwrap_err();
    assert_eq!(first, second);
    first
}

#[test]
fn a_curve_off_the_surface_is_refused() {
    let base = round(0.0, 0.0, 8.0);
    let lifted = |height: f64| segment([0.0, 0.0, height], [10.0, 0.0, height]);
    for height in [JUST_UNDER, -JUST_UNDER] {
        let found = intersect_curve_curve(&base, &lifted(height), &floor(), binary()).unwrap();
        assert_eq!(found.points().len(), 1, "{found:?}");
    }
    for height in [BINARY, -BINARY, 3.0] {
        let error = refused(&base, &lifted(height), &floor());
        assert_eq!(error, IntersectError::CurveNotOnSurface);
    }
    let error = refused(&base, &base, &level_plane(2.0, 100.0));
    assert_eq!(error, IntersectError::CurveNotOnSurface);
    let error = refused(&base, &round(0.0, 0.0, 7.0), &can());
    assert_eq!(error, IntersectError::CurveNotOnSurface);
    assert!(error.to_string().contains("surface"), "{error}");
}

/// A line through the surface is near it in one place, and is not on it.
#[test]
fn a_curve_through_the_surface_is_refused() {
    let base = round(0.0, 0.0, 8.0);
    let through = segment([0.0, 0.0, -1.0], [10.0, 0.0, 1.0]);
    let error = refused(&base, &through, &floor());
    assert_eq!(error, IntersectError::CurveNotOnSurface);
}

#[test]
fn a_spline_is_not_solved_yet() {
    let line = segment([0.0; 3], [10.0, 0.0, 0.0]);
    let spline = NurbsCurve::from_line(&line).unwrap();
    let other = segment([5.0, -5.0, 0.0], [5.0, 5.0, 0.0]);
    let error = refused(&spline, &other, &floor());
    assert_eq!(error, IntersectError::UnsupportedCurve);
}

#[test]
fn a_surface_other_than_a_plane_or_a_cylinder_is_refused() {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let latitude = ParameterRange::new(-1.0, 1.0).unwrap();
    let ball = Sphere::new(f, 8.0, ParameterRange::FULL_TURN, latitude, tol()).unwrap();
    let base = round(0.0, 0.0, 8.0);
    let error = refused(&base, &base, &ball);
    assert_eq!(error, IntersectError::UnsupportedSurface);
}
