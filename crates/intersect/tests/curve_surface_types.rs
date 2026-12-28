//! The types of a curve and surface result, and the errors, through the
//! public API alone.

use crate::fixtures::{cylinder, frame, tol};
use geometry::{Cone, GeometryError, Line, ParameterRange, Plane, Point2, Point3, Sphere, Vector3};
use rcad_intersect::{
    Contact, CurveSurfaceIntersection, CurveSurfacePoint, IntersectError, intersect_curve_surface,
    intersect_surfaces,
};
use std::error::Error;

fn a_point(parameter: f64) -> CurveSurfacePoint {
    CurveSurfacePoint::new(
        Point3::new(parameter, 0.0, 0.0),
        parameter,
        Point2::new(1.0, 2.0),
        Contact::Transversal,
    )
}

#[test]
fn no_points_is_an_empty_result() {
    let result = CurveSurfaceIntersection::from_points(vec![]);
    assert!(result.is_empty());
    assert!(result.points().is_empty());
}

#[test]
fn points_make_a_result_that_lists_them() {
    let result = CurveSurfaceIntersection::from_points(vec![a_point(1.0), a_point(2.0)]);
    assert!(!result.is_empty());
    assert_eq!(result.points(), &[a_point(1.0), a_point(2.0)]);
}

#[test]
fn a_curve_lying_in_the_surface_has_no_points() {
    let result = CurveSurfaceIntersection::lies_in(0.5);
    assert!(!result.is_empty());
    assert!(result.points().is_empty());
    assert!(matches!(
        result,
        CurveSurfaceIntersection::LiesIn { deviation, .. } if deviation == 0.5
    ));
}

#[test]
fn a_point_keeps_what_it_was_built_with() {
    let p = a_point(3.0);
    assert_eq!(p.parameter, 3.0);
    assert_eq!(p.uv, Point2::new(1.0, 2.0));
    assert_eq!(p.contact, Contact::Transversal);
}

#[test]
fn a_geometry_error_converts_and_is_the_source() {
    let error = IntersectError::from(GeometryError::Overflow);
    assert_eq!(error, IntersectError::Geometry(GeometryError::Overflow));
    assert!(error.source().is_some());
    assert!(error.to_string().contains("geometry"), "{error}");
    assert!(IntersectError::UnsupportedCurve.source().is_none());
    assert!(!IntersectError::UnsupportedSurface.to_string().is_empty());
}

#[test]
fn a_touch_says_where_it_is() {
    // The pair touches at the origin: a radius of 1 about z, moved off by 1,
    // and one of 2 about x on the other side.
    let up = frame([0.0, -1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let along = frame([0.0, 2.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let turn = ParameterRange::FULL_TURN;
    let (a, b) = (
        cylinder(up, 1.0, turn, (-5.0, 5.0)),
        cylinder(along, 2.0, turn, (-5.0, 5.0)),
    );
    let error = intersect_surfaces(&a, &b, tol()).unwrap_err();
    let IntersectError::SingularIntersection { point, .. } = error else {
        panic!("{error:?}");
    };
    assert!(
        (point - Point3::new(0.0, 0.0, 0.0)).length() < 1e-12,
        "{point:?}"
    );
    assert!(error.source().is_none());
    assert!(error.to_string().contains("touch"), "{error}");
}

fn a_line() -> Line {
    Line::new(
        Point3::new(0.0, 0.0, 1.0),
        Vector3::new(0.0, 0.0, -1.0),
        ParameterRange::new(0.0, 2.0).unwrap(),
        tol(),
    )
    .unwrap()
}

#[test]
fn a_surface_that_is_not_a_plane_or_cylinder_is_unsupported() {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let half = ParameterRange::new(-1.0, 1.0).unwrap();
    let sphere = Sphere::new(f, 1.0, ParameterRange::FULL_TURN, half, tol()).unwrap();
    let result = intersect_curve_surface(&a_line(), &sphere, tol());
    assert_eq!(result.unwrap_err(), IntersectError::UnsupportedSurface);
    let up = ParameterRange::new(0.0, 1.0).unwrap();
    let cone = Cone::new(f, 0.5, 1.0, ParameterRange::FULL_TURN, up, tol()).unwrap();
    let result = intersect_curve_surface(&a_line(), &cone, tol());
    assert_eq!(result.unwrap_err(), IntersectError::UnsupportedSurface);
}

/// A spline is supported too, with a plane and with a cylinder. This curve is of a kind the
/// solver does not know.
#[test]
fn a_curve_that_is_not_a_line_circle_or_ellipse_is_unsupported() {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let big = ParameterRange::new(-10.0, 10.0).unwrap();
    let plane = Plane::new(f, big, big, tol()).unwrap();
    let curve = crate::fixtures::UnevaluableCurve(std::sync::Arc::new(a_line()));
    let result = intersect_curve_surface(&curve, &plane, tol());
    assert_eq!(result.unwrap_err(), IntersectError::UnsupportedCurve);
}

#[test]
fn a_spent_budget_names_both_of_its_causes() {
    let knots = nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![Point3::new(0.0, 0.0, -1e15), Point3::new(0.0, 0.0, 2e15)];
    let line = nurbs::NurbsCurve::new(knots, points, vec![1.0; 2]).unwrap();
    let plane = crate::curve_roots::level_plane(0.0, 1.0);
    let error = intersect_curve_surface(&line, &plane, tol()).unwrap_err();
    assert!(matches!(error, IntersectError::BudgetExceeded { .. }));
    let text = error.to_string();
    assert!(
        text.contains("step") && text.contains("precision"),
        "{text}"
    );
    assert!(error.source().is_none());
}
