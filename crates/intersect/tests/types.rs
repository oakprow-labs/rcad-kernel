//! The result types: how they are built and read.

use crate::fixtures::{self, exact_curve, line};
use geometry::{Point2, Point3};
use rcad_intersect::{
    Contact, CurveParameter, Facing, IntersectionPoint, PointKind, SurfaceIntersection,
};

#[test]
fn two_empty_lists_are_an_empty_result() {
    let result = SurfaceIntersection::from_parts(vec![], vec![]);
    assert!(result.is_empty());
    assert!(result.curves().is_empty() && result.points().is_empty());
}

#[test]
fn a_list_that_is_not_empty_makes_a_found_result() {
    let case = fixtures::plane_plane_line();
    assert!(!case.result.is_empty());
    assert_eq!(case.result.curves().len(), 1);
    assert!(case.result.points().is_empty());
    let case = fixtures::plane_cylinder_isolated_point();
    assert!(case.result.curves().is_empty());
    assert_eq!(case.result.points().len(), 1);
}

#[test]
fn curves_and_points_can_come_together() {
    let case = fixtures::cylinder_cylinder_lens();
    assert_eq!(case.result.curves().len(), 2);
    assert_eq!(case.result.points().len(), 2);
}

#[test]
fn a_coincident_result_has_no_curves_and_no_points() {
    let result = SurfaceIntersection::coincident(Facing::Opposite, 0.25);
    assert!(!result.is_empty());
    assert!(result.curves().is_empty() && result.points().is_empty());
    match result {
        SurfaceIntersection::Coincident {
            facing, deviation, ..
        } => {
            assert_eq!(facing, Facing::Opposite);
            assert_eq!(deviation, 0.25);
        }
        other => panic!("not coincident: {other:?}"),
    }
}

#[test]
fn a_curve_is_transversal_until_told_otherwise() {
    let case = fixtures::plane_plane_line();
    assert_eq!(case.result.curves()[0].contact, Contact::Transversal);
    let first = fixtures::plane_cylinder_touching_line();
    assert_eq!(first.result.curves()[0].contact, Contact::Tangent);
}

#[test]
fn a_curve_record_keeps_what_it_was_given() {
    let case = fixtures::plane_cylinder_circle(0.0);
    let curve = &case.result.curves()[0];
    assert!(curve.closed);
    assert_eq!(curve.error, 0.0);
    assert_eq!(curve.curve.domain(), curve.pcurve_first.domain());
    assert_eq!(curve.curve.domain(), curve.pcurve_second.domain());
}

#[test]
fn a_curve_record_prints_without_its_trait_objects() {
    let case = fixtures::plane_plane_line();
    let text = format!("{:?}", case.result.curves()[0]);
    assert!(
        text.contains("IntersectionCurve") && text.contains("closed: false"),
        "{text}"
    );
}

#[test]
fn a_clone_of_a_result_is_the_same_curves() {
    let case = fixtures::plane_cylinder_two_lines();
    let copy = case.result.clone();
    assert_eq!(copy.curves().len(), 2);
    assert!(std::sync::Arc::ptr_eq(
        &copy.curves()[0].curve,
        &case.result.curves()[0].curve
    ));
}

#[test]
fn an_isolated_point_is_on_no_curve_and_a_crossing_is_on_its_curves() {
    let at = Point3::new(1.0, 2.0, 3.0);
    let (a, b) = (Point2::new(0.0, 1.0), Point2::new(2.0, 3.0));
    let alone = IntersectionPoint::isolated(at, a, b);
    assert_eq!(alone.kind, PointKind::Isolated);
    assert!(alone.on_curves.is_empty());
    assert_eq!((alone.point, alone.uv_first, alone.uv_second), (at, a, b));
    let on = vec![CurveParameter::new(0, 0.5), CurveParameter::new(3, 1.5)];
    let crossing = IntersectionPoint::crossing(at, a, b, on.clone());
    assert_eq!(crossing.kind, PointKind::Crossing);
    assert_eq!(crossing.on_curves, on);
    assert_eq!((on[1].curve, on[1].parameter), (3, 1.5));
}

#[test]
fn a_record_can_be_built_wrong_for_the_checker_to_find() {
    let case = fixtures::plane_plane_line();
    let mut curve = exact_curve(
        line([0.0, -10.0, 0.0], [0.0, 1.0, 0.0], 20.0),
        case.first.as_ref(),
        case.second.as_ref(),
        false,
    );
    curve.error = -1.0;
    curve.closed = true;
    assert_eq!((curve.error, curve.closed), (-1.0, true));
}
