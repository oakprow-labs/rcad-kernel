//! The result types built and read through the public API alone, with tiny
//! hand-made geometry.

use geometry::{Line, Line2, ParameterRange, Point2, Point3, Vector2, Vector3};
use numeric::Tolerance;
use rcad_intersect::{
    Contact, CurveParameter, CurveSurfaceIntersection, Facing, IntersectError, IntersectionCurve,
    IntersectionPoint, PointKind, SurfaceIntersection,
};
use std::sync::Arc;

fn range(end: f64) -> ParameterRange {
    ParameterRange::new(0.0, end).unwrap()
}

fn curve(error: f64, closed: bool) -> IntersectionCurve {
    let line = Line::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 1.0, 0.0),
        range(4.0),
        Tolerance::default(),
    )
    .unwrap();
    let first = Line2::new(Point2::new(0.0, 0.0), Vector2::new(0.0, 1.0), range(4.0)).unwrap();
    let second = Line2::new(Point2::new(1.0, 0.0), Vector2::new(1.0, 0.0), range(4.0)).unwrap();
    IntersectionCurve::new(
        Arc::new(line),
        Arc::new(first),
        Arc::new(second),
        error,
        closed,
    )
}

fn crossing_point() -> IntersectionPoint {
    IntersectionPoint::crossing(
        Point3::new(0.0, 2.0, 0.0),
        Point2::new(0.0, 2.0),
        Point2::new(2.0, 0.0),
        vec![CurveParameter::new(0, 2.0), CurveParameter::new(1, 0.5)],
    )
}

/// Compiles only for a type that threads can hand over and share.
fn crosses_threads<T: Send + Sync>() {}

#[test]
fn results_cross_threads() {
    crosses_threads::<SurfaceIntersection>();
    crosses_threads::<CurveSurfaceIntersection>();
    crosses_threads::<IntersectError>();
}

#[test]
fn two_empty_lists_are_an_empty_result() {
    let result = SurfaceIntersection::from_parts(vec![], vec![]);
    assert!(result.is_empty());
    assert!(result.curves().is_empty());
    assert!(result.points().is_empty());
}

#[test]
fn a_curve_alone_makes_a_found_result() {
    let result = SurfaceIntersection::from_parts(vec![curve(0.0, false)], vec![]);
    assert!(!result.is_empty());
    assert_eq!(result.curves().len(), 1);
    assert!(result.points().is_empty());
}

#[test]
fn a_point_alone_makes_a_found_result() {
    let point = IntersectionPoint::isolated(
        Point3::new(1.0, 1.0, 1.0),
        Point2::new(1.0, 1.0),
        Point2::new(0.0, 0.0),
    );
    let result = SurfaceIntersection::from_parts(vec![], vec![point.clone()]);
    assert!(!result.is_empty());
    assert!(result.curves().is_empty());
    assert_eq!(result.points(), &[point]);
}

#[test]
fn curves_and_points_come_together() {
    let result = SurfaceIntersection::from_parts(
        vec![curve(0.0, false), curve(0.0, true)],
        vec![crossing_point()],
    );
    assert!(matches!(result, SurfaceIntersection::Found { .. }));
    assert_eq!(result.curves().len(), 2);
    assert_eq!(result.points().len(), 1);
}

#[test]
fn a_coincident_result_holds_its_facing_and_deviation() {
    for (facing, deviation) in [(Facing::Same, 0.0), (Facing::Opposite, 0.25)] {
        let result = SurfaceIntersection::coincident(facing, deviation);
        assert!(!result.is_empty());
        assert!(result.curves().is_empty());
        assert!(result.points().is_empty());
        match result {
            SurfaceIntersection::Coincident {
                facing: got,
                deviation: dev,
                ..
            } => {
                assert_eq!(got, facing);
                assert_eq!(dev, deviation);
            }
            other => panic!("expected Coincident, got {other:?}"),
        }
    }
}

#[test]
fn a_new_curve_is_transversal_and_sets_every_field() {
    let made = curve(0.001, true);
    assert_eq!(made.error, 0.001);
    assert!(made.closed);
    assert_eq!(made.contact, Contact::Transversal);
    assert_eq!(made.curve.domain(), range(4.0));
    assert_eq!(made.pcurve_first.domain(), range(4.0));
    assert_eq!(made.pcurve_second.domain(), range(4.0));
    let open = curve(0.0, false);
    assert!(!open.closed);
    assert_eq!(open.error, 0.0);
}

#[test]
fn with_contact_changes_only_the_contact() {
    let tangent = curve(0.5, true).with_contact(Contact::Tangent);
    assert_eq!(tangent.contact, Contact::Tangent);
    assert_eq!(tangent.error, 0.5);
    assert!(tangent.closed);
    let back = tangent.with_contact(Contact::Transversal);
    assert_eq!(back.contact, Contact::Transversal);
}

#[test]
fn an_isolated_point_sets_every_field() {
    let point = IntersectionPoint::isolated(
        Point3::new(1.0, 2.0, 3.0),
        Point2::new(4.0, 5.0),
        Point2::new(6.0, 7.0),
    );
    assert_eq!(point.point, Point3::new(1.0, 2.0, 3.0));
    assert_eq!(point.uv_first, Point2::new(4.0, 5.0));
    assert_eq!(point.uv_second, Point2::new(6.0, 7.0));
    assert_eq!(point.kind, PointKind::Isolated);
    assert!(point.on_curves.is_empty());
}

#[test]
fn a_crossing_sets_every_field() {
    let point = crossing_point();
    assert_eq!(point.point, Point3::new(0.0, 2.0, 0.0));
    assert_eq!(point.uv_first, Point2::new(0.0, 2.0));
    assert_eq!(point.uv_second, Point2::new(2.0, 0.0));
    assert_eq!(point.kind, PointKind::Crossing);
    assert_eq!(
        point.on_curves,
        vec![CurveParameter::new(0, 2.0), CurveParameter::new(1, 0.5)]
    );
}

#[test]
fn a_curve_parameter_holds_its_curve_and_parameter() {
    let p = CurveParameter::new(3, -1.5);
    assert_eq!(p.curve, 3);
    assert_eq!(p.parameter, -1.5);
}

#[test]
fn constructors_accept_nonsense_because_the_checker_validates() {
    let made = curve(-1.0, false);
    assert_eq!(made.error, -1.0);
    let point = IntersectionPoint::crossing(
        Point3::new(f64::NAN, 0.0, 0.0),
        Point2::new(0.0, 0.0),
        Point2::new(0.0, 0.0),
        vec![CurveParameter::new(99, f64::INFINITY)],
    );
    assert_eq!(point.on_curves[0].curve, 99);
    let result = SurfaceIntersection::coincident(Facing::Same, -3.0);
    assert!(matches!(
        result,
        SurfaceIntersection::Coincident { deviation, .. } if deviation == -3.0
    ));
}

#[test]
fn values_clone_and_print() {
    let result = SurfaceIntersection::from_parts(
        vec![curve(0.002, true).with_contact(Contact::Tangent)],
        vec![crossing_point()],
    );
    let copy = result.clone();
    assert_eq!(copy.curves().len(), 1);
    assert_eq!(copy.curves()[0].error, 0.002);
    assert_eq!(copy.curves()[0].contact, Contact::Tangent);
    assert_eq!(copy.points(), result.points());
    let text = format!("{result:?}");
    assert!(text.contains("Found") && text.contains("IntersectionCurve"));
    assert!(text.contains("Tangent"));
    assert_eq!(
        format!("{:?}", SurfaceIntersection::Empty),
        "Empty".to_string()
    );
    assert!(format!("{:?}", Facing::Opposite).contains("Opposite"));
}
