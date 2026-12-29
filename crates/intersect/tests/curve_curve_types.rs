//! The types of a curve with curve result, and what is refused.

use crate::curve_curve_support::{binary, can, floor, round, segment, solve};
use crate::curve_roots::{BINARY, JUST_UNDER, level_plane};
use crate::fixtures::{UnevaluableCurve, frame, line, range, tol};
use geometry::{Circle, Curve, Ellipse, GeometryError, ParameterRange, Point3, Sphere, Surface};
use numeric::Tolerance;
use nurbs::NurbsCurve;
use rcad_intersect::{
    Contact, CurveCurveIntersection, CurveCurvePoint, CurveOverlap, IntersectError,
    intersect_curve_curve,
};
use std::sync::Arc;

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
        assert!(matches!(error, IntersectError::CurveNotOnSurface { .. }));
    }
    let error = refused(&base, &base, &level_plane(2.0, 100.0));
    assert!(matches!(error, IntersectError::CurveNotOnSurface { .. }));
    let error = refused(&base, &round(0.0, 0.0, 7.0), &can());
    assert!(matches!(error, IntersectError::CurveNotOnSurface { .. }));
    assert!(error.to_string().contains("surface"), "{error}");
}

/// A line through the surface is near it in one place, and is not on it.
#[test]
fn a_curve_through_the_surface_is_refused() {
    let base = round(0.0, 0.0, 8.0);
    let through = segment([0.0, 0.0, -1.0], [10.0, 0.0, 1.0]);
    let error = refused(&base, &through, &floor());
    assert!(matches!(error, IntersectError::CurveNotOnSurface { .. }));
}

/// A line, circles and an ellipse that all meet one another, `scale` times as
/// large as a few millimetres. Where the square of a distance is too large for
/// an `f64`, that is an error and not an empty result.
#[test]
fn curves_too_large_to_measure_are_an_error() {
    for (power, solved) in [(0, true), (490, true), (510, false), (1000, false)] {
        let scale = 2f64.powi(power);
        let tolerance = Tolerance::new(BINARY * scale, 1e-11).unwrap();
        let at = |x: f64| frame([x * scale, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let whole = ParameterRange::FULL_TURN;
        let (large, small) = (8.0 * scale, 4.0 * scale);
        let curves: [Box<dyn Curve>; 4] = [
            Box::new(line([0.0, -large, 0.0], [0.0, 1.0, 0.0], 2.0 * large)),
            Box::new(line([-large, 0.0, 0.0], [1.0, 0.0, 0.0], 3.0 * large)),
            Box::new(Circle::new(at(4.0), 6.0 * scale, whole, tol()).unwrap()),
            Box::new(Ellipse::new(at(0.0), large, small, whole, tol()).unwrap()),
        ];
        for (first, second) in (0..4).flat_map(|i| (0..i).map(move |j| (i, j))) {
            let (first, second) = (&*curves[first], &*curves[second]);
            if solved {
                let result = solve(first, second, &floor(), tolerance);
                assert!(!result.points().is_empty(), "{power} {result:?}");
            } else {
                let overflow = IntersectError::Geometry(GeometryError::Overflow);
                let ring = round(4.0, 0.0, 6.0);
                for (first, second) in [(first, second), (first, &ring)] {
                    let error = refused(first, second, &floor());
                    assert_eq!(error, overflow, "{power}");
                }
            }
        }
    }
}

/// The second line starts nearer the first, so that its parameter at the
/// crossing is not the spline's too.
#[test]
fn a_spline_crosses_a_line_and_a_curve_of_another_kind_is_refused() {
    let line = segment([0.0; 3], [10.0, 0.0, 0.0]);
    let spline = NurbsCurve::from_line(&line).unwrap();
    for along in [5.0, 3.0] {
        let other = segment([5.0, -along, 0.0], [5.0, 5.0, 0.0]);
        solve(&spline, &other, &floor(), binary());
        let expected = [
            (&spline as &dyn Curve, &other as &dyn Curve, 5.0, along),
            (&other, &spline, along, 5.0),
        ];
        for (first, second, u, v) in expected {
            let result = intersect_curve_curve(first, second, &floor(), binary()).unwrap();
            assert!(result.overlaps().is_empty(), "{result:?}");
            let [found] = result.points() else {
                panic!("one crossing expected: {result:?}");
            };
            let place = found.point;
            for (is, due) in [
                (place.x, 5.0),
                (place.y, 0.0),
                (place.z, 0.0),
                (found.parameter_first, u),
                (found.parameter_second, v),
            ] {
                assert!((is - due).abs() < 1e-9, "{result:?}");
            }
            assert_eq!(found.contact, Contact::Transversal);
        }
        let unknown = UnevaluableCurve(Arc::new(other));
        for known in [&spline as &dyn Curve, &other] {
            let error = refused(known, &unknown, &floor());
            assert_eq!(error, IntersectError::UnsupportedCurve);
        }
    }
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
