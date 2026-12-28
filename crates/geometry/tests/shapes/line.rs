use super::{custom_tolerance_cases, non_finite_points, range};
use numeric::Tolerance;
use rcad_geometry::{Curve, GeometryError, Line, Point3, Vector3};
use shape_checks::{assert_points_near, check_curve};

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);
const X: Vector3 = Vector3::new(1.0, 0.0, 0.0);

#[test]
fn meets_the_curve_contract() {
    let t = Tolerance::default();
    let direction = Vector3::new(1.0, -2.0, 3.0);
    let skew = Line::new(Point3::new(1.0, 2.0, 3.0), direction, range(-4.0, 9.0), t).unwrap();
    check_curve(&skew, 3, 1e-12);
    // Flat bounding box on two axes.
    check_curve(&Line::new(ORIGIN, X, range(2.0, 3.0), t).unwrap(), 3, 1e-12);
}

#[test]
fn meets_the_curve_contract_at_any_size() {
    let t = Tolerance::default();
    for length in [1e-3, 1e4] {
        let origin = Point3::new(length, -2.0 * length, 0.5 * length);
        let line = Line::new(origin, Vector3::new(1.0, -2.0, 3.0), range(0.0, length), t).unwrap();
        check_curve(&line, 3, 1e-12 * length.max(1.0));
    }
}

// Unit speed, whatever length of direction was passed in.
#[test]
fn parameter_is_distance_from_the_origin_point() {
    let l = Line::new(ORIGIN, X * 250.0, range(-4.0, 9.0), Tolerance::default()).unwrap();
    assert_eq!(l.evaluate(-4.0), Ok(Point3::new(-4.0, 0.0, 0.0)));
    assert_eq!(l.evaluate(9.0), Ok(Point3::new(9.0, 0.0, 0.0)));
    let d = l.derivatives(0.0, 2).unwrap();
    assert_eq!(d.get(1), Some(X));
    assert_eq!(d.get(2), Some(X * 0.0));
}

#[test]
fn between_runs_from_start_to_end() {
    let (a, b) = (Point3::new(1.0, 2.0, 3.0), Point3::new(3.0, 5.0, 9.0));
    let l = Line::between(a, b, Tolerance::default()).unwrap();
    assert_eq!(l.domain(), range(0.0, 7.0));
    assert_eq!(l.evaluate(0.0), Ok(a));
    assert_points_near(l.evaluate(7.0).unwrap(), b, "end");
}

#[test]
fn rejects_lengths_within_tolerance_of_zero() {
    let t = Tolerance::default();
    let with_length = |length| Line::new(ORIGIN, X, range(0.0, length), t);
    let short = t.linear().next_down();
    assert_eq!(
        with_length(short),
        Err(GeometryError::ExtentBelowTolerance { extent: short })
    );
    assert!(with_length(t.linear()).is_ok());
    assert!(with_length(t.linear().next_up()).is_ok());

    let between = |length| Line::between(ORIGIN, ORIGIN + X * length, t);
    for extent in [0.0, short] {
        let error = GeometryError::ExtentBelowTolerance { extent };
        assert_eq!(between(extent), Err(error));
    }
    assert!(between(t.linear()).is_ok());
    assert!(between(t.linear().next_up()).is_ok());
}

// The extent is the length of the domain, wherever the domain sits.
#[test]
fn extent_does_not_depend_on_where_the_domain_starts() {
    let t = Tolerance::default();
    assert!(Line::new(ORIGIN, X, range(-1.0, 0.0), t).is_ok());
    assert!(Line::new(ORIGIN, X, range(5.0, 5.0 + 1e-6), t).is_err());
}

#[test]
fn uses_the_callers_linear_tolerance() {
    for (extent, t, ok) in custom_tolerance_cases() {
        assert_eq!(Line::new(ORIGIN, X, range(0.0, extent), t).is_ok(), ok);
        assert_eq!(Line::between(ORIGIN, ORIGIN + X * extent, t).is_ok(), ok);
    }
}

#[test]
fn rejects_unusable_inputs() {
    let t = Tolerance::default();
    let r = range(0.0, 1.0);
    assert_eq!(
        Line::new(ORIGIN, X * 0.0, r, t),
        Err(GeometryError::InvalidDirection)
    );
    for bad in non_finite_points() {
        let error = Err(GeometryError::NonFinitePoint);
        assert_eq!(Line::new(bad, X, r, t), error);
        assert_eq!(Line::between(ORIGIN, bad, t), error);
        assert_eq!(Line::between(bad, ORIGIN, t), error);
    }
}
