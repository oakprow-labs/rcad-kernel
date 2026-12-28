//! Results too large for an `f64` fail with `GeometryError::Overflow`
//! instead of returning infinite coordinates. Each case has a neighbour just
//! inside the limit that still succeeds.

use super::range;
use numeric::Tolerance;
use rcad_geometry::{
    Circle, Circle2, Curve, Curve2, Cylinder, Ellipse, Ellipse2, Frame, GeometryError, Line, Line2,
    Plane, Point2, Point3, Surface, Vector2, Vector3, Winding,
};
use std::f64::consts::{FRAC_PI_2, PI};

const BIG: f64 = 1e308;

fn frame_at(x: f64) -> Frame {
    Frame::new(
        Point3::new(x, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        Tolerance::default(),
    )
    .unwrap()
}

#[test]
fn a_segment_longer_than_the_square_root_of_the_largest_f64_is_built() {
    let end = Point3::new(1e160, 1e160, 0.0);
    let line = Line::between(Point3::new(0.0, 0.0, 0.0), end, Tolerance::default()).unwrap();
    let length = line.domain().end();
    assert!((length / 1e160 - 2f64.sqrt()).abs() < 1e-15, "{length}");
    let reached = line.evaluate(length).unwrap();
    assert!((reached.x / 1e160 - 1.0).abs() < 1e-15, "{reached:?}");
}

#[test]
fn a_segment_whose_length_overflows_fails_with_overflow() {
    let t = Tolerance::default();
    let half = f64::MAX / 2.0;
    // Exactly f64::MAX long: the largest that fits.
    let fits = Line::between(Point3::new(-half, 0.0, 0.0), Point3::new(half, 0.0, 0.0), t);
    assert_eq!(fits.unwrap().domain().end(), f64::MAX);
    let over = Line::between(
        Point3::new(-f64::MAX, 0.0, 0.0),
        Point3::new(f64::MAX, 0.0, 0.0),
        t,
    );
    assert_eq!(over, Err(GeometryError::Overflow));
    // The distance overflows even though each difference fits.
    let diagonal = Line::between(
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(f64::MAX, f64::MAX, 0.0),
        t,
    );
    assert_eq!(diagonal, Err(GeometryError::Overflow));
}

#[test]
fn a_line_that_runs_past_the_largest_f64_fails_there() {
    let line = Line::new(
        Point3::new(BIG, 0.0, 0.0),
        Vector3::new(1.0, 0.0, 0.0),
        range(-BIG, BIG),
        Tolerance::default(),
    )
    .unwrap();
    assert_eq!(line.evaluate(0.0).unwrap(), Point3::new(BIG, 0.0, 0.0));
    assert_eq!(line.evaluate(-BIG).unwrap(), Point3::new(0.0, 0.0, 0.0));
    assert_eq!(line.evaluate(BIG), Err(GeometryError::Overflow));
    assert_eq!(
        line.derivatives(BIG, 2).err(),
        Some(GeometryError::Overflow)
    );
}

#[test]
fn a_circle_that_reaches_past_the_largest_f64_fails_there() {
    let circle = Circle::new(frame_at(BIG), BIG, range(0.0, PI), Tolerance::default()).unwrap();
    // Straight up from the centre is in range; along x it is not.
    let top = circle.evaluate(FRAC_PI_2).unwrap();
    assert!(top.is_finite(), "{top:?}");
    assert_eq!(circle.evaluate(0.0), Err(GeometryError::Overflow));
    assert_eq!(
        circle.derivatives(0.0, 2).err(),
        Some(GeometryError::Overflow)
    );
}

#[test]
fn an_ellipse_that_reaches_past_the_largest_f64_fails_there() {
    let t = Tolerance::default();
    // The long radius along x: the centre is at x = 1e308, so the far end
    // is out of range, and straight up from the centre is in range.
    let long_x = Ellipse::new(frame_at(BIG), BIG, 1.0, range(0.0, PI), t).unwrap();
    assert_eq!(long_x.evaluate(0.0), Err(GeometryError::Overflow));
    assert_eq!(
        long_x.derivatives(0.0, 2).err(),
        Some(GeometryError::Overflow)
    );
    assert_eq!(long_x.bounding_box().err(), Some(GeometryError::Overflow));
    assert!(long_x.evaluate(FRAC_PI_2).unwrap().is_finite());

    // The long radius along y: nothing leaves the range of an f64.
    let long_y = Ellipse::new(frame_at(BIG), 1.0, BIG, range(0.0, PI), t).unwrap();
    assert!(long_y.evaluate(0.0).unwrap().is_finite());
    assert!(long_y.evaluate(FRAC_PI_2).unwrap().is_finite());
    assert!(long_y.derivatives(0.0, 2).is_ok());
    assert!(long_y.bounding_box().is_ok());
}

#[test]
fn a_plane_point_past_the_largest_f64_fails() {
    let plane = Plane::new(
        frame_at(BIG),
        range(-BIG, BIG),
        range(-1.0, 1.0),
        Tolerance::default(),
    )
    .unwrap();
    assert_eq!(
        plane.evaluate(0.0, 0.0).unwrap(),
        Point3::new(BIG, 0.0, 0.0)
    );
    assert_eq!(plane.evaluate(BIG, 0.0), Err(GeometryError::Overflow));
    assert_eq!(
        plane.derivatives(BIG, 0.0, 2).err(),
        Some(GeometryError::Overflow)
    );
}

#[test]
fn a_cylinder_point_past_the_largest_f64_fails() {
    let cylinder = Cylinder::new(
        frame_at(BIG),
        BIG,
        range(0.0, PI),
        range(-1.0, 1.0),
        Tolerance::default(),
    )
    .unwrap();
    assert!(cylinder.evaluate(FRAC_PI_2, 0.0).unwrap().is_finite());
    assert_eq!(cylinder.evaluate(0.0, 0.0), Err(GeometryError::Overflow));
}

#[test]
fn p_curves_past_the_largest_f64_fail() {
    let line = Line2::new(
        Point2::new(BIG, 0.0),
        Vector2::new(1.0, 0.0),
        range(-BIG, BIG),
    )
    .unwrap();
    assert_eq!(line.evaluate(-BIG).unwrap(), Point2::new(0.0, 0.0));
    assert_eq!(line.evaluate(BIG), Err(GeometryError::Overflow));

    let circle = Circle2::new(
        Point2::new(BIG, 0.0),
        Vector2::new(BIG, 0.0),
        Winding::CounterClockwise,
        range(0.0, PI),
    )
    .unwrap();
    assert!(circle.evaluate(PI).is_ok());
    assert_eq!(circle.evaluate(0.0), Err(GeometryError::Overflow));
    assert_eq!(
        circle.derivatives(0.0, 2).err(),
        Some(GeometryError::Overflow)
    );
}

#[test]
fn ellipse_p_curves_past_the_largest_f64_fail() {
    let t = Tolerance::default();
    let centre = Point2::new(BIG, 0.0);
    let big = Vector2::new(BIG, 0.0);
    let unit = Vector2::new(0.0, 1.0);
    // As the circle: the far end along u is out of range, the near one is not.
    let start = Ellipse2::new(centre, big, unit, range(0.0, PI), t).unwrap();
    assert!(start.evaluate(PI).is_ok());
    assert_eq!(start.evaluate(0.0), Err(GeometryError::Overflow));
    assert_eq!(
        start.derivatives(0.0, 2).err(),
        Some(GeometryError::Overflow)
    );
    // The huge vector as the quarter: it is the point at a quarter turn that
    // is out of range.
    let quarter = Ellipse2::new(centre, unit, big, range(0.0, PI), t).unwrap();
    assert!(quarter.evaluate(0.0).is_ok());
    assert_eq!(quarter.evaluate(FRAC_PI_2), Err(GeometryError::Overflow));
    assert_eq!(
        quarter.derivatives(FRAC_PI_2, 2).err(),
        Some(GeometryError::Overflow)
    );
}

/// A box whose extent overflows fails as `evaluate` does, not as if a corner
/// had been given non-finite.
#[test]
fn a_bounding_box_that_overflows_fails_with_overflow() {
    let t = Tolerance::default();
    let line = Line::new(
        Point3::new(BIG, 0.0, 0.0),
        Vector3::new(1.0, 0.0, 0.0),
        range(-BIG, BIG),
        t,
    )
    .unwrap();
    let circle = Circle::new(frame_at(BIG), BIG, range(0.0, PI), t).unwrap();
    let plane = Plane::new(frame_at(BIG), range(-BIG, BIG), range(-1.0, 1.0), t).unwrap();
    let cylinder = Cylinder::new(frame_at(BIG), BIG, range(0.0, PI), range(-1.0, 1.0), t).unwrap();
    assert_eq!(line.bounding_box().err(), Some(GeometryError::Overflow));
    assert_eq!(circle.bounding_box().err(), Some(GeometryError::Overflow));
    assert_eq!(plane.bounding_box().err(), Some(GeometryError::Overflow));
    assert_eq!(cylinder.bounding_box().err(), Some(GeometryError::Overflow));
    // Just inside: a circle that reaches 1.5e308 has a finite box.
    let inside = Circle::new(frame_at(BIG / 2.0), BIG, range(0.0, PI), t).unwrap();
    assert!(inside.bounding_box().is_ok());
}
