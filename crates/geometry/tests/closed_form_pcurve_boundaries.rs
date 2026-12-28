//! Where `closed_form_pcurve` stops having an answer on a plane or a
//! cylinder. Each threshold is an exact zero: a curve whose axis or
//! direction is exactly square to the surface's has none, and the smallest
//! step either side of square has one.

use numeric::Tolerance;
use rcad_geometry::{
    Circle, Circle2, Curve, Curve2, Cylinder, Ellipse, Frame, Line, Line2, ParameterRange, Plane,
    Point3, Surface, Vector2, Vector3, Winding, closed_form_pcurve,
};
use std::f64::consts::PI;

/// The smallest positive `f64`.
const TINY: f64 = 5e-324;

fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

fn frame(z: Vector3, x: Vector3) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, 0.0), z, x, Tolerance::default()).unwrap()
}

fn world() -> Frame {
    frame(Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0))
}

fn plane() -> Plane {
    Plane::new(
        world(),
        range(-10.0, 10.0),
        range(-10.0, 10.0),
        Tolerance::default(),
    )
    .unwrap()
}

fn cylinder() -> Cylinder {
    Cylinder::new(
        world(),
        1.0,
        range(-PI, PI),
        range(-10.0, 10.0),
        Tolerance::default(),
    )
    .unwrap()
}

fn find(
    curve: &dyn Curve,
    surface: &dyn Surface,
) -> Option<std::sync::Arc<dyn Curve2 + Send + Sync>> {
    closed_form_pcurve(curve, surface, Tolerance::default())
}

/// A frame whose z axis is `(1, 0, z)` normalized and whose x axis is model
/// y, so that its z axis meets model z in a dot product of exactly `z`.
fn facing(z: f64) -> Frame {
    let f = frame(Vector3::new(1.0, 0.0, z), Vector3::new(0.0, 1.0, 0.0));
    assert_eq!(f.z_axis().dot(world().z_axis()), z);
    f
}

fn line(direction: Vector3) -> Line {
    Line::new(
        Point3::new(1.0, 0.0, 0.0),
        direction,
        range(0.0, 1.0),
        Tolerance::default(),
    )
    .unwrap()
}

fn winding(p: &(dyn Curve2 + Send + Sync)) -> Winding {
    p.as_any()
        .downcast_ref::<Circle2>()
        .expect("a Circle2")
        .winding()
}

fn velocity(p: &(dyn Curve2 + Send + Sync)) -> Vector2 {
    p.as_any()
        .downcast_ref::<Line2>()
        .expect("a Line2")
        .velocity()
}

#[test]
fn a_circle_square_to_a_plane_has_none_and_the_next_float_either_side_has_one() {
    let circle = |z| Circle::new(facing(z), 1.0, range(0.0, 1.0), Tolerance::default()).unwrap();
    assert!(find(&circle(0.0), &plane()).is_none());
    let above = find(&circle(TINY), &plane()).unwrap();
    assert_eq!(winding(above.as_ref()), Winding::CounterClockwise);
    let below = find(&circle(-TINY), &plane()).unwrap();
    assert_eq!(winding(below.as_ref()), Winding::Clockwise);
}

#[test]
fn an_ellipse_square_to_a_plane_has_none_and_the_next_float_either_side_has_one() {
    let ellipse =
        |z| Ellipse::new(facing(z), 2.0, 1.0, range(0.0, 1.0), Tolerance::default()).unwrap();
    assert!(find(&ellipse(0.0), &plane()).is_none());
    assert!(find(&ellipse(TINY), &plane()).is_some());
    assert!(find(&ellipse(-TINY), &plane()).is_some());
}

/// Seen nearly edge-on with its axes turned from the line of sight, an
/// ellipse's two vectors in `(u, v)` are nearly parallel, and `Ellipse2`
/// refuses them.
#[test]
fn an_ellipse_seen_nearly_edge_on_with_skewed_axes_has_none() {
    let f = frame(Vector3::new(1.0, 0.0, 1e-13), Vector3::new(0.0, 1.0, 1.0));
    let ellipse = Ellipse::new(f, 2.0, 1.0, range(0.0, 1.0), Tolerance::default()).unwrap();
    assert!(find(&ellipse, &plane()).is_none());
}

#[test]
fn a_line_along_a_plane_s_normal_has_none_and_the_next_float_off_it_has_one() {
    assert!(find(&line(Vector3::new(0.0, 0.0, 1.0)), &plane()).is_none());
    for off in [TINY, -TINY] {
        let l = line(Vector3::new(off, 0.0, 1.0));
        assert_eq!(l.direction().x, off);
        let p = find(&l, &plane()).unwrap();
        assert_eq!(velocity(p.as_ref()), Vector2::new(off, 0.0));
    }
}

/// How far a curve is from the surface is not checked: a line just off
/// square to a cylinder's axis gets the p-curve of its projection on it.
#[test]
fn a_line_square_to_a_cylinder_s_axis_has_none_and_the_next_float_either_side_has_one() {
    assert!(find(&line(Vector3::new(0.0, 1.0, 0.0)), &cylinder()).is_none());
    for rise in [TINY, -TINY] {
        let l = line(Vector3::new(0.0, 1.0, rise));
        assert_eq!(l.direction().z, rise);
        let p = find(&l, &cylinder()).unwrap();
        assert_eq!(velocity(p.as_ref()), Vector2::new(0.0, rise));
    }
}

#[test]
fn a_circle_square_to_a_cylinder_s_axis_has_none_and_the_next_float_either_side_has_one() {
    let circle = |z| Circle::new(facing(z), 1.0, range(0.0, 1.0), Tolerance::default()).unwrap();
    assert!(find(&circle(0.0), &cylinder()).is_none());
    let above = find(&circle(TINY), &cylinder()).unwrap();
    assert_eq!(velocity(above.as_ref()), Vector2::new(1.0, 0.0));
    let below = find(&circle(-TINY), &cylinder()).unwrap();
    assert_eq!(velocity(below.as_ref()), Vector2::new(-1.0, 0.0));
}

/// A ruling's angle is in `(-π, π]`: on the far side of the axis from the
/// frame's x axis it is `π`, not `-π`, and on the x axis it is `+0`.
#[test]
fn a_ruling_s_angle_is_in_minus_pi_to_pi() {
    let at = |x: f64, y: f64| {
        let l = Line::new(
            Point3::new(x, y, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
            range(0.0, 1.0),
            Tolerance::default(),
        )
        .unwrap();
        let p = find(&l, &cylinder()).unwrap();
        p.as_any()
            .downcast_ref::<Line2>()
            .expect("a Line2")
            .origin()
            .u
    };
    assert_eq!(at(-1.0, 0.0), PI);
    let zero = at(1.0, 0.0);
    assert_eq!(zero, 0.0);
    assert!(zero.is_sign_positive());
    assert_eq!(at(0.0, 1.0), PI / 2.0);
    assert_eq!(at(0.0, -1.0), -PI / 2.0);
}

/// The tolerance reaches `Ellipse2::new`: an ellipse whose vectors in
/// `(u, v)` are about 1e-9 rad from parallel has a p-curve at an angular
/// tolerance below that and none at one above it.
#[test]
fn an_ellipse_seen_nearly_edge_on_is_judged_at_the_given_tolerance() {
    let f = frame(Vector3::new(1.0, 0.0, 1e-9), Vector3::new(0.0, 1.0, 1.0));
    let ellipse = Ellipse::new(f, 2.0, 1.0, range(0.0, 1.0), Tolerance::default()).unwrap();
    let linear = Tolerance::default().linear();
    let fine = Tolerance::new(linear, 1e-11).unwrap();
    let coarse = Tolerance::new(linear, 1e-6).unwrap();
    assert!(closed_form_pcurve(&ellipse, &plane(), fine).is_some());
    assert!(closed_form_pcurve(&ellipse, &plane(), coarse).is_none());
}
