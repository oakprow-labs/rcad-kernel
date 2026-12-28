//! The thresholds of `closed_form_pcurve` on spheres, each at, just under
//! and just over its limit, and the curves that have no closed form.
//!
//! The angles are measured here with the formulas the function documents,
//! and the tolerance is set to the measured value and the floats either side
//! of it, since a frame cannot be built at an exact tilt.
//! - A circle is one of latitude if its axis is within the angular tolerance
//!   of the sphere's, or of its reverse: `atan2(|n × z|, n · z)` against it,
//!   strictly below, as `Tolerance::is_parallel` has it.
//! - A circle is a meridian if its axis is square to the sphere's to within
//!   the angular tolerance, `atan2(|n · z|, |n × z|)` strictly below it, and
//!   its centre is at the sphere's to within it, seen from the circle:
//!   `atan2(|centre offset|, circle radius)` strictly below it.
//! - A meridian's p-curve may pass a pole by an arc of the linear tolerance:
//!   `|v| <= π/2 + linear / radius`, equal accepted.

use numeric::Tolerance;
use rcad_geometry::{
    Circle, Curve, Curve2, Ellipse, Frame, Line, Line2, ParameterRange, Point3, Sphere, Vector2,
    Vector3, closed_form_pcurve,
};
use std::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

fn origin() -> Point3 {
    Point3::new(0.0, 0.0, 0.0)
}

fn frame(origin: Point3, z: Vector3, x: Vector3) -> Frame {
    Frame::new(origin, z, x, Tolerance::default()).unwrap()
}

fn world() -> Frame {
    frame(
        origin(),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
    )
}

const RADIUS: f64 = 2.0;

fn sphere() -> Sphere {
    Sphere::new(
        world(),
        RADIUS,
        range(-PI, PI),
        range(-FRAC_PI_2, FRAC_PI_2),
        Tolerance::default(),
    )
    .unwrap()
}

fn find(curve: &dyn Curve, tolerance: Tolerance) -> Option<Arc<dyn Curve2 + Send + Sync>> {
    closed_form_pcurve(curve, &sphere(), tolerance)
}

fn as_line(p: &Arc<dyn Curve2 + Send + Sync>) -> Line2 {
    *p.as_any().downcast_ref::<Line2>().expect("a Line2")
}

fn angular(angle: f64) -> Tolerance {
    Tolerance::new(1e-5, angle).unwrap()
}

fn circle(f: Frame, radius: f64, domain: ParameterRange) -> Circle {
    Circle::new(f, radius, domain, Tolerance::default()).unwrap()
}

/// A circle of radius `RADIUS * cos(0.3)` at latitude `0.3`, its axis tilted
/// from the sphere's towards x by about `tilt`, and the tilt as measured.
fn tilted_latitude(tilt: f64) -> (Circle, f64) {
    let centre = Point3::new(0.0, 0.0, RADIUS * 0.3_f64.sin());
    let f = frame(
        centre,
        Vector3::new(tilt, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
    );
    let n = f.z_axis();
    let z = world().z_axis();
    let measured = n.cross(z).length().atan2(n.dot(z));
    (
        circle(f, RADIUS * 0.3_f64.cos(), ParameterRange::FULL_TURN),
        measured,
    )
}

#[test]
fn a_circle_tilted_by_exactly_the_angular_tolerance_is_not_one_of_latitude() {
    for tilt in [1e-11, 3e-9, 1e-6] {
        let (c, measured) = tilted_latitude(tilt);
        assert!(measured > 0.0);
        // The tilt is strictly under the tolerance: a circle of latitude.
        let p = find(&c, angular(measured.next_up())).expect("under the tolerance");
        assert_eq!(as_line(&p).velocity(), Vector2::new(1.0, 0.0));
        // At it, and over it: any other circle.
        assert!(find(&c, angular(measured)).is_none(), "{tilt}");
        assert!(find(&c, angular(measured.next_down())).is_none(), "{tilt}");
    }
}

/// A great circle through the poles whose axis is tilted from square to the
/// sphere's by about `tilt`, and the tilt as measured.
fn tilted_meridian(tilt: f64) -> (Circle, f64) {
    let f = frame(
        origin(),
        Vector3::new(0.0, -1.0, tilt),
        Vector3::new(1.0, 0.0, 0.0),
    );
    let n = f.z_axis();
    let z = world().z_axis();
    let measured = n.dot(z).abs().atan2(n.cross(z).length());
    (circle(f, RADIUS, range(-0.5, 0.5)), measured)
}

#[test]
fn a_circle_tilted_from_a_meridian_by_exactly_the_angular_tolerance_has_none() {
    for tilt in [1e-11, 3e-9, 1e-6] {
        let (c, measured) = tilted_meridian(tilt);
        assert!(measured > 0.0);
        let p = find(&c, angular(measured.next_up())).expect("under the tolerance");
        assert_eq!(as_line(&p).velocity(), Vector2::new(0.0, 1.0));
        assert!(find(&c, angular(measured)).is_none(), "{tilt}");
        assert!(find(&c, angular(measured.next_down())).is_none(), "{tilt}");
    }
}

/// A circle in a plane through the poles moved along its axis by `offset`,
/// with the radius that keeps it on the sphere, and the offset as an angle
/// seen from the circle.
fn offset_meridian(offset: f64) -> (Circle, f64) {
    let normal = Vector3::new(0.0, -1.0, 0.0);
    let centre = origin() + normal * offset;
    let f = frame(centre, normal, Vector3::new(1.0, 0.0, 0.0));
    let radius = (RADIUS * RADIUS - offset * offset).sqrt();
    let measured = (f.origin() - origin()).length().atan2(radius);
    (circle(f, radius, range(-0.5, 0.5)), measured)
}

#[test]
fn a_circle_off_the_centre_by_exactly_the_angular_tolerance_is_not_a_meridian() {
    for offset in [1e-9, 1e-6, 1e-3] {
        let (c, measured) = offset_meridian(offset);
        assert!(measured > 0.0);
        let p = find(&c, angular(measured.next_up())).expect("under the tolerance");
        assert_eq!(as_line(&p).velocity(), Vector2::new(0.0, 1.0));
        assert!(find(&c, angular(measured)).is_none(), "{offset}");
        assert!(
            find(&c, angular(measured.next_down())).is_none(),
            "{offset}"
        );
    }
}

/// The meridian at `u = 0` from the equator, heading north if `s` is `1.0`
/// and south if `-1.0`, over `[0, end]`: its p-curve's `v` at `end` is
/// `s * end`, exactly.
fn from_equator(s: f64, end: f64) -> Circle {
    let f = frame(
        origin(),
        Vector3::new(0.0, -s, 0.0),
        Vector3::new(1.0, 0.0, 0.0),
    );
    circle(f, RADIUS, range(0.0, end))
}

#[test]
fn a_meridian_may_pass_a_pole_by_exactly_the_linear_tolerance_and_not_one_float_more() {
    for linear in [1e-5, 1e-3, 0.1] {
        let t = Tolerance::new(linear, 1e-11).unwrap();
        let limit = FRAC_PI_2 + t.linear() / RADIUS;
        for s in [1.0, -1.0] {
            for end in [FRAC_PI_2, limit.next_down(), limit] {
                let c = from_equator(s, end);
                let p = closed_form_pcurve(&c, &sphere(), t).expect("within the slack");
                assert_eq!(p.evaluate(end).unwrap().v, s * end);
            }
            let c = from_equator(s, limit.next_up());
            assert!(closed_form_pcurve(&c, &sphere(), t).is_none(), "{linear}");
        }
    }
}

#[test]
fn a_meridian_arc_starting_past_a_pole_has_the_same_limit() {
    let t = Tolerance::default();
    let limit = FRAC_PI_2 + t.linear() / RADIUS;
    // Starting at latitude `-start`, past the south pole, heading north.
    for (start, some) in [
        (limit.next_down(), true),
        (limit, true),
        (limit.next_up(), false),
    ] {
        let f = frame(
            origin(),
            Vector3::new(0.0, -1.0, 0.0),
            Vector3::new(1.0, 0.0, 0.0),
        );
        let c = circle(f, RADIUS, range(-start, 1.0 - start));
        assert_eq!(
            closed_form_pcurve(&c, &sphere(), t).is_some(),
            some,
            "{start}"
        );
    }
}

#[test]
fn a_short_arc_across_a_pole_within_the_slack_is_on_the_middle_s_half() {
    let t = Tolerance::default();
    let slack = t.linear() / RADIUS;
    let f = frame(
        origin(),
        Vector3::new(0.0, -1.0, 0.0),
        Vector3::new(1.0, 0.0, 0.0),
    );
    // Its middle is at the pole, on the half at `u = 0` in `f64`.
    let within = circle(
        f,
        RADIUS,
        range(FRAC_PI_2 - slack * 0.75, FRAC_PI_2 + slack * 0.75),
    );
    let p = closed_form_pcurve(&within, &sphere(), t).expect("within the slack");
    let l = as_line(&p);
    assert_eq!(l.velocity(), Vector2::new(0.0, 1.0));
    assert_eq!(l.origin().u, 0.0);
    let past = circle(
        f,
        RADIUS,
        range(FRAC_PI_2 - slack * 1.5, FRAC_PI_2 + slack * 1.5),
    );
    assert!(closed_form_pcurve(&past, &sphere(), t).is_none());
}

#[test]
fn a_meridian_arc_over_a_pole_has_none() {
    for s in [1.0, -1.0] {
        for end in [1.6, 2.5, 3.0, PI] {
            assert!(find(&from_equator(s, end), Tolerance::default()).is_none());
        }
    }
    // A whole meridian.
    let f = frame(
        origin(),
        Vector3::new(0.0, -1.0, 0.0),
        Vector3::new(1.0, 0.0, 0.0),
    );
    let whole = circle(f, RADIUS, ParameterRange::FULL_TURN);
    assert!(find(&whole, Tolerance::default()).is_none());
}

#[test]
fn other_circles_on_a_sphere_have_none() {
    let t = Tolerance::default();
    // A great circle tilted from the equator by 45 degrees.
    let tilted = frame(
        origin(),
        Vector3::new(1.0, 0.0, 1.0),
        Vector3::new(0.0, 1.0, 0.0),
    );
    assert!(find(&circle(tilted, RADIUS, ParameterRange::FULL_TURN), t).is_none());
    // A small circle on the sphere in a plane along the axis, off the
    // centre: its axis is square to the sphere's, as a meridian's is.
    let normal = Vector3::new(0.0, -1.0, 0.0);
    let off = frame(origin() + normal, normal, Vector3::new(1.0, 0.0, 0.0));
    let small = circle(off, 3.0_f64.sqrt(), range(-0.5, 0.5));
    assert!(find(&small, t).is_none());
    // A small circle tilted from the axis.
    let centre = origin() + Vector3::new(1.0, 0.0, 1.0) * 0.5_f64.sqrt();
    let leaning = frame(
        centre,
        Vector3::new(1.0, 0.0, 1.0),
        Vector3::new(0.0, 1.0, 0.0),
    );
    assert!(
        find(
            &circle(leaning, 3.0_f64.sqrt(), ParameterRange::FULL_TURN),
            t
        )
        .is_none()
    );
}

#[test]
fn lines_and_ellipses_on_a_sphere_have_none() {
    let t = Tolerance::default();
    let line = Line::new(
        Point3::new(RADIUS, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        range(0.0, 1.0),
        t,
    )
    .unwrap();
    assert!(find(&line, t).is_none());
    for (x_radius, y_radius) in [(RADIUS, RADIUS), (RADIUS, 1.0)] {
        for f in [
            world(),
            frame(
                origin(),
                Vector3::new(0.0, -1.0, 0.0),
                Vector3::new(1.0, 0.0, 0.0),
            ),
        ] {
            let e = Ellipse::new(f, x_radius, y_radius, ParameterRange::FULL_TURN, t).unwrap();
            assert!(find(&e, t).is_none());
        }
    }
}

#[test]
fn the_sphere_s_domains_do_not_change_the_answer() {
    let t = Tolerance::default();
    let patch = Sphere::new(world(), RADIUS, range(1.0, 2.0), range(0.1, 0.2), t).unwrap();
    let c = from_equator(1.0, 1.0);
    let on_patch = closed_form_pcurve(&c, &patch, t).expect("a meridian");
    let on_whole = closed_form_pcurve(&c, &sphere(), t).expect("a meridian");
    assert_eq!(as_line(&on_patch), as_line(&on_whole));
}
