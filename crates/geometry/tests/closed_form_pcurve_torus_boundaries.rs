//! The thresholds of `closed_form_pcurve` on tori, each at, just under and
//! just over its limit, and the curves that have no closed form.
//!
//! The angles are measured here with the formulas the function documents,
//! and the tolerance is set to the measured value and the floats either side
//! of it, since a frame cannot be built at an exact tilt. Each is strictly
//! below, as `Tolerance::is_parallel` has it.
//! - A circle is a parallel if its axis is within the angular tolerance of
//!   the torus's, or of its reverse: `atan2(|n × z|, n · z)`.
//! - A circle is a tube circle if its axis is square to the torus's to within
//!   the angular tolerance, `atan2(|n · z|, |n × z|)`, and its centre is on
//!   the core circle to within it, seen from the circle: `atan2(|d|, r)` for
//!   the offset `d` of its centre from the point at the major radius along
//!   `±(z × n)`, the way that points to the centre.

use numeric::Tolerance;
use rcad_geometry::{
    Circle, Curve, Curve2, Ellipse, Frame, Line, Line2, ParameterRange, Point3, Torus, Vector2,
    Vector3, closed_form_pcurve,
};
use std::f64::consts::PI;
use std::sync::Arc;

const MAJOR: f64 = 5.0;
const MINOR: f64 = 2.0;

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

fn torus() -> Torus {
    Torus::new(
        world(),
        MAJOR,
        MINOR,
        range(-PI, PI),
        ParameterRange::FULL_TURN,
        Tolerance::default(),
    )
    .unwrap()
}

fn find(curve: &dyn Curve, tolerance: Tolerance) -> Option<Arc<dyn Curve2 + Send + Sync>> {
    closed_form_pcurve(curve, &torus(), tolerance)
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

/// The parallel at `v = 0.4`, its axis tilted from the torus's towards x by
/// about `tilt`, and the tilt as measured.
fn tilted_parallel(tilt: f64) -> (Circle, f64) {
    let centre = Point3::new(0.0, 0.0, MINOR * 0.4_f64.sin());
    let f = frame(
        centre,
        Vector3::new(tilt, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
    );
    let n = f.z_axis();
    let z = world().z_axis();
    let measured = n.cross(z).length().atan2(n.dot(z));
    let radius = MAJOR + MINOR * 0.4_f64.cos();
    (circle(f, radius, ParameterRange::FULL_TURN), measured)
}

#[test]
fn a_circle_tilted_by_exactly_the_angular_tolerance_is_not_a_parallel() {
    for tilt in [1e-11, 3e-9, 1e-6] {
        let (c, measured) = tilted_parallel(tilt);
        assert!(measured > 0.0);
        // Strictly under the tolerance: a parallel.
        let p = find(&c, angular(measured.next_up())).expect("under the tolerance");
        assert_eq!(as_line(&p).velocity(), Vector2::new(1.0, 0.0));
        // At it, and over it: any other circle.
        assert!(find(&c, angular(measured)).is_none(), "{tilt}");
        assert!(find(&c, angular(measured.next_down())).is_none(), "{tilt}");
    }
}

/// The tube circle at `u = 0` whose axis is tilted from square to the
/// torus's by about `tilt`, and the tilt as measured.
fn tilted_tube_circle(tilt: f64) -> (Circle, f64) {
    let f = frame(
        Point3::new(MAJOR, 0.0, 0.0),
        Vector3::new(0.0, -1.0, tilt),
        Vector3::new(1.0, 0.0, 0.0),
    );
    let n = f.z_axis();
    let z = world().z_axis();
    let measured = n.dot(z).abs().atan2(n.cross(z).length());
    (circle(f, MINOR, range(-0.5, 0.5)), measured)
}

#[test]
fn a_circle_tilted_from_a_tube_circle_by_exactly_the_angular_tolerance_has_none() {
    for tilt in [1e-11, 3e-9, 1e-6] {
        let (c, measured) = tilted_tube_circle(tilt);
        assert!(measured > 0.0);
        let p = find(&c, angular(measured.next_up())).expect("under the tolerance");
        assert_eq!(as_line(&p).velocity(), Vector2::new(0.0, 1.0));
        assert!(find(&c, angular(measured)).is_none(), "{tilt}");
        assert!(find(&c, angular(measured.next_down())).is_none(), "{tilt}");
    }
}

/// The tube circle at `u = 0` with its centre moved off the core circle by
/// `offset`, and the offset as an angle seen from the circle. The circle's
/// plane holds the axis, so the point it is measured from is `(MAJOR, 0, 0)`.
fn offset_tube_circle(offset: Vector3) -> (Circle, f64) {
    let centre = Point3::new(MAJOR, 0.0, 0.0) + offset;
    let f = frame(
        centre,
        Vector3::new(0.0, -1.0, 0.0),
        Vector3::new(1.0, 0.0, 0.0),
    );
    let core = origin() + Vector3::new(1.0, 0.0, 0.0) * MAJOR;
    let measured = (f.origin() - core).length().atan2(MINOR);
    (circle(f, MINOR, range(-0.5, 0.5)), measured)
}

#[test]
fn a_circle_off_the_core_circle_by_exactly_the_angular_tolerance_is_not_a_tube_circle() {
    for size in [1e-9, 1e-6, 1e-3] {
        // Outwards, inwards, and up.
        for offset in [
            Vector3::new(size, 0.0, 0.0),
            Vector3::new(-size, 0.0, 0.0),
            Vector3::new(0.0, 0.0, size),
        ] {
            let (c, measured) = offset_tube_circle(offset);
            assert!(measured > 0.0);
            let p = find(&c, angular(measured.next_up())).expect("under the tolerance");
            assert_eq!(as_line(&p).velocity(), Vector2::new(0.0, 1.0));
            assert!(find(&c, angular(measured)).is_none(), "{offset:?}");
            assert!(
                find(&c, angular(measured.next_down())).is_none(),
                "{offset:?}"
            );
        }
    }
}

/// `(sqrt(x² + y²) - R)² + z² - r²` at `p`, zero on the torus.
fn implicit(p: Point3) -> f64 {
    let rho = p.x.hypot(p.y) - MAJOR;
    rho * rho + p.z * p.z - MINOR * MINOR
}

#[test]
fn a_villarceau_circle_lies_on_the_torus_and_has_none() {
    // The plane through the centre tilted about x by `asin(r / R)` cuts the
    // torus in two circles of radius `R`, centred at `(±r, 0, 0)`.
    let tilt = (MINOR / MAJOR).asin();
    let normal = Vector3::new(0.0, -tilt.sin(), tilt.cos());
    for centre in [Point3::new(MINOR, 0.0, 0.0), Point3::new(-MINOR, 0.0, 0.0)] {
        let f = frame(centre, normal, Vector3::new(1.0, 0.0, 0.0));
        let c = circle(f, MAJOR, ParameterRange::FULL_TURN);
        for i in 0..32 {
            let t = f64::from(i) * 0.2;
            assert!(implicit(c.evaluate(t).unwrap()).abs() <= 1e-13, "{t}");
        }
        assert!(find(&c, Tolerance::default()).is_none());
    }
}

#[test]
fn a_circle_square_to_the_axis_centred_on_the_core_circle_but_not_round_the_tube_has_none() {
    // Its axis is square to the torus's and its centre is on the core circle,
    // but its plane does not hold the axis.
    let t = Tolerance::default();
    let f = frame(
        Point3::new(MAJOR, 0.0, 0.0),
        Vector3::new(1.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
    );
    assert!(find(&circle(f, MINOR, range(-0.5, 0.5)), t).is_none());
    // A plane parallel to one through the axis, off it, centred on the core
    // circle.
    let y = 1.0;
    let centre = Point3::new((MAJOR * MAJOR - y * y).sqrt(), y, 0.0);
    let off = frame(
        centre,
        Vector3::new(0.0, -1.0, 0.0),
        Vector3::new(1.0, 0.0, 0.0),
    );
    assert!(find(&circle(off, MINOR, range(-0.5, 0.5)), t).is_none());
}

#[test]
fn other_circles_on_a_torus_have_none() {
    let t = Tolerance::default();
    // A circle on the outer equator's sphere, tilted by 45 degrees.
    let tilted = frame(
        origin(),
        Vector3::new(1.0, 0.0, 1.0),
        Vector3::new(0.0, 1.0, 0.0),
    );
    assert!(find(&circle(tilted, MAJOR + MINOR, ParameterRange::FULL_TURN), t).is_none());
    // A circle about the axis of the core circle's radius, in a plane
    // through the axis: square, but centred on the axis.
    let through = frame(
        origin(),
        Vector3::new(0.0, -1.0, 0.0),
        Vector3::new(1.0, 0.0, 0.0),
    );
    assert!(find(&circle(through, MAJOR, range(-0.5, 0.5)), t).is_none());
}

#[test]
fn lines_and_ellipses_on_a_torus_have_none() {
    let t = Tolerance::default();
    // A line cannot lie on a torus: these touch it, along the top and
    // across the outer equator.
    for (start, direction) in [
        (Point3::new(MAJOR, 0.0, MINOR), Vector3::new(0.0, 1.0, 0.0)),
        (
            Point3::new(MAJOR + MINOR, 0.0, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
        ),
        (Point3::new(MAJOR, 0.0, 0.0), Vector3::new(1.0, 0.0, 0.0)),
    ] {
        let line = Line::new(start, direction, range(-0.5, 0.5), t).unwrap();
        assert!(find(&line, t).is_none());
    }
    // Ellipses in a parallel's plane and in a tube circle's, with equal
    // radii and not.
    let flat = frame(
        origin(),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
    );
    let upright = frame(
        Point3::new(MAJOR, 0.0, 0.0),
        Vector3::new(0.0, -1.0, 0.0),
        Vector3::new(1.0, 0.0, 0.0),
    );
    for (f, radius) in [(flat, MAJOR + MINOR), (upright, MINOR)] {
        for y_radius in [radius, radius * 0.5] {
            let e = Ellipse::new(f, radius, y_radius, ParameterRange::FULL_TURN, t).unwrap();
            assert!(find(&e, t).is_none());
        }
    }
}

#[test]
fn the_torus_s_domains_do_not_change_the_answer() {
    let t = Tolerance::default();
    let patch = Torus::new(world(), MAJOR, MINOR, range(1.0, 2.0), range(0.1, 0.2), t).unwrap();
    let tube = circle(
        frame(
            Point3::new(MAJOR, 0.0, 0.0),
            Vector3::new(0.0, -1.0, 0.0),
            Vector3::new(1.0, 0.0, 0.0),
        ),
        MINOR,
        range(0.0, 1.0),
    );
    let (parallel, _) = tilted_parallel(0.0);
    for c in [&tube as &dyn Curve, &parallel] {
        let on_patch = closed_form_pcurve(c, &patch, t).expect("a closed form");
        let on_whole = closed_form_pcurve(c, &torus(), t).expect("a closed form");
        assert_eq!(as_line(&on_patch), as_line(&on_whole));
    }
}
