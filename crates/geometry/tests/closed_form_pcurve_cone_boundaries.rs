//! Where `closed_form_pcurve` stops having an answer on a cone. The tests
//! are exact zeros, as on a plane or a cylinder: no tolerance is read.
//! - A line exactly square to the axis has none; the smallest step off
//!   square has one.
//! - A line exactly on the axis at both ends has none; the smallest step off
//!   it has one.
//! - A circle exactly square to the axis has none; the smallest step off
//!   square has one.
//! - An ellipse has none.

use numeric::Tolerance;
use rcad_geometry::{
    Circle, Cone, Curve, Curve2, Ellipse, Frame, Line, Line2, ParameterRange, Point3, Surface,
    Vector2, Vector3, closed_form_pcurve,
};
use std::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

/// The smallest positive `f64`.
const TINY: f64 = 5e-324;

fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

fn frame(origin: Point3, z: Vector3, x: Vector3) -> Frame {
    Frame::new(origin, z, x, Tolerance::default()).unwrap()
}

fn world() -> Frame {
    frame(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
    )
}

fn cone_on(f: Frame, radius: f64, half_angle: f64) -> Cone {
    Cone::new(
        f,
        radius,
        half_angle,
        range(-PI, PI),
        range(-1.0, 10.0),
        Tolerance::default(),
    )
    .unwrap()
}

/// Radius 1 at `v = 0`, half-angle 0.5: the apex is at `v = -1.83`.
fn cone() -> Cone {
    cone_on(world(), 1.0, 0.5)
}

fn find(curve: &dyn Curve, surface: &dyn Surface) -> Option<Arc<dyn Curve2 + Send + Sync>> {
    closed_form_pcurve(curve, surface, Tolerance::default())
}

fn as_line(p: &Arc<dyn Curve2 + Send + Sync>) -> Line2 {
    *p.as_any().downcast_ref::<Line2>().expect("a Line2")
}

fn line(origin: Point3, direction: Vector3, domain: ParameterRange) -> Line {
    Line::new(origin, direction, domain, Tolerance::default()).unwrap()
}

#[test]
fn a_line_square_to_a_cone_s_axis_has_none_and_the_next_float_either_side_has_one() {
    let at = Point3::new(1.0, 0.0, 0.0);
    assert!(
        find(
            &line(at, Vector3::new(0.0, 1.0, 0.0), range(0.0, 1.0)),
            &cone()
        )
        .is_none()
    );
    for rise in [TINY, -TINY] {
        let l = line(at, Vector3::new(0.0, 1.0, rise), range(0.0, 1.0));
        assert_eq!(l.direction().z, rise);
        let p = find(&l, &cone()).unwrap();
        assert_eq!(as_line(&p).velocity(), Vector2::new(0.0, rise));
    }
}

/// A line on the axis has no angle about it at either end.
#[test]
fn a_line_exactly_on_the_axis_has_none_and_the_next_float_off_it_has_one() {
    let up = Vector3::new(0.0, 0.0, 1.0);
    let on = line(Point3::new(0.0, 0.0, 1.0), up, range(-0.5, 2.0));
    assert!(find(&on, &cone()).is_none());
    for (x, y, u) in [(TINY, 0.0, 0.0), (0.0, TINY, FRAC_PI_2), (-TINY, 0.0, PI)] {
        let off = line(Point3::new(x, y, 1.0), up, range(-0.5, 2.0));
        let p = find(&off, &cone()).unwrap();
        assert_eq!(as_line(&p).origin().u, u);
    }
}

/// No tolerance is read: a line on the axis to well within the linear
/// tolerance still takes its angle from where it is.
#[test]
fn a_line_on_the_axis_within_the_tolerance_still_has_one() {
    let linear = Tolerance::default().linear();
    let near = line(
        Point3::new(0.0, linear / 10.0, 1.0),
        Vector3::new(0.0, 0.0, 1.0),
        range(0.0, 2.0),
    );
    let p = find(&near, &cone()).unwrap();
    assert_eq!(as_line(&p).origin().u, FRAC_PI_2);
}

/// Each end's distance from the axis is compared with `>`: at equal
/// distances the start gives `u`, and an end one ulp farther gives it.
#[test]
fn a_ruling_s_u_comes_from_the_end_farther_from_the_axis_and_the_start_on_a_tie() {
    let surface = cone_on(world(), 10.0, 0.5);
    let through = |domain| {
        let l = line(
            Point3::new(0.0, 0.0, 0.0),
            Vector3::new(0.6, 0.0, 0.8),
            domain,
        );
        let (start, end) = (
            l.evaluate(l.domain().start()).unwrap(),
            l.evaluate(l.domain().end()).unwrap(),
        );
        (l, start.x.abs(), end.x.abs())
    };
    let (tie, start, end) = through(range(-5.0, 5.0));
    assert_eq!(start, end);
    assert_eq!(as_line(&find(&tie, &surface).unwrap()).origin().u, PI);

    let (longer_end, start, end) = through(range(-5.0, 5f64.next_up()));
    assert!(end > start);
    let u = as_line(&find(&longer_end, &surface).unwrap()).origin().u;
    assert_eq!(u, 0.0);
    assert!(u.is_sign_positive());

    let (longer_start, start, end) = through(range((-5f64).next_down(), 5.0));
    assert!(start > end);
    assert_eq!(
        as_line(&find(&longer_start, &surface).unwrap()).origin().u,
        PI
    );
}

/// How far a line is from the surface is not checked, as on a cylinder: a
/// line one ulp off a ruling, in direction or in place, still gets the
/// p-curve of the ruling through its far end. Whether a line coincides with
/// a ruling cannot be told by an exact zero in a skew frame, where the
/// ruling's own direction is rounded.
#[test]
fn a_line_one_ulp_off_a_ruling_gets_the_p_curve_of_its_far_end() {
    let (sin, cos) = 0.5_f64.sin_cos();
    let ruling = line(
        Point3::new(1.0, 0.0, 0.0),
        Vector3::new(sin, 0.0, cos),
        range(0.0, 3.0),
    );
    let exact = as_line(&find(&ruling, &cone()).unwrap());
    assert_eq!(exact.origin().u, 0.0);

    let turned = line(
        Point3::new(1.0, 0.0, 0.0),
        Vector3::new(sin, TINY, cos),
        range(0.0, 3.0),
    );
    let moved = line(
        Point3::new(1f64.next_up(), 0.0, 0.0),
        Vector3::new(sin, 0.0, cos),
        range(0.0, 3.0),
    );
    for off in [turned, moved] {
        let p = as_line(&find(&off, &cone()).unwrap());
        assert_eq!(p.velocity(), exact.velocity());
        assert!(p.origin().u.abs() <= 1e-300);
    }
}

fn circle(f: Frame, radius: f64) -> Circle {
    Circle::new(f, radius, range(0.0, 1.0), Tolerance::default()).unwrap()
}

/// A frame whose z axis is `(1, 0, z)` normalized and whose x axis is model
/// y, so that its z axis meets model z in a dot product of exactly `z`.
fn facing(z: f64) -> Frame {
    let f = frame(
        Point3::new(0.0, 0.0, 2.0),
        Vector3::new(1.0, 0.0, z),
        Vector3::new(0.0, 1.0, 0.0),
    );
    assert_eq!(f.z_axis().dot(world().z_axis()), z);
    f
}

#[test]
fn a_circle_square_to_a_cone_s_axis_has_none_and_the_next_float_either_side_has_one() {
    let r = 1.0 + 2.0 * 0.5_f64.tan();
    assert!(find(&circle(facing(0.0), r), &cone()).is_none());
    let above = find(&circle(facing(TINY), r), &cone()).unwrap();
    assert_eq!(as_line(&above).velocity(), Vector2::new(1.0, 0.0));
    let below = find(&circle(facing(-TINY), r), &cone()).unwrap();
    assert_eq!(as_line(&below).velocity(), Vector2::new(-1.0, 0.0));
}

/// A tilted circle cannot lie on a cone, whose plane sections that are not
/// square to its axis are ellipses. Distance is not checked, as on a
/// cylinder: a circle one ulp off the axis gets the p-curve of the circle
/// about the axis through its centre and start. An exact test for "about
/// the axis" would refuse true circles too, since a frame built on the
/// cone's own z axis may not keep its bits once normalized.
#[test]
fn a_circle_one_ulp_off_a_cone_s_axis_gets_the_p_curve_of_the_circle_about_it() {
    let at = Point3::new(0.0, 0.0, 2.0);
    let x = Vector3::new(1.0, 0.0, 0.0);
    let r = 1.0 + 2.0 * 0.5_f64.tan();
    for z in [1.0, -1.0] {
        let along = circle(frame(at, Vector3::new(0.0, 0.0, z), x), r);
        let exact = as_line(&find(&along, &cone()).unwrap());
        assert_eq!(exact.velocity(), Vector2::new(z, 0.0));
        for (dx, dy) in [(TINY, 0.0), (-TINY, 0.0), (0.0, TINY), (0.0, -TINY)] {
            let off = circle(frame(at, Vector3::new(dx, dy, z), x), r);
            assert_ne!(off.frame().z_axis(), along.frame().z_axis());
            assert_eq!(as_line(&find(&off, &cone()).unwrap()), exact);
        }
    }
}

/// No tolerance is read: a circle tilted far less than the angular
/// tolerance is treated as any other tilted circle.
#[test]
fn a_circle_tilted_within_the_angular_tolerance_has_one() {
    let tilt = Tolerance::default().angular() / 100.0;
    let f = frame(
        Point3::new(0.0, 0.0, 2.0),
        Vector3::new(tilt.sin(), 0.0, tilt.cos()),
        Vector3::new(1.0, 0.0, 0.0),
    );
    let p = find(&circle(f, 1.0 + 2.0 * 0.5_f64.tan()), &cone()).unwrap();
    assert_eq!(as_line(&p).velocity(), Vector2::new(1.0, 0.0));
}

/// An ellipse cut from a cone by a plane tilted by `tilt` from square to
/// its axis, the apex at the origin; its points are checked against the
/// cone's implicit equation before it is used.
fn oblique_section(half_angle: f64, height: f64, tilt: f64) -> Ellipse {
    let (k, m) = (half_angle.tan(), tilt.tan());
    // Where the plane z = height + x tan(tilt) meets the cone in y = 0.
    let x1 = height * k / (1.0 - m * k);
    let x2 = -height * k / (1.0 + m * k);
    let xc = (x1 + x2) / 2.0;
    let zc = height + xc * m;
    let major = (x1 - x2) / 2.0 / tilt.cos();
    let minor = ((zc * k).powi(2) - xc * xc).sqrt();
    let f = frame(
        Point3::new(xc, 0.0, zc),
        Vector3::new(-tilt.sin(), 0.0, tilt.cos()),
        Vector3::new(tilt.cos(), 0.0, tilt.sin()),
    );
    let ellipse = Ellipse::new(
        f,
        major,
        minor,
        ParameterRange::FULL_TURN,
        Tolerance::default(),
    )
    .unwrap();
    for i in 0..16 {
        let p = ellipse.evaluate(f64::from(i) * 0.4).unwrap();
        assert!((p.x.hypot(p.y) - p.z * k).abs() <= 1e-12, "{p:?}");
    }
    ellipse
}

#[test]
fn an_ellipse_cut_obliquely_from_a_cone_has_no_closed_form() {
    let surface = Cone::new(
        world(),
        0.0,
        0.5,
        range(-PI, PI),
        range(0.0, 10.0),
        Tolerance::default(),
    )
    .unwrap();
    for tilt in [0.1, 0.3, -0.4] {
        let ellipse = oblique_section(0.5, 2.0, tilt);
        assert!(find(&ellipse, &surface).is_none());
    }
}

/// An ellipse stays an ellipse, even with equal radii about the axis.
#[test]
fn an_ellipse_about_a_cone_s_axis_with_equal_radii_has_none() {
    let r = 1.0 + 2.0 * 0.5_f64.tan();
    let f = frame(
        Point3::new(0.0, 0.0, 2.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
    );
    let ellipse = Ellipse::new(f, r, r, range(0.0, 1.0), Tolerance::default()).unwrap();
    assert!(find(&ellipse, &cone()).is_none());
}

/// The cone's domains and the tolerance are not read: the same curve on
/// cones that differ only in them, at any tolerance, has the same p-curve.
#[test]
fn a_cone_s_domains_and_the_tolerance_do_not_change_the_answer() {
    let (sin, cos) = 0.5_f64.sin_cos();
    let ruling = line(
        Point3::new(0.3, 0.9, 0.0),
        Vector3::new(sin * 0.3, sin * 0.9, cos),
        range(-1.0, 3.0),
    );
    let r = 1.0 + 2.0 * 0.5_f64.tan();
    let section = circle(
        frame(
            Point3::new(0.0, 0.0, 2.0),
            Vector3::new(0.0, 0.0, 1.0),
            Vector3::new(0.0, 1.0, 0.0),
        ),
        r,
    );
    let narrow = Cone::new(
        world(),
        1.0,
        0.5,
        range(2.0, 2.5),
        range(5.0, 6.0),
        Tolerance::default(),
    )
    .unwrap();
    let coarse = Tolerance::new(1e-3, 1e-3).unwrap();
    let curves: [&dyn Curve; 2] = [&ruling, &section];
    for curve in curves {
        let p = as_line(&find(curve, &cone()).unwrap());
        assert_eq!(as_line(&find(curve, &narrow).unwrap()), p);
        let q = closed_form_pcurve(curve, &cone(), coarse).unwrap();
        assert_eq!(as_line(&q), p);
    }
}

/// Which side of the apex the far end is on is judged by the radius there,
/// `r(v)`, with `>= 0.0`: at exactly zero it is the cone's own side, so its
/// angle is kept, and just past the apex it is turned half a turn. The line
/// is not on the cone; only its far end's side is read.
#[test]
fn a_far_end_at_radius_exactly_zero_is_on_the_cone_s_own_side() {
    let surface = Cone::new(
        world(),
        0.0,
        0.5,
        range(-PI, PI),
        range(0.0, 10.0),
        Tolerance::default(),
    )
    .unwrap();
    let from = |v: f64| {
        let start = Point3::new(1.0, 0.0, v);
        let l = Line::between(start, Point3::new(0.5, 0.0, v + 1.0), Tolerance::default()).unwrap();
        as_line(&find(&l, &surface).unwrap()).origin().u
    };
    assert_eq!(from(0.0), 0.0);
    assert_eq!(from(-TINY), PI);
    assert_eq!(from(TINY), 0.0);
}

/// The same rule for a circle, judged at its centre: one whose centre is
/// exactly at the apex, where `r(v)` is zero, keeps its start's angle, and
/// one whose centre is one step past it is turned half a turn. Neither is on
/// the cone, which a circle of any radius at the apex cannot be.
#[test]
fn a_circle_centred_at_radius_exactly_zero_is_on_the_cone_s_own_side() {
    let surface = Cone::new(
        world(),
        0.0,
        0.5,
        range(-PI, PI),
        range(0.0, 10.0),
        Tolerance::default(),
    )
    .unwrap();
    let at = |v: f64| {
        let f = frame(
            Point3::new(0.0, 0.0, v),
            Vector3::new(0.0, 0.0, 1.0),
            Vector3::new(1.0, 0.0, 0.0),
        );
        as_line(&find(&circle(f, 1.0), &surface).unwrap()).origin()
    };
    assert_eq!(at(0.0).u, 0.0);
    assert_eq!(at(TINY).u, 0.0);
    let past = at(-TINY);
    assert!((past.u - PI).abs() <= 1e-14, "{}", past.u);
    assert_eq!(past.v, -TINY);
}
