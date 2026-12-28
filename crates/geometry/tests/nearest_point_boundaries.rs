//! Boundary tests for the nearest point (P5-4): the points with no single
//! nearest point, both sides of a seam, the ends of a domain, bad input.
//!
//! Assumed: `GeometryError::AmbiguousNearest { point }` for a point on the
//! cylinder's axis or the circle's axis within the linear tolerance
//! (`<=` is an error, so exactly the tolerance fails), and at the centre of
//! an ellipse. See `nearest_point.rs` for the rest of the assumed API.

use numeric::Tolerance;
use rcad_geometry::{
    Circle, Cylinder, Ellipse, Frame, GeometryError, Line, ParameterRange, Plane, Point3, Vector3,
};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

fn tol() -> Tolerance {
    Tolerance::default()
}

fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

fn world() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tol(),
    )
    .unwrap()
}

fn ambiguous<T: std::fmt::Debug>(result: Result<T, GeometryError>) {
    assert!(
        matches!(result, Err(GeometryError::AmbiguousNearest { .. })),
        "{result:?}"
    );
}

fn cylinder(u_domain: ParameterRange) -> Cylinder {
    Cylinder::new(world(), 2.0, u_domain, range(-1.0, 3.0), tol()).unwrap()
}

// ---- axes and centres ----

#[test]
fn cylinder_point_on_the_axis_is_ambiguous() {
    let c = cylinder(ParameterRange::FULL_TURN);
    for z in [-1.0, 0.0, 2.5, 3.0, 50.0] {
        ambiguous(c.nearest_point(Point3::new(0.0, 0.0, z), tol()));
    }
}

#[test]
fn cylinder_distance_from_the_axis_at_the_tolerance_both_sides() {
    let c = cylinder(ParameterRange::FULL_TURN);
    let t = tol().linear();
    ambiguous(c.nearest_point(Point3::new(t.next_down(), 0.0, 1.0), tol()));
    ambiguous(c.nearest_point(Point3::new(t, 0.0, 1.0), tol()));
    let found = c
        .nearest_point(Point3::new(t.next_up(), 0.0, 1.0), tol())
        .unwrap();
    assert!((found.u - 0.0).abs() <= 1e-9 || (found.u - TAU).abs() <= 1e-9);
    assert_eq!(found.v, 1.0);
}

#[test]
fn cylinder_uses_the_tolerance_it_is_given() {
    let c = cylinder(ParameterRange::FULL_TURN);
    let loose = Tolerance::new(1e-2, tol().angular()).unwrap();
    ambiguous(c.nearest_point(Point3::new(5e-3, 0.0, 1.0), loose));
    assert!(c.nearest_point(Point3::new(5e-3, 0.0, 1.0), tol()).is_ok());
}

#[test]
fn circle_point_on_the_axis_is_ambiguous_with_or_without_height() {
    let c = Circle::new(world(), 2.0, ParameterRange::FULL_TURN, tol()).unwrap();
    for z in [0.0, 1.0, -7.0] {
        ambiguous(c.nearest_point(Point3::new(0.0, 0.0, z), tol()));
    }
    let t = tol().linear();
    ambiguous(c.nearest_point(Point3::new(t, 0.0, 0.0), tol()));
    assert!(
        c.nearest_point(Point3::new(t.next_up(), 0.0, 0.0), tol())
            .is_ok()
    );
}

#[test]
fn ellipse_centre_is_ambiguous() {
    let e = Ellipse::new(world(), 4.0, 2.0, ParameterRange::FULL_TURN, tol()).unwrap();
    ambiguous(e.nearest_point(Point3::new(0.0, 0.0, 0.0), tol()));
    let round = Ellipse::new(world(), 3.0, 3.0, ParameterRange::FULL_TURN, tol()).unwrap();
    ambiguous(round.nearest_point(Point3::new(0.0, 0.0, 2.0), tol()));
}

#[test]
fn ellipse_on_the_major_axis_inside_the_evolute_is_ambiguous() {
    // a = 4, b = 2: the evolute meets the major axis at |x| = (a^2 - b^2) / a = 3.
    let e = Ellipse::new(world(), 4.0, 2.0, ParameterRange::FULL_TURN, tol()).unwrap();
    for x in [3.0f64.next_down(), 1.0, -1.0, -(3.0f64.next_down())] {
        ambiguous(e.nearest_point(Point3::new(x, 0.0, 5.0), tol()));
    }
    let t = tol().linear();
    ambiguous(e.nearest_point(Point3::new(2.0, t, 0.0), tol()));
    assert!(
        e.nearest_point(Point3::new(2.0, t.next_up(), 0.0), tol())
            .is_ok()
    );
}

#[test]
fn ellipse_on_the_major_axis_at_and_past_the_evolute_end_has_one_foot() {
    let e = Ellipse::new(world(), 4.0, 2.0, ParameterRange::FULL_TURN, tol()).unwrap();
    for x in [3.0, 3.0f64.next_up(), 3.5, 9.0] {
        let n = e.nearest_point(Point3::new(x, 0.0, 0.0), tol()).unwrap();
        assert!(n.parameter.abs() <= 1e-9 || (n.parameter - TAU).abs() <= 1e-9);
        assert!((n.distance - (4.0 - x).abs()).abs() <= 1e-9);
    }
}

#[test]
fn ellipse_clearly_off_the_major_axis_inside_the_evolute_is_not_ambiguous() {
    let e = Ellipse::new(world(), 4.0, 2.0, ParameterRange::FULL_TURN, tol()).unwrap();
    let n = e.nearest_point(Point3::new(1.0, 0.01, 0.0), tol()).unwrap();
    assert!(
        n.parameter > 0.0 && n.parameter < FRAC_PI_2,
        "{}",
        n.parameter
    );
    let n = e
        .nearest_point(Point3::new(1.0, -0.01, 0.0), tol())
        .unwrap();
    assert!(n.parameter > 3.0 * FRAC_PI_2, "{}", n.parameter);
}

#[test]
fn ellipse_with_the_longer_radius_along_y_is_ambiguous_on_the_y_axis() {
    let e = Ellipse::new(world(), 2.0, 4.0, ParameterRange::FULL_TURN, tol()).unwrap();
    ambiguous(e.nearest_point(Point3::new(0.0, 3.0f64.next_down(), 0.0), tol()));
    ambiguous(e.nearest_point(Point3::new(0.0, -1.0, 2.0), tol()));
    assert!(e.nearest_point(Point3::new(0.0, 3.0, 0.0), tol()).is_ok());
    assert!(
        e.nearest_point(Point3::new(0.0, 3.0f64.next_up(), 0.0), tol())
            .is_ok()
    );
    assert!(e.nearest_point(Point3::new(1.0, 1.0, 0.0), tol()).is_ok());
}

// ---- seams ----

#[test]
fn cylinder_both_sides_of_the_seam_in_a_full_turn() {
    let c = cylinder(ParameterRange::FULL_TURN);
    let at = |a: f64| Point3::new(5.0 * a.cos(), 5.0 * a.sin(), 1.0);
    let after = c.nearest_point(at(1e-6), tol()).unwrap();
    assert!((after.u - 1e-6).abs() <= 1e-9);
    let before = c.nearest_point(at(-1e-6), tol()).unwrap();
    assert!((before.u - (TAU - 1e-6)).abs() <= 1e-9);
    let on = c.nearest_point(at(0.0), tol()).unwrap();
    assert!(on.u == 0.0 || (on.u - TAU).abs() <= 1e-9, "{}", on.u);
}

#[test]
fn cylinder_seam_in_the_middle_of_a_signed_domain() {
    let c = cylinder(range(-PI, PI));
    let at = |a: f64| Point3::new(5.0 * a.cos(), 5.0 * a.sin(), 0.0);
    assert!((c.nearest_point(at(PI - 1e-6), tol()).unwrap().u - (PI - 1e-6)).abs() <= 1e-9);
    assert!((c.nearest_point(at(-PI + 1e-6), tol()).unwrap().u - (-PI + 1e-6)).abs() <= 1e-9);
    let on = c.nearest_point(Point3::new(-5.0, 0.0, 0.0), tol()).unwrap();
    assert!((on.u.abs() - PI).abs() <= 1e-9, "{}", on.u);
}

#[test]
fn partial_arc_domain_end_is_a_domain_end_not_a_seam() {
    let c = Circle::new(world(), 2.0, range(0.0, FRAC_PI_2), tol()).unwrap();
    let just_past = Point3::new(3.0 * (-1e-6f64).cos(), 3.0 * (-1e-6f64).sin(), 0.0);
    assert_eq!(c.nearest_point(just_past, tol()).unwrap().parameter, 0.0);
    let inside = Point3::new(3.0 * 1e-6_f64.cos(), 3.0 * 1e-6_f64.sin(), 0.0);
    assert!((c.nearest_point(inside, tol()).unwrap().parameter - 1e-6).abs() <= 1e-9);
}

// ---- ends of a domain ----

#[test]
fn line_exactly_at_the_ends_and_one_ulp_past() {
    let line = Line::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(1.0, 0.0, 0.0),
        range(2.0, 5.0),
        tol(),
    )
    .unwrap();
    for (x, expected) in [
        (2.0, 2.0),
        (2.0f64.next_down(), 2.0),
        (2.0f64.next_up(), 2.0f64.next_up()),
        (5.0, 5.0),
        (5.0f64.next_down(), 5.0f64.next_down()),
        (5.0f64.next_up(), 5.0),
    ] {
        let n = line.nearest_point(Point3::new(x, 1.0, 0.0)).unwrap();
        assert_eq!(n.parameter, expected, "x = {x}");
        assert_eq!(n.distance, 1.0f64.hypot(x - expected));
    }
}

#[test]
fn plane_exactly_at_the_ends_and_one_ulp_past() {
    let p = Plane::new(world(), range(0.0, 2.0), range(-1.0, 1.0), tol()).unwrap();
    let found = p.nearest_point(Point3::new(2.0, 1.0, 0.5)).unwrap();
    assert_eq!((found.u, found.v, found.distance), (2.0, 1.0, 0.5));
    let found = p
        .nearest_point(Point3::new(2.0f64.next_up(), 1.0f64.next_up(), 0.0))
        .unwrap();
    assert_eq!((found.u, found.v), (2.0, 1.0));
    let found = p
        .nearest_point(Point3::new(0.0f64.next_down(), (-1.0f64).next_down(), 0.0))
        .unwrap();
    assert_eq!((found.u, found.v), (0.0, -1.0));
    let found = p
        .nearest_point(Point3::new(2.0f64.next_down(), 1.0f64.next_down(), 0.0))
        .unwrap();
    assert_eq!(
        (found.u, found.v, found.distance),
        (2.0f64.next_down(), 1.0f64.next_down(), 0.0)
    );
}

#[test]
fn cylinder_height_exactly_at_the_ends_and_one_ulp_past() {
    let c = cylinder(ParameterRange::FULL_TURN);
    for (z, expected) in [
        (3.0, 3.0),
        (3.0f64.next_up(), 3.0),
        (3.0f64.next_down(), 3.0f64.next_down()),
        (-1.0, -1.0),
        ((-1.0f64).next_down(), -1.0),
        ((-1.0f64).next_up(), (-1.0f64).next_up()),
    ] {
        let found = c.nearest_point(Point3::new(5.0, 0.0, z), tol()).unwrap();
        assert_eq!(found.v, expected, "z = {z}");
    }
}

#[test]
fn ellipse_at_the_ends_of_its_axes() {
    let e = Ellipse::new(world(), 4.0, 2.0, ParameterRange::FULL_TURN, tol()).unwrap();
    for (p, u) in [
        (Point3::new(6.0, 0.0, 0.0), 0.0),
        (Point3::new(0.0, 3.5, 0.0), FRAC_PI_2),
        (Point3::new(0.0, -3.5, 0.0), 3.0 * FRAC_PI_2),
    ] {
        let n = e.nearest_point(p, tol()).unwrap();
        assert!((n.parameter - u).abs() <= 1e-9 || (n.parameter - u - TAU).abs() <= 1e-9);
    }
    let n = e.nearest_point(Point3::new(0.0, 0.0, 9.0), tol());
    ambiguous(n);
}

// ---- bad input ----

#[test]
fn non_finite_points_are_a_typed_error_for_every_shape() {
    let bad = Point3::new(f64::NAN, 0.0, 0.0);
    let line = Line::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(1.0, 0.0, 0.0),
        range(0.0, 1.0),
        tol(),
    )
    .unwrap();
    let circle = Circle::new(world(), 2.0, ParameterRange::FULL_TURN, tol()).unwrap();
    let ellipse = Ellipse::new(world(), 4.0, 2.0, ParameterRange::FULL_TURN, tol()).unwrap();
    let plane = Plane::new(world(), range(0.0, 1.0), range(0.0, 1.0), tol()).unwrap();
    let cyl = cylinder(ParameterRange::FULL_TURN);
    for p in [
        bad,
        Point3::new(0.0, f64::INFINITY, 0.0),
        Point3::new(0.0, 0.0, f64::NEG_INFINITY),
    ] {
        assert_eq!(
            line.nearest_point(p).unwrap_err(),
            GeometryError::NonFinitePoint
        );
        assert_eq!(
            circle.nearest_point(p, tol()).unwrap_err(),
            GeometryError::NonFinitePoint
        );
        assert_eq!(
            ellipse.nearest_point(p, tol()).unwrap_err(),
            GeometryError::NonFinitePoint
        );
        assert_eq!(
            plane.nearest_point(p).unwrap_err(),
            GeometryError::NonFinitePoint
        );
        assert_eq!(
            cyl.nearest_point(p, tol()).unwrap_err(),
            GeometryError::NonFinitePoint
        );
    }
}
