//! Boundary tests for the nearest point on `Cone`, `Sphere` and `Torus`
//! (P5-4, the second half): the points with no single nearest point, both
//! sides of a seam, the ends of a domain, bad input.
//!
//! Assumed, as for `Cylinder`: `GeometryError::AmbiguousNearest { point }`
//! for a point within the linear tolerance of the axis of a cone or torus,
//! `<=` being an error, so exactly the tolerance fails. A sphere's centre is
//! ambiguous in the same way; on its axis the pole is the nearest point if
//! the domain reaches a circle of latitude of a radius at most the tolerance
//! (the sphere's own rule for an undefined normal), and ambiguous if not.
//! A torus point within the tolerance of the circle that the tube's centre
//! follows is ambiguous too, as the centre of a circle is.

use numeric::Tolerance;
use rcad_geometry::{
    Cone, Frame, GeometryError, ParameterRange, Point3, Sphere, Surface, SurfaceNearest, Torus,
    Vector3,
};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

const HALF_ANGLE: f64 = 0.5;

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

fn cone(u_domain: ParameterRange) -> Cone {
    Cone::new(world(), 2.0, HALF_ANGLE, u_domain, range(-1.0, 4.0), tol()).unwrap()
}

fn sphere(u_domain: ParameterRange, v_domain: ParameterRange) -> Sphere {
    Sphere::new(world(), 2.0, u_domain, v_domain, tol()).unwrap()
}

fn whole_sphere() -> Sphere {
    sphere(ParameterRange::FULL_TURN, range(-FRAC_PI_2, FRAC_PI_2))
}

fn torus(u_domain: ParameterRange, v_domain: ParameterRange) -> Torus {
    Torus::new(world(), 5.0, 2.0, u_domain, v_domain, tol()).unwrap()
}

fn whole_torus() -> Torus {
    torus(ParameterRange::FULL_TURN, ParameterRange::FULL_TURN)
}

fn near(actual: f64, expected: f64) {
    assert!((actual - expected).abs() <= 1e-9, "{actual} vs {expected}");
}

/// `actual` is `expected` or the same angle a turn on.
fn near_or_a_turn_on(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-9 || (actual - expected - TAU).abs() <= 1e-9,
        "{actual} vs {expected}"
    );
}

// ---- axes and centres ----

#[test]
fn cone_point_on_the_axis_is_ambiguous() {
    let c = cone(ParameterRange::FULL_TURN);
    for z in [-3.0, -1.0, 0.0, 2.5, 4.0, 50.0] {
        ambiguous(c.nearest_point(Point3::new(0.0, 0.0, z), tol()));
    }
}

#[test]
fn cone_distance_from_the_axis_at_the_tolerance_both_sides() {
    let c = cone(ParameterRange::FULL_TURN);
    let t = tol().linear();
    ambiguous(c.nearest_point(Point3::new(t.next_down(), 0.0, 1.0), tol()));
    ambiguous(c.nearest_point(Point3::new(t, 0.0, 1.0), tol()));
    let found = c
        .nearest_point(Point3::new(t.next_up(), 0.0, 1.0), tol())
        .unwrap();
    near_or_a_turn_on(found.u, 0.0);
}

#[test]
fn cone_uses_the_tolerance_it_is_given() {
    let c = cone(ParameterRange::FULL_TURN);
    let loose = Tolerance::new(1e-2, tol().angular()).unwrap();
    ambiguous(c.nearest_point(Point3::new(5e-3, 0.0, 1.0), loose));
    assert!(c.nearest_point(Point3::new(5e-3, 0.0, 1.0), tol()).is_ok());
}

#[test]
fn torus_point_on_the_axis_is_ambiguous() {
    let t = whole_torus();
    for z in [-3.0, 0.0, 2.0, 50.0] {
        ambiguous(t.nearest_point(Point3::new(0.0, 0.0, z), tol()));
    }
}

#[test]
fn torus_distance_from_the_axis_at_the_tolerance_both_sides() {
    let torus = whole_torus();
    let t = tol().linear();
    ambiguous(torus.nearest_point(Point3::new(t.next_down(), 0.0, 0.5), tol()));
    ambiguous(torus.nearest_point(Point3::new(t, 0.0, 0.5), tol()));
    let found = torus
        .nearest_point(Point3::new(t.next_up(), 0.0, 0.0), tol())
        .unwrap();
    near_or_a_turn_on(found.u, 0.0);
    near(found.v, PI);
    near(found.distance, 3.0 - t);
}

#[test]
fn torus_uses_the_tolerance_it_is_given() {
    let torus = whole_torus();
    let loose = Tolerance::new(1e-2, tol().angular()).unwrap();
    ambiguous(torus.nearest_point(Point3::new(5e-3, 0.0, 0.5), loose));
    assert!(
        torus
            .nearest_point(Point3::new(5e-3, 0.0, 0.5), tol())
            .is_ok()
    );
}

#[test]
fn torus_point_on_the_circle_of_the_tube_centre_is_ambiguous() {
    let torus = whole_torus();
    for a in [0.0_f64, 1.0, 4.0] {
        ambiguous(torus.nearest_point(Point3::new(5.0 * a.cos(), 5.0 * a.sin(), 0.0), tol()));
    }
}

#[test]
fn torus_height_over_the_tube_centre_at_the_tolerance_both_sides() {
    let torus = whole_torus();
    let t = tol().linear();
    ambiguous(torus.nearest_point(Point3::new(5.0, 0.0, t.next_down()), tol()));
    ambiguous(torus.nearest_point(Point3::new(5.0, 0.0, t), tol()));
    let found = torus
        .nearest_point(Point3::new(5.0, 0.0, t.next_up()), tol())
        .unwrap();
    near(found.v, FRAC_PI_2);
    near(found.distance, 2.0 - t);
}

#[test]
fn sphere_centre_is_ambiguous() {
    let s = whole_sphere();
    for p in [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1e-7, -1e-7, 1e-7),
        Point3::new(0.0, 0.0, 1e-7),
        Point3::new(1e-7, 0.0, 0.0),
    ] {
        ambiguous(s.nearest_point(p, tol()));
    }
}

#[test]
fn sphere_distance_from_the_centre_at_the_tolerance_both_sides() {
    let s = whole_sphere();
    let t = tol().linear();
    for (p, q) in [
        (
            Point3::new(t.next_down(), 0.0, 0.0),
            Point3::new(t, 0.0, 0.0),
        ),
        (
            Point3::new(0.0, 0.0, t.next_down()),
            Point3::new(0.0, 0.0, t),
        ),
    ] {
        ambiguous(s.nearest_point(p, tol()));
        ambiguous(s.nearest_point(q, tol()));
    }
    let on_equator = s
        .nearest_point(Point3::new(t.next_up(), 0.0, 0.0), tol())
        .unwrap();
    near_or_a_turn_on(on_equator.u, 0.0);
    near(on_equator.v, 0.0);
    near(on_equator.distance, 2.0 - t);
    let on_pole = s
        .nearest_point(Point3::new(0.0, 0.0, t.next_up()), tol())
        .unwrap();
    near(on_pole.v, FRAC_PI_2);
    near(on_pole.distance, 2.0 - t);
}

#[test]
fn sphere_uses_the_tolerance_it_is_given() {
    let s = whole_sphere();
    let loose = Tolerance::new(1e-2, tol().angular()).unwrap();
    ambiguous(s.nearest_point(Point3::new(5e-3, 0.0, 0.0), loose));
    assert!(s.nearest_point(Point3::new(5e-3, 0.0, 0.0), tol()).is_ok());
}

#[test]
fn sphere_on_the_axis_has_the_pole_for_its_foot_if_the_domain_reaches_it() {
    let s = whole_sphere();
    for (z, v) in [(5.0, FRAC_PI_2), (0.5, FRAC_PI_2), (-5.0, -FRAC_PI_2)] {
        let found = s.nearest_point(Point3::new(0.0, 0.0, z), tol()).unwrap();
        assert_eq!((found.u, found.v), (0.0, v));
        near(found.distance, (z.abs() - 2.0).abs());
    }
    let strip = sphere(range(1.0, 2.0), range(0.0, FRAC_PI_2));
    let found = strip
        .nearest_point(Point3::new(0.0, 0.0, 5.0), tol())
        .unwrap();
    assert_eq!((found.u, found.v), (1.0, FRAC_PI_2));
}

#[test]
fn sphere_on_the_axis_is_ambiguous_if_the_domain_stops_short_of_the_pole() {
    for (v_domain, z) in [
        (range(-0.5, 0.5), 5.0),
        (range(-0.5, 0.5), -5.0),
        (range(0.0, FRAC_PI_2), -5.0),
        (range(-FRAC_PI_2, 0.0), 5.0),
        (range(-FRAC_PI_2, 1.5), 5.0),
    ] {
        let s = sphere(ParameterRange::FULL_TURN, v_domain);
        ambiguous(s.nearest_point(Point3::new(0.0, 0.0, z), tol()));
    }
}

#[test]
fn sphere_distance_from_the_axis_at_the_tolerance_both_sides() {
    let t = tol().linear();
    let whole = whole_sphere();
    let strip = sphere(ParameterRange::FULL_TURN, range(-0.5, 0.5));
    for z in [5.0_f64, -5.0] {
        let pole = z.signum() * FRAC_PI_2;
        for x in [t.next_down(), t] {
            let found = whole.nearest_point(Point3::new(x, 0.0, z), tol()).unwrap();
            assert_eq!((found.u, found.v), (0.0, pole));
            ambiguous(strip.nearest_point(Point3::new(x, 0.0, z), tol()));
        }
        let found = whole
            .nearest_point(Point3::new(t.next_up(), 0.0, z), tol())
            .unwrap();
        near(found.u, 0.0);
        assert!((found.v - pole).abs() <= t, "{}", found.v);
        let found = strip
            .nearest_point(Point3::new(t.next_up(), 0.0, z), tol())
            .unwrap();
        assert_eq!(found.v, z.signum() * 0.5);
    }
}

#[test]
fn sphere_pole_is_reached_by_a_circle_of_latitude_of_the_tolerance_radius() {
    let end = FRAC_PI_2 - 1e-3;
    let linear = 2.0 * end.cos();
    let loose = Tolerance::new(linear, tol().angular()).unwrap();
    let made = |end: f64| {
        Sphere::new(
            world(),
            2.0,
            ParameterRange::FULL_TURN,
            range(-0.5, end),
            loose,
        )
    };
    let p = Point3::new(0.0, 0.0, 5.0);
    let at = made(end).unwrap().nearest_point(p, loose).unwrap();
    assert_eq!((at.u, at.v), (0.0, end));
    let under = made(end.next_up())
        .unwrap()
        .nearest_point(p, loose)
        .unwrap();
    assert_eq!((under.u, under.v), (0.0, end.next_up()));
    ambiguous(made(end.next_down()).unwrap().nearest_point(p, loose));
}

#[test]
fn sphere_off_the_axis_is_not_ambiguous_on_a_strip_that_stops_short_of_the_pole() {
    let s = sphere(ParameterRange::FULL_TURN, range(-0.5, 0.5));
    let t = tol().linear();
    let found = s
        .nearest_point(Point3::new(t.next_up(), 0.0, 5.0), tol())
        .unwrap();
    near_or_a_turn_on(found.u, 0.0);
    assert_eq!(found.v, 0.5);
}

// ---- seams ----

#[test]
fn cone_both_sides_of_the_seam_in_a_full_turn() {
    let c = cone(ParameterRange::FULL_TURN);
    let at = |a: f64| Point3::new(5.0 * a.cos(), 5.0 * a.sin(), 1.0);
    let after = c.nearest_point(at(1e-6), tol()).unwrap();
    near(after.u, 1e-6);
    let before = c.nearest_point(at(-1e-6), tol()).unwrap();
    near(before.u, TAU - 1e-6);
    let on = c.nearest_point(at(0.0), tol()).unwrap();
    assert!(on.u == 0.0 || (on.u - TAU).abs() <= 1e-9, "{}", on.u);
}

#[test]
fn cone_seam_in_the_middle_of_a_signed_domain() {
    let c = cone(range(-PI, PI));
    let at = |a: f64| Point3::new(5.0 * a.cos(), 5.0 * a.sin(), 0.0);
    near(c.nearest_point(at(PI - 1e-6), tol()).unwrap().u, PI - 1e-6);
    near(
        c.nearest_point(at(-PI + 1e-6), tol()).unwrap().u,
        -PI + 1e-6,
    );
    let on = c.nearest_point(Point3::new(-5.0, 0.0, 0.0), tol()).unwrap();
    near(on.u.abs(), PI);
}

#[test]
fn sphere_both_sides_of_the_seam_in_a_full_turn() {
    let s = whole_sphere();
    let at = |a: f64| Point3::new(5.0 * a.cos(), 5.0 * a.sin(), 1.0);
    near(s.nearest_point(at(1e-6), tol()).unwrap().u, 1e-6);
    near(s.nearest_point(at(-1e-6), tol()).unwrap().u, TAU - 1e-6);
    let on = s.nearest_point(at(0.0), tol()).unwrap();
    assert!(on.u == 0.0 || (on.u - TAU).abs() <= 1e-9, "{}", on.u);
}

#[test]
fn sphere_seam_in_the_middle_of_a_signed_domain() {
    let s = sphere(range(-PI, PI), range(-FRAC_PI_2, FRAC_PI_2));
    let at = |a: f64| Point3::new(5.0 * a.cos(), 5.0 * a.sin(), 0.0);
    near(s.nearest_point(at(PI - 1e-6), tol()).unwrap().u, PI - 1e-6);
    near(
        s.nearest_point(at(-PI + 1e-6), tol()).unwrap().u,
        -PI + 1e-6,
    );
    let on = s.nearest_point(Point3::new(-5.0, 0.0, 0.0), tol()).unwrap();
    near(on.u.abs(), PI);
}

#[test]
fn torus_both_sides_of_the_seam_in_u() {
    let t = whole_torus();
    let at = |a: f64| Point3::new(8.0 * a.cos(), 8.0 * a.sin(), 0.0);
    near(t.nearest_point(at(1e-6), tol()).unwrap().u, 1e-6);
    near(t.nearest_point(at(-1e-6), tol()).unwrap().u, TAU - 1e-6);
    let on = t.nearest_point(at(0.0), tol()).unwrap();
    assert!(on.u == 0.0 || (on.u - TAU).abs() <= 1e-9, "{}", on.u);
    let signed = torus(range(-PI, PI), ParameterRange::FULL_TURN);
    near(
        signed.nearest_point(at(PI - 1e-6), tol()).unwrap().u,
        PI - 1e-6,
    );
    near(
        signed.nearest_point(at(-PI + 1e-6), tol()).unwrap().u,
        -PI + 1e-6,
    );
}

#[test]
fn torus_both_sides_of_the_seam_in_v() {
    let t = whole_torus();
    let at = |a: f64| Point3::new(5.0 + 3.0 * a.cos(), 0.0, 3.0 * a.sin());
    near(t.nearest_point(at(1e-6), tol()).unwrap().v, 1e-6);
    near(t.nearest_point(at(-1e-6), tol()).unwrap().v, TAU - 1e-6);
    let on = t.nearest_point(at(0.0), tol()).unwrap();
    assert!(on.v == 0.0 || (on.v - TAU).abs() <= 1e-9, "{}", on.v);
    let signed = torus(ParameterRange::FULL_TURN, range(-PI, PI));
    near(signed.nearest_point(at(1e-6), tol()).unwrap().v, 1e-6);
    near(signed.nearest_point(at(-1e-6), tol()).unwrap().v, -1e-6);
    let inner = signed
        .nearest_point(Point3::new(1.0, 0.0, 0.0), tol())
        .unwrap();
    near(inner.v.abs(), PI);
}

#[test]
fn a_partial_domain_end_is_an_end_not_a_seam() {
    let c = cone(range(0.0, FRAC_PI_2));
    let at = |a: f64| Point3::new(5.0 * a.cos(), 5.0 * a.sin(), 1.0);
    assert_eq!(c.nearest_point(at(-1e-6), tol()).unwrap().u, 0.0);
    near(c.nearest_point(at(1e-6), tol()).unwrap().u, 1e-6);
    let s = sphere(range(0.0, FRAC_PI_2), range(-FRAC_PI_2, FRAC_PI_2));
    assert_eq!(s.nearest_point(at(-1e-6), tol()).unwrap().u, 0.0);
    let t = torus(range(0.0, FRAC_PI_2), ParameterRange::FULL_TURN);
    assert_eq!(t.nearest_point(at(-1e-6), tol()).unwrap().u, 0.0);
    let t = torus(ParameterRange::FULL_TURN, range(0.0, FRAC_PI_2));
    let below = Point3::new(8.0, 0.0, -1e-6);
    assert_eq!(t.nearest_point(below, tol()).unwrap().v, 0.0);
}

// ---- ends of a domain ----

fn assert_end(found: SurfaceNearest, u: f64, v: f64) {
    near(found.u, u);
    assert_eq!(found.v, v);
}

#[test]
fn cone_height_at_the_ends_and_a_hair_either_side() {
    let c = cone(ParameterRange::FULL_TURN);
    let (sin, cos) = HALF_ANGLE.sin_cos();
    let along = Vector3::new(sin, 0.0, cos);
    for end in [4.0, -1.0] {
        let on = c.evaluate(0.0, end).unwrap();
        let sign = if end > 0.0 { 1.0 } else { -1.0 };
        let at = c.nearest_point(on, tol()).unwrap();
        near_or_a_turn_on(at.u, 0.0);
        near(at.v, end);
        assert!(c.v_domain().start() <= at.v && at.v <= c.v_domain().end());
        let past = c.nearest_point(on + along * (sign * 1e-6), tol()).unwrap();
        assert_end(past, 0.0, end);
        let inside = c.nearest_point(on - along * (sign * 1e-6), tol()).unwrap();
        near(inside.v, end - sign * 1e-6 * cos);
    }
}

#[test]
fn sphere_latitude_at_the_ends_and_a_hair_either_side() {
    let s = sphere(ParameterRange::FULL_TURN, range(-0.5, 0.5));
    for end in [0.5_f64, -0.5] {
        let on = s.evaluate(0.0, end).unwrap();
        let up = Vector3::new(-end.sin(), 0.0, end.cos());
        let sign = end.signum();
        let at = s.nearest_point(on, tol()).unwrap();
        near(at.v, end);
        assert!(at.v.abs() <= 0.5);
        let past = s.nearest_point(on + up * (sign * 1e-6), tol()).unwrap();
        assert_end(past, 0.0, end);
        let inside = s.nearest_point(on - up * (sign * 1e-6), tol()).unwrap();
        near(inside.v, end - sign * (1e-6_f64 / 2.0).atan());
    }
}

#[test]
fn torus_tube_angle_at_the_ends_and_a_hair_either_side() {
    let t = torus(ParameterRange::FULL_TURN, range(0.5, 2.5));
    for end in [0.5_f64, 2.5] {
        let on = t.evaluate(0.0, end).unwrap();
        let up = Vector3::new(-end.sin(), 0.0, end.cos());
        let sign = if end < 1.0 { -1.0 } else { 1.0 };
        let at = t.nearest_point(on, tol()).unwrap();
        near(at.v, end);
        assert!(0.5 <= at.v && at.v <= 2.5);
        let past = t.nearest_point(on + up * (sign * 1e-6), tol()).unwrap();
        assert_end(past, 0.0, end);
        let inside = t.nearest_point(on - up * (sign * 1e-6), tol()).unwrap();
        near(inside.v, end - sign * (1e-6_f64 / 2.0).atan());
    }
}

// ---- bad input ----

#[test]
fn non_finite_points_are_a_typed_error() {
    let c = cone(ParameterRange::FULL_TURN);
    let s = whole_sphere();
    let t = whole_torus();
    for p in [
        Point3::new(f64::NAN, 0.0, 0.0),
        Point3::new(0.0, f64::INFINITY, 0.0),
        Point3::new(0.0, 0.0, f64::NEG_INFINITY),
    ] {
        assert_eq!(
            c.nearest_point(p, tol()).unwrap_err(),
            GeometryError::NonFinitePoint
        );
        assert_eq!(
            s.nearest_point(p, tol()).unwrap_err(),
            GeometryError::NonFinitePoint
        );
        assert_eq!(
            t.nearest_point(p, tol()).unwrap_err(),
            GeometryError::NonFinitePoint
        );
    }
}

#[test]
fn a_distance_too_large_for_an_f64_is_overflow() {
    let c = cone(ParameterRange::FULL_TURN);
    let s = whole_sphere();
    let t = whole_torus();
    for p in [
        Point3::new(1.5e308, 1.5e308, 0.0),
        Point3::new(1.5e308, 0.0, 1.5e308),
        Point3::new(0.0, -1.5e308, -1.5e308),
    ] {
        assert_eq!(
            c.nearest_point(p, tol()).unwrap_err(),
            GeometryError::Overflow
        );
        assert_eq!(
            s.nearest_point(p, tol()).unwrap_err(),
            GeometryError::Overflow
        );
        assert_eq!(
            t.nearest_point(p, tol()).unwrap_err(),
            GeometryError::Overflow
        );
    }
}
