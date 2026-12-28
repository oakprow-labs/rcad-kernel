//! Behavioural tests for the nearest point on `Line`, `Circle`, `Ellipse`,
//! `Plane` and `Cylinder` (P5-4), written before the implementation.
//!
//! API assumed (the plan names no signatures; see the author's report):
//! an inherent method `nearest_point` on each shape, not a `Curve` or
//! `Surface` trait method, since a required trait method would break
//! implementors. Curves return `CurveNearest { parameter, distance }`,
//! surfaces `SurfaceNearest { u, v, distance }`. The shapes with a degenerate
//! set (`Circle`, `Ellipse`, `Cylinder`) also take a `Tolerance`.
//!
//! Oracle: a point is built by moving off the shape along its normal, so the
//! nearest point and the distance are known without running the code under
//! test. The ellipse is also checked against brute-force sampling.

use numeric::Tolerance;
use rcad_geometry::{
    Circle, Curve, Cylinder, Ellipse, Frame, ParameterRange, Plane, Point3, Surface, Vector3,
};
use rcad_geometry::{Line, Vector3 as V};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

const EPS: f64 = 1e-9;

fn tol() -> Tolerance {
    Tolerance::default()
}

fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

fn tilted_frame() -> Frame {
    Frame::new(
        Point3::new(10.0, -20.0, 30.0),
        Vector3::new(1.0, 2.0, 3.0),
        Vector3::new(1.0, 0.0, 0.0),
        tol(),
    )
    .unwrap()
}

fn offset(p: Point3, along: Vector3, by: f64) -> Point3 {
    p + along * by
}

fn dist(a: Point3, b: Point3) -> f64 {
    (a - b).length()
}

fn assert_close(actual: f64, expected: f64, what: &str) {
    assert!(
        (actual - expected).abs() <= EPS * (1.0 + expected.abs()),
        "{what}: {actual} vs {expected}"
    );
}

/// The angle the answer must be: `expected` plus a whole number of turns,
/// the one inside `domain`.
fn assert_angle_in(actual: f64, expected: f64, domain: ParameterRange) {
    assert!(
        domain.start() <= actual && actual <= domain.end(),
        "{actual} outside [{}, {}]",
        domain.start(),
        domain.end()
    );
    let turns = ((actual - expected) / TAU).round();
    assert_close(actual - turns * TAU, expected, "angle modulo a turn");
}

// ---- Line ----

fn line() -> Line {
    Line::new(
        Point3::new(1.0, 2.0, 3.0),
        V::new(2.0, -1.0, 2.0),
        range(-4.0, 6.0),
        tol(),
    )
    .unwrap()
}

#[test]
fn line_foot_of_points_moved_off_along_a_perpendicular() {
    let line = line();
    let d = line.direction();
    let perp = d.cross(V::new(0.0, 0.0, 1.0)).normalized().unwrap();
    let perp2 = d.cross(perp);
    for u in [-3.5, -1.0, 0.0, 2.25, 5.5] {
        let on = line.evaluate(u).unwrap();
        for (a, b) in [(0.0, 0.0), (3.0, 0.0), (-2.0, 1.5), (0.5, -7.0)] {
            let p = offset(offset(on, perp, a), perp2, b);
            let n = line.nearest_point(p).unwrap();
            assert_close(n.parameter, u, "parameter");
            assert_close(n.distance, a.hypot(b), "distance");
        }
    }
}

#[test]
fn line_past_either_end_gives_the_end() {
    let line = line();
    let d = line.direction();
    let start = line.evaluate(-4.0).unwrap();
    let end = line.evaluate(6.0).unwrap();
    let n = line.nearest_point(offset(start, d, -2.0)).unwrap();
    assert_eq!(n.parameter, -4.0);
    assert_close(n.distance, 2.0, "distance before the start");
    let n = line.nearest_point(offset(end, d, 3.0)).unwrap();
    assert_eq!(n.parameter, 6.0);
    assert_close(n.distance, 3.0, "distance past the end");
}

// ---- Circle ----

fn circle(domain: ParameterRange) -> Circle {
    Circle::new(tilted_frame(), 5.0, domain, tol()).unwrap()
}

#[test]
fn circle_points_moved_radially_and_along_the_normal() {
    let c = circle(ParameterRange::FULL_TURN);
    let f = *c.frame();
    for k in 0..24 {
        let u = f64::from(k) * TAU / 24.0;
        let on = c.evaluate(u).unwrap();
        let radial = (on - f.origin()).normalized().unwrap();
        for (d, h) in [
            (0.0, 0.0),
            (2.0, 0.0),
            (-3.0, 0.0),
            (1.5, 4.0),
            (-4.5, -2.0),
        ] {
            let p = offset(offset(on, radial, d), f.z_axis(), h);
            let n = c.nearest_point(p, tol()).unwrap();
            assert_angle_in(n.parameter, u, c.domain());
            assert_close(n.distance, d.hypot(h), "distance");
        }
    }
}

#[test]
fn circle_angle_is_in_the_domain_whatever_turn_it_is_on() {
    for start in [-9.0, -PI, 0.0, 3.0, 10.0, 100.0, -100.0] {
        let domain = range(start, start + TAU);
        let c = circle(domain);
        let f = *c.frame();
        for angle in [-2.9_f64, -0.3, 0.0, 0.7, 2.0, 3.1] {
            let on = f.origin() + (f.x_axis() * angle.cos() + f.y_axis() * angle.sin()) * 5.0;
            let radial = (on - f.origin()).normalized().unwrap();
            let n = c.nearest_point(offset(on, radial, 1.0), tol()).unwrap();
            assert_angle_in(n.parameter, angle, domain);
        }
    }
}

#[test]
fn circle_both_sides_of_the_seam() {
    let c = circle(range(1.0, 1.0 + TAU));
    let f = *c.frame();
    let at = |a: f64| f.origin() + (f.x_axis() * a.cos() + f.y_axis() * a.sin()) * 5.0;
    let n = c.nearest_point(at(1.0 + 1e-6), tol()).unwrap();
    assert_close(n.parameter, 1.0 + 1e-6, "just after the seam");
    let n = c.nearest_point(at(1.0 - 1e-6), tol()).unwrap();
    assert_close(n.parameter, 1.0 + TAU - 1e-6, "just before the seam");
    let n = c.nearest_point(at(1.0), tol()).unwrap();
    // On the seam itself the last bit of the point's angle says which end it is, or
    // one float inside that end.
    assert!((n.parameter - 1.0).abs() <= EPS || (n.parameter - (1.0 + TAU)).abs() <= EPS);
    assert!(dist(c.evaluate(n.parameter).unwrap(), at(1.0)) <= EPS);
}

#[test]
fn circle_arc_clamps_to_the_nearer_end() {
    let c = circle(range(0.0, FRAC_PI_2));
    let f = *c.frame();
    let dir = |a: f64| f.x_axis() * a.cos() + f.y_axis() * a.sin();
    let p = f.origin() + dir(-0.3) * 7.0;
    let n = c.nearest_point(p, tol()).unwrap();
    assert_eq!(n.parameter, 0.0);
    assert_close(
        n.distance,
        dist(p, c.evaluate(0.0).unwrap()),
        "distance to the start",
    );
    let p = f.origin() + dir(0.75 * PI) * 7.0;
    let n = c.nearest_point(p, tol()).unwrap();
    assert_eq!(n.parameter, FRAC_PI_2);
    assert_close(
        n.distance,
        dist(p, c.evaluate(FRAC_PI_2).unwrap()),
        "distance to the end",
    );
}

// ---- Ellipse ----

fn ellipse(domain: ParameterRange) -> Ellipse {
    Ellipse::new(tilted_frame(), 6.0, 2.0, domain, tol()).unwrap()
}

/// The unit in-plane normal of the ellipse at `u`, pointing outwards.
fn ellipse_normal(e: &Ellipse, u: f64) -> Vector3 {
    let f = e.frame();
    let n = f.x_axis() * (u.cos() / e.x_radius()) + f.y_axis() * (u.sin() / e.y_radius());
    n.normalized().unwrap()
}

#[test]
fn ellipse_points_moved_off_along_the_normal() {
    let e = ellipse(ParameterRange::FULL_TURN);
    for k in 0..48 {
        let u = f64::from(k) * TAU / 48.0;
        let on = e.evaluate(u).unwrap();
        let n_out = ellipse_normal(&e, u);
        // Outwards any distance; inwards less than the smallest radius of
        // curvature, b^2 / a = 2/3, so the foot stays unique.
        for d in [0.0, 0.5, 4.0, -0.4] {
            let n = e.nearest_point(offset(on, n_out, d), tol()).unwrap();
            assert_angle_in(n.parameter, u, e.domain());
            assert_close(n.distance, d.abs(), "distance");
        }
    }
}

#[test]
fn ellipse_agrees_with_brute_force_sampling() {
    let e = ellipse(ParameterRange::FULL_TURN);
    let steps = 200_000;
    let step = TAU / f64::from(steps);
    let points = [
        Point3::new(13.0, -18.0, 31.0),
        Point3::new(7.0, -22.0, 29.5),
        Point3::new(10.5, -20.0, 40.0),
        Point3::new(10.0, -21.0, 30.0),
        Point3::new(3.0, -15.0, 28.0),
    ];
    for p in points {
        let (mut best_u, mut best) = (0.0, f64::INFINITY);
        for i in 0..=steps {
            let u = f64::from(i) * step;
            let d = dist(e.evaluate(u).unwrap(), p);
            if d < best {
                (best_u, best) = (u, d);
            }
        }
        let n = e.nearest_point(p, tol()).unwrap();
        assert!(n.distance <= best + 1e-12, "{p:?}: {} > {best}", n.distance);
        assert!(best - n.distance <= 1e-8, "{p:?}: sampling should be close");
        assert_close(
            dist(e.evaluate(n.parameter).unwrap(), p),
            n.distance,
            "reported",
        );
        let gap = (n.parameter - best_u).rem_euclid(TAU);
        assert!(
            gap.min(TAU - gap) <= 2.0 * step,
            "{p:?}: {} vs {best_u}",
            n.parameter
        );
    }
}

#[test]
fn ellipse_arc_agrees_with_sampling_including_the_clamped_ends() {
    let e = ellipse(range(0.5, 2.0));
    let steps = 100_000;
    let step = 1.5 / f64::from(steps);
    for p in [
        Point3::new(10.0, -30.0, 30.0),
        Point3::new(20.0, -20.0, 30.0),
        Point3::new(5.0, -17.0, 33.0),
    ] {
        let best = (0..=steps)
            .map(|i| dist(e.evaluate(0.5 + f64::from(i) * step).unwrap(), p))
            .fold(f64::INFINITY, f64::min);
        let n = e.nearest_point(p, tol()).unwrap();
        assert!((0.5..=2.0).contains(&n.parameter));
        assert!(n.distance <= best + 1e-12 && best - n.distance <= 1e-8);
    }
}

#[test]
fn ellipse_angle_is_in_the_domain_whatever_turn_it_is_on() {
    for start in [-9.0, -PI, 3.0, 100.0] {
        let domain = range(start, start + TAU);
        let e = ellipse(domain);
        for u in [-2.5, -0.4, 0.3, 1.9, 3.0] {
            let on = e.evaluate((u - start).rem_euclid(TAU) + start).unwrap();
            let n = e
                .nearest_point(offset(on, ellipse_normal(&e, u), 1.0), tol())
                .unwrap();
            assert_angle_in(n.parameter, u, domain);
        }
    }
}

// ---- Plane ----

fn plane() -> Plane {
    Plane::new(tilted_frame(), range(-3.0, 4.0), range(-2.0, 5.0), tol()).unwrap()
}

#[test]
fn plane_points_moved_off_along_the_normal() {
    let p = plane();
    let n = p.normal(0.0, 0.0).unwrap();
    for (u, v) in [(-3.0, -2.0), (0.0, 0.0), (1.25, 3.5), (4.0, 5.0)] {
        let on = p.evaluate(u, v).unwrap();
        for h in [0.0, 2.5, -7.0] {
            let found = p.nearest_point(offset(on, n, h)).unwrap();
            assert_close(found.u, u, "u");
            assert_close(found.v, v, "v");
            assert_close(found.distance, h.abs(), "distance");
        }
    }
}

#[test]
fn plane_outside_the_rectangle_clamps_each_parameter() {
    let p = plane();
    let n = p.normal(0.0, 0.0).unwrap();
    let corner = p.evaluate(4.0, 5.0).unwrap();
    let past = offset(
        offset(corner, p.frame().x_axis(), 3.0),
        p.frame().y_axis(),
        4.0,
    );
    let found = p.nearest_point(offset(past, n, 12.0)).unwrap();
    assert_eq!((found.u, found.v), (4.0, 5.0));
    assert_close(found.distance, (9.0f64 + 16.0 + 144.0).sqrt(), "distance");
}

// ---- Cylinder ----

fn cylinder(u_domain: ParameterRange) -> Cylinder {
    Cylinder::new(tilted_frame(), 3.0, u_domain, range(-2.0, 6.0), tol()).unwrap()
}

#[test]
fn cylinder_points_moved_off_along_the_normal() {
    let c = cylinder(ParameterRange::FULL_TURN);
    for ku in 0..16 {
        let u = f64::from(ku) * TAU / 16.0;
        for v in [-2.0, 0.0, 3.3, 6.0] {
            let on = c.evaluate(u, v).unwrap();
            let n = c.normal(u, v).unwrap();
            for d in [0.0, 4.0, -2.5] {
                let found = c.nearest_point(offset(on, n, d), tol()).unwrap();
                assert_angle_in(found.u, u, c.u_domain());
                assert_close(found.v, v, "v");
                assert_close(found.distance, d.abs(), "distance");
            }
        }
    }
}

#[test]
fn cylinder_angle_is_in_the_domain_whatever_turn_it_is_on() {
    for start in [-9.0, -PI, 3.0, 10.0, -100.0] {
        let domain = range(start, start + TAU);
        let c = cylinder(domain);
        let f = *c.frame();
        for angle in [-2.9_f64, -0.3, 0.7, 2.0, 3.1] {
            let radial = f.x_axis() * angle.cos() + f.y_axis() * angle.sin();
            let p = f.origin() + radial * 8.0 + f.z_axis() * 1.0;
            let found = c.nearest_point(p, tol()).unwrap();
            assert_angle_in(found.u, angle, domain);
            assert_close(found.v, 1.0, "v");
            assert_close(found.distance, 5.0, "distance");
        }
    }
}

#[test]
fn cylinder_height_past_either_end_clamps() {
    let c = cylinder(ParameterRange::FULL_TURN);
    let f = *c.frame();
    let p = f.origin() + f.x_axis() * 3.0 + f.z_axis() * 9.0;
    let found = c.nearest_point(p, tol()).unwrap();
    assert_eq!(found.v, 6.0);
    assert_close(found.distance, 3.0, "distance");
    let p = f.origin() + f.x_axis() * 5.0 + f.z_axis() * -3.0;
    let found = c.nearest_point(p, tol()).unwrap();
    assert_eq!(found.v, -2.0);
    assert_close(found.distance, 1.0f64.hypot(2.0), "distance");
}

#[test]
fn cylinder_partial_strip_clamps_the_angle_to_the_nearer_edge() {
    let c = cylinder(range(0.0, FRAC_PI_2));
    let f = *c.frame();
    let p = f.origin() + (f.x_axis() * (-0.3f64).cos() + f.y_axis() * (-0.3f64).sin()) * 6.0;
    let found = c.nearest_point(p, tol()).unwrap();
    assert_eq!(found.u, 0.0);
    assert_close(
        found.distance,
        dist(p, c.evaluate(0.0, 0.0).unwrap()),
        "distance",
    );
}
