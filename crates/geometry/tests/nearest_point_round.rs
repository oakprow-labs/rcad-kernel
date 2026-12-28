//! Behavioural tests for the nearest point on `Cone`, `Sphere` and `Torus`
//! (P5-4, the second half), written before the implementation.
//!
//! API assumed, as for `Cylinder`: an inherent `nearest_point(p, tolerance)`
//! on each shape, returning `SurfaceNearest { u, v, distance }`.
//!
//! Oracle: a point is built by moving off the surface along its normal, so
//! the foot and the distance are known without running the code under test;
//! patches are checked against brute-force sampling, and each answer against
//! its own neighbourhood.

use numeric::Tolerance;
use rcad_geometry::{
    Cone, Frame, ParameterRange, Point3, Sphere, Surface, SurfaceNearest, Torus, Vector3,
};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

const EPS: f64 = 1e-9;
const HALF_ANGLE: f64 = 0.5;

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

fn cone(u_domain: ParameterRange, v_domain: ParameterRange) -> Cone {
    Cone::new(tilted_frame(), 2.0, HALF_ANGLE, u_domain, v_domain, tol()).unwrap()
}

fn sphere(u_domain: ParameterRange, v_domain: ParameterRange) -> Sphere {
    Sphere::new(tilted_frame(), 3.0, u_domain, v_domain, tol()).unwrap()
}

fn torus(u_domain: ParameterRange, v_domain: ParameterRange) -> Torus {
    Torus::new(tilted_frame(), 5.0, 2.0, u_domain, v_domain, tol()).unwrap()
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

/// The least distance from `p` to the surface over a `cells` x `cells` grid.
fn grid_minimum(surface: &dyn Surface, p: Point3, cells: usize) -> f64 {
    let (ud, vd) = (surface.u_domain(), surface.v_domain());
    let mut best = f64::INFINITY;
    for i in 0..=cells {
        let u = ud.start() + (ud.end() - ud.start()) * (i as f64 / cells as f64);
        for j in 0..=cells {
            let v = vd.start() + (vd.end() - vd.start()) * (j as f64 / cells as f64);
            best = best.min(dist(surface.evaluate(u, v).unwrap(), p));
        }
    }
    best
}

/// `found` is a real point of the surface at the distance it claims, no
/// grid point is nearer, and no small step in a parameter that stays in the
/// domain is nearer either.
fn assert_nearest(surface: &dyn Surface, p: Point3, found: SurfaceNearest) {
    let (ud, vd) = (surface.u_domain(), surface.v_domain());
    assert!(ud.start() <= found.u && found.u <= ud.end(), "{found:?}");
    assert!(vd.start() <= found.v && found.v <= vd.end(), "{found:?}");
    let own = dist(surface.evaluate(found.u, found.v).unwrap(), p);
    assert!(
        (own - found.distance).abs() <= EPS * (1.0 + own),
        "{own} vs {found:?}"
    );
    let grid = grid_minimum(surface, p, 160);
    assert!(found.distance <= grid + 1e-12, "{found:?} vs grid {grid}");
    for (du, dv) in [(1e-5, 0.0), (-1e-5, 0.0), (0.0, 1e-5), (0.0, -1e-5)] {
        let (u, v) = (found.u + du, found.v + dv);
        if ud.start() <= u && u <= ud.end() && vd.start() <= v && v <= vd.end() {
            let neighbour = dist(surface.evaluate(u, v).unwrap(), p);
            assert!(
                found.distance <= neighbour + 1e-12,
                "{found:?} beaten by {neighbour} at ({u}, {v})"
            );
        }
    }
}

/// Points scattered in a box round the frame's origin, from a fixed sequence.
fn scattered(frame: &Frame, count: usize) -> Vec<Point3> {
    let mut state = 0x2545_f491_4f6c_dd1d_u64;
    let mut next = move || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 11) as f64 / (1u64 << 53) as f64 * 20.0 - 10.0
    };
    (0..count)
        .map(|_| {
            let (x, y, z) = (next(), next(), next());
            frame.origin() + frame.x_axis() * x + frame.y_axis() * y + frame.z_axis() * z
        })
        .collect()
}

// ---- Cone ----

#[test]
fn cone_points_moved_off_along_the_normal() {
    let c = cone(ParameterRange::FULL_TURN, range(-1.0, 4.0));
    for ku in 0..16 {
        let u = f64::from(ku) * TAU / 16.0;
        for v in [-1.0, 0.0, 1.7, 4.0] {
            let on = c.evaluate(u, v).unwrap();
            let n = c.normal(u, v).unwrap();
            for d in [0.0, 3.0, -0.5] {
                let found = c.nearest_point(offset(on, n, d), tol()).unwrap();
                assert_angle_in(found.u, u, c.u_domain());
                assert_close(found.v, v, "v");
                assert_close(found.distance, d.abs(), "distance");
            }
        }
    }
}

#[test]
fn cone_angle_is_in_the_domain_whatever_turn_it_is_on() {
    let reference = cone(ParameterRange::FULL_TURN, range(-1.0, 4.0));
    for start in [-9.0, -PI, 3.0, 10.0, -100.0] {
        let domain = range(start, start + TAU);
        let c = cone(domain, range(-1.0, 4.0));
        for angle in [0.1_f64, 1.2, 2.5, 4.0, 6.0] {
            let on = reference.evaluate(angle, 1.3).unwrap();
            let p = offset(on, reference.normal(angle, 1.3).unwrap(), 2.0);
            let found = c.nearest_point(p, tol()).unwrap();
            assert_angle_in(found.u, angle, domain);
            assert_close(found.v, 1.3, "v");
            assert_close(found.distance, 2.0, "distance");
        }
    }
}

#[test]
fn cone_past_either_end_along_a_generator_clamps_v() {
    let c = cone(ParameterRange::FULL_TURN, range(-1.0, 4.0));
    let (sin, cos) = HALF_ANGLE.sin_cos();
    for u in [0.0_f64, 1.0, 4.0] {
        let along = c.frame().x_axis() * (u.cos() * sin)
            + c.frame().y_axis() * (u.sin() * sin)
            + c.frame().z_axis() * cos;
        let top = c.evaluate(u, 4.0).unwrap();
        let found = c.nearest_point(offset(top, along, 3.0), tol()).unwrap();
        assert_eq!(found.v, 4.0);
        assert_close(found.distance, 3.0, "distance past the top");
        let bottom = c.evaluate(u, -1.0).unwrap();
        let found = c.nearest_point(offset(bottom, along, -2.0), tol()).unwrap();
        assert_eq!(found.v, -1.0);
        assert_close(found.distance, 2.0, "distance past the bottom");
    }
}

#[test]
fn cone_partial_strip_clamps_the_angle_to_the_nearer_edge() {
    let c = cone(range(0.0, FRAC_PI_2), range(-1.0, 4.0));
    let f = *c.frame();
    let radial = f.x_axis() * (-0.3f64).cos() + f.y_axis() * (-0.3f64).sin();
    let p = f.origin() + radial * 6.0 + f.z_axis() * 1.0;
    let found = c.nearest_point(p, tol()).unwrap();
    assert_eq!(found.u, 0.0);
    assert_nearest(&c, p, found);
}

#[test]
fn cone_patches_agree_with_sampling() {
    for (u_domain, v_domain) in [
        (ParameterRange::FULL_TURN, range(-1.0, 4.0)),
        (range(0.3, 2.0), range(-1.0, 4.0)),
        (range(1.0, 2.0), range(0.5, 1.5)),
        (range(5.5, 7.5), range(-1.0, 4.0)),
        (range(-PI, PI), range(0.0, 2.0)),
    ] {
        let c = cone(u_domain, v_domain);
        for p in scattered(c.frame(), 25) {
            let found = c.nearest_point(p, tol()).unwrap();
            assert_nearest(&c, p, found);
        }
    }
}

// ---- Sphere ----

#[test]
fn sphere_points_moved_off_along_the_normal() {
    let s = sphere(ParameterRange::FULL_TURN, range(-FRAC_PI_2, FRAC_PI_2));
    for ku in 0..16 {
        let u = f64::from(ku) * TAU / 16.0;
        for v in [-1.4, -0.6, 0.0, 0.9, 1.5] {
            let on = s.evaluate(u, v).unwrap();
            let n = s.normal(u, v).unwrap();
            for d in [0.0, 4.0, -2.5] {
                let found = s.nearest_point(offset(on, n, d), tol()).unwrap();
                assert_angle_in(found.u, u, s.u_domain());
                assert_close(found.v, v, "v");
                assert_close(found.distance, d.abs(), "distance");
            }
        }
    }
}

#[test]
fn sphere_angle_is_in_the_domain_whatever_turn_it_is_on() {
    let reference = sphere(ParameterRange::FULL_TURN, range(-FRAC_PI_2, FRAC_PI_2));
    for start in [-9.0, -PI, 3.0, 10.0, -100.0] {
        let domain = range(start, start + TAU);
        let s = sphere(domain, range(-FRAC_PI_2, FRAC_PI_2));
        for angle in [0.1_f64, 1.2, 2.5, 4.0, 6.0] {
            let on = reference.evaluate(angle, 0.4).unwrap();
            let p = offset(on, reference.normal(angle, 0.4).unwrap(), 2.0);
            let found = s.nearest_point(p, tol()).unwrap();
            assert_angle_in(found.u, angle, domain);
            assert_close(found.v, 0.4, "v");
            assert_close(found.distance, 2.0, "distance");
        }
    }
}

#[test]
fn sphere_latitude_past_either_end_clamps_v() {
    let s = sphere(ParameterRange::FULL_TURN, range(-0.5, 0.5));
    for (v, end) in [(1.2, 0.5), (-1.2, -0.5), (0.5001, 0.5), (-0.5001, -0.5)] {
        let on = s.evaluate(0.7, end).unwrap();
        let p = s.frame().origin()
            + (s.frame().x_axis() * 0.7_f64.cos() + s.frame().y_axis() * 0.7_f64.sin())
                * (6.0 * f64::cos(v))
            + s.frame().z_axis() * (6.0 * f64::sin(v));
        let found = s.nearest_point(p, tol()).unwrap();
        assert_eq!(found.v, end);
        assert_close(found.u, 0.7, "u");
        assert_close(found.distance, dist(p, on), "distance");
    }
}

#[test]
fn sphere_patches_agree_with_sampling() {
    for (u_domain, v_domain) in [
        (ParameterRange::FULL_TURN, range(-FRAC_PI_2, FRAC_PI_2)),
        (range(0.0, FRAC_PI_2), range(-0.5, 0.5)),
        (range(1.0, 2.5), range(0.2, 1.4)),
        (range(5.5, 7.5), range(-1.0, 0.0)),
        (ParameterRange::FULL_TURN, range(0.3, 1.2)),
        (ParameterRange::FULL_TURN, range(-FRAC_PI_2, 0.5)),
    ] {
        let s = sphere(u_domain, v_domain);
        for p in scattered(s.frame(), 25) {
            let found = s.nearest_point(p, tol()).unwrap();
            assert_nearest(&s, p, found);
        }
    }
}

// ---- Torus ----

#[test]
fn torus_points_moved_off_along_the_normal() {
    let t = torus(ParameterRange::FULL_TURN, ParameterRange::FULL_TURN);
    for ku in 0..16 {
        let u = f64::from(ku) * TAU / 16.0;
        for kv in 0..8 {
            let v = f64::from(kv) * TAU / 8.0;
            let on = t.evaluate(u, v).unwrap();
            let n = t.normal(u, v).unwrap();
            for d in [0.0, 1.5, -1.0] {
                let found = t.nearest_point(offset(on, n, d), tol()).unwrap();
                assert_angle_in(found.u, u, t.u_domain());
                assert_angle_in(found.v, v, t.v_domain());
                assert_close(found.distance, d.abs(), "distance");
            }
        }
    }
}

#[test]
fn torus_angles_are_in_the_domain_whatever_turn_they_are_on() {
    let reference = torus(ParameterRange::FULL_TURN, ParameterRange::FULL_TURN);
    for start in [-9.0, -PI, 3.0, 10.0, -100.0] {
        let u_domain = range(start, start + TAU);
        let v_domain = range(-start, -start + TAU);
        let t = torus(u_domain, v_domain);
        for (u, v) in [(0.1_f64, 0.2_f64), (1.2, 2.9), (2.5, 4.4), (6.0, 6.0)] {
            let on = reference.evaluate(u, v).unwrap();
            let p = offset(on, reference.normal(u, v).unwrap(), 1.0);
            let found = t.nearest_point(p, tol()).unwrap();
            assert_angle_in(found.u, u, u_domain);
            assert_angle_in(found.v, v, v_domain);
            assert_close(found.distance, 1.0, "distance");
        }
    }
}

#[test]
fn torus_patches_agree_with_sampling() {
    for (u_domain, v_domain) in [
        (ParameterRange::FULL_TURN, ParameterRange::FULL_TURN),
        (range(0.5, 2.5), range(0.0, PI)),
        (range(5.5, 7.5), range(-1.0, 1.0)),
        (ParameterRange::FULL_TURN, range(1.0, 2.0)),
        (range(0.0, 1.0), ParameterRange::FULL_TURN),
        (range(-3.0, 3.0), range(2.0, 5.0)),
    ] {
        let t = torus(u_domain, v_domain);
        for p in scattered(t.frame(), 25) {
            let found = t.nearest_point(p, tol()).unwrap();
            assert_nearest(&t, p, found);
        }
    }
}

// ---- dynamic range ----

#[test]
fn distances_from_a_micron_to_a_kilometre_keep_the_foot() {
    let c = cone(ParameterRange::FULL_TURN, range(-1.0, 4.0));
    let s = sphere(ParameterRange::FULL_TURN, range(-FRAC_PI_2, FRAC_PI_2));
    let t = torus(ParameterRange::FULL_TURN, ParameterRange::FULL_TURN);
    for d in [1e-6, 1e-3, 1.0, 1e3, 1e6] {
        let (u, v) = (1.1, 0.7);
        let on = c.evaluate(u, v).unwrap();
        let found = c
            .nearest_point(offset(on, c.normal(u, v).unwrap(), d), tol())
            .unwrap();
        assert_close(found.u, u, "cone u");
        assert_close(found.v, v, "cone v");
        assert_close(found.distance, d, "cone distance");
        let on = s.evaluate(u, v).unwrap();
        let found = s
            .nearest_point(offset(on, s.normal(u, v).unwrap(), d), tol())
            .unwrap();
        assert_close(found.u, u, "sphere u");
        assert_close(found.v, v, "sphere v");
        assert_close(found.distance, d, "sphere distance");
        let on = t.evaluate(u, v).unwrap();
        let found = t
            .nearest_point(offset(on, t.normal(u, v).unwrap(), d), tol())
            .unwrap();
        assert_close(found.u, u, "torus u");
        assert_close(found.v, v, "torus v");
        assert_close(found.distance, d, "torus distance");
    }
}
