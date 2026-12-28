//! `Torus` as a `Surface` (G7 part 2).
//!
//! `S(u, v) = O + (R + r cos v)(cos u X + sin u Y) + r sin v Z`, with
//! `rho(v) = R + r cos v` the distance from the axis.
//!
//! Part 2 returns the loose box `origin +- (R + r)`. Here the box is only
//! required to contain the surface and to stay within `R + r` of the origin,
//! which both the loose and the exact box satisfy; `torus_box.rs` (part 3)
//! pins the exact box.
//!
//! Oracles (nothing shared with the code under test):
//! - Pythagorean points: `cos = 4/5, sin = 3/5` (and `3/5, 4/5`) make every
//!   coordinate a rational number, worked by hand in
//!   `oracle/exact_values.py` section 1 with `fractions.Fraction`.
//! - Partials: the angle-addition formula `cos(t + k pi/2)` for the k-th
//!   derivative of cos, against the code's exact quarter-turn swap.
//! - Implicit equation `(hypot(x, y) - R)^2 + z^2 = r^2` in the frame.
//! - Areas: sums in the test (Simpson), compared with `4 pi^2 R r` and
//!   `r (u1 - u0)(R (v1 - v0) + r (sin v1 - sin v0))`, the constants being
//!   exact rationals rounded once (`oracle/exact_values.py` section 2).
//!
//! The surface's normal is `cos v (cos u X + sin u Y) + sin v Z`, pointing
//! away from the centre of the tube. `S_u x S_v = rho r` times it, so it is
//! defined wherever `rho > 0`, which `Torus::new` guarantees on the domain.

use super::{range, tilted_frame, world_frame};
use numeric::Tolerance;
use rcad_geometry::{
    Frame, GeometryError, MAX_DERIVATIVE_ORDER, NormalScale, ParameterRange, Point3, Surface,
    Torus, Vector3, normal_is_undefined,
};
use shape_checks::{assert_near, assert_points_near, check_surface};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

const FULL: ParameterRange = ParameterRange::FULL_TURN;

fn torus(frame: Frame, major: f64, minor: f64, u: ParameterRange, v: ParameterRange) -> Torus {
    Torus::new(frame, major, minor, u, v, Tolerance::default()).unwrap()
}

/// The slack `check_surface` allows between the box and the sampled points.
/// Part 2's box is `origin +- (R + r)`, which exceeds the true extent by up
/// to `2 (R + r)` (a thin patch); part 3 tightens this in `torus_box.rs`.
fn loose(major: f64, minor: f64) -> f64 {
    2.0 * (major + minor)
}

/// The point the formula in the module doc gives.
fn point(f: &Frame, major: f64, minor: f64, u: f64, v: f64) -> Point3 {
    let ring = major + minor * v.cos();
    f.origin()
        + (f.x_axis() * u.cos() + f.y_axis() * u.sin()) * ring
        + f.z_axis() * (minor * v.sin())
}

/// `p` in the frame's own coordinates.
fn local(f: &Frame, p: Point3) -> (f64, f64, f64) {
    let d = p - f.origin();
    (d.dot(f.x_axis()), d.dot(f.y_axis()), d.dot(f.z_axis()))
}

/// The `k`-th derivative of cos and of sin at `t`, by the angle-addition
/// formula, which shares nothing with the code's swap of components.
fn d_cos(t: f64, k: usize) -> f64 {
    (t + k as f64 * FRAC_PI_2).cos()
}
fn d_sin(t: f64, k: usize) -> f64 {
    (t + k as f64 * FRAC_PI_2).sin()
}

/// `n + 1` parameters spread over `domain`, ends included.
fn spread(domain: ParameterRange, n: usize) -> Vec<f64> {
    (0..=n)
        .map(|i| (domain.start() + domain.length() * i as f64 / n as f64).min(domain.end()))
        .collect()
}

/// The shapes most tests run on: (major, minor, u, v).
fn shapes() -> Vec<(f64, f64, ParameterRange, ParameterRange)> {
    vec![
        (5.0, 3.0, FULL, FULL),
        (5.0, 3.0, range(0.5, 2.0), range(-1.0, 3.0)),
        // A tube wider than the ring, on the outer part.
        (1.0, 2.0, FULL, range(-1.8, 1.8)),
        // Equal radii, and a patch away from the outer equator.
        (2.0, 2.0, range(-1.0, 4.0), range(-2.5, 1.0)),
    ]
}

// The surface contract.

#[test]
fn meets_the_surface_contract() {
    for frame in [tilted_frame(), world_frame()] {
        let whole = torus(frame, 3.0, 1.0, FULL, FULL);
        check_surface(&whole, 3, loose(3.0, 1.0));
        let part = torus(frame, 3.0, 1.0, range(0.5, 2.0), range(-1.0, 2.0));
        check_surface(&part, 3, loose(3.0, 1.0));
        let inner = torus(
            frame,
            3.0,
            1.5,
            range(-2.0, -0.5),
            range(PI - 1.0, PI + 1.0),
        );
        check_surface(&inner, 3, loose(3.0, 1.5));
    }
}

#[test]
fn meets_the_contract_on_the_outer_part_of_a_fat_tube() {
    for frame in [tilted_frame(), world_frame()] {
        for (major, minor, v) in [
            (1.0, 2.0, range(-1.8, 1.8)),
            (2.0, 2.0, range(-1.0, 1.0)),
            (1.0, 2.0, range(0.5, 1.8)),
            (2.0, 2.0, range(2.0 * TAU - 1.0, 2.0 * TAU + 1.0)),
        ] {
            let t = torus(frame, major, minor, FULL, v);
            check_surface(&t, 3, loose(major, minor));
            let part = torus(frame, major, minor, range(1.0, 3.0), v);
            check_surface(&part, 3, loose(major, minor));
        }
    }
}

#[test]
fn meets_the_contract_at_the_smallest_and_largest_sizes() {
    // The dynamic range: 1e-3 and 1e4 on both frames. The tube is 1/3 of the
    // ring, so the gap (2 size) is far over the default tolerance (1e-5) at
    // the small end.
    for size in [1e-3, 1e4] {
        for frame in [tilted_frame(), world_frame()] {
            let t = torus(frame, 3.0 * size, size, FULL, FULL);
            check_surface(&t, 3, loose(3.0 * size, size));
        }
    }
}

// Values.

#[test]
fn domains_are_those_given() {
    let (u, v) = (range(-0.0, 2.0), range(0.5, 3.0));
    let t = torus(world_frame(), 5.0, 3.0, u, v);
    assert_eq!((t.u_domain(), t.v_domain()), (u, v));
    assert!(t.u_domain().start().is_sign_negative());
}

#[test]
fn parameters_are_angles_and_the_normal_points_away_from_the_tube() {
    // Exact points: R = 5, r = 3 (spec section 4).
    let t = torus(world_frame(), 5.0, 3.0, FULL, FULL);
    let p = Point3::new;
    // The outer equator, the inner equator, the top, and a quarter turn round.
    assert_points_near(t.evaluate(0.0, 0.0).unwrap(), p(8.0, 0.0, 0.0), "outer");
    assert_points_near(t.evaluate(0.0, PI).unwrap(), p(2.0, 0.0, 0.0), "inner");
    assert_points_near(t.evaluate(0.0, FRAC_PI_2).unwrap(), p(5.0, 0.0, 3.0), "top");
    assert_points_near(
        t.evaluate(FRAC_PI_2, 0.0).unwrap(),
        p(0.0, 8.0, 0.0),
        "quarter",
    );
    let n = |u, v| t.normal(u, v).unwrap();
    assert_near(n(0.0, 0.0), Vector3::new(1.0, 0.0, 0.0), 1e-12, "outer");
    assert_near(n(0.0, PI), Vector3::new(-1.0, 0.0, 0.0), 1e-12, "inner");
    assert_near(n(0.0, FRAC_PI_2), Vector3::new(0.0, 0.0, 1.0), 1e-12, "top");
    assert_near(
        n(FRAC_PI_2, 0.0),
        Vector3::new(0.0, 1.0, 0.0),
        1e-12,
        "quarter",
    );
}

#[test]
fn partials_at_the_outer_equator_and_the_top() {
    let t = torus(world_frame(), 5.0, 3.0, FULL, FULL);
    let v = Vector3::new;
    // (0, 0): rho = 8, r = 3.
    let d = t.derivatives(0.0, 0.0, 2).unwrap();
    assert_near(d.get(1, 0).unwrap(), v(0.0, 8.0, 0.0), 1e-12, "S_u");
    assert_near(d.get(0, 1).unwrap(), v(0.0, 0.0, 3.0), 1e-12, "S_v");
    assert_near(d.get(2, 0).unwrap(), v(-8.0, 0.0, 0.0), 1e-12, "S_uu");
    assert_near(d.get(1, 1).unwrap(), v(0.0, 0.0, 0.0), 1e-12, "S_uv");
    assert_near(d.get(0, 2).unwrap(), v(-3.0, 0.0, 0.0), 1e-12, "S_vv");
    // (0, pi/2): rho = 5. S_v = -r sin v radial, S_uv = -r sin v tangent.
    let d = t.derivatives(0.0, FRAC_PI_2, 2).unwrap();
    assert_near(d.get(1, 0).unwrap(), v(0.0, 5.0, 0.0), 1e-12, "S_u");
    assert_near(d.get(0, 1).unwrap(), v(-3.0, 0.0, 0.0), 1e-12, "S_v");
    assert_near(d.get(2, 0).unwrap(), v(-5.0, 0.0, 0.0), 1e-12, "S_uu");
    assert_near(d.get(1, 1).unwrap(), v(0.0, -3.0, 0.0), 1e-12, "S_uv");
    assert_near(d.get(0, 2).unwrap(), v(0.0, 0.0, -3.0), 1e-12, "S_vv");
}

#[test]
fn a_pythagorean_point() {
    // cos u = 4/5, sin u = 3/5 and the same for v: rho = 5 + 3 * 4/5 = 37/5.
    // Exact (oracle/exact_values.py section 1): P = (148/25, 111/25, 9/5)
    // = (5.92, 4.44, 1.8), n = (16/25, 12/25, 3/5) = (.64, .48, .6); with
    // cos v = 3/5, sin v = 4/5: P = (136/25, 102/25, 12/5) = (5.44, 4.08, 2.4),
    // n = (12/25, 9/25, 4/5) = (.48, .36, .8).
    let (a, b) = (3.0_f64.atan2(4.0), 4.0_f64.atan2(3.0));
    let t = torus(world_frame(), 5.0, 3.0, FULL, FULL);
    let at = |u, v| t.evaluate(u, v).unwrap();
    assert_points_near(at(a, a), Point3::new(5.92, 4.44, 1.8), "(a, a)");
    assert_points_near(at(a, b), Point3::new(5.44, 4.08, 2.4), "(a, b)");
    assert_near(
        t.normal(a, a).unwrap(),
        Vector3::new(0.64, 0.48, 0.6),
        1e-12,
        "n(a, a)",
    );
    assert_near(
        t.normal(a, b).unwrap(),
        Vector3::new(0.48, 0.36, 0.8),
        1e-12,
        "n(a, b)",
    );
}

#[test]
fn points_follow_the_closed_form_for_any_frame() {
    // S(u, v) = O + (R + r cos v)(cos u X + sin u Y) + r sin v Z, written out
    // by `point` from the frame's axes (spec 3), not from the code's helpers.
    for (major, minor, u, v) in shapes() {
        let f = tilted_frame();
        let t = torus(f, major, minor, u, v);
        for &uu in &spread(u, 8) {
            for &vv in &spread(v, 8) {
                let expected = point(&f, major, minor, uu, vv);
                assert_points_near(t.evaluate(uu, vv).unwrap(), expected, "point");
            }
        }
    }
}

#[test]
fn every_point_satisfies_the_implicit_equation() {
    // (hypot(x, y) - R)^2 + z^2 = r^2 in the frame's own coordinates, on the
    // part with rho > 0, which is all of the domain (also when r >= R).
    for (major, minor, u, v) in shapes() {
        let f = tilted_frame();
        let t = torus(f, major, minor, u, v);
        for &uu in &spread(u, 12) {
            for &vv in &spread(v, 12) {
                let (x, y, z) = local(&f, t.evaluate(uu, vv).unwrap());
                let lhs = ((x.hypot(y) - major).powi(2) + z * z).sqrt();
                assert!(
                    (lhs - minor).abs() < 1e-11,
                    "({uu}, {vv}): {lhs} vs {minor}"
                );
                assert!(x.hypot(y) > 0.0);
            }
        }
    }
}

#[test]
fn the_normal_is_the_unit_vector_from_the_centre_of_the_tube() {
    // P - (O + R e_r) = r (cos v e_r + sin v Z), so dividing by r gives the
    // unit outward normal (spec 4) without a cross product.
    for (major, minor, u, v) in shapes() {
        let f = tilted_frame();
        let t = torus(f, major, minor, u, v);
        for &uu in &spread(u, 8) {
            for &vv in &spread(v, 8) {
                let ring = f.origin() + (f.x_axis() * uu.cos() + f.y_axis() * uu.sin()) * major;
                let expected = (t.evaluate(uu, vv).unwrap() - ring) * (1.0 / minor);
                let n = t.normal(uu, vv).unwrap();
                assert_near(n, expected, 1e-12, "normal");
                assert!((n.length() - 1.0).abs() < 1e-12);
            }
        }
    }
}

#[test]
fn the_normal_has_the_direction_of_the_cross_product_scaled_by_rho_and_r() {
    // S_u x S_v = rho r n, |S_u| = rho, |S_v| = r, S_u . S_v = 0.
    for (major, minor, u, v) in shapes() {
        let t = torus(tilted_frame(), major, minor, u, v);
        for &uu in &spread(u, 6) {
            for &vv in &spread(v, 6) {
                let d = t.derivatives(uu, vv, 1).unwrap();
                let (su, sv) = (d.get(1, 0).unwrap(), d.get(0, 1).unwrap());
                let rho = t.axis_distance(vv).unwrap();
                assert!(rho > 0.0);
                let expected = t.normal(uu, vv).unwrap() * (rho * minor);
                assert_near(su.cross(sv), expected, 1e-11, "S_u x S_v");
                assert!((su.length() - rho).abs() < 1e-11, "|S_u|");
                assert!((sv.length() - minor).abs() < 1e-11, "|S_v|");
                assert!(su.dot(sv).abs() < 1e-11, "S_u . S_v");
            }
        }
    }
}

#[test]
fn derivatives_follow_the_closed_form_to_any_order() {
    // S_(i,j) = rho_j (cos^(i) u X + sin^(i) u Y) + [i = 0] r sin^(j) v Z,
    // rho_0 = R + r cos v, rho_j = r cos^(j) v for j >= 1 (spec 3); the k-th
    // derivative of cos t is cos(t + k pi/2), of sin t is sin(t + k pi/2).
    for (major, minor, u, v) in shapes() {
        let f = tilted_frame();
        let t = torus(f, major, minor, u, v);
        for &uu in &spread(u, 3) {
            for &vv in &spread(v, 3) {
                let d = t.derivatives(uu, vv, 6).unwrap();
                for total in 1..=6 {
                    for j in 0..=total {
                        let i = total - j;
                        let radial = f.x_axis() * d_cos(uu, i) + f.y_axis() * d_sin(uu, i);
                        let ring = if j == 0 {
                            major + minor * vv.cos()
                        } else {
                            minor * d_cos(vv, j)
                        };
                        let mut expected = radial * ring;
                        if i == 0 {
                            expected = expected + f.z_axis() * (minor * d_sin(vv, j));
                        }
                        let what = format!("S_({i}, {j}) at ({uu}, {vv})");
                        assert_near(d.get(i, j).unwrap(), expected, 1e-11, &what);
                    }
                }
            }
        }
    }
}

#[test]
fn derivatives_are_supported_up_to_the_highest_order_and_refused_above() {
    let t = torus(tilted_frame(), 5.0, 3.0, FULL, FULL);
    let d = t.derivatives(1.0, 2.0, MAX_DERIVATIVE_ORDER).unwrap();
    assert!(d.get(MAX_DERIVATIVE_ORDER, 0).is_some());
    assert!(d.get(0, MAX_DERIVATIVE_ORDER).is_some());
    assert_eq!(
        t.derivatives(1.0, 2.0, MAX_DERIVATIVE_ORDER + 1)
            .map(|_| ()),
        Err(GeometryError::UnsupportedDerivativeOrder {
            requested: MAX_DERIVATIVE_ORDER + 1,
            max: MAX_DERIVATIVE_ORDER,
        })
    );
    // Order 0 is the point alone.
    let none = t.derivatives(1.0, 2.0, 0).unwrap();
    assert_eq!(none.point(), t.evaluate(1.0, 2.0).unwrap());
    assert_eq!(none.get(1, 0), None);
}

#[test]
fn the_surface_is_symmetric_about_the_plane_of_the_ring() {
    // evaluate(u, -v) mirrors evaluate(u, v) in the frame's z.
    let f = tilted_frame();
    let t = torus(f, 1.0, 2.0, range(-1.0, 4.0), range(-1.8, 1.8));
    for &u in &spread(t.u_domain(), 6) {
        for &v in &spread(range(0.0, 1.8), 6) {
            let (x, y, z) = local(&f, t.evaluate(u, v).unwrap());
            let (mx, my, mz) = local(&f, t.evaluate(u, -v).unwrap());
            assert!((x - mx).abs() < 1e-12 && (y - my).abs() < 1e-12, "{u} {v}");
            assert!((z + mz).abs() < 1e-12, "{u} {v}");
            let (nx, ny, nz) = local(&f, f.origin() + t.normal(u, v).unwrap());
            let (mnx, mny, mnz) = local(&f, f.origin() + t.normal(u, -v).unwrap());
            assert!((nx - mnx).abs() < 1e-12 && (ny - mny).abs() < 1e-12);
            assert!((nz + mnz).abs() < 1e-12);
        }
    }
}

#[test]
fn turning_u_rotates_the_point_about_the_axis() {
    // Shifting u by a moves the point by the rotation of angle a about the
    // frame's z axis (Rodrigues' formula, written out in the test).
    let f = tilted_frame();
    let t = torus(f, 5.0, 3.0, range(-3.0, 3.0), FULL);
    let (z, o) = (f.z_axis(), f.origin());
    for &u in &spread(range(-1.0, 1.0), 4) {
        for &v in &spread(FULL, 6) {
            for a in [0.3_f64, 1.1, 2.0] {
                let d = t.evaluate(u, v).unwrap() - o;
                let turned = d * a.cos() + z.cross(d) * a.sin() + z * (z.dot(d) * (1.0 - a.cos()));
                let got = t.evaluate(u + a, v).unwrap();
                assert_points_near(got, o + turned, "rotated");
            }
        }
    }
}

// Area, by sums in the test.

/// Composite Simpson's rule over `[a, b]` in `n` intervals, `n` even.
fn simpson(a: f64, b: f64, n: usize, f: impl Fn(f64) -> f64) -> f64 {
    let h = (b - a) / n as f64;
    let mut sum = f(a) + f(b);
    for k in 1..n {
        sum += f((a + k as f64 * h).min(b)) * if k % 2 == 1 { 4.0 } else { 2.0 };
    }
    sum * h / 3.0
}

/// The integral of `|S_u x S_v|`, by Simpson in `u` (4 intervals) and in `v`.
fn area(t: &Torus, n_v: usize) -> f64 {
    let (ud, vd) = (t.u_domain(), t.v_domain());
    simpson(ud.start(), ud.end(), 4, |u| {
        simpson(vd.start(), vd.end(), n_v, |v| {
            let d = t.derivatives(u, v, 1).unwrap();
            d.get(1, 0).unwrap().cross(d.get(0, 1).unwrap()).length()
        })
    })
}

#[test]
fn the_area_of_a_whole_torus_is_four_pi_squared_r_r() {
    // 4 pi^2 R r as exact rationals rounded once (oracle/exact_values.py
    // section 2): R=3 r=1 -> 118.43525281307231, R=5 r=3 -> 592.1762640653615.
    let t = torus(tilted_frame(), 3.0, 1.0, FULL, FULL);
    assert!((area(&t, 400) - 118.435_252_813_072_31).abs() < 1e-7);
    let wide = torus(world_frame(), 5.0, 3.0, FULL, FULL);
    assert!((area(&wide, 400) - 592.176_264_065_361_5).abs() < 1e-7);
}

#[test]
fn the_area_of_a_patch_is_r_du_times_r_dv_plus_r_times_the_change_in_sin() {
    // u in [0.5, 2], v in [-1, 2], R = 3, r = 1:
    // 1.5 * (3 * 3 + sin 2 + sin 1) = 16.126152617450366 (exact, section 2).
    let t = torus(world_frame(), 3.0, 1.0, range(0.5, 2.0), range(-1.0, 2.0));
    assert!((area(&t, 400) - 16.126_152_617_450_366).abs() < 1e-7);
    // The outer part of a tube wider than the ring: R = 1, r = 2, v in
    // [-1.8, 1.8]: 2 * 2pi * (3.6 + 4 sin 1.8) = 94.18985521781723 (exact).
    let fat = torus(world_frame(), 1.0, 2.0, FULL, range(-1.8, 1.8));
    assert!((area(&fat, 400) - 94.189_855_217_817_23).abs() < 1e-7);
}

// The box in part 2: contains the surface, within R + r of the origin.

#[test]
fn the_box_contains_every_sample_and_stays_within_ring_plus_tube_of_the_origin() {
    for frame in [tilted_frame(), world_frame()] {
        for (major, minor, u, v) in shapes() {
            let t = torus(frame, major, minor, u, v);
            let b = t.bounding_box().unwrap();
            let o = frame.origin();
            let reach = major + minor + 1e-12;
            for (lo, hi, c) in [
                (b.min().x, b.max().x, o.x),
                (b.min().y, b.max().y, o.y),
                (b.min().z, b.max().z, o.z),
            ] {
                assert!(lo >= c - reach && hi <= c + reach, "{lo} {hi} around {c}");
            }
            for &uu in &spread(u, 24) {
                for &vv in &spread(v, 24) {
                    let p = t.evaluate(uu, vv).unwrap();
                    let (lo, hi) = (b.min(), b.max());
                    for (c, l, h) in [(p.x, lo.x, hi.x), (p.y, lo.y, hi.y), (p.z, lo.z, hi.z)] {
                        assert!(c >= l - 1e-12 && c <= h + 1e-12, "{p:?} outside {b:?}");
                    }
                }
            }
        }
    }
}

// Seams, trait object, errors.

#[test]
fn both_seams_are_distinct_parameter_values_of_one_curve_each() {
    // A full turn in u or in v: the two ends are two parameter values of one
    // circle, and nothing hides it (a whole torus is V=1, E=2, F=1).
    let f = tilted_frame();
    let t = torus(f, 5.0, 3.0, FULL, FULL);
    assert_eq!((t.u_domain(), t.v_domain()), (FULL, FULL));
    for s in spread(FULL, 7) {
        for (a, b) in [((0.0, s), (TAU, s)), ((s, 0.0), (s, TAU))] {
            let gap = t.evaluate(a.0, a.1).unwrap() - t.evaluate(b.0, b.1).unwrap();
            assert!(gap.length() < 1e-12, "{a:?} and {b:?}: {gap:?}");
            let (na, nb) = (t.normal(a.0, a.1).unwrap(), t.normal(b.0, b.1).unwrap());
            assert_near(na, nb, 1e-12, "normal across the seam");
        }
    }
}

#[test]
fn is_a_shared_trait_object() {
    let t = torus(world_frame(), 5.0, 3.0, FULL, FULL);
    let shared: Arc<dyn Surface + Send + Sync> = Arc::new(t);
    assert_eq!(shared.as_any().downcast_ref::<Torus>(), Some(&t));
    assert_eq!(shared.u_domain(), FULL);
    assert_eq!(shared.v_domain(), FULL);
}

#[test]
fn parameters_outside_the_domains_are_refused_u_first() {
    let (u, v) = (range(1.0, 2.0), range(3.0, 4.0));
    let t = torus(world_frame(), 5.0, 3.0, u, v);
    let (bad_u, bad_v) = (0.5, 5.0);
    let at_u = GeometryError::ParameterOutOfDomain {
        parameter: bad_u,
        domain: u,
    };
    let at_v = GeometryError::ParameterOutOfDomain {
        parameter: bad_v,
        domain: v,
    };
    // Both out: `u` is reported, by each method (G5 checker finding 3).
    assert_eq!(t.evaluate(bad_u, bad_v), Err(at_u));
    assert_eq!(t.normal(bad_u, bad_v), Err(at_u));
    assert_eq!(t.derivatives(bad_u, bad_v, 2).map(|_| ()), Err(at_u));
    // Only `v` out.
    assert_eq!(t.evaluate(1.5, bad_v), Err(at_v));
    assert_eq!(t.normal(1.5, bad_v), Err(at_v));
    assert_eq!(t.derivatives(1.5, bad_v, 2).map(|_| ()), Err(at_v));
    // The ends are inside, one float outside is not.
    assert!(t.evaluate(1.0, 3.0).is_ok());
    assert!(t.evaluate(2.0, 4.0).is_ok());
    assert!(t.evaluate(1.0_f64.next_down(), 3.0).is_err());
    assert!(t.evaluate(2.0_f64.next_up(), 4.0).is_err());
    assert!(t.evaluate(1.5, 3.0_f64.next_down()).is_err());
    assert!(t.evaluate(1.5, 4.0_f64.next_up()).is_err());
}

#[test]
fn a_nan_parameter_is_out_of_domain() {
    let t = torus(world_frame(), 5.0, 3.0, FULL, FULL);
    for (u, v) in [(f64::NAN, 1.0), (1.0, f64::NAN), (f64::NAN, f64::NAN)] {
        for result in [
            t.evaluate(u, v).map(|_| ()),
            t.normal(u, v).map(|_| ()),
            t.derivatives(u, v, 1).map(|_| ()),
        ] {
            assert!(
                matches!(result, Err(GeometryError::ParameterOutOfDomain { .. })),
                "({u}, {v}): {result:?}"
            );
        }
    }
}

#[test]
fn a_point_too_large_for_f64_overflows() {
    // The ring is 1e308 from the centre, which is itself at x = 1.7e308.
    let far = Frame::new(
        Point3::new(1.7e308, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        Tolerance::default(),
    )
    .unwrap();
    let t = torus(far, 1e308, 1e307, range(0.0, 1.0), range(0.0, 1.0));
    assert_eq!(t.evaluate(0.0, 0.0), Err(GeometryError::Overflow));
    assert_eq!(t.bounding_box(), Err(GeometryError::Overflow));
    // Along y the ring still fits.
    let back = torus(far, 1e308, 1e307, range(FRAC_PI_2, 2.0), range(0.0, 0.1));
    assert!(back.evaluate(FRAC_PI_2, 0.0).is_ok());
}

#[test]
fn a_huge_torus_at_the_origin_is_accepted_and_evaluates() {
    // R = 1e308, r = 1e307: 1.1e308 is finite.
    let t = torus(world_frame(), 1e308, 1e307, FULL, FULL);
    let p = t.evaluate(0.0, 0.0).unwrap();
    assert!((p.x - 1.1e308).abs() < 1e293, "{p:?}");
}

// The link to the shared rule for an undefined normal (decision D4).

#[test]
fn no_accepted_torus_has_an_undefined_normal_by_the_shared_rule() {
    // The rule is `|S_u x S_v| L <= tol max|S_u| max|S_v|`. With L the
    // largest distance from the axis it reduces to `rho <= tol`, which
    // `Torus::new` refuses on the whole domain. The gap here is twice it.
    let tol = Tolerance::default().linear();
    let (major, minor) = (1.0, 1.0 - 2e-5);
    let t = torus(world_frame(), major, minor, FULL, FULL);
    let size = major + minor;
    let scale = NormalScale::new(size, size, minor).unwrap();
    for &u in &spread(FULL, 8) {
        for &v in &spread(FULL, 40) {
            assert!(t.normal(u, v).is_ok(), "({u}, {v})");
            assert!(t.checked_normal(u, v, &scale, tol).is_ok(), "({u}, {v})");
        }
    }
    // The inner circle itself, v = pi.
    assert!(t.normal(0.0, PI).is_ok());
    assert!(t.checked_normal(0.0, PI, &scale, tol).is_ok());
}

#[test]
fn the_rule_is_undefined_exactly_where_rho_is_the_tolerance() {
    // Why the constructor's comparison is `<=`: with rho = 0.5, r = 1.5 and
    // L = max rho = 2 (all exact in binary), the rule calls the normal
    // undefined at rho = tol and just under, and defined just over.
    let scale = NormalScale::new(2.0, 2.0, 1.5).unwrap();
    assert!(normal_is_undefined(0.5 * 1.5, &scale, 0.5));
    assert!(normal_is_undefined(0.5_f64.next_down() * 1.5, &scale, 0.5));
    assert!(!normal_is_undefined(0.5_f64.next_up() * 1.5, &scale, 0.5));
}
