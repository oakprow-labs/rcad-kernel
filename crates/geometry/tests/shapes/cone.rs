//! Behavioural tests for `Cone`. Expected values come from cones whose
//! slope is a ratio of whole numbers: `tan = 3/4` has `sin = 3/5` and
//! `cos = 4/5`, and `tan = 5/12` has `sin = 5/13` and `cos = 12/13`. The
//! arithmetic is written beside each test.

use super::{
    assert_turn_limit, custom_tolerance_cases, invalid_radii, range, tilted_frame, world_frame,
};
use numeric::Tolerance;
use rcad_geometry::{
    Circle, Cone, Curve, Frame, GeometryError, ParameterRange, Point3, Surface, SurfaceDerivatives,
    Vector3,
};
use shape_checks::{ROUNDING, assert_near, assert_points_near, check_surface};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};
use std::sync::Arc;

const FULL: ParameterRange = ParameterRange::FULL_TURN;

/// Half-angle with `tan = 3/4`, `sin = 3/5`, `cos = 4/5`.
fn three_four() -> f64 {
    0.75_f64.atan()
}

/// Half-angle with `tan = 5/12`, `sin = 5/13`, `cos = 12/13`.
fn five_twelve() -> f64 {
    (5.0_f64 / 12.0).atan()
}

fn cone(frame: Frame, radius: f64, half_angle: f64, u: ParameterRange, v: ParameterRange) -> Cone {
    Cone::new(frame, radius, half_angle, u, v, Tolerance::default()).unwrap()
}

/// What [`Cone::new`] says about a cone in the world frame.
fn check_new(
    radius: f64,
    half_angle: f64,
    u: ParameterRange,
    v: ParameterRange,
    tolerance: Tolerance,
) -> Result<(), GeometryError> {
    Cone::new(world_frame(), radius, half_angle, u, v, tolerance).map(|_| ())
}

/// The radius at `v`, in the order the documentation gives: this is the
/// formula whose rounding the exact-boundary tests depend on.
fn radius_at(radius: f64, half_angle: f64, v: f64) -> f64 {
    radius + v * half_angle.tan()
}

fn tolerance_with_linear(linear: f64) -> Tolerance {
    Tolerance::new(linear, Tolerance::default().angular()).unwrap()
}

/// `p` in the frame's own coordinates.
fn local(frame: &Frame, p: Point3) -> Vector3 {
    let d = p - frame.origin();
    Vector3::new(
        d.dot(frame.x_axis()),
        d.dot(frame.y_axis()),
        d.dot(frame.z_axis()),
    )
}

/// `n` in the frame's own coordinates.
fn local_direction(frame: &Frame, n: Vector3) -> Vector3 {
    Vector3::new(
        n.dot(frame.x_axis()),
        n.dot(frame.y_axis()),
        n.dot(frame.z_axis()),
    )
}

/// Nine parameters over `domain`, both ends included.
fn grid(domain: ParameterRange) -> Vec<f64> {
    (0..=8)
        .map(|i| (domain.start() + domain.length() * f64::from(i) / 8.0).min(domain.end()))
        .collect()
}

// The contract every surface meets.

#[test]
fn meets_the_surface_contract() {
    // Samples of a full turn miss an extreme by at most
    // `r * (1 - cos(pi / 32)) = 0.0048 r`, and `r` reaches 2 + 0.75 * 6 = 6.5.
    for frame in [tilted_frame(), world_frame()] {
        let full = cone(frame, 2.0, three_four(), FULL, range(-1.0, 6.0));
        check_surface(&full, 3, 0.04);
        let part = cone(frame, 2.0, three_four(), range(-4.0, -1.0), range(1.0, 3.0));
        check_surface(&part, 3, 0.04);
    }
}

#[test]
fn meets_the_surface_contract_at_other_slopes() {
    for half_angle in [five_twelve(), FRAC_PI_4, 0.05, FRAC_PI_2 - 0.05] {
        let k = half_angle.tan();
        // The radius at the low end is 1 and at the high end 1 + 2 k.
        let c = cone(tilted_frame(), 1.0, half_angle, FULL, range(0.0, 2.0));
        check_surface(&c, 3, 0.0048 * (1.0 + 2.0 * k) * 1.01);
    }
}

#[test]
fn meets_the_surface_contract_at_any_size() {
    // The radius runs from size / 4 to 2.5 size, so a miss is at most
    // 0.0048 * 2.5 size = 0.012 size.
    for size in [1e-3, 1e4] {
        for frame in [tilted_frame(), world_frame()] {
            let c = cone(frame, size, three_four(), FULL, range(-size, 2.0 * size));
            check_surface(&c, 3, 0.02 * size);
        }
    }
}

#[test]
fn meets_the_surface_contract_with_a_domain_that_ends_at_the_apex() {
    // R = 0: the apex is at v = 0, and the radius there is exactly 0.
    for frame in [tilted_frame(), world_frame()] {
        let c = cone(frame, 0.0, three_four(), FULL, range(0.0, 3.0));
        check_surface(&c, 3, 0.02);
    }
    // R = 2: the apex is at v = -2 / 0.75, which `f64` only approximates, so
    // the radius there is zero up to rounding.
    let apex = -2.0 / 0.75;
    let c = cone(world_frame(), 2.0, three_four(), FULL, range(apex, 4.0));
    check_surface(&c, 3, 0.04);
}

// What the parameters mean.

#[test]
fn parameters_are_angle_and_height_and_the_normal_points_away_from_the_axis() {
    // R = 2, tan = 3/4: r(v) = 2 + 0.75 v, so r(4) = 5.
    let c = cone(world_frame(), 2.0, three_four(), FULL, range(-1.0, 5.0));
    assert_near(
        c.evaluate(0.0, 4.0).unwrap() - Point3::new(0.0, 0.0, 0.0),
        Vector3::new(5.0, 0.0, 4.0),
        ROUNDING,
        "point",
    );
    assert_near(
        c.evaluate(FRAC_PI_2, 0.0).unwrap() - Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 2.0, 0.0),
        ROUNDING,
        "section at v = 0",
    );
    // S_u = r (-sin u, cos u, 0) = (0, 5, 0), S_v = (0.75 cos u, 0.75 sin u, 1)
    // = (0.75, 0, 1), S_uu = (-5, 0, 0), S_uv = (0, 0.75, 0), S_vv = 0.
    let d = c.derivatives(0.0, 4.0, 2).unwrap();
    let at = |i, j| d.get(i, j).unwrap();
    assert_near(at(1, 0), Vector3::new(0.0, 5.0, 0.0), ROUNDING, "S_u");
    assert_near(at(0, 1), Vector3::new(0.75, 0.0, 1.0), ROUNDING, "S_v");
    assert_near(at(2, 0), Vector3::new(-5.0, 0.0, 0.0), ROUNDING, "S_uu");
    assert_near(at(1, 1), Vector3::new(0.0, 0.75, 0.0), ROUNDING, "S_uv");
    assert_near(at(0, 2), Vector3::ZERO, ROUNDING, "S_vv");
    // S_u x S_v = (5 * 1 - 0, 0 - 0, 0 - 5 * 0.75) = (5, 0, -3.75), of length
    // 6.25, so the normal is (0.8, 0, -0.6).
    assert_near(
        c.normal(0.0, 4.0).unwrap(),
        Vector3::new(0.8, 0.0, -0.6),
        ROUNDING,
        "normal",
    );
}

#[test]
fn the_cone_widens_with_v_and_its_apex_is_below_the_origin() {
    // r(v) = 0.75 v for R = 0, and the radius at v = -R / tan for any R is 0.
    let c = cone(world_frame(), 0.0, three_four(), FULL, range(0.0, 8.0));
    assert_near(
        c.evaluate(0.0, 0.0).unwrap() - Point3::new(0.0, 0.0, 0.0),
        Vector3::ZERO,
        ROUNDING,
        "apex",
    );
    assert_near(
        c.evaluate(0.0, 8.0).unwrap() - Point3::new(0.0, 0.0, 0.0),
        Vector3::new(6.0, 0.0, 8.0),
        ROUNDING,
        "far end",
    );
}

#[test]
fn points_follow_the_closed_form_for_any_frame() {
    // tan = 5/12: r(v) = 1.5 + (5/12) v. The point is
    // O + r (cos u X + sin u Y) + v Z.
    let (radius, k) = (1.5, 5.0 / 12.0);
    let f = tilted_frame();
    let c = cone(f, radius, five_twelve(), range(-1.0, 4.0), range(-3.0, 7.0));
    for u in grid(c.u_domain()) {
        for v in grid(c.v_domain()) {
            let r = radius + k * v;
            let expected =
                f.origin() + (f.x_axis() * u.cos() + f.y_axis() * u.sin()) * r + f.z_axis() * v;
            assert_points_near(c.evaluate(u, v).unwrap(), expected, "point");
        }
    }
}

#[test]
fn every_point_satisfies_the_implicit_equation() {
    // In the frame's own coordinates: x^2 + y^2 = (R + k z)^2, with
    // R + k z >= 0, and z = v.
    for (half_angle, k) in [(three_four(), 0.75), (five_twelve(), 5.0 / 12.0)] {
        let f = tilted_frame();
        let c = cone(f, 2.0, half_angle, FULL, range(-1.0, 6.0));
        for u in grid(c.u_domain()) {
            for v in grid(c.v_domain()) {
                let p = local(&f, c.evaluate(u, v).unwrap());
                let r = 2.0 + k * p.z;
                assert!(r >= 0.0);
                assert!(
                    (p.x.hypot(p.y) - r).abs() <= 1e-12 * (1.0 + r),
                    "({u}, {v}): {p:?}"
                );
                assert!((p.z - v).abs() <= 1e-12, "({u}, {v}): z = {}", p.z);
            }
        }
    }
}

#[test]
fn the_normal_makes_the_same_angle_with_the_axis_everywhere() {
    // n = cos(a) radial - sin(a) z, so n . z = -sin(a): -3/5 and -5/13. Its
    // part across the axis is cos(a): 4/5 and 12/13, along the radial.
    for (half_angle, sin, cos) in [
        (three_four(), 3.0 / 5.0, 4.0 / 5.0),
        (five_twelve(), 5.0 / 13.0, 12.0 / 13.0),
    ] {
        let f = tilted_frame();
        let c = cone(f, 2.0, half_angle, FULL, range(-1.0, 6.0));
        for u in grid(c.u_domain()) {
            for v in grid(c.v_domain()) {
                let n = c.normal(u, v).unwrap();
                assert!((n.length() - 1.0).abs() <= 1e-12, "({u}, {v})");
                let n = local_direction(&f, n);
                assert_near(
                    n,
                    Vector3::new(cos * u.cos(), cos * u.sin(), -sin),
                    ROUNDING,
                    "normal",
                );
            }
        }
    }
}

#[test]
fn derivatives_follow_the_closed_form_to_any_order() {
    // S_{i,0} = r radial^(i), S_{i,1} = k radial^(i) for i >= 1, S_{0,1} =
    // k radial + z, and every partial with j >= 2 is zero. radial^(i)(u) is
    // (cos(u + i pi / 2), sin(u + i pi / 2)).
    let (radius, k) = (1.5, 5.0 / 12.0);
    let c = cone(world_frame(), radius, five_twelve(), FULL, range(-2.0, 6.0));
    let (u, v) = (0.9, 2.5);
    let d: SurfaceDerivatives = c.derivatives(u, v, 6).unwrap();
    let r = radius + k * v;
    let radial = |i: usize| {
        let a = u + i as f64 * FRAC_PI_2;
        Vector3::new(a.cos(), a.sin(), 0.0)
    };
    for i in 0..=6usize {
        for j in 0..=(6 - i) {
            let expected = match (i, j) {
                (0, 0) => continue,
                (0, 1) => radial(0) * k + Vector3::new(0.0, 0.0, 1.0),
                (i, 0) => radial(i) * r,
                (i, 1) => radial(i) * k,
                _ => Vector3::ZERO,
            };
            assert_near(
                d.get(i, j).unwrap(),
                expected,
                1e-11,
                &format!("({i}, {j})"),
            );
        }
    }
    assert_eq!(d.get(4, 3), None);
}

#[test]
fn the_apex_has_a_point_and_derivatives_but_no_normal() {
    // R = 0, v = 0: r = 0, so S_u is zero and the point is the origin.
    let c = cone(world_frame(), 0.0, three_four(), FULL, range(0.0, 3.0));
    assert_eq!(c.evaluate(1.0, 0.0), Ok(Point3::new(0.0, 0.0, 0.0)));
    let d = c.derivatives(1.0, 0.0, 2).unwrap();
    assert_eq!(d.get(1, 0), Some(Vector3::ZERO));
    assert_eq!(
        c.normal(1.0, 0.0),
        Err(GeometryError::UndefinedNormal { u: 1.0, v: 0.0 })
    );
    // The default rule over the same surface agrees at this exact apex: the
    // cross product is zero.
    let scale = rcad_geometry::NormalScale::new(2.25, 2.25, 1.25).unwrap();
    assert_eq!(
        c.checked_normal(1.0, 0.0, &scale, 1e-5),
        Err(GeometryError::UndefinedNormal { u: 1.0, v: 0.0 })
    );
}

// Lateral area.

/// The area by Simpson's rule with eight intervals each way, of
/// `|S_u x S_v|`. That is `r(v) / cos(a)`: linear in `v` and constant in `u`,
/// so the rule is exact up to rounding.
fn area(c: &Cone) -> f64 {
    let (ud, vd) = (c.u_domain(), c.v_domain());
    let n = 8;
    let weight = |i: usize| match i {
        0 | 8 => 1.0,
        i if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    let mut sum = 0.0;
    for i in 0..=n {
        let u = (ud.start() + ud.length() * i as f64 / n as f64).min(ud.end());
        for j in 0..=n {
            let v = (vd.start() + vd.length() * j as f64 / n as f64).min(vd.end());
            let d = c.derivatives(u, v, 1).unwrap();
            let cross = d.get(1, 0).unwrap().cross(d.get(0, 1).unwrap());
            sum += weight(i) * weight(j) * cross.length();
        }
    }
    sum * (ud.length() / n as f64 / 3.0) * (vd.length() / n as f64 / 3.0)
}

#[test]
fn the_area_of_a_frustum_is_pi_times_the_radii_times_the_slant() {
    // tan = 3/4, cos = 4/5, R = 2, v in [-1, 3]: r = 1.25 and 4.25, the slant
    // is 4 / 0.8 = 5, so a full turn is pi * (1.25 + 4.25) * 5 = 27.5 pi.
    // A turn fraction du / (2 pi) of it is (du / 2) * 5.5 * 5 = 13.75 du: for
    // u in [0.5, 2] it is 1.5 * 13.75 = 20.625.
    let full = cone(world_frame(), 2.0, three_four(), FULL, range(-1.0, 3.0));
    let expected = 27.5 * PI;
    assert!((area(&full) - expected).abs() <= 1e-12 * expected);
    let part = cone(
        world_frame(),
        2.0,
        three_four(),
        range(0.5, 2.0),
        range(-1.0, 3.0),
    );
    assert!((area(&part) - 20.625).abs() <= 1e-12 * 20.625);
}

#[test]
fn the_area_of_a_cone_from_its_apex_is_pi_times_the_radius_times_the_slant() {
    // 45 degrees, R = 0, v in [0, 2]: r = 2 at the end and the slant is
    // 2 sqrt 2, so a full turn is pi * 2 * 2 sqrt 2 = 4 sqrt 2 pi.
    let c = cone(world_frame(), 0.0, FRAC_PI_4, FULL, range(0.0, 2.0));
    let expected = 4.0 * 2.0_f64.sqrt() * PI;
    assert!((area(&c) - expected).abs() <= 1e-12 * expected);
}

// The box.

#[test]
fn box_is_exact() {
    let assert_box = |c: &Cone, min, max| {
        let b = c.bounding_box().unwrap();
        assert_points_near(b.min(), min, "min");
        assert_points_near(b.max(), max, "max");
    };
    let p = Point3::new;
    // R = 2, tan = 3/4, v in [-1, 5]: the rims have radius 1.25 and 5.75.
    let v = range(-1.0, 5.0);
    let full = cone(world_frame(), 2.0, three_four(), FULL, v);
    assert_box(&full, p(-5.75, -5.75, -1.0), p(5.75, 5.75, 5.0));
    // u in [pi/4, 3 pi/4]: x = r cos u peaks at +-r / sqrt 2 of the larger
    // rim, y = r sin u is at least 1.25 / sqrt 2 (smaller rim, either end of
    // the arc) and at most 5.75 (larger rim, u = pi/2).
    let part = cone(
        world_frame(),
        2.0,
        three_four(),
        range(FRAC_PI_4, 3.0 * FRAC_PI_4),
        v,
    );
    let s = std::f64::consts::SQRT_2;
    assert_box(&part, p(-5.75 / s, 1.25 / s, -1.0), p(5.75 / s, 5.75, 5.0));

    // Tilted: each rim is a circle in a plane with normal n, reaching
    // r * sqrt(1 - n_i^2) along model axis i from its centre O + v n.
    let f = tilted_frame();
    let n = f.z_axis();
    let rims = [(-1.0, 1.25), (5.0, 5.75)];
    let bound = |i: usize, sign: f64| {
        let get = |w: Vector3| [w.x, w.y, w.z][i];
        let o = [f.origin().x, f.origin().y, f.origin().z][i];
        rims.iter()
            .map(|&(v, r)| o + get(n) * v + sign * r * (1.0 - get(n) * get(n)).sqrt())
            .reduce(|a, b| if sign > 0.0 { a.max(b) } else { a.min(b) })
            .unwrap()
    };
    let tilted = cone(f, 2.0, three_four(), FULL, v);
    assert_box(
        &tilted,
        p(bound(0, -1.0), bound(1, -1.0), bound(2, -1.0)),
        p(bound(0, 1.0), bound(1, 1.0), bound(2, 1.0)),
    );
}

#[test]
fn box_of_a_cone_from_its_apex() {
    // R = 0, v in [0, 3]: the end rim has radius 2.25 and the other is a point.
    let c = cone(world_frame(), 0.0, three_four(), FULL, range(0.0, 3.0));
    let b = c.bounding_box().unwrap();
    assert_points_near(b.min(), Point3::new(-2.25, -2.25, 0.0), "min");
    assert_points_near(b.max(), Point3::new(2.25, 2.25, 3.0), "max");
}

#[test]
fn the_box_is_that_of_the_two_end_circles() {
    // Arcs that start and end at, before and after every extreme, against
    // `Circle`, which has its own tests.
    let t = Tolerance::default();
    let f = tilted_frame();
    let starts = (-20..20).map(|i| f64::from(i) * 0.37);
    let quarters = (-20..20).map(|i| f64::from(i) * FRAC_PI_2);
    for start in starts.chain(quarters) {
        for length in [0.3, FRAC_PI_2, PI, TAU] {
            let u = range(start, start + length);
            for frame in [f, world_frame()] {
                // r(-1) = 1.25 and r(5) = 5.75.
                let c = cone(frame, 2.0, three_four(), u, range(-1.0, 5.0));
                let rim = |v: f64, r: f64| {
                    let centre = frame.origin() + frame.z_axis() * v;
                    let at = Frame::new(centre, frame.z_axis(), frame.x_axis(), t).unwrap();
                    Circle::new(at, r, u, t).unwrap().bounding_box().unwrap()
                };
                let expected = rim(-1.0, 1.25).union(rim(5.0, 5.75));
                let b = c.bounding_box().unwrap();
                assert_points_near(b.min(), expected.min(), "min");
                assert_points_near(b.max(), expected.max(), "max");
            }
        }
    }
}

#[test]
fn just_past_the_apex_points_and_box_are_on_the_other_side_of_the_axis() {
    // A tolerance of 1 allows R = 0, v in [-0.5, 4], whose start is
    // 0.375 / 0.6 = 0.625 past the apex. The radii at the ends are -0.375 and
    // 3, so over a quarter turn the start's arc is in x, y <= 0.
    let c = Cone::new(
        world_frame(),
        0.0,
        three_four(),
        range(0.0, FRAC_PI_2),
        range(-0.5, 4.0),
        tolerance_with_linear(1.0),
    )
    .unwrap();
    let start = c.evaluate(0.0, -0.5).unwrap();
    assert_points_near(start, Point3::new(-0.375, 0.0, -0.5), "start");
    assert_eq!(
        c.normal(0.0, -0.5),
        Err(GeometryError::UndefinedNormal { u: 0.0, v: -0.5 })
    );
    let b = c.bounding_box().unwrap();
    assert_points_near(b.min(), Point3::new(-0.375, -0.375, -0.5), "min");
    assert_points_near(b.max(), Point3::new(3.0, 3.0, 4.0), "max");
}

// Accessors.

#[test]
fn accessors_return_what_was_given() {
    let f = tilted_frame();
    let c = cone(f, 2.5, 0.3, range(-1.0, 1.0), range(0.5, 2.0));
    assert_eq!(*c.frame(), f);
    assert_eq!(c.radius(), 2.5);
    assert_eq!(c.half_angle(), 0.3);
    assert_eq!(c.u_domain(), range(-1.0, 1.0));
    assert_eq!(c.v_domain(), range(0.5, 2.0));
}

#[test]
fn the_radius_at_v_is_radius_plus_v_times_tan() {
    let c = cone(world_frame(), 2.0, three_four(), FULL, range(-1.0, 3.0));
    for v in [-1.0, 0.0, 1.0, 3.0] {
        assert_eq!(c.radius_at(v), Ok(radius_at(2.0, three_four(), v)));
    }
    // At v = 0 it is the radius itself, bit for bit.
    assert_eq!(c.radius_at(0.0), Ok(2.0));
    // About 1.25 at one end and 4.25 at the other.
    assert!((c.radius_at(-1.0).unwrap() - 1.25).abs() <= 1e-15);
    assert!((c.radius_at(3.0).unwrap() - 4.25).abs() <= 1e-15);
}

#[test]
fn the_slope_is_tan_of_the_half_angle_bit_for_bit() {
    // At 3/4 the slope `tan` and `sin / cos` round to the same f64, so the
    // test above cannot tell them apart. Which angles they differ at depends
    // on the platform's maths library, so take the first angle from 0.81 up,
    // in steps of 0.01, where some v tells the two slopes apart.
    let vs = [0.5, 1.0, 2.0, 2.7, 3.0];
    let tells_apart = |a: f64| {
        vs.iter()
            .any(|&v| 1.0 + v * a.tan() != 1.0 + v * (a.sin() / a.cos()))
    };
    let a = (0..60)
        .map(|i| 0.81 + 0.01 * f64::from(i))
        .find(|&a| tells_apart(a))
        .expect("precondition: some angle in [0.81, 1.40] tells the slopes apart");
    let c = cone(world_frame(), 1.0, a, FULL, range(0.0, 3.0));
    for v in vs {
        assert_eq!(c.radius_at(v), Ok(1.0 + v * a.tan()), "a = {a}, v = {v}");
    }
}

#[test]
fn the_radius_at_v_is_refused_outside_the_domain() {
    // v = 0 is not in [1, 2].
    let c = cone(world_frame(), 2.0, three_four(), FULL, range(1.0, 2.0));
    for v in [0.0, 1.0_f64.next_down(), 2.0_f64.next_up(), f64::NAN] {
        assert!(matches!(
            c.radius_at(v),
            Err(GeometryError::ParameterOutOfDomain { .. })
        ));
    }
    assert!(c.radius_at(1.0).is_ok());
    assert!(c.radius_at(2.0).is_ok());
}

#[test]
fn is_a_shared_trait_object() {
    let c = cone(world_frame(), 2.0, three_four(), FULL, range(0.0, 1.0));
    let surface: Arc<dyn Surface + Send + Sync> = Arc::new(c);
    assert_eq!(surface.v_domain(), range(0.0, 1.0));
    assert_eq!(surface.as_any().downcast_ref::<Cone>(), Some(&c));
}

// Constructor: what is refused.

#[test]
fn covers_at_most_one_turn() {
    assert_turn_limit(|u| check_new(1.0, three_four(), u, range(0.0, 1.0), Tolerance::default()));
}

#[test]
fn angles_are_bounded_as_for_a_circle() {
    let max = ParameterRange::MAX_ANGLE;
    let build =
        |u: ParameterRange| check_new(1.0, three_four(), u, range(0.0, 1.0), Tolerance::default());
    assert_eq!(build(range(max - 1.0, max)), Ok(()));
    assert_eq!(build(range(-max, 1.0 - max)), Ok(()));
    for domain in [
        range(max - 1.0, max.next_up()),
        range((-max).next_down(), 1.0 - max),
    ] {
        assert_eq!(
            build(domain),
            Err(GeometryError::AngleOutOfRange { domain })
        );
    }
}

#[test]
fn rejects_negative_and_non_finite_radii_but_not_zero() {
    for radius in invalid_radii() {
        let c = Cone::new(
            world_frame(),
            radius,
            three_four(),
            FULL,
            range(0.0, 1.0),
            Tolerance::default(),
        );
        assert!(
            matches!(c, Err(GeometryError::InvalidRadius { .. })),
            "{radius} gave {c:?}"
        );
    }
    for radius in [0.0, -0.0] {
        let c = Cone::new(
            world_frame(),
            radius,
            three_four(),
            FULL,
            range(0.0, 1.0),
            Tolerance::default(),
        );
        assert!(c.is_ok(), "{radius} gave {c:?}");
    }
}

#[test]
fn rejects_half_angles_that_are_no_angle_of_a_cone() {
    for half_angle in [
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
        -1.0,
        -f64::MIN_POSITIVE,
        FRAC_PI_2.next_up(),
        PI,
    ] {
        let c = Cone::new(
            world_frame(),
            1.0,
            half_angle,
            FULL,
            range(0.0, 1.0),
            Tolerance::default(),
        );
        assert!(
            matches!(c, Err(GeometryError::InvalidHalfAngle { .. })),
            "{half_angle} gave {c:?}"
        );
    }
    let c = Cone::new(
        world_frame(),
        1.0,
        -1.0,
        FULL,
        range(0.0, 1.0),
        Tolerance::default(),
    );
    assert_eq!(c, Err(GeometryError::InvalidHalfAngle { half_angle: -1.0 }));
}

#[test]
fn a_half_angle_within_the_angular_tolerance_of_zero_is_a_cylinder() {
    // The comparison is `<`: exactly at the tolerance is accepted.
    let angular = 0.1;
    let t = Tolerance::new(1e-5, angular).unwrap();
    let with = |half_angle: f64| check_new(1.0, half_angle, FULL, range(0.0, 1.0), t);
    assert_eq!(with(angular), Ok(()));
    assert_eq!(with(angular.next_up()), Ok(()));
    let under = angular.next_down();
    assert_eq!(
        with(under),
        Err(GeometryError::ConeIsCylinder { half_angle: under })
    );
    assert_eq!(
        with(0.0),
        Err(GeometryError::ConeIsCylinder { half_angle: 0.0 })
    );
    assert!(matches!(
        with(-0.0),
        Err(GeometryError::ConeIsCylinder { .. })
    ));
}

#[test]
fn the_default_angular_tolerance_decides_the_cylinder_boundary() {
    let angular = Tolerance::default().angular();
    assert_eq!(angular, 1e-11);
    let with =
        |half_angle: f64| check_new(1.0, half_angle, FULL, range(0.0, 1.0), Tolerance::default());
    assert_eq!(with(angular), Ok(()));
    assert_eq!(with(angular.next_up()), Ok(()));
    assert_eq!(
        with(angular.next_down()),
        Err(GeometryError::ConeIsCylinder {
            half_angle: angular.next_down()
        })
    );
}

#[test]
fn a_half_angle_within_the_angular_tolerance_of_a_quarter_turn_is_a_plane() {
    // For a half-angle in [pi/4, pi/2], `FRAC_PI_2 - half_angle` is exact, so
    // choosing the tolerance as that difference puts the half-angle exactly
    // at the boundary, whatever the rounding of the half-angle itself.
    let at = 1.5;
    let angular = FRAC_PI_2 - at;
    assert!(angular > 0.0 && angular < 0.1);
    let t = Tolerance::new(1e-5, angular).unwrap();
    let with = |half_angle: f64| check_new(1.0, half_angle, FULL, range(0.0, 1.0), t);
    assert_eq!(with(at), Ok(()));
    assert_eq!(with(at.next_down()), Ok(()));
    let over = at.next_up();
    assert_eq!(
        with(over),
        Err(GeometryError::ConeIsPlane { half_angle: over })
    );
    assert_eq!(
        with(FRAC_PI_2),
        Err(GeometryError::ConeIsPlane {
            half_angle: FRAC_PI_2
        })
    );
}

#[test]
fn the_default_angular_tolerance_decides_the_plane_boundary() {
    // This close to a quarter turn the subtraction is exact, and floats are
    // 2.2e-16 apart. `last` is the last half-angle whose gap is not below
    // 1e-11.
    let angular = Tolerance::default().angular();
    let mut last = FRAC_PI_2 - angular;
    while FRAC_PI_2 - last < angular {
        last = last.next_down();
    }
    while FRAC_PI_2 - last.next_up() >= angular {
        last = last.next_up();
    }
    let build =
        |half_angle: f64| check_new(1.0, half_angle, FULL, range(0.0, 1.0), Tolerance::default());
    assert_eq!(build(last), Ok(()));
    for half_angle in [last.next_up(), FRAC_PI_2] {
        assert_eq!(
            build(half_angle),
            Err(GeometryError::ConeIsPlane { half_angle })
        );
    }
}

#[test]
fn a_cone_near_a_cylinder_or_a_plane_is_still_a_cone() {
    // tan(1e-6) is about 1e-6, and tan(pi/2 - 1e-6) about 1e6.
    for half_angle in [1e-6, FRAC_PI_2 - 1e-6] {
        let c = cone(world_frame(), 1.0, half_angle, FULL, range(0.0, 1.0));
        check_surface(&c, 3, 0.0048 * (1.0 + half_angle.tan()) * 1.01);
    }
}

#[test]
fn rejects_ends_within_tolerance_of_each_other_along_the_surface() {
    // v in [0, 2] at cos = 4/5: the ends are 2 / 0.8 = 2.5 apart along the
    // surface. R = 100, so no radius or arc is near the tolerance. The
    // comparison is `<`.
    let slant = 2.0 / three_four().cos();
    assert!((slant - 2.5).abs() < 1e-15);
    let with = |linear: f64| {
        let t = tolerance_with_linear(linear);
        check_new(100.0, three_four(), FULL, range(0.0, 2.0), t)
    };
    assert_eq!(with(slant), Ok(()));
    assert_eq!(with(slant.next_down()), Ok(()));
    assert_eq!(
        with(slant.next_up()),
        Err(GeometryError::ExtentBelowTolerance { extent: slant })
    );
}

#[test]
fn a_cone_close_to_a_plane_may_be_lower_than_the_tolerance() {
    // tan(pi/2 - 1e-6) is 1e6 to 12 digits, so v in [0, 2e-6] takes the radius
    // from 1 to 3: a ring 2 mm wide, and 2e-6 mm high.
    let half_angle = FRAC_PI_2 - 1e-6;
    let c = cone(world_frame(), 1.0, half_angle, FULL, range(0.0, 2e-6));
    assert!((c.radius_at(2e-6).unwrap() - 3.0).abs() < 1e-9);
    check_surface(&c, 3, 0.0048 * 3.01);
    // The ring is refused once it is narrower than the tolerance: 5e-12 high
    // is 5e-6 mm wide.
    let narrow = Cone::new(
        world_frame(),
        1.0,
        half_angle,
        FULL,
        range(0.0, 5e-12),
        Tolerance::default(),
    );
    assert!(matches!(
        narrow,
        Err(GeometryError::ExtentBelowTolerance { extent }) if (extent - 5e-6).abs() < 1e-14
    ));
}

#[test]
fn uses_the_callers_linear_tolerance() {
    for (extent, t, ok) in custom_tolerance_cases() {
        let with = |u: ParameterRange, v: ParameterRange| {
            Cone::new(world_frame(), 1.0, three_four(), u, v, t).is_ok()
        };
        assert_eq!(with(FULL, range(0.0, extent)), ok, "height {extent}");
        // The arc is about 1.75 * extent long here.
        assert_eq!(
            with(range(0.0, extent), range(0.0, 1.0)),
            ok,
            "arc {extent}"
        );
    }
}

#[test]
fn the_arc_at_the_larger_radius_must_be_longer_than_the_tolerance() {
    // R = 1, v in [0, 1]: the larger radius is `radius_at(1, ..)`, and over
    // u in [0, 0.5] the arc is half of it, exactly. The comparison is `<`.
    let r_end = radius_at(1.0, three_four(), 1.0);
    let arc = r_end * 0.5;
    let with = |linear: f64| {
        check_new(
            1.0,
            three_four(),
            range(0.0, 0.5),
            range(0.0, 1.0),
            tolerance_with_linear(linear),
        )
    };
    assert_eq!(with(arc), Ok(()));
    assert_eq!(with(arc.next_down()), Ok(()));
    assert_eq!(
        with(arc.next_up()),
        Err(GeometryError::ExtentBelowTolerance { extent: arc })
    );
}

#[test]
fn a_domain_whose_largest_radius_is_within_the_tolerance_is_refused() {
    // R = 0, v in [0, 2]: the largest radius is `2 * tan`, exact since 2 is a
    // power of two. At exactly the tolerance the normal is undefined on the
    // whole face (the comparison is `<=`), so it is refused.
    let r_end = radius_at(0.0, three_four(), 2.0);
    let with = |linear: f64| {
        check_new(
            0.0,
            three_four(),
            FULL,
            range(0.0, 2.0),
            tolerance_with_linear(linear),
        )
    };
    assert_eq!(
        with(r_end),
        Err(GeometryError::ExtentBelowTolerance { extent: r_end })
    );
    assert_eq!(
        with(r_end.next_up()),
        Err(GeometryError::ExtentBelowTolerance { extent: r_end })
    );
    assert_eq!(with(r_end.next_down()), Ok(()));
}

#[test]
fn a_domain_past_the_apex_is_refused() {
    // R = 0, v in [-2, 6]: the radius at the start is `-2 * tan`, exact, and
    // the start is 1.5 / 0.6 = 2.5 past the apex along the surface. Exactly
    // the tolerance past it is accepted.
    let r_start = radius_at(0.0, three_four(), -2.0);
    let past = -r_start / three_four().sin();
    assert!((past - 2.5).abs() < 1e-15);
    let with = |linear: f64| {
        let t = tolerance_with_linear(linear);
        check_new(0.0, three_four(), FULL, range(-2.0, 6.0), t)
    };
    assert_eq!(with(past), Ok(()));
    assert_eq!(with(past.next_up()), Ok(()));
    assert_eq!(
        with(past.next_down()),
        Err(GeometryError::PastApex { radius: r_start })
    );
}

#[test]
fn a_thin_cone_is_held_to_its_apex_by_distance_and_not_by_radius() {
    // At a half-angle of 1e-6 the radius 1 mm past the apex is only 1e-6,
    // below the tolerance of 1e-5. The start is still 1 mm past the apex.
    let with = |start: f64| check_new(0.0, 1e-6, FULL, range(start, 100.0), Tolerance::default());
    for start in [-1.0, -1.01e-5] {
        assert!(
            matches!(with(start), Err(GeometryError::PastApex { .. })),
            "{start}"
        );
    }
    assert_eq!(with(-0.99e-5), Ok(()));
}

#[test]
fn a_domain_covering_both_sides_of_the_apex_is_refused_by_default() {
    // R = 2, tan = 3/4: the apex is at v = -8/3. At v = -5 the radius is
    // 2 - 3.75 = -1.75.
    let c = Cone::new(
        world_frame(),
        2.0,
        three_four(),
        FULL,
        range(-5.0, 1.0),
        Tolerance::default(),
    );
    assert!(matches!(c, Err(GeometryError::PastApex { radius }) if (radius + 1.75).abs() < 1e-12));
    // Wholly beyond the apex, with a negative radius at both ends.
    let c = Cone::new(
        world_frame(),
        0.0,
        three_four(),
        FULL,
        range(-5.0, -4.0),
        Tolerance::default(),
    );
    assert!(matches!(c, Err(GeometryError::PastApex { radius }) if (radius + 3.75).abs() < 1e-12));
    // 1e-3 below the apex in v is 1.25e-3 along the surface, more than the
    // default tolerance, and 1e-6 is 1.25e-6, less.
    let with = |start: f64| {
        check_new(
            0.0,
            three_four(),
            FULL,
            range(start, 1.0),
            Tolerance::default(),
        )
    };
    assert!(matches!(with(-1e-3), Err(GeometryError::PastApex { .. })));
    assert_eq!(with(-1e-6), Ok(()));
}

#[test]
fn a_domain_may_end_at_the_apex_found_by_division() {
    // `-R / tan` is the apex only up to rounding, on either side of it. The
    // sizes go up to a kilometre, the largest a model can be.
    for (radius, half_angle) in [
        (2.0, three_four()),
        (1.0, 1e-6),
        (1e6, FRAC_PI_4),
        (1e6, FRAC_PI_2 - 1e-6),
    ] {
        let apex = -radius / half_angle.tan();
        for start in [apex, apex.next_up(), apex.next_down()] {
            let c = Cone::new(
                world_frame(),
                radius,
                half_angle,
                FULL,
                range(start, 2.0),
                Tolerance::default(),
            );
            assert!(c.is_ok(), "{start}: {c:?}");
        }
    }
}

#[test]
fn errors_are_reported_in_the_documented_order() {
    let t = Tolerance::default();
    let long = range(0.0, 7.0);
    // Half the tolerance along the surface (`0.625e-5` of height / cos), so
    // rule 6 refuses it. Rule 5 must fire first, so keep it that short.
    let flat = range(0.0, 0.5 * t.linear());
    let ok = three_four();
    let build = |radius: f64, half_angle: f64, u, v| check_new(radius, half_angle, u, v, t);
    // 1. The radius before the half-angle.
    assert!(matches!(
        build(f64::NAN, f64::NAN, long, flat),
        Err(GeometryError::InvalidRadius { .. })
    ));
    // 2. An invalid half-angle before the cylinder and plane.
    assert!(matches!(
        build(1.0, f64::NAN, long, flat),
        Err(GeometryError::InvalidHalfAngle { .. })
    ));
    // 3. The cylinder before the plane, and both before the domains.
    assert_eq!(
        build(1.0, 0.0, long, flat),
        Err(GeometryError::ConeIsCylinder { half_angle: 0.0 })
    );
    assert_eq!(
        build(1.0, FRAC_PI_2, long, flat),
        Err(GeometryError::ConeIsPlane {
            half_angle: FRAC_PI_2
        })
    );
    // The input of rule 5 does break rule 6 too: it is not vacuous.
    assert!(matches!(
        build(1.0, ok, FULL, flat),
        Err(GeometryError::ExtentBelowTolerance { .. })
    ));
    // 5. The angular domain before the height.
    assert_eq!(
        build(1.0, ok, long, flat),
        Err(GeometryError::ExceedsFullTurn { domain: long })
    );
    // 6. The length along the surface before an overflow. At 1e308 only a
    // huge tolerance makes a domain short, and `tan(1.5)` is 14.
    let high = range(1e308, 1e308 + 1e298);
    let huge = tolerance_with_linear(1e300);
    assert!(matches!(
        Cone::new(world_frame(), 0.0, 1.5, FULL, high, huge),
        Err(GeometryError::ExtentBelowTolerance { .. })
    ));
    assert_eq!(build(0.0, 1.5, FULL, high), Err(GeometryError::Overflow));
    // 7. An overflow before the apex: the radius at the start is minus
    // infinity.
    assert_eq!(
        build(0.0, 1.5, FULL, range(-1e308, 1.0)),
        Err(GeometryError::Overflow)
    );
    // 8. The apex before a radius too small.
    assert!(matches!(
        build(0.0, ok, FULL, range(-5.0, -4.0)),
        Err(GeometryError::PastApex { .. })
    ));
}

#[test]
fn a_radius_too_large_for_f64_overflows() {
    let t = Tolerance::default();
    // The radius at the end is `f64::MAX + 1e308 * tan`.
    let c = Cone::new(
        world_frame(),
        f64::MAX,
        FRAC_PI_4,
        FULL,
        range(0.0, 1e308),
        t,
    );
    assert_eq!(c, Err(GeometryError::Overflow));
    // A circumference too large for an `f64` is no reason to refuse the cone,
    // as for a cylinder: every point on it is finite.
    let c = cone(world_frame(), 1e308, three_four(), FULL, range(0.0, 1.0));
    assert_eq!(c.evaluate(0.0, 0.0), Ok(Point3::new(1e308, 0.0, 0.0)));
}

#[test]
fn a_point_too_large_for_f64_overflows() {
    // The frame is at x = 1.7e308 and the radius at the end is about 1e308:
    // their sum is too large.
    let origin = Point3::new(1.7e308, 0.0, 0.0);
    let frame = Frame::new(
        origin,
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        Tolerance::default(),
    )
    .unwrap();
    let c = cone(frame, 0.0, FRAC_PI_4, range(0.0, 1.0), range(0.0, 1e308));
    assert_eq!(c.evaluate(0.0, 1e308), Err(GeometryError::Overflow));
    assert_eq!(c.bounding_box(), Err(GeometryError::Overflow));
    // The near end is fine.
    assert!(c.evaluate(0.0, 0.0).is_ok());
}

// The normal at the apex, to the tolerance.

#[test]
fn the_normal_is_undefined_where_the_radius_is_at_most_the_tolerance() {
    // R = tolerance, at v = 0: `radius_at(R, a, 0) = R + 0 * tan = R`, exact.
    // The rule is `<=`. Both a short domain and a long one, since the rule
    // does not depend on the size of the face.
    let linear = Tolerance::default().linear();
    for top in [1.0, 100.0] {
        let normal_at_start = |radius: f64| {
            let c = cone(world_frame(), radius, three_four(), FULL, range(0.0, top));
            c.normal(0.0, 0.0)
        };
        let undefined = Err(GeometryError::UndefinedNormal { u: 0.0, v: 0.0 });
        assert_eq!(normal_at_start(linear), undefined, "at, top {top}");
        assert_eq!(
            normal_at_start(linear.next_down()),
            undefined,
            "under, top {top}"
        );
        // Over it: the cone's normal (0.8, 0, -0.6) at u = 0.
        assert_near(
            normal_at_start(linear.next_up()).unwrap(),
            Vector3::new(0.8, 0.0, -0.6),
            ROUNDING,
            "over",
        );
    }
}

#[test]
fn the_normal_threshold_is_the_radius_at_v_not_the_radius_at_the_origin() {
    // R = 0, so r(2) = `2 * tan` exactly. The tolerance is that value, a step
    // above and a step below. The domain's other end is far over it.
    let r = radius_at(0.0, three_four(), 2.0);
    for top in [10.0, 100.0] {
        let normal_at = |linear: f64| {
            let c = Cone::new(
                world_frame(),
                0.0,
                three_four(),
                FULL,
                range(0.0, top),
                tolerance_with_linear(linear),
            )
            .unwrap();
            c.normal(0.3, 2.0)
        };
        let undefined = Err(GeometryError::UndefinedNormal { u: 0.3, v: 2.0 });
        assert_eq!(normal_at(r), undefined, "at, top {top}");
        assert_eq!(normal_at(r.next_up()), undefined, "under, top {top}");
        let n = normal_at(r.next_down()).unwrap();
        // (0.8 cos 0.3, 0.8 sin 0.3, -0.6)
        let expected = Vector3::new(0.8 * 0.3_f64.cos(), 0.8 * 0.3_f64.sin(), -0.6);
        assert_near(n, expected, ROUNDING, "over");
    }
}

#[test]
fn the_normal_is_refused_outside_the_domain_before_the_apex_is_looked_at() {
    let c = cone(
        world_frame(),
        0.0,
        three_four(),
        range(0.0, 1.0),
        range(0.0, 3.0),
    );
    let past: f64 = 3.0_f64.next_up();
    // `(-1e-9, past)` has both out of the domain: `u` is reported, as `u` is
    // checked first.
    for (u, v, bad) in [
        (-1e-9, 0.0, -1e-9),
        (0.5, -1e-9, -1e-9),
        (0.5, past, past),
        (-1e-9, past, -1e-9),
    ] {
        assert!(
            matches!(
                c.normal(u, v),
                Err(GeometryError::ParameterOutOfDomain { parameter, .. }) if parameter == bad
            ),
            "normal ({u}, {v})"
        );
        assert!(
            matches!(
                c.evaluate(u, v),
                Err(GeometryError::ParameterOutOfDomain { parameter, .. }) if parameter == bad
            ),
            "evaluate ({u}, {v})"
        );
    }
}

// Messages.

#[test]
fn the_new_errors_say_what_is_wrong() {
    let text = |e: GeometryError| e.to_string();
    let invalid = text(GeometryError::InvalidHalfAngle { half_angle: -1.5 });
    assert!(invalid.contains("-1.5") && invalid.contains("half-angle"));
    let cylinder = text(GeometryError::ConeIsCylinder { half_angle: 0.25 });
    assert!(cylinder.contains("0.25") && cylinder.contains("cylinder"));
    let plane = text(GeometryError::ConeIsPlane { half_angle: 1.5 });
    assert!(plane.contains("1.5") && plane.contains("plane"));
    let apex = text(GeometryError::PastApex { radius: -0.25 });
    assert!(apex.contains("-0.25") && apex.contains("apex"));
}
