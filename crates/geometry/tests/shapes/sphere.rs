//! Behavioural tests for `Sphere` as a surface. Expected values are written
//! out from the formulas in the type's documentation:
//! `S(u, v) = C + R (cos v (cos u x + sin u y) + sin v z)`,
//! `S_u = R cos v (-sin u x + cos u y)`, `S_v = R (-sin v radial + cos v z)`,
//! and the normal `(S - C) / R`.

use super::{range, tilted_frame, world_frame};
use numeric::Tolerance;
use rcad_geometry::{Frame, GeometryError, ParameterRange, Point3, Sphere, Surface, Vector3};
use shape_checks::{ROUNDING, assert_near, assert_points_near, check_surface};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};
use std::sync::Arc;

const FULL: ParameterRange = ParameterRange::FULL_TURN;

fn sphere(frame: Frame, radius: f64, u: ParameterRange, v: ParameterRange) -> Sphere {
    Sphere::new(frame, radius, u, v, Tolerance::default()).unwrap()
}

fn whole(frame: Frame, radius: f64) -> Sphere {
    sphere(frame, radius, FULL, range(-FRAC_PI_2, FRAC_PI_2))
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
    // `R * (1 - cos(pi / 32)) = 0.0048 R` in each of two directions.
    for frame in [tilted_frame(), world_frame()] {
        check_surface(&whole(frame, 2.0), 3, 0.04);
        let part = sphere(frame, 2.0, range(-4.0, -1.0), range(-0.5, 1.0));
        check_surface(&part, 3, 0.04);
    }
}

#[test]
fn meets_the_surface_contract_at_any_size() {
    for size in [1e-3, 1e4] {
        for frame in [tilted_frame(), world_frame()] {
            let s = sphere(frame, size, FULL, range(-1.0, 1.0));
            check_surface(&s, 3, 0.04 * size);
        }
    }
}

#[test]
fn meets_the_surface_contract_in_a_northern_band() {
    let s = sphere(tilted_frame(), 3.0, range(0.0, 2.0), range(0.5, 1.4));
    check_surface(&s, 3, 0.04 * 3.0);
}

#[test]
fn is_usable_as_a_shared_trait_object() {
    let s: Arc<dyn Surface> = Arc::new(whole(world_frame(), 2.0));
    assert!(s.as_any().downcast_ref::<Sphere>().is_some());
    assert_eq!(s.u_domain(), FULL);
    assert_eq!(s.v_domain(), range(-FRAC_PI_2, FRAC_PI_2));
}

// Evaluation: |P - C| = R.

#[test]
fn every_point_is_a_radius_from_the_centre() {
    for frame in [tilted_frame(), world_frame()] {
        let s = whole(frame, 2.5);
        for u in grid(s.u_domain()) {
            for v in grid(s.v_domain()) {
                let p = s.evaluate(u, v).unwrap();
                let distance = (p - frame.origin()).length();
                assert!((distance - 2.5).abs() < ROUNDING * 2.5, "({u}, {v})");
            }
        }
    }
}

#[test]
fn known_points_in_the_world_frame() {
    // u is the longitude from x towards y; v the latitude from the xy plane
    // towards z. R = 2.
    let s = whole(world_frame(), 2.0);
    let at = |u: f64, v: f64| s.evaluate(u, v).unwrap();
    assert_points_near(at(0.0, 0.0), Point3::new(2.0, 0.0, 0.0), "u 0");
    assert_points_near(at(FRAC_PI_2, 0.0), Point3::new(0.0, 2.0, 0.0), "u 90");
    assert_points_near(at(PI, 0.0), Point3::new(-2.0, 0.0, 0.0), "u 180");
    assert_points_near(at(0.0, FRAC_PI_2), Point3::new(0.0, 0.0, 2.0), "north");
    assert_points_near(at(1.0, -FRAC_PI_2), Point3::new(0.0, 0.0, -2.0), "south");
    // cos 45 = sin 45 = 1 / sqrt 2: the point is R (1/2, 1/2, 1/sqrt 2).
    assert_points_near(
        at(FRAC_PI_4, FRAC_PI_4),
        Point3::new(1.0, 1.0, 2.0_f64.sqrt()),
        "diagonal",
    );
}

#[test]
fn points_follow_the_frame() {
    let frame = tilted_frame();
    let s = whole(frame, 2.0);
    let p = local(&frame, s.evaluate(FRAC_PI_4, FRAC_PI_4).unwrap());
    assert_near(p, Vector3::new(1.0, 1.0, 2.0_f64.sqrt()), ROUNDING, "local");
    let north = s.evaluate(0.0, FRAC_PI_2).unwrap();
    assert_points_near(north, frame.origin() + frame.z_axis() * 2.0, "north");
}

#[test]
fn the_seam_is_two_parameter_values_of_one_meridian() {
    let s = whole(tilted_frame(), 2.0);
    for v in grid(s.v_domain()) {
        let a = s.evaluate(FULL.start(), v).unwrap();
        let b = s.evaluate(FULL.end(), v).unwrap();
        assert!((a - b).length() < 1e-12, "{v}");
    }
}

#[test]
fn a_parameter_outside_the_domain_fails() {
    let s = sphere(world_frame(), 2.0, range(0.0, 1.0), range(-0.5, 0.5));
    for (u, v) in [
        (1.0_f64.next_up(), 0.0),
        (0.0_f64.next_down(), 0.0),
        (0.5, 0.5_f64.next_up()),
        (0.5, (-0.5_f64).next_down()),
        (f64::NAN, 0.0),
        (0.5, f64::NAN),
    ] {
        assert!(
            matches!(
                s.evaluate(u, v),
                Err(GeometryError::ParameterOutOfDomain { .. })
            ),
            "({u}, {v})"
        );
        assert!(s.normal(u, v).is_err(), "({u}, {v})");
        assert!(s.derivatives(u, v, 1).is_err(), "({u}, {v})");
    }
}

// Derivatives.

#[test]
fn first_derivatives_match_the_formulas() {
    // u = pi/2, v = pi/6: cos v = sqrt(3)/2, sin v = 1/2; radial = y.
    // S_u = R cos v * (-x) ; S_v = R (-sin v * y + cos v * z).
    let s = whole(world_frame(), 2.0);
    let c = 3.0_f64.sqrt() / 2.0;
    let d = s.derivatives(FRAC_PI_2, PI / 6.0, 2).unwrap();
    assert_near(
        d.get(1, 0).unwrap(),
        Vector3::new(-2.0 * c, 0.0, 0.0),
        1e-12,
        "S_u",
    );
    assert_near(
        d.get(0, 1).unwrap(),
        Vector3::new(0.0, -1.0, 2.0 * c),
        1e-12,
        "S_v",
    );
    // S_uu = -R cos v * radial; S_vv = -(S - C); S_uv = -R sin v * (-x).
    assert_near(
        d.get(2, 0).unwrap(),
        Vector3::new(0.0, -2.0 * c * 1.0, 0.0),
        1e-12,
        "S_uu",
    );
    assert_near(
        d.get(0, 2).unwrap(),
        Vector3::new(0.0, -2.0 * c, -1.0),
        1e-12,
        "S_vv",
    );
    assert_near(
        d.get(1, 1).unwrap(),
        Vector3::new(1.0, 0.0, 0.0),
        1e-12,
        "S_uv",
    );
}

#[test]
fn derivatives_agree_with_central_differences() {
    let s = whole(tilted_frame(), 2.0);
    let (u, v, h) = (0.7, 0.4, 1e-5);
    let d = s.derivatives(u, v, 1).unwrap();
    let du = (s.evaluate(u + h, v).unwrap() - s.evaluate(u - h, v).unwrap()) * (0.5 / h);
    let dv = (s.evaluate(u, v + h).unwrap() - s.evaluate(u, v - h).unwrap()) * (0.5 / h);
    assert_near(d.get(1, 0).unwrap(), du, 1e-8, "S_u");
    assert_near(d.get(0, 1).unwrap(), dv, 1e-8, "S_v");
}

#[test]
fn derivatives_stop_at_the_supported_order() {
    let s = whole(world_frame(), 2.0);
    assert!(matches!(
        s.derivatives(0.0, 0.0, rcad_geometry::MAX_DERIVATIVE_ORDER + 1),
        Err(GeometryError::UnsupportedDerivativeOrder { .. })
    ));
}

// The normal.

#[test]
fn the_normal_is_the_unit_vector_from_the_centre() {
    for frame in [tilted_frame(), world_frame()] {
        let s = whole(frame, 3.0);
        for u in grid(s.u_domain()) {
            for v in grid(s.v_domain()) {
                let p = s.evaluate(u, v).unwrap();
                let Ok(n) = s.normal(u, v) else {
                    // Only at a pole.
                    assert!(v.abs() == FRAC_PI_2, "({u}, {v})");
                    continue;
                };
                assert!((n.length() - 1.0).abs() < ROUNDING, "({u}, {v})");
                assert_near(n, (p - frame.origin()) * (1.0 / 3.0), 1e-12, "outward");
            }
        }
    }
}

#[test]
fn the_normal_is_undefined_at_each_pole() {
    let s = whole(tilted_frame(), 2.0);
    for v in [-FRAC_PI_2, FRAC_PI_2] {
        for u in [0.0, 1.0, TAU] {
            assert_eq!(
                s.normal(u, v),
                Err(GeometryError::UndefinedNormal { u, v }),
                "({u}, {v})"
            );
        }
    }
}

#[test]
fn the_normal_just_off_a_pole_is_defined_when_the_ring_is_wider_than_the_tolerance() {
    // R = 2, default tolerance 1e-5: the ring is wider than that once
    // cos v > 5e-6, i.e. a little under 5e-6 rad from the pole.
    let s = whole(world_frame(), 2.0);
    let near = FRAC_PI_2 - 1e-5;
    assert!(2.0 * near.cos() > 1e-5);
    assert!(s.normal(0.0, near).is_ok());
    let nearer = FRAC_PI_2 - 1e-6;
    assert!(2.0 * nearer.cos() <= 1e-5);
    assert!(s.normal(0.0, nearer).is_err());
}

#[test]
fn the_normal_rule_is_le_on_the_ring_radius() {
    // The domain ends at v = 1.2, where the ring is R cos v, computed here the
    // way the rule does. At that tolerance the normal is undefined; one float
    // under it, defined.
    let (radius, v) = (3.0_f64, 1.2_f64);
    let ring = radius * v.cos();
    let domain = range(0.0, v);
    let build = |linear: f64| {
        Sphere::new(
            world_frame(),
            radius,
            FULL,
            domain,
            tolerance_with_linear(linear),
        )
        .unwrap()
    };
    assert!(build(ring.next_down()).normal(0.0, v).is_ok());
    assert_eq!(
        build(ring).normal(0.0, v),
        Err(GeometryError::UndefinedNormal { u: 0.0, v })
    );
    assert_eq!(
        build(ring.next_up()).normal(0.0, v),
        Err(GeometryError::UndefinedNormal { u: 0.0, v })
    );
    // The equator end is far from it.
    assert!(build(ring).normal(0.0, 0.0).is_ok());
}

#[test]
fn the_normal_uses_the_tolerance_the_sphere_was_built_with() {
    let domain = range(0.0, 1.0);
    let loose = Sphere::new(world_frame(), 3.0, FULL, domain, tolerance_with_linear(2.0)).unwrap();
    let tight = Sphere::new(
        world_frame(),
        3.0,
        FULL,
        domain,
        tolerance_with_linear(1e-9),
    )
    .unwrap();
    // R cos 1 = 1.62: under 2, over 1e-9.
    assert!(loose.normal(0.0, 1.0).is_err());
    assert!(tight.normal(0.0, 1.0).is_ok());
    assert_ne!(loose, tight);
}

// Oracles.

#[test]
fn the_area_of_a_band_between_two_latitudes_is_two_pi_r_squared_times_the_height() {
    // |S_u x S_v| = R^2 cos v, summed with the midpoint rule in each
    // direction. The exact area is (u1 - u0) R^2 (sin v1 - sin v0).
    let (radius, v0, v1) = (2.0_f64, -0.3, 0.9);
    for frame in [tilted_frame(), world_frame()] {
        let s = sphere(frame, radius, range(0.5, 2.5), range(v0, v1));
        let n = 200;
        let (du, dv) = (2.0 / f64::from(n), (v1 - v0) / f64::from(n));
        let mut area = 0.0;
        for i in 0..n {
            let u = 0.5 + (f64::from(i) + 0.5) * du;
            for j in 0..n {
                let v = v0 + (f64::from(j) + 0.5) * dv;
                let d = s.derivatives(u, v, 1).unwrap();
                let cross = d.get(1, 0).unwrap().cross(d.get(0, 1).unwrap());
                area += cross.length() * du * dv;
            }
        }
        let exact = 2.0 * radius * radius * (v1.sin() - v0.sin());
        assert!((area - exact).abs() < 1e-5 * exact, "{area} vs {exact}");
    }
}

// The bounding box.

#[test]
fn the_box_of_a_whole_sphere_is_the_cube_about_its_centre() {
    let b = whole(world_frame(), 2.0).bounding_box().unwrap();
    assert_points_near(b.min(), Point3::new(-2.0, -2.0, -2.0), "min");
    assert_points_near(b.max(), Point3::new(2.0, 2.0, 2.0), "max");
}

#[test]
fn the_box_of_a_whole_sphere_ignores_the_frame_orientation() {
    let frame = tilted_frame();
    let b = whole(frame, 2.0).bounding_box().unwrap();
    let c = frame.origin();
    assert_points_near(b.min(), Point3::new(c.x - 2.0, c.y - 2.0, c.z - 2.0), "min");
    assert_points_near(b.max(), Point3::new(c.x + 2.0, c.y + 2.0, c.z + 2.0), "max");
}

#[test]
fn the_box_of_a_hemisphere_stops_at_the_equator() {
    let b = sphere(world_frame(), 2.0, FULL, range(0.0, FRAC_PI_2))
        .bounding_box()
        .unwrap();
    assert_points_near(b.min(), Point3::new(-2.0, -2.0, 0.0), "min");
    assert_points_near(b.max(), Point3::new(2.0, 2.0, 2.0), "max");
}

#[test]
fn the_box_of_an_octant_is_the_positive_corner_cube() {
    let b = sphere(
        world_frame(),
        2.0,
        range(0.0, FRAC_PI_2),
        range(0.0, FRAC_PI_2),
    )
    .bounding_box()
    .unwrap();
    assert_points_near(b.min(), Point3::new(0.0, 0.0, 0.0), "min");
    assert_points_near(b.max(), Point3::new(2.0, 2.0, 2.0), "max");
}

#[test]
fn the_box_of_a_patch_inside_one_octant_is_set_by_its_corners() {
    // u in [0.2, 0.5], v in [0.1, 0.4]: x = R cos v cos u is largest at the
    // low ends, and smallest at v = 0.4, u = 0.5; likewise y and z.
    let s = sphere(world_frame(), 2.0, range(0.2, 0.5), range(0.1, 0.4));
    let b = s.bounding_box().unwrap();
    let r = 2.0_f64;
    assert!((b.max().x - r * 0.1_f64.cos() * 0.2_f64.cos()).abs() < 1e-12);
    assert!((b.min().x - r * 0.4_f64.cos() * 0.5_f64.cos()).abs() < 1e-12);
    assert!((b.max().y - r * 0.1_f64.cos() * 0.5_f64.sin()).abs() < 1e-12);
    assert!((b.min().y - r * 0.4_f64.cos() * 0.2_f64.sin()).abs() < 1e-12);
    assert!((b.max().z - r * 0.4_f64.sin()).abs() < 1e-12);
    assert!((b.min().z - r * 0.1_f64.sin()).abs() < 1e-12);
}

#[test]
fn the_box_contains_every_sampled_point_of_a_tilted_patch() {
    let s = sphere(tilted_frame(), 2.0, range(-1.0, 4.0), range(-0.7, 1.1));
    let b = s.bounding_box().unwrap();
    for u in grid(s.u_domain()) {
        for v in grid(s.v_domain()) {
            assert!(b.contains(s.evaluate(u, v).unwrap()), "({u}, {v})");
        }
    }
}
