use super::{
    assert_turn_limit, custom_tolerance_cases, invalid_radii, range, tilted_frame, world_frame,
};
use numeric::Tolerance;
use rcad_geometry::{
    Circle, Curve, Cylinder, Frame, GeometryError, ParameterRange, Point3, Surface, Vector3,
};
use shape_checks::{assert_near, assert_points_near, check_surface};
use std::f64::consts::{FRAC_PI_4, SQRT_2, TAU};

const FULL: ParameterRange = ParameterRange::FULL_TURN;

fn cylinder(frame: Frame, radius: f64, u: ParameterRange, v: ParameterRange) -> Cylinder {
    Cylinder::new(frame, radius, u, v, Tolerance::default()).unwrap()
}

#[test]
fn meets_the_surface_contract() {
    for frame in [tilted_frame(), world_frame()] {
        check_surface(&cylinder(frame, 2.0, FULL, range(-4.0, 9.0)), 3, 0.02);
        let part = cylinder(frame, 2.0, range(-4.0, -1.0), range(1.0, 3.0));
        check_surface(&part, 3, 0.02);
    }
}

#[test]
fn meets_the_surface_contract_at_any_size() {
    for size in [1e-3, 1e4] {
        for frame in [tilted_frame(), world_frame()] {
            let c = cylinder(frame, size, FULL, range(-2.0 * size, 3.0 * size));
            check_surface(&c, 3, 0.01 * size);
        }
    }
}

#[test]
fn parameters_are_angle_and_height_and_the_normal_points_away_from_the_axis() {
    let c = cylinder(world_frame(), 2.0, FULL, range(-1.0, 5.0));
    assert_eq!(c.evaluate(0.0, 5.0), Ok(Point3::new(2.0, 0.0, 5.0)));
    assert_eq!(c.normal(0.0, 5.0), Ok(Vector3::new(1.0, 0.0, 0.0)));
    let d = c.derivatives(0.0, 5.0, 2).unwrap();
    assert_eq!(d.get(1, 0), Some(Vector3::new(0.0, 2.0, 0.0)));
    assert_eq!(d.get(0, 1), Some(Vector3::new(0.0, 0.0, 1.0)));
    assert_eq!(d.get(2, 0), Some(Vector3::new(-2.0, 0.0, 0.0)));
    assert_eq!(d.get(1, 1), Some(Vector3::ZERO));
    assert_eq!(d.get(0, 2), Some(Vector3::ZERO));
}

// The two sides of the seam are distinct in parameter space and the same
// line in model space, up to rounding.
#[test]
fn sides_of_the_seam_coincide_at_the_largest_supported_size() {
    let t = Tolerance::default();
    for start in [0.0, 1.0] {
        let c = cylinder(
            tilted_frame(),
            5e5,
            range(start, start + TAU),
            range(0.0, 1e6),
        );
        let end = c.u_domain().end();
        for v in [0.0, 5e5, 1e6] {
            let gap = c.evaluate(start, v).unwrap() - c.evaluate(end, v).unwrap();
            assert!(t.is_zero(gap.length() * 100.0), "outside the guard band");
            let (a, b) = (c.normal(start, v).unwrap(), c.normal(end, v).unwrap());
            assert_near(a, b, 1e-15, "normal");
        }
    }
}

// The rims are the circular edges that will bound a cylindrical face.
#[test]
fn rims_are_circles() {
    let f = tilted_frame();
    let t = Tolerance::default();
    let c = cylinder(f, 2.0, FULL, range(0.0, 3.0));
    for v in [0.0, 3.0] {
        let rim_frame = Frame::new(f.origin() + f.z_axis() * v, f.z_axis(), f.x_axis(), t);
        let rim = Circle::new(rim_frame.unwrap(), 2.0, FULL, t).unwrap();
        for u in [0.0, 1.0, 4.0, TAU] {
            let expected = rim.evaluate(u).unwrap();
            let gap = c.evaluate(u, v).unwrap() - expected;
            assert!(gap.length() < 1e-13, "({u}, {v}): {gap:?}");
        }
    }
}

#[test]
fn box_is_exact() {
    let assert_box = |c: &Cylinder, min, max| {
        let b = c.bounding_box().unwrap();
        assert_points_near(b.min(), min, "min");
        assert_points_near(b.max(), max, "max");
    };
    let p = Point3::new;
    let v = range(-1.0, 5.0);
    let full = cylinder(world_frame(), 2.0, FULL, v);
    assert_box(&full, p(-2.0, -2.0, -1.0), p(2.0, 2.0, 5.0));
    let part = cylinder(world_frame(), 2.0, range(FRAC_PI_4, 3.0 * FRAC_PI_4), v);
    assert_box(&part, p(-SQRT_2, SQRT_2, -1.0), p(SQRT_2, 2.0, 5.0));

    // Tilted: the box of both rims, each reaching r * sqrt(1 - n^2).
    let f = tilted_frame();
    let n = f.z_axis();
    let reach = |n: f64| 2.0 * (1.0 - n * n).sqrt();
    let half = Vector3::new(reach(n.x), reach(n.y), reach(n.z));
    // Every component of n is positive, so the low rim holds the minimum.
    let (low, high) = (f.origin() + n * -1.0, f.origin() + n * 5.0);
    assert_box(&cylinder(f, 2.0, FULL, v), low - half, high + half);
}

#[test]
fn covers_at_most_one_turn() {
    assert_turn_limit(|u| {
        let v = range(0.0, 1.0);
        Cylinder::new(world_frame(), 1.0, u, v, Tolerance::default()).map(|_| ())
    });
}

#[test]
fn rejects_extents_within_tolerance_of_zero() {
    let t = Tolerance::default();
    let v = range(0.0, 1.0);
    let with = |radius, u, v| Cylinder::new(world_frame(), radius, u, v, t);
    let short = t.linear().next_down();
    let error = Err(GeometryError::ExtentBelowTolerance { extent: short });
    assert_eq!(with(short, FULL, v), error);
    assert_eq!(with(1.0, range(0.0, short), v), error);
    assert_eq!(with(1.0, FULL, range(0.0, short)), error);
    for enough in [t.linear(), t.linear().next_up()] {
        assert!(with(enough, FULL, v).is_ok());
        assert!(with(1.0, range(0.0, enough), v).is_ok());
        assert!(with(1.0, FULL, range(0.0, enough)).is_ok());
    }
}

#[test]
fn uses_the_callers_linear_tolerance() {
    let v = range(0.0, 1.0);
    for (extent, t, ok) in custom_tolerance_cases() {
        let with = |radius, u, v| Cylinder::new(world_frame(), radius, u, v, t).is_ok();
        assert_eq!(with(extent, FULL, v), ok);
        assert_eq!(with(1.0, range(0.0, extent), v), ok);
        assert_eq!(with(1.0, FULL, range(0.0, extent)), ok);
    }
}

#[test]
fn rejects_negative_and_non_finite_radii() {
    for radius in invalid_radii() {
        let c = Cylinder::new(
            world_frame(),
            radius,
            FULL,
            range(0.0, 1.0),
            Tolerance::default(),
        );
        assert!(
            matches!(c, Err(GeometryError::InvalidRadius { .. })),
            "{radius} gave {c:?}"
        );
    }
}
