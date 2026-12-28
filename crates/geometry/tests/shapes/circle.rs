use super::{
    assert_turn_limit, custom_tolerance_cases, invalid_radii, range, tilted_frame, world_frame,
};
use numeric::Tolerance;
use rcad_geometry::{
    BoundingBox, Circle, Curve, Frame, GeometryError, ParameterRange, Point3, Vector3,
};
use shape_checks::{ROUNDING, assert_near, assert_points_near, check_curve};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, SQRT_2, TAU};

const FULL: ParameterRange = ParameterRange::FULL_TURN;

fn circle(frame: Frame, radius: f64, domain: ParameterRange) -> Circle {
    Circle::new(frame, radius, domain, Tolerance::default()).unwrap()
}

fn assert_box(c: &Circle, min: Point3, max: Point3) {
    let b = c.bounding_box().unwrap();
    assert_points_near(b.min(), min, "min");
    assert_points_near(b.max(), max, "max");
}

#[test]
fn meets_the_curve_contract() {
    for frame in [tilted_frame(), world_frame()] {
        // Order 5 goes once round the cycle of four derivatives.
        check_curve(&circle(frame, 2.0, FULL), 5, 0.02);
        check_curve(&circle(frame, 2.0, range(-4.0, -1.0)), 5, 0.02);
    }
}

/// The step and limit follow the shape, so a circle of a micrometre-scale
/// part and one of a ship are held to the same relative accuracy.
#[test]
fn meets_the_curve_contract_at_any_size() {
    for radius in [1e-3, 1e4] {
        for frame in [tilted_frame(), world_frame()] {
            // The tilted frame sits 30 mm from the origin, far larger than
            // the small circle: its rounding is that of the position.
            check_curve(&circle(frame, radius, FULL), 5, 0.01 * radius);
            check_curve(&circle(frame, radius, range(-4.0, -1.0)), 5, 0.01 * radius);
        }
    }
}

#[test]
fn parameter_is_the_angle_from_x_towards_y() {
    let c = circle(world_frame(), 2.0, FULL);
    assert_eq!(c.evaluate(0.0), Ok(Point3::new(2.0, 0.0, 0.0)));
    for (u, x, y) in [(FRAC_PI_2, 0.0, 2.0), (PI, -2.0, 0.0)] {
        assert_points_near(c.evaluate(u).unwrap(), Point3::new(x, y, 0.0), "quarter");
    }
    let d = c.derivatives(0.0, 2).unwrap();
    assert_eq!(d.get(1), Some(Vector3::new(0.0, 2.0, 0.0)));
    assert_eq!(d.get(2), Some(Vector3::new(-2.0, 0.0, 0.0)));
}

// Curvature is what order 2 exists for: |C' x C''| / |C'|^3 = 1 / r.
#[test]
fn curvature_is_the_reciprocal_of_the_radius() {
    for radius in [1e-3, 2.0, 1e6] {
        let d = circle(tilted_frame(), radius, FULL)
            .derivatives(1.0, 2)
            .unwrap();
        let (first, second) = (d.get(1).unwrap(), d.get(2).unwrap());
        let curvature = first.cross(second).length() / first.length().powi(3);
        assert!((curvature * radius - 1.0).abs() < ROUNDING, "{radius}");
    }
}

// Closed up to rounding, not bit for bit: sin(TAU) is not exactly zero.
#[test]
fn full_circle_closes_at_the_largest_supported_size() {
    let t = Tolerance::default();
    let c = circle(tilted_frame(), 5e5, FULL);
    let gap = c.evaluate(0.0).unwrap() - c.evaluate(TAU).unwrap();
    assert!(t.is_zero(gap.length() * 100.0), "outside the guard band");
    let (a, b) = (c.derivatives(0.0, 2), c.derivatives(TAU, 2));
    let (a, b) = (a.unwrap(), b.unwrap());
    for k in 1..=2 {
        assert_near(a.get(k).unwrap(), b.get(k).unwrap(), 1e-9, "derivative");
    }
}

#[test]
fn box_of_an_arc_includes_only_the_extremes_it_reaches() {
    let r = SQRT_2;
    let p = |x, y| Point3::new(x, y, 0.0);
    // Whole turns away, the same arc must have the same box.
    for turn in [-2.0 * TAU, 0.0, TAU] {
        let arc = |a: f64, b: f64| circle(world_frame(), 2.0, range(turn + a, turn + b));
        let q = FRAC_PI_4;
        assert_box(&arc(q, 3.0 * q), p(-r, r), p(r, 2.0)); // +y
        assert_box(&arc(3.0 * q, 5.0 * q), p(-2.0, -r), p(-r, r)); // -x
        assert_box(&arc(5.0 * q, 7.0 * q), p(-r, -2.0), p(r, -r)); // -y
        assert_box(&arc(7.0 * q, 9.0 * q), p(r, -r), p(2.0, r)); // +x
        assert_box(&arc(0.0, FRAC_PI_2), p(0.0, 0.0), p(2.0, 2.0)); // ends on two
        let (a, b) = (0.25_f64, 0.5_f64);
        assert_box(
            &arc(a, b),
            p(2.0 * b.cos(), 2.0 * a.sin()),
            p(2.0 * a.cos(), 2.0 * b.sin()),
        ); // none
    }
}

// A full circle reaches r * sqrt(1 - n^2) along an axis, where n is the
// component of its normal along it.
#[test]
fn box_of_a_tilted_full_circle_is_exact() {
    let f = tilted_frame();
    for start in [0.0, 1.0, -5.0] {
        let c = circle(f, 3.0, range(start, start + TAU));
        let reach = |n: f64| 3.0 * (1.0 - n * n).sqrt();
        let n = f.z_axis();
        let half = Vector3::new(reach(n.x), reach(n.y), reach(n.z));
        assert_box(&c, f.origin() - half, f.origin() + half);
    }
}

#[test]
fn box_of_tilted_arcs_matches_dense_samples() {
    const N: u32 = 4096;
    // Farthest a sampled extremum can be from the true one: r * step^2 / 8.
    const MISS: f64 = 1e-6;
    for i in 0..12 {
        let start = f64::from(i) - 6.0;
        for span in [0.1, 1.5, 3.0, 5.0] {
            let c = circle(tilted_frame(), 2.0, range(start, start + span));
            let at = |k: u32| c.evaluate(start + span * f64::from(k) / f64::from(N));
            let sampled = (0..N)
                .map(|k| at(k).unwrap())
                .map(|p| BoundingBox::from_corners(p, p).unwrap())
                .reduce(BoundingBox::union)
                .unwrap();
            let sampled = sampled.union({
                let end = c.evaluate(c.domain().end()).unwrap();
                BoundingBox::from_corners(end, end).unwrap()
            });
            let b = c.bounding_box().unwrap();
            assert!((b.min() - sampled.min()).length() < MISS, "{start} {span}");
            assert!((b.max() - sampled.max()).length() < MISS, "{start} {span}");
        }
    }
}

#[test]
fn overflowing_box_is_an_error() {
    let w = world_frame();
    let far = Point3::new(f64::MAX, 0.0, 0.0);
    let f = Frame::new(far, w.z_axis(), w.x_axis(), Tolerance::default()).unwrap();
    assert_eq!(
        circle(f, f64::MAX, FULL).bounding_box(),
        Err(GeometryError::Overflow)
    );
}

#[test]
fn covers_at_most_one_turn() {
    assert_turn_limit(|domain| {
        Circle::new(world_frame(), 1.0, domain, Tolerance::default()).map(|_| ())
    });
}

#[test]
fn rejects_radii_and_arcs_within_tolerance_of_zero() {
    let t = Tolerance::default();
    let with = |radius, domain| Circle::new(world_frame(), radius, domain, t);
    let short = t.linear().next_down();
    for extent in [0.0, short] {
        let error = GeometryError::ExtentBelowTolerance { extent };
        assert_eq!(with(extent, FULL), Err(error));
    }
    assert!(with(t.linear(), FULL).is_ok());
    assert!(with(t.linear().next_up(), FULL).is_ok());

    // It is the arc's length that counts, not its angle: 2 mm * angle.
    let angle = t.linear() / 2.0;
    assert_eq!(
        with(2.0, range(0.0, angle.next_down())),
        Err(GeometryError::ExtentBelowTolerance { extent: short })
    );
    assert!(with(2.0, range(0.0, angle)).is_ok());
    assert!(with(2.0, range(0.0, angle.next_up())).is_ok());
}

#[test]
fn uses_the_callers_linear_tolerance() {
    for (extent, t, ok) in custom_tolerance_cases() {
        assert_eq!(Circle::new(world_frame(), extent, FULL, t).is_ok(), ok);
        let arc = range(0.0, extent);
        assert_eq!(Circle::new(world_frame(), 1.0, arc, t).is_ok(), ok);
    }
}

#[test]
fn rejects_negative_and_non_finite_radii() {
    for radius in invalid_radii() {
        match Circle::new(world_frame(), radius, FULL, Tolerance::default()) {
            // Bits, so that NaN equals itself.
            Err(GeometryError::InvalidRadius { radius: r }) if r.to_bits() == radius.to_bits() => {}
            other => panic!("{radius} gave {other:?}"),
        }
    }
}
