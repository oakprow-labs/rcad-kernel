//! A circle along its own axis gives a cylinder, a circle pushed at an angle
//! a spline surface. Oracles: the cylinder's own formula; for the tilted case
//! the point set (sliding a surface point back along the direction lands on
//! the circle) and the circle's point at the angle `AngleMap` gives.

use crate::common;

use common::*;
use geometry::{Circle, Curve, GeometryError, ParameterRange, Surface};
use nurbs::{AngleMap, MAX_KNOT, NurbsCurve, NurbsError};
use rcad_construct::{ConstructError, extrude_circle, extrude_spline};
use shape_checks::check_surface;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_3, FRAC_PI_4, PI};

fn placed() -> Circle {
    circle(
        frame(p(1.0, 2.0, 3.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        2.0,
        range(0.0, FRAC_PI_2),
    )
}

fn unit_circle(domain: ParameterRange) -> Circle {
    circle(
        frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        1.0,
        domain,
    )
}

// Cylinders

#[test]
fn along_the_axis_gives_the_circles_own_frame_radius_and_domain() {
    let circle = placed();
    let extrusion = extrude_circle(&circle, v(0.0, 0.0, 5.0), 4.0, tolerance()).unwrap();
    let cylinder = cylinder(&extrusion);
    assert_eq!(cylinder.frame(), circle.frame());
    assert_eq!(cylinder.radius(), 2.0);
    assert_eq!(cylinder.u_domain(), circle.domain());
    assert_eq!(
        (cylinder.v_domain().start(), cylinder.v_domain().end()),
        (0.0, 4.0)
    );
    assert_eq!((extrusion.map.shear, extrusion.map.scale), (0.0, 1.0));
    assert_eq!(extrusion.deviation, 0.0);
    // In closed form: (1 + 2 cos(pi/3), 2 + 2 sin(pi/3), 3 + 2).
    assert_point(
        cylinder.evaluate(FRAC_PI_3, 2.0).unwrap(),
        [2.0, 3.732_050_807_568_877, 5.0],
        8.0 * EPS,
        "point",
    );
}

#[test]
fn against_the_axis_takes_negative_v_and_keeps_the_frame() {
    let circle = placed();
    let extrusion = extrude_circle(&circle, v(0.0, 0.0, -1.0), 4.0, tolerance()).unwrap();
    let cylinder = cylinder(&extrusion);
    assert_eq!(cylinder.frame(), circle.frame());
    assert_eq!(
        (cylinder.v_domain().start(), cylinder.v_domain().end()),
        (-4.0, 0.0)
    );
    assert_eq!((extrusion.map.shear, extrusion.map.scale), (0.0, -1.0));
    let (u, w) = extrusion.map.apply(FRAC_PI_3, 4.0);
    assert_eq!((u, w), (FRAC_PI_3, -4.0));
    assert_point(
        cylinder.evaluate(u, w).unwrap(),
        [2.0, 3.732_050_807_568_877, -1.0],
        8.0 * EPS,
        "point",
    );
    // Before the push the end of it is the profile pushed along -z.
    let expected = pushed(&circle, FRAC_PI_3, v(0.0, 0.0, -1.0), 4.0);
    assert_point(
        cylinder.evaluate(u, w).unwrap(),
        [expected.x, expected.y, expected.z],
        8.0 * EPS,
        "pushed",
    );
}

#[test]
fn a_full_turn_keeps_the_full_turn_and_its_ends() {
    let circle = unit_circle(ParameterRange::FULL_TURN);
    let extrusion = extrude_circle(&circle, v(0.0, 0.0, 1.0), 2.0, tolerance()).unwrap();
    assert_eq!(cylinder(&extrusion).u_domain(), ParameterRange::FULL_TURN);
}

#[test]
fn a_tilted_frame_gives_the_cylinder_about_its_axis() {
    let z = v(1.0, 1.0, 1.0);
    let circle = circle(
        frame(p(0.5, -1.0, 2.0), z, v(1.0, 0.0, 0.0)),
        3.0,
        range(-1.0, 2.0),
    );
    let axis = circle.frame().z_axis();
    let extrusion = extrude_circle(&circle, z, 5.0, tolerance()).unwrap();
    let cylinder = cylinder(&extrusion);
    for t in spaced(-1.0, 2.0, 5) {
        for s in spaced(0.0, 5.0, 3) {
            let (u, w) = extrusion.map.apply(t, s);
            let expected = pushed(&circle, t, axis, s);
            assert_point(
                cylinder.evaluate(u, w).unwrap(),
                [expected.x, expected.y, expected.z],
                64.0 * EPS,
                "pushed",
            );
        }
    }
    check_surface(extrusion.surface.as_surface(), 3, 3.0);
}

#[test]
fn a_direction_slightly_off_the_axis_is_the_cylinder_with_the_error_reported() {
    // Under the angular tolerance: the axis is taken. The lateral error is at
    // most length * sin(angle), and the extrusion says so.
    let circle = unit_circle(range(0.0, FRAC_PI_2));
    let angular = tolerance().angular();
    let under = next_down(angular);
    let extrusion = extrude_circle(&circle, v(under, 0.0, 1.0), 100.0, tolerance()).unwrap();
    cylinder(&extrusion);
    assert!(extrusion.deviation > 0.0);
    assert_near(extrusion.deviation, 100.0 * under, 1e-24, "deviation");
    assert!(extrusion.deviation <= 100.0 * angular);
    // A direction exactly along the axis has none.
    assert_eq!(
        extrude_circle(&circle, v(0.0, 0.0, 1.0), 100.0, tolerance())
            .unwrap()
            .deviation,
        0.0
    );
}

// Boundaries

#[test]
fn the_angle_to_the_axis_is_decided_with_less_than() {
    let circle = unit_circle(range(0.0, FRAC_PI_2));
    let angular = tolerance().angular();
    // (x, 0, 1) normalizes to itself, and atan2(x, 1) = x.
    let under = extrude_circle(&circle, v(next_down(angular), 0.0, 1.0), 2.0, tolerance());
    cylinder(&under.unwrap());
    let at = extrude_circle(&circle, v(angular, 0.0, 1.0), 2.0, tolerance());
    spline(&at.unwrap());
    let over = extrude_circle(&circle, v(next_up(angular), 0.0, 1.0), 2.0, tolerance());
    spline(&over.unwrap());
    // Against the axis, to the margin of the spacing of pi.
    cylinder(&extrude_circle(&circle, v(0.5e-11, 0.0, -1.0), 2.0, tolerance()).unwrap());
    spline(&extrude_circle(&circle, v(2e-11, 0.0, -1.0), 2.0, tolerance()).unwrap());
}

#[test]
fn a_direction_in_the_circles_plane_is_refused_with_less_than() {
    let circle = unit_circle(range(0.0, FRAC_PI_2));
    let angular = tolerance().angular();
    for in_plane in [
        v(1.0, 0.0, 0.0),
        v(0.0, -1.0, 0.0),
        v(1.0, 1.0, 0.0),
        v(-0.3, 0.2, 0.0),
    ] {
        assert_eq!(
            extrude_circle(&circle, in_plane, 2.0, tolerance()),
            Err(ConstructError::DirectionInProfilePlane),
            "{in_plane:?}"
        );
    }
    // Height h over the plane, unit run along it: the angle is atan2(h, 1) = h.
    // The circle is so large that its sheet is thick enough at that angle.
    let large = geometry::Circle::new(*circle.frame(), 1e7, circle.domain(), tolerance()).unwrap();
    for h in [next_down(angular), -next_down(angular)] {
        assert_eq!(
            extrude_circle(&large, v(1.0, 0.0, h), 2.0, tolerance()),
            Err(ConstructError::DirectionInProfilePlane)
        );
    }
    spline(&extrude_circle(&large, v(1.0, 0.0, angular), 2.0, tolerance()).unwrap());
    spline(&extrude_circle(&large, v(1.0, 0.0, next_up(angular)), 2.0, tolerance()).unwrap());
}

#[test]
fn a_circle_seen_as_a_line_is_refused_as_its_spline_is() {
    // Seen along (1, 0, h) the quarter arc's corner is h from the line through
    // its ends, up to h^3. The linear tolerance is 1e-5.
    let circle = unit_circle(range(0.0, FRAC_PI_2));
    let curve = NurbsCurve::from_circle(&circle).unwrap();
    for (h, refused) in [(0.999e-5, true), (1.001e-5, false)] {
        let direction = v(1.0, 0.0, h);
        let from_circle = extrude_circle(&circle, direction, 2.0, tolerance());
        assert_eq!(
            from_circle,
            extrude_spline(&curve, direction, 2.0, tolerance())
        );
        if refused {
            assert_eq!(
                from_circle,
                Err(ConstructError::DirectionInProfilePlane),
                "{h}"
            );
        } else {
            spline(&from_circle.unwrap());
        }
    }
}

#[test]
fn the_length_is_decided_with_less_than_as_for_a_plane() {
    let circle = unit_circle(range(0.0, FRAC_PI_2));
    let tol = tolerance().linear();
    let up = v(0.0, 0.0, 1.0);
    let at = extrude_circle(&circle, up, tol, tolerance()).unwrap();
    assert_eq!(cylinder(&at).v_domain().end(), tol);
    assert_eq!(
        extrude_circle(&circle, up, next_down(tol), tolerance()),
        Err(ConstructError::Geometry(
            GeometryError::ExtentBelowTolerance {
                extent: next_down(tol)
            }
        ))
    );
    assert!(extrude_circle(&circle, up, next_up(tol), tolerance()).is_ok());
    // And for the spline.
    let tilt = v(0.0, 3.0, 4.0);
    assert!(extrude_circle(&circle, tilt, tol, tolerance()).is_ok());
    assert!(extrude_circle(&circle, tilt, next_down(tol), tolerance()).is_err());
}

#[test]
fn a_cylinder_may_be_longer_than_the_largest_knot_but_a_spline_may_not() {
    let circle = unit_circle(range(0.0, FRAC_PI_2));
    let cylinder_long = extrude_circle(&circle, v(0.0, 0.0, 1.0), 2.0e6, tolerance()).unwrap();
    assert_eq!(cylinder(&cylinder_long).v_domain().end(), 2.0e6);
    let tilt = v(0.0, 3.0, 4.0);
    assert!(extrude_circle(&circle, tilt, MAX_KNOT, tolerance()).is_ok());
    match extrude_circle(&circle, tilt, next_up(MAX_KNOT), tolerance()) {
        Err(ConstructError::Nurbs(NurbsError::KnotOutOfRange { value, .. })) => {
            assert_eq!(value, next_up(MAX_KNOT));
        }
        other => panic!("{other:?}"),
    }
}

// Splines

#[test]
fn a_tilted_push_gives_the_circles_spline_with_a_second_row_pushed_along() {
    let circle = unit_circle(range(0.0, FRAC_PI_2));
    let e = v(0.0, 0.6, 0.8);
    let extrusion = extrude_circle(&circle, v(0.0, 3.0, 4.0), 10.0, tolerance()).unwrap();
    let surface = spline(&extrusion);
    let curve = NurbsCurve::from_circle(&circle).unwrap();
    assert_eq!((surface.u_degree(), surface.v_degree()), (2, 1));
    assert_eq!(surface.u_knots(), curve.knots());
    assert_eq!(surface.v_knots().as_slice(), &[0.0, 0.0, 10.0, 10.0]);
    assert_eq!(surface.u_domain(), circle.domain());
    assert_eq!(
        (surface.v_domain().start(), surface.v_domain().end()),
        (0.0, 10.0)
    );
    assert_eq!((extrusion.map.shear, extrusion.map.scale), (0.0, 1.0));
    assert_eq!(extrusion.deviation, 0.0);
    let points = surface.control_points();
    assert_eq!(points.len(), 2 * curve.control_points().len());
    for (i, (&q, &w)) in curve
        .control_points()
        .iter()
        .zip(curve.weights())
        .enumerate()
    {
        assert_eq!(points[2 * i], q, "row {i}");
        assert_point(
            points[2 * i + 1],
            [q.x + 10.0 * e.x, q.y + 10.0 * e.y, q.z + 10.0 * e.z],
            64.0 * EPS,
            "second row",
        );
        assert_eq!(surface.weights()[2 * i], w);
        assert_eq!(surface.weights()[2 * i + 1], w);
    }
}

#[test]
fn every_point_is_on_the_elliptic_cylinder() {
    // Unit circle, e = (0, .6, .8): x^2 + (y - .75 z)^2 = 1, in closed
    // form. Compared as a point set, not at equal parameters.
    let circle = unit_circle(ParameterRange::FULL_TURN);
    let extrusion = extrude_circle(&circle, v(0.0, 3.0, 4.0), 10.0, tolerance()).unwrap();
    let surface = spline(&extrusion);
    for u in spaced(0.0, 2.0 * PI, 40) {
        for w in spaced(0.0, 10.0, 5) {
            let q = surface.point_at(u, w).unwrap();
            let residual = q.x * q.x + (q.y - 0.75 * q.z).powi(2) - 1.0;
            assert!(
                residual.abs() <= 16.0 * EPS * 10.0,
                "({u}, {w}): {residual:e}"
            );
        }
    }
}

#[test]
fn the_point_at_t_is_the_circles_point_at_the_mapped_angle_plus_v_e() {
    let e = v(0.0, 0.6, 0.8);
    for domain in [
        range(0.0, FRAC_PI_2),
        range(0.3, 2.0),
        range(-1.0, 4.0),
        ParameterRange::FULL_TURN,
    ] {
        let circle = unit_circle(domain);
        let angles = AngleMap::from_circle(&circle);
        let extrusion = extrude_circle(&circle, v(0.0, 3.0, 4.0), 7.0, tolerance()).unwrap();
        let surface = spline(&extrusion);
        for t in spaced(domain.start(), domain.end(), 12) {
            let angle = angles.angle_at(t).unwrap();
            for s in spaced(0.0, 7.0, 3) {
                let (u, w) = extrusion.map.apply(t, s);
                let expected = pushed(&circle, angle, e, s);
                assert_point(
                    surface.point_at(u, w).unwrap(),
                    [expected.x, expected.y, expected.z],
                    64.0 * EPS * 8.0,
                    &format!("t = {t}, s = {s}"),
                );
            }
        }
    }
}

#[test]
fn a_tilted_push_of_a_placed_circle_passes_the_point_set_oracle() {
    // Axis (1, 1, 1) / sqrt 3, pushed along x: e . z = 1 / sqrt 3.
    let circle = circle(
        frame(p(0.5, -1.0, 2.0), v(1.0, 1.0, 1.0), v(1.0, 0.0, 0.0)),
        3.0,
        range(-1.0, 4.5),
    );
    let extrusion = extrude_circle(&circle, v(1.0, 0.0, 0.0), 6.0, tolerance()).unwrap();
    let surface = spline(&extrusion);
    for u in spaced(-1.0, 4.5, 30) {
        for w in spaced(0.0, 6.0, 4) {
            let q = surface.point_at(u, w).unwrap();
            let off = off_extruded_circle(q, &circle, v(1.0, 0.0, 0.0));
            assert!(off <= 64.0 * EPS * 10.0, "({u}, {w}): {off:e}");
        }
    }
    // The direction is a ruling: the normal is across it everywhere.
    for u in spaced(-1.0, 4.5, 10) {
        for w in spaced(0.0, 6.0, 3) {
            let n = surface.normal(u, w).unwrap();
            assert_near(n.length(), 1.0, 4.0 * EPS, "unit normal");
            assert_near(
                n.dot(v(1.0, 0.0, 0.0)),
                0.0,
                64.0 * EPS,
                "across the ruling",
            );
        }
    }
}

#[test]
fn the_circles_ends_are_the_surfaces_bottom_edge() {
    // At v = 0 the surface is the circle's spline, point for point.
    let circle = unit_circle(range(0.3, 2.0));
    let curve = NurbsCurve::from_circle(&circle).unwrap();
    let extrusion = extrude_circle(&circle, v(0.0, 3.0, 4.0), 7.0, tolerance()).unwrap();
    let surface = spline(&extrusion);
    for u in spaced(0.3, 2.0, 16) {
        assert_point(
            surface.point_at(u, 0.0).unwrap(),
            {
                let c = curve.point_at(u).unwrap();
                [c.x, c.y, c.z]
            },
            4.0 * EPS,
            "bottom edge",
        );
    }
}

#[test]
fn the_same_input_gives_the_same_bits() {
    let circle = unit_circle(range(0.3, 2.0));
    let a = extrude_circle(&circle, v(0.0, 3.0, 4.0), 7.0, tolerance()).unwrap();
    let b = extrude_circle(&circle, v(0.0, 30.0, 40.0), 7.0, tolerance()).unwrap();
    assert_eq!(a, b);
}

#[test]
fn a_circle_too_large_for_its_corners_is_the_splines_overflow() {
    // The corner of this quarter arc is at R / cos(pi/4), 1.98e308; the
    // cylinder has no corners and does not mind.
    let circle = circle(
        frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        1.4e308,
        range(-FRAC_PI_4, FRAC_PI_4),
    );
    assert!(extrude_circle(&circle, v(0.0, 0.0, 1.0), 1.0, tolerance()).is_ok());
    assert_eq!(
        extrude_circle(&circle, v(0.0, 3.0, 4.0), 1.0, tolerance()),
        Err(ConstructError::Nurbs(NurbsError::Overflow))
    );
}

#[test]
fn the_elliptic_cylinder_passes_the_shape_checks() {
    // Order 2: at order 3 the exact partials are 0 and the checker's finite
    // differences see only rounding.
    let circle = unit_circle(ParameterRange::FULL_TURN);
    let extrusion = extrude_circle(&circle, v(0.0, 3.0, 4.0), 2.0, tolerance()).unwrap();
    check_surface(extrusion.surface.as_surface(), 2, 1.0);
}
