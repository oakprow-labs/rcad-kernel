//! A line extruded gives a plane. Oracles: the plane's own axes and domains
//! worked out by hand, and every profile point pushed
//! along the direction landing on the plane at the mapped parameters.

use crate::common;

use common::*;
use geometry::{Curve, GeometryError, Line, Point3, Surface, Vector3};
use rcad_construct::{ConstructError, extrude_line};
use shape_checks::check_surface;

fn line(origin: Point3, direction: Vector3, start: f64, end: f64) -> Line {
    Line::new(origin, direction, range(start, end), tolerance()).unwrap()
}

/// Every point of the profile, pushed along `e` by `s`, is the plane's point at
/// the mapped parameters, and those are inside the plane's domains.
#[track_caller]
fn assert_pushed_points_on_plane(line: &Line, direction: Vector3, length: f64) {
    let extrusion = extrude_line(line, direction, length, tolerance()).unwrap();
    let plane = plane(&extrusion);
    let e = direction.normalized().unwrap();
    let domain = line.domain();
    for t in spaced(domain.start(), domain.end(), 6) {
        for s in spaced(0.0, length, 4) {
            let (u, w) = extrusion.map.apply(t, s);
            plane.u_domain().check(u).unwrap();
            plane.v_domain().check(w).unwrap();
            let expected = pushed(line, t, e, s);
            let got = plane.evaluate(u, w).unwrap();
            assert_point(
                got,
                [expected.x, expected.y, expected.z],
                64.0 * EPS * (1.0 + length + domain.end().abs() + domain.start().abs()),
                &format!("t = {t}, s = {s}"),
            );
        }
    }
}

#[test]
fn a_perpendicular_push_gives_the_rectangle_with_exact_numbers() {
    let line = line(p(1.0, 2.0, 3.0), v(1.0, 0.0, 0.0), 0.0, 4.0);
    let extrusion = extrude_line(&line, v(0.0, 1.0, 0.0), 3.0, tolerance()).unwrap();
    let plane = plane(&extrusion);
    // Every number here is 0 or 1 or a small integer, so nothing is rounded.
    assert_eq!(plane.frame().origin(), p(1.0, 2.0, 3.0));
    assert_eq!(plane.frame().x_axis(), v(1.0, 0.0, 0.0));
    assert_eq!(plane.frame().y_axis(), v(0.0, 1.0, 0.0));
    assert_eq!(plane.frame().z_axis(), v(0.0, 0.0, 1.0));
    assert_eq!(
        (plane.u_domain().start(), plane.u_domain().end()),
        (0.0, 4.0)
    );
    assert_eq!(
        (plane.v_domain().start(), plane.v_domain().end()),
        (0.0, 3.0)
    );
    assert_eq!((extrusion.map.shear, extrusion.map.scale), (0.0, 1.0));
    assert_eq!(extrusion.deviation, 0.0);
    assert_eq!(extrusion.map.apply(2.5, 1.5), (2.5, 1.5));
    assert_eq!(plane.evaluate(4.0, 3.0).unwrap(), p(5.0, 5.0, 3.0));
}

#[test]
fn an_oblique_push_widens_the_plane_to_hold_the_parallelogram() {
    // e = (0.6, 0.8, 0): shear 0.6, scale 0.8. The far corner is at
    // (4 + 0.6 * 5, 0.8 * 5) = (7, 4) in the plane, and (8, 6, 3) in space.
    let line = line(p(1.0, 2.0, 3.0), v(1.0, 0.0, 0.0), 0.0, 4.0);
    let extrusion = extrude_line(&line, v(3.0, 4.0, 0.0), 5.0, tolerance()).unwrap();
    let plane = plane(&extrusion);
    assert_near(extrusion.map.shear, 0.6, 4.0 * EPS, "shear");
    assert_near(extrusion.map.scale, 0.8, 4.0 * EPS, "scale");
    assert_near(plane.u_domain().start(), 0.0, 0.0, "u start");
    assert_near(plane.u_domain().end(), 7.0, 16.0 * EPS, "u end");
    assert_near(plane.v_domain().start(), 0.0, 0.0, "v start");
    assert_near(plane.v_domain().end(), 4.0, 16.0 * EPS, "v end");
    assert_vector(plane.frame().z_axis(), [0.0, 0.0, 1.0], 4.0 * EPS, "normal");
    let (u, w) = extrusion.map.apply(4.0, 5.0);
    assert_point(
        plane.evaluate(u, w).unwrap(),
        [8.0, 6.0, 3.0],
        32.0 * EPS,
        "far corner",
    );
    // The corner is the end of the domain, to the last bit.
    assert_eq!(u, plane.u_domain().end());
    assert_eq!(w, plane.v_domain().end());
}

#[test]
fn a_push_back_over_the_start_widens_the_plane_below_zero() {
    // e = (-0.6, 0.8, 0): u runs from 0 - 0.6 * 5 = -3 to 4.
    let line = line(p(1.0, 2.0, 3.0), v(1.0, 0.0, 0.0), 0.0, 4.0);
    let extrusion = extrude_line(&line, v(-3.0, 4.0, 0.0), 5.0, tolerance()).unwrap();
    let plane = plane(&extrusion);
    assert_near(extrusion.map.shear, -0.6, 4.0 * EPS, "shear");
    assert_near(plane.u_domain().start(), -3.0, 16.0 * EPS, "u start");
    assert_near(plane.u_domain().end(), 4.0, 0.0, "u end");
    assert_near(plane.v_domain().end(), 4.0, 16.0 * EPS, "v end");
    let (u, w) = extrusion.map.apply(0.0, 5.0);
    assert_point(
        plane.evaluate(u, w).unwrap(),
        [-2.0, 6.0, 3.0],
        32.0 * EPS,
        "corner",
    );
    assert_eq!(u, plane.u_domain().start());
}

#[test]
fn pushing_down_turns_the_normal_over_and_the_plane_follows() {
    // e = -y: the normal d x e is -z, and the plane's y axis is -y, so the
    // plane's (u, v) = (1, 2) is the point (1 + 1, 2 - 2, 3).
    let line = line(p(1.0, 2.0, 3.0), v(1.0, 0.0, 0.0), 0.0, 4.0);
    let extrusion = extrude_line(&line, v(0.0, -1.0, 0.0), 3.0, tolerance()).unwrap();
    let plane = plane(&extrusion);
    assert_eq!(plane.frame().z_axis(), v(0.0, 0.0, -1.0));
    assert_eq!(plane.frame().y_axis(), v(0.0, -1.0, 0.0));
    assert_eq!(plane.evaluate(1.0, 2.0).unwrap(), p(2.0, 0.0, 3.0));
    assert_eq!(plane.normal(1.0, 2.0).unwrap(), v(0.0, 0.0, -1.0));
    assert_eq!(extrusion.map.scale, 1.0);
}

#[test]
fn a_line_off_the_axes_gives_the_normal_d_cross_e() {
    // d = (0, .6, .8), e = (1, 0, 0): d x e = (0, .8, -.6); y = e.
    let line = Line::between(p(0.0, 0.0, 0.0), p(0.0, 3.0, 4.0), tolerance()).unwrap();
    let extrusion = extrude_line(&line, v(1.0, 0.0, 0.0), 2.0, tolerance()).unwrap();
    let plane = plane(&extrusion);
    assert_vector(plane.frame().x_axis(), [0.0, 0.6, 0.8], 4.0 * EPS, "x");
    assert_vector(plane.frame().y_axis(), [1.0, 0.0, 0.0], 4.0 * EPS, "y");
    assert_vector(plane.frame().z_axis(), [0.0, 0.8, -0.6], 4.0 * EPS, "z");
    assert_near(plane.u_domain().end(), 5.0, 8.0 * EPS, "u end");
    assert_near(plane.v_domain().end(), 2.0, 8.0 * EPS, "v end");
    assert_near(extrusion.map.shear, 0.0, 4.0 * EPS, "shear");
    assert_point(
        plane.evaluate(5.0, 2.0).unwrap(),
        [2.0, 3.0, 4.0],
        16.0 * EPS,
        "corner",
    );
}

#[test]
fn a_skew_direction_matches_the_closed_form() {
    // d = y, e = (1, -1, 1) / sqrt 3, range [-1, 2], length 4:
    // shear -0.57735026918962576451, scale 0.81649658092772603273,
    // u in [-3.30940107675850305804, 2], v in [0, 3.26598632371090413093].
    let line = line(p(0.0, 0.0, 0.0), v(0.0, 1.0, 0.0), -1.0, 2.0);
    let extrusion = extrude_line(&line, v(1.0, -1.0, 1.0), 4.0, tolerance()).unwrap();
    let plane = plane(&extrusion);
    assert_near(
        extrusion.map.shear,
        -0.577_350_269_189_625_8,
        4.0 * EPS,
        "shear",
    );
    assert_near(
        extrusion.map.scale,
        0.816_496_580_927_726,
        4.0 * EPS,
        "scale",
    );
    assert_near(
        plane.u_domain().start(),
        -3.309_401_076_758_503,
        16.0 * EPS,
        "u start",
    );
    assert_near(plane.u_domain().end(), 2.0, 0.0, "u end");
    assert_near(
        plane.v_domain().end(),
        3.265_986_323_710_904,
        16.0 * EPS,
        "v end",
    );
    assert_vector(
        plane.frame().y_axis(),
        [0.707_106_781_186_547_5, 0.0, 0.707_106_781_186_547_5],
        4.0 * EPS,
        "y",
    );
    assert_vector(
        plane.frame().z_axis(),
        [0.707_106_781_186_547_5, 0.0, -0.707_106_781_186_547_5],
        4.0 * EPS,
        "z",
    );
}

#[test]
fn pushed_points_land_on_the_plane_at_the_mapped_parameters() {
    let cases: [(Line, Vector3, f64); 5] = [
        (
            line(p(1.0, 2.0, 3.0), v(1.0, 0.0, 0.0), 0.0, 4.0),
            v(3.0, 4.0, 0.0),
            5.0,
        ),
        (
            line(p(1.0, 2.0, 3.0), v(1.0, 0.0, 0.0), 0.0, 4.0),
            v(-3.0, 4.0, 0.0),
            5.0,
        ),
        (
            line(p(-5.0, 1.0, 0.5), v(1.0, -2.0, 0.5), -3.0, 7.0),
            v(0.3, 0.2, 5.0),
            11.0,
        ),
        (
            line(p(0.0, 0.0, 0.0), v(0.0, 1.0, 0.0), -1.0, 2.0),
            v(1.0, -1.0, 1.0),
            4.0,
        ),
        (
            line(p(100.0, -50.0, 20.0), v(2.0, 1.0, -1.0), 0.0, 1.0),
            v(-1.0, 3.0, 0.0),
            0.5,
        ),
    ];
    for (line, direction, length) in cases {
        assert_pushed_points_on_plane(&line, direction, length);
    }
}

#[test]
fn a_direction_that_is_not_unit_length_gives_the_same_bits() {
    let line = line(p(1.0, 2.0, 3.0), v(1.0, 0.0, 0.0), 0.0, 4.0);
    let a = extrude_line(&line, v(0.0, 1.0, 0.0), 3.0, tolerance()).unwrap();
    let b = extrude_line(&line, v(0.0, 250.0, 0.0), 3.0, tolerance()).unwrap();
    assert_eq!(a, b);
    let again = extrude_line(&line, v(0.0, 1.0, 0.0), 3.0, tolerance()).unwrap();
    assert_eq!(a, again);
}

#[test]
fn the_plane_passes_the_shape_checks() {
    let line = line(p(1.0, 2.0, 3.0), v(1.0, 0.0, 0.0), 0.0, 4.0);
    for e in [v(0.0, 1.0, 0.0), v(3.0, 4.0, 0.0), v(-3.0, 4.0, 2.0)] {
        let extrusion = extrude_line(&line, e, 5.0, tolerance()).unwrap();
        check_surface(extrusion.surface.as_surface(), 3, 1e-12);
    }
}

// Boundaries

#[test]
fn a_length_exactly_at_the_linear_tolerance_is_accepted_and_just_under_is_refused() {
    let line = line(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), 0.0, 4.0);
    let tol = tolerance().linear();
    let e = v(0.0, 1.0, 0.0);
    // `is_zero` is `<`: a length equal to the tolerance is not zero.
    let at = extrude_line(&line, e, tol, tolerance()).unwrap();
    assert_eq!(plane(&at).v_domain().end(), tol);
    assert_eq!(
        extrude_line(&line, e, next_down(tol), tolerance()),
        Err(ConstructError::Geometry(
            GeometryError::ExtentBelowTolerance {
                extent: next_down(tol)
            }
        ))
    );
    assert!(extrude_line(&line, e, next_up(tol), tolerance()).is_ok());
}

#[test]
fn a_direction_exactly_at_the_angular_tolerance_is_accepted_and_just_under_is_refused() {
    // A long push, so that the plane is still wider than the linear tolerance:
    // its width is sin(angle) * length = 1e-11 * 1e7.
    let line = line(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), 0.0, 4.0);
    let angular = tolerance().angular();
    assert_eq!(angular, 1e-11);
    let length = 1e7;
    // (1, x, 0) normalizes to itself for x this small, and its angle to the
    // line is atan2(x, 1) = x, exactly.
    let at = extrude_line(&line, v(1.0, angular, 0.0), length, tolerance()).unwrap();
    assert_near(plane(&at).v_domain().end(), 1e-4, 1e-16, "width");
    assert_eq!(
        extrude_line(&line, v(1.0, next_down(angular), 0.0), length, tolerance()),
        Err(ConstructError::DirectionInProfilePlane)
    );
    assert!(extrude_line(&line, v(1.0, next_up(angular), 0.0), length, tolerance()).is_ok());
}

#[test]
fn the_opposite_direction_is_refused_by_the_same_rule() {
    // Only to the margin of the spacing of pi (4e-16), so not to the last bit.
    let line = line(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), 0.0, 4.0);
    let length = 1e7;
    assert_eq!(
        extrude_line(&line, v(-1.0, 0.5e-11, 0.0), length, tolerance()),
        Err(ConstructError::DirectionInProfilePlane)
    );
    assert!(extrude_line(&line, v(-1.0, 2e-11, 0.0), length, tolerance()).is_ok());
    assert_eq!(
        extrude_line(&line, v(-1.0, 0.0, 0.0), length, tolerance()),
        Err(ConstructError::DirectionInProfilePlane)
    );
    assert_eq!(
        extrude_line(&line, v(1.0, 0.0, 0.0), length, tolerance()),
        Err(ConstructError::DirectionInProfilePlane)
    );
}

#[test]
fn a_plane_thinner_than_the_tolerance_is_refused_as_plane_new_refuses_it() {
    // e = (0.6, 0.8, 0): the width is 0.8 * length. 0.96e-5 is under 1e-5 and
    // 1.04e-5 is over, though the length itself is over in both.
    let line = line(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), 0.0, 4.0);
    let e = v(3.0, 4.0, 0.0);
    match extrude_line(&line, e, 1.2e-5, tolerance()) {
        Err(ConstructError::Geometry(GeometryError::ExtentBelowTolerance { extent })) => {
            assert_near(extent, 0.96e-5, 1e-20, "extent");
        }
        other => panic!("{other:?}"),
    }
    assert!(extrude_line(&line, e, 1.3e-5, tolerance()).is_ok());
}

#[test]
fn the_tolerance_given_is_the_one_used() {
    let line = line(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), 0.0, 4.0);
    let coarse = numeric::Tolerance::new(1e-3, 1e-3).unwrap();
    // 1e-4 is a fine length by default and too short here.
    assert!(extrude_line(&line, v(0.0, 1.0, 0.0), 1e-4, tolerance()).is_ok());
    assert!(extrude_line(&line, v(0.0, 1.0, 0.0), 1e-4, coarse).is_err());
    // A tilt of 5e-4 rad is parallel for the coarse one only.
    let length = 1e4;
    assert!(extrude_line(&line, v(1.0, 5e-4, 0.0), length, tolerance()).is_ok());
    assert_eq!(
        extrude_line(&line, v(1.0, 5e-4, 0.0), length, coarse),
        Err(ConstructError::DirectionInProfilePlane)
    );
}

#[test]
fn a_length_over_the_largest_knot_is_fine_for_a_plane() {
    let line = line(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), 0.0, 4.0);
    let extrusion = extrude_line(&line, v(0.0, 1.0, 0.0), 2.0e6, tolerance()).unwrap();
    assert_eq!(plane(&extrusion).v_domain().end(), 2.0e6);
}

#[test]
fn a_line_at_any_place_keeps_its_origin_as_the_planes() {
    let line = line(p(-7.5, 1e6, 2e-3), v(0.0, 0.0, 1.0), 2.0, 9.0);
    let extrusion = extrude_line(&line, v(1.0, 0.0, 0.0), 1.0, tolerance()).unwrap();
    assert_eq!(plane(&extrusion).frame().origin(), line.origin());
    // The domain is the line's own: the plane's u is the line's parameter.
    assert_eq!(plane(&extrusion).u_domain().start(), 2.0);
    assert_eq!(plane(&extrusion).u_domain().end(), 9.0);
}

#[test]
fn a_push_nearly_along_the_line_keeps_the_line_and_the_direction() {
    // The normal comes from a cross product as short as the angle, so it has
    // few digits. The x axis must still be the line's direction, and a pushed
    // point must still be where it belongs.
    let d = v(0.3, -0.7, 0.2).normalized().unwrap();
    let side = d.cross(v(0.1, 0.5, 0.9)).normalized().unwrap();
    let line = line(p(1.0, 2.0, 3.0), d, 0.0, 1e4);
    for angle in [1e-2, 1e-4, 1e-6, 1e-8, 1e-10_f64] {
        for direction in [d + side * angle, side * angle - d] {
            // Long enough for a plane 1e-3 wide.
            let length = (1e-3 / angle).max(1.0);
            assert_pushed_points_on_plane(&line, direction, length);
            let extrusion = extrude_line(&line, direction, length, tolerance()).unwrap();
            let x = plane(&extrusion).frame().x_axis();
            assert!((x - line.direction()).length() <= 4.0 * EPS, "{angle:e}");
        }
    }
}
