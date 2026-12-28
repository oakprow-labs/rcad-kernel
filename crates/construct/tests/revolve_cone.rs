//! A slanted line revolved gives a `Cone` (P4-27). Oracles: the cone equation worked
//! out here, the line's own points turned by Rodrigues' formula in this file, and the
//! spline surface of P4-8 for the same line.

use geometry::{Cone, Curve, GeometryError, Line, ParameterRange, Point3, Surface, Vector3};
use numeric::Tolerance;
use nurbs::NurbsCurve;
use rcad_construct::{ConstructError, Revolution, RevolvedSurface, revolve_line, revolve_spline};
use std::f64::consts::{FRAC_PI_4, PI, TAU};

fn tol() -> Tolerance {
    Tolerance::default()
}

fn z() -> Vector3 {
    Vector3::new(0.0, 0.0, 1.0)
}

/// The line between two points `(radius, height)` in the plane `y = 0`.
fn line(from: [f64; 2], to: [f64; 2]) -> Line {
    let at = |[x, height]: [f64; 2]| Point3::new(x, 0.0, height);
    Line::between(at(from), at(to), tol()).unwrap()
}

fn turned(line: &Line, angle: f64) -> Revolution {
    revolve_line(line, Point3::new(0.0, 0.0, 0.0), z(), angle, tol()).unwrap()
}

fn cone_of(revolution: &Revolution) -> &Cone {
    match &revolution.surface {
        RevolvedSurface::Cone(cone) => cone,
        other => panic!("not a cone: {other:?}"),
    }
}

fn spaced(line: &Line) -> impl Iterator<Item = f64> {
    let domain = line.domain();
    (0..=8).map(move |k| (domain.start() + domain.length() * f64::from(k) / 8.0).min(domain.end()))
}

/// Where the point of the line at `t` is after the turn by `angle` about z.
fn swept(line: &Line, t: f64, angle: f64) -> Point3 {
    let p = Curve::evaluate(line, t).unwrap();
    let (sin, cos) = angle.sin_cos();
    Point3::new(p.x * cos - p.y * sin, p.x * sin + p.y * cos, p.z)
}

/// Widening up and down, going up and down, with and without an apex at each end.
const LINES: [[[f64; 2]; 2]; 6] = [
    [[1.0, 0.0], [3.0, 2.0]],
    [[3.0, 0.0], [1.0, 2.0]],
    [[1.0, 2.0], [3.0, 0.0]],
    [[3.0, 2.0], [1.0, 0.0]],
    [[0.0, 4.0], [3.0, 0.0]],
    [[3.0, 0.0], [0.0, 4.0]],
];

#[test]
fn a_slanted_line_turns_into_a_cone_about_the_axis() {
    for [from, to] in LINES {
        let line = line(from, to);
        let half = (to[0] - from[0]).abs().atan2((to[1] - from[1]).abs());
        let widens_up = (to[0] - from[0]) * (to[1] - from[1]) > 0.0;
        for angle in [1.0, PI, TAU] {
            let made = turned(&line, angle);
            let cone = cone_of(&made);
            let frame = cone.frame();
            let what = format!("{from:?} {to:?} {angle}");
            assert!((cone.half_angle() - half).abs() < 1e-15, "{what}");
            assert!((cone.radius() - from[0]).abs() < 1e-15, "{what}");
            assert_eq!(
                frame.z_axis().z,
                if widens_up { 1.0 } else { -1.0 },
                "{what}"
            );
            assert!((frame.origin() - Point3::new(0.0, 0.0, from[1])).length() < 1e-15);
            let u = if widens_up {
                ParameterRange::new(0.0, angle)
            } else {
                ParameterRange::new(-angle, 0.0)
            };
            assert_eq!(cone.u_domain(), u.unwrap(), "{what}");
            assert_eq!(made.collapsed.v_start, from[0] == 0.0, "{what}");
            assert_eq!(made.collapsed.v_end, to[0] == 0.0, "{what}");
            assert_eq!(made.deviation, 0.0, "{what}");
            for t in spaced(&line) {
                for k in 0..=8 {
                    let theta = (angle * f64::from(k) / 8.0).min(angle);
                    let (u, v) = made.map.apply(t, theta).unwrap();
                    assert_eq!(u, if widens_up { theta } else { -theta }, "{what}");
                    let found = cone.evaluate(u, v).unwrap();
                    assert!((found - swept(&line, t, theta)).length() < 1e-12, "{what}");
                    // The cone's own equation: the radius is linear in the height.
                    let share = (found.z - from[1]) / (to[1] - from[1]);
                    let radius = from[0] + (to[0] - from[0]) * share;
                    assert!((found.x.hypot(found.y) - radius).abs() < 1e-12, "{what}");
                }
            }
        }
    }
}

#[test]
fn the_cone_is_the_point_set_of_the_spline_that_the_line_turns_into() {
    for [from, to] in LINES {
        let line = line(from, to);
        let curve = NurbsCurve::from_line(&line).unwrap();
        let origin = Point3::new(0.0, 0.0, 0.0);
        let oracle = revolve_spline(&curve, origin, z(), TAU, tol()).unwrap();
        let surface = oracle.surface.as_surface();
        let made = turned(&line, TAU);
        let cone = cone_of(&made);
        for k in 0..=16 {
            for t in spaced(&line) {
                let u = surface.u_domain();
                let u = (u.start() + u.length() * f64::from(k) / 16.0).min(u.end());
                let p = surface.evaluate(u, t).unwrap();
                let angle = p.y.atan2(p.x).rem_euclid(TAU);
                let (u, v) = made.map.apply(t, angle).unwrap();
                assert!((cone.evaluate(u, v).unwrap() - p).length() < 1e-12);
            }
        }
    }
}

/// An end less than the linear tolerance from the axis is the apex (`<`). The cone
/// then has its apex there exactly, and says how far the line's end was.
#[test]
fn an_end_under_the_tolerance_from_the_axis_is_the_apex() {
    let limit = tol().linear();
    for (near, apex) in [
        (limit.next_down(), true),
        (limit, false),
        (limit.next_up(), false),
    ] {
        // At the limit and one ulp over it, only the start is exact: the end of a
        // line is worked out, and rounding can put it under.
        let both: &[bool] = if near < limit {
            &[false, true]
        } else {
            &[false]
        };
        for &reversed in both {
            let mut ends = [[near, 0.0], [1.0, 1.0]];
            if reversed {
                ends.reverse();
            }
            let line = line(ends[0], ends[1]);
            let made = turned(&line, 1.0);
            let cone = cone_of(&made);
            let collapsed = if reversed {
                made.collapsed.v_end
            } else {
                made.collapsed.v_start
            };
            assert_eq!(collapsed, apex, "{near:e}");
            let off = if apex { near } else { 0.0 };
            assert!((made.deviation - off).abs() < 1e-15, "{near:e}");
            let t = if reversed {
                line.domain().end()
            } else {
                line.domain().start()
            };
            let (u, v) = made.map.apply(t, 0.0).unwrap();
            let radius = cone.radius_at(v).unwrap();
            let expected = if apex { 0.0 } else { near };
            assert!(
                (radius - expected).abs() < 1e-15,
                "{near:e}: {radius:e} {u}"
            );
        }
    }
}

/// A line far from the origin, at an eighth of a turn from the axis, is a cone that
/// holds its points.
#[test]
fn a_line_well_off_both_directions_is_a_cone_far_from_the_origin() {
    let at = Point3::new(1e3, -2e3, 500.0);
    let axis = Vector3::new(1.0, 1.0, 1.0).normalized().unwrap();
    let side = Vector3::new(1.0, -1.0, 0.0).normalized().unwrap();
    let from = at + side * 3.0;
    let to = at + side * 1.0 + axis * 2.0;
    let line = Line::between(from, to, tol()).unwrap();
    let made = revolve_line(&line, at, axis, TAU, tol()).unwrap();
    let cone = cone_of(&made);
    assert!((cone.half_angle() - FRAC_PI_4).abs() < 1e-9);
    for t in spaced(&line) {
        let (u, v) = made.map.apply(t, 0.0).unwrap();
        let p = Curve::evaluate(&line, t).unwrap();
        assert!((cone.evaluate(u, v).unwrap() - p).length() < 1e-9);
    }
}

/// A `Line` is at least the linear tolerance long, and the cone's own length is
/// worked out from its height, so a line longer than that by more than rounding is
/// a cone.
#[test]
fn a_slanted_line_just_over_the_tolerance_long_is_a_cone() {
    let limit = tol().linear();
    let from = Point3::new(1.0, 0.0, 0.0);
    let direction = Vector3::new(1.0, 0.0, 1.0);
    for length in [limit * (1.0 + 1e-9), 2.0 * limit] {
        let domain = ParameterRange::new(0.0, length).unwrap();
        let short = Line::new(from, direction, domain, tol()).unwrap();
        cone_of(&turned(&short, 1.0));
    }
}

/// The height of a nearly flat cone is found from its radius. From the line's own
/// height the radius would be off by far more than rounding, since the tangent of a
/// half angle next to a quarter turn is coarse.
#[test]
fn a_nearly_flat_cone_still_holds_the_lines_points() {
    for tilt in [2e-11, 1e-9, 1e-6] {
        for [from, to] in [[1.0, 1000.0], [1000.0, 1.0]] {
            let direction = Vector3::new(to - from, 0.0, (to - from) * tilt);
            let start = Point3::new(from, 0.0, 0.0);
            let domain = ParameterRange::new(0.0, direction.length()).unwrap();
            let line = Line::new(start, direction, domain, tol()).unwrap();
            let made = turned(&line, TAU);
            let cone = cone_of(&made);
            for t in spaced(&line) {
                let (u, v) = made.map.apply(t, 1.0).unwrap();
                let found = cone.evaluate(u, v).unwrap();
                assert!((found - swept(&line, t, 1.0)).length() < 1e-9, "{tilt:e}");
            }
        }
    }
}

/// How far the line's point at `t` is from where the map puts it on the cone.
fn miss(line: &Line, made: &Revolution, t: f64) -> f64 {
    let (u, v) = made.map.apply(t, 0.0).unwrap();
    let found = cone_of(made).evaluate(u, v).unwrap();
    (found - Curve::evaluate(line, t).unwrap()).length()
}

/// The axis is out of the line's plane by under the linear tolerance. The cone's `x`
/// is towards the farther end, so it misses the line by no more than that, whichever
/// end the line starts at, and `deviation` says so.
#[test]
fn a_line_a_little_out_of_the_axis_plane_stays_within_that_of_its_cone() {
    let limit = tol().linear();
    let radii = [
        [1.0, 3.0],
        [1.0, 100.0],
        [1e-3, 3.0],
        [2e-5, 3.0],
        [2e-5, 1000.0],
    ];
    for offset in [5e-6, limit * (1.0 - 1e-6)] {
        for [near, far] in radii {
            for [from, to] in [[[near, 0.0], [far, 3.0]], [[far, 3.0], [near, 0.0]]] {
                let line = line(from, to);
                let origin = Point3::new(0.0, offset, 0.0);
                let made = revolve_line(&line, origin, z(), TAU, tol()).unwrap();
                let what = format!("{from:?} {to:?} {offset:e}");
                assert!(made.deviation <= offset + 1e-12, "{what}");
                for t in spaced(&line) {
                    let miss = miss(&line, &made, t);
                    assert!(miss <= made.deviation + 1e-9, "{what}: {miss:e}");
                }
            }
        }
    }
}

/// Far from the origin the rounding of the coordinates puts an end out of the axis
/// plane. It is not magnified towards the other end.
#[test]
fn a_line_near_the_axis_and_far_from_the_origin_is_on_its_cone() {
    let at = Point3::new(1e5, -2e5, 1.5e5);
    let axis = Vector3::new(1.0, 2.0, 3.0).normalized().unwrap();
    let side = Vector3::new(3.0, 0.0, -1.0).normalized().unwrap();
    let from = at + side * 2e-5;
    let to = at + side * 1000.0 + axis * 3.0;
    for [from, to] in [[from, to], [to, from]] {
        let line = Line::between(from, to, tol()).unwrap();
        let made = revolve_line(&line, at, axis, TAU, tol()).unwrap();
        for t in spaced(&line) {
            let miss = miss(&line, &made, t);
            assert!(miss < 1e-9, "{miss:e}");
        }
    }
}

/// A line from the axis to a radius under the linear tolerance is along it (`<`).
/// Just over, it is a cone. At the tolerance the cone's radius is worked out, and may
/// round to the tolerance, which [`Cone::new`] refuses.
#[test]
fn a_cone_whose_largest_radius_is_about_the_linear_tolerance() {
    let limit = tol().linear();
    let made = |radius| {
        let line = line([0.0, 0.0], [radius, 1.0]);
        revolve_line(&line, Point3::new(0.0, 0.0, 0.0), z(), 4.0, tol())
    };
    let under = made(limit * (1.0 - 1e-9));
    assert_eq!(under, Err(ConstructError::ProfileOnAxis));
    cone_of(&made(limit * (1.0 + 1e-9)).unwrap());
    match made(limit) {
        Ok(revolution) => assert!(cone_of(&revolution).half_angle() > 0.0),
        Err(ConstructError::Geometry(GeometryError::ExtentBelowTolerance { extent })) => {
            assert!(extent <= limit, "{extent:e}");
        }
        other => panic!("{other:?}"),
    }
}

/// How far the line is from its surface at the worst of nine points, against the
/// reported `deviation`.
fn check_within_deviation(from: Point3, to: Point3, what: &str) -> Revolution {
    let line = Line::between(from, to, tol()).unwrap();
    let origin = Point3::new(0.0, 0.0, 0.0);
    let made = revolve_line(&line, origin, z(), TAU, tol())
        .unwrap_or_else(|error| panic!("{what}: {error}"));
    for t in spaced(&line) {
        let (u, v) = made.map.apply(t, 0.0).unwrap();
        let found = made.surface.as_surface().evaluate(u, v).unwrap();
        let miss = (found - Curve::evaluate(&line, t).unwrap()).length();
        assert!(
            miss <= made.deviation + 1e-9,
            "{what}: {miss:e} {:e}",
            made.deviation
        );
    }
    made
}

/// The ends are out of the profile's plane to opposite sides: the line is skew to
/// the axis. The part of it that goes sideways does not widen the surface.
#[test]
fn a_line_skew_to_the_axis_stays_within_the_deviation() {
    let limit = tol().linear();
    let ends = [
        ([3.0, -4.9e-6, 0.0], [3.0, 4.9e-6, 10.0]),
        ([3.0, -4.9e-6, 0.0], [4.0, 4.9e-6, 10.0]),
        ([1.0, -4.9e-6, 0.0], [100.0, 4.9e-6, 1e-3]),
        (
            [1054.820469643993, -1.4218e-6, 141.3866],
            [1054.820469643993, 8.2984e-6, 0.0],
        ),
        ([2e-5, -4.9e-6, 0.0], [3.0, 4.9e-6, 4.0]),
        ([0.0, -4.9e-6, 0.0], [3.0, 4.9e-6, 4.0]),
    ];
    let point = |[x, y, height]: [f64; 3]| Point3::new(x, y, height);
    for (from, to) in ends {
        for [from, to] in [[from, to], [to, from]] {
            let what = format!("{from:?} {to:?}");
            let made = check_within_deviation(point(from), point(to), &what);
            assert!(made.deviation < limit, "{what}: {:e}", made.deviation);
        }
    }
}

/// The angle that says whether a skew line is a cylinder is the one in the
/// profile's plane (`<` the angular tolerance).
#[test]
fn a_skew_line_is_judged_by_its_angle_in_the_profiles_plane() {
    let height = 1000.0;
    let at_limit = tol().angular() * height;
    for (widening, cylinder) in [(0.0, true), (0.99, true), (1.01, false)] {
        for sense in [1.0, -1.0] {
            let from = Point3::new(3.0, -4.9e-6, 0.0);
            let to = Point3::new(3.0 + sense * widening * at_limit, 4.9e-6, height);
            let what = format!("{widening} {sense}");
            let made = check_within_deviation(from, to, &what);
            let found = matches!(made.surface, RevolvedSurface::Cylinder(_));
            assert_eq!(found, cylinder, "{what}");
        }
    }
}

/// The half angle of a line that runs against the axis is found as closely as that
/// of one that runs along it, so its apex is not missed.
#[test]
fn a_very_small_cone_against_the_axis_reaches_its_apex() {
    let from = Point3::new(2.9587670675351277e-5, 0.0, 2342.558734150167);
    let made = check_within_deviation(from, Point3::new(0.0, 0.0, 0.0), "against");
    assert!(cone_of(&made).half_angle() > tol().angular());
    assert!(made.collapsed.v_end);
}

/// An end on the far side of the axis in the profile's plane, but the linear
/// tolerance or more from it, is the apex: a cone has no negative radius.
/// `deviation` says how far the end was.
#[test]
fn an_end_past_the_axis_in_the_profiles_plane_is_the_apex() {
    let from = Point3::new(5.351915405111078e-6, 8.860360927094518e-6, 0.0);
    let to = Point3::new(
        5.351915405111078e-6,
        -8.980724021330293e-6,
        0.035087036052530315,
    );
    for [from, to] in [[from, to], [to, from]] {
        let made = check_within_deviation(from, to, "past");
        assert!(cone_of(&made).half_angle() > 0.0);
        assert!(made.collapsed.v_start != made.collapsed.v_end);
        assert!(made.deviation >= tol().linear());
    }
}

/// Where an angular tolerance is coarse, a line with an end moved to the axis can be
/// along it in the profile's plane though its direction is not. It is a cylinder
/// through the end that is off the axis, whichever way the line runs.
#[test]
fn a_moved_line_along_the_axis_in_the_profiles_plane_is_a_cylinder() {
    let cases = [
        ([-3.2e-6, 0.0, 0.0], [1.9e-5, 0.0, 0.0202], 1e-3),
        ([-7e-7, 6.9e-6, 0.0], [1.08e-5, 0.0, 10.85], 1e-6),
    ];
    let point = |[x, y, height]: [f64; 3]| Point3::new(x, y, height);
    for (near, far, angular) in cases {
        for [from, to] in [[near, far], [far, near]] {
            let line = Line::between(point(from), point(to), tol()).unwrap();
            let coarse = Tolerance::new(tol().linear(), angular).unwrap();
            let made = revolve_line(&line, Point3::new(0.0, 0.0, 0.0), z(), 4.0, coarse).unwrap();
            let RevolvedSurface::Cylinder(cylinder) = &made.surface else {
                panic!("{:?}", made.surface);
            };
            assert!((cylinder.radius() - far[0]).abs() < 1e-15);
            assert_eq!([made.collapsed.v_start, made.collapsed.v_end], [false; 2]);
            for t in spaced(&line) {
                let (u, v) = made.map.apply(t, 0.0).unwrap();
                let found = cylinder.evaluate(u, v).unwrap();
                let miss = (found - Curve::evaluate(&line, t).unwrap()).length();
                assert!(miss <= made.deviation + 1e-12, "{miss:e}");
            }
        }
    }
}
