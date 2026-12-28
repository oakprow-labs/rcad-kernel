//! The edges of `revolve_line` and `revolve_circle`: where a line is taken as
//! parallel to the axis (a cylinder) or perpendicular to it (a widened plane),
//! the plane's domain, the exact crossing test of an arc, and the errors that
//! only these two functions meet.
//!
//! The axis is `z` through the origin. A line's angle to it is
//! `alpha = atan2(|d x z|, d.z)`, computed here from the direction the `Line`
//! keeps. A direction `(eps, 0, +-1)` or `(1, 0, +-eps)` with `eps < 1e-8` is
//! its own normalization (`1 + eps^2` rounds to 1), and its cross product with
//! `z` is `(0, -+eps...)` with no rounding, so the `alpha` the test computes is
//! the one any implementation of the formula computes. The directions at each
//! threshold are found by stepping `eps` by ulps until `alpha` crosses it, as
//! `tests/circle.rs` does for the extrusion.
//!
//! Exact oracles. For the circle tests the linear tolerance is `2^-17`, so that
//! `1 + 2^-17`, `1 - (1 + 2^-17)` and `2 - (2 + 2^-17)` are exact in binary
//! (checked with Python fractions): a minimum of exactly `-linear` is
//! representable, and one ulp of `R` above it is too. The plane boxes are
//! closed forms; their transcendental values come from libm
//! (`5 cos 2 = -2.080734182735712`, `5 / sqrt 2 = 3.5355339059327378`).

use crate::common;

use common::*;
use geometry::{Circle, GeometryError, Line, Plane, Point3, Surface, Vector3};
use numeric::Tolerance;
use nurbs::{MAX_KNOT, NurbsCurve, NurbsError};
use rcad_construct::{
    ConstructError, Revolution, RevolvedSurface, revolve_circle, revolve_line, revolve_spline,
};
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4, PI, TAU};

fn z() -> Vector3 {
    v(0.0, 0.0, 1.0)
}

fn origin() -> Point3 {
    p(0.0, 0.0, 0.0)
}

fn linear() -> f64 {
    tolerance().linear()
}

fn geo_err(error: GeometryError) -> ConstructError {
    ConstructError::Geometry(error)
}

fn line_with(start: Point3, direction: Vector3, length: f64, tol: Tolerance) -> Line {
    Line::new(start, direction, range(0.0, length), tol).unwrap()
}

fn rev_line(line: &Line, angle: f64) -> Result<Revolution, ConstructError> {
    revolve_line(line, origin(), z(), angle, tolerance())
}

fn kind(revolution: &Revolution) -> &'static str {
    match &revolution.surface {
        RevolvedSurface::Plane(_) => "Plane",
        RevolvedSurface::Cylinder(_) => "Cylinder",
        RevolvedSurface::Cone(_) => "Cone",
        RevolvedSurface::Sphere(_) => "Sphere",
        RevolvedSurface::Torus(_) => "Torus",
        RevolvedSurface::Spline(_) => "Spline",
        _ => "another",
    }
}

#[track_caller]
fn plane_of(revolution: &Revolution) -> &Plane {
    match &revolution.surface {
        RevolvedSurface::Plane(plane) => plane,
        other => panic!("expected a Plane, got {other:?}"),
    }
}

/// `alpha = atan2(|d x z|, d.z)` for the direction `line` keeps.
fn alpha_of(line: &Line) -> f64 {
    let d = line.direction();
    d.cross(z()).length().atan2(d.dot(z()))
}

/// The largest value in `[lo, hi]` for which `inside` holds, by bisecting the
/// bit patterns. `inside(lo)` holds, `inside(hi)` does not, and `inside` is
/// monotone in the value.
fn last_inside(inside: impl Fn(f64) -> bool, lo: f64, hi: f64) -> f64 {
    assert!(inside(lo) && !inside(hi));
    let (mut lo, mut hi) = (lo.to_bits(), hi.to_bits());
    while hi - lo > 1 {
        let mid = (lo + hi) / 2;
        if inside(f64::from_bits(mid)) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    f64::from_bits(lo)
}

/// The three values of `eps` at one threshold of `alpha`: the last one inside,
/// the first one outside (the angle `at` the tolerance, not within it), and the
/// first whose angle is greater than that one's (just over).
fn thresholds(
    make: impl Fn(f64) -> Line,
    inside: impl Fn(f64) -> bool,
    distance: impl Fn(f64) -> f64,
) -> (f64, f64, f64) {
    let alpha = |eps: f64| alpha_of(&make(eps));
    let under = last_inside(|e| inside(alpha(e)), 1e-13, 1e-9);
    let at = next_up(under);
    assert!(!inside(alpha(at)) && inside(alpha(under)));
    // `distance` is how far `alpha` is from the limit it is judged against.
    let over = next_up(last_inside(
        |e| distance(alpha(e)) <= distance(alpha(at)),
        at,
        1e-9,
    ));
    assert!(distance(alpha(over)) > distance(alpha(at)));
    (under, at, over)
}

// A line against the axis

const LENGTH: f64 = 1e3;

/// A line from `(1, 0, 0)` along `(eps, 0, sign)`: nearly parallel to the axis.
fn nearly_along(eps: f64, sign: f64) -> Line {
    line_with(p(1.0, 0.0, 0.0), v(eps, 0.0, sign), LENGTH, tolerance())
}

#[test]
fn a_line_just_inside_the_angular_tolerance_of_the_axis_is_a_cylinder_and_at_it_is_not() {
    for sign in [1.0, -1.0] {
        let (under, at, over) = thresholds(
            |e| nearly_along(e, sign),
            |a| tolerance().is_parallel(a),
            |a| a.min(PI - a),
        );
        let angular = tolerance().angular();
        if sign > 0.0 {
            // alpha = eps exactly: the threshold is the tolerance itself, `<`.
            assert_eq!((under, at), (next_down(angular), angular));
        }
        for (eps, expected) in [(under, "Cylinder"), (at, "Cone"), (over, "Cone")] {
            let line = nearly_along(eps, sign);
            let revolution = rev_line(&line, 1.0).unwrap();
            assert_eq!(kind(&revolution), expected, "sign {sign}, eps {eps:e}");
            assert!(!revolution.collapsed.v_start && !revolution.collapsed.v_end);
            if expected == "Cone" {
                assert_eq!(revolution.deviation, 0.0);
            }
        }
        // Under: the cylinder's numbers, and the deviation is L |d x z|.
        let line = nearly_along(under, sign);
        let revolution = rev_line(&line, 1.0).unwrap();
        let RevolvedSurface::Cylinder(cylinder) = &revolution.surface else {
            unreachable!()
        };
        assert_eq!(cylinder.radius(), 1.0);
        let (start, end) = (cylinder.v_domain().start(), cylinder.v_domain().end());
        // v runs between 0 and (d.z) L: negative when the line runs against z.
        if sign > 0.0 {
            assert_eq!((start, end), (0.0, LENGTH));
        } else {
            assert_eq!((start, end), (-LENGTH, 0.0));
        }
        let cross = line.direction().cross(z()).length();
        assert_near(
            revolution.deviation,
            LENGTH * cross,
            4.0 * EPS * LENGTH * cross,
            "deviation under",
        );
        assert!(revolution.deviation > 0.0);
        assert_eq!(
            (cylinder.u_domain().start(), cylinder.u_domain().end()),
            (0.0, 1.0)
        );
    }
}

#[test]
fn a_line_exactly_along_the_axis_direction_is_a_cylinder_with_no_deviation() {
    for sign in [1.0, -1.0] {
        let revolution = rev_line(&nearly_along(0.0, sign), 1.0).unwrap();
        assert_eq!(kind(&revolution), "Cylinder");
        assert_eq!(revolution.deviation, 0.0);
    }
}

/// A line from `(1, 0, 0)` along `(1, 0, sign * eps)`: nearly perpendicular.
fn nearly_across(eps: f64, sign: f64) -> Line {
    line_with(p(1.0, 0.0, 0.0), v(1.0, 0.0, sign * eps), 10.0, tolerance())
}

#[test]
fn a_line_just_inside_the_angular_tolerance_of_perpendicular_is_a_plane_and_at_it_is_not() {
    for sign in [1.0, -1.0] {
        let angular = tolerance().angular();
        let (under, at, over) = thresholds(
            |e| nearly_across(e, sign),
            |a| (a - FRAC_PI_2).abs() < angular,
            |a| (a - FRAC_PI_2).abs(),
        );
        for (eps, expected) in [(under, "Plane"), (at, "Cone"), (over, "Cone")] {
            let line = nearly_across(eps, sign);
            let alpha = alpha_of(&line);
            let revolution = rev_line(&line, 1.0).unwrap();
            assert_eq!(
                kind(&revolution),
                expected,
                "sign {sign}, eps {eps:e}, |alpha - pi/2| = {:e}",
                (alpha - FRAC_PI_2).abs()
            );
            assert!(!revolution.collapsed.v_start && !revolution.collapsed.v_end);
            if expected == "Cone" {
                assert_eq!(revolution.deviation, 0.0);
            }
        }
        // Under: the deviation is L |d . z|, and the widened rectangle is there.
        let line = nearly_across(under, sign);
        let revolution = rev_line(&line, 1.0).unwrap();
        let _ = plane_of(&revolution);
        let along = line.direction().dot(z()).abs();
        assert_near(
            revolution.deviation,
            10.0 * along,
            4.0 * EPS * 10.0 * along,
            "deviation under",
        );
        assert!(revolution.deviation > 0.0);
    }
}

#[test]
fn a_line_exactly_across_the_axis_is_a_plane_with_no_deviation() {
    let line = line_with(p(1.0, 0.0, 0.0), v(1.0, 0.0, 0.0), 10.0, tolerance());
    let revolution = rev_line(&line, 1.0).unwrap();
    assert_eq!(kind(&revolution), "Plane");
    assert_eq!(revolution.deviation, 0.0);
}

#[test]
fn a_tilt_between_the_tolerances_of_two_values_is_judged_by_the_tolerance_given() {
    // 5e-4 rad off parallel: a cylinder for a 1e-3 angular tolerance and a
    // cone for the default one.
    let coarse = Tolerance::new(1e-5, 1e-3).unwrap();
    let line = nearly_along(5e-4, 1.0);
    assert_eq!(kind(&rev_line(&line, 1.0).unwrap()), "Cone");
    let line = line_with(p(1.0, 0.0, 0.0), v(5e-4, 0.0, 1.0), LENGTH, coarse);
    let revolution = revolve_line(&line, origin(), z(), 1.0, coarse).unwrap();
    assert_eq!(kind(&revolution), "Cylinder");
}

// The classification comes after the profile checks

#[test]
fn a_line_along_the_axis_is_a_cylinder_only_from_the_tolerance_out() {
    let up = v(0.0, 0.0, 1.0);
    let at = |r: f64| rev_line(&line_with(p(r, 0.0, 0.0), up, 1.0, tolerance()), 1.0);
    assert_eq!(at(0.0).unwrap_err(), ConstructError::ProfileOnAxis);
    assert_eq!(
        at(next_down(linear())).unwrap_err(),
        ConstructError::ProfileOnAxis
    );
    let revolution = at(linear()).unwrap();
    assert_eq!(kind(&revolution), "Cylinder");
    assert!(!revolution.collapsed.v_start && !revolution.collapsed.v_end);
}

#[test]
fn a_slanted_line_collapses_an_end_closer_than_the_tolerance_and_not_one_at_it() {
    // A cone: the end near the axis is collapsed, `<`, as for a spline.
    for (d, collapsed) in [
        (next_down(linear()), true),
        (linear(), false),
        (next_up(linear()), false),
    ] {
        let line = line_with(p(d, 0.0, 0.0), v(1.0, 0.0, 1.0), 1.0, tolerance());
        let revolution = rev_line(&line, 1.0).unwrap();
        assert_eq!(kind(&revolution), "Cone");
        assert_eq!(
            (revolution.collapsed.v_start, revolution.collapsed.v_end),
            (collapsed, false),
            "start at {d:e}"
        );
        assert_eq!(revolution.deviation, if collapsed { d } else { 0.0 });
    }
}

// The widened plane

/// The rectangle `[u0, u1] x [v0, v1]` of the plane of a revolution.
fn rectangle(revolution: &Revolution) -> ([f64; 2], [f64; 2]) {
    let plane = plane_of(revolution);
    (
        [plane.u_domain().start(), plane.u_domain().end()],
        [plane.v_domain().start(), plane.v_domain().end()],
    )
}

#[track_caller]
fn assert_rectangle(revolution: &Revolution, u: [f64; 2], w: [f64; 2], what: &str) {
    let (actual_u, actual_w) = rectangle(revolution);
    let tol = linear();
    for (a, e, side) in [
        (actual_u[0], u[0] - tol, "u start"),
        (actual_u[1], u[1] + tol, "u end"),
        (actual_w[0], w[0] - tol, "v start"),
        (actual_w[1], w[1] + tol, "v end"),
    ] {
        assert_near(a, e, 1e-14, &format!("{what}: {side}"));
    }
}

/// The line `(1, 0, 0) + t (1, 0, 0)`, `t` in `[0, 4]`: radii 1 to 5.
fn radial() -> Line {
    line_with(p(1.0, 0.0, 0.0), v(1.0, 0.0, 0.0), 4.0, tolerance())
}

#[test]
fn the_plane_is_the_sector_box_widened_by_the_tolerance_on_each_side() {
    let outer_diagonal = 5.0 * FRAC_1_SQRT_2;
    assert_eq!(outer_diagonal, 3.5355339059327378);
    // (angle, [x min, x max], [y min, y max]) of the annular sector, radii 1..5.
    let cases = [
        // No multiple of pi/2 inside: the four corners. The origin is not added.
        (FRAC_PI_4, [FRAC_1_SQRT_2, 5.0], [0.0, outer_diagonal]),
        // A quarter turn: the multiple of pi/2 at the end only.
        (FRAC_PI_2, [0.0, 5.0], [0.0, 5.0]),
        // pi/2 strictly inside: y reaches the outer radius at 5 sin(pi/2).
        (2.0, [-2.080734182735712, 5.0], [0.0, 5.0]),
        (PI, [-5.0, 5.0], [0.0, 5.0]),
        (3.0 * FRAC_PI_2, [-5.0, 5.0], [-5.0, 5.0]),
        (TAU, [-5.0, 5.0], [-5.0, 5.0]),
    ];
    for (angle, u, w) in cases {
        let revolution = rev_line(&radial(), angle).unwrap();
        assert_eq!(kind(&revolution), "Plane");
        assert_rectangle(&revolution, u, w, &format!("angle {angle}"));
    }
}

#[test]
fn every_point_swept_is_inside_the_widened_rectangle_and_the_map_puts_it_there() {
    for angle in [FRAC_PI_4, 2.0, PI, 5.0] {
        let revolution = rev_line(&radial(), angle).unwrap();
        let plane = plane_of(&revolution);
        let (u, w) = rectangle(&revolution);
        for rho in spaced(1.0, 5.0, 16) {
            for theta in spaced(0.0, angle, 64) {
                let (pu, pw) = (rho * theta.cos(), rho * theta.sin());
                assert!(
                    u[0] <= pu && pu <= u[1] && w[0] <= pw && pw <= w[1],
                    "({pu}, {pw}) outside the box at angle {angle}"
                );
            }
        }
        // The map: the radius is the line's, t = rho - 1 here.
        for (t, theta) in [(0.0, 0.0), (2.0, 0.5 * angle), (4.0, angle)] {
            let (mu, mw) = revolution.map.apply(t, theta).unwrap();
            let q = plane.evaluate(mu, mw).unwrap();
            let rho = 1.0 + t;
            assert_point(
                q,
                [rho * theta.cos(), rho * theta.sin(), 0.0],
                1e-12,
                "plane point",
            );
        }
    }
}

#[test]
fn a_plane_from_a_line_starting_on_the_axis_includes_the_origin_and_collapses_nothing() {
    // The radius runs from 0: the disc's centre is an inside point, not a side.
    let line = line_with(origin(), v(1.0, 0.0, 0.0), 5.0, tolerance());
    let revolution = rev_line(&line, FRAC_PI_2).unwrap();
    assert_eq!(kind(&revolution), "Plane");
    assert!(!revolution.collapsed.v_start && !revolution.collapsed.v_end);
    assert_rectangle(&revolution, [0.0, 5.0], [0.0, 5.0], "disc sector");
}

// A line against the far side of the axis, in exact binary

/// The tolerance `2^-17`: the sums below are exact.
fn exact() -> Tolerance {
    Tolerance::new(2.0_f64.powi(-17), 1e-11).unwrap()
}

#[test]
fn a_line_end_at_minus_the_tolerance_crosses_and_one_just_above_does_not() {
    let tol = exact();
    let lin = tol.linear();
    assert_eq!(lin, 2.0_f64.powi(-17));
    let go = |start: Point3, length: f64| {
        revolve_line(
            &line_with(start, v(1.0, 0.0, 0.0), length, tol),
            origin(),
            z(),
            1.0,
            tol,
        )
    };
    // The end: x = 2 - (2 + 2^-17) = -2^-17 exactly, going inward.
    let inward = |length: f64| {
        revolve_line(
            &line_with(p(2.0, 0.0, 0.0), v(-1.0, 0.0, 0.0), length, tol),
            origin(),
            z(),
            1.0,
            tol,
        )
    };
    assert_eq!(
        inward(2.0 + lin).unwrap_err(),
        ConstructError::ProfileCrossesAxis
    );
    assert_eq!(
        inward(2.0 + 2.0 * lin).unwrap_err(),
        ConstructError::ProfileCrossesAxis
    );
    // One ulp of 2 (4.4e-16) shorter ends above -linear: accepted, a plane.
    let revolution = inward(next_down(2.0 + lin)).unwrap();
    assert_eq!(kind(&revolution), "Plane");
    // The start.
    assert_eq!(
        go(p(-lin, 0.0, 0.0), 2.0).unwrap_err(),
        ConstructError::ProfileCrossesAxis
    );
    assert!(go(p(-next_down(lin), 0.0, 0.0), 2.0).is_ok());
}

// A circle against the axis

/// The circle in the plane `y = 0` with centre `(c, 0, 0)`: its point at
/// `theta` is `(c + R cos theta, 0, -R sin theta)`, so its signed radius is
/// `c + R cos theta`, least where the radial direction is `-x` (`theta = pi`).
fn arc(c: f64, radius: f64, start: f64, end: f64, tol: Tolerance) -> Circle {
    Circle::new(
        frame(p(c, 0.0, 0.0), v(0.0, 1.0, 0.0), v(1.0, 0.0, 0.0)),
        radius,
        range(start, end),
        tol,
    )
    .unwrap()
}

fn rev_circle(circle: &Circle, tol: Tolerance) -> Result<Revolution, ConstructError> {
    revolve_circle(circle, origin(), z(), 1.0, tol)
}

#[test]
fn an_arc_whose_interior_minimum_is_minus_the_tolerance_crosses_and_one_ulp_above_does_not() {
    let tol = exact();
    let lin = tol.linear();
    // Centre 1, radius 1 + 2^-17: the least signed radius, at theta = pi
    // strictly inside [pi/2, 3 pi/2], is exactly -linear.
    let radius = 1.0 + lin;
    assert_eq!(1.0 - radius, -lin);
    let crossing = arc(1.0, radius, FRAC_PI_2, 3.0 * FRAC_PI_2, tol);
    assert_eq!(
        rev_circle(&crossing, tol).unwrap_err(),
        ConstructError::ProfileCrossesAxis
    );
    let bigger = arc(1.0, 1.0 + 2.0 * lin, FRAC_PI_2, 3.0 * FRAC_PI_2, tol);
    assert_eq!(
        rev_circle(&bigger, tol).unwrap_err(),
        ConstructError::ProfileCrossesAxis
    );
    // One ulp of the radius less: 1 - radius = -(linear - 2.2e-16).
    let above = arc(1.0, next_down(radius), FRAC_PI_2, 3.0 * FRAC_PI_2, tol);
    assert!(1.0 - next_down(radius) > -lin);
    assert_reaches_the_axis(&above, tol, 1.0 - next_down(radius));
}

/// It does not cross the axis, but its torus reaches it (docs/plan.md, P4-27).
#[track_caller]
fn assert_reaches_the_axis(circle: &Circle, tol: Tolerance, distance: f64) {
    match rev_circle(circle, tol).unwrap_err() {
        ConstructError::Geometry(GeometryError::TorusReachesAxis { distance: found }) => {
            assert_near(found, distance, 1e-15, "the distance from the axis");
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn an_arc_whose_end_is_the_minimum_is_judged_the_same_way() {
    // The minimum at theta = pi is the end of the domain, or the start.
    let tol = exact();
    let radius = 1.0 + tol.linear();
    for (start, end) in [(FRAC_PI_2, PI), (PI, 3.0 * FRAC_PI_2)] {
        assert_eq!(
            rev_circle(&arc(1.0, radius, start, end, tol), tol).unwrap_err(),
            ConstructError::ProfileCrossesAxis,
            "[{start}, {end}]"
        );
        let above = arc(1.0, next_down(radius), start, end, tol);
        assert_reaches_the_axis(&above, tol, 1.0 - next_down(radius));
    }
}

#[test]
fn an_arc_whose_corner_crosses_but_whose_curve_does_not_is_accepted_as_a_circle_only() {
    let tol = exact();
    let lin = tol.linear();
    // Centre 1, radius 1 + 2^-18, from -0.5 to pi + 0.5 rad: three arcs. The
    // curve's least signed radius, at theta = pi, is 1 - R = -2^-18, above
    // -linear. The corner of the last arc, near pi, is at about -0.27 (worked
    // out in Python: [1.878, 2.273, 1.637, 1.0, 0.363, -0.273, 0.122]), and the
    // farthest control point is the first corner, at +2.27, so the plane's x
    // axis is +x.
    let radius = 1.0 + lin / 2.0;
    let circle = arc(1.0, radius, -0.5, PI + 0.5, tol);
    // The test for crossing the axis accepts it, and then its torus reaches it.
    assert_reaches_the_axis(&circle, tol, 1.0 - radius);
    let clear = arc(1.0, 1.0 - 2.0 * lin, -0.5, PI + 0.5, tol);
    assert_eq!(kind(&rev_circle(&clear, tol).unwrap()), "Torus");
    let spline = NurbsCurve::from_circle(&circle).unwrap();
    assert_eq!(spline.control_points().len(), 7);
    let least = spline
        .control_points()
        .iter()
        .map(|q| q.x)
        .fold(f64::INFINITY, f64::min);
    assert!(least < -0.27 && least > -0.28, "{least}");
    assert_eq!(
        revolve_spline(&spline, origin(), z(), 1.0, tol).unwrap_err(),
        ConstructError::ProfileCrossesAxis
    );
    // The same arc with the exact minimum at -linear is refused as a circle.
    let circle = arc(1.0, 1.0 + lin, -0.5, PI + 0.5, tol);
    assert_eq!(
        rev_circle(&circle, tol).unwrap_err(),
        ConstructError::ProfileCrossesAxis
    );
    // Without the interior minimum in the domain, the ends decide.
    let circle = arc(1.0, radius, 0.0, 1.0, tol);
    assert_eq!(kind(&rev_circle(&circle, tol).unwrap()), "Torus");
}

#[test]
fn an_arc_with_its_ends_on_the_axis_has_both_sides_collapsed() {
    // Centre on the axis, radius 1, a half circle from the axis to the axis:
    // x = cos(+-pi/2) is 6e-17 at both ends.
    let circle = arc(0.0, 1.0, -FRAC_PI_2, FRAC_PI_2, tolerance());
    let revolution = rev_circle(&circle, tolerance()).unwrap();
    assert_eq!(kind(&revolution), "Sphere");
    assert!(revolution.collapsed.v_start && revolution.collapsed.v_end);
    let spline = NurbsCurve::from_circle(&circle).unwrap();
    let spline = revolve_spline(&spline, origin(), z(), 1.0, tolerance()).unwrap();
    assert_eq!(kind(&spline), "Spline");
    assert_eq!(spline.collapsed, revolution.collapsed);
}

// The errors only these two meet

#[test]
fn a_circle_too_large_to_make_a_spline_gives_overflow_after_the_angle_is_checked() {
    // The corners of the quarter-turn arc lie sqrt(2) radii out: 2.1e308.
    let huge = Circle::new(
        frame(origin(), v(0.0, 1.0, 0.0), v(1.0, 0.0, 0.0)),
        1.5e308,
        range(0.0, FRAC_PI_2),
        tolerance(),
    )
    .unwrap();
    assert_eq!(
        rev_circle(&huge, tolerance()).unwrap_err(),
        ConstructError::Nurbs(NurbsError::Overflow)
    );
    match revolve_circle(&huge, origin(), z(), f64::NAN, tolerance()).unwrap_err() {
        ConstructError::InvalidAngle { angle } => assert!(angle.is_nan()),
        other => panic!("{other:?}"),
    }
    assert_eq!(
        revolve_circle(&huge, origin(), z(), next_up(TAU), tolerance()).unwrap_err(),
        geo_err(GeometryError::ExceedsFullTurn {
            domain: range(0.0, next_up(TAU))
        })
    );
}

#[test]
fn a_cone_whose_line_runs_past_the_largest_knot_is_refused_and_one_ending_there_is_not() {
    // From the axis, along (1, 0, 1): a slanted line, so a cone.
    let to = |end: f64| {
        revolve_line(
            &Line::new(origin(), v(1.0, 0.0, 1.0), range(0.0, end), tolerance()).unwrap(),
            origin(),
            z(),
            1.0,
            tolerance(),
        )
    };
    let revolution = to(MAX_KNOT).unwrap();
    assert_eq!(kind(&revolution), "Cone");
    assert!(revolution.collapsed.v_start && !revolution.collapsed.v_end);
    assert!(matches!(
        to(next_up(MAX_KNOT)).unwrap_err(),
        ConstructError::Nurbs(NurbsError::KnotOutOfRange { .. })
    ));
    assert!(matches!(
        to(2.0 * MAX_KNOT).unwrap_err(),
        ConstructError::Nurbs(NurbsError::KnotOutOfRange { .. })
    ));
}

#[test]
fn a_sweep_that_is_too_small_is_reported_before_the_knot_that_is_too_large() {
    // From the axis along (1e-10, 0, 1): 1e-10 rad off parallel, over the
    // 1e-11 tolerance, so a cone. Over 2e6 mm the radius reaches only 2e-4.
    let line = Line::new(origin(), v(1e-10, 0.0, 1.0), range(0.0, 2e6), tolerance()).unwrap();
    match revolve_line(&line, origin(), z(), 1e-3, tolerance()).unwrap_err() {
        ConstructError::Geometry(GeometryError::ExtentBelowTolerance { extent }) => {
            assert_near(extent, 2e-7, 1e-12, "extent");
        }
        other => panic!("{other:?}"),
    }
    // With a sweep that is long enough, the knot is what fails.
    assert!(matches!(
        revolve_line(&line, origin(), z(), 1.0, tolerance()).unwrap_err(),
        ConstructError::Nurbs(NurbsError::KnotOutOfRange { .. })
    ));
}

#[test]
fn the_axis_and_the_angle_are_checked_before_the_line() {
    let line = nearly_along(0.0, 1.0);
    assert_eq!(
        revolve_line(&line, origin(), v(0.0, 0.0, 0.0), f64::NAN, tolerance()).unwrap_err(),
        geo_err(GeometryError::InvalidDirection)
    );
    assert_eq!(
        revolve_line(&line, p(f64::NAN, 0.0, 0.0), z(), 1.0, tolerance()).unwrap_err(),
        geo_err(GeometryError::NonFinitePoint)
    );
    // On the axis, and a bad angle: the angle first.
    let on_axis = line_with(origin(), z(), 1.0, tolerance());
    assert_eq!(
        rev_line(&on_axis, 0.0).unwrap_err(),
        ConstructError::InvalidAngle { angle: 0.0 }
    );
    assert_eq!(
        rev_line(&on_axis, 1.0).unwrap_err(),
        ConstructError::ProfileOnAxis
    );
    // Out of the plane and on the far side: the plane first. The end of the
    // line from (2, 0, 0) along (-1, 1, 0) is the farthest point, and the plane
    // through it and the axis does not hold the start, which is also at
    // x < 0 along that plane's x axis.
    let line = line_with(p(2.0, 0.0, 0.0), v(-1.0, 1.0, 0.0), 6.0, tolerance());
    assert_eq!(
        rev_line(&line, 1.0).unwrap_err(),
        ConstructError::ProfileNotInAxisPlane
    );
}

// RevolutionMap::apply on the analytic kinds

#[test]
fn the_map_of_a_cylinder_a_plane_and_a_cone_takes_zero_to_the_turn_and_no_more() {
    let along = line_with(p(1.0, 0.0, 0.0), z(), 3.0, tolerance());
    let across = radial();
    let slanted = line_with(p(1.0, 0.0, 0.0), v(1.0, 0.0, 1.0), 3.0, tolerance());
    for (line, expected) in [(&along, "Cylinder"), (&across, "Plane"), (&slanted, "Cone")] {
        for turn in [1.0, PI, TAU] {
            let revolution = rev_line(line, turn).unwrap();
            assert_eq!(kind(&revolution), expected);
            let map = revolution.map;
            assert!(map.apply(0.5, 0.0).is_ok(), "{expected}, {turn}");
            assert!(map.apply(0.5, turn).is_ok(), "{expected}, {turn}");
            let below = -f64::from_bits(1);
            for angle in [below, next_up(turn), f64::INFINITY, f64::NEG_INFINITY] {
                assert_eq!(
                    map.apply(0.5, angle),
                    Err(geo_err(GeometryError::ParameterOutOfDomain {
                        parameter: angle,
                        domain: range(0.0, turn)
                    })),
                    "{expected}, turn {turn}, angle {angle:e}"
                );
            }
            match map.apply(0.5, f64::NAN) {
                Err(ConstructError::Geometry(GeometryError::ParameterOutOfDomain {
                    parameter,
                    domain,
                })) => {
                    assert!(parameter.is_nan(), "{expected}");
                    assert_eq!(domain, range(0.0, turn), "{expected}");
                }
                other => panic!("{expected}: {other:?}"),
            }
        }
    }
    // A cylinder keeps the angle: u at the turn is the turn.
    let revolution = rev_line(&along, 2.5).unwrap();
    assert_eq!(revolution.map.apply(1.0, 2.5).unwrap().0, 2.5);
    assert_eq!(revolution.map.apply(1.0, 0.0).unwrap().0, 0.0);
}
