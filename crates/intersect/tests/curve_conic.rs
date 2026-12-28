//! Circles and ellipses with a plane. Each root is chosen first and the curve
//! or the plane built through it; the boundaries use a power-of-two tolerance,
//! so that a gap of exactly the tolerance is exact.

use crate::curve_roots::{
    BINARY, JUST_OVER, JUST_UNDER, binary_tol, domain, expect_points, level_plane, plane_through,
    solve,
};
use crate::fixtures::{frame, plane, range, tol};
use geometry::{Circle, Curve, Ellipse, Frame, ParameterRange, Plane};
use numeric::Tolerance;
use rcad_intersect::Contact::{Tangent, Transversal};
use rcad_intersect::CurveSurfaceIntersection;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

fn circle_frame() -> Frame {
    frame([1.0, -2.0, 3.0], [0.3, 0.5, 0.8], [1.0, 0.0, 0.0])
}

fn circle_on(d: ParameterRange) -> Circle {
    Circle::new(circle_frame(), 5.0, d, tol()).unwrap()
}

fn ellipse_on(d: ParameterRange) -> Ellipse {
    Ellipse::new(circle_frame(), 7.0, 3.0, d, tol()).unwrap()
}

/// A plane through the curve's points at `a` and `b` that is not square to
/// the curve's plane, with a tilt that varies from case to case.
fn chord_plane(curve: &dyn Curve, a: f64, b: f64, tilt: f64) -> Plane {
    let z = circle_frame().z_axis();
    let y = circle_frame().y_axis();
    let off = z + y * tilt;
    plane_through(curve.evaluate(a).unwrap(), curve.evaluate(b).unwrap(), off)
}

/// `chord_plane` with a patch wide enough for an ellipse 2000 mm long.
fn wide_chord_plane(curve: &dyn Curve, a: f64, b: f64, tilt: f64) -> Plane {
    let off = circle_frame().z_axis() + circle_frame().y_axis() * tilt;
    let first = curve.evaluate(a).unwrap();
    let chord = curve.evaluate(b).unwrap() - first;
    let f = Frame::new(first, chord.cross(off), chord, tol()).unwrap();
    plane(f, (-5000.0, 5000.0), (-5000.0, 5000.0))
}

const DOMAINS: [(f64, f64); 4] = [
    (0.0, TAU),
    (-PI, PI),
    (4.0 * PI, 6.0 * PI),
    (3.0, 3.0 + TAU),
];

#[test]
fn a_circle_and_an_ellipse_cross_a_plane_at_the_chosen_parameters() {
    for (start, end) in DOMAINS {
        for (fa, fb, tilt) in [(0.1, 0.4, 0.0), (0.2, 0.9, 0.5), (0.45, 0.55, -2.0)] {
            let (a, b) = (start + fa * (end - start), start + fb * (end - start));
            let d = domain(start, end);
            for curve in [&circle_on(d) as &dyn Curve, &ellipse_on(d)] {
                let plane = chord_plane(curve, a, b, tilt);
                let result = solve(curve, &plane, tol());
                expect_points(
                    curve,
                    &plane,
                    &result,
                    tol(),
                    &[(a, Transversal), (b, Transversal)],
                );
            }
        }
    }
}

#[test]
fn an_arc_keeps_only_the_roots_inside_its_domain() {
    let full = domain(0.0, TAU);
    let plane = chord_plane(&circle_on(full), 1.0, 2.5, 0.3);
    let arc = circle_on(domain(0.0, 2.0));
    expect_points(
        &arc,
        &plane,
        &solve(&arc, &plane, tol()),
        tol(),
        &[(1.0, Transversal)],
    );
    let arc = circle_on(domain(1.5, 2.0));
    assert!(solve(&arc, &plane, tol()).is_empty());
    let arc = ellipse_on(domain(0.0, 2.0));
    let plane = chord_plane(&ellipse_on(full), 1.0, 2.5, 0.3);
    expect_points(
        &arc,
        &plane,
        &solve(&arc, &plane, tol()),
        tol(),
        &[(1.0, Transversal)],
    );
}

#[test]
fn a_root_at_the_seam_of_a_whole_circle_is_one_point_at_the_start() {
    let circle = circle_on(domain(0.0, TAU));
    let plane = chord_plane(&circle, 0.0, 1.0, 0.0);
    let result = solve(&circle, &plane, tol());
    expect_points(
        &circle,
        &plane,
        &result,
        tol(),
        &[(0.0, Transversal), (1.0, Transversal)],
    );
}

#[test]
fn a_root_exactly_at_the_end_of_an_arc_is_kept() {
    let arc = circle_on(domain(0.0, 2.0));
    let plane = chord_plane(&arc, 1.0, 2.0, 0.0);
    let result = solve(&arc, &plane, tol());
    expect_points(
        &arc,
        &plane,
        &result,
        tol(),
        &[(1.0, Transversal), (2.0, Transversal)],
    );
    let arc = ellipse_on(domain(0.5, 2.0));
    let plane = chord_plane(&arc, 0.5, 1.0, 0.0);
    let result = solve(&arc, &plane, tol());
    expect_points(
        &arc,
        &plane,
        &result,
        tol(),
        &[(0.5, Transversal), (1.0, Transversal)],
    );
}

/// The circle of radius 1 about the origin in the xz plane, with its normal
/// along +y and `(cos t, 0, -sin t)` at `t`.
fn xz_circle(from: f64, to: f64) -> Circle {
    xz_circle_of(1.0, [0.0; 3], from, to)
}

/// The circle of `radius` about `at`, in the same orientation.
fn xz_circle_of(radius: f64, at: [f64; 3], from: f64, to: f64) -> Circle {
    let f = frame(at, [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    Circle::new(f, radius, range(from, to), tol()).unwrap()
}

/// The plane `z = at.z + height`, a patch of `size` mm each way from `at`.
fn level_plane_at(at: [f64; 3], height: f64, size: f64) -> Plane {
    plane(
        frame(
            [at[0], at[1], at[2] + height],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
        ),
        (-size, size),
        (-size, size),
    )
}

#[test]
fn a_plane_tangent_to_a_circle_or_an_ellipse_touches_it_at_the_chosen_parameter() {
    for t in [0.3, 1.2, 4.0, 5.9] {
        let d = domain(0.0, TAU);
        for curve in [&circle_on(d) as &dyn Curve, &ellipse_on(d)] {
            let at = curve.evaluate(t).unwrap();
            let slope = curve.derivatives(t, 1).unwrap().get(1).unwrap();
            let normal = slope.cross(circle_frame().z_axis());
            let f = Frame::new(at, normal, slope, tol()).unwrap();
            let plane = plane(f, (-50.0, 50.0), (-50.0, 50.0));
            expect_points(
                curve,
                &plane,
                &solve(curve, &plane, tol()),
                tol(),
                &[(t, Tangent)],
            );
        }
    }
}

#[test]
fn a_plane_nearer_than_the_tolerance_to_a_circle_touches_it_once() {
    let t = binary_tol();
    let circle = xz_circle(0.0, TAU);
    for height in [
        1.0,
        1.0 - JUST_UNDER,
        1.0 + JUST_UNDER,
        -1.0,
        -1.0 + JUST_UNDER,
    ] {
        let plane = level_plane(height, 5.0);
        let result = solve(&circle, &plane, t);
        let top = if height > 0.0 { 1.5 * PI } else { FRAC_PI_2 };
        expect_points(&circle, &plane, &result, t, &[(top, Tangent)]);
    }
}

#[test]
fn a_plane_exactly_the_tolerance_inside_a_circle_crosses_it_twice() {
    let t = binary_tol();
    let circle = xz_circle(0.0, TAU);
    let height = 1.0 - BINARY;
    let plane = level_plane(height, 5.0);
    let result = solve(&circle, &plane, t);
    let r = (-height).asin();
    expect_points(
        &circle,
        &plane,
        &result,
        t,
        &[(PI - r, Transversal), (TAU + r, Transversal)],
    );
    let height = 1.0 - JUST_OVER;
    let result = solve(&circle, &level_plane(height, 5.0), t);
    assert_eq!(result.points().len(), 2);
    assert!(result.points().iter().all(|p| p.contact == Transversal));
}

#[test]
fn a_plane_the_tolerance_or_more_outside_a_circle_misses_it() {
    let t = binary_tol();
    let circle = xz_circle(0.0, TAU);
    for height in [1.0 + BINARY, 1.0 + JUST_OVER, 3.0, -1.0 - BINARY] {
        assert!(
            solve(&circle, &level_plane(height, 5.0), t).is_empty(),
            "{height}"
        );
    }
}

#[test]
fn the_end_of_an_arc_the_tolerance_from_the_plane_is_not_a_root() {
    let t = binary_tol();
    let arc = xz_circle(0.0, FRAC_PI_2);
    let height = -1.0 + BINARY;
    let result = solve(&arc, &level_plane(height, 5.0), t);
    let root = (-height).asin();
    expect_points(
        &arc,
        &level_plane(height, 5.0),
        &result,
        t,
        &[(root, Transversal)],
    );
    let height = -1.0 + JUST_UNDER;
    let plane = level_plane(height, 5.0);
    expect_points(
        &arc,
        &plane,
        &solve(&arc, &plane, t),
        t,
        &[(FRAC_PI_2, Tangent)],
    );
    let height = -1.0 + JUST_OVER;
    let plane = level_plane(height, 5.0);
    let root = (-height).asin();
    expect_points(
        &arc,
        &plane,
        &solve(&arc, &plane, t),
        t,
        &[(root, Transversal)],
    );
}

#[test]
fn a_touch_outside_the_arc_is_not_reported() {
    let t = tol();
    let arc = xz_circle(0.0, 1.0);
    assert!(solve(&arc, &level_plane(1.0, 5.0), t).is_empty());
}

#[test]
fn a_circle_in_the_plane_lies_in_it() {
    let circle = Circle::new(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        2.0,
        ParameterRange::FULL_TURN,
        tol(),
    )
    .unwrap();
    let t = binary_tol();
    for height in [0.0, JUST_UNDER, -JUST_UNDER] {
        let result = solve(&circle, &level_plane(height, 5.0), t);
        assert_eq!(result, CurveSurfaceIntersection::lies_in(height.abs()));
    }
    for height in [BINARY, -BINARY, JUST_OVER] {
        assert!(
            solve(&circle, &level_plane(height, 5.0), t).is_empty(),
            "{height}"
        );
    }
}

#[test]
fn a_circle_tilted_by_less_than_the_tolerance_lies_in_the_plane_and_by_more_crosses_it() {
    let t = tol();
    let circle = Circle::new(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        1.0,
        ParameterRange::FULL_TURN,
        t,
    )
    .unwrap();
    let tilted = |rise: f64| {
        let f = frame([0.0; 3], [0.0, -rise, 1.0], [1.0, 0.0, 0.0]);
        plane(f, (-5.0, 5.0), (-5.0, 5.0))
    };
    let under = tilted(0.99 * t.linear());
    let CurveSurfaceIntersection::LiesIn { deviation, .. } = solve(&circle, &under, t) else {
        panic!("a circle within the tolerance of the plane lies in it");
    };
    assert!((deviation - 0.99 * t.linear()).abs() < 1e-9, "{deviation}");
    let over = tilted(1.01 * t.linear());
    let result = solve(&circle, &over, t);
    expect_points(
        &circle,
        &over,
        &result,
        t,
        &[(0.0, Transversal), (PI, Transversal)],
    );
}

#[test]
fn an_ellipse_in_the_plane_lies_in_it() {
    let ellipse = Ellipse::new(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        4.0,
        2.0,
        ParameterRange::FULL_TURN,
        tol(),
    )
    .unwrap();
    let result = solve(&ellipse, &level_plane(0.0, 9.0), tol());
    assert_eq!(result, CurveSurfaceIntersection::lies_in(0.0));
}

#[test]
fn a_root_of_a_circle_outside_the_plane_patch_is_dropped() {
    let circle = circle_on(domain(0.0, TAU));
    let full = chord_plane(&circle, 0.5, 2.0, 0.0);
    assert_eq!(solve(&circle, &full, tol()).points().len(), 2);
    let half = 0.5 * (circle.evaluate(2.0).unwrap() - circle.evaluate(0.5).unwrap()).length();
    let small = plane(*full.frame(), (-100.0, half), (-100.0, 100.0));
    let result = solve(&circle, &small, tol());
    expect_points(&circle, &small, &result, tol(), &[(0.5, Transversal)]);
}

#[test]
fn an_end_of_an_arc_under_the_tolerance_from_the_plane_replaces_the_root_beside_it() {
    let t = binary_tol();
    let arc = xz_circle(0.0, FRAC_PI_2);
    let plane = level_plane(-0.5 * BINARY, 5.0);
    expect_points(
        &arc,
        &plane,
        &solve(&arc, &plane, t),
        t,
        &[(0.0, Transversal)],
    );
}

#[test]
fn a_root_past_the_end_of_an_arc_leaves_the_end_a_touch() {
    let t = binary_tol();
    let arc = xz_circle(0.5 * BINARY, FRAC_PI_2);
    let plane = level_plane(0.0, 5.0);
    let result = solve(&arc, &plane, t);
    expect_points(&arc, &plane, &result, t, &[(0.5 * BINARY, Tangent)]);
}

#[test]
fn an_end_keeps_the_roots_beyond_the_stretch_that_stays_within_the_tolerance() {
    let t = binary_tol();
    let circle = xz_circle(0.0, TAU);
    let plane = level_plane(-0.5 * BINARY, 5.0);
    let far = PI - (0.5 * BINARY).asin();
    let result = solve(&circle, &plane, t);
    let expected = [(0.0, Transversal), (far, Transversal)];
    expect_points(&circle, &plane, &result, t, &expected);
}

#[test]
fn a_root_just_before_the_seam_belongs_to_the_one_point_at_the_start_of_a_whole_circle() {
    let t = binary_tol();
    let circle = xz_circle(0.0, TAU);
    let plane = level_plane(0.5 * BINARY, 5.0);
    let far = PI + (0.5 * BINARY).asin();
    let result = solve(&circle, &plane, t);
    let expected = [(0.0, Transversal), (far, Transversal)];
    expect_points(&circle, &plane, &result, t, &expected);
}

#[test]
fn a_dip_into_a_circle_of_a_million_millimetres_radius_is_one_touch_until_the_tolerance() {
    let radius = 1048576.0;
    let t = Tolerance::new(1.0 / 131072.0, 1e-11).unwrap();
    let circle = xz_circle_of(radius, [0.0; 3], 0.0, TAU);
    let reach = t.linear();
    let plane = level_plane(reach - radius, 10.0);
    let half = (1.0 - reach / radius).acos();
    let expected = [
        (FRAC_PI_2 - half, Transversal),
        (FRAC_PI_2 + half, Transversal),
    ];
    expect_points(&circle, &plane, &solve(&circle, &plane, t), t, &expected);
    for reach in [reach - 1.0 / 134217728.0, 0.0] {
        let plane = level_plane(reach - radius, 10.0);
        let result = solve(&circle, &plane, t);
        expect_points(&circle, &plane, &result, t, &[(FRAC_PI_2, Tangent)]);
    }
}

#[test]
fn the_boundaries_hold_a_million_millimetres_from_the_origin() {
    let t = binary_tol();
    for at in [[0.0; 3], [1e6; 3], [-1e6, 1e6, 0.0]] {
        let circle = xz_circle_of(1.0, at, 0.0, TAU);
        for height in [1.0, 1.0 - JUST_UNDER, 1.0 + JUST_UNDER, -1.0 + JUST_UNDER] {
            let plane = level_plane_at(at, height, 5.0);
            let top = if height > 0.0 { 1.5 * PI } else { FRAC_PI_2 };
            let result = solve(&circle, &plane, t);
            expect_points(&circle, &plane, &result, t, &[(top, Tangent)]);
        }
        let height = 1.0 - BINARY;
        let plane = level_plane_at(at, height, 5.0);
        let r = (-height).asin();
        let expected = [(PI - r, Transversal), (TAU + r, Transversal)];
        expect_points(&circle, &plane, &solve(&circle, &plane, t), t, &expected);
        for height in [1.0 + BINARY, 1.0 + JUST_OVER, -1.0 - BINARY] {
            let plane = level_plane_at(at, height, 5.0);
            assert!(solve(&circle, &plane, t).is_empty(), "{at:?} {height}");
        }
        let flat = Circle::new(
            frame(at, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            2.0,
            ParameterRange::FULL_TURN,
            tol(),
        )
        .unwrap();
        let result = solve(&flat, &level_plane_at(at, JUST_UNDER, 5.0), t);
        assert_eq!(result, CurveSurfaceIntersection::lies_in(JUST_UNDER));
        assert!(solve(&flat, &level_plane_at(at, BINARY, 5.0), t).is_empty());
    }
}

#[test]
fn an_ellipse_with_axes_a_thousand_to_one_crosses_and_touches_where_it_was_built_to() {
    let long = |d: ParameterRange| Ellipse::new(circle_frame(), 1000.0, 1.0, d, tol()).unwrap();
    for (start, end) in DOMAINS {
        let ellipse = long(domain(start, end));
        for (fa, fb, tilt) in [(0.1, 0.4, 0.0), (0.2, 0.9, 0.5), (0.45, 0.55, -2.0)] {
            let (a, b) = (start + fa * (end - start), start + fb * (end - start));
            let plane = wide_chord_plane(&ellipse, a, b, tilt);
            let result = solve(&ellipse, &plane, tol());
            let expected = [(a, Transversal), (b, Transversal)];
            expect_points(&ellipse, &plane, &result, tol(), &expected);
        }
    }
    let ellipse = long(domain(0.0, TAU));
    for t in [0.3, 1.2, 4.0, 5.9] {
        let at = ellipse.evaluate(t).unwrap();
        let slope = ellipse.derivatives(t, 1).unwrap().get(1).unwrap();
        let normal = slope.cross(circle_frame().z_axis());
        let f = Frame::new(at, normal, slope, tol()).unwrap();
        let plane = plane(f, (-5000.0, 5000.0), (-5000.0, 5000.0));
        let result = solve(&ellipse, &plane, tol());
        expect_points(&ellipse, &plane, &result, tol(), &[(t, Tangent)]);
    }
}
