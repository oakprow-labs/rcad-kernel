//! Rulings, circles and ellipses on the cylinder of radius 8 about the z axis.
//! An ellipse here is the points at height `height + slope * x`, so where two
//! of them meet is where their heights agree.

use crate::curve_curve_support::{
    binary, can, circle, cut, only_overlaps, only_points, segment, solve,
};
use crate::curve_roots::{BINARY, JUST_OVER, JUST_UNDER};
use crate::fixtures::{frame, tol};
use geometry::{Circle, Curve, Ellipse, Line, ParameterRange};
use rcad_intersect::Contact::{Tangent, Transversal};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

/// The ruling at `angle`, from height `from` to height `to`.
fn ruling(angle: f64, from: f64, to: f64) -> Line {
    let (sin, cos) = angle.sin_cos();
    segment([8.0 * cos, 8.0 * sin, from], [8.0 * cos, 8.0 * sin, to])
}

fn ring(height: f64) -> Circle {
    circle([0.0, 0.0, height], [1.0, 0.0, 0.0], 8.0, (0.0, TAU))
}

fn nothing(a: &dyn Curve, b: &dyn Curve) {
    let result = solve(a, b, &can(), binary());
    assert!(result.is_empty(), "{result:?}");
}

#[test]
fn a_ruling_crosses_a_circle() {
    let result = solve(&ruling(0.0, 0.0, 10.0), &ring(4.0), &can(), binary());
    only_points(&result, &[(4.0, 0.0, Transversal)]);
    let result = solve(
        &ruling(0.0, 0.0, 4.0 - JUST_UNDER),
        &ring(4.0),
        &can(),
        binary(),
    );
    only_points(&result, &[(4.0 - JUST_UNDER, 0.0, Transversal)]);
    nothing(&ruling(0.0, 0.0, 4.0 - BINARY), &ring(4.0));
}

#[test]
fn a_ruling_crosses_an_ellipse_where_its_height_says() {
    let result = solve(
        &ruling(FRAC_PI_2, 0.0, 10.0),
        &cut(4.0, 0.5),
        &can(),
        binary(),
    );
    only_points(&result, &[(4.0, FRAC_PI_2, Transversal)]);
    let result = solve(&ruling(0.0, 0.0, 10.0), &cut(4.0, 0.5), &can(), binary());
    only_points(&result, &[(8.0, 0.0, Transversal)]);
}

#[test]
fn one_ruling_runs_along_itself_and_not_along_another() {
    let base = ruling(0.0, 3.0, 20.0);
    let result = solve(&base, &ruling(0.0, -4.0, 10.0), &can(), binary());
    only_overlaps(&result, &[((0.0, 7.0), (7.0, 14.0), true)]);
    let apart = |chord: f64| ruling(2.0 * (chord / 16.0).asin(), 3.0, 20.0);
    let result = solve(&base, &apart(JUST_UNDER), &can(), binary());
    only_overlaps(&result, &[((0.0, 17.0), (0.0, 17.0), true)]);
    nothing(&base, &apart(JUST_OVER));
    nothing(&base, &ruling(PI, 3.0, 20.0));
    nothing(&base, &ruling(1.0, 3.0, 20.0));
}

#[test]
fn circles_run_together_under_the_tolerance() {
    let result = solve(&ring(4.0), &ring(4.0 + JUST_UNDER), &can(), binary());
    only_overlaps(&result, &[((0.0, TAU), (0.0, TAU), true)]);
    nothing(&ring(4.0), &ring(4.0 + BINARY));
    nothing(&ring(4.0), &ring(4.0 + JUST_OVER));
    nothing(&ring(4.0), &ring(9.0));
}

#[test]
fn two_ellipses_cross_at_two_points() {
    let result = solve(&cut(4.0, 0.5), &cut(4.0, -0.5), &can(), binary());
    only_points(
        &result,
        &[
            (FRAC_PI_2, FRAC_PI_2, Transversal),
            (3.0 * FRAC_PI_2, 3.0 * FRAC_PI_2, Transversal),
        ],
    );
}

#[test]
fn an_ellipse_touches_a_circle_under_the_tolerance() {
    let slanted = cut(4.0, 0.5);
    for gap in [0.0, JUST_UNDER, -JUST_UNDER] {
        let result = solve(&slanted, &ring(8.0 + gap), &can(), binary());
        only_points(&result, &[(0.0, 0.0, Tangent)]);
    }
    nothing(&slanted, &ring(8.0 + JUST_OVER));
    let result = solve(&slanted, &ring(8.0 - JUST_OVER), &can(), binary());
    let t = ((4.0 - JUST_OVER) / 4.0).acos();
    only_points(
        &result,
        &[(t, t, Transversal), (TAU - t, TAU - t, Transversal)],
    );
}

#[test]
fn two_ellipses_touch_where_their_heights_and_slopes_agree() {
    let result = solve(&cut(4.0, 0.5), &cut(6.0, 0.25), &can(), binary());
    only_points(&result, &[(0.0, 0.0, Tangent)]);
    nothing(&cut(4.0, 0.5), &cut(6.0 + 2.0 * BINARY, 0.25));
}

#[test]
fn an_ellipse_runs_along_itself() {
    let result = solve(&cut(4.0, 0.5), &cut(4.0, 0.5), &can(), binary());
    only_overlaps(&result, &[((0.0, TAU), (0.0, TAU), true)]);
}

#[test]
fn ellipses_moved_along_the_axis_by_less_than_the_tolerance_are_one() {
    let result = solve(
        &cut(4.0, 0.5),
        &cut(4.0 + JUST_UNDER, 0.5),
        &can(),
        binary(),
    );
    only_overlaps(&result, &[((0.0, TAU), (0.0, TAU), true)]);
}

/// Moved along the axis by `rise`, a section of slope 0.5 is about
/// `rise / sqrt(1 + 0.25 sin^2 t)` from where it was: over the tolerance at
/// angles 0 and pi, and nearest, within it, a quarter turn from them. There the
/// curves fall at 0.5 across the gap, so the two nearest points are aside along
/// the circle of the cylinder by `rise * 0.5 / 1.25` in all, half to each.
#[test]
fn ellipses_that_are_within_the_tolerance_in_parts_touch_in_each() {
    let rise = 1.05 * BINARY;
    let (low, near) = (cut(4.0, 0.5), cut(4.0 + rise, 0.5));
    let apart = |t: f64| {
        let p = low.evaluate(t).unwrap();
        (-1000..=1000)
            .map(|i| (t + f64::from(i) * 1e-6).rem_euclid(TAU))
            .map(|u| near.evaluate(u).unwrap() - p)
            .map(|d| d.length())
            .fold(f64::INFINITY, f64::min)
    };
    assert!(apart(0.0) > BINARY && apart(PI) > BINARY);
    assert!(apart(FRAC_PI_2) < BINARY && apart(3.0 * FRAC_PI_2) < BINARY);
    let result = solve(&low, &near, &can(), binary());
    let aside = 0.5 * rise * 0.5 / 1.25 / 8.0;
    only_points(
        &result,
        &[
            (FRAC_PI_2 - aside, FRAC_PI_2 + aside, Tangent),
            (3.0 * FRAC_PI_2 + aside, 3.0 * FRAC_PI_2 - aside, Tangent),
        ],
    );
    nothing(&cut(4.0, 0.5), &cut(4.0 + 1.2 * BINARY, 0.5));
}

/// Both circles are within the tolerance of the cylinder, and in one plane,
/// but their centres are further than it apart, to opposite sides.
#[test]
fn coplanar_circles_off_centre_cross_on_a_cylinder() {
    let at = |x: f64| circle([x, 0.0, 4.0], [1.0, 0.0, 0.0], 8.0, (0.0, TAU));
    let off = 0.75 * BINARY;
    let result = solve(&at(off), &at(-off), &can(), binary());
    let t = (-off / 8.0).acos();
    let u = (off / 8.0).acos();
    only_points(
        &result,
        &[(t, u, Transversal), (TAU - t, TAU - u, Transversal)],
    );
}

/// Two circles 0.9 of the tolerance apart in radius, one of them tilted. While
/// that keeps to the plane of the level one, the two cross as in one plane,
/// where their radii agree, and so nowhere. Once it leaves the plane they cross
/// where their heights agree.
#[test]
fn circles_that_keep_to_one_plane_cross_where_their_radii_agree() {
    let level = circle([0.0; 3], [1.0, 0.0, 0.0], 8.0, (0.0, TAU));
    for (rise, contact) in [
        (0.95 * BINARY, Tangent),
        (JUST_UNDER, Tangent),
        (JUST_OVER, Transversal),
        (1.05 * BINARY, Transversal),
    ] {
        let radius = 8.0 + 0.9 * BINARY;
        let slope = rise / radius;
        let f = frame([0.0; 3], [-slope, 0.0, 1.0], [1.0, 0.0, slope]);
        let tilted = Circle::new(f, radius, ParameterRange::FULL_TURN, tol()).unwrap();
        let result = solve(&level, &tilted, &can(), binary());
        assert!(result.overlaps().is_empty(), "{result:?}");
        assert_eq!(result.points().len(), 2, "{result:?}");
        for (p, quarters) in result.points().iter().zip([1.0, 3.0]) {
            // About a touch they are so nearly level that rounding moves the
            // nearest place by some 2e-6.
            for t in [p.parameter_first, p.parameter_second] {
                assert!((t - quarters * FRAC_PI_2).abs() < 1e-4, "{result:?}");
            }
            assert_eq!(p.contact, contact, "{result:?}");
        }
    }
}

/// The angle where the ellipse `cut(BINARY, 1.99 * BINARY / 8.0)` passes
/// through the plane `z = 0`: it dips 0.99 of the tolerance below it at angle
/// pi, and is three tolerances above it at angle 0.
fn dip() -> (f64, [(f64, f64, rcad_intersect::Contact); 2]) {
    let slope = 1.99 * BINARY / 8.0;
    let t = (-1.0 / 1.99_f64).acos();
    (
        slope,
        [(t, t, Transversal), (TAU - t, TAU - t, Transversal)],
    )
}

#[test]
fn an_ellipse_that_dips_just_under_a_ring_of_another_radius_meets_it_where_it_passes() {
    // At the bottom of the dip the radii and the height together are more than
    // the tolerance apart.
    let (slope, expected) = dip();
    let wide = circle([0.0; 3], [1.0, 0.0, 0.0], 8.0 + 0.4 * BINARY, (0.0, TAU));
    let result = solve(&cut(BINARY, slope), &wide, &can(), binary());
    only_points(&result, &expected);
}

#[test]
fn ellipses_that_cross_shallowly_off_the_cylinder_meet_where_they_pass() {
    // The second is tilted and 0.5 of the tolerance outside the cylinder. At
    // the same angle the first is `1 + 1.9 cos` of it, times the tolerance,
    // higher. At the deepest it is lower by less than the tolerance, but
    // further than it from the ellipse.
    let under = cut(0.0, 0.2);
    let scale = 1.0 + 0.5 * BINARY / 8.0;
    let wide = Ellipse::new(
        *under.frame(),
        under.x_radius() * scale,
        under.y_radius() * scale,
        ParameterRange::FULL_TURN,
        tol(),
    )
    .unwrap();
    let over = cut(BINARY, 0.2 + 2.0 * BINARY / 8.0);
    let result = solve(&over, &wide, &can(), binary());
    assert_eq!(result.points().len(), 2, "{result:?}");
    let crossing = (-1.0 / 1.9_f64).acos();
    for (p, angle) in result.points().iter().zip([crossing, TAU - crossing]) {
        assert!((p.parameter_first - angle).abs() < 0.01, "{result:?}");
        assert_eq!(p.contact, Transversal, "{result:?}");
    }
}
