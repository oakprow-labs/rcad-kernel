//! Rulings, circles and ellipses on the cylinder of radius 8 about the z axis.
//! An ellipse here is the points at height `height + slope * x`, so where two
//! of them meet is where their heights agree.

use crate::curve_curve_support::{
    binary, can, circle, cut, only_overlaps, only_points, segment, solve,
};
use crate::curve_roots::{BINARY, JUST_OVER, JUST_UNDER};
use geometry::{Circle, Curve, Line};
use intersect::Contact::{Tangent, Transversal};
use intersect::{IntersectError, intersect_curve_curve};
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

/// Apart by less than the tolerance square to their planes, and by more along
/// the axis: they are within it on some of the way only.
#[test]
fn ellipses_that_are_within_the_tolerance_in_parts_are_not_solved() {
    let near = cut(4.0 + 1.05 * BINARY, 0.5);
    let result = intersect_curve_curve(&cut(4.0, 0.5), &near, &can(), binary());
    assert_eq!(result.unwrap_err(), IntersectError::UnsupportedCurve);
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
