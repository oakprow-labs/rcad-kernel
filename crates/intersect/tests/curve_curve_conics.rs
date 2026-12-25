//! Circles, arcs and ellipses with each other, on the plane `z = 0`. Where two
//! circles meet follows from their radii and the distance of their centres
//! alone.

use crate::curve_curve_support::{
    arc, binary, can, circle, floor, only_overlaps, only_points, oval, round, solve,
};
use crate::curve_roots::{BINARY, JUST_OVER, JUST_UNDER};
use crate::fixtures::{frame, range, tol};
use geometry::{Circle, Curve, Ellipse, Surface};
use intersect::Contact::{Tangent, Transversal};
use intersect::{IntersectError, intersect_curve_curve};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

fn nothing(a: &dyn Curve, b: &dyn Curve) {
    let result = solve(a, b, &floor(), binary());
    assert!(result.is_empty(), "{result:?}");
}

#[test]
fn two_circles_cross_where_the_radical_line_says() {
    let result = solve(
        &round(0.0, 0.0, 5.0),
        &round(8.0, 0.0, 5.0),
        &floor(),
        binary(),
    );
    let up = 3f64.atan2(4.0);
    only_points(
        &result,
        &[(up, PI - up, Transversal), (TAU - up, PI + up, Transversal)],
    );
}

#[test]
fn circles_outside_each_other_touch_under_the_tolerance() {
    let first = round(0.0, 0.0, 8.0);
    let at = |gap: f64| round(11.0 + gap, 0.0, 3.0);
    for gap in [0.0, JUST_UNDER, -JUST_UNDER] {
        let result = solve(&first, &at(gap), &floor(), binary());
        only_points(&result, &[(0.0, PI, Tangent)]);
    }
    nothing(&first, &at(BINARY));
    nothing(&first, &at(JUST_OVER));
    let result = solve(&first, &at(-JUST_OVER), &floor(), binary());
    assert_eq!(result.points().len(), 2, "{result:?}");
    assert!(result.points().iter().all(|p| p.contact == Transversal));
}

#[test]
fn a_circle_inside_another_touches_it_under_the_tolerance() {
    let outer = round(0.0, 0.0, 8.0);
    let at = |gap: f64| round(5.0 - gap, 0.0, 3.0);
    for gap in [0.0, JUST_UNDER, -JUST_UNDER] {
        let result = solve(&outer, &at(gap), &floor(), binary());
        only_points(&result, &[(0.0, 0.0, Tangent)]);
    }
    nothing(&outer, &at(BINARY));
    nothing(&outer, &at(JUST_OVER));
    let result = solve(&outer, &at(-JUST_OVER), &floor(), binary());
    assert_eq!(result.points().len(), 2, "{result:?}");
}

#[test]
fn circles_that_differ_by_less_than_the_tolerance_run_together() {
    let first = round(0.0, 0.0, 8.0);
    for second in [
        round(0.0, 0.0, 8.0),
        round(0.0, 0.0, 8.0 + JUST_UNDER),
        round(0.0, 0.0, 8.0 - JUST_UNDER),
        round(JUST_UNDER, 0.0, 8.0),
    ] {
        let result = solve(&first, &second, &floor(), binary());
        only_overlaps(&result, &[((0.0, TAU), (0.0, TAU), true)]);
    }
    nothing(&first, &round(0.0, 0.0, 8.0 + JUST_OVER));
}

#[test]
fn near_equal_circles_cross_twice() {
    let result = solve(
        &round(0.0, 0.0, 8.0),
        &round(2.0 * BINARY, 0.0, 8.0),
        &floor(),
        binary(),
    );
    let t = (BINARY / 8.0).acos();
    only_points(
        &result,
        &[(t, PI - t, Transversal), (TAU - t, PI + t, Transversal)],
    );
}

#[test]
fn arcs_of_one_circle_share_the_angles_both_cover() {
    let result = solve(
        &arc(0.0, PI),
        &arc(FRAC_PI_2, 3.0 * FRAC_PI_2),
        &floor(),
        binary(),
    );
    only_overlaps(&result, &[((FRAC_PI_2, PI), (FRAC_PI_2, PI), true)]);
}

#[test]
fn two_arcs_can_share_two_stretches() {
    let first = arc(0.0, 3.0 * FRAC_PI_2);
    let second = arc(PI, 5.0 * FRAC_PI_2);
    let result = solve(&first, &second, &floor(), binary());
    only_overlaps(
        &result,
        &[
            ((0.0, FRAC_PI_2), (TAU, 5.0 * FRAC_PI_2), true),
            ((PI, 3.0 * FRAC_PI_2), (PI, 3.0 * FRAC_PI_2), true),
        ],
    );
}

#[test]
fn arcs_end_to_end_meet_once_at_each_joint() {
    let result = solve(
        &arc(0.0, FRAC_PI_2),
        &arc(FRAC_PI_2, PI),
        &floor(),
        binary(),
    );
    only_points(&result, &[(FRAC_PI_2, FRAC_PI_2, Tangent)]);
    let result = solve(&arc(0.0, PI), &arc(PI, TAU), &floor(), binary());
    only_points(&result, &[(0.0, TAU, Tangent), (PI, PI, Tangent)]);
}

#[test]
fn a_shared_arc_as_long_as_the_tolerance_is_a_stretch() {
    let first = arc(0.0, PI);
    let angle = BINARY / 8.0;
    let from = PI - 1.01 * angle;
    let result = solve(&first, &arc(from, TAU), &floor(), binary());
    let joint = &[(0.0, TAU, Tangent)];
    crate::curve_curve_support::expect_points(&result, joint);
    crate::curve_curve_support::expect_overlaps(&result, &[((from, PI), (from, PI), true)]);

    let from = PI - 0.99 * angle;
    let result = solve(&first, &arc(from, TAU), &floor(), binary());
    assert!(result.overlaps().is_empty(), "{result:?}");
    assert_eq!(result.points().len(), 2, "{result:?}");
}

#[test]
fn whole_circles_are_split_at_both_seams() {
    let first = round(0.0, 0.0, 8.0);
    let turned = circle([0.0; 3], [0.0, 1.0, 0.0], 8.0, (0.0, TAU));
    let result = solve(&first, &turned, &floor(), binary());
    let quarter = FRAC_PI_2;
    only_overlaps(
        &result,
        &[
            ((0.0, quarter), (3.0 * quarter, TAU), true),
            ((quarter, TAU), (0.0, 3.0 * quarter), true),
        ],
    );
}

#[test]
fn a_circle_turned_over_runs_the_other_way() {
    let first = round(0.0, 0.0, 8.0);
    let under = frame([0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    let second = Circle::new(under, 8.0, range(0.0, TAU), tol()).unwrap();
    let result = solve(&first, &second, &floor(), binary());
    only_overlaps(&result, &[((0.0, TAU), (0.0, TAU), false)]);
}

#[test]
fn a_turn_a_few_ulps_short_runs_along_the_whole_circle() {
    for short in [4.0, 64.0] {
        let turn = TAU - short * f64::EPSILON;
        let result = solve(&arc(0.0, turn), &round(0.0, 0.0, 8.0), &floor(), binary());
        only_overlaps(&result, &[((0.0, turn), (0.0, turn), true)]);
    }
}

#[test]
fn an_ellipse_given_with_its_axes_swapped_is_the_same_ellipse() {
    let first = oval([1.0, 0.0, 0.0], 8.0, 4.0);
    let second = oval([0.0, 1.0, 0.0], 4.0, 8.0);
    let result = solve(&first, &second, &floor(), binary());
    let quarter = FRAC_PI_2;
    only_overlaps(
        &result,
        &[
            ((0.0, quarter), (3.0 * quarter, TAU), true),
            ((quarter, TAU), (0.0, 3.0 * quarter), true),
        ],
    );
}

#[test]
fn ellipses_that_differ_by_less_than_the_tolerance_are_one() {
    let first = oval([1.0, 0.0, 0.0], 8.0, 4.0);
    for second in [
        oval([1.0, 0.0, 0.0], 8.0 + JUST_UNDER, 4.0),
        oval([1.0, 0.0, 0.0], 8.0, 4.0 - JUST_UNDER),
    ] {
        let result = solve(&first, &second, &floor(), binary());
        only_overlaps(&result, &[((0.0, TAU), (0.0, TAU), true)]);
    }
}

#[test]
fn two_different_ellipses_on_a_plane_are_not_solved_yet() {
    let first = oval([1.0, 0.0, 0.0], 8.0, 4.0);
    for second in [
        oval([1.0, 0.0, 0.0], 8.0 + 2.0 * BINARY, 4.0),
        oval([0.0, 1.0, 0.0], 8.0, 4.0),
    ] {
        let result = intersect_curve_curve(&first, &second, &floor(), binary());
        assert_eq!(result.unwrap_err(), IntersectError::UnsupportedCurve);
    }
}

#[test]
fn a_circle_and_a_near_circle_run_together() {
    let near = oval([1.0, 0.0, 0.0], 8.0, 8.0 + JUST_UNDER);
    let result = solve(&round(0.0, 0.0, 8.0), &near, &floor(), binary());
    only_overlaps(&result, &[((0.0, TAU), (0.0, TAU), true)]);
}

#[test]
fn a_circle_and_an_ellipse_that_is_longer_one_way_touch_twice() {
    let long = oval([1.0, 0.0, 0.0], 8.0, 8.0 + 2.0 * BINARY);
    let result = solve(&round(0.0, 0.0, 8.0), &long, &floor(), binary());
    only_points(&result, &[(0.0, 0.0, Tangent), (PI, PI, Tangent)]);
}

#[test]
fn a_circle_and_a_near_circle_cross_four_times() {
    let (a, b) = (8.0 - 2.0 * BINARY, 8.0 + 2.0 * BINARY);
    let near = oval([1.0, 0.0, 0.0], a, b);
    let result = solve(&round(0.0, 0.0, 8.0), &near, &floor(), binary());
    let cos2 = (1.0 / 64.0 - 1.0 / (b * b)) / (1.0 / (a * a) - 1.0 / (b * b));
    let angle = cos2.sqrt().acos();
    let expected: Vec<_> = [angle, PI - angle, PI + angle, TAU - angle]
        .into_iter()
        .map(|t| {
            let (x, y) = (8.0 * t.cos(), 8.0 * t.sin());
            let u = (y / b).atan2(x / a).rem_euclid(TAU);
            (t, u, Transversal)
        })
        .collect();
    only_points(&result, &expected);
}

#[test]
fn arcs_of_one_ellipse_share_what_both_cover_whichever_axes_they_are_written_with() {
    let on = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let turned = frame([0.0; 3], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    let first = Ellipse::new(on, 8.0, 4.0, range(0.0, PI), tol()).unwrap();
    // Its angle 0 is the first one's quarter turn.
    let second = Ellipse::new(turned, 4.0, 8.0, range(0.0, PI), tol()).unwrap();
    let result = solve(&first, &second, &floor(), binary());
    only_overlaps(&result, &[((FRAC_PI_2, PI), (0.0, FRAC_PI_2), true)]);
}

/// Two circles of radius 8 about the z axis, each less than the tolerance from
/// the floor and from the cylinder of radius 8, and 0.8 of it apart both
/// sideways and in height: the distance between them is what both add up to.
fn askew(rise: f64, domain: (f64, f64)) -> (Circle, Circle) {
    let at = |side: f64| {
        let centre = [0.4 * side * BINARY, 0.0, 0.5 * side * rise * BINARY];
        circle(centre, [1.0, 0.0, 0.0], 8.0, domain)
    };
    (at(-1.0), at(1.0))
}

#[test]
fn circles_apart_sideways_and_in_height_meet_only_where_both_together_are_within_it() {
    // Sideways alone they are within the tolerance all the way round, but with
    // the height only near a quarter turn from the offset.
    let (low, high) = askew(0.8, (0.0, TAU));
    let t = (0.4 * BINARY / 8.0).acos();
    let u = PI - t;
    for on in [&floor() as &dyn Surface, &can()] {
        let result = solve(&low, &high, on, binary());
        only_points(
            &result,
            &[(t, u, Transversal), (TAU - t, TAU - u, Transversal)],
        );
    }
}

#[test]
fn arcs_within_it_at_their_ends_and_middle_but_not_between_do_not_run_together() {
    // The middle, at 0.3 of a half turn, and both ends are within the
    // tolerance, but at angle 0 the arcs are 1.06 of it apart.
    let (start, end) = (-0.2 * PI, 0.8 * PI);
    let (low, high) = askew(0.7, (start, end));
    // Each point is an end of the higher arc and the place of the lower one
    // nearest to it; the lower arc's own ends are past the higher arc's.
    let low_beside = |t: f64| (8.0 * t.sin()).atan2(8.0 * t.cos() + 0.8 * BINARY);
    for on in [&floor() as &dyn Surface, &can()] {
        let result = solve(&low, &high, on, binary());
        only_points(
            &result,
            &[
                (low_beside(start), start, Tangent),
                (low_beside(end), end, Transversal),
            ],
        );
    }
}

#[test]
fn tilted_circles_meet_where_they_are_near_though_not_where_either_is_level() {
    // The radii differ by 0.6 of the tolerance, and the first circle is tilted
    // about the y axis: above the floor by 0.4 of the tolerance at angle pi and
    // by 0.9 at angle 0. It never passes through the floor.
    let tilt = 0.25 * BINARY / 8.0;
    let lift = 0.65 * BINARY;
    let tilted = frame([0.0, 0.0, lift], [-tilt, 0.0, 1.0], [1.0, 0.0, tilt]);
    let high = Circle::new(tilted, 8.0, range(0.0, TAU), tol()).unwrap();
    let inner = round(0.0, 0.0, 8.0 - 0.6 * BINARY);
    let result = solve(&high, &inner, &floor(), binary());
    assert_eq!(result.points().len(), 1, "{result:?}");
    assert!(result.overlaps().is_empty(), "{result:?}");
    let point = &result.points()[0];
    // The distance is flat at its least, so the place is not sharp.
    assert!((point.parameter_first - PI).abs() < 1e-3, "{result:?}");
    assert!((point.parameter_second - PI).abs() < 1e-3, "{result:?}");
    assert_eq!(point.contact, Tangent);
}
