//! A segment with a segment, a circle or an ellipse, on the plane `z = 0`. The
//! boundaries use a power-of-two tolerance, so that a gap of exactly the
//! tolerance is exact.

use crate::curve_curve_support::{
    arc, binary, circle, floor, only_overlaps, only_points, oval, round, segment, solve,
};
use crate::curve_roots::{BINARY, JUST_OVER, JUST_UNDER};
use geometry::Curve;
use rcad_intersect::Contact::{Tangent, Transversal};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

fn base() -> geometry::Line {
    segment([0.0; 3], [10.0, 0.0, 0.0])
}

fn across(from: [f64; 2], to: [f64; 2]) -> geometry::Line {
    segment([from[0], from[1], 0.0], [to[0], to[1], 0.0])
}

fn nothing(a: &dyn Curve, b: &dyn Curve) {
    let result = solve(a, b, &floor(), binary());
    assert!(result.is_empty(), "{result:?}");
}

#[test]
fn two_segments_cross_where_chosen() {
    let b = across([4.0, -3.0], [4.0, 5.0]);
    let result = solve(&base(), &b, &floor(), binary());
    only_points(&result, &[(4.0, 3.0, Transversal)]);
}

#[test]
fn segments_that_are_apart_do_not_meet() {
    nothing(&base(), &across([4.0, 1.0], [4.0, 5.0]));
    nothing(&base(), &across([0.0, 1.0], [10.0, 1.0]));
    nothing(&base(), &across([11.0, -3.0], [11.0, 5.0]));
}

#[test]
fn a_segment_that_stops_short_of_another_meets_it_under_the_tolerance() {
    for gap in [0.0, JUST_UNDER, -JUST_UNDER] {
        let b = across([4.0, gap], [4.0, 5.0 + gap]);
        let result = solve(&base(), &b, &floor(), binary());
        only_points(&result, &[(4.0, 0.0, Transversal)]);
    }
    for gap in [BINARY, JUST_OVER] {
        nothing(&base(), &across([4.0, gap], [4.0, 5.0]));
    }
}

#[test]
fn two_segments_that_share_a_corner_meet_there_once() {
    let b = across([10.0, 0.0], [10.0, 5.0]);
    let result = solve(&base(), &b, &floor(), binary());
    only_points(&result, &[(10.0, 0.0, Transversal)]);
}

#[test]
fn a_shallow_crossing_that_leaves_the_band_is_one_crossing() {
    let a = across([-10.0, 0.0], [10.0, 0.0]);
    let b = across([-8.0, -0.125], [8.0, 0.125]);
    let result = solve(&a, &b, &floor(), binary());
    only_points(&result, &[(10.0, 8f64.hypot(0.125), Transversal)]);
}

#[test]
fn segments_a_hair_apart_in_angle_run_together() {
    let a = across([-10.0, 0.0], [10.0, 0.0]);
    let tilt = 1.0 / 16384.0;
    let b = across([-8.0, -tilt], [8.0, tilt]);
    let result = solve(&a, &b, &floor(), binary());
    only_overlaps(&result, &[((2.0, 18.0), (0.0, 16.0), true)]);
}

#[test]
fn segments_on_one_line_share_the_part_both_cover() {
    for (b, stretch) in [
        (
            across([7.0, 0.0], [17.0, 0.0]),
            ((7.0, 10.0), (0.0, 3.0), true),
        ),
        (
            across([17.0, 0.0], [7.0, 0.0]),
            ((7.0, 10.0), (7.0, 10.0), false),
        ),
        (
            across([3.0, 0.0], [5.0, 0.0]),
            ((3.0, 5.0), (0.0, 2.0), true),
        ),
        (
            across([0.0, 0.0], [10.0, 0.0]),
            ((0.0, 10.0), (0.0, 10.0), true),
        ),
    ] {
        let result = solve(&base(), &b, &floor(), binary());
        only_overlaps(&result, &[stretch]);
    }
}

#[test]
fn parallel_segments_run_together_under_the_tolerance() {
    for gap in [JUST_UNDER, -JUST_UNDER] {
        let b = across([7.0, gap], [17.0, gap]);
        let result = solve(&base(), &b, &floor(), binary());
        only_overlaps(&result, &[((7.0, 10.0), (0.0, 3.0), true)]);
    }
    for gap in [BINARY, JUST_OVER] {
        nothing(&base(), &across([7.0, gap], [17.0, gap]));
    }
}

#[test]
fn a_shared_part_as_long_as_the_tolerance_is_a_stretch() {
    for length in [BINARY, JUST_OVER] {
        let from = 10.0 - length;
        let b = across([from, 0.0], [20.0, 0.0]);
        let result = solve(&base(), &b, &floor(), binary());
        only_overlaps(&result, &[((from, 10.0), (0.0, length), true)]);
    }
}

#[test]
fn a_shared_part_shorter_than_the_tolerance_is_one_point() {
    let from = 10.0 - JUST_UNDER;
    let b = across([from, 0.0], [20.0, 0.0]);
    let result = solve(&base(), &b, &floor(), binary());
    assert!(result.overlaps().is_empty(), "{result:?}");
    let [point] = result.points() else {
        panic!("{result:?}");
    };
    assert_eq!(point.contact, Tangent);
    assert!(point.point.x >= from && point.point.x <= 10.0, "{point:?}");
}

#[test]
fn segments_end_to_end_meet_once() {
    for gap in [0.0, JUST_UNDER] {
        let b = across([10.0 + gap, 0.0], [20.0, 0.0]);
        let result = solve(&base(), &b, &floor(), binary());
        only_points(&result, &[(10.0, 0.0, Tangent)]);
    }
    for gap in [BINARY, JUST_OVER] {
        nothing(&base(), &across([10.0 + gap, 0.0], [20.0, 0.0]));
    }
}

/// The line `x = x`, from `y = -10` to `y = 10`.
fn upright(x: f64) -> geometry::Line {
    across([x, -10.0], [x, 10.0])
}

#[test]
fn a_line_crosses_a_circle_twice() {
    let result = solve(&upright(4.0), &round(0.0, 0.0, 8.0), &floor(), binary());
    let half = 48f64.sqrt();
    only_points(
        &result,
        &[
            (10.0 + half, FRAC_PI_2 * 2.0 / 3.0, Transversal),
            (10.0 - half, TAU - FRAC_PI_2 * 2.0 / 3.0, Transversal),
        ],
    );
}

#[test]
fn a_line_touches_a_circle_from_either_side_under_the_tolerance() {
    let circle = round(0.0, 0.0, 8.0);
    for gap in [0.0, JUST_UNDER, -JUST_UNDER] {
        let result = solve(&upright(8.0 + gap), &circle, &floor(), binary());
        only_points(&result, &[(10.0, 0.0, Tangent)]);
    }
    for gap in [BINARY, JUST_OVER] {
        nothing(&upright(8.0 + gap), &circle);
    }
    for gap in [BINARY, JUST_OVER] {
        let result = solve(&upright(8.0 - gap), &circle, &floor(), binary());
        let t = ((8.0 - gap) / 8.0).acos();
        let s = 8.0 * t.sin();
        only_points(
            &result,
            &[(10.0 + s, t, Transversal), (10.0 - s, TAU - t, Transversal)],
        );
    }
}

#[test]
fn a_line_that_ends_at_a_circle_meets_it_under_the_tolerance() {
    let circle = round(0.0, 0.0, 8.0);
    for gap in [0.0, JUST_UNDER] {
        let b = across([2.0, 0.0], [8.0 - gap, 0.0]);
        let result = solve(&b, &circle, &floor(), binary());
        only_points(&result, &[(6.0 - gap, 0.0, Transversal)]);
    }
    for gap in [BINARY, JUST_OVER] {
        nothing(&across([2.0, 0.0], [8.0 - gap, 0.0]), &circle);
    }
}

#[test]
fn an_arc_keeps_only_the_meetings_on_it() {
    let left = arc(FRAC_PI_2, PI + FRAC_PI_2);
    nothing(&upright(4.0), &left);
    let result = solve(&upright(-4.0), &left, &floor(), binary());
    let half = 48f64.sqrt();
    only_points(
        &result,
        &[
            (10.0 + half, PI - FRAC_PI_2 * 2.0 / 3.0, Transversal),
            (10.0 - half, PI + FRAC_PI_2 * 2.0 / 3.0, Transversal),
        ],
    );
}

#[test]
fn a_crossing_at_the_seam_of_a_circle_is_one_point() {
    let b = across([5.0, 0.0], [12.0, 0.0]);
    for short in [0.0, 4.0, 64.0] {
        let turn = TAU - short * f64::EPSILON;
        let c = circle([0.0; 3], [1.0, 0.0, 0.0], 8.0, (0.0, turn));
        let result = solve(&b, &c, &floor(), binary());
        only_points(&result, &[(3.0, 0.0, Transversal)]);
    }
}

#[test]
fn a_line_touches_an_ellipse_under_the_tolerance() {
    let oval = oval([1.0, 0.0, 0.0], 8.0, 4.0);
    let level = |y: f64| across([-10.0, y], [10.0, y]);
    for gap in [0.0, JUST_UNDER, -JUST_UNDER] {
        let result = solve(&level(4.0 + gap), &oval, &floor(), binary());
        only_points(&result, &[(10.0, FRAC_PI_2, Tangent)]);
    }
    for gap in [BINARY, JUST_OVER] {
        nothing(&level(4.0 + gap), &oval);
        let result = solve(&level(4.0 - gap), &oval, &floor(), binary());
        let t = ((4.0 - gap) / 4.0).asin();
        let x = 8.0 * t.cos();
        only_points(
            &result,
            &[(10.0 + x, t, Transversal), (10.0 - x, PI - t, Transversal)],
        );
    }
}

#[test]
fn a_chord_crosses_an_ellipse_at_the_chosen_parameters() {
    let oval = oval([0.6, 0.8, 0.0], 9.0, 2.0);
    for (t, u) in [(0.3, 2.1), (1.0, 4.0), (3.0, 3.2), (6.0, 0.4)] {
        let (p, q) = (oval.evaluate(t).unwrap(), oval.evaluate(u).unwrap());
        let chord = q - p;
        let start = p + chord * -0.5;
        let end = q + chord * 0.5;
        let b = segment([start.x, start.y, 0.0], [end.x, end.y, 0.0]);
        let result = solve(&b, &oval, &floor(), binary());
        let length = chord.length();
        only_points(
            &result,
            &[
                (0.5 * length, t, Transversal),
                (1.5 * length, u, Transversal),
            ],
        );
    }
}

/// Rounding leaves lines that are one, turned, a hair apart in angle: that is
/// no crossing.
#[test]
fn turned_segments_end_to_end_touch_and_do_not_cross() {
    for i in 0..200 {
        let angle = 0.031 * f64::from(i);
        let (sin, cos) = angle.sin_cos();
        let at = |s: f64| [3.0 + s * cos, -7.0 + s * sin, 0.0];
        let a = segment(at(0.0), at(10.0));
        let b = segment(at(10.0), at(20.0));
        let result = solve(&a, &b, &floor(), binary());
        let [point] = result.points() else {
            panic!("{angle}: {result:?}");
        };
        assert_eq!(point.contact, Tangent, "{angle}: {result:?}");
    }
}

#[test]
fn a_line_through_the_middle_of_a_curve_meets_it_where_it_leaves() {
    let spoke = across([0.0, 0.0], [12.0, 0.0]);
    let result = solve(&spoke, &round(0.0, 0.0, 8.0), &floor(), binary());
    only_points(&result, &[(8.0, 0.0, Transversal)]);
    // On the long axis, two points of the ellipse are as near its end.
    let inner = across([3.0, 0.0], [12.0, 0.0]);
    let result = solve(&inner, &oval([1.0, 0.0, 0.0], 8.0, 4.0), &floor(), binary());
    only_points(&result, &[(5.0, 0.0, Transversal)]);
}

#[test]
fn a_line_runs_along_a_circle_that_is_large_enough() {
    let radius = 1.0e6;
    let quarter = FRAC_PI_2;
    let large = circle(
        [0.0, -radius, 0.0],
        [1.0, 0.0, 0.0],
        radius,
        (quarter - 1.0e-3, quarter + 1.0e-3),
    );
    // It rises `half^2 / (2 radius)` above the arc's end: 5e-7 mm, then 5e-3.
    let result = solve(&across([-1.0, 0.0], [1.0, 0.0]), &large, &floor(), binary());
    let angle = (1.0 / radius).asin();
    only_overlaps(
        &result,
        &[((0.0, 2.0), (quarter - angle, quarter + angle), false)],
    );
    let result = solve(
        &across([-100.0, 0.0], [100.0, 0.0]),
        &large,
        &floor(),
        binary(),
    );
    only_points(&result, &[(100.0, quarter, Tangent)]);
}

#[test]
fn segments_that_cross_on_the_floor_too_far_apart_in_height_meet_where_they_come_near() {
    // Their shadows cross at x = 0, where the heights differ by 1.1 of the
    // tolerance. Further on they differ less, and both differences together
    // are least at x = 0.066 / 0.0052, past the crossing.
    let level = segment([-2.0, 0.0, 0.4 * BINARY], [26.0, 0.0, 0.4 * BINARY]);
    let rising = segment(
        [-2.0, -0.08 * BINARY, -0.82 * BINARY],
        [26.0, 1.04 * BINARY, 0.86 * BINARY],
    );
    let t = 2.0 + 0.066 / 0.0052;
    let result = solve(&level, &rising, &floor(), binary());
    only_points(&result, &[(t, t, Tangent)]);
}

#[test]
fn a_line_just_inside_a_circle_and_below_it_meets_it_where_both_together_are_near() {
    // 0.7 of the tolerance inside and 0.8 below: beyond it at the deepest
    // place, and within it where the line crosses the circle's shadow.
    let high = circle([0.0, 0.0, 0.4 * BINARY], [1.0, 0.0, 0.0], 8.0, (0.0, TAU));
    let (y, z) = (8.0 - 0.7 * BINARY, -0.4 * BINARY);
    let line = segment([-4.0, y, z], [4.0, y, z]);
    let angle = (y / 8.0).asin();
    let along = |t: f64| 4.0 + 8.0 * t.cos();
    let result = solve(&high, &line, &floor(), binary());
    only_points(
        &result,
        &[
            (angle, along(angle), Transversal),
            (PI - angle, along(PI - angle), Transversal),
        ],
    );
}

#[test]
fn an_arc_shorter_than_the_tolerance_is_not_a_closed_curve() {
    // The whole circle and the line come nearest at angle 0, far from the
    // arc, whose two ends are both within the tolerance of the line.
    let x = 8.0 - 0.5 * BINARY;
    let line = segment([x, -1.0, 0.0], [x, 1.0, 0.0]);
    let start = (1.0 - 1.2 * BINARY / 8.0_f64).acos();
    let tiny = arc(start, start + 0.5 * BINARY / 8.0);
    let result = solve(&tiny, &line, &floor(), binary());
    only_points(&result, &[(start, 1.0 + 8.0 * start.sin(), Tangent)]);
}

#[test]
fn a_whole_circle_within_the_tolerance_of_a_segment_is_one_point() {
    // It goes out and comes back along the segment, so it has no stretch and
    // no crossing to report: its seam stands for it.
    let speck = round(0.0, 0.0, 0.5 * BINARY);
    let line = segment([-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let result = solve(&speck, &line, &floor(), binary());
    only_points(&result, &[(0.0, 1.0 + 0.5 * BINARY, Tangent)]);
}
