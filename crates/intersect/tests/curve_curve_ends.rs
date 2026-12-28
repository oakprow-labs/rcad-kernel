//! Curves that end beside one another or beside a seam, and curves about as
//! small as the tolerance, on the plane `z = 0` or the cylinder of radius 8.

use crate::curve_curve_support::{
    arc, binary, can, circle, floor, only_overlaps, only_points, round, segment, solve,
};
use crate::curve_roots::{BINARY, JUST_OVER, JUST_UNDER, point, vector};
use crate::fixtures::{frame, range, tol};
use geometry::{Circle, GeometryError, Line, ParameterRange};
use rcad_intersect::Contact::{Tangent, Transversal};
use rcad_intersect::{IntersectError, intersect_curve_curve};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

#[test]
fn an_arc_of_a_whole_circle_from_or_to_its_seam_is_a_stretch() {
    for (from, to, on_whole) in [
        (0.0, 1.0, (0.0, 1.0)),
        (-1.0, 0.0, (TAU - 1.0, TAU)),
        (-1.0, -1e-7, (TAU - 1.0, TAU)),
    ] {
        let result = solve(&round(0.0, 0.0, 8.0), &arc(from, to), &floor(), binary());
        only_overlaps(&result, &[(on_whole, (from, to), true)]);
    }
}

/// Cuts less than the tolerance apart are one, and the end of the curve that
/// is followed, here the longer segment, is the one kept.
#[test]
fn a_stretch_runs_to_an_end_that_the_other_curve_stops_just_short_of() {
    let long = segment([10.0, 0.0, 0.0], [0.0; 3]);
    let short = segment([5.0, 0.0, 0.0], [0.5 * BINARY, 0.0, 0.0]);
    let result = solve(&long, &short, &floor(), binary());
    only_overlaps(&result, &[((5.0, 10.0), (0.0, 5.0 - 0.5 * BINARY), true)]);
}

/// The crossing is half the tolerance before the rising segment starts, and so
/// on the stretch that starts there.
#[test]
fn a_crossing_just_past_the_end_of_a_stretch_is_no_point() {
    let long = segment([10.0, 0.0, 0.0], [0.0; 3]);
    let y = |x: f64| 0.1 * BINARY * (x - (5.0 - 0.5 * BINARY));
    let rising = segment([5.0, y(5.0), 0.0], [10.0, y(10.0), 0.0]);
    let result = solve(&long, &rising, &floor(), binary());
    only_overlaps(&result, &[((0.0, 5.0), (0.0, 5.0), false)]);
}

/// A segment 1.2 of the tolerance long at 60 degrees to another is within it
/// all along, and covers 0.6 of it on the other.
#[test]
fn a_part_shorter_than_the_tolerance_on_one_curve_only_is_a_point() {
    let base = segment([-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let (x, y) = (0.3 * BINARY, 0.3 * 3.0_f64.sqrt() * BINARY);
    let steep = segment([-x, -y, 0.0], [x, y, 0.0]);
    let result = solve(&base, &steep, &floor(), binary());
    assert!(result.overlaps().is_empty(), "{result:?}");
    assert_eq!(result.points().len(), 1, "{result:?}");
}

/// An arc 1.2 of the tolerance long, which is the curve followed, crosses a
/// segment at 60 degrees and covers 0.6 of the tolerance of it.
#[test]
fn a_part_shorter_than_the_tolerance_on_the_other_curve_only_is_a_point() {
    let base = segment([-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let half = 0.6 * BINARY / 8.0;
    // At its angle pi/6 the arc heads 120 degrees from the x axis.
    let middle = PI / 6.0;
    let (sin, cos) = middle.sin_cos();
    let centre = [-8.0 * cos, -8.0 * sin, 0.0];
    let domain = (middle - half, middle + half);
    let steep = circle(centre, [1.0, 0.0, 0.0], 8.0, domain);
    let result = solve(&steep, &base, &floor(), binary());
    assert!(result.overlaps().is_empty(), "{result:?}");
    assert_eq!(result.points().len(), 1, "{result:?}");
}

#[test]
fn a_point_where_two_segments_pass_end_to_end_is_at_both_ends() {
    let first = segment([0.0; 3], [5.0, 0.0, 0.0]);
    let second = segment([5.0 - 0.5 * BINARY, 0.0, 0.0], [10.0, 0.0, 0.0]);
    let result = solve(&first, &second, &floor(), binary());
    only_points(&result, &[(5.0, 0.0, Tangent)]);
}

/// Only where a segment is counts, and not how far off the origin of its line
/// is.
#[test]
fn a_segment_written_from_a_far_origin_crosses_a_circle_all_the_same() {
    let (from, to) = ([8.0, -0.12, -0.06], [8.0, 0.12, 0.06]);
    let near = segment(from, to);
    let along = vector([0.0, 0.24, 0.12]);
    let length = along.length();
    let far = 1e6;
    let origin = point(from) - along * (far / length);
    let distant = Line::new(origin, along, range(far, far + length), tol()).unwrap();
    let ring = circle([0.0, 0.0, 0.03], [1.0, 0.0, 0.0], 8.0, (-1.0, 1.0));
    let expected = solve(&near, &ring, &can(), binary());
    let result = solve(&distant, &ring, &can(), binary());
    for found in [&expected, &result] {
        assert_eq!(found.points().len(), 1, "{found:?}");
        assert_eq!(found.points()[0].contact, Transversal, "{found:?}");
    }
    let apart = result.points()[0].point - expected.points()[0].point;
    assert!(apart.length() < 1e-6, "{result:?} {expected:?}");
}

/// The arc ends at the centre of a circle half the tolerance in radius, where
/// every point of the circle is as near.
#[test]
fn a_speck_with_no_single_nearest_point_is_an_error() {
    let speck = circle([-8.0, 0.0, 0.0], [1.0, 0.0, 0.0], 0.5 * BINARY, (0.0, TAU));
    let ending = arc(PI - 1.0, PI);
    let pairs: [(&Circle, &Circle); 2] = [(&speck, &ending), (&ending, &speck)];
    for (first, second) in pairs {
        let result = intersect_curve_curve(first, second, &floor(), binary());
        let error = result.unwrap_err();
        assert!(
            matches!(
                error,
                IntersectError::Geometry(GeometryError::AmbiguousNearest { .. })
            ),
            "{error}"
        );
    }
}

/// The segment starts 0.95 of the tolerance from the centre of the circle, too
/// near it to have one nearest point there. If the radius is under twice the
/// tolerance, that end may be near the circle; if not, it is not.
#[test]
fn an_end_near_the_centre_of_a_small_circle_is_an_error_under_twice_the_tolerance() {
    let spoke = segment([0.95 * BINARY, 0.0, 0.0], [1.0, 0.0, 0.0]);
    for (radius, unclear) in [
        (1.9 * BINARY, true),
        (2.0 * JUST_UNDER, true),
        (2.0 * BINARY, false),
        (2.0 * JUST_OVER, false),
    ] {
        let small = round(0.0, 0.0, radius);
        let result = intersect_curve_curve(&spoke, &small, &floor(), binary());
        if unclear {
            let ambiguous = matches!(
                result,
                Err(IntersectError::Geometry(
                    GeometryError::AmbiguousNearest { .. }
                ))
            );
            assert!(ambiguous, "{radius}: {result:?}");
        } else {
            let along = radius - 0.95 * BINARY;
            only_points(&result.unwrap(), &[(along, 0.0, Transversal)]);
        }
    }
}

/// An arc shorter than the tolerance has two ends all the same, and its point
/// is at one of them. It is all within the tolerance of the segment's line, so
/// it touches it.
#[test]
fn a_tiny_arc_across_a_segment_has_its_point_at_an_end() {
    let half = 0.25 * BINARY / 8.0;
    let tiny = arc(FRAC_PI_2 - half, FRAC_PI_2 + half);
    let line = segment([0.0, 7.0, 0.0], [0.0, 9.0, 0.0]);
    let result = solve(&tiny, &line, &floor(), binary());
    only_points(&result, &[(FRAC_PI_2 - half, 1.0, Tangent)]);
}

/// A circle tilted out of the floor about an axis along the segment: at angle
/// `u` it is `beside + shadow sin u` to the side of the segment and `rise sin u`
/// above it, all in tolerances.
fn tilted(beside: f64, shadow: f64, rise: f64) -> Circle {
    let (shadow, rise) = (shadow * BINARY, rise * BINARY);
    let normal = [0.0, -rise, shadow];
    let f = frame([0.0, beside * BINARY, 0.0], normal, [1.0, 0.0, 0.0]);
    let radius = shadow.hypot(rise);
    Circle::new(f, radius, ParameterRange::FULL_TURN, tol()).unwrap()
}

/// How many points the circle meets the x axis at, which must be all it does.
fn meetings_with_the_axis(circle: &Circle) -> usize {
    let line = segment([-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let result = solve(circle, &line, &floor(), binary());
    assert!(result.overlaps().is_empty(), "{result:?}");
    result.points().len()
}

/// The circle's shadow comes no nearer than 0.4 of the tolerance, at angle
/// -pi/2, where it is 1.03 of it from the segment. It is nearest on either
/// side of there, where the shadows say nothing.
#[test]
fn a_tilted_circle_is_nearest_a_segment_away_from_where_their_shadows_are() {
    assert_eq!(meetings_with_the_axis(&tilted(1.6, 1.2, 0.95)), 2);
}

/// The circle's shadow stays within 0.6 of the tolerance of the segment, and
/// the circle itself is over it at angles pi/2 and -pi/2.
#[test]
fn a_tilted_circle_whose_shadow_is_near_all_round_meets_a_segment_twice() {
    assert_eq!(meetings_with_the_axis(&tilted(0.1, 0.5, 0.95)), 2);
}

/// The whole circle has its seam at 0.5 rad. The arc is of a circle 0.8 of the
/// tolerance larger and to one side, which is within it of the whole circle
/// about that angle and not all round. It ends at the seam, or a little short.
#[test]
fn an_arc_that_ends_at_the_seam_of_a_whole_curve_is_a_stretch() {
    let whole = circle([0.0; 3], [1.0, 0.0, 0.0], 8.0, (0.5, 0.5 + TAU));
    for (from, to) in [(0.5, 1.5), (-0.5, 0.5), (-0.5, 0.4999)] {
        let centre = [-0.8 * BINARY, 0.0, 0.0];
        let arc = circle(centre, [1.0, 0.0, 0.0], 8.0 + 0.8 * BINARY, (from, to));
        let result = solve(&whole, &arc, &floor(), binary());
        assert!(result.points().is_empty(), "{result:?}");
        assert_eq!(result.overlaps().len(), 1, "{result:?}");
    }
}

/// As drawn, and turned half a turn about the z axis.
const TURNS: [f64; 2] = [1.0, -1.0];

/// The segment of `z = 0` along `y`, from `from` to `to`, turned or not.
fn level(turn: f64, from: f64, to: f64, y: f64) -> Line {
    segment([turn * from, turn * y, 0.0], [turn * to, turn * y, 0.0])
}

/// The arc of `z = 0` about the origin of `radius`.
fn ring(radius: f64, from: f64, to: f64) -> Circle {
    circle([0.0; 3], [1.0, 0.0, 0.0], radius, (from, to))
}

/// Radii the same tolerance from 8 on either side: the larger of the two
/// curves is the one followed.
const BESIDE: [f64; 2] = [8.0 + 0.9 * BINARY, 8.0 - 0.9 * BINARY];

/// Where one segment ends past the other, its end is as far from the other as
/// both offsets together say, here the tolerance or more, and the stretch ends
/// where the other does.
#[test]
fn a_stretch_is_kept_when_a_segment_ends_just_past_the_other_and_to_one_side() {
    let cases = [
        (0.9, 0.5),
        (0.7, 0.8),
        (0.5, 0.9),
        (0.3, 0.96),
        (0.1, 0.999),
        (JUST_UNDER / BINARY, JUST_UNDER / BINARY),
    ];
    for (aside, past) in cases {
        let (aside, past) = (aside * BINARY, past * BINARY);
        // The longer segment is the one followed: the second, then the base.
        for (turn, start) in TURNS.into_iter().flat_map(|t| [(t, 0.0), (t, -20.0)]) {
            let base = level(turn, start, 10.0, 0.0);
            let beyond = level(turn, -5.0, 10.0 + past, aside);
            let result = solve(&base, &beyond, &floor(), binary());
            let shared = (start.max(-5.0) - start, 10.0 - start);
            let along = (start.max(-5.0) + 5.0, 15.0);
            only_overlaps(&result, &[(shared, along, true)]);
            let before = level(turn, -past, 15.0, aside);
            let result = solve(&base, &before, &floor(), binary());
            let low = start.max(-past);
            let shared = (low - start, 10.0 - start);
            only_overlaps(&result, &[(shared, (low + past, 10.0 + past), true)]);
        }
    }
}

/// The rising segment ends 0.999 of the tolerance below the other, just past
/// its start, where its whole line is the tolerance or more below.
#[test]
fn a_stretch_is_kept_when_the_other_whole_line_leaves_beside_an_end() {
    let (from, to) = (0.1 * BINARY, 0.04);
    for turn in TURNS {
        let base = level(turn, 0.0, 0.05, 0.0);
        let rising = segment(
            [turn * from, -turn * 0.999 * BINARY, 0.0],
            [turn * to, turn * 0.5 * BINARY, 0.0],
        );
        let result = solve(&base, &rising, &floor(), binary());
        assert!(result.points().is_empty(), "{result:?}");
        assert_eq!(result.overlaps().len(), 1, "{result:?}");
        let covered = result.overlaps()[0].range_first;
        assert!((covered.start() - from).abs() < 1e-6, "{result:?}");
        assert!((covered.end() - to).abs() < 1e-6, "{result:?}");
    }
}

#[test]
fn a_stretch_is_kept_when_an_arc_ends_just_past_another_and_to_one_side() {
    let past = 0.5 * BINARY / 8.0;
    let base = arc(0.0, 2.0);
    for radius in BESIDE {
        let beyond = ring(radius, -1.0, 2.0 + past);
        let result = solve(&base, &beyond, &floor(), binary());
        only_overlaps(&result, &[((0.0, 2.0), (0.0, 2.0), true)]);
        let before = ring(radius, -past, 3.0);
        let result = solve(&base, &before, &floor(), binary());
        only_overlaps(&result, &[((0.0, 2.0), (0.0, 2.0), true)]);
    }
}

/// The arc stops half the tolerance short of the whole circle's seam, on one
/// side or the other of it.
#[test]
fn an_arc_that_stops_just_short_of_a_seam_and_to_one_side_is_a_stretch() {
    let short = 0.5 * BINARY / 8.0;
    let whole = round(0.0, 0.0, 8.0);
    for radius in BESIDE {
        for (from, to) in [(1.0, TAU - short), (short, 5.0)] {
            let result = solve(&whole, &ring(radius, from, to), &floor(), binary());
            only_overlaps(&result, &[((from, to), (from, to), true)]);
        }
    }
}

/// The arc runs half the tolerance past the whole circle's seam, where the
/// stretch is cut: the end of the arc is the tolerance or more from the seam.
#[test]
fn an_arc_that_ends_just_past_a_seam_and_to_one_side_is_a_stretch_to_the_seam() {
    let past = 0.5 * BINARY / 8.0;
    let whole = round(0.0, 0.0, 8.0);
    for radius in BESIDE {
        let result = solve(&ring(radius, -1.0, past), &whole, &floor(), binary());
        only_overlaps(&result, &[((-1.0, 0.0), (TAU - 1.0, TAU), true)]);
        let result = solve(&ring(radius, -past, 1.0), &whole, &floor(), binary());
        only_overlaps(&result, &[((0.0, 1.0), (0.0, 1.0), true)]);
    }
}

/// The circles are nearest 1.4 of the tolerance before the whole one's seam, 0.3
/// of it apart, and get over it apart further round. The arc starts 0.95 of it
/// before the seam, where the stretch is cut. The nearest place is further than
/// the tolerance from the stretch on the whole circle and not on the arc.
#[test]
fn a_touch_past_a_stretch_but_beside_its_end_on_the_arc_alone_is_no_point() {
    let whole = round(0.0, 0.0, 8.0);
    let angle = |share: f64| -share * BINARY / 8.0;
    // They are `0.3 + aside (1 - cos)` of the tolerance apart.
    let aside = 1.3 * BINARY;
    let (sin, cos) = angle(1.4).sin_cos();
    let centre = [aside * cos, aside * sin, 0.0];
    let radius = 8.0 - aside - 0.3 * BINARY;
    let arc = circle(centre, [1.0, 0.0, 0.0], radius, (angle(0.95), 1.0));
    let result = solve(&whole, &arc, &floor(), binary());
    let from = (-centre[1]).atan2(8.0 - centre[0]);
    let to = (centre[1] + radius * 1f64.sin()).atan2(centre[0] + radius * 1f64.cos());
    only_overlaps(&result, &[((0.0, to), (from, 1.0), true)]);
}

/// The second circle falls 0.9 of the tolerance short of a turn, and so is
/// closed: the whole circle's seam is in the gap, the tolerance or more from
/// both of its ends.
#[test]
fn a_whole_circle_beside_one_that_falls_just_short_of_a_turn_is_a_stretch() {
    let half = 0.45 * BINARY / 8.0;
    let whole = round(0.0, 0.0, 8.0);
    for radius in BESIDE {
        let nearly = ring(radius, half, TAU - half);
        let result = solve(&whole, &nearly, &floor(), binary());
        assert!(result.points().is_empty(), "{result:?}");
        assert_eq!(result.overlaps().len(), 1, "{result:?}");
        let covered = result.overlaps()[0].range_first.length();
        assert!(covered > TAU - 4.0 * half, "{result:?}");
    }
}

/// The second circle is closed, its gap 0.42 of the tolerance long about 1 rad.
/// The arc ends in the middle of the gap, 0.995 of the tolerance to one side of
/// the circle there and so the tolerance or more from both of the circle's
/// ends. Further round the two are more than the tolerance apart, and the
/// circle's seam bounds nothing.
#[test]
fn an_arc_that_ends_in_the_gap_of_a_closed_circle_keeps_the_stretch() {
    let half = 0.21 * BINARY / 8.0;
    let (start, end) = (1.0 + 2.0 * half, 1.0 + TAU);
    let off = 0.5 * BINARY;
    let (s, c) = 1f64.sin_cos();
    for side in [1.0, -1.0] {
        let shift = side * off / 8.0;
        for (domain, centre, along) in [
            ((0.2, 1.0 + half + shift * c), [0.0, side * off, 0.0], s),
            ((1.0 + half - shift * s, 2.0), [side * off, 0.0, 0.0], c),
        ] {
            let radius = 8.0 + side * (0.995 * BINARY - off * along);
            let closed = circle(centre, [1.0, 0.0, 0.0], radius, (start, end));
            let result = solve(&arc(domain.0, domain.1), &closed, &floor(), binary());
            assert!(result.points().is_empty(), "{result:?}");
            assert_eq!(result.overlaps().len(), 1, "{result:?}");
            let covered = result.overlaps()[0].range_first.length();
            assert!(covered > domain.1 - domain.0 - 4.0 * half, "{result:?}");
        }
    }
}

/// An arc 1.62 of the tolerance long across that gap: within the tolerance of
/// the closed circle on both sides of it, and its middle the tolerance or more
/// from the circle's ends.
#[test]
fn places_on_both_sides_of_the_gap_of_a_closed_circle_are_one_point() {
    let half = 0.21 * BINARY / 8.0;
    let beyond = 0.6 * BINARY / 8.0;
    let closed = arc(1.0 + 2.0 * half, 1.0 + TAU);
    for radius in [8.0 + 0.995 * BINARY, 8.0 - 0.995 * BINARY] {
        let across = ring(radius, 1.0 - beyond, 1.0 + 2.0 * half + beyond);
        let result = solve(&closed, &across, &floor(), binary());
        assert!(result.overlaps().is_empty(), "{result:?}");
        assert_eq!(result.points().len(), 1, "{result:?}");
    }
}

/// The first arc's ends are 1.25 tolerances apart, and the second starts
/// between them. Which of the two arcs is followed decides whether the places
/// at the first's two ends are joined, so a motion must not change it.
#[test]
fn a_half_turn_of_both_arcs_leaves_the_points_as_they_are() {
    let angle = BINARY / 8.0;
    let [drawn, turned] = TURNS.map(|turn| {
        let x = [turn, 0.0, 0.0];
        let first = circle([0.0; 3], x, 8.0, (0.0, TAU - 1.25 * angle));
        let centre = [turn * 0.2 * BINARY, 0.0, 0.0];
        let domain = (-2.1 * angle, TAU - 6.1 * angle);
        let second = circle(centre, x, 8.0 - 0.9 * BINARY, domain);
        solve(&first, &second, &floor(), binary())
    });
    assert_eq!(drawn.points().len(), turned.points().len(), "{turned:?}");
    for (p, q) in drawn.points().iter().zip(turned.points()) {
        assert_eq!(p.contact, q.contact, "{turned:?}");
        let along = (p.parameter_first - q.parameter_first).abs();
        assert!(along < angle, "{drawn:?} {turned:?}");
    }
}

/// The circles are one distance apart at every angle: sideways where they are
/// level, and in height where they are not. At 0.999 of the tolerance the two
/// greatest distances over a thousandth of a turn are together over it.
#[test]
fn whole_circles_apart_sideways_and_in_height_in_turn_are_a_stretch() {
    for apart in [0.8 * BINARY, 0.999 * BINARY] {
        let (sin, cos) = (apart / 8.0).sin_cos();
        let f = frame([apart, 0.0, 0.0], [0.0, -sin, cos], [1.0, 0.0, 0.0]);
        let tilted = Circle::new(f, 8.0, ParameterRange::FULL_TURN, tol()).unwrap();
        let result = solve(&round(0.0, 0.0, 8.0), &tilted, &floor(), binary());
        only_overlaps(&result, &[((0.0, TAU), (0.0, TAU), true)]);
    }
}

/// Two circles of radius 8, one of them moved sideways, raised and tilted: at
/// angle `t` they are `aside cos t` apart sideways and `up + rise sin t` in
/// height, all in tolerances. Together that is most at `sin t = up rise /
/// (aside^2 - rise^2)`, a 64th of a turn times 3.5, and at the same angle short
/// of a half turn. There it is a 2,000th over the tolerance, on 0.09 radians.
#[test]
fn whole_circles_that_part_on_a_narrow_way_cross_twice() {
    let (rise, sin) = (0.5, (3.5 * TAU / 64.0).sin());
    // The square of the most is `aside^2 (1 + up^2 / (aside^2 - rise^2))`.
    let share = (sin / rise).powi(2);
    let linear = 1.0 - share * rise * rise;
    let most: f64 = 1.0005;
    let square = ((linear * linear + 4.0 * share * most * most).sqrt() - linear) / (2.0 * share);
    let (aside, up) = (square.sqrt(), sin * (square - rise * rise) / rise);

    let tilt = rise * BINARY / 8.0;
    let centre = [aside * BINARY, 0.0, up * BINARY];
    let f = frame(centre, [0.0, -tilt, 1.0], [1.0, 0.0, 0.0]);
    let tilted = Circle::new(f, 8.0, ParameterRange::FULL_TURN, tol()).unwrap();
    let result = solve(&round(0.0, 0.0, 8.0), &tilted, &floor(), binary());
    assert!(result.overlaps().is_empty(), "{result:?}");
    assert_eq!(result.points().len(), 2, "{result:?}");
    // Sideways they agree near a quarter turn on either side: how near turns on
    // the square of the tilt too.
    for (p, angle) in result.points().iter().zip([FRAC_PI_2, 3.0 * FRAC_PI_2]) {
        assert!((p.parameter_first - angle).abs() < 1e-3, "{result:?}");
        assert_eq!(p.contact, Transversal, "{result:?}");
    }
}

/// Circles 100 tolerances in radius, their centres 0.9 of one apart. The arc of
/// the larger, which is followed, is shorter than the tolerance. It lies inside
/// the smaller circle, and the part of that beside it is not shorter.
#[test]
fn a_part_shorter_than_the_tolerance_on_the_followed_curve_only_is_a_point() {
    let radius = 100.0 * BINARY;
    let larger = radius + 0.001 * BINARY;
    let half = 0.498 * BINARY / larger;
    let centre = [-0.9 * BINARY, 0.0, 0.0];
    let short = circle(centre, [1.0, 0.0, 0.0], larger, (-half, half));
    let whole = circle([0.0; 3], [0.0, 1.0, 0.0], radius, (0.0, TAU));
    let result = solve(&short, &whole, &floor(), binary());
    assert!(result.overlaps().is_empty(), "{result:?}");
    assert_eq!(result.points().len(), 1, "{result:?}");
}

/// The arc starts within the tolerance of the whole circle and leaves it past
/// the circle's seam, which bounds no stretch.
#[test]
fn an_arc_that_leaves_a_whole_circle_past_its_seam_has_no_stretch() {
    let whole = circle([0.0; 3], [1.0, 0.0, 0.0], 8.0, (2.0, 2.0 + TAU));
    let shift = [1.5 * BINARY, 0.0, 0.0];
    let radius = 8.0 + 1e-6 * BINARY;
    let arc = circle(shift, [1.0, 0.0, 0.0], radius, (1.7, 3.0));
    let result = solve(&whole, &arc, &floor(), binary());
    assert!(result.overlaps().is_empty(), "{result:?}");
    assert_eq!(result.points().len(), 1, "{result:?}");
}

/// The two ends of the closed circle are 0.97 of the tolerance apart, and the
/// places beside them on the arc, further out, 1.02 of it: the part between
/// those is one more on the run that leaves the tolerance past the seam.
#[test]
fn a_seam_wider_on_the_followed_arc_than_the_tolerance_bounds_no_stretch() {
    let radius = 20.0 * BINARY;
    let half = 0.485 / 20.0;
    let closed = ring(radius, half, TAU - half);
    // It is `0.97 + 0.5 sin` of its angle, in tolerances, outside the circle.
    let centre = [0.0, 0.5 * BINARY, 0.0];
    let outer = radius + 0.97 * BINARY;
    let arc = circle(centre, [1.0, 0.0, 0.0], outer, (-1.0, 1.0));
    let result = solve(&arc, &closed, &floor(), binary());
    assert!(result.overlaps().is_empty(), "{result:?}");
    assert_eq!(result.points().len(), 1, "{result:?}");
}

/// The segment leaves the whole circle's seam and ends just past it, within the
/// tolerance of the circle. The seam bounds no stretch.
#[test]
fn a_segment_that_ends_just_past_a_seam_touches_and_has_no_stretch() {
    let past = (0.05 / 8.0_f64).atan();
    for (from, to, on_whole, on_segment) in
        [(-5.0, 0.05, past, 5.05), (-0.05, 5.0, TAU - past, 0.0)]
    {
        let beside = segment([8.0, from, 0.0], [8.0, to, 0.0]);
        let result = solve(&round(0.0, 0.0, 8.0), &beside, &floor(), binary());
        only_points(&result, &[(on_whole, on_segment, Tangent)]);
    }
}
