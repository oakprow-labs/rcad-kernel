//! Curves that end beside one another or beside a seam, and curves about as
//! small as the tolerance, on the plane `z = 0` or the cylinder of radius 8.

use crate::curve_curve_support::{
    arc, binary, can, circle, floor, only_overlaps, only_points, round, segment, solve,
};
use crate::curve_roots::{BINARY, point, vector};
use crate::fixtures::{frame, range, tol};
use geometry::{Circle, GeometryError, Line, ParameterRange};
use intersect::Contact::{Tangent, Transversal};
use intersect::{IntersectError, intersect_curve_curve};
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

/// An arc shorter than the tolerance has two ends all the same, and its point
/// is at one of them.
#[test]
fn a_tiny_arc_across_a_segment_has_its_point_at_an_end() {
    let half = 0.25 * BINARY / 8.0;
    let tiny = arc(FRAC_PI_2 - half, FRAC_PI_2 + half);
    let line = segment([0.0, 7.0, 0.0], [0.0, 9.0, 0.0]);
    let result = solve(&tiny, &line, &floor(), binary());
    only_points(&result, &[(FRAC_PI_2 - half, 1.0, Transversal)]);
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
