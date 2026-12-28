//! Whether a point crosses or touches, which does not depend on which of the two
//! curves is followed: each case is solved as drawn and turned half a turn.

use crate::curve_curve_support::{binary, can, circle, floor, round, segment, solve};
use crate::curve_roots::{BINARY, JUST_OVER, JUST_UNDER};
use crate::fixtures::{frame, range, tol};
use geometry::{Curve, Ellipse, Line, Surface};
use rcad_intersect::Contact::{self, Tangent, Transversal};
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};

/// As drawn, and turned half a turn.
const TURNS: [f64; 2] = [1.0, -1.0];

/// The segment of `z = 0`, turned or not about the z axis.
fn between(turn: f64, [a, b]: [f64; 2], [c, d]: [f64; 2]) -> Line {
    segment([turn * a, turn * b, 0.0], [turn * c, turn * d, 0.0])
}

/// The two meet at one point, of this contact.
fn one(first: &dyn Curve, second: &dyn Curve, on: &dyn Surface, contact: Contact) {
    let result = solve(first, second, on, binary());
    assert!(result.overlaps().is_empty(), "{result:?}");
    assert_eq!(result.points().len(), 1, "{result:?}");
    assert_eq!(result.points()[0].contact, contact, "{result:?}");
}

/// The second segment is within half the tolerance of the whole line of the
/// first, which leaves the second's by 1.5 of it.
#[test]
fn segments_end_to_end_at_a_slight_angle_touch() {
    for turn in TURNS {
        let long = between(turn, [-20.0, 0.0], [10.0, 0.0]);
        let slanted = between(turn, [10.0, 0.0], [20.0, 0.5 * BINARY]);
        one(&long, &slanted, &floor(), Tangent);
    }
}

#[test]
fn a_segment_all_within_the_tolerance_of_another_touches_it() {
    for turn in TURNS {
        let base = between(turn, [-10.0, 0.0], [10.0, 0.0]);
        for (half, contact) in [
            (0.9 * BINARY, Tangent),
            (JUST_UNDER, Tangent),
            (BINARY, Transversal),
            (JUST_OVER, Transversal),
        ] {
            let across = between(turn, [0.0, -half], [0.0, half]);
            one(&base, &across, &floor(), contact);
        }
    }
}

/// The ends of the arc are `reach` from the line `x = 0`.
#[test]
fn an_arc_all_within_the_tolerance_of_a_segment_touches_it() {
    for turn in TURNS {
        let line = between(turn, [0.0, 7.0], [0.0, 9.0]);
        for (reach, contact) in [
            (0.8 * BINARY, Tangent),
            (JUST_UNDER, Tangent),
            (JUST_OVER, Transversal),
        ] {
            let half = (reach / 8.0).asin();
            let domain = (FRAC_PI_2 - half, FRAC_PI_2 + half);
            let arc = circle([0.0; 3], [turn, 0.0, 0.0], 8.0, domain);
            one(&arc, &line, &floor(), contact);
        }
    }
}

#[test]
fn a_segment_all_within_the_tolerance_of_a_circle_touches_it() {
    let ring = round(0.0, 0.0, 8.0);
    for (reach, contact) in [
        (0.8 * BINARY, Tangent),
        (JUST_UNDER, Tangent),
        (JUST_OVER, Transversal),
    ] {
        let spoke = between(1.0, [0.0, 8.0 - reach], [0.0, 8.0 + reach]);
        one(&spoke, &ring, &floor(), contact);
    }
}

/// The chord starts half the tolerance inside the circle, goes deeper to just
/// over the tolerance at a place between its samples, and comes out half the
/// tolerance past it.
#[test]
fn a_segment_too_deep_only_between_its_samples_still_crosses() {
    let ring = round(0.0, 0.0, 8.0);
    let y = 8.0 - JUST_OVER;
    let at = |radius: f64| (radius * radius - y * y).sqrt();
    let (from, to) = (-at(8.0 - 0.5 * BINARY), at(8.0 + 0.5 * BINARY));
    let chord = between(1.0, [from, y], [to, y]);
    let result = solve(&chord, &ring, &floor(), binary());
    let crossings = result.points().iter().filter(|p| p.contact == Transversal);
    assert_eq!(crossings.count(), 1, "{result:?}");
}

/// A circle of radius 4 about `(4, 8)` crosses that of radius 8 about the
/// origin at a right angle at `(0, 8)`, its angle pi.
#[test]
fn a_short_arc_across_a_circle_touches_it() {
    for turn in TURNS {
        let ring = circle([0.0; 3], [turn, 0.0, 0.0], 8.0, (0.0, TAU));
        for (reach, contact) in [
            (0.8 * BINARY, Tangent),
            (JUST_UNDER, Tangent),
            (JUST_OVER, Transversal),
        ] {
            let half = (reach / 4.0).asin();
            let centre = [4.0 * turn, 8.0 * turn, 0.0];
            let across = circle(centre, [turn, 0.0, 0.0], 4.0, (PI - half, PI + half));
            one(&across, &ring, &floor(), contact);
        }
    }
}

/// The ellipse of the points of the cylinder of radius 8 at height
/// `height + slope * x`, on the angles of `domain` about its own x axis.
fn section(height: f64, slope: f64, domain: (f64, f64)) -> Ellipse {
    let f = frame([0.0, 0.0, height], [-slope, 0.0, 1.0], [1.0, 0.0, slope]);
    let long = 8.0 * slope.hypot(1.0);
    Ellipse::new(f, long, 8.0, range(domain.0, domain.1), tol()).unwrap()
}

/// The sections at heights `4 + x` and `4 - x` cross at a right angle at the
/// angle pi/2, where a point of one gets `8 sqrt 2` mm from the other for each
/// radian. Turned half a turn about the x axis, the other of the two is
/// followed.
#[test]
fn a_short_arc_of_a_section_across_another_touches_it() {
    for turn in TURNS {
        let crossing = FRAC_PI_2 * if turn > 0.0 { 1.0 } else { 3.0 };
        let whole = section(4.0 * turn, -turn, (0.0, TAU));
        for (reach, contact) in [(0.8, Tangent), (1.3, Transversal)] {
            let half = reach * BINARY / (8.0 * 2f64.sqrt());
            let arc = section(4.0 * turn, turn, (crossing - half, crossing + half));
            one(&arc, &whole, &can(), contact);
        }
    }
}

/// The slanted segment stops 0.7 of the tolerance short of the origin, and the
/// upright one `short` of it: they are under the tolerance apart there.
#[test]
fn a_crossing_counts_only_if_both_curves_reach_it() {
    for turn in TURNS {
        let near = -0.5 * BINARY;
        let slanted = between(turn, [-8.0, -8.0], [near, near]);
        for (short, contact) in [
            (JUST_UNDER, Transversal),
            (BINARY, Tangent),
            (JUST_OVER, Tangent),
            (1.3 * BINARY, Tangent),
        ] {
            let upright = between(turn, [0.0, -8.0], [0.0, -short]);
            one(&slanted, &upright, &floor(), contact);
        }
    }
}

/// The slanted segment is above the level one and stops `short` of where they
/// cross, seen from above, at 45 degrees to it. Its end is within the tolerance
/// of the level one, and no place of it is within it of the crossing. The
/// longer segment is the one followed.
#[test]
fn a_crossing_past_the_end_of_either_curve_counts() {
    let level = segment([-8.0, 0.0, 0.0], [8.0, 0.0, 0.0]);
    for length in [3.0, 30.0] {
        for (short, up, contact) in [
            (0.65 * BINARY, 0.85 * BINARY, Transversal),
            (JUST_UNDER, 0.7 * BINARY, Transversal),
            (JUST_OVER, 0.7 * BINARY, Tangent),
        ] {
            let at = |along: f64| [along * FRAC_1_SQRT_2, along * FRAC_1_SQRT_2, up];
            let slanted = segment(at(-short - length), at(-short));
            one(&level, &slanted, &floor(), contact);
        }
    }
}

/// The two segments, turned about the z axis in whole degrees, meet at one
/// point, of this contact.
fn one_turned(first: [[f64; 3]; 2], second: [[f64; 3]; 2], contact: Contact) {
    for degrees in 0..360 {
        let (sin, cos) = f64::from(degrees).to_radians().sin_cos();
        let turned = |[x, y, z]: [f64; 3]| [x * cos - y * sin, x * sin + y * cos, z];
        let [a, b] = [first, second].map(|[from, to]| segment(turned(from), turned(to)));
        let result = solve(&a, &b, &floor(), tol());
        assert!(result.overlaps().is_empty(), "{degrees}: {result:?}");
        assert_eq!(result.points().len(), 1, "{degrees}: {result:?}");
        let found = result.points()[0].contact;
        assert_eq!(found, contact, "{degrees}: {result:?}");
    }
}

/// Seen from above the segments are parallel, and one climbs past the other:
/// they come near and never cross. Turned, rounding puts them a hair out of
/// parallel.
#[test]
fn segments_that_are_parallel_from_above_do_not_cross() {
    let level = [[-50.0, 0.0, 0.0], [50.0, 0.0, 0.0]];
    for aside in [5e-6, -5e-6] {
        let climbing = [[-50.0, aside, -9e-6], [50.0, aside, 9e-6]];
        one_turned(level, climbing, Tangent);
    }
}

/// Seen from above the segments are one line, and one climbs past the other.
/// Rounding gives them a crossing anywhere, which is none.
#[test]
fn segments_that_are_one_line_from_above_do_not_cross() {
    let falling = [[-50.0, 0.0, 9e-6], [50.0, 0.0, -9e-6]];
    let climbing = [[-50.0, 0.0, -9e-6], [50.0, 0.0, 9e-6]];
    one_turned(falling, climbing, Tangent);
}

/// Seen from above the segments cross at the origin, inside both and under the
/// tolerance apart. They would be nearest in space past the end of the second.
#[test]
fn segments_cross_where_they_do_from_above() {
    let level = [[-50.0, 0.0, -4e-6], [50.0, 0.0, -4e-6]];
    let falling = [[-5.0, -5e-6, 9.5e-6], [1.0, 1e-6, 3.9e-6]];
    one_turned(level, falling, Transversal);
}
