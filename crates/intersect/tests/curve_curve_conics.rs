//! Circles, arcs and ellipses with each other, on the plane `z = 0`. Where two
//! circles meet follows from their radii and the distance of their centres
//! alone.

use crate::curve_curve_support::{
    arc, binary, can, circle, floor, only_overlaps, only_points, oval, round, segment, solve,
};
use crate::curve_roots::{BINARY, JUST_OVER, JUST_UNDER};
use crate::fixtures::{frame, range, tol};
use geometry::{Circle, Curve, Ellipse, Surface};
use numeric::Tolerance;
use rcad_intersect::Contact::{Tangent, Transversal};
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

/// Radii that differ along x only give `x = 0` in the difference of the two
/// equations: the ellipses touch at the ends of the other axis. A quarter turn
/// on, the equations agree where `x^2` and `y^2` are one.
#[test]
fn different_ellipses_on_a_plane_meet_where_their_equations_agree() {
    let first = oval([1.0, 0.0, 0.0], 8.0, 4.0);
    let longer = oval([1.0, 0.0, 0.0], 8.0 + 2.0 * BINARY, 4.0);
    let result = solve(&first, &longer, &floor(), binary());
    only_points(
        &result,
        &[
            (FRAC_PI_2, FRAC_PI_2, Tangent),
            (3.0 * FRAC_PI_2, 3.0 * FRAC_PI_2, Tangent),
        ],
    );

    let turned = oval([0.0, 1.0, 0.0], 8.0, 4.0);
    let result = solve(&first, &turned, &floor(), binary());
    let side = (1.0 / (1.0 / 64.0 + 1.0 / 16.0_f64)).sqrt();
    let expected = [(side, side), (-side, side), (-side, -side), (side, -side)].map(|(x, y)| {
        // The turned one has its x axis along y, and its y axis along -x.
        let on_turned = (-x / 4.0).atan2(y / 8.0);
        ((y / 4.0).atan2(x / 8.0), on_turned, Transversal)
    });
    only_points(&result, &expected);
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

/// How far apart the seams of a whole circle are tried.
const SEAMS: [f64; 5] = [0.0, 1.0, FRAC_PI_2, PI, -2.0];

/// A circle of radius `large` about the origin and, inside it but for `bulge`
/// at angle 0, one of radius `small`.
struct Bulging {
    large: f64,
    small: f64,
    bulge: f64,
}

/// Radii whose crossings beside a bulge of about the tolerance are a few
/// hundredths of a radian apart or less.
const RADII: [(f64, f64); 3] = [(8.0, 3.0), (100.0, 30.0), (5000.0, 100.0)];

/// So little over the tolerance that the curves are over it apart on less than
/// a thousandth of the way between the crossings.
const HAIR: f64 = BINARY / (1 << 24) as f64;

impl Bulging {
    /// The large circle, whole, with its seam at `seam`.
    fn whole(&self, seam: f64) -> Circle {
        circle([0.0; 3], [1.0, 0.0, 0.0], self.large, (seam, seam + TAU))
    }

    fn middle(&self) -> f64 {
        self.large - self.small + self.bulge
    }

    fn arc(&self, domain: (f64, f64)) -> Circle {
        circle(
            [self.middle(), 0.0, 0.0],
            [1.0, 0.0, 0.0],
            self.small,
            domain,
        )
    }

    /// The angle about the small circle's centre, from 0 to pi, where it is
    /// `outside` the large one.
    fn angle(&self, outside: f64) -> f64 {
        let d = self.middle();
        let far = self.large + outside;
        ((far * far - d * d - self.small * self.small) / (2.0 * d * self.small)).acos()
    }
}

#[test]
fn a_bulge_past_the_tolerance_parts_two_crossings_wherever_the_seams_are() {
    for ((large, small), seam) in RADII.into_iter().flat_map(|r| SEAMS.map(|s| (r, s))) {
        for (bulge, count, contact) in [
            (JUST_UNDER, 1, Tangent),
            (BINARY + HAIR, 2, Transversal),
            (JUST_OVER, 2, Transversal),
            (1.01 * BINARY, 2, Transversal),
            (1.2 * BINARY, 2, Transversal),
        ] {
            let pair = Bulging {
                large,
                small,
                bulge,
            };
            let result = solve(
                &pair.whole(seam),
                &pair.arc((-2.0, TAU - 2.0)),
                &floor(),
                binary(),
            );
            assert!(result.overlaps().is_empty(), "{result:?}");
            assert_eq!(result.points().len(), count, "{bulge} {seam} {result:?}");
            let alike = result.points().iter().all(|p| p.contact == contact);
            assert!(alike, "{bulge} {seam} {result:?}");
        }
    }
}

/// The arc starts 0.95 of the tolerance or more outside the large circle, short
/// of the bulge, and ends 0.95 of it inside, past the second crossing.
#[test]
fn an_arc_over_a_bulge_past_the_tolerance_is_no_stretch() {
    for ((large, small), seam) in RADII.into_iter().flat_map(|r| SEAMS.map(|s| (r, s))) {
        for bulge in [
            JUST_UNDER,
            BINARY + HAIR,
            JUST_OVER,
            1.01 * BINARY,
            1.1 * BINARY,
            1.23 * BINARY,
        ] {
            let pair = Bulging {
                large,
                small,
                bulge,
            };
            let start = -pair.angle(0.95 * BINARY);
            let arc = pair.arc((start, pair.angle(-0.95 * BINARY)));
            let result = solve(&pair.whole(seam), &arc, &floor(), binary());
            let what = format!("{bulge} {seam} {result:?}");
            if bulge < BINARY {
                // A seam on the way cuts the stretch in two.
                let pieces = if seam == 0.0 { 2 } else { 1 };
                assert_eq!(result.overlaps().len(), pieces, "{what}");
                assert!(result.points().is_empty(), "{what}");
                continue;
            }
            assert!(result.overlaps().is_empty(), "{what}");
            let mut found: Vec<_> = result.points().iter().collect();
            found.sort_by(|p, q| p.parameter_second.total_cmp(&q.parameter_second));
            let contacts: Vec<_> = found.iter().map(|p| p.contact).collect();
            assert_eq!(contacts, [Tangent, Transversal], "{what}");
            assert_eq!(found[0].parameter_second, start, "{what}");
        }
    }
}

/// The arc starts between the first crossing and the bulge and runs on far past
/// the second crossing, which is a point of its own.
#[test]
fn a_crossing_past_a_bulge_is_not_taken_for_the_start_of_the_arc() {
    for ((large, small), seam) in RADII.into_iter().flat_map(|r| SEAMS.map(|s| (r, s))) {
        for bulge in [JUST_OVER, 1.001 * BINARY, 1.04 * BINARY, 1.08 * BINARY] {
            let pair = Bulging {
                large,
                small,
                bulge,
            };
            let crossing = pair.angle(0.0);
            let start = -0.28 * crossing;
            let result = solve(
                &pair.whole(seam),
                &pair.arc((start, 2.0)),
                &floor(),
                binary(),
            );
            let mut found: Vec<_> = result
                .points()
                .iter()
                .map(|p| (p.parameter_second, p.contact))
                .collect();
            found.sort_by(|p, q| p.0.total_cmp(&q.0));
            let what = format!("{bulge} {seam} {result:?}");
            assert!(result.overlaps().is_empty(), "{what}");
            assert_eq!(found.len(), 2, "{what}");
            assert_eq!(found[0], (start, Tangent), "{what}");
            assert_eq!(found[1].1, Transversal, "{what}");
            assert!((found[1].0 - crossing).abs() < 1e-6, "{what}");
        }
    }
}

/// Seen from above, the circle crosses the ellipse, gets nearly the tolerance to
/// one side and turns back towards it before it leaves for good. It is a little
/// higher, so the two are over the tolerance apart between the crossing and that
/// touch: 0.0012 radians on a long ellipse near its tip, and 0.066 on one that
/// is nearly the circle. The angles are those of a scan of the distance.
#[test]
fn a_touch_close_beside_a_crossing_is_a_point_of_its_own() {
    for ((x_radius, y_radius), radius, (x, y, up), touch, crossing) in [
        (
            (1319.8366557, 18.7676818),
            0.7687023,
            (1319.1596572, 0.27667, 0.4),
            -0.01414,
            -0.01533,
        ),
        (
            (6.5249012, 6.3222644),
            6.3664774,
            (0.1856687, 0.1038724, 0.3),
            5.5834,
            5.6498,
        ),
    ] {
        let turns: [f64; 5] = [0.0, 0.02, 0.04, 0.06, 0.08];
        for (seam, turn) in turns.iter().flat_map(|s| turns.map(|t| (*s, t))) {
            let along = [turn.cos(), turn.sin(), 0.0];
            let round = circle([x, y, up * tol().linear()], along, radius, (0.0, TAU));
            let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let long = Ellipse::new(f, x_radius, y_radius, range(seam, seam + TAU), tol()).unwrap();
            let result = solve(&long, &round, &floor(), tol());
            assert!(result.overlaps().is_empty(), "{result:?}");
            assert_eq!(result.points().len(), 3, "{seam} {result:?}");
            for (angle, contact) in [(touch, Tangent), (crossing, Transversal)] {
                let found = result.points().iter().any(|p| {
                    let aside = p.parameter_first - angle;
                    aside.sin().abs() < 1e-4 && aside.cos() > 0.0 && p.contact == contact
                });
                assert!(found, "{seam} {angle} {result:?}");
            }
        }
    }
}

/// The circle passes over the line by `over` between two crossings that are
/// 0.00003 radians apart, and is 0.2 of the tolerance higher. Its seam is
/// between them or far off.
#[test]
fn a_large_circle_that_parts_barely_from_a_line_meets_it_twice() {
    let within = Tolerance::new(1e-6, 1e-11).unwrap();
    let radius = 8000.0;
    for (turn, seam_at) in
        (0..40).flat_map(|i| [0.0, 0.1, -0.1, 0.9, 9000.0].map(|s| (0.157 * f64::from(i), s)))
    {
        let (sin, cos) = f64::sin_cos(turn);
        let line = segment(
            [100.0 * sin, -100.0 * cos, 0.0],
            [-100.0 * sin, 100.0 * cos, 0.0],
        );
        for (over, count) in [(0.975e-6, 1), (0.985e-6, 2), (1.1e-6, 2)] {
            let aside = f64::acos(1.0 - over / radius);
            let seam = turn + seam_at * aside;
            let out = over - radius;
            let centre = [out * cos, out * sin, 0.2e-6];
            let round = circle(centre, [1.0, 0.0, 0.0], radius, (seam, seam + TAU));
            let result = solve(&round, &line, &floor(), within);
            assert!(result.overlaps().is_empty(), "{result:?}");
            let what = format!("{over} {turn} {seam_at} {result:?}");
            assert_eq!(result.points().len(), count, "{what}");
        }
    }
}
