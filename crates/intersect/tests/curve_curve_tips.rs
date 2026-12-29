//! Splines that come back to a place they were at: curves that cross themselves
//! or are traced twice, and corners, cusps and curves that go straight back,
//! beside a straight curve that is given in several ways.

use crate::curve_curve_splines::polyline;
use crate::curve_curve_support::{
    binary, expect_overlaps, floor, only_overlaps, only_points, segment, solve,
};
use crate::curve_roots::{BINARY, JUST_OVER, JUST_UNDER, point};
use crate::fixtures::{range, tol};
use crate::splines::Random;
use geometry::{Curve, Point3};
use nurbs::{KnotVector, NurbsCurve};
use rcad_intersect::Contact::{Tangent, Transversal};
use rcad_intersect::{Contact, intersect_curve_curve};

pub fn cubic(knots: &[f64], points: &[[f64; 3]]) -> NurbsCurve {
    let weights = vec![1.0; points.len()];
    let points = points.iter().map(|&p| point(p)).collect();
    NurbsCurve::new(KnotVector::new(3, knots.to_vec()).unwrap(), points, weights).unwrap()
}

/// A figure eight that starts, ends and has its middle at its crossing.
fn eight(middle: f64) -> NurbsCurve {
    let m = middle;
    cubic(
        &[0.0, 0.0, 0.0, 0.0, m, m, m, 2.0, 2.0, 2.0, 2.0],
        &[
            [0.0, 0.0, 0.0],
            [8.0, 8.0, 0.0],
            [8.0, -8.0, 0.0],
            [0.0, 0.0, 0.0],
            [-8.0, 8.0, 0.0],
            [-8.0, -8.0, 0.0],
            [0.0, 0.0, 0.0],
        ],
    )
}

#[test]
fn a_figure_eight_that_starts_at_its_crossing_overlaps_its_copy() {
    for middle in [1.0, 1.3] {
        let curve = eight(middle);
        // Not `solve`: the same two curves the other way round are the same pair.
        let result = intersect_curve_curve(&curve, &curve, &floor(), tol()).unwrap();
        expect_overlaps(&result, &[((0.0, 2.0), (0.0, 2.0), true)]);
        // Each pass meets the other one. A copy is all within the tolerance of
        // the curve, so they touch.
        assert_eq!(result.points().len(), 2, "{result:?}");
        for p in result.points() {
            assert_eq!(p.contact, Tangent, "{result:?}");
            let apart = (p.parameter_first - p.parameter_second).abs();
            assert!((apart - middle).abs() < 1e-9 || (apart - 2.0 + middle).abs() < 1e-9);
        }
        let back = curve.reversed().unwrap();
        let result = solve(&curve, &back, &floor(), tol());
        expect_overlaps(&result, &[((0.0, 2.0), (0.0, 2.0), false)]);
        // A line through the crossing meets both passes.
        let line = segment([0.0, -4.0, 0.0], [0.0, 4.0, 0.0]);
        let result = solve(&curve, &line, &floor(), tol());
        assert_eq!(result.points().len(), 2, "{result:?}");
        assert!(result.points().iter().all(|p| p.contact == Transversal));
    }
}

#[test]
fn a_curve_traced_twice_overlaps_its_copy_all_the_way_and_a_turn_on() {
    let turn = [
        [0.0, 0.0, 0.0],
        [4.0, 0.0, 0.0],
        [4.0, 4.0, 0.0],
        [0.0, 4.0, 0.0],
    ];
    let mut twice = turn.to_vec();
    twice.extend(turn);
    twice.push(turn[0]);
    let curve = polyline(&twice);
    let expected = [
        ((0.0, 4.0), (4.0, 8.0), true),
        ((0.0, 8.0), (0.0, 8.0), true),
        ((4.0, 8.0), (0.0, 4.0), true),
    ];
    let mut result = solve(&curve, &curve, &floor(), tol());
    if let rcad_intersect::CurveCurveIntersection::Found { overlaps, .. } = &mut result {
        overlaps.sort_by(|a, b| {
            let key =
                |o: &rcad_intersect::CurveOverlap| (o.range_first.start(), o.range_first.end());
            key(a).partial_cmp(&key(b)).unwrap()
        });
    }
    only_overlaps(&result, &expected);
}

/// The first side starts at the seam of the closed curve.
#[test]
fn a_side_that_starts_at_a_corner_at_the_seam_overlaps_a_line() {
    let axis = segment([0.0; 3], [8.0, 0.0, 0.0]);
    for x in [2.0, 4.0, 5.0, 8.0] {
        let curve = polyline(&[
            [4.0, 0.0, 0.0],
            [6.0, 0.0, 0.0],
            [x, 3.0, 0.0],
            [4.0, 0.0, 0.0],
        ]);
        let first = ((0.0, 1.0), (4.0, 6.0), true);
        only_overlaps(&solve(&curve, &axis, &floor(), tol()), &[first]);
        let last = ((2.0, 3.0), (4.0, 6.0), false);
        let back = curve.reversed().unwrap();
        only_overlaps(&solve(&back, &axis, &floor(), tol()), &[last]);
        let whole = ((0.0, 3.0), (0.0, 3.0), true);
        only_overlaps(&solve(&curve, &curve, &floor(), tol()), &[whole]);
    }
}

/// Out, back, out and back, so that the ends and the middle are one place.
#[test]
fn a_part_that_comes_back_is_as_long_as_it_gets_far() {
    for (far, is_stretch) in [
        (0.5 * BINARY, false),
        (JUST_UNDER, false),
        (BINARY, true),
        (JUST_OVER, true),
        (3.0, true),
    ] {
        let there = [4.0 + far, 0.0, 0.0];
        let here = [4.0, 0.0, 0.0];
        let curve = polyline(&[here, there, here, there, here]);
        let result = solve(&curve, &curve, &floor(), binary());
        let all = result.overlaps().iter().any(|o| {
            let whole = range(0.0, 4.0);
            o.same_direction && o.range_first == whole && o.range_second == whole
        });
        assert_eq!(all, is_stretch, "{far}: {result:?}");
        if !is_stretch {
            assert!(result.overlaps().is_empty(), "{far}: {result:?}");
            assert_eq!(result.points().len(), 1, "{far}: {result:?}");
        }
    }
    // A figure eight, whose farthest place is no end of a piece.
    let plain = cubic(
        eight(1.0).knots().as_slice(),
        &[
            [0.0, 0.0, 0.0],
            [8.0, 6.0, 0.0],
            [5.0, -8.0, 0.0],
            [0.0, 0.0, 0.0],
            [-7.0, 5.0, 0.0],
            [-5.0, -6.0, 0.0],
            [0.0, 0.0, 0.0],
        ],
    );
    let steps = (0..=100_000).map(|i| f64::from(i) / 50_000.0);
    let gets = steps.map(|t| {
        let p = plain.evaluate(t).unwrap();
        p.x.hypot(p.y)
    });
    let reach = gets.fold(0.0, f64::max);
    for (far, is_stretch) in [(JUST_UNDER, false), (JUST_OVER, true)] {
        let share = far / reach;
        let points = plain.control_points().iter();
        let points = points.map(|p| Point3::new(share * p.x, share * p.y, 0.0));
        let knots = plain.knots().clone();
        let small = NurbsCurve::new(knots, points.collect(), vec![1.0; 7]).unwrap();
        let result = intersect_curve_curve(&small, &small, &floor(), binary()).unwrap();
        if is_stretch {
            expect_overlaps(&result, &[((0.0, 2.0), (0.0, 2.0), true)]);
        } else {
            assert!(result.overlaps().is_empty(), "{result:?}");
        }
    }
}

/// A copy is one stretch through its corners, however sharp they are.
#[test]
fn a_copy_is_one_stretch_through_sharp_corners() {
    for side in [5.0, 0.5, 0.0, -0.5] {
        let curve = polyline(&[
            [0.0, 0.0, 0.0],
            [4.0, 0.0, 0.0],
            [4.0 - 3.0, side, 0.0],
            [4.0 - 3.0, side + 4.0, 0.0],
        ]);
        let result = solve(&curve, &curve, &floor(), tol());
        let all = ((0.0, 3.0), (0.0, 3.0), true);
        let found = result.overlaps().iter().filter(|o| o.same_direction);
        assert_eq!(found.count(), 1, "{result:?}");
        if side != 0.0 {
            expect_overlaps(&result, &[all]);
        }
        let back = curve.reversed().unwrap();
        let result = solve(&curve, &back, &floor(), tol());
        if side != 0.0 {
            expect_overlaps(&result, &[((0.0, 3.0), (0.0, 3.0), false)]);
        }
    }
}

/// Polylines with corners of any kind, some of them closed or traced twice, that
/// go through their sides at uneven speeds.
#[test]
fn random_polylines_overlap_their_copies_all_the_way() {
    let mut random = Random(372);
    for case in 0..60 {
        let mut corners: Vec<[f64; 3]> = (0..3 + random.below(4))
            .map(|_| [random.between(-4.0, 4.0), random.between(-4.0, 4.0), 0.0])
            .collect();
        let shape = random.below(4);
        if shape > 0 {
            corners.push(corners[0]);
        }
        if shape > 1 {
            corners.extend_from_within(1..);
        }
        let mut knots = vec![0.0, 0.0];
        for _ in 1..corners.len() {
            knots.push(knots[knots.len() - 1] + random.between(0.3, 2.0));
        }
        let end = knots[knots.len() - 1];
        knots.push(end);
        let points: Vec<Point3> = corners.iter().map(|&p| point(p)).collect();
        let weights = vec![1.0; points.len()];
        let knots = KnotVector::new(1, knots).unwrap();
        let curve = NurbsCurve::new(knots, points, weights).unwrap();
        let (higher, _) = curve.elevate_degree().unwrap();
        let back = higher.reversed().unwrap();
        for (copy, forward) in [(&curve, true), (&higher, true), (&back, false)] {
            let result = intersect_curve_curve(&curve, copy, &floor(), tol()).unwrap();
            let is_all = |r: geometry::ParameterRange| r.start() < 1e-6 && r.end() > end - 1e-6;
            let all = result.overlaps().iter().any(|o| {
                is_all(o.range_first) && is_all(o.range_second) && o.same_direction == forward
            });
            assert!(all, "case {case}, {forward}: {corners:?} {result:?}");
        }
    }
}

#[test]
fn a_part_long_on_one_curve_and_short_on_the_other_is_a_point() {
    let slanted = |half: f64| polyline(&[[4.0 - half, -half, 0.0], [4.0 + half, half, 0.0]]);
    for axis in straight([0.0; 3], [8.0, 0.0, 0.0]) {
        let result = solve(&slanted(0.5 * JUST_UNDER), &*axis, &floor(), binary());
        assert_eq!(result.points().len(), 1, "{result:?}");
        assert_eq!(result.points()[0].contact, Tangent);
        assert!(result.overlaps().is_empty(), "{result:?}");
        let result = solve(&slanted(0.5 * BINARY), &*axis, &floor(), binary());
        assert_eq!(result.overlaps().len(), 1, "{result:?}");
        assert!(result.points().is_empty(), "{result:?}");
    }
}

/// The spline starts where it comes by again later.
#[test]
fn an_end_elsewhere_on_a_curve_is_no_end_of_a_stretch() {
    let curve = polyline(&[
        [4.0, 0.0, 0.0],
        [4.0, 3.0, 0.0],
        [0.0, 3.0, 0.0],
        [0.0, 0.0, 0.0],
        [8.0, 0.0, 0.0],
    ]);
    for part in straight([4.0, 0.0, 0.0], [8.0, 0.0, 0.0]) {
        let d = part.domain();
        let result = solve(&curve, &*part, &floor(), tol());
        expect_overlaps(&result, &[((3.5, 4.0), (d.start(), d.end()), true)]);
        assert_eq!(result.points().len(), 1, "{result:?}");
    }
}

/// The control points are the same and the curves are not.
#[test]
fn splines_that_differ_in_their_weights_alone_are_no_copies() {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let with = |height: f64, weight: f64| {
        let points = [[0.0; 3], [4.0, height, 0.0], [8.0, 0.0, 0.0]];
        let points = points.map(point).to_vec();
        NurbsCurve::new(knots.clone(), points, vec![1.0, weight, 1.0]).unwrap()
    };
    // The second hardly turns, so that it is compared as a whole.
    for (height, weights) in [(6.0, [0.7, 1.4]), (0.2, [0.98, 1.02])] {
        for weight in weights {
            let result = solve(&with(height, 1.0), &with(height, weight), &floor(), tol());
            only_points(&result, &[(0.0, 0.0, Tangent), (1.0, 1.0, Tangent)]);
        }
    }
}

/// A straight way as a line and as splines that are followed, or measured
/// against, beside a spline over parameters near 0.
pub fn straight(a: [f64; 3], b: [f64; 3]) -> Vec<Box<dyn Curve>> {
    let mut ways: Vec<Box<dyn Curve>> = vec![Box::new(segment(a, b))];
    for (from, to) in [(-9.0, -7.0), (0.0, 1.0), (0.0, 20.0), (9.0, 12.0)] {
        let knots = KnotVector::new(1, vec![from, from, to, to]).unwrap();
        let points = vec![point(a), point(b)];
        ways.push(Box::new(
            NurbsCurve::new(knots, points, vec![1.0; 2]).unwrap(),
        ));
    }
    ways
}

/// `(4 s^2, 2 s^3)`, with its cusp at the origin at `s = 0`.
fn cusp() -> NurbsCurve {
    let third = 4.0 / 3.0;
    cubic(
        &[-1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0],
        &[
            [4.0, -2.0, 0.0],
            [-third, 2.0, 0.0],
            [-third, -2.0, 0.0],
            [4.0, 2.0, 0.0],
        ],
    )
}

/// The cusp inside a piece, at its middle, and at a knot; and a way straight out
/// and back.
fn tips() -> Vec<NurbsCurve> {
    let out = |back: f64| polyline(&[[4.0, 0.0, 0.0], [0.0; 3], [back, 0.0, 0.0]]);
    vec![
        cusp().restrict(range(-1.0, 0.7)).unwrap(),
        cusp().restrict(range(-0.6, 0.97)).unwrap(),
        cusp(),
        cusp().insert_knot(0.0, 1).unwrap(),
        cusp().insert_knot(0.0, 3).unwrap(),
        out(4.0),
        out(1.5),
    ]
}

#[test]
fn a_copy_is_one_stretch_over_a_cusp() {
    for tip in tips().iter().take(5) {
        let all = tip.domain();
        let all = (all.start(), all.end());
        only_overlaps(&solve(tip, tip, &floor(), tol()), &[(all, all, true)]);
        for (from, to) in [(-0.5, 0.25), (-0.3, 0.6)] {
            let part = tip.restrict(range(from, to)).unwrap();
            let result = solve(tip, &part, &floor(), tol());
            only_overlaps(&result, &[((from, to), (from, to), true)]);
            let back = part.reversed().unwrap();
            let result = solve(tip, &back, &floor(), tol());
            only_overlaps(&result, &[((from, to), (from, to), false)]);
        }
    }
}

/// The two arms of a tip are on one side of what passes it.
#[test]
fn what_passes_a_tip_touches_it_however_it_is_given() {
    let within = tol().linear();
    for (i, tip) in tips().iter().enumerate() {
        for share in [0.02, 0.97, 0.9999, -0.02, -0.9] {
            for lean in [0.1, -0.7] {
                let x = -share * within;
                let (a, b) = ([x - 3.0 * lean, -3.0, 0.0], [x + 2.7 * lean, 2.7, 0.0]);
                for way in straight(a, b) {
                    let result = solve(tip, &*way, &floor(), tol());
                    let what = format!("{i} {share} {lean} {:?}: {result:?}", way.domain());
                    assert_eq!(result.points().len(), 1, "{what}");
                    assert_eq!(result.points()[0].contact, Tangent, "{what}");
                }
            }
        }
        for share in [1.0 + 1e-3, 1.5] {
            for way in straight([-share * within, -3.0, 0.0], [-share * within, 3.0, 0.0]) {
                assert!(solve(tip, &*way, &floor(), tol()).is_empty());
            }
        }
    }
}

/// Back by less than the tolerance, a tip has got past a curve and stays there.
#[test]
fn a_tip_that_ends_past_a_curve_crosses_it() {
    for (back, contact) in [(0.25, Transversal), (4.0, Tangent)] {
        let slanted = |x: f64, y: f64| [x * BINARY, y * BINARY, 0.0];
        // To 0.75 of the tolerance past the line, and back almost along it.
        let tip = polyline(&[
            slanted(1000.0, 300.0),
            slanted(0.0, 0.0),
            slanted(back, 0.3 * back),
        ]);
        for way in straight(slanted(-2000.0, 0.75), slanted(2000.0, 0.75)) {
            let line = solve(&tip, &*way, &floor(), binary());
            let [found] = line.points() else {
                panic!("{line:?}");
            };
            assert_eq!(
                found.contact,
                contact,
                "{back}: {:?} {line:?}",
                way.domain()
            );
        }
    }
}

#[test]
fn two_tips_touch() {
    let half = 0.5 * BINARY;
    let there = |x: f64, y: f64| polyline(&[[4.0, y, 0.0], [x, y, 0.0], [4.0, y, 0.0]]);
    let from_left = |x: f64| polyline(&[[-4.0, 0.0, 0.0], [x, 0.0, 0.0], [-4.0, 0.0, 0.0]]);
    let from_below = |y: f64| polyline(&[[0.0, -4.0, 0.0], [0.0, y, 0.0], [0.0, -4.0, 0.0]]);
    for x in [-half, 0.0, half] {
        for other in [
            from_left(0.0),
            from_below(half),
            from_below(0.0),
            from_below(-half),
        ] {
            let result = solve(&there(x, 0.0), &other, &floor(), binary());
            assert_eq!(result.points().len(), 1, "{result:?}");
            assert_eq!(result.points()[0].contact, Tangent);
            let result = solve(&cusp(), &other, &floor(), binary());
            assert_eq!(result.points().len(), 1, "{result:?}");
            assert_eq!(result.points()[0].contact, Tangent);
        }
    }
}

/// How far to the left of the way from `a` to `b` a point is.
pub fn left_of(a: [f64; 3], b: [f64; 3], p: [f64; 3]) -> f64 {
    let (u, v) = ([b[0] - a[0], b[1] - a[1]], [p[0] - a[0], p[1] - a[1]]);
    (u[0] * v[1] - u[1] * v[0]) / u[0].hypot(u[1])
}

/// A corner less than the tolerance from a straight way crosses it if its two
/// arms end on two sides of it, whichever of the two curves is followed.
#[test]
fn random_corners_meet_a_straight_spline_as_their_arms_lie() {
    let mut random = Random(370);
    let within = tol().linear();
    let mut seen = [0, 0];
    for case in 0..200 {
        let first = random.between(0.0, std::f64::consts::TAU);
        // Down to a wedge of 0.01 radians, and up to nearly straight.
        let wedge = 10f64.powf(random.between(-2.0, 0.49));
        let arm = |angle: f64, long: f64| [long * angle.cos(), long * angle.sin(), 0.0];
        let (p, q) = (
            arm(first, random.between(2.0, 4.0)),
            arm(first + wedge, random.between(2.0, 4.0)),
        );
        let corner = polyline(&[p, [0.0; 3], q]);
        let way = random.between(0.0, std::f64::consts::TAU);
        let (sin, cos) = way.sin_cos();
        let aside = within * random.between(-0.97, 0.97);
        let at = |long: f64| [long * cos - aside * sin, long * sin + aside * cos, 0.0];
        let (a, b) = (at(-3.0), at(2.7));
        let sides = [left_of(a, b, p), left_of(a, b, q)];
        // An arm nearly along the way is near it for long.
        if sides.iter().any(|s| s.abs() < 0.05) {
            continue;
        }
        let contact = if sides[0] * sides[1] < 0.0 {
            Transversal
        } else {
            Tangent
        };
        for way in straight(a, b) {
            let result = solve(&corner, &*way, &floor(), tol());
            let what = format!("case {case}, wedge {wedge}: {:?} {result:?}", way.domain());
            let odd = result.points().iter().filter(|p| p.contact == Transversal);
            assert_eq!(
                odd.count() % 2,
                usize::from(contact == Transversal),
                "{what}"
            );
            if result.points().len() == 1 {
                seen[usize::from(contact == Tangent)] += 1;
                expect_contact(result.points()[0].contact, contact, &what);
            }
        }
    }
    assert!(seen.iter().all(|&count| count > 100), "{seen:?}");
}

fn expect_contact(found: Contact, expected: Contact, what: &str) {
    assert_eq!(found, expected, "{what}");
}

#[test]
fn random_ways_past_a_cusp_touch_it() {
    let mut random = Random(371);
    let within = tol().linear();
    let mut touched = 0;
    for case in 0..40 {
        let tips = tips();
        let tip = &tips[random.below(tips.len())];
        // Not nearly along the arms, which head for the right.
        let way = random.between(0.8, std::f64::consts::PI - 0.8);
        let (sin, cos) = way.sin_cos();
        let aside = within * random.between(0.02, 0.97);
        let at = |long: f64| [long * cos - aside * sin, long * sin + aside * cos, 0.0];
        for way in straight(at(-3.0), at(2.7)) {
            let result = solve(tip, &*way, &floor(), tol());
            let what = format!("case {case}: {tip:?} {:?} {result:?}", way.domain());
            assert_eq!(result.points().len(), 1, "{what}");
            assert_eq!(result.points()[0].contact, Tangent, "{what}");
            touched += 1;
        }
    }
    assert_eq!(touched, 200);
}

/// It stops short of a corner and would go through one arm, or both, before it
/// has gone on for the tolerance.
#[test]
fn an_end_that_heads_through_both_arms_of_a_corner_touches_it() {
    let at = |x: f64, y: f64| [x * BINARY, y * BINARY, 0.0];
    let corner = polyline(&[at(3000.0, 0.0), [0.0; 3], at(3000.0, 1500.0)]);
    // The arms are 0.25 of the tolerance apart there.
    for (short, contact) in [
        (0.25, Tangent),
        (0.7, Tangent),
        (0.8, Transversal),
        (0.95, Transversal),
        (1.05, Tangent),
    ] {
        for way in straight(at(0.5, 3000.0), at(0.5, 0.25 + short)) {
            let result = solve(&corner, &*way, &floor(), binary());
            let what = format!("{short}: {:?} {result:?}", way.domain());
            assert_eq!(result.points().len(), 1, "{what}");
            assert_eq!(result.points()[0].contact, contact, "{what}");
        }
    }
}

/// The curve over parameters `by` further on, so that it is the one followed.
fn later(curve: &NurbsCurve, by: f64) -> NurbsCurve {
    let knots = curve.knots().as_slice().iter().map(|t| t + by);
    let knots = KnotVector::new(curve.degree(), knots.collect()).unwrap();
    let points = curve.control_points().to_vec();
    NurbsCurve::new(knots, points, curve.weights().to_vec()).unwrap()
}

/// Each is a tip whose second arm ends before it leaves the other.
#[test]
fn two_tips_that_end_beside_each_other_are_answered_or_refused() {
    let half = 0.5 * BINARY;
    let one = polyline(&[[4.0, 0.0, 0.0], [0.0; 3], [half, 0.0, 0.0]]);
    let two = polyline(&[[0.0, 4.0, 0.0], [0.0, -half, 0.0], [0.0, 0.0, 0.0]]);
    // Straight on from its end each only gets further from the other.
    let result = solve(&one, &two, &floor(), binary());
    assert_eq!(result.points().len(), 1, "{result:?}");
    assert_eq!(result.points()[0].contact, Tangent);
    // One that comes out where it went in has crossed the other twice or not at
    // all.
    let below = [0.0, -4.0, 0.0];
    let full = polyline(&[below, [0.0, half, 0.0], below]);
    let result = solve(&one, &full, &floor(), binary());
    assert_eq!(result.points().len(), 1, "{result:?}");
    assert_eq!(result.points()[0].contact, Tangent);
    let moved = later(&full, 9.0);
    let result = solve(&one, &moved, &floor(), binary());
    assert_eq!(result.points().len(), 1, "{result:?}");
    assert_eq!(result.points()[0].contact, Tangent);
}
