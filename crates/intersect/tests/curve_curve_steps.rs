//! Splines that run fast over their parameter, far from 0, so that the steps
//! between neighbouring parameters count beside the tolerance; and long curves
//! that are one up to a knot.

use crate::curve_curve_splines::{graph, polyline, product_of};
use crate::curve_curve_support::{binary, circle, floor, only_points, round, segment, solve};
use crate::curve_roots::{BINARY, JUST_OVER, point};
use crate::fixtures::{range, tol};
use crate::splines::{Random, Twin};
use geometry::{Curve, Point3};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};
use rcad_intersect::Contact::{Tangent, Transversal};
use rcad_intersect::{Contact, CurveCurveIntersection, IntersectError, intersect_curve_curve};
use std::time::{Duration, Instant};

/// One Bezier curve over `at` to `at + width`.
fn over(at: f64, width: f64, points: &[[f64; 2]], weights: &[f64]) -> NurbsCurve {
    let degree = points.len() - 1;
    let mut knots = vec![at; degree + 1];
    knots.resize(2 * degree + 2, at + width);
    let points = points.iter().map(|p| point([p[0], p[1], 0.0])).collect();
    NurbsCurve::new(
        KnotVector::new(degree, knots).unwrap(),
        points,
        weights.to_vec(),
    )
    .unwrap()
}

fn is_refused(a: &dyn Curve, b: &dyn Curve, tolerance: Tolerance) -> bool {
    [(a, b), (b, a)].into_iter().all(|(a, b)| {
        let result = intersect_curve_curve(a, b, &floor(), tolerance);
        matches!(result, Err(IntersectError::BudgetExceeded { .. }))
    })
}

fn contacts(a: &dyn Curve, b: &dyn Curve) -> Vec<Contact> {
    let result = solve(a, b, &floor(), tol());
    assert!(result.overlaps().is_empty(), "{result:?}");
    result.points().iter().map(|p| p.contact).collect()
}

/// A straight and a bent curve from `(-l, 0)` to `(l, 0)`.
fn fast(l: f64, at: f64, width: f64) -> [NurbsCurve; 2] {
    let third = l / 3.0;
    let bent = [[-l, 0.0], [-third, 0.4 * l], [third, -0.3 * l], [l, 0.0]];
    [
        over(at, width, &[[-l, 0.0], [l, 0.0]], &[1.0; 2]),
        over(at, width, &bent, &[1.0; 4]),
    ]
}

/// Neighbouring parameters are up to a 20th of the tolerance apart on the
/// curves.
#[test]
fn a_fast_spline_far_from_zero_crosses_a_line_and_a_spline() {
    let mut random = Random(381);
    for (l, at, width) in [
        (1e3, 1e4, 0.01),
        (1e4, 1e3, 0.01),
        (1e4, 1e4, 0.1),
        (10.0, 1e3, 1e-5),
    ] {
        for case in 0..25 {
            let x = random.between(-0.7, 0.7) * l;
            let (a, b) = ([x, -l, 0.0], [x + 0.2 * l, l, 0.0]);
            let line = segment(a, b);
            let ends = polyline(&[a, b]);
            for curve in fast(l, at, width) {
                for other in [&line as &dyn Curve, &ends] {
                    let found = contacts(&curve, other);
                    assert_eq!(found, [Transversal], "{l} {at} {width} {case}: {x}");
                }
            }
        }
    }
}

/// Here one step of the parameter is over the tolerance, so that no parameter may
/// be near the crossing.
#[test]
fn a_spline_whose_steps_are_over_the_tolerance_is_refused() {
    let mut random = Random(382);
    for case in 0..60 {
        let x = random.between(-7e3, 7e3);
        let line = segment([x, -1e4, 0.0], [x + 2e3, 1e4, 0.0]);
        for curve in fast(1e4, 1e4, 0.001) {
            assert!(is_refused(&curve, &line, tol()), "{case}: {x}");
        }
    }
    let [straight, _] = fast(1e4, 1e4, 0.001);
    let along = segment([-1e4, 0.0, 0.0], [1e4, 0.0, 0.0]);
    assert!(is_refused(&straight, &along, tol()));
}

/// A step counts as `2^-52` of the parameter: here `2^-39`, over which a curve of
/// `length` in `2^-7` goes `length * 2^-32`.
#[test]
fn steps_of_a_sixteenth_of_the_tolerance_are_refused_and_less_are_not() {
    let tolerance = Tolerance::new(BINARY, 1e-11).unwrap();
    let limit = BINARY / 16.0 * 2f64.powi(32);
    let line = segment([1.0, -8.0, 0.0], [2.0, 8.0, 0.0]);
    let of = |length: f64| {
        let (end, width) = (8192.0, 1.0 / 128.0);
        let points = [[0.0, 0.0], [length, 0.0]];
        over(end - width, width, &points, &[1.0; 2])
    };
    for length in [0.5 * limit, limit * (1.0 - 1e-12)] {
        let result = solve(&of(length), &line, &floor(), tolerance);
        assert_eq!(result.points().len(), 1, "{length}: {result:?}");
        assert_eq!(result.points()[0].contact, Transversal, "{length}");
    }
    for length in [limit, limit * (1.0 + 1e-12), 40.0 * limit] {
        assert!(is_refused(&of(length), &line, tolerance), "{length}");
    }
}

/// Only what is near the other curve counts.
#[test]
fn a_spline_too_fast_where_the_other_is_not_is_solved() {
    let line = segment([5.0, -8.0, 0.0], [5.0, 8.0, 0.0]);
    let knots = vec![9999.0, 9999.0, 10_000.0, 10_000.001, 10_000.001];
    let points = [[0.0; 3], [10.0, 0.0, 0.0], [20_000.0, 0.0, 0.0]].map(point);
    let knots = KnotVector::new(1, knots).unwrap();
    let curve = NurbsCurve::new(knots, points.to_vec(), vec![1.0; 3]).unwrap();
    assert_eq!(contacts(&curve, &line), [Transversal]);
    let away = segment([50.0, -8.0, 0.0], [50.0, 8.0, 0.0]);
    assert!(is_refused(&curve, &away, tol()));
    let beyond = segment([50.0, 1.0, 0.0], [90.0, 8.0, 0.0]);
    assert!(solve(&curve, &beyond, &floor(), tol()).is_empty());
}

/// An end that stops short of a fast spline still gets there if it is less than
/// the tolerance away. The nearest parameter is up to a 40th of the tolerance
/// aside, which adds 0.0003 of the tolerance to that distance.
#[test]
fn an_end_beside_a_fast_spline_crosses_strictly_under_the_tolerance() {
    let tolerance = Tolerance::new(BINARY, 1e-11).unwrap();
    let [straight, _] = fast(102_400.0, 8192.0, 1.0 / 128.0);
    for (short, crosses) in [
        (0.9 * BINARY, true),
        (0.99 * BINARY, true),
        (0.999 * BINARY, true),
        (BINARY, false),
        (JUST_OVER, false),
    ] {
        let line = segment([3.0, 8.0, 0.0], [3.0, short, 0.0]);
        let result = solve(&straight, &line, &floor(), tolerance);
        let found: Vec<Contact> = result.points().iter().map(|p| p.contact).collect();
        let expected = if crosses { vec![Transversal] } else { vec![] };
        assert_eq!(found, expected, "{short}");
    }
}

/// The parameters are the same curve's, `width` times as wide and `at` further on.
#[test]
fn random_uneven_splines_meet_alike_over_any_parameters() {
    let mut random = Random(383);
    let mut met = 0;
    for case in 0..90 {
        let l = 5000.0;
        let points: Vec<[f64; 2]> = (0..4)
            .map(|i| [(f64::from(i) / 1.5 - 1.0) * l, random.between(-l, l)])
            .collect();
        let weights: Vec<f64> = (0..4).map(|_| random.between(0.05, 3.0)).collect();
        let radius = random.between(0.2, 0.9) * l;
        let ring = round(random.between(-0.5, 0.5) * l, 0.0, radius);
        let spline = Twin::circle(ring).spline;
        let plain = over(0.0, 1.0, &points, &weights);
        let expected = contacts(&plain, &ring);
        met += expected.len();
        for (at, width) in [(1000.0, 1526.0), (1000.0, 0.5), (-1e4, 4.0)] {
            let moved = over(at, width, &points, &weights);
            let back = moved.reversed().unwrap();
            let mut reversed = expected.clone();
            reversed.reverse();
            for other in [&ring as &dyn Curve, &spline] {
                assert_eq!(contacts(&moved, other), expected, "{case}: {at} {width}");
                assert_eq!(contacts(&back, other), reversed, "{case}: {at} {width}");
            }
        }
    }
    assert!(met > 60, "{met}");
}

/// An arc of `turn` as a spline that goes on straight for `tail`, over one
/// parameter more.
fn with_tail(radius: f64, turn: f64, tail: f64) -> (NurbsCurve, f64) {
    let arc = circle([0.0; 3], [1.0, 0.0, 0.0], radius, (0.0, turn));
    let along = arc.derivatives(turn, 1).unwrap().get(1).unwrap();
    let end = arc.evaluate(turn).unwrap();
    let spline = Twin::circle(arc).spline;
    let mut knots = spline.knots().as_slice().to_vec();
    let last = knots[knots.len() - 1];
    knots.pop();
    knots.extend([last + 1.0; 3]);
    let mut points: Vec<Point3> = spline.control_points().to_vec();
    let mut weights = spline.weights().to_vec();
    let weight = weights[weights.len() - 1];
    for share in [0.5, 1.0] {
        points.push(end + along * (share * tail / radius));
        weights.push(weight);
    }
    let knots = KnotVector::new(2, knots).unwrap();
    (NurbsCurve::new(knots, points, weights).unwrap(), last)
}

#[test]
fn a_long_arc_with_a_tail_runs_along_its_circle_up_to_the_knot() {
    for (radius, turns) in [(8.0, [0.5, 3.0]), (1e3, [1.5, 3.0]), (1e4, [0.5, 1.5])] {
        for turn in turns {
            let (curve, knot) = with_tail(radius, turn, 0.3 * radius);
            let start = curve.domain().start();
            let ring = round(0.0, 0.0, radius);
            let spline = Twin::circle(ring).spline;
            for other in [&ring as &dyn Curve, &spline] {
                let one = intersect_curve_curve(&curve, other, &floor(), tol()).unwrap();
                let two = intersect_curve_curve(other, &curve, &floor(), tol()).unwrap();
                let shared = [
                    (&one, one.overlaps()[0].range_first),
                    (&two, two.overlaps()[0].range_second),
                ];
                for (result, range) in shared {
                    assert!(result.points().is_empty(), "{radius} {turn}: {result:?}");
                    assert_eq!(result.overlaps().len(), 1, "{radius} {turn}: {result:?}");
                    assert_eq!((range.start(), range.end()), (start, knot), "{result:?}");
                }
            }
            let along = intersect_curve_curve(&curve, &ring, &floor(), tol()).unwrap();
            let on_ring = along.overlaps()[0].range_second;
            assert!((on_ring.end() - turn).abs() < 1e-9, "{along:?}");
        }
    }
}

/// A circle of 10 m, and one that is wider by a share of the tolerance or a part of it.
#[test]
fn large_splines_side_by_side_share_a_stretch_or_are_refused() {
    let ring = Twin::circle(round(0.0, 0.0, 1e4)).spline;
    let wider = |by: f64| Twin::circle(round(0.0, 0.0, 1e4 + by * tol().linear())).spline;
    // Once each: a refusal takes a million steps.
    let is_refused = |other: &NurbsCurve| {
        let result = intersect_curve_curve(&ring, other, &floor(), tol());
        matches!(result, Err(IntersectError::BudgetExceeded { .. }))
    };
    let near = wider(0.9);
    let part = near.restrict(range(0.1, 6.2)).unwrap();
    for other in [&near, &part] {
        let result = intersect_curve_curve(&ring, other, &floor(), tol()).unwrap();
        assert!(result.points().is_empty(), "{result:?}");
        assert_eq!(result.overlaps().len(), 1, "{result:?}");
        assert_eq!(result.overlaps()[0].range_second, other.domain());
    }
    assert!(is_refused(&wider(1.1)));
}

/// The parabola would touch the axis `short` after its end. Straight on from
/// there it would get to the axis in half of that, and through.
#[test]
fn an_end_that_bends_away_before_it_crosses_touches() {
    for share in [0.25, 1.0, 1.9, 1.999] {
        let short = share * BINARY;
        let (low, high) = (4.0 - 2.0 * short.sqrt().max(1.0), 4.0 - short);
        let height = |x: f64| (x - 4.0) * (x - 4.0);
        let middle = (low - 4.0) * (high - 4.0);
        let points = [
            [low, height(low)],
            [0.5 * (low + high), middle],
            [high, height(high)],
        ];
        let curve = over(low, high - low, &points, &[1.0; 3]);
        let tolerance = Tolerance::new(BINARY, 1e-11).unwrap();
        let axis = segment([0.0; 3], [8.0, 0.0, 0.0]);
        for other in [&axis as &dyn Curve, &graph(&[0.0; 3])] {
            let result = solve(&curve, other, &floor(), tolerance);
            only_points(&result, &[(high, high, Tangent)]);
        }
    }
}

/// The parabola gets `share` of its height at the end past the axis `short` after
/// that. Bending on twice as fast it would get there with half of it.
#[test]
fn an_end_crosses_only_if_it_would_while_it_bent_twice_as_fast() {
    for (share, expected) in [(0.99, Tangent), (1.01, Transversal)] {
        for short in [0.5 * BINARY, 1.5 * BINARY] {
            let (low, high) = (3.0, 4.0 - short);
            let deep = 0.5 * share * short * short;
            let height = |x: f64| (x - 4.0) * (x - 4.0) - deep;
            let middle = (low - 4.0) * (high - 4.0) - deep;
            let points = [
                [low, height(low)],
                [0.5 * (low + high), middle],
                [high, height(high)],
            ];
            let curve = over(low, high - low, &points, &[1.0; 3]);
            let axis = segment([0.0; 3], [8.0, 0.0, 0.0]);
            for other in [&axis as &dyn Curve, &graph(&[0.0; 3])] {
                let result = solve(&curve, other, &floor(), binary());
                only_points(&result, &[(high, high, expected)]);
            }
        }
    }
}

/// The other passes at `by` over a side that is 2 mm long, and crosses it. Beside
/// a fast one that is no more than rounding may be, so it could be one with it.
#[test]
fn a_side_that_may_be_one_with_a_line_by_its_steps_is_refused() {
    let points = [[-1.0, 5.0, 0.0], [-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]].map(point);
    let sides = |width: f64| {
        let end = 8192.0;
        let knots = vec![end - 2.0 * width, end - 2.0 * width, end - width, end, end];
        let knots = KnotVector::new(1, knots).unwrap();
        NurbsCurve::new(knots, points.to_vec(), vec![1.0; 3]).unwrap()
    };
    let slanted = |by: f64| segment([-1.0, -by, 0.0], [1.0, by, 0.0]);
    let wide = |by: f64| segment([-2.0, -2.0 * by, 0.0], [2.0, 2.0 * by, 0.0]);
    let (slow, quick) = (sides(1.0), sides(2f64.powi(-15)));
    let by = 0.25 * tol().linear();
    assert_eq!(contacts(&slow, &wide(by)).len(), 1);
    assert!(is_refused(&quick, &wide(by), tol()));
    // At one end this is too far to be one, whatever the other end is.
    let aside = segment([-2.0, -0.4 * by, 0.0], [3.0, 6.6 * by, 0.0]);
    for curve in [&slow, &quick] {
        assert_eq!(contacts(curve, &aside).len(), 1);
    }
    // Ends of both bound what they share, however fast one is.
    for curve in [&slow, &quick] {
        let along = intersect_curve_curve(curve, &slanted(0.0), &floor(), tol()).unwrap();
        assert_eq!(along.overlaps().len(), 1, "{along:?}");
        let along = intersect_curve_curve(curve, &wide(0.0), &floor(), tol()).unwrap();
        assert_eq!(along.overlaps().len(), 1, "{along:?}");
    }
}

/// The rounding of a place counts as `2^-48` of its distance from the origin,
/// which at `2^34` mm is a sixteenth of this tolerance.
#[test]
fn places_that_round_by_a_sixteenth_of_the_tolerance_are_refused() {
    let tolerance = Tolerance::new(BINARY, 1e-11).unwrap();
    let limit = 2f64.powi(34);
    let level = |end: f64| polyline(&[[end - 16.0, 0.0, 0.0], [end, 0.0, 0.0]]);
    let steep = |end: f64| segment([end - 8.0, -8.0, 0.0], [end - 8.0, 8.0, 0.0]);
    for end in [0.5 * limit, limit - 1.0] {
        let result = solve(&level(end), &steep(end), &floor(), tolerance);
        only_points(&result, &[(0.5, 8.0, Transversal)]);
    }
    for end in [limit, limit + 1.0, 64.0 * limit] {
        assert!(is_refused(&level(end), &steep(end), tolerance), "{end}");
    }
}

/// The spline meets the line at nine even places up to its knot at 8, by half the
/// tolerance on either side between them, and then leaves it.
#[test]
fn a_spline_that_weaves_about_a_line_up_to_a_knot_shares_no_stretch() {
    let roots: Vec<f64> = (0..=8).map(f64::from).collect();
    let height = |x: f64| roots.iter().map(|root| x - root).product::<f64>();
    let highest = (0..=800).map(|i| height(f64::from(i) / 100.0).abs());
    let lead = 0.5 * tol().linear() / highest.fold(0.0, f64::max);
    let mut points: Vec<Point3> = graph(&product_of(lead, &roots, 9))
        .control_points()
        .to_vec();
    points.extend((1..=9).map(|i| point([8.0 + f64::from(i), f64::from(i), 0.0])));
    let knots = [vec![0.0; 10], vec![8.0; 9], vec![16.0; 10]].concat();
    let count = points.len();
    let knots = KnotVector::new(9, knots).unwrap();
    let curve = NurbsCurve::new(knots, points, vec![1.0; count]).unwrap();
    let line = segment([-4.0, 0.0, 0.0], [20.0, 0.0, 0.0]);
    assert_eq!(contacts(&curve, &line).len(), 1);
}

/// The result, if it comes in time. Each pair below takes up to about 10 seconds in a
/// debug build. Without a sorted lookup for each knot each takes over five minutes.
fn in_time(a: &NurbsCurve, b: &NurbsCurve) -> Result<CurveCurveIntersection, IntersectError> {
    let start = Instant::now();
    let result = intersect_curve_curve(a, b, &floor(), tol());
    let elapsed = start.elapsed();
    assert!(elapsed < Duration::from_secs(150), "{elapsed:?}");
    result
}

/// Many knots, at each of which the two could part.
#[test]
fn long_polylines_that_share_their_middle_are_solved_in_time() {
    let count = 2000;
    let middle = (0..count).map(|i| {
        let angle = 6.0 * f64::from(i) / f64::from(count);
        [100.0 * angle.cos(), 70.0 * angle.sin(), 0.0]
    });
    let middle: Vec<[f64; 3]> = middle.collect();
    let between = |start: [f64; 3], end: [f64; 3]| {
        let mut points = vec![start];
        points.extend(&middle);
        points.push(end);
        polyline(&points)
    };
    let one = between([110.0, 8.0, 0.0], [120.0, -40.0, 0.0]);
    let two = between([130.0, 5.0, 0.0], [118.0, -27.0, 0.0]);
    let result = in_time(&one, &two).unwrap();
    assert!(result.points().is_empty(), "{:?}", result.points());
    let shared = range(1.0, f64::from(count));
    let overlaps = result.overlaps();
    assert_eq!(overlaps.len(), 1, "{overlaps:?}");
    assert_eq!(
        (overlaps[0].range_first, overlaps[0].range_second),
        (shared, shared)
    );
}

/// Each piece of one is near each of the other, so they join in 90,000 places.
#[test]
fn two_tangles_inside_the_tolerance_are_solved_in_time() {
    let mut random = Random(384);
    let half = 0.45 * tol().linear();
    let mut place = || {
        [
            random.between(-half, half),
            random.between(-half, half),
            0.0,
        ]
    };
    let tangle: Vec<[f64; 3]> = (0..14).map(|_| place()).collect();
    let knots: Vec<f64> = (0..=13).map(f64::from).collect();
    let knots = KnotVector::new(3, [vec![0.0; 3], knots, vec![13.0; 3]].concat()).unwrap();
    let between = |start: [f64; 3], end: [f64; 3]| {
        let mut points = vec![point(start)];
        points.extend(tangle.iter().copied().map(point));
        points.push(point(end));
        NurbsCurve::new(knots.clone(), points, vec![1.0; 16]).unwrap()
    };
    let one = between([-10.0, 3.0, 0.0], [10.0, 4.0, 0.0]);
    let two = between([-9.0, -5.0, 0.0], [8.0, 7.0, 0.0]);
    let result = in_time(&one, &two).unwrap();
    assert_eq!(result.points().len(), 1, "{result:?}");
    assert!(result.overlaps().is_empty(), "{result:?}");
}

/// Every side of one is on every side of the other.
#[test]
fn polylines_to_and_fro_over_one_side_are_solved_or_refused_in_time() {
    let folded = |count: usize| -> NurbsCurve {
        let points = (0..count).map(|i| [if i % 2 == 0 { 0.0 } else { 5.0 }, 0.0, 0.0]);
        polyline(&points.collect::<Vec<_>>())
    };
    let result = in_time(&folded(40), &folded(41)).unwrap();
    assert!(result.points().is_empty(), "{:?}", result.points());
    assert_eq!(result.overlaps().len(), 78);
    let refused = in_time(&folded(300), &folded(301));
    assert!(matches!(
        refused,
        Err(IntersectError::BudgetExceeded { .. })
    ));
}
