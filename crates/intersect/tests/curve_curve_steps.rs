//! Splines that run fast over their parameter, far from 0, so that the steps
//! between neighbouring parameters count beside the tolerance.

use crate::curve_curve_splines::{graph, polyline};
use crate::curve_curve_support::{binary, floor, only_points, round, segment, solve};
use crate::curve_roots::{BINARY, JUST_OVER, point};
use crate::fixtures::tol;
use crate::splines::{Random, Twin};
use geometry::Curve;
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};
use rcad_intersect::Contact::{Tangent, Transversal};
use rcad_intersect::{Contact, IntersectError, intersect_curve_curve};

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
    assert!(is_refused(&wider(0.9)));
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
