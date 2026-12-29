//! Splines with lines, circles, ellipses and each other, on a plane and on a
//! cylinder. The places where they meet are chosen first, and the curves built
//! from them.

use crate::curve_curve_support::{
    binary, expect_points, floor, only_points, oval, round, segment, solve,
};
use crate::curve_roots::{BINARY, JUST_OVER, JUST_UNDER, point};
use crate::fixtures::{UnevaluableCurve, tol};
use crate::splines::Twin;
use geometry::{Curve, Point3};
use nurbs::{KnotVector, NurbsCurve};
use rcad_intersect::Contact::{Tangent, Transversal};
use rcad_intersect::{IntersectError, intersect_curve_curve};

fn spline(degree: usize, knots: &[f64], points: &[[f64; 3]]) -> NurbsCurve {
    let weights = vec![1.0; points.len()];
    let points = points.iter().map(|&p| point(p)).collect();
    let knots = KnotVector::new(degree, knots.to_vec()).unwrap();
    NurbsCurve::new(knots, points, weights).unwrap()
}

/// The spline of degree 1 through `points` at the parameters 0, 1, 2 and so on.
pub fn polyline(points: &[[f64; 3]]) -> NurbsCurve {
    let mut knots = vec![0.0];
    knots.extend((0..points.len()).map(|i| i as f64));
    knots.push((points.len() - 1) as f64);
    spline(1, &knots, points)
}

/// The Bernstein coefficients on 0 to 8 of `lead` times the product of
/// `x - root`, raised to `degree`.
pub fn product_of(lead: f64, roots: &[f64], degree: usize) -> Vec<f64> {
    let mut c = vec![lead];
    for i in 0..degree {
        let n = c.len() as f64;
        let (low, high) = roots.get(i).map_or((1.0, 1.0), |r| (-r, 8.0 - r));
        let at = |k: usize| {
            let share = k as f64 / n;
            let before = if k > 0 { c[k - 1] } else { 0.0 };
            let here = if k < c.len() { c[k] } else { 0.0 };
            share * before * high + (1.0 - share) * here * low
        };
        c = (0..=c.len()).map(at).collect();
    }
    c
}

/// The graph over the x axis from 0 to 8 with these heights as its Bernstein
/// coefficients: the parameter is `x`.
pub fn graph(heights: &[f64]) -> NurbsCurve {
    let degree = heights.len() - 1;
    let mut knots = vec![0.0; degree + 1];
    knots.extend(vec![8.0; degree + 1]);
    let points: Vec<_> = heights
        .iter()
        .enumerate()
        .map(|(i, &y)| [8.0 * i as f64 / degree as f64, y, 0.0])
        .collect();
    spline(degree, &knots, &points)
}

fn axis() -> geometry::Line {
    segment([0.0; 3], [8.0, 0.0, 0.0])
}

#[test]
fn a_spline_crosses_a_line_at_the_chosen_places() {
    let chosen = [1.0, 3.5, 6.25];
    for lead in [1.0, 0.01] {
        let curve = graph(&product_of(lead, &chosen, 3));
        let expected = chosen.map(|x| (x, x, Transversal));
        only_points(&solve(&curve, &axis(), &floor(), tol()), &expected);
    }
}

/// Seen from the start of the line, the circle bends towards it as fast as it turns
/// away: a plain Newton step for the nearest place of the circle goes past it by as
/// much as it was off, over and over.
#[test]
fn a_line_that_starts_a_radius_off_a_circle_has_an_answer() {
    let ring = Twin::circle(round(0.0, 0.0, 4.0));
    for i in 0..24 {
        let angle = 0.1 + 0.26 * f64::from(i);
        let out = |distance: f64| [distance * angle.cos(), distance * angle.sin(), 0.0];
        let at = ring.parameter(angle);
        let expected = [(at, 4.0, Transversal)];
        let inwards = segment(out(8.0), out(2.0));
        only_points(&solve(&ring.spline, &inwards, &floor(), tol()), &expected);
        let inwards = polyline(&[out(8.0), out(2.0)]);
        let expected = [(at, 2.0 / 3.0, Transversal)];
        only_points(&solve(&ring.spline, &inwards, &floor(), tol()), &expected);
        let outwards = segment(out(8.0), out(16.0));
        only_points(&solve(&ring.spline, &outwards, &floor(), tol()), &[]);
    }
}

#[test]
fn two_splines_cross_at_the_chosen_places() {
    let chosen = [0.5, 2.0, 5.5, 7.25];
    let base = [1.0, -3.0, 2.0, 5.0, -1.0];
    let over: Vec<f64> = product_of(0.05, &chosen, 4)
        .iter()
        .zip(base)
        .map(|(a, b)| a + b)
        .collect();
    let expected = chosen.map(|x| (x, x, Transversal));
    let result = solve(&graph(&base), &graph(&over), &floor(), tol());
    only_points(&result, &expected);
}

#[test]
fn a_spline_crosses_circles_and_ellipses_at_the_chosen_angles() {
    // A parabola over the chord between two points of the curve.
    for (a, b) in [(0.4, 2.0), (1.5, 4.0), (5.0, 7.0)] {
        for (long, short) in [(8.0, 8.0), (8.0, 3.0)] {
            let base: Box<dyn Curve> = if long == short {
                Box::new(round(0.0, 0.0, long))
            } else {
                Box::new(oval([1.0, 0.0, 0.0], long, short))
            };
            let at = |t: f64| [long * f64::cos(t), short * f64::sin(t), 0.0];
            let (p, q) = (at(a), at(b));
            let line = |share: f64| [0, 1, 2].map(|i| p[i] + (q[i] - p[i]) * share);
            // The curve is at `p` and `q` at a quarter and three quarters, and
            // bends away from the chord towards the middle of the ellipse.
            let middle = line(0.5);
            let bend = |share: f64, by: f64| {
                let point = line(share);
                [0, 1, 2].map(|i| point[i] - by * middle[i])
            };
            let curve = spline(
                2,
                &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                &[bend(-0.5, -0.3), bend(0.5, 0.5), bend(1.5, -0.3)],
            );
            let result = solve(&curve, &*base, &floor(), tol());
            assert_eq!(result.points().len(), 2, "{result:?}");
            expect_points(&result, &[(0.25, a, Transversal), (0.75, b, Transversal)]);
        }
    }
}

/// A parabola whose lowest point is at `x = 4`, `height` over the axis.
fn dip(height: f64) -> NurbsCurve {
    let heights = product_of(1.0, &[4.0, 4.0], 2);
    graph(&heights.iter().map(|y| y + height).collect::<Vec<_>>())
}

#[test]
fn a_touch_is_a_point_strictly_under_the_tolerance() {
    let line: Box<dyn Curve> = Box::new(axis());
    let flat: Box<dyn Curve> = Box::new(graph(&[0.0, 0.0, 0.0]));
    let hill: Box<dyn Curve> = Box::new(graph(&product_of(-0.5, &[4.0, 4.0], 2)));
    for other in [line, flat, hill] {
        for height in [0.0, 0.5 * BINARY, JUST_UNDER] {
            let result = solve(&dip(height), &*other, &floor(), binary());
            only_points(&result, &[(4.0, 4.0, Tangent)]);
        }
        for height in [BINARY, JUST_OVER, 3.0] {
            let result = solve(&dip(height), &*other, &floor(), binary());
            assert!(result.is_empty(), "{height}: {result:?}");
        }
        // Two crossings are one touch until the curves part by the tolerance
        // between them.
        for depth in [0.5 * BINARY, JUST_UNDER] {
            let result = solve(&dip(-depth), &*other, &floor(), binary());
            only_points(&result, &[(4.0, 4.0, Tangent)]);
        }
        for depth in [BINARY, JUST_OVER, 0.25] {
            let result = solve(&dip(-depth), &*other, &floor(), binary());
            assert_eq!(result.points().len(), 2, "{depth}: {result:?}");
            assert!(result.points().iter().all(|p| p.contact == Transversal));
        }
    }
}

/// The lowest point is under the tolerance by so little that the part under it is
/// shorter than a thousandth of the tolerance, and at no round number.
#[test]
fn a_touch_barely_under_the_tolerance_is_found() {
    let hair = 1.0 / 2f64.powi(46);
    let low = |height: f64| {
        let heights = product_of(1.0, &[3.3, 3.3], 2);
        graph(&heights.iter().map(|y| y + height).collect::<Vec<_>>())
    };
    let result = solve(&low(BINARY - hair), &axis(), &floor(), binary());
    only_points(&result, &[(3.3, 3.3, Tangent)]);
    let result = solve(&low(BINARY + hair), &axis(), &floor(), binary());
    assert!(result.is_empty(), "{result:?}");
}

/// Between its two crossings the curve gets the tolerance from the axis, or a hair
/// less or more, on a part far shorter than what is looked at in one step.
#[test]
fn two_crossings_that_part_by_barely_the_tolerance_are_two() {
    let hair = 1.0 / 2f64.powi(46);
    for i in 0..40 {
        let (x, bend) = (3.3 + 0.041 * f64::from(i), [1.0, 1.9][i as usize % 2]);
        let dip = |depth: f64| {
            let heights = product_of(bend, &[x, x], 2);
            graph(&heights.iter().map(|y| y - depth).collect::<Vec<_>>())
        };
        let result = solve(&dip(BINARY - hair), &axis(), &floor(), binary());
        only_points(&result, &[(x, x, Tangent)]);
        let result = solve(&dip(BINARY + hair), &axis(), &floor(), binary());
        let half = (BINARY / bend).sqrt();
        let expected = [x - half, x + half].map(|x| (x, x, Transversal));
        only_points(&result, &expected);
    }
}

/// It comes a thousandth of the tolerance from the other at `miss`, and crosses it
/// at `through`, under the tolerance from it on the way. The other is the axis, or a
/// parabola with a knot beside the middle, so that the two are cut in other places.
#[test]
fn a_crossing_with_a_nearer_miss_beside_it_is_where_the_curves_cross() {
    let added =
        |a: &[f64], b: &[f64]| -> Vec<f64> { a.iter().zip(b).map(|(a, b)| a + b).collect() };
    for [miss, through] in [[2.0, 6.0], [6.0, 2.0]] {
        let double = product_of(0.09 * BINARY, &[miss, miss, through], 3);
        let aside = added(&double, &product_of(BINARY / 4000.0, &[through], 3));
        for bend in [0.0, 0.05, -0.05] {
            let base = product_of(bend, &[0.0, 8.0], 3);
            let other = graph(&base).insert_knot(3.3, 1).unwrap();
            let result = solve(&graph(&added(&base, &aside)), &other, &floor(), binary());
            only_points(&result, &[(through, through, Transversal)]);
        }
    }
}

#[test]
fn a_corner_on_a_curve_is_one_point() {
    let line = axis();
    let corner = |y: f64, end: f64| polyline(&[[2.0, 3.0, 0.0], [4.0, y, 0.0], [6.0, end, 0.0]]);
    only_points(
        &solve(&corner(0.0, 3.0), &line, &floor(), binary()),
        &[(1.0, 4.0, Tangent)],
    );
    only_points(
        &solve(&corner(0.0, -3.0), &line, &floor(), binary()),
        &[(1.0, 4.0, Transversal)],
    );
    for (height, meets) in [(JUST_UNDER, true), (BINARY, false), (JUST_OVER, false)] {
        let result = solve(&corner(height, 3.0), &line, &floor(), binary());
        if meets {
            only_points(&result, &[(1.0, 4.0, Tangent)]);
        } else {
            assert!(result.is_empty(), "{result:?}");
        }
    }
    // A sharp tip beside a line, nearly square to both legs.
    let tip = polyline(&[[-4.0, 0.7, 0.0], [0.0, 0.0, 0.0], [-4.0, -0.7, 0.0]]);
    let beside = segment([0.5 * BINARY, -4.0, 0.0], [0.5 * BINARY, 4.0, 0.0]);
    let result = solve(&tip, &beside, &floor(), binary());
    only_points(&result, &[(1.0, 4.0, Tangent)]);
    let (x, up) = (0.5 * BINARY, 4.0);
    let beside = polyline(&[[x, -up, 0.0], [x, up, 0.0], [x + up, up, 0.0]]);
    let result = solve(&tip, &beside, &floor(), binary());
    only_points(&result, &[(1.0, 0.5, Tangent)]);
    // Past the line by a quarter: both legs cross it.
    let result = solve(&corner(-0.25, 3.0), &line, &floor(), binary());
    assert_eq!(result.points().len(), 2, "{result:?}");
    assert!(result.points().iter().all(|p| p.contact == Transversal));
    // Two corners tip to tip, and one in the other.
    let up = polyline(&[[2.0, 3.0, 0.0], [4.0, 0.0, 0.0], [6.0, 3.0, 0.0]]);
    let down = polyline(&[[2.0, -3.0, 0.0], [4.0, 0.0, 0.0], [6.0, -3.0, 0.0]]);
    let steep = polyline(&[[3.0, 3.0, 0.0], [4.0, 0.0, 0.0], [5.0, 3.0, 0.0]]);
    for other in [&down, &steep] {
        let result = solve(&up, other, &floor(), binary());
        only_points(&result, &[(1.0, 1.0, Tangent)]);
    }
    let through = polyline(&[[4.0, 3.0, 0.0], [4.0, 0.0, 0.0], [5.0, -3.0, 0.0]]);
    let result = solve(&up, &through, &floor(), binary());
    only_points(&result, &[(1.0, 1.0, Transversal)]);
}

#[test]
fn a_spline_that_stands_still_or_turns_on_the_spot_is_solved() {
    let still = spline(
        3,
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        &[
            [0.0, 4.0, 0.0],
            [0.0, 4.0, 0.0],
            [8.0, -4.0, 0.0],
            [8.0, -4.0, 0.0],
        ],
    );
    let result = solve(&still, &axis(), &floor(), tol());
    only_points(&result, &[(0.5, 4.0, Transversal)]);
    // A cusp at (0, 0): `(t^2, t^3)` from -1 to 1.
    let cusp = spline(
        3,
        &[-1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0],
        &[
            [1.0, -1.0, 0.0],
            [-1.0 / 3.0, 1.0, 0.0],
            [-1.0 / 3.0, -1.0, 0.0],
            [1.0, 1.0, 0.0],
        ],
    );
    let wall = |x: f64| segment([x, -4.0, 0.0], [x, 4.0, 0.0]);
    let result = solve(&cusp, &wall(0.25), &floor(), tol());
    only_points(
        &result,
        &[(-0.5, 3.875, Transversal), (0.5, 4.125, Transversal)],
    );
    let result = solve(&cusp, &wall(0.0), &floor(), tol());
    assert_eq!(result.points().len(), 1, "{result:?}");
    assert_eq!(result.points()[0].contact, Tangent);
    assert!(solve(&cusp, &wall(-0.25), &floor(), tol()).is_empty());
}

#[test]
fn a_curve_of_another_kind_is_still_refused() {
    let other = UnevaluableCurve(std::sync::Arc::new(axis()));
    let curve = graph(&[1.0, -1.0]);
    for (a, b) in [
        (&curve as &dyn Curve, &other as &dyn Curve),
        (&other, &curve),
    ] {
        let error = intersect_curve_curve(a, b, &floor(), tol()).unwrap_err();
        assert_eq!(error, IntersectError::UnsupportedCurve);
    }
}

/// How many points and stretches a pair has that meets at an end or runs together, or
/// `None` if it is refused: not missed, and no mere point where there is a stretch.
#[test]
fn pairs_that_meet_at_an_end_or_run_together_are_answered_or_refused() {
    let (axis, long) = (axis(), segment([-4.0, 0.0, 0.0], [12.0, 0.0, 0.0]));
    let down_to = |y: f64| polyline(&[[4.0, 4.0, 0.0], [5.0, y, 0.0]]);
    let (steep, under, at) = (down_to(0.0), down_to(JUST_UNDER), down_to(BINARY));
    let (flat, next) = (
        graph(&[0.0; 3]),
        polyline(&[[8.0, 0.0, 0.0], [9.0, 4.0, 0.0]]),
    );
    let post = segment([4.0, 0.0, 0.0], [4.0, 4.0, 0.0]);
    let circle = round(0.0, 0.0, 4.0);
    let ring = Twin::circle(circle).spline;
    let spoke = segment([2.0, 0.0, 0.0], [6.0, 0.0, 0.0]);
    let along = polyline(&[[2.0, 0.0, 0.0], [6.0, 0.0, 0.0]]);
    let up_to_corner = polyline(&[[2.0, 0.0, 0.0], [6.0, 0.0, 0.0], [7.0, 4.0, 0.0]]);
    let sides = |length: f64| {
        let corners = [[0.0, 0.0], [0.5 * length, 0.0], [length, 0.0]];
        let points = [&[[-1.0, 4.0]], &corners[..], &[[length + 1.0, 4.0]]].concat();
        polyline(
            &points
                .iter()
                .map(|[x, y]| [*x, *y, 0.0])
                .collect::<Vec<_>>(),
        )
    };
    let (between, at_least, shorter) = (sides(6.0), sides(BINARY), sides(JUST_UNDER));
    let long_spline = spline(
        1,
        &[10.0, 10.0, 26.0, 26.0],
        &[[-4.0, 0.0, 0.0], [12.0, 0.0, 0.0]],
    );
    let knotted = flat
        .insert_knot(3.9, 1)
        .unwrap()
        .insert_knot(4.1, 1)
        .unwrap();
    let shallow = segment([0.0, -4.0 * BINARY, 0.0], [8.0, 4.0 * BINARY, 0.0]);
    let back = spline(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[[2.0, 0.0, 0.0], [10.0, 0.0, 0.0], [2.0, 0.0, 0.0]],
    );
    // Between knots less than the tolerance apart it turns at 0.28 and 1.27 of it.
    let along_twice = [1.0, 0.8, 1.7, 1.0, 0.0, 0.4, 1.0].map(|x| [x * BINARY, 0.0, 0.0]);
    let points = [&[[0.0, -3.0, 0.0]], &along_twice[..], &[[0.0, 3.0, 0.0]]].concat();
    let twice_back = spline(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
        &points,
    );
    // Along a parabola from the first knot to the left and round to the second, and
    // back to where the first is. The parabola itself has no knots.
    let beside = |x: f64, y: f64| [4.0 + x * BINARY, y * BINARY, 0.0];
    let bend = [
        beside(0.0, 0.0),
        beside(-1.6, 1.2),
        beside(0.6, 0.0),
        beside(0.3, 0.0),
        beside(0.0, 0.0),
    ];
    let points = [
        &[[4.0, -4.0, 0.0], [4.0, -2.0, 0.0]],
        &bend[..],
        &[[4.0, 2.0, 0.0], [4.0, 4.0, 0.0]],
    ]
    .concat();
    let bent = spline(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
        &points,
    );
    let bent_back = bent.reversed().unwrap();
    let (far, on) = (50.0, |s: f64| {
        beside(3.8 * s * s - 3.2 * s, 2.4 * (s - s * s))
    });
    let points = [on(-far), beside(-3.8 * far * far, 2.4 * far * far), on(far)];
    let parabola = spline(2, &[-far, -far, -far, far, far, far], &points);
    let unknown = UnevaluableCurve(std::sync::Arc::new(axis));
    type Case<'a> = (
        &'a str,
        Option<(usize, usize)>,
        &'a dyn Curve,
        &'a dyn Curve,
    );
    let cases: &[Case] = &[
        ("an end on a line", None, &steep, &axis),
        (
            "an end just under the tolerance from a line",
            None,
            &under,
            &axis,
        ),
        ("an end the tolerance from a line", Some((0, 0)), &at, &axis),
        ("a line that ends on a spline", None, &flat, &post),
        ("end to end", None, &flat, &next),
        ("a line through the seam of a spline", None, &ring, &spoke),
        (
            "a spline through the seam of a circle",
            None,
            &along,
            &circle,
        ),
        ("a copy", None, &flat, &flat),
        ("a closed copy", None, &ring, &circle),
        ("a stretch between ends", None, &flat, &axis),
        ("a stretch up to a corner", None, &up_to_corner, &long),
        (
            "a stretch up to where a spline turns back",
            None,
            &back,
            &long,
        ),
        (
            "a stretch between two places where a spline turns back",
            None,
            &twice_back,
            &long,
        ),
        ("a stretch between corners", None, &between, &long),
        ("sides the tolerance long in all", None, &at_least, &long),
        (
            "sides just under the tolerance long in all",
            Some((1, 0)),
            &shorter,
            &long,
        ),
        (
            "a shallow crossing over two knots",
            None,
            &knotted,
            &shallow,
        ),
        (
            "a bend over the tolerance wide between knots less than it apart",
            None,
            &bent,
            &parabola,
        ),
        ("that bend the other way round", None, &bent_back, &parabola),
        (
            "a curve of another kind that ends on it",
            None,
            &next,
            &unknown,
        ),
        ("a curve of another kind along it", None, &flat, &unknown),
        (
            "a stretch between corners beside a spline without knots",
            None,
            &between,
            &long_spline,
        ),
    ];
    for &(what, expected, a, b) in cases {
        for (first, second) in [(a, b), (b, a)] {
            let found = match intersect_curve_curve(first, second, &floor(), binary()) {
                Err(IntersectError::UnsupportedCurve) => None,
                result => {
                    let result = result.unwrap();
                    Some((result.points().len(), result.overlaps().len()))
                }
            };
            assert_eq!(found, expected, "{what}");
        }
    }
}

#[test]
fn each_point_is_on_both_curves_far_from_the_origin() {
    let far = |p: Point3| Point3::new(p.x + 9000.0, p.y - 7000.0, p.z);
    let chosen = [1.0, 3.5, 6.25];
    let curve = graph(&product_of(0.1, &chosen, 3));
    let points = curve.control_points().iter().map(|&p| far(p)).collect();
    let moved = NurbsCurve::new(curve.knots().clone(), points, vec![1.0; 4]).unwrap();
    let line = segment([9000.0, -7000.0, 0.0], [9008.0, -7000.0, 0.0]);
    let expected = chosen.map(|x| (x, x, Transversal));
    only_points(&solve(&moved, &line, &floor(), tol()), &expected);
}
