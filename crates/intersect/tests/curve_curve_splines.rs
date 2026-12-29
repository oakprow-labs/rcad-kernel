//! Splines with lines, circles, ellipses and each other, on a plane and on a
//! cylinder. The places where they meet are chosen first, and the curves built
//! from them.

use crate::curve_curve_support::{
    binary, can, circle, cut, expect_overlaps, expect_points, floor, only_overlaps, only_points,
    oval, round, segment, solve,
};
use crate::curve_roots::{BINARY, JUST_OVER, JUST_UNDER, below, point};
use crate::fixtures::{UnevaluableCurve, range, tol};
use crate::splines::{Twin, shifted};
use geometry::{Curve, Point3};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};
use rcad_intersect::Contact::{Tangent, Transversal};
use rcad_intersect::{IntersectError, intersect_curve_curve};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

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

/// A bent curve with no two pieces alike, over 0 to 8.
fn wavy() -> NurbsCurve {
    let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 3.0, 4.0, 6.0, 8.0, 8.0, 8.0, 8.0];
    let points = [
        [0.0, 0.0, 0.0],
        [1.0, 2.0, 0.0],
        [3.0, 3.0, 0.0],
        [5.0, -1.0, 0.0],
        [7.0, 0.0, 0.0],
        [8.0, 4.0, 0.0],
        [10.0, 4.5, 0.0],
        [12.0, 2.0, 0.0],
    ];
    spline(3, &knots, &points)
}

fn whole(curve: &dyn Curve) -> (f64, f64) {
    (curve.domain().start(), curve.domain().end())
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

/// Just before the seam or just after it.
#[test]
fn a_crossing_beside_a_seam_is_where_the_curves_cross() {
    let ring = circle([0.0; 3], [1.0, 0.0, 0.0], 8.0, (0.0, TAU));
    for past in [-0.3 * BINARY, 0.3 * BINARY] {
        let [x, y] = [8.0 * (past / 8.0).cos(), 8.0 * (past / 8.0).sin()];
        for lean in [-0.5, 0.2] {
            let way = segment([x - 1.0, y - lean, 0.0], [x + 1.0, y + lean, 0.0]);
            let result = solve(&Twin::circle(ring).spline, &way, &floor(), binary());
            assert_eq!(result.points().len(), 1, "{past} {lean} {result:?}");
            let point = &result.points()[0];
            assert_eq!(point.contact, Transversal, "{past} {lean} {result:?}");
            assert!((point.point.y - y).abs() < 1e-9, "{past} {lean} {result:?}");
        }
    }
}

#[test]
fn parallel_splines_meet_strictly_under_the_tolerance() {
    let line = axis();
    for height in [0.0, 0.5 * BINARY, JUST_UNDER, below(BINARY)] {
        let result = solve(&graph(&[height; 4]), &line, &floor(), binary());
        only_overlaps(&result, &[((0.0, 8.0), (0.0, 8.0), true)]);
    }
    for height in [BINARY, JUST_OVER, 2.0 * BINARY] {
        let result = solve(&graph(&[height; 4]), &line, &floor(), binary());
        assert!(result.is_empty(), "{result:?}");
    }
}

#[test]
fn an_overlap_as_long_as_the_tolerance_is_a_stretch() {
    for length in [BINARY, JUST_OVER, 0.5] {
        let low = polyline(&[[0.0; 3], [4.0, 0.0, 0.0]]);
        let high = segment([4.0 - length, 0.0, 0.0], [8.0, 0.0, 0.0]);
        let share = length / 4.0;
        let expected = ((1.0 - share, 1.0), (0.0, length), true);
        only_overlaps(&solve(&low, &high, &floor(), binary()), &[expected]);
        let high = polyline(&[[8.0, 0.0, 0.0], [4.0 - length, 0.0, 0.0]]);
        let share_high = length / (4.0 + length);
        let expected = ((1.0 - share, 1.0), (1.0 - share_high, 1.0), false);
        only_overlaps(&solve(&low, &high, &floor(), binary()), &[expected]);
    }
    let low = polyline(&[[0.0; 3], [4.0, 0.0, 0.0]]);
    let high = segment([4.0 - JUST_UNDER, 0.0, 0.0], [8.0, 0.0, 0.0]);
    let result = solve(&low, &high, &floor(), binary());
    only_points(&result, &[(1.0, 0.0, Tangent)]);
}

#[test]
fn curves_end_to_end_meet_strictly_under_the_tolerance() {
    let low = graph(&[2.0, 1.0, 0.0, 0.0]);
    for (gap, meets) in [
        (0.0, true),
        (JUST_UNDER, true),
        (BINARY, false),
        (JUST_OVER, false),
    ] {
        let next = shifted(&graph(&[0.0, 0.0, 1.0, 4.0]), [8.0 + gap, 0.0, 0.0]);
        let line = segment([8.0 + gap, 0.0, 0.0], [16.0, 0.0, 0.0]);
        for other in [&next as &dyn Curve, &line] {
            let result = solve(&low, other, &floor(), binary());
            if meets {
                only_points(&result, &[(8.0, 0.0, Tangent)]);
            } else {
                assert!(result.is_empty(), "{gap}: {result:?}");
            }
        }
    }
}

/// An end that comes to the other curve and stops counts as going on for the
/// tolerance.
#[test]
fn an_end_beside_a_curve_crosses_if_it_heads_through() {
    let across = segment([4.0, -4.0, 0.0], [4.0, 4.0, 0.0]);
    for (short, meets) in [
        (-JUST_UNDER, true),
        (0.0, true),
        (JUST_UNDER, true),
        (BINARY, false),
        (JUST_OVER, false),
    ] {
        let curve = shifted(&graph(&[3.0, 0.0, 0.0]), [-4.0 - short, 0.0, 0.0]);
        let result = solve(&curve, &across, &floor(), binary());
        if meets {
            only_points(&result, &[(8.0, 4.0, Transversal)]);
        } else {
            assert!(result.is_empty(), "{result:?}");
        }
    }
    // One that comes down to the other and is level there touches.
    let result = solve(&graph(&[3.0, 0.0, 0.0]), &axis(), &floor(), binary());
    only_points(&result, &[(8.0, 8.0, Tangent)]);
}

#[test]
fn a_copy_of_a_part_overlaps_it_all_the_way() {
    let base = wavy();
    for (from, to) in [(0.0, 8.0), (0.5, 7.0), (3.0, 4.0), (3.25, 3.75), (1.0, 6.0)] {
        let part = base.restrict(range(from, to)).unwrap();
        let expected = ((from, to), (from, to), true);
        only_overlaps(&solve(&base, &part, &floor(), tol()), &[expected]);
        let back = part.reversed().unwrap();
        let (start, end) = whole(&back);
        let result = solve(&base, &back, &floor(), tol());
        only_overlaps(&result, &[((from, to), (start, end), false)]);
        // More knots, a higher degree and another scale of the parameter.
        let finer = part.insert_knot(0.5 * (from + to), 2).unwrap();
        only_overlaps(&solve(&base, &finer, &floor(), tol()), &[expected]);
        let (higher, _) = part.elevate_degree().unwrap();
        only_overlaps(&solve(&base, &higher, &floor(), tol()), &[expected]);
        let knots = part.knots().as_slice().iter().map(|u| 3.0 * u - 20.0);
        let knots = KnotVector::new(3, knots.collect()).unwrap();
        let points = part.control_points().to_vec();
        let scaled = NurbsCurve::new(knots, points, part.weights().to_vec()).unwrap();
        let expected = ((from, to), (3.0 * from - 20.0, 3.0 * to - 20.0), true);
        only_overlaps(&solve(&base, &scaled, &floor(), tol()), &[expected]);
    }
}

/// An end of the part is less than the tolerance from the knot at 3.
#[test]
fn a_part_that_ends_beside_a_knot_ends_there() {
    let base = wavy();
    let beside = 1.0 / 16384.0;
    for (from, to) in [(3.0 + beside, 8.0), (0.0, 3.0 - beside)] {
        let part = base.restrict(range(from, to)).unwrap();
        // Over parameters that put either curve first.
        for shift in [0.0, -20.0] {
            let knots = part.knots().as_slice().iter().map(|u| u + shift);
            let knots = KnotVector::new(3, knots.collect()).unwrap();
            let points = part.control_points().to_vec();
            let part = NurbsCurve::new(knots, points, part.weights().to_vec()).unwrap();
            let result = solve(&base, &part, &floor(), binary());
            let expected = ((from, to), (from + shift, to + shift), true);
            only_overlaps(&result, &[expected]);
        }
    }
}

#[test]
fn a_copy_with_uneven_weights_overlaps_it_all_the_way() {
    // The same parabola with the parameter `t` as `u / (2 - u)`.
    let points = [[0.0, 0.0, 0.0], [2.0, 6.0, 0.0], [8.0, 0.0, 0.0]];
    let plain = spline(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], &points);
    let weights = vec![4.0, 2.0, 1.0];
    let bent = NurbsCurve::new(
        plain.knots().clone(),
        plain.control_points().to_vec(),
        weights,
    )
    .unwrap();
    let result = solve(&plain, &bent, &floor(), tol());
    only_overlaps(&result, &[((0.0, 1.0), (0.0, 1.0), true)]);
}

#[test]
fn two_halves_of_a_spline_meet_at_the_split_and_overlap_the_whole() {
    let base = wavy();
    for at in [2.0, 4.0] {
        let (low, high) = base.split(at).unwrap();
        only_points(&solve(&low, &high, &floor(), tol()), &[(at, at, Tangent)]);
        let result = solve(&base, &low, &floor(), tol());
        only_overlaps(&result, &[((0.0, at), (0.0, at), true)]);
        let result = solve(&high, &base, &floor(), tol());
        only_overlaps(&result, &[((at, 8.0), (at, 8.0), true)]);
    }
}

/// A copy with one control point moved is one with the curve up to the knot
/// where that point starts to count.
#[test]
fn splines_that_part_at_a_knot_overlap_up_to_it() {
    let base = wavy();
    // At 3 m wide, far too long to compare in steps of a share of the tolerance.
    for scale in [1.0, 256.0] {
        let sized = |moved: f64| {
            let points = base.control_points().iter().enumerate();
            let points = points.map(|(i, p)| {
                let y = if i == 6 { p.y + moved } else { p.y };
                Point3::new(scale * p.x, scale * y, 0.0)
            });
            let weights = base.weights().to_vec();
            NurbsCurve::new(base.knots().clone(), points.collect(), weights).unwrap()
        };
        let result = intersect_curve_curve(&sized(0.0), &sized(2.5), &floor(), tol()).unwrap();
        // They come together again at the end.
        expect_overlaps(&result, &[((0.0, 4.0), (0.0, 4.0), true)]);
        expect_points(&result, &[(8.0, 8.0, Transversal)]);
    }
}

#[test]
fn a_spline_with_a_straight_part_overlaps_a_line_along_it() {
    // Straight from x = 2 to x = 6, and off to `end` past that.
    for end in [3.0, -3.0] {
        let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0];
        let points = [
            [0.0, 3.0, 0.0],
            [1.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [4.0, 0.0, 0.0],
            [6.0, 0.0, 0.0],
            [7.0, 0.0, 0.0],
            [8.0, end, 0.0],
        ];
        let curve = spline(2, &knots, &points);
        let result = solve(&curve, &axis(), &floor(), tol());
        only_overlaps(&result, &[((1.0, 2.0), (2.0, 6.0), true)]);
        // A line that ends within the straight part.
        let line = segment([5.0, 0.0, 0.0], [-3.0, 0.0, 0.0]);
        let result = solve(&curve, &line, &floor(), tol());
        only_overlaps(&result, &[((1.0, 1.75), (0.0, 3.0), false)]);
    }
}

/// The straight part is cut into sides that are shorter than the tolerance, all of them
/// or the first or the last.
#[test]
fn sides_shorter_than_the_tolerance_are_part_of_a_stretch() {
    let half = 0.5 * BINARY;
    let short: Vec<f64> = (0..=40).map(|i| half * f64::from(i)).collect();
    for along in [
        short,
        vec![0.0, half, 4.0],
        vec![0.0, 4.0, 4.0 + half],
        vec![0.0, half, 4.0, 4.0 + half],
    ] {
        let last = along[along.len() - 1];
        let mut points = vec![[-1.0, 3.0, 0.0]];
        points.extend(along.iter().map(|&x| [x, 0.0, 0.0]));
        points.push([last + 1.0, 3.0, 0.0]);
        let line = segment([-4.0, 0.0, 0.0], [8.0, 0.0, 0.0]);
        let result = solve(&polyline(&points), &line, &floor(), binary());
        let sides = (1.0, along.len() as f64);
        only_overlaps(&result, &[(sides, (4.0, 4.0 + last), true)]);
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
fn a_polyline_along_a_line_overlaps_it_between_its_corners() {
    let curve = polyline(&[
        [1.0, 2.0, 0.0],
        [2.0, 0.0, 0.0],
        [5.0, 0.0, 0.0],
        [6.0, -2.0, 0.0],
        [7.0, 2.0, 0.0],
    ]);
    let result = solve(&curve, &axis(), &floor(), tol());
    expect_overlaps(&result, &[((1.0, 2.0), (2.0, 5.0), true)]);
    expect_points(&result, &[(3.5, 6.5, Transversal)]);
    // There and back again.
    let folded = polyline(&[[1.0, 0.0, 0.0], [5.0, 0.0, 0.0], [3.0, 0.0, 0.0]]);
    let result = solve(&folded, &axis(), &floor(), tol());
    let expected = [
        ((0.0, 1.0), (1.0, 5.0), true),
        ((1.0, 2.0), (3.0, 5.0), false),
    ];
    only_overlaps(&result, &expected);
}

/// A shallow crossing is one point, wherever knots that change nothing are.
#[test]
fn knots_that_change_nothing_do_not_bound_a_stretch() {
    let slope = 1e-5;
    let line = segment([0.0, -4.0 * slope, 0.0], [8.0, 4.0 * slope, 0.0]);
    let flat = graph(&[0.0; 4]);
    let mut finer = flat.clone();
    for knot in [3.0, 3.5, 3.9, 4.0, 4.1, 4.5, 5.0] {
        finer = finer.insert_knot(knot, 1).unwrap();
    }
    for curve in [&flat, &finer] {
        let result = solve(curve, &line, &floor(), tol());
        only_points(&result, &[(4.0, 4.0, Transversal)]);
    }
}

#[test]
fn a_spline_through_itself_on_a_curve_has_a_point_for_each_pass() {
    // It crosses itself at (0, 0) at 0.2 and 0.8 of its length.
    let loop_of = |t: f64| {
        let x = (t - 0.2) * (t - 0.8) * 10.0;
        [x, x * (t - 0.5) * 5.0]
    };
    // Bernstein coefficients of a cubic from its values.
    let fit = |axis: usize| {
        let v = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0].map(|t| loop_of(t)[axis]);
        [
            v[0],
            (-5.0 * v[0] + 18.0 * v[1] - 9.0 * v[2] + 2.0 * v[3]) / 6.0,
            (2.0 * v[0] - 9.0 * v[1] + 18.0 * v[2] - 5.0 * v[3]) / 6.0,
            v[3],
        ]
    };
    let (x, y) = (fit(0), fit(1));
    let points = [0, 1, 2, 3].map(|i| [x[i], y[i], 0.0]);
    let curve = spline(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], &points);
    let line = segment([0.0, -4.0, 0.0], [0.0, 4.0, 0.0]);
    let result = solve(&curve, &line, &floor(), tol());
    only_points(&result, &[(0.2, 4.0, Transversal), (0.8, 4.0, Transversal)]);
    // A line that ends there meets both passes at its end.
    let line = segment([0.0; 3], [0.0, 4.0, 0.0]);
    let result = solve(&curve, &line, &floor(), tol());
    only_points(&result, &[(0.2, 0.0, Transversal), (0.8, 0.0, Transversal)]);
}

#[test]
fn a_closed_spline_has_one_point_at_its_seam() {
    let ring = Twin::circle(round(0.0, 0.0, 8.0)).spline;
    let end = ring.domain().end();
    let seam = |t: f64| t.min(end - t) < 1e-6;
    let through = segment([4.0, 0.0, 0.0], [12.0, 0.0, 0.0]);
    let beside = segment([8.0, -4.0, 0.0], [8.0, 4.0, 0.0]);
    let ball = round(16.0, 0.0, 8.0);
    for (other, contact) in [
        (&through as &dyn Curve, Transversal),
        (&beside, Tangent),
        (&ball, Tangent),
    ] {
        let result = solve(&ring, other, &floor(), tol());
        let [found] = result.points() else {
            panic!("{result:?}");
        };
        assert!(seam(found.parameter_first), "{result:?}");
        assert_eq!(found.contact, contact, "{result:?}");
        assert!(result.overlaps().is_empty(), "{result:?}");
    }
    // A corner at the seam, pushed through a line.
    let kite = |x: f64| {
        polyline(&[
            [x, 0.0, 0.0],
            [x + 3.0, 2.0, 0.0],
            [x + 6.0, 0.0, 0.0],
            [x + 3.0, -2.0, 0.0],
            [x, 0.0, 0.0],
        ])
    };
    let wall = segment([0.0, -4.0, 0.0], [0.0, 4.0, 0.0]);
    let touch = solve(&kite(0.0), &wall, &floor(), binary());
    assert_eq!(touch.points().len(), 1, "{touch:?}");
    assert_eq!(touch.points()[0].contact, Tangent);
    let near = solve(&kite(JUST_UNDER), &wall, &floor(), binary());
    assert_eq!(near.points().len(), 1, "{near:?}");
    assert!(solve(&kite(BINARY), &wall, &floor(), binary()).is_empty());
    let past = solve(&kite(-1.5), &wall, &floor(), binary());
    only_points(&past, &[(0.5, 5.0, Transversal), (3.5, 3.0, Transversal)]);
}

#[test]
fn the_seams_of_closed_curves_cut_a_stretch_and_do_not_end_it() {
    let ring = Twin::circle(round(0.0, 0.0, 8.0));
    let (start, end) = whole(&ring.spline);
    let result = solve(&ring.spline, &round(0.0, 0.0, 8.0), &floor(), tol());
    only_overlaps(&result, &[((start, end), (0.0, TAU), true)]);
    // The other circle starts a quarter turn on.
    let turned = circle([0.0; 3], [0.0, 1.0, 0.0], 8.0, (0.0, TAU));
    let result = solve(&ring.spline, &turned, &floor(), tol());
    let quarter = ring.parameter(FRAC_PI_2);
    let expected = [
        ((start, quarter), (TAU - FRAC_PI_2, TAU), true),
        ((quarter, end), (0.0, TAU - FRAC_PI_2), true),
    ];
    only_overlaps(&result, &expected);
    // An arc over the seam.
    let arc = circle([0.0; 3], [0.0, -1.0, 0.0], 8.0, (0.0, PI));
    let result = solve(&ring.spline, &arc, &floor(), tol());
    let last = ring.parameter(TAU - FRAC_PI_2);
    let expected = [
        ((start, quarter), (FRAC_PI_2, PI), true),
        ((last, end), (0.0, FRAC_PI_2), true),
    ];
    only_overlaps(&result, &expected);
    // A closed polyline whose seam is within a side that a line runs along.
    let square = polyline(&[
        [4.0, 0.0, 0.0],
        [6.0, 0.0, 0.0],
        [6.0, 4.0, 0.0],
        [2.0, 4.0, 0.0],
        [2.0, 0.0, 0.0],
        [4.0, 0.0, 0.0],
    ]);
    let expected = [
        ((0.0, 1.0), (4.0, 6.0), true),
        ((4.0, 5.0), (2.0, 4.0), true),
    ];
    only_overlaps(&solve(&square, &axis(), &floor(), tol()), &expected);
}

#[test]
fn splines_on_a_cylinder_meet_as_the_curves_they_are_made_from() {
    let ruling = segment([8.0, 0.0, -10.0], [8.0, 0.0, 10.0]);
    let level = circle([0.0, 0.0, 2.0], [0.0, 1.0, 0.0], 8.0, (0.0, TAU));
    let steep = cut(1.0, 0.5);
    let at = 3.0 * FRAC_PI_2;
    let twin = Twin::circle(level);
    let result = solve(&twin.spline, &ruling, &can(), tol());
    only_points(&result, &[(twin.parameter(at), 12.0, Transversal)]);
    let result = solve(&Twin::line(ruling).spline, &level, &can(), tol());
    only_points(&result, &[(12.0, at, Transversal)]);
    // `1 + x / 2 = 2` at `x = 2`, at the angles of cosine a quarter.
    let angle = f64::acos(0.25);
    let result = solve(&Twin::ellipse(steep).spline, &twin.spline, &can(), tol());
    let tilted = Twin::ellipse(steep);
    let level_at = |a: f64| twin.parameter((a - FRAC_PI_2).rem_euclid(TAU));
    let expected = [angle, TAU - angle].map(|a| (tilted.parameter(a), level_at(a), Transversal));
    only_points(&result, &expected);
    // Two that touch where one is lowest, and miss a tolerance higher.
    let low = |height: f64| circle([0.0, 0.0, height], [1.0, 0.0, 0.0], 8.0, (0.0, TAU));
    let bottom = tilted.parameter(PI);
    let result = solve(&tilted.spline, &low(-3.0), &can(), tol());
    only_points(&result, &[(bottom, PI, Tangent)]);
    assert!(solve(&tilted.spline, &low(-3.00002), &can(), tol()).is_empty());
    // Copies.
    let result = solve(&tilted.spline, &steep, &can(), tol());
    only_overlaps(&result, &[(whole(&tilted.spline), (0.0, TAU), true)]);
}

/// A short curve that crosses without getting the tolerance from the other.
#[test]
fn a_spline_that_never_leaves_the_tolerance_touches() {
    let short = |half: f64| polyline(&[[4.0, -half, 0.0], [4.0, half, 0.0]]);
    let long = graph(&[0.0; 3]);
    for other in [&axis() as &dyn Curve, &long] {
        for (half, contact) in [
            (JUST_UNDER, Tangent),
            (BINARY, Transversal),
            (JUST_OVER, Transversal),
        ] {
            let result = solve(&short(half), other, &floor(), binary());
            let [found] = result.points() else {
                panic!("{result:?}");
            };
            assert_eq!(found.contact, contact, "{half}: {result:?}");
        }
    }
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

/// The end of one segment is at 45 degrees to the other and 0.7 of the tolerance
/// from where they cross, and the other stops `short` of that.
#[test]
fn a_crossing_counts_only_if_both_splines_reach_it() {
    let near = -0.5 * BINARY;
    let slanted = polyline(&[[-8.0, -8.0, 0.0], [near, near, 0.0]]);
    for (short, contact) in [
        (JUST_UNDER, Transversal),
        (BINARY, Tangent),
        (JUST_OVER, Tangent),
    ] {
        let upright = polyline(&[[0.0, -8.0, 0.0], [0.0, -short, 0.0]]);
        let result = solve(&slanted, &upright, &floor(), binary());
        let [found] = result.points() else {
            panic!("{result:?}");
        };
        assert_eq!(found.contact, contact, "{short}: {result:?}");
    }
    // One goes on through the place, and the other comes up to it from below.
    let through = polyline(&[[8.0, 8.0, 0.0], [-8.0, -8.0, 0.0]]);
    for (short, contact) in [
        (JUST_UNDER, Transversal),
        (BINARY, Tangent),
        (JUST_OVER, Tangent),
    ] {
        let upright = polyline(&[[0.0, -8.0, 0.0], [0.0, -short, 0.0]]);
        let result = solve(&through, &upright, &floor(), binary());
        assert_eq!(result.points().len(), 1, "{result:?}");
        assert_eq!(result.points()[0].contact, contact, "{short}: {result:?}");
    }
    // End to end at a slight angle neither gets the tolerance from the other's
    // line.
    let level = polyline(&[[-20.0, 0.0, 0.0], [10.0, 0.0, 0.0]]);
    for (rise, contact) in [(0.5 * BINARY, Tangent), (2.0 * BINARY, Transversal)] {
        let next = polyline(&[[10.0, 0.0, 0.0], [20.0, rise, 0.0]]);
        let result = solve(&level, &next, &floor(), binary());
        only_points(&result, &[(1.0, 0.0, contact)]);
    }
}

/// Two equal circles, one aside by twice the tolerance, stay under it for a
/// third of a turn about each crossing, and are splines with a knot beside it.
#[test]
fn knots_beside_a_crossing_do_not_bound_a_stretch() {
    let ring = Twin::circle(round(0.0, 0.0, 8.0));
    let aside = Twin::circle(round(2.0 * BINARY, 0.0, 8.0));
    let t = (BINARY / 8.0).acos();
    let at = |angle: f64| ring.parameter(angle);
    let expected = [
        (at(t), at(PI - t), Transversal),
        (at(TAU - t), at(PI + t), Transversal),
    ];
    let result = solve(&ring.spline, &aside.spline, &floor(), binary());
    only_points(&result, &expected);
}

/// The circle passes over the line by `over` between two crossings that are
/// 0.00003 radians apart, and is 0.2 of the tolerance higher.
#[test]
fn a_large_spline_that_parts_barely_from_a_line_meets_it_twice() {
    let within = Tolerance::new(1e-6, 1e-11).unwrap();
    let radius = 8000.0;
    let line = Twin::line(segment([0.0, -100.0, 0.0], [0.0, 100.0, 0.0]));
    for (over, count) in [(0.975e-6, 1), (0.985e-6, 2), (1.1e-6, 2)] {
        let aside = f64::acos(1.0 - over / radius);
        for seam in [0.0, 0.1 * aside, 9000.0 * aside] {
            let centre = [over - radius, 0.0, 0.2e-6];
            let round = circle(centre, [1.0, 0.0, 0.0], radius, (seam, seam + TAU));
            let spline = Twin::circle(round).spline;
            for (a, b) in [
                (&spline as &dyn Curve, &*line.curve),
                (&round, &line.spline),
                (&spline, &line.spline),
            ] {
                let result = solve(a, b, &floor(), within);
                assert!(result.overlaps().is_empty(), "{result:?}");
                assert_eq!(result.points().len(), count, "{over} {seam}: {result:?}");
            }
        }
    }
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
    // From their common start straight on for 1.25 of the tolerance, where one turns off.
    let from_start = |corners: &[[f64; 2]]| {
        let points = corners.iter().map(|&[x, y]| beside(x, y));
        polyline(&points.collect::<Vec<_>>())
    };
    let turns_off = from_start(&[[0.0, 0.0], [0.5, 0.0], [1.25, 0.0], [500.0, -500.0]]);
    let goes_on = from_start(&[[0.0, 0.0], [0.75, 0.0], [500.0, 0.0]]);
    let (turns_off_back, goes_on_back) =
        (turns_off.reversed().unwrap(), goes_on.reversed().unwrap());
    // One over the tolerance wide bend between two knots, and from there to a third
    // that is less than the tolerance from all of it, not quite on each other.
    let hook = |start: [f64; 2], turn: f64, third: f64, end: [f64; 2]| {
        let points = [
            start,
            [0.5 * start[0], 0.5 * start[1]],
            [0.0, 0.0],
            [-1.6, 1.2],
            [0.6, 0.0],
            [0.9, turn],
            [0.0, third],
            [0.5 * end[0], 0.5 * end[1]],
            end,
        ];
        let points = points.map(|[x, y]| beside(x, y));
        let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
        spline(2, &knots, &points)
    };
    let hooks = (
        hook([4000.0, -3000.0], -0.5, 0.05, [-4000.0, 1000.0]),
        hook([0.0, -4000.0], -0.55, 0.0, [-4000.0, 4000.0]),
    );
    let hooks_back = (hooks.0.reversed().unwrap(), hooks.1.reversed().unwrap());
    let unknown = UnevaluableCurve(std::sync::Arc::new(axis));
    type Case<'a> = (
        &'a str,
        Option<(usize, usize)>,
        &'a dyn Curve,
        &'a dyn Curve,
    );
    let cases: &[Case] = &[
        ("an end on a line", Some((1, 0)), &steep, &axis),
        (
            "an end just under the tolerance from a line",
            Some((1, 0)),
            &under,
            &axis,
        ),
        ("an end the tolerance from a line", Some((0, 0)), &at, &axis),
        ("a line that ends on a spline", Some((1, 0)), &flat, &post),
        ("end to end", Some((1, 0)), &flat, &next),
        (
            "a line through the seam of a spline",
            Some((1, 0)),
            &ring,
            &spoke,
        ),
        (
            "a spline through the seam of a circle",
            Some((1, 0)),
            &along,
            &circle,
        ),
        ("a copy", Some((0, 1)), &flat, &flat),
        ("a closed copy", Some((0, 1)), &ring, &circle),
        ("a stretch between ends", Some((0, 1)), &flat, &axis),
        (
            "a stretch up to a corner",
            Some((0, 1)),
            &up_to_corner,
            &long,
        ),
        (
            "a stretch up to where a spline turns back",
            Some((0, 2)),
            &back,
            &long,
        ),
        (
            "a stretch between two places where a spline turns back",
            Some((0, 1)),
            &twice_back,
            &long,
        ),
        ("a stretch between corners", Some((0, 1)), &between, &long),
        (
            "sides the tolerance long in all",
            Some((0, 1)),
            &at_least,
            &long,
        ),
        (
            "sides just under the tolerance long in all",
            Some((1, 0)),
            &shorter,
            &long,
        ),
        (
            "a shallow crossing over two knots",
            Some((1, 0)),
            &knotted,
            &shallow,
        ),
        (
            "a bend over the tolerance wide between knots less than it apart",
            Some((0, 1)),
            &bent,
            &parabola,
        ),
        (
            "that bend the other way round",
            Some((0, 1)),
            &bent_back,
            &parabola,
        ),
        (
            "a curve of another kind that ends on it",
            None,
            &next,
            &unknown,
        ),
        ("a curve of another kind along it", None, &flat, &unknown),
        (
            "a stretch between corners beside a spline without knots",
            Some((0, 1)),
            &between,
            &long_spline,
        ),
        (
            "a stretch just over the tolerance from an end to a corner",
            Some((0, 1)),
            &turns_off,
            &goes_on,
        ),
        (
            "a stretch just over the tolerance from an end to a corner, one curve reversed",
            Some((0, 1)),
            &turns_off_back,
            &goes_on,
        ),
        (
            "a stretch just over the tolerance from an end to a corner, the other reversed",
            Some((0, 1)),
            &turns_off,
            &goes_on_back,
        ),
        (
            "a stretch just over the tolerance from an end to a corner, both reversed",
            Some((0, 1)),
            &turns_off_back,
            &goes_on_back,
        ),
        (
            "a bend over the tolerance wide before a knot that is near all of it",
            Some((0, 1)),
            &hooks.0,
            &hooks.1,
        ),
        (
            "that bend after the knot",
            Some((0, 1)),
            &hooks_back.0,
            &hooks_back.1,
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

/// Curves the tolerance apart all along a bend cannot be told to meet or not.
#[test]
fn what_cannot_be_settled_is_refused() {
    let tolerance = tol().linear();
    let ring = Twin::circle(round(0.0, 0.0, 8.0)).spline;
    let wider = round(0.0, 0.0, 8.0 + tolerance);
    let result = intersect_curve_curve(&ring, &wider, &floor(), tol());
    let error = result.unwrap_err();
    assert!(
        matches!(error, IntersectError::BudgetExceeded { .. }),
        "{error}"
    );
    for (by, meets) in [(0.5, true), (0.9, true), (1.1, false), (20.0, false)] {
        let wider = round(0.0, 0.0, 8.0 + by * tolerance);
        let result = solve(&ring, &wider, &floor(), tol());
        assert_eq!(result.overlaps().len(), usize::from(meets), "{result:?}");
        assert!(result.points().is_empty(), "{result:?}");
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
