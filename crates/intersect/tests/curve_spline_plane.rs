//! Splines that cross a plane. Each is a graph over the x axis whose heights
//! are chosen, so that its distance from the plane `z = 0` is a polynomial
//! with known roots, or a quotient of one and a positive weight.

use crate::curve_roots::{
    BINARY, JUST_OVER, JUST_UNDER, binary_tol, expect_points, level_plane, point, solve, vector,
};
use crate::fixtures::{cylinder, frame, plane, range, tol};
use geometry::{GeometryError, Plane, Point3, Surface};
use intersect::Contact::Transversal;
use intersect::{IntersectError, intersect_curve_surface};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};

const T: f64 = BINARY;

/// The spline of `heights` over `[start, end]` with the given interior knots.
/// It moves along x at a constant speed, 1 mm in all.
fn graph_over(
    [start, end]: [f64; 2],
    inner: &[f64],
    heights: &[f64],
    weights: &[f64],
) -> NurbsCurve {
    let degree = heights.len() - inner.len() - 1;
    let mut knots = vec![start; degree + 1];
    knots.extend(inner);
    knots.extend(vec![end; degree + 1]);
    let along = |i: usize| {
        let mean = knots[i + 1..=i + degree].iter().sum::<f64>() / degree as f64;
        (mean - start) / (end - start)
    };
    let points = heights.iter().enumerate();
    let points = points
        .map(|(i, &h)| Point3::new(along(i), 0.0, h))
        .collect();
    let knots = KnotVector::new(degree, knots).unwrap();
    NurbsCurve::new(knots, points, weights.to_vec()).unwrap()
}

fn graph(inner: &[f64], heights: &[f64]) -> NurbsCurve {
    graph_over([0.0, 1.0], inner, heights, &vec![1.0; heights.len()])
}

fn weighted(heights: &[f64], weights: &[f64]) -> NurbsCurve {
    graph_over([0.0, 1.0], &[], heights, weights)
}

/// The Bernstein coefficients on `[0, 1]` of `scale` times the product of
/// `t - r` over `roots`.
fn product(scale: f64, roots: &[f64]) -> Vec<f64> {
    roots.iter().fold(vec![scale], |a, r| {
        let n = a.len();
        let term = |k: usize| {
            let share = k as f64 / n as f64;
            let low = a.get(k).map_or(0.0, |c| (1.0 - share) * c * -r);
            let high = k.checked_sub(1).map_or(0.0, |j| share * a[j] * (1.0 - r));
            low + high
        };
        (0..=n).map(term).collect()
    })
}

/// The rational curve whose height is zero exactly where `product` is.
fn with_roots(scale: f64, roots: &[f64], weights: &[f64]) -> NurbsCurve {
    let heights = product(scale, roots);
    let heights: Vec<f64> = heights.iter().zip(weights).map(|(a, w)| a / w).collect();
    weighted(&heights, weights)
}

fn floor() -> Plane {
    level_plane(0.0, 10.0)
}

fn expect_crossings(curve: &NurbsCurve, tolerance: Tolerance, at: &[f64]) {
    let expected: Vec<_> = at.iter().map(|&t| (t, Transversal)).collect();
    let result = solve(curve, &floor(), tolerance);
    expect_points(curve, &floor(), &result, tolerance, &expected);
}

fn refusal(curve: &NurbsCurve, tolerance: Tolerance) -> IntersectError {
    intersect_curve_surface(curve, &floor(), tolerance).unwrap_err()
}

fn is_budget(error: &IntersectError) -> bool {
    matches!(error, IntersectError::BudgetExceeded { .. })
}

#[test]
fn a_spline_with_chosen_roots_crosses_at_each_of_them() {
    let ten: Vec<f64> = (0..10).map(|k| (f64::from(k) + 0.45) / 10.0).collect();
    let cases: [(f64, &[f64]); 5] = [
        (1.0, &[0.3]),
        (10.0, &[0.2, 0.7]),
        (100.0, &[0.1, 0.45, 0.8]),
        (1e4, &[0.05, 0.3, 0.5, 0.65, 0.9]),
        (1e6, &ten),
    ];
    for (scale, roots) in cases {
        let count = roots.len() + 1;
        let uneven: Vec<f64> = (0..count).map(|i| [1.0, 3.0, 0.25][i % 3]).collect();
        for weights in [vec![1.0; count], uneven] {
            for scale in [scale, -scale] {
                expect_crossings(&with_roots(scale, roots, &weights), tol(), roots);
            }
        }
    }
}

#[test]
fn knots_that_leave_the_shape_alone_leave_the_crossings_alone() {
    let roots = [0.1, 0.45, 0.8];
    let mut curve = with_roots(100.0, &roots, &[1.0, 3.0, 0.25, 2.0]);
    for (knot, times) in [(0.3, 1), (0.5, 3), (0.79, 2)] {
        curve = curve.insert_knot(knot, times).unwrap();
    }
    expect_crossings(&curve, tol(), &roots);
}

/// `curve` as it is above `floor()`, above `to` instead and `along` further on.
fn moved_to(to: &Plane, along: f64, curve: &NurbsCurve) -> NurbsCurve {
    let points = curve.control_points().iter().map(|p| {
        let on = to.evaluate(along + p.x, p.x * p.x).unwrap();
        on + to.frame().z_axis() * p.z
    });
    let weights = curve.weights().to_vec();
    NurbsCurve::new(curve.knots().clone(), points.collect(), weights).unwrap()
}

#[test]
fn two_roots_very_near_each_other_are_told_apart() {
    let roots = [1.0 / 3.0 - 5e-6, 1.0 / 3.0 + 5e-6];
    expect_crossings(&with_roots(1e6, &roots, &[1.0; 3]), tol(), &roots);
}

/// Far from the plane's origin the rounding of a height is 1e-10 mm, and its
/// signs along the flat piece are random.
#[test]
fn a_piece_flat_on_a_tilted_plane_to_rounding_is_one_crossing() {
    let rise = [1.0, 0.8, 0.6, 0.4, 0.2];
    let mut heights = rise.to_vec();
    heights.extend([0.0; 6]);
    heights.extend(rise.iter().rev().map(|h| -h));
    let weights: Vec<f64> = (0..16).map(|i| [1.0, 3.0, 0.25][i % 3]).collect();
    let knots = [[0.3; 5], [0.6; 5]].concat();
    let flat = graph_over([0.0, 1.0], &knots, &heights, &weights);
    for tilt in (1..=40).map(|i| 0.07 * f64::from(i)) {
        let f = frame([10.0, 20.0, -30.0], [tilt, -0.4, 1.0], [1.0, 0.3, 0.0]);
        let tilted = plane(f, (0.0, 1e6), (-10.0, 10.0));
        let result = solve(&moved_to(&tilted, 7e5, &flat), &tilted, tol());
        let points = result.points();
        assert_eq!(points.len(), 1, "{result:?}");
        assert_eq!(points[0].contact, Transversal);
        assert!((0.3 - 1e-9..=0.6 + 1e-9).contains(&points[0].parameter));
    }
}

#[test]
fn a_spline_far_from_the_origin_crosses_a_tilted_plane_where_it_was_built_to() {
    let far = frame([1e6, -2e6, 5e5], [0.2, -0.4, 1.0], [1.0, 0.0, 0.0]);
    let tilted = plane(far, (-10.0, 10.0), (-10.0, 10.0));
    let roots = [0.1, 0.45, 0.8];
    let flat = with_roots(1000.0, &roots, &[1.0, 3.0, 0.25, 2.0]);
    let curve = moved_to(&tilted, 0.0, &flat);
    let result = solve(&curve, &tilted, tol());
    let expected = roots.map(|t| (t, Transversal));
    expect_points(&curve, &tilted, &result, tol(), &expected);
}

#[test]
fn a_crossing_off_the_patch_is_dropped() {
    let curve = with_roots(10.0, &[0.2, 0.7], &[1.0; 3]);
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let half = plane(f, (0.5, 1.0), (-1.0, 1.0));
    let result = solve(&curve, &half, tol());
    expect_points(&curve, &half, &result, tol(), &[(0.7, Transversal)]);
}

#[test]
fn a_root_at_a_knot_comes_back_as_exactly_that_knot() {
    let smooth = [-1.0, -1.0, -0.5, 0.0, 0.5, 1.0, 1.0];
    for curve in [
        graph(&[0.3], &[-1.0, 0.0, 1.0]),
        graph(&[0.3, 0.6], &[1.0, 0.0, 0.0, -1.0]),
        graph(&[0.3, 0.6], &[-1.0, 0.0, 0.0, 1.0]),
        graph(&[0.3, 0.3, 0.3], &smooth),
    ] {
        let result = solve(&curve, &floor(), binary_tol());
        let points = result.points();
        assert_eq!(points.len(), 1, "{result:?}");
        assert_eq!(points[0].parameter, 0.3);
        assert_eq!(points[0].contact, Transversal);
    }
}

#[test]
fn three_crossings_inside_one_band_give_the_middle_one() {
    let curve = graph(&[0.25, 0.5], &[-1.0, 0.5 * T, -0.5 * T, 1.0]);
    expect_crossings(&curve, binary_tol(), &[0.375]);
}

#[test]
fn a_root_of_odd_order_is_one_crossing() {
    for order in [3, 5] {
        for root in [0.5, 1.0 / 3.0] {
            let scale = 100.0;
            let curve = with_roots(scale, &vec![root; order], &vec![1.0; order + 1]);
            let result = solve(&curve, &floor(), tol());
            let points = result.points();
            assert_eq!(points.len(), 1, "{result:?}");
            assert_eq!(points[0].contact, Transversal);
            let height = scale * (points[0].parameter - root).abs().powi(order as i32);
            assert!(height < 1e-12, "{result:?}");
        }
    }
}

/// The height falls from 1 to `-3T` and back, and is flat at both ends of each
/// piece: with `s = 2t` on the first it is `1 - (1 + 3T)(3s^2 - 2s^3)`.
#[test]
fn a_dip_past_the_band_at_a_knot_is_seen_though_the_pieces_end_flat() {
    let low = -3.0 * T;
    let curve = graph(&[0.5, 0.5, 0.5], &[1.0, 1.0, low, low, low, 1.0, 1.0]);
    let s = 0.5 - ((1.0 - 2.0 / (1.0 + 3.0 * T)).asin() / 3.0).sin();
    expect_crossings(&curve, binary_tol(), &[0.5 * s, 1.0 - 0.5 * s]);
}

/// The parabola from 1 down to `lowest` at 1/2 and back.
fn dip(lowest: f64) -> NurbsCurve {
    graph(&[], &[1.0, 2.0 * lowest - 1.0, 1.0])
}

#[test]
fn a_dip_to_exactly_the_tolerance_past_the_plane_is_two_crossings() {
    for lowest in [-T, -JUST_OVER] {
        let half = 0.5 * (-lowest / (1.0 - lowest)).sqrt();
        expect_crossings(&dip(lowest), binary_tol(), &[0.5 - half, 0.5 + half]);
    }
}

#[test]
fn a_dip_to_exactly_the_tolerance_before_the_plane_misses() {
    for lowest in [T, JUST_OVER] {
        assert!(solve(&dip(lowest), &floor(), binary_tol()).is_empty());
    }
}

/// The rational curve of height `lowest + 4 (t - r)^2 / w(t)`, where `w` is
/// the sum of the weights. Its lowest point is at `r`.
fn rational_dip(lowest: f64, r: f64, weights: [f64; 3]) -> NurbsCurve {
    let square = [r * r, -r * (1.0 - r), (1.0 - r) * (1.0 - r)];
    let heights = [0, 1, 2].map(|i| lowest + 4.0 * square[i] / weights[i]);
    weighted(&heights, &weights)
}

/// The roots of `rational_dip`: those of `4 (t - r)^2 + lowest w(t)`.
fn rational_dip_roots(lowest: f64, r: f64, [w0, w1, w2]: [f64; 3]) -> [f64; 2] {
    let a = 4.0 + lowest * (w0 - 2.0 * w1 + w2);
    let half_b = -4.0 * r + lowest * (w1 - w0);
    let c = 4.0 * r * r + lowest * w0;
    let root = (half_b * half_b - a * c).sqrt();
    [(-half_b - root) / a, (-half_b + root) / a]
}

const UNEVEN: [[f64; 3]; 3] = [[1.0, 4.0, 1.0], [4.0, 1.0, 0.25], [0.25, 1.0, 4.0]];

/// The curve and its mirror image in the plane.
fn both_sides(curve: &NurbsCurve) -> [NurbsCurve; 2] {
    let points = curve.control_points().iter();
    let mirrored = points.map(|p| Point3::new(p.x, p.y, -p.z)).collect();
    let weights = curve.weights().to_vec();
    let mirrored = NurbsCurve::new(curve.knots().clone(), mirrored, weights).unwrap();
    [curve.clone(), mirrored]
}

#[test]
fn a_rational_dip_that_stops_before_the_band_misses() {
    for (lowest, r) in [(JUST_OVER, 0.25), (1.25 * T, 0.3)] {
        for weights in UNEVEN {
            for curve in both_sides(&rational_dip(lowest, r, weights)) {
                let result = intersect_curve_surface(&curve, &floor(), binary_tol());
                assert!(
                    result.as_ref().is_ok_and(|found| found.is_empty()),
                    "{lowest} at {r}, {weights:?}: {result:?}"
                );
            }
        }
    }
}

#[test]
fn a_rational_dip_past_the_band_is_two_crossings() {
    for (lowest, r) in [(-JUST_OVER, 0.25), (-1.25 * T, 0.3)] {
        for weights in UNEVEN {
            let roots = rational_dip_roots(lowest, r, weights);
            for curve in both_sides(&rational_dip(lowest, r, weights)) {
                expect_crossings(&curve, binary_tol(), &roots);
            }
        }
    }
}

/// The weights are ones for which the lowest point is evaluated exactly. For
/// others it can be a rounding error to either side of the tolerance.
#[test]
fn a_rational_dip_to_exactly_the_tolerance_is_outside_the_band() {
    let (r, weights) = (0.25, [4.0, 1.0, 0.25]);
    for curve in both_sides(&rational_dip(T, r, weights)) {
        assert_eq!(curve.point_at(r).unwrap().z.abs(), T);
        assert!(solve(&curve, &floor(), binary_tol()).is_empty());
    }
    for curve in both_sides(&rational_dip(-T, r, weights)) {
        assert_eq!(curve.point_at(r).unwrap().z.abs(), T);
        let roots = rational_dip_roots(-T, r, weights);
        expect_crossings(&curve, binary_tol(), &roots);
    }
}

/// `UnsupportedCurve` stands here until a later part of P5-17 solves touches.
#[test]
fn a_rational_dip_with_its_lowest_point_inside_the_band() {
    for (lowest, r) in [(JUST_UNDER, 0.25), (0.75 * T, 0.3)] {
        for lowest in [lowest, -lowest] {
            for weights in UNEVEN {
                for curve in both_sides(&rational_dip(lowest, r, weights)) {
                    let error = refusal(&curve, binary_tol());
                    assert_eq!(error, IntersectError::UnsupportedCurve, "{curve:?}");
                }
            }
        }
    }
}

#[test]
fn a_hull_that_just_touches_the_band_misses() {
    for heights in [
        [T, T, T],
        [T, 2.0 * T, T],
        [1.0, T, 1.0],
        [2.0 * T, 0.0, 2.0 * T],
    ] {
        for side in [1.0, -1.0] {
            let curve = graph(&[], &heights.map(|h| side * h));
            assert!(
                solve(&curve, &floor(), binary_tol()).is_empty(),
                "{heights:?}"
            );
        }
    }
}

#[test]
fn an_end_at_exactly_the_tolerance_is_outside_the_band() {
    expect_crossings(&graph(&[], &[T, -T]), binary_tol(), &[0.5]);
}

// In the next seven tests `UnsupportedCurve` stands until a later part of P5-17
// solves the case.

#[test]
fn a_dip_to_just_inside_the_near_side_of_the_band() {
    let error = refusal(&dip(JUST_UNDER), binary_tol());
    assert_eq!(error, IntersectError::UnsupportedCurve);
}

#[test]
fn a_dip_to_exactly_the_plane() {
    let error = refusal(&dip(0.0), binary_tol());
    assert_eq!(error, IntersectError::UnsupportedCurve);
}

#[test]
fn a_dip_to_just_inside_the_far_side_of_the_band() {
    let error = refusal(&dip(-JUST_UNDER), binary_tol());
    assert_eq!(error, IntersectError::UnsupportedCurve);
}

#[test]
fn a_spline_that_starts_just_inside_the_band() {
    let error = refusal(&graph(&[], &[JUST_UNDER, 1.0]), binary_tol());
    assert_eq!(error, IntersectError::UnsupportedCurve);
}

#[test]
fn a_spline_that_ends_exactly_on_the_plane() {
    let error = refusal(&graph(&[], &[-1.0, 0.0]), binary_tol());
    assert_eq!(error, IntersectError::UnsupportedCurve);
}

#[test]
fn a_spline_that_stays_just_inside_the_band() {
    let error = refusal(&graph(&[], &[JUST_UNDER; 3]), binary_tol());
    assert_eq!(error, IntersectError::UnsupportedCurve);
}

#[test]
fn a_spline_through_the_side_of_a_cylinder() {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let post = cylinder(f, 0.5, geometry::ParameterRange::FULL_TURN, (-10.0, 10.0));
    let result = intersect_curve_surface(&dip(-0.5), &post, tol());
    assert_eq!(result.unwrap_err(), IntersectError::UnsupportedCurve);
}

#[test]
fn weights_that_push_a_crossing_into_an_end_run_out_of_steps() {
    let weights = [2f64.powi(-480), 2f64.powi(-160), 1.0];
    let curve = weighted(&[1.0, -1.0, 1.0], &weights);
    assert!(is_budget(&refusal(&curve, binary_tol())));
}

#[test]
fn a_crossing_no_parameter_is_near_enough_to_is_an_error() {
    let curve = weighted(&[1.0, -1.0, 1.0], &[1.0, 1.0, 1e-50]);
    assert!(is_budget(&refusal(&curve, binary_tol())));
}

#[test]
fn a_fold_between_neighbouring_parameters_is_an_error() {
    let next = 0.5f64.next_up();
    let heights = [1.0, 1.0, 1.0, 1.0, -9.0, 9.0, 1.0, 1.0, 1.0, 1.0];
    let curve = graph(&[0.5, 0.5, 0.5, next, next, next], &heights);
    assert!(is_budget(&refusal(&curve, binary_tol())));
}

/// Neighbouring parameters just under 2^20 are 2^-33 apart, which is 1.2e-4 mm
/// of a 1 m line over a domain 2^-10 long.
#[test]
fn a_steep_line_at_the_largest_knots_needs_a_tolerance_over_its_steps() {
    let end = nurbs::MAX_KNOT;
    let start = end - 1.0 / 1024.0;
    let line = |low: f64, high: f64| graph_over([start, end], &[], &[low, high], &[1.0; 2]);
    assert!(is_budget(&refusal(&line(-300.0, 700.0), tol())));
    let root = start + 0.3 / 1024.0;
    expect_crossings(&line(-300.0, 700.0), binary_tol(), &[root]);
    for high in [500.0, -500.0] {
        expect_crossings(&line(-high, high), tol(), &[end - 1.0 / 2048.0]);
    }
}

#[test]
fn weights_may_be_a_factor_of_2_to_the_500_apart_and_no_more() {
    let limit = 2f64.powi(-500);
    for scale in [1.0, 2f64.powi(300)] {
        let curve = |small: f64| weighted(&[1.0; 3], &[scale * small, scale, scale]);
        assert!(solve(&curve(limit), &floor(), tol()).is_empty());
        let error = refusal(&curve(limit.next_down()), tol());
        assert_eq!(error, IntersectError::Geometry(GeometryError::Overflow));
    }
}

#[test]
fn a_spline_too_far_to_measure_is_a_geometry_error() {
    let overflow = IntersectError::Geometry(GeometryError::Overflow);
    let line = |a: Point3, b: Point3| {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        NurbsCurve::new(knots, vec![a, b], vec![1.0; 2]).unwrap()
    };
    let big = 1.5e308;
    let long = line(point([0.0; 3]), point([big, big, 1.0]));
    assert_eq!(refusal(&long, tol()), overflow);
    let far = Plane::new(
        geometry::Frame::new(
            point([-big, 0.0, 0.0]),
            vector([1.0, 0.0, 0.0]),
            vector([0.0, 1.0, 0.0]),
            tol(),
        )
        .unwrap(),
        range(-1.0, 1.0),
        range(-1.0, 1.0),
        tol(),
    );
    let there = line(point([big, 0.0, 0.0]), point([big, 1.0, 0.0]));
    let result = intersect_curve_surface(&there, &far.unwrap(), tol());
    assert_eq!(result.unwrap_err(), overflow);
}
