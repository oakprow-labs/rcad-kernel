//! Splines that touch a plane, end within the tolerance of it or lie in it.
//!
//! Most are graphs of chosen heights over the x axis. `expect_all_ways` runs
//! each as it is, from the other end, and mirrored in the plane.

use crate::curve_roots::{
    BINARY, JUST_OVER, JUST_UNDER, below, binary_tol, expect_points, level_plane, point, solve,
};
use crate::curve_spline_plane::{both_sides, dip, floor, graph, graph_over, with_roots};
use crate::fixtures::{frame, plane, range, tol};
use crate::splines::shifted;
use geometry::{Circle, Curve, Plane};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};
use rcad_intersect::Contact::{self, Tangent, Transversal};
use rcad_intersect::CurveSurfaceIntersection;
use std::f64::consts::{FRAC_PI_2, TAU};

const T: f64 = BINARY;
/// 2^-40.
const TINY: f64 = 1.0 / 1099511627776.0;

/// `curve` and its mirror image, each from both ends, with the parameters to
/// expect from those of `curve`.
fn all_ways(curve: &NurbsCurve, expected: &[(f64, Contact)]) -> Vec<Expected> {
    let ends = curve.domain().start() + curve.domain().end();
    let back: Vec<_> = expected.iter().rev().map(|&(t, c)| (ends - t, c)).collect();
    let sides = both_sides(curve).into_iter();
    sides
        .flat_map(|side| {
            let reversed = side.reversed().unwrap();
            [(side, expected.to_vec()), (reversed, back.clone())]
        })
        .collect()
}

type Expected = (NurbsCurve, Vec<(f64, Contact)>);

fn expect_on(plane: &Plane, curve: &NurbsCurve, tolerance: Tolerance, at: &[(f64, Contact)]) {
    for (curve, at) in all_ways(curve, at) {
        let result = solve(&curve, plane, tolerance);
        if at.is_empty() {
            assert!(result.is_empty(), "{result:?} for {curve:?}");
        } else {
            expect_points(&curve, plane, &result, tolerance, &at);
        }
    }
}

fn expect_all_ways(curve: &NurbsCurve, at: &[(f64, Contact)]) {
    expect_on(&floor(), curve, binary_tol(), at);
}

fn deviation(curve: &NurbsCurve, tolerance: Tolerance) -> Option<f64> {
    match solve(curve, &floor(), tolerance) {
        CurveSurfaceIntersection::LiesIn { deviation, .. } => Some(deviation),
        _ => None,
    }
}

#[test]
fn a_double_root_is_one_touch() {
    for r in [0.5, 1.0 / 3.0, 0.3] {
        for weights in [[1.0; 3], [1.0, 3.0, 0.25]] {
            for scale in [1.0, 1000.0] {
                let curve = with_roots(scale, &[r, r], &weights);
                expect_on(&floor(), &curve, tol(), &[(r, Tangent)]);
                let cut = curve.insert_knot(r, 1).unwrap();
                expect_on(&floor(), &cut, tol(), &[(r, Tangent)]);
                let beside = curve.insert_knot(0.45, 2).unwrap();
                expect_on(&floor(), &beside, tol(), &[(r, Tangent)]);
            }
        }
    }
}

#[test]
fn a_hull_that_reaches_through_the_band_touches() {
    expect_all_ways(&graph(&[], &[T, 0.0, T]), &[(0.5, Tangent)]);
    let wave = [1.0, -1.0, 1.0, -1.0, 1.0];
    expect_all_ways(&graph(&[], &wave), &[(0.5, Tangent)]);
}

#[test]
fn a_dip_is_judged_at_exactly_the_tolerance_on_both_sides_of_the_plane() {
    let crossings = |lowest: f64| {
        let half = 0.5 * (-lowest / (1.0 - lowest)).sqrt();
        [(0.5 - half, Transversal), (0.5 + half, Transversal)]
    };
    for under in [JUST_UNDER, T - TINY, 0.0] {
        for lowest in [under, -under] {
            expect_all_ways(&dip(lowest), &[(0.5, Tangent)]);
        }
    }
    for over in [T, T + TINY, JUST_OVER] {
        expect_all_ways(&dip(over), &[]);
        expect_all_ways(&dip(-over), &crossings(-over));
    }
}

/// Rounding decides between one touch and two crossings here, but the curve
/// passes the plane either way. The lowest point is at no binary fraction.
#[test]
fn a_dip_to_within_rounding_of_the_far_edge_of_the_band_is_never_a_miss() {
    for i in 1..=200 {
        let (from, to) = (1.0, 1.0 + 0.37 * f64::from(i));
        let depth = ((from + T) * (to + T)).sqrt();
        for by in -8..=8 {
            let middle = -T - depth + f64::from(by) * f64::EPSILON;
            let curve = graph(&[], &[from, middle, to]);
            for (curve, _) in all_ways(&curve, &[]) {
                let result = solve(&curve, &floor(), binary_tol());
                let contacts: Vec<_> = result.points().iter().map(|p| p.contact).collect();
                let either = contacts == [Tangent] || contacts == [Transversal; 2];
                assert!(either, "{result:?} for {curve:?}");
            }
        }
    }
}

/// The height is flat at both ends of each piece, so its slope has no sign
/// there.
#[test]
fn a_smooth_touch_at_a_knot_is_seen_though_the_pieces_end_flat() {
    for low in [0.0, JUST_UNDER, -JUST_UNDER] {
        let heights = [1.0, 1.0, low, low, low, 1.0, 1.0];
        expect_all_ways(&graph(&[0.5; 3], &heights), &[(0.5, Tangent)]);
    }
}

#[test]
fn a_corner_that_touches_at_a_knot_is_exactly_that_knot() {
    for low in [0.0, 0.5 * T, -0.5 * T, JUST_UNDER, -JUST_UNDER] {
        let corner = graph(&[0.3], &[1.0, low, 1.0]);
        let result = solve(&corner, &floor(), binary_tol());
        expect_points(&corner, &floor(), &result, binary_tol(), &[(0.3, Tangent)]);
        assert_eq!(result.points()[0].parameter, 0.3);
        expect_all_ways(&corner, &[(0.3, Tangent)]);
    }
    expect_all_ways(&graph(&[0.3], &[1.0, T, 1.0]), &[]);
}

#[test]
fn a_piece_on_the_plane_between_two_on_one_side_is_one_touch() {
    let curve = graph(&[0.3, 0.6], &[1.0, 0.0, 0.0, 1.0]);
    for side in both_sides(&curve) {
        let result = solve(&side, &floor(), binary_tol());
        let points = result.points();
        assert_eq!(points.len(), 1, "{result:?}");
        assert_eq!(points[0].contact, Tangent);
        assert!((0.3..=0.6).contains(&points[0].parameter));
    }
}

#[test]
fn a_root_of_order_four_is_a_touch_and_moves_over_the_band_edges() {
    let scale = 64.0;
    let flat = |r: f64, by: f64| shifted(&with_roots(scale, &[r; 4], &[1.0; 5]), [0.0, 0.0, by]);
    for r in [0.5, 1.0 / 3.0] {
        for side in both_sides(&flat(r, 0.0)) {
            let result = solve(&side, &floor(), binary_tol());
            let points = result.points();
            assert_eq!(points.len(), 1, "{result:?}");
            assert_eq!(points[0].contact, Tangent);
            assert!(scale * (points[0].parameter - r).powi(4) < 1e-13);
        }
    }
    expect_all_ways(&flat(0.5, T), &[]);
    let half = (T / scale).powf(0.25);
    let apart = [(0.5 - half, Transversal), (0.5 + half, Transversal)];
    expect_all_ways(&flat(0.5, -T), &apart);
}

#[test]
fn a_stretch_with_two_dips_is_one_touch_at_the_deeper() {
    let curve = graph(&[0.25, 0.5, 0.75], &[1.0, 0.5 * T, 0.75 * T, 0.25 * T, 1.0]);
    expect_all_ways(&curve, &[(0.75, Tangent)]);
    let split = graph(&[0.25, 0.5, 0.75], &[1.0, 0.5 * T, T, 0.25 * T, 1.0]);
    expect_all_ways(&split, &[(0.25, Tangent), (0.75, Tangent)]);
}

/// The lowest point is a little after 0.5, where the first halving puts a node,
/// and is lower than it by rounding only. A second dip, at 0.8 and 0.24 T higher,
/// is between that node and the next.
#[test]
fn a_touch_beside_a_shallower_dip_is_at_the_deeper() {
    let mut heights = [25.5, 3.5, -2.5, -1.5, 1.5, 1.0, -1.0, 1.5].map(|h| h * T);
    heights[7] -= 0.25 * TINY;
    expect_all_ways(&graph(&[], &heights), &[(0.5, Tangent)]);
}

#[test]
fn a_curve_wholly_under_the_tolerance_lies_in_the_plane() {
    let highest = below(2.0 * T);
    for (heights, largest) in [
        (vec![JUST_UNDER; 3], JUST_UNDER),
        (vec![0.0, highest, 0.0], 0.5 * highest),
        (vec![below(T), 0.0, -0.5 * T], below(T)),
        (vec![0.5 * T, -0.25 * T], 0.5 * T),
    ] {
        for (curve, _) in all_ways(&graph(&[], &heights), &[]) {
            assert_eq!(deviation(&curve, binary_tol()), Some(largest), "{curve:?}");
        }
    }
    expect_all_ways(
        &graph(&[], &[0.0, 2.0 * T, 0.0]),
        &[(0.0, Transversal), (1.0, Transversal)],
    );
    expect_all_ways(&graph(&[], &[T; 3]), &[]);
}

/// The height `1.5 T t (1 - t)^2` is largest at 1/3, which no halving meets.
#[test]
fn the_deviation_is_the_largest_distance_wherever_it_is() {
    let curve = graph(&[], &[0.0, 0.5 * T, 0.0, 0.0]);
    let largest = 0.5 * T * 4.0 / 9.0;
    let found = deviation(&curve, binary_tol()).unwrap();
    assert!((found - largest).abs() < 1e-15, "{found} for {largest}");
    let both = graph(&[], &[0.0, 0.5 * T, -0.5 * T, 0.0]);
    let largest = 0.5 * T / (2.0 * 3f64.sqrt());
    for (curve, _) in all_ways(&both, &[]) {
        let found = deviation(&curve, binary_tol()).unwrap();
        assert!((found - largest).abs() < 1e-15, "{found} for {largest}");
    }
}

#[test]
fn an_end_in_the_band_crosses_if_it_is_on_its_way_out() {
    for (heights, contact) in [
        (vec![0.0, 1.0, 2.0], Transversal),
        (vec![0.0, 0.0, 2.0], Tangent),
        (vec![0.0, 0.0, 0.0, 1.0], Transversal),
        (vec![0.3 * T, 0.3 * T, 0.3 * T, -1.0], Transversal),
        (vec![0.5 * T, 1.0, 2.0], Tangent),
        (vec![-0.5 * T, 1.0, 2.0], Transversal),
        (vec![-0.25 * T, -T, 4.0 * T], Tangent),
        (vec![-0.25 * T, T, 4.0 * T], Transversal),
        (vec![JUST_UNDER, 1.0], Tangent),
        (vec![-JUST_UNDER, 1.0], Transversal),
    ] {
        expect_all_ways(&graph(&[], &heights), &[(0.0, contact)]);
    }
    let flat = graph(&[0.5], &[0.0, 0.0, 1.0]);
    expect_all_ways(&flat, &[(0.0, Tangent)]);
    expect_all_ways(&graph(&[], &[T, 1.0]), &[]);
    expect_all_ways(&graph(&[], &[-T, T]), &[(0.5, Transversal)]);
}

/// A graph over a first span of length `span`, a second of three times that,
/// and the rest of `[0, 1]`, 1000 mm from the plane's origin.
/// Its height is `t^power`, whose blossom is the mean of the products of
/// `power` of the knots.
fn behind_short_spans(degree: usize, power: usize, span: f64) -> NurbsCurve {
    let inner = [span, 4.0 * span];
    let mut knots = vec![0.0; degree + 1];
    knots.extend(inner);
    knots.extend(vec![1.0; degree + 1]);
    let height = |i: usize| {
        let near = &knots[i + 1..=i + degree];
        match power {
            1 => near.iter().sum::<f64>() / degree as f64,
            _ => {
                let pairs = (0..degree).flat_map(|a| (0..a).map(move |b| (a, b)));
                let products = pairs.map(|(a, b)| near[a] * near[b]);
                products.sum::<f64>() / (degree * (degree - 1) / 2) as f64
            }
        }
    };
    let heights: Vec<f64> = (0..degree + 3).map(height).collect();
    let near = graph_over([0.0, 1.0], &inner, &heights, &vec![1.0; heights.len()]);
    shifted(&near, [1e3, 0.0, 0.0])
}

#[test]
fn a_short_first_span_does_not_change_the_contact_of_an_end() {
    let wide = level_plane(0.0, 2e3);
    for power in [1, 2] {
        let contact = [Transversal, Tangent][power - 1];
        for degree in power..=9 {
            for k in 0..80 {
                let span = 1e-16 * 1.3f64.powi(k);
                let curve = behind_short_spans(degree, power, span);
                let result = solve(&curve, &wide, binary_tol());
                let expected = [(0.0, contact)];
                expect_points(&curve, &wide, &result, binary_tol(), &expected);
            }
        }
    }
}

#[test]
fn a_corner_behind_a_short_first_span_heads_where_the_curve_does() {
    let wide = level_plane(0.0, 2e3);
    for span in [1e-9, 1e-12, 1e-14, 1e-16] {
        let straight = shifted(&graph(&[span], &[0.0, span, 1.0]), [1e3, 0.0, 0.0]);
        for (curve, at) in all_ways(&straight, &[(0.0, Transversal)]) {
            let result = solve(&curve, &wide, binary_tol());
            expect_points(&curve, &wide, &result, binary_tol(), &at);
        }
    }
}

/// The height is `t^power` from 0 to 1, and stays that however the knots cut it:
/// also if the first piece is longer than the tolerance and flat to rounding.
#[test]
fn knots_near_an_end_do_not_change_its_contact() {
    let wide = level_plane(0.0, 2e3);
    for power in 1..=4 {
        let contact = [Tangent, Transversal][power % 2];
        for degree in power..=7 {
            let mut heights = vec![0.0; power];
            let binomial = |n: usize| (0..power).fold(1.0, |b, i| b * (n - i) as f64);
            heights.extend((power..=degree).map(|i| binomial(i) / binomial(degree)));
            let whole = shifted(&graph(&[], &heights), [1e3, 0.0, 0.0]);
            for k in 1..=12 {
                let knot = 10f64.powi(-k);
                let cut = whole.insert_knot(knot, 1).unwrap();
                let cut = cut.insert_knot(4.0 * knot, degree).unwrap();
                for (curve, at) in all_ways(&cut, &[(0.0, contact)]) {
                    let result = solve(&curve, &wide, binary_tol());
                    expect_points(&curve, &wide, &result, binary_tol(), &at);
                }
            }
        }
    }
}

#[test]
fn a_curve_that_runs_level_for_exactly_the_tolerance_and_turns_off_touches() {
    for (level, contact) in [
        (below(T), Transversal),
        (T, Tangent),
        (T.next_up(), Tangent),
    ] {
        let corner = graph(&[level], &[0.0, 0.0, 1.0]);
        for curve in both_sides(&corner) {
            let result = solve(&curve, &floor(), binary_tol());
            let at = [(0.0, contact)];
            expect_points(&curve, &floor(), &result, binary_tol(), &at);
        }
    }
}

/// Rounding the parameter by 16 steps may hide a share of a move: for a parabola
/// 64 steps over the length of the domain, so all of it if that is 64 steps.
#[test]
fn an_end_touches_if_the_whole_domain_is_too_short_to_say_where_it_heads() {
    for (steps, contact) in [(63.0, Tangent), (64.0, Tangent), (65.0, Transversal)] {
        let domain = [1.0, 1.0 + steps * f64::EPSILON];
        let rising = graph_over(domain, &[], &[0.0, 0.5, 1.0], &[1.0; 3]);
        expect_all_ways(&rising, &[(1.0, contact)]);
    }
}

#[test]
fn an_end_replaces_the_roots_of_its_stretch_and_no_other() {
    let knots = [0.25, 0.5, 0.75];
    let one = graph(&knots, &[0.5 * T, JUST_UNDER, -0.5 * T, 0.0, 1.0]);
    expect_all_ways(&one, &[(0.0, Tangent)]);
    let split = graph(&knots, &[0.5 * T, T, -0.5 * T, 0.0, 1.0]);
    expect_all_ways(&split, &[(0.0, Tangent), (0.5, Tangent)]);
    let through = graph(&[0.5], &[0.0, 1.0, -1.0]);
    expect_all_ways(&through, &[(0.0, Transversal), (0.75, Transversal)]);
}

/// `graph`, turned to begin at `away` on the x axis and go 48 mm back along it,
/// and the plane `z = 0` with its origin there. If the last height is 36, the
/// curve ends exactly 60 mm from that origin.
fn beside(away: f64, graph: &NurbsCurve) -> (Plane, NurbsCurve) {
    let points = graph.control_points().iter();
    let points = points.map(|p| point([away - 48.0 * p.x, 0.0, p.z]));
    let weights = graph.weights().to_vec();
    let curve = NurbsCurve::new(graph.knots().clone(), points.collect(), weights).unwrap();
    let flat = frame([away, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    (plane(flat, (-100.0, 100.0), (-100.0, 100.0)), curve)
}

/// The rounding is the epsilon of an `f64` times 6 times the size of the curve,
/// 16 times the distance of its furthest point from the origin, and the parameter
/// times the slope at the end.
#[test]
fn an_end_short_of_the_plane_by_exactly_the_rounding_is_on_it() {
    let size = 6.0 * 60.0;
    for (away, start, steps) in [
        (0.0, 0.0, size + 16.0 * 60.0),
        (1024.0, 0.0, size + 16.0 * 1024.0),
        (0.0, 1024.0, size + 16.0 * 60.0 + 1024.0),
    ] {
        let rounding = steps * f64::EPSILON;
        for (gap, contact) in [
            (below(rounding), Transversal),
            (rounding, Transversal),
            (rounding.next_up(), Tangent),
        ] {
            let [middle, end] = [start + 1.0, start + 2.0];
            let rising = graph_over([start, end], &[middle], &[gap, 1.0 + gap, 36.0], &[1.0; 3]);
            let (on, curve) = beside(away, &rising);
            for curve in both_sides(&curve) {
                let result = solve(&curve, &on, binary_tol());
                expect_points(&curve, &on, &result, binary_tol(), &[(start, contact)]);
            }
        }
    }
}

/// The rounding is the epsilon of an `f64` times 16 times the size of the curve,
/// 16 times the distance of its furthest point from the origin, and 32 times the
/// parameter times the second move.
#[test]
fn an_end_whose_first_move_is_exactly_the_rounding_is_level() {
    let size = 16.0 * 60.0;
    for (away, start, steps) in [
        (0.0, 0.0, size + 16.0 * 60.0),
        (1024.0, 0.0, size + 16.0 * 1024.0),
        (0.0, 1024.0, size + 16.0 * 60.0 + 32.0 * 1024.0 * 36.0),
    ] {
        let rounding = steps * f64::EPSILON;
        for (first, contact) in [
            (below(rounding), Tangent),
            (rounding, Tangent),
            (rounding.next_up(), Transversal),
        ] {
            let bent = graph_over([start, start + 1.0], &[], &[0.0, first, 36.0], &[1.0; 3]);
            let (on, curve) = beside(away, &bent);
            for curve in both_sides(&curve) {
                let result = solve(&curve, &on, binary_tol());
                expect_points(&curve, &on, &result, binary_tol(), &[(start, contact)]);
            }
        }
    }
}

/// The patch is `floor()` without the curve's first `from` of x.
fn floor_from(from: f64) -> Plane {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    plane(f, (from, 10.0), (-10.0, 10.0))
}

#[test]
fn an_end_off_the_patch_leaves_its_stretch_a_point_of_its_own() {
    let crossing = graph(&[], &[-0.5 * T, 1.5 * T]);
    let turn = 0.75 / 5.75;
    let touch = graph(&[], &[-0.25 * T, -T, 4.0 * T]);
    let away = graph(&[], &[0.5 * T, 1.0, 2.0]);
    for (curve, from, at) in [
        (&crossing, 0.1, vec![(0.25, Transversal)]),
        (&touch, 0.05, vec![(turn, Tangent)]),
        (&away, 0.05, vec![]),
    ] {
        for side in both_sides(curve) {
            let result = solve(&side, &floor_from(from), binary_tol());
            if at.is_empty() {
                assert!(result.is_empty(), "{result:?}");
            } else {
                expect_points(&side, &floor_from(from), &result, binary_tol(), &at);
            }
        }
    }
}

/// The unit circle in the plane `y = 0`, from the angle `start`, of height
/// `sin t`.
fn upright(start: f64) -> NurbsCurve {
    let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let turn = range(start, start + TAU);
    NurbsCurve::from_circle(&Circle::new(f, 1.0, turn, tol()).unwrap()).unwrap()
}

#[test]
fn the_ends_of_a_closed_spline_are_one_point_with_the_contact_of_the_whole_stretch() {
    let across = 0.5f64;
    let level = level_plane(across.sin(), 10.0);
    for before in [0.0, 1e-7, -1e-7, 5e-6, -5e-6] {
        let curve = upright(across - before);
        let result = solve(&curve, &level, tol());
        let points = result.points();
        assert_eq!(points.len(), 2, "{before}: {result:?}");
        assert_eq!(points[0].parameter, across - before);
        assert!(points.iter().all(|p| p.contact == Transversal));
        assert!((points[1].point - point([-across.cos(), 0.0, across.sin()])).length() < 1e-9);
    }
    let top = FRAC_PI_2;
    for reach in [0.0, 5e-6, -5e-6] {
        for before in [0.0, 1e-4, -1e-4] {
            let level = level_plane(1.0 - reach, 10.0);
            let result = solve(&upright(top - before), &level, tol());
            let points = result.points();
            assert_eq!(points.len(), 1, "{reach}, {before}: {result:?}");
            assert_eq!(points[0].parameter, top - before);
            assert_eq!(points[0].contact, Tangent);
        }
    }
}

/// A closed polygon but for its ends, which are less than the tolerance apart
/// in height.
fn closed(heights: &[f64]) -> NurbsCurve {
    closed_over([0.0, 1.0], heights)
}

fn closed_over([start, end]: [f64; 2], heights: &[f64]) -> NurbsCurve {
    let spans = heights.len() - 1;
    let knot = |i: usize| start + (end - start) * i as f64 / spans as f64;
    let inner: Vec<f64> = (1..spans).map(knot).collect();
    let open = graph_over([start, end], &inner, heights, &vec![1.0; heights.len()]);
    let points = open.control_points().iter().enumerate();
    let points = points.map(|(i, p)| point([(i % spans) as f64, 0.0, p.z]));
    let weights = open.weights().to_vec();
    NurbsCurve::new(open.knots().clone(), points.collect(), weights).unwrap()
}

#[test]
fn a_seam_with_one_end_in_the_band_is_one_point_on_the_whole_stretch() {
    let one = [(0.0, Transversal), (0.625, Transversal)];
    for (start, next, end) in [
        (0.5, 0.875, 1.25),
        (0.5, 0.375, 1.25),
        (0.25, 0.75, 1.125),
        (0.875, 0.875, 1.0),
    ] {
        expect_all_ways(&closed(&[start * T, next * T, -1.0, 1.0, end * T]), &one);
    }
    let touch = [(0.0, Tangent)];
    for end in [1.0, 1.25] {
        let heights = [0.5 * T, 1.0, 2.0, 1.0, end * T];
        expect_all_ways(&closed(&heights), &touch);
    }
    let all_but_the_end = [0.5 * T, 0.25 * T, -0.5 * T, 0.0, T];
    expect_all_ways(&closed(&all_but_the_end), &touch);
    for end in [1.0, 1.25] {
        let past = closed(&[-0.5 * T, 1.0, 2.0, 1.0, -end * T]);
        let before = 0.75 + 0.25 / (1.0 + end * T);
        expect_all_ways(&past, &[(0.0, Transversal), (before, Transversal)]);
    }
    let back_over_the_edge = closed(&[1.25 * T, -1.0, 1.0, 2.0, 0.75 * T]);
    let after = 0.25 * 1.25 * T / (1.0 + 1.25 * T);
    let apart = [(after, Transversal), (0.375, Transversal), (1.0, Tangent)];
    expect_all_ways(&back_over_the_edge, &apart);
}

/// From 0.1 to 1.1 the end less the domain's length is not the start but a
/// little after it, where the curve is no longer in the band.
#[test]
fn a_corner_at_the_seam_that_just_reaches_the_band_is_one_point() {
    for domain in [[0.0, 1.0], [0.1, 0.7], [0.1, 1.1]] {
        let corner = closed_over(domain, &[below(T), 1.0, 2.0, 1.0, below(T)]);
        for (curve, _) in all_ways(&corner, &[]) {
            let result = solve(&curve, &floor(), binary_tol());
            let seam = [(domain[0], Tangent)];
            expect_points(&curve, &floor(), &result, binary_tol(), &seam);
        }
    }
}

/// The curve crosses the plane just before the seam, and its start is on the
/// same stretch: one domain's length on, whatever that is.
#[test]
fn a_crossing_just_before_the_seam_is_the_one_point_at_the_start() {
    for domain in [[0.0, 1.0], [0.1, 1.1], [3.0, 3.5]] {
        let curve = closed_over(domain, &[-0.5 * T, -1.0, 1.0, -0.5 * T]);
        let middle = 0.5 * (domain[0] + domain[1]);
        for (curve, _) in all_ways(&curve, &[]) {
            let result = solve(&curve, &floor(), binary_tol());
            let at = [(domain[0], Transversal), (middle, Transversal)];
            expect_points(&curve, &floor(), &result, binary_tol(), &at);
        }
    }
}

/// The curve starts over the plane and ends under it, and has no root beside the
/// seam.
#[test]
fn a_closed_spline_that_crosses_in_the_gap_between_its_ends_crosses_at_the_seam() {
    let curve = closed(&[0.25 * T, 1.0, -1.0, -0.5 * T]);
    for (curve, _) in all_ways(&curve, &[]) {
        let result = solve(&curve, &floor(), binary_tol());
        let at = [(0.0, Transversal), (0.5, Transversal)];
        expect_points(&curve, &floor(), &result, binary_tol(), &at);
    }
}

/// The end is off the patch, so the stretch has a point of its own.
#[test]
fn a_seam_with_one_end_in_the_band_off_the_patch_leaves_the_stretch_its_point() {
    let away = closed(&[0.5 * T, 1.0, 2.0, 1.0, 1.25 * T]);
    let turn = closed(&[0.5 * T, 0.25 * T, 1.0, 2.0, 1.25 * T]);
    let all_but_the_end = closed(&[0.5 * T, 0.25 * T, 0.375 * T, 0.5 * T, T]);
    for (curve, at) in [
        (&away, vec![]),
        (&turn, vec![(0.25, Tangent)]),
        (&all_but_the_end, vec![(0.25, Tangent)]),
    ] {
        for (curve, at) in all_ways(curve, &at) {
            let result = solve(&curve, &floor_from(0.5), binary_tol());
            if at.is_empty() {
                assert!(result.is_empty(), "{result:?}");
            } else {
                expect_points(&curve, &floor_from(0.5), &result, binary_tol(), &at);
            }
        }
    }
}

/// A circle of radius 1 in a plane of constant y, a whole turn from the angle
/// `start`, and the same as a spline.
fn upright_twin(centre: f64, start: f64) -> (Circle, NurbsCurve) {
    let f = frame([centre; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let turn = range(start, start + TAU);
    let circle = Circle::new(f, 1.0, turn, binary_tol()).unwrap();
    let spline = NurbsCurve::from_circle(&circle).unwrap();
    (circle, spline)
}

fn contacts(curve: &dyn Curve, level: f64) -> Vec<Contact> {
    let result = solve(curve, &level_plane(level, 2e3), binary_tol());
    result.points().iter().map(|p| p.contact).collect()
}

/// The contacts of `curve` with the plane at `level`, and those of its mirror
/// image with the plane at `-level`, each from both ends.
fn contacts_all_ways(curve: &NurbsCurve, level: f64) -> [Vec<Contact>; 4] {
    let [side, mirrored] = both_sides(curve);
    let back = |curve: &NurbsCurve, level: f64| {
        let mut found = contacts(&curve.reversed().unwrap(), level);
        found.reverse();
        found
    };
    [
        back(&side, level),
        back(&mirrored, -level),
        contacts(&side, level),
        contacts(&mirrored, -level),
    ]
}

/// Where the centre is, and what the angles of the seam are near. The two ends
/// of a whole turn as a spline differ by the rounding of its points, which
/// grows with the first, and by that of the angle, which grows with the second.
/// The rounded turn is too long near 4e3 and too short near -8e3.
const PLACES: [(f64, f64); 4] = [(0.0, 0.0), (1e3, 0.0), (0.0, 4e3), (0.0, -8e3)];

/// The two ends of the spline differ by rounding, which may put one of them in
/// the band and not the other.
#[test]
fn a_seam_at_exactly_the_tolerance_gives_the_contacts_of_the_circle() {
    for (centre, near) in PLACES {
        let mut only_one = 0;
        let angles = (0..250).map(|i| 0.0246 * f64::from(i) - 3.0);
        for start in angles.chain([-0.15444607941826272]) {
            let (circle, spline) = upright_twin(centre, near + start);
            let points = spline.control_points();
            let ends = [points[0].z, points[points.len() - 1].z];
            for level in ends.into_iter().flat_map(|z| [z - T, z + T]) {
                let is_in = ends.map(|z| (z - level).abs() < T);
                only_one += usize::from(is_in[0] != is_in[1]);
                let exact = contacts(&circle, level);
                for found in contacts_all_ways(&spline, level) {
                    assert_eq!(found, exact, "{centre}, from {near} + {start}, at {level}");
                }
            }
        }
        assert!(only_one > 0, "at {centre}, from {near}");
    }
}

/// Rounding decides here between a touch and a miss, or a touch and two
/// crossings, and nothing else is right.
#[test]
fn a_seam_at_exactly_the_tolerance_where_the_curve_turns_back_adds_no_point() {
    for (centre, near) in PLACES {
        let turns = (near / TAU).round() * TAU;
        for i in -100..=100 {
            let start = FRAC_PI_2 + turns + 1e-8 * f64::from(i);
            let (_, spline) = upright_twin(centre, start);
            let top = spline.control_points()[0].z;
            for (level, other) in [(top - T, vec![Transversal; 2]), (top + T, vec![])] {
                for found in contacts_all_ways(&spline, level) {
                    let either = found == [Tangent] || found == other;
                    assert!(either, "{found:?} at {centre}, from {start}, at {level}");
                }
            }
        }
    }
}

/// A polygon that starts exactly the tolerance over the plane `z = 0` and ends
/// less than that over it by `gap`. It comes to the seam from above and leaves
/// it below. The start falls by 1 for each 1 of the parameter, the end is level,
/// and the point furthest from `x = away` is 64 from it, on the plane.
fn ends_apart(away: f64, start: f64, gap: f64) -> NurbsCurve {
    let end = T - gap;
    let points = [
        [0.0, 0.0, T],
        [1.0, 0.0, T - 1.0],
        [64.0, 0.0, 0.0],
        [1.0, 0.0, 1.0],
        [0.0, 1.0, end],
        [0.0, 0.0, end],
    ];
    let points = points.map(|[x, y, z]| point([away + x, y, z])).to_vec();
    let knots = [0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0].map(|k| start + k);
    let knots = KnotVector::new(1, knots.to_vec()).unwrap();
    NurbsCurve::new(knots, points, vec![1.0; 6]).unwrap()
}

/// The rounding is the epsilon of an `f64` times 16 times the distance of the
/// furthest point from the origin, plus the parameter times the slope at an end.
#[test]
fn ends_that_differ_by_exactly_the_rounding_are_one_point() {
    for (away, start, steps) in [
        (0.0, 0.0, 16.0 * 64.0),
        (960.0, 0.0, 16.0 * 1024.0),
        (0.0, -1024.0, 16.0 * 64.0 + 1024.0),
    ] {
        let rounding = steps * f64::EPSILON;
        let just_over = T - (T - rounding).next_down();
        let one = [(start + 2.0, Transversal), (start + 5.0, Transversal)];
        let two = [
            (start + T, Transversal),
            (start + 2.0, Transversal),
            (start + 5.0, Tangent),
        ];
        let flat = frame([away, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let on = plane(flat, (-100.0, 100.0), (-100.0, 100.0));
        for (gap, expected) in [
            (0.5 * rounding, &one[..]),
            (rounding, &one),
            (just_over, &two),
            (2.0 * rounding, &two),
        ] {
            for curve in both_sides(&ends_apart(away, start, gap)) {
                let result = solve(&curve, &on, binary_tol());
                expect_points(&curve, &on, &result, binary_tol(), expected);
            }
        }
    }
}

/// The curve is steep at its last parameter, 1024, and level at its first.
#[test]
fn the_rounding_between_two_ends_is_that_of_the_steeper_one() {
    let start = 1019.0;
    let rounding = (16.0 * 64.0 + 1024.0) * f64::EPSILON;
    let just_over = T - (T - rounding).next_down();
    let one = [(start, Transversal), (start + 3.0, Transversal)];
    let two = [
        (start, Tangent),
        (start + 3.0, Transversal),
        (start + 5.0 - T, Transversal),
    ];
    for (gap, expected) in [(rounding, &one[..]), (just_over, &two)] {
        let back = ends_apart(0.0, start, gap).reversed().unwrap();
        for curve in both_sides(&back) {
            let on = level_plane(0.0, 100.0);
            let result = solve(&curve, &on, binary_tol());
            expect_points(&curve, &on, &result, binary_tol(), expected);
        }
    }
}

/// The curve passes the plane and just reaches the far edge of the band at the
/// seam: the end is past the edge by 2^-40, and the start short of it by as
/// much. That is rounding a metre from the origin.
#[test]
fn a_seam_that_rounding_puts_past_the_far_edge_of_the_band_is_one_touch() {
    let peak = closed(&[T - TINY, -1.0, -2.0, -1.0, T + TINY]);
    let far = shifted(&peak, [1e3, 0.0, 0.0]);
    let flat = frame([1e3, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let on = plane(flat, (-10.0, 10.0), (-10.0, 10.0));
    expect_on(&on, &far, binary_tol(), &[(0.0, Tangent)]);
}

/// The seam is on the stretch but off the patch, which ends between it and the
/// stretch's own point.
#[test]
fn a_closed_spline_whose_seam_is_off_the_patch_keeps_the_point_across_it() {
    let f = frame([0.0, 0.0, 1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = FRAC_PI_2;
    for before in [2e-3, -2e-3] {
        let curve = upright(top - before);
        let side = if before > 0.0 {
            (-1.0, 1e-3)
        } else {
            (-1e-3, 1.0)
        };
        let result = solve(&curve, &plane(f, side, (-1.0, 1.0)), tol());
        let points = result.points();
        assert_eq!(points.len(), 1, "{result:?}");
        assert_eq!(points[0].contact, Tangent);
        assert!((points[0].point - point([0.0, 0.0, 1.0])).length() < 1e-7);
    }
}
