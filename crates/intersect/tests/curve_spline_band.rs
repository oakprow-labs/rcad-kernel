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
use geometry::{Circle, Plane};
use intersect::Contact::{self, Tangent, Transversal};
use intersect::CurveSurfaceIntersection;
use numeric::Tolerance;
use nurbs::NurbsCurve;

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
    let turn = range(start, start + std::f64::consts::TAU);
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
    let top = std::f64::consts::FRAC_PI_2;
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

/// The seam is on the stretch but off the patch, which ends between it and the
/// stretch's own point.
#[test]
fn a_closed_spline_whose_seam_is_off_the_patch_keeps_the_point_across_it() {
    let f = frame([0.0, 0.0, 1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top = std::f64::consts::FRAC_PI_2;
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
