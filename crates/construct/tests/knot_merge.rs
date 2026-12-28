//! Part b of P4-10: the knot merge limit, `KNOT_MERGE_FRACTION = 2^-44`.
//!
//! Knots of the compatible curves closer than `KNOT_MERGE_FRACTION * (d - c)` count as
//! one (`<`: at the limit they stay two). An interior knot closer than the
//! limit to an end of the common domain `[c, d]` is refused (`k - c < limit` or
//! `d - k < limit`). Boundary values come from `oracle/knot_merge.py` and
//! `oracle/knot_merge_b.py` (Python `fractions`, each value checked to be
//! exactly representable as an `f64`), pasted below with their derivation.

use crate::common;

use common::*;
use nurbs::{MAX_KNOT, NurbsCurve, NurbsError};
use rcad_construct::{CompatibleCurve, ConstructError, KNOT_MERGE_FRACTION, make_compatible};

// ---- helpers local to this file ------------------------------------------

fn spline_curve(
    degree: usize,
    knots: Vec<f64>,
    points: Vec<geometry::Point3>,
    weights: Vec<f64>,
) -> NurbsCurve {
    NurbsCurve::new(
        nurbs::KnotVector::new(degree, knots).unwrap(),
        points,
        weights,
    )
    .unwrap()
}

/// Non-rational curve of `degree` on `[c, d]` with the given interior knots
/// (with repeats), one dyadic control point per basis function:
/// point `i` is `size * (t, t^2, (t - 1/2)^3)`, `t = i / 16`.
fn curve_with_knots(degree: usize, c: f64, d: f64, interior: &[f64], size: f64) -> NurbsCurve {
    let count = interior.len() + degree + 1;
    let mut knots = vec![c; degree + 1];
    knots.extend_from_slice(interior);
    knots.extend(vec![d; degree + 1]);
    let points = (0..count)
        .map(|i| {
            let t = i as f64 / 16.0;
            p(
                size * t,
                size * t * t,
                size * (t - 0.5) * (t - 0.5) * (t - 0.5),
            )
        })
        .collect();
    spline_curve(degree, knots, points, vec![1.0; count])
}

/// The knots strictly inside the domain, with repeats.
fn interior_knots(curve: &NurbsCurve) -> Vec<f64> {
    let knots = curve.knots().as_slice();
    let degree = curve.degree();
    knots[degree + 1..knots.len() - degree - 1].to_vec()
}

fn rounding(size: f64) -> f64 {
    64.0 * EPS * size
}

#[track_caller]
fn assert_bits_eq(actual: &[f64], expected: &[f64], what: &str) {
    assert_eq!(
        actual.len(),
        expected.len(),
        "{what}: {actual:?} vs {expected:?}"
    );
    for (i, (a, e)) in actual.iter().zip(expected).enumerate() {
        assert_eq!(a.to_bits(), e.to_bits(), "{what}[{i}]: {a:e} vs {e:e}");
    }
}

/// Largest distance between the input's point at `u` and the output's point at
/// `map.apply(u)` over `n + 1` evenly spaced `u`.
fn shape_gap(input: &NurbsCurve, out: &CompatibleCurve, n: usize) -> f64 {
    let domain = input.domain();
    spaced(domain.start(), domain.end(), n)
        .into_iter()
        .map(|u| {
            let before = input.point_at(u).unwrap();
            let after = out.curve.point_at(out.map.apply(u)).unwrap();
            (before - after).length()
        })
        .fold(0.0, f64::max)
}

fn permutations(n: usize) -> Vec<Vec<usize>> {
    fn go(rest: &mut Vec<usize>, chosen: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if rest.is_empty() {
            out.push(chosen.clone());
            return;
        }
        for k in 0..rest.len() {
            let x = rest.remove(k);
            chosen.push(x);
            go(rest, chosen, out);
            chosen.pop();
            rest.insert(k, x);
        }
    }
    let mut out = Vec::new();
    go(&mut (0..n).collect(), &mut Vec::new(), &mut out);
    out
}

/// Interior knots (with repeats) of the first output curve.
fn merged(out: &[CompatibleCurve]) -> Vec<f64> {
    interior_knots(&out[0].curve)
}

fn degree_one(c: f64, d: f64, knot: f64) -> NurbsCurve {
    curve_with_knots(1, c, d, &[knot], 1.0)
}

fn limit(c: f64, d: f64) -> f64 {
    (d - c) * KNOT_MERGE_FRACTION
}

#[test]
fn the_limit_is_two_to_the_minus_forty_four() {
    // oracle/knot_merge.py: float(2^-44) = 5.684341886080802e-14, hex 0x1.0p-44.
    assert_eq!(KNOT_MERGE_FRACTION, 5.684341886080802e-14);
    assert_eq!(KNOT_MERGE_FRACTION, 2f64.powi(-44));
}

// ---- the limit: merge if k - s < limit ---------------------------------

/// (c, d, s, limit): a knot `s` well inside `[c, d]`. Derivation, exact in
/// rationals: `limit = (d - c) * 2^-44`, and every one of `s + limit`, its
/// neighbours, `c + limit` and `d - limit` is an exact `f64`.
const DOMAINS: [(f64, f64, f64, f64); 3] = [
    (0.0, 1.0, 0.5, 5.684341886080802e-14),
    (524288.0, 1048576.0, 786432.0, 2.9802322387695312e-08),
    (-MAX_KNOT, MAX_KNOT, 1.0, 1.1920928955078125e-07),
];

#[test]
fn the_limit_of_each_domain_agrees_with_the_oracle() {
    for (c, d, _, want) in DOMAINS {
        assert_eq!(limit(c, d).to_bits(), want.to_bits(), "[{c}, {d}]");
    }
}

#[test]
fn knots_exactly_the_limit_apart_stay_two() {
    // oracle: [0,1] 0.5 + limit = 0.5000000000000568; [2^19, 2^20]
    // 786432.0000000298; [-2^20, 2^20] 1.0000001192092896.
    let want = [0.5000000000000568, 786432.0000000298, 1.0000001192092896];
    for ((c, d, s, _), w) in DOMAINS.into_iter().zip(want) {
        let k = s + limit(c, d);
        assert_eq!(k, w);
        let out =
            make_compatible(&[degree_one(c, d, s), degree_one(c, d, k)], tolerance()).unwrap();
        assert_bits_eq(&merged(&out), &[s, k], &format!("[{c}, {d}]"));
        assert_eq!(out[0].knot_shift, 0.0);
        assert_eq!(out[1].knot_shift, 0.0);
    }
}

#[test]
fn knots_one_ulp_under_the_limit_apart_merge_into_the_lower() {
    // oracle next_down(s + limit): 0.5000000000000567, 786432.0000000297,
    // 1.0000001192092893; the shift is k - s (an exact subtraction):
    // 5.67323965583455e-14, 2.9685907065868378e-08, 1.1920928932873665e-07.
    let ks = [0.5000000000000567, 786432.0000000297, 1.0000001192092893];
    let shifts = [
        5.67323965583455e-14,
        2.9685907065868378e-08,
        1.1920928932873665e-07,
    ];
    for (((c, d, s, _), k), shift) in DOMAINS.into_iter().zip(ks).zip(shifts) {
        assert_eq!(next_down(s + limit(c, d)), k);
        let out =
            make_compatible(&[degree_one(c, d, s), degree_one(c, d, k)], tolerance()).unwrap();
        let label = format!("[{c}, {d}]");
        assert_bits_eq(&merged(&out), &[s], &label);
        assert_eq!(out[0].knot_shift, 0.0, "{label}");
        assert_eq!(out[1].knot_shift, shift, "{label}");
        assert_eq!(out[1].knot_shift, k - s, "{label}");
        assert!(out[1].knot_shift < limit(c, d), "{label}");
        assert_eq!(out[0].curve.control_points().len(), 3, "{label}");
        assert_eq!(out[1].curve.control_points().len(), 3, "{label}");
    }
}

#[test]
fn knots_one_ulp_over_the_limit_apart_stay_two() {
    // oracle next_up(s + limit): 0.500000000000057, 786432.0000000299,
    // 1.0000001192092898.
    let ks = [0.500000000000057, 786432.0000000299, 1.0000001192092898];
    for ((c, d, s, _), k) in DOMAINS.into_iter().zip(ks) {
        assert_eq!(next_up(s + limit(c, d)), k);
        let out =
            make_compatible(&[degree_one(c, d, s), degree_one(c, d, k)], tolerance()).unwrap();
        assert_bits_eq(&merged(&out), &[s, k], &format!("[{c}, {d}]"));
        assert_eq!(out[1].knot_shift, 0.0);
    }
}

#[test]
fn the_merge_is_the_same_the_other_way_round() {
    // Higher knot in the first curve: the value is still the lower one, and the
    // first curve is the one that moves.
    for (c, d, s, _) in DOMAINS {
        let k = next_down(s + limit(c, d));
        let out =
            make_compatible(&[degree_one(c, d, k), degree_one(c, d, s)], tolerance()).unwrap();
        assert_bits_eq(&merged(&out), &[s], "lower wins");
        assert_eq!(out[0].knot_shift, k - s);
        assert_eq!(out[1].knot_shift, 0.0);
    }
}

#[test]
fn a_merge_keeps_the_control_points_and_weights_of_the_moved_curve() {
    let (c, d, s) = (0.0, 1.0, 0.5);
    let k = next_down(s + limit(c, d));
    let b = degree_one(c, d, k);
    let out = make_compatible(&[degree_one(c, d, s), b.clone()], tolerance()).unwrap();
    assert_eq!(out[1].curve.control_points(), b.control_points());
    assert_eq!(out[1].curve.weights(), b.weights());
}

#[test]
fn identical_knots_are_one_and_report_no_shift() {
    let out = make_compatible(
        &[degree_one(0.0, 1.0, 0.5), degree_one(0.0, 1.0, 0.5)],
        tolerance(),
    )
    .unwrap();
    assert_bits_eq(&merged(&out), &[0.5], "equal");
    assert_eq!(out[0].knot_shift, 0.0);
    assert_eq!(out[1].knot_shift, 0.0);
}

#[test]
fn the_limit_is_measured_in_the_common_parameter() {
    // First curve on [0, 1], knot 0.5. Second on [0, 2]: a knot k maps to k / 2,
    // exact. 1 + 2^-43 (oracle: 1.0000000000001137) maps to 0.5 + 2^-44: at the
    // limit, two knots. One ulp below it (1.0000000000001135) maps to
    // 0.5000000000000567, a merge, with knot_shift 5.67323965583455e-14
    // (= 2^-44 - 2^-53).
    let a = curve_with_knots(1, 0.0, 1.0, &[0.5], 1.0);
    let at = 1.0 + 2f64.powi(-43);
    assert_eq!(at, 1.0000000000001137);
    let b = curve_with_knots(1, 0.0, 2.0, &[at], 1.0);
    let out = make_compatible(&[a.clone(), b], tolerance()).unwrap();
    assert_bits_eq(
        &merged(&out),
        &[0.5, 0.5 + KNOT_MERGE_FRACTION],
        "at the limit",
    );
    assert_eq!(out[1].knot_shift, 0.0);

    let under = curve_with_knots(1, 0.0, 2.0, &[next_down(at)], 1.0);
    assert_eq!(next_down(at), 1.0000000000001135);
    let out = make_compatible(&[a.clone(), under], tolerance()).unwrap();
    assert_bits_eq(&merged(&out), &[0.5], "under the limit");
    assert_eq!(out[1].knot_shift, 5.67323965583455e-14);
    assert_eq!(out[1].knot_shift, KNOT_MERGE_FRACTION - 2f64.powi(-53));

    let over = curve_with_knots(1, 0.0, 2.0, &[next_up(at)], 1.0);
    let out = make_compatible(&[a, over], tolerance()).unwrap();
    assert_eq!(merged(&out).len(), 2, "over the limit");
    assert_eq!(out[1].knot_shift, 0.0);
}

// ---- groups are measured from their start, so they are not transitive ----

/// `s + m * L` with `s = 0.5` on `[0, 1]`. Oracle values: m = 0: 0.5,
/// 0.75: 0.5000000000000426, 1.5: 0.5000000000000853, 2.25: 0.5000000000001279.
fn knot_at(multiple_of_limit: f64) -> f64 {
    0.5 + multiple_of_limit * KNOT_MERGE_FRACTION
}

#[test]
fn the_oracle_knots_are_what_the_helper_builds() {
    assert_eq!(knot_at(0.75), 0.5000000000000426);
    assert_eq!(knot_at(1.5), 0.5000000000000853);
    assert_eq!(knot_at(2.25), 0.5000000000001279);
}

#[test]
fn grouping_is_from_the_start_of_the_group_not_from_the_neighbour() {
    // s, s + 0.75 L, s + 1.5 L: the first two merge (0.75 L < L); the third is
    // 1.5 L from the start, so it is its own group, though 0.75 L from its
    // neighbour.
    let ks = [knot_at(0.0), knot_at(0.75), knot_at(1.5)];
    let curves: Vec<NurbsCurve> = ks.iter().map(|&k| degree_one(0.0, 1.0, k)).collect();
    let out = make_compatible(&curves, tolerance()).unwrap();
    assert_bits_eq(&merged(&out), &[ks[0], ks[2]], "groups");
    assert_eq!(out[0].knot_shift, 0.0);
    assert_eq!(out[1].knot_shift, ks[1] - ks[0]);
    assert_eq!(out[2].knot_shift, 0.0);
}

#[test]
fn a_fourth_knot_makes_a_second_group_of_two() {
    // oracle: groups {0.5, 0.5000000000000426} and
    // {0.5000000000000853, 0.5000000000001279}; both shifts 4.263256414560601e-14.
    let ks = [knot_at(0.0), knot_at(0.75), knot_at(1.5), knot_at(2.25)];
    let curves: Vec<NurbsCurve> = ks.iter().map(|&k| degree_one(0.0, 1.0, k)).collect();
    let out = make_compatible(&curves, tolerance()).unwrap();
    assert_bits_eq(&merged(&out), &[ks[0], ks[2]], "groups");
    let shifts: Vec<f64> = out.iter().map(|o| o.knot_shift).collect();
    assert_eq!(
        shifts,
        [0.0, 4.263256414560601e-14, 0.0, 4.263256414560601e-14]
    );
}

#[test]
fn the_result_does_not_depend_on_the_order_of_the_curves() {
    let ks = [knot_at(0.0), knot_at(0.75), knot_at(1.5), knot_at(2.25)];
    let curves: Vec<NurbsCurve> = ks.iter().map(|&k| degree_one(0.0, 1.0, k)).collect();
    let reference = make_compatible(&curves, tolerance()).unwrap();
    for order in permutations(curves.len()) {
        let shuffled: Vec<NurbsCurve> = order.iter().map(|&i| curves[i].clone()).collect();
        let out = make_compatible(&shuffled, tolerance()).unwrap();
        assert_bits_eq(&merged(&out), &[ks[0], ks[2]], &format!("{order:?}"));
        for (slot, &i) in order.iter().enumerate() {
            assert_eq!(
                out[slot].knot_shift.to_bits(),
                reference[i].knot_shift.to_bits(),
                "{order:?} curve {i}"
            );
        }
    }
}

#[test]
fn two_knots_exactly_the_limit_apart_are_never_one_and_the_next_joins_the_second() {
    // s, s + L stay two; s + 1.5 L is 1.5 L from the first but 0.5 L from the
    // second, so it joins the second's group.
    let ks = [knot_at(0.0), knot_at(1.0), knot_at(1.5)];
    let curves: Vec<NurbsCurve> = ks.iter().map(|&k| degree_one(0.0, 1.0, k)).collect();
    let out = make_compatible(&curves, tolerance()).unwrap();
    assert_bits_eq(&merged(&out), &[ks[0], ks[1]], "groups");
    assert_eq!(out[2].knot_shift, ks[2] - ks[1]);
}

// ---- merged multiplicity must not pass the degree ---------------------

fn with_knots(degree: usize, knots: &[f64]) -> NurbsCurve {
    curve_with_knots(degree, 0.0, 1.0, knots, 1.0)
}

#[track_caller]
fn too_high(
    result: &Result<Vec<CompatibleCurve>, ConstructError>,
    multiplicity: usize,
    max: usize,
) {
    assert!(
        matches!(
            result,
            Err(ConstructError::Nurbs(NurbsError::InteriorMultiplicityTooHigh {
                multiplicity: m,
                max: x,
                ..
            })) if *m == multiplicity && *x == max
        ),
        "{result:?}"
    );
}

/// oracle: 0.5 + 2^-46 = 0.5000000000000142, 0.5 + 2^-45 = 0.5000000000000284,
/// 0.5 + 0.75 L = 0.5000000000000426: all strictly under L from 0.5.
const GROUP: [f64; 4] = [
    0.5,
    0.5000000000000142,
    0.5000000000000284,
    0.5000000000000426,
];

#[test]
fn a_merged_multiplicity_of_exactly_the_degree_is_accepted() {
    for degree in 2..=4usize {
        let group = &GROUP[..degree];
        let a = with_knots(degree, group);
        let b = with_knots(degree, &[0.5]);
        let out = make_compatible(&[a.clone(), b], tolerance()).unwrap();
        assert_bits_eq(
            &merged(&out),
            &vec![0.5; degree],
            &format!("degree {degree}"),
        );
        assert_eq!(
            out[0].knot_shift,
            group[degree - 1] - 0.5,
            "degree {degree}"
        );
        assert_eq!(
            out[0].curve.control_points(),
            a.control_points(),
            "points unchanged"
        );
        assert_eq!(
            out[1].curve.control_points().len(),
            out[0].curve.control_points().len()
        );
        assert_eq!(out[1].knot_shift, 0.0);
    }
}

#[test]
fn a_merged_multiplicity_of_one_over_the_degree_is_refused() {
    for degree in 2..=3usize {
        let a = with_knots(degree, &GROUP[..degree + 1]);
        let b = with_knots(degree, &[0.25]);
        let result = make_compatible(&[a, b], tolerance());
        too_high(&result, degree + 1, degree);
    }
}

#[test]
fn multiplicities_of_different_curves_in_one_group_are_not_summed() {
    // Each curve has one knot in the group; the output multiplicity is the
    // largest per curve (1), not the sum over curves (3).
    let curves: Vec<NurbsCurve> = GROUP[..3].iter().map(|&k| with_knots(2, &[k])).collect();
    let out = make_compatible(&curves, tolerance()).unwrap();
    assert_bits_eq(&merged(&out), &[0.5], "one single knot");
}

#[test]
fn a_knot_just_outside_the_group_does_not_add_to_its_multiplicity() {
    // Degree 2: 0.5, 0.5 + 0.75 L merge (sum 2 = p); 0.5 + L (exactly the limit
    // from the group's start) is a different group, so it is not summed in.
    let near = knot_at(0.75);
    let at = knot_at(1.0);
    let a = with_knots(2, &[0.5, near, at]);
    let b = with_knots(2, &[0.25]);
    let out = make_compatible(&[a, b], tolerance()).unwrap();
    assert_bits_eq(&merged(&out), &[0.25, 0.5, 0.5, at], "two groups");
}

// ---- a knot near an end of the common domain: k - c < limit, d - k < limit

#[test]
fn a_knot_exactly_the_limit_from_the_start_is_kept() {
    // oracle: c + limit = 5.684341886080802e-14 on [0, 1].
    let k = limit(0.0, 1.0);
    assert_eq!(k, 5.684341886080802e-14);
    let out = make_compatible(
        &[degree_one(0.0, 1.0, 0.5), degree_one(0.0, 1.0, k)],
        tolerance(),
    )
    .unwrap();
    assert_bits_eq(&merged(&out), &[k, 0.5], "kept");
}

#[test]
fn a_knot_one_ulp_under_the_limit_from_the_start_is_refused() {
    let k = next_down(limit(0.0, 1.0)); // oracle: 5.684341886080801e-14
    assert_eq!(k, 5.684341886080801e-14);
    assert_eq!(
        make_compatible(
            &[degree_one(0.0, 1.0, 0.5), degree_one(0.0, 1.0, k)],
            tolerance()
        ),
        Err(ConstructError::KnotAtEnd { index: 1, knot: k })
    );
}

#[test]
fn a_knot_one_ulp_over_the_limit_from_the_start_is_kept() {
    let k = next_up(limit(0.0, 1.0)); // oracle: 5.684341886080803e-14
    assert_eq!(k, 5.684341886080803e-14);
    let out = make_compatible(
        &[degree_one(0.0, 1.0, 0.5), degree_one(0.0, 1.0, k)],
        tolerance(),
    )
    .unwrap();
    assert_bits_eq(&merged(&out), &[k, 0.5], "kept");
}

#[test]
fn a_knot_exactly_the_limit_from_the_end_is_kept() {
    // oracle: d - limit = 0.9999999999999432.
    let k = 1.0 - limit(0.0, 1.0);
    assert_eq!(k, 0.9999999999999432);
    let out = make_compatible(
        &[degree_one(0.0, 1.0, 0.5), degree_one(0.0, 1.0, k)],
        tolerance(),
    )
    .unwrap();
    assert_bits_eq(&merged(&out), &[0.5, k], "kept");
}

#[test]
fn a_knot_one_ulp_under_the_limit_from_the_end_is_refused() {
    let k = next_up(1.0 - limit(0.0, 1.0)); // oracle: 0.9999999999999433
    assert_eq!(k, 0.9999999999999433);
    assert_eq!(
        make_compatible(
            &[degree_one(0.0, 1.0, 0.5), degree_one(0.0, 1.0, k)],
            tolerance()
        ),
        Err(ConstructError::KnotAtEnd { index: 1, knot: k })
    );
}

#[test]
fn a_knot_one_ulp_over_the_limit_from_the_end_is_kept() {
    let k = next_down(1.0 - limit(0.0, 1.0)); // oracle: 0.999999999999943
    assert_eq!(k, 0.999999999999943);
    let out = make_compatible(
        &[degree_one(0.0, 1.0, 0.5), degree_one(0.0, 1.0, k)],
        tolerance(),
    )
    .unwrap();
    assert_bits_eq(&merged(&out), &[0.5, k], "kept");
}

#[test]
fn the_end_limit_scales_with_the_domain() {
    // [2^19, 2^20]: limit 2^-25 = 2.9802322387695312e-08.
    // oracle: c + limit 524288.0000000298 (next_down ...0297, next_up ...0299),
    // d - limit 1048575.9999999702 (next_up ...9703, next_down ...9701).
    let (c, d) = (524288.0, 1048576.0);
    let l = limit(c, d);
    assert_eq!(l, 2f64.powi(-25));
    let mid = degree_one(c, d, 786432.0);
    for kept in [c + l, next_up(c + l), d - l, next_down(d - l)] {
        let out = make_compatible(&[mid.clone(), degree_one(c, d, kept)], tolerance());
        assert!(out.is_ok(), "{kept}: {out:?}");
    }
    let low = next_down(c + l);
    assert_eq!(low, 524288.0000000297);
    assert_eq!(
        make_compatible(&[mid.clone(), degree_one(c, d, low)], tolerance()),
        Err(ConstructError::KnotAtEnd {
            index: 1,
            knot: low
        })
    );
    let high = next_up(d - l);
    assert_eq!(high, 1048575.9999999703);
    assert_eq!(
        make_compatible(&[mid, degree_one(c, d, high)], tolerance()),
        Err(ConstructError::KnotAtEnd {
            index: 1,
            knot: high
        })
    );
}

#[test]
fn the_end_limit_at_the_widest_domain() {
    // [-2^20, 2^20]: limit 2^-23 = 1.1920928955078125e-07; oracle
    // c + limit = -1048575.9999998808, d - limit = 1048575.9999998808.
    let (c, d) = (-MAX_KNOT, MAX_KNOT);
    let l = limit(c, d);
    assert_eq!(l, 1.1920928955078125e-07);
    let mid = degree_one(c, d, 1.0);
    assert!(make_compatible(&[mid.clone(), degree_one(c, d, c + l)], tolerance()).is_ok());
    assert!(make_compatible(&[mid.clone(), degree_one(c, d, d - l)], tolerance()).is_ok());
    // `next_down` in `common` steps the bits, which moves a negative value
    // toward zero, away from `c`. The step toward `c` is std's `f64::next_down`.
    assert!(
        make_compatible(
            &[mid.clone(), degree_one(c, d, next_down(c + l))],
            tolerance()
        )
        .is_ok()
    );
    let low = (c + l).next_down();
    assert_eq!(low, -1048575.9999998809);
    assert!(low - c < l);
    assert_eq!(
        make_compatible(&[mid.clone(), degree_one(c, d, low)], tolerance()),
        Err(ConstructError::KnotAtEnd {
            index: 1,
            knot: low
        })
    );
    let high = next_up(d - l);
    assert_eq!(
        make_compatible(&[mid, degree_one(c, d, high)], tolerance()),
        Err(ConstructError::KnotAtEnd {
            index: 1,
            knot: high
        })
    );
}

#[test]
fn the_first_curve_can_be_the_one_refused_and_the_lowest_index_is_named() {
    let k = next_down(limit(0.0, 1.0));
    let curves = [degree_one(0.0, 1.0, k), degree_one(0.0, 1.0, k)];
    assert_eq!(
        make_compatible(&curves, tolerance()),
        Err(ConstructError::KnotAtEnd { index: 0, knot: k })
    );
}

#[test]
fn within_one_curve_the_lowest_refused_knot_is_named() {
    let low = next_down(limit(0.0, 1.0));
    let high = next_up(1.0 - limit(0.0, 1.0));
    let a = with_knots(2, &[0.5]);
    let b = with_knots(2, &[low, high]);
    assert_eq!(
        make_compatible(&[a, b], tolerance()),
        Err(ConstructError::KnotAtEnd {
            index: 1,
            knot: low
        })
    );
}

#[test]
fn an_interior_knot_that_maps_exactly_onto_the_start_is_refused() {
    // First domain [1, 2]; second [0, 1] with knot 2^-60: 1 + 2^-60 rounds to
    // exactly 1.0 = c.
    let a = curve_with_knots(1, 1.0, 2.0, &[1.5], 1.0);
    let b = curve_with_knots(1, 0.0, 1.0, &[2f64.powi(-60)], 1.0);
    assert_eq!(
        make_compatible(&[a, b], tolerance()),
        Err(ConstructError::KnotAtEnd {
            index: 1,
            knot: 1.0
        })
    );
}

#[test]
fn an_interior_knot_that_maps_exactly_onto_the_end_is_refused() {
    // First domain [1, 2]; second [0, 1] with knot 1 - 2^-53: 1 + (1 - 2^-53) =
    // 2 - 2^-53 is half-way between 2 - 2^-52 and 2, and rounds to even: 2.0 = d.
    let a = curve_with_knots(1, 1.0, 2.0, &[1.5], 1.0);
    let b = curve_with_knots(1, 0.0, 1.0, &[1.0 - 2f64.powi(-53)], 1.0);
    assert_eq!(
        make_compatible(&[a, b], tolerance()),
        Err(ConstructError::KnotAtEnd {
            index: 1,
            knot: 2.0
        })
    );
}

#[test]
fn a_knot_that_underflows_onto_the_start_of_the_common_domain_is_refused() {
    // Second curve on [0, 2^20]: the smallest subnormal, 5e-324, maps to
    // 5e-324 * 2^-20, which underflows to exactly 0 (oracle: 0.0), the start.
    // If nurbs refuses the subnormal knot this fails in setup, not in the code
    // under test.
    let tiny = f64::from_bits(1);
    let a = curve_with_knots(1, 0.0, 1.0, &[0.5], 1.0);
    let b = curve_with_knots(1, 0.0, 1048576.0, &[tiny], 1.0);
    assert_eq!(
        make_compatible(&[a, b], tolerance()),
        Err(ConstructError::KnotAtEnd {
            index: 1,
            knot: 0.0
        })
    );
}

#[test]
fn a_knot_refused_at_an_end_is_reported_before_a_multiplicity_too_high() {
    // Curve 0 would give multiplicity 3 in one group (degree 2); curve 1 has a
    // knot at the start: step 7a before 7c.
    let a = with_knots(2, &GROUP[..3]);
    let k = next_down(limit(0.0, 1.0));
    let b = with_knots(2, &[k]);
    assert_eq!(
        make_compatible(&[a, b], tolerance()),
        Err(ConstructError::KnotAtEnd { index: 1, knot: k })
    );
}

// ---- MAX_KNOT: every changed knot stays within +-MAX_KNOT ----------------

#[test]
fn mapping_onto_a_domain_at_the_edge_of_the_knot_range_stays_in_range() {
    // oracle: the second curve's knots 0.25 and 0.75 on [0, 1] map by
    // c + u * 2^19 to 655360.0 and 917504.0 on [2^19, 2^20], and to -917504.0
    // and -655360.0 on [-2^20, -2^19].
    for (c, d, want) in [
        (524288.0, 1048576.0, [655360.0, 917504.0]),
        (-1048576.0, -524288.0, [-917504.0, -655360.0]),
    ] {
        let mid = (c + d) / 2.0;
        let a = curve_with_knots(2, c, d, &[mid], 1.0);
        let b = curve_with_knots(2, 0.0, 1.0, &[0.25, 0.75], 1.0);
        let out = make_compatible(&[a.clone(), b], tolerance()).unwrap();
        let label = format!("[{c}, {d}]");
        let want_all = [want[0], mid, want[1]];
        for (i, o) in out.iter().enumerate() {
            assert_bits_eq(
                &interior_knots(&o.curve),
                &want_all,
                &format!("{label} curve {i}"),
            );
            for &k in o.curve.knots().as_slice() {
                assert!(k.abs() <= MAX_KNOT, "{label}: knot {k}");
                assert!(k >= c && k <= d, "{label}: knot {k}");
            }
            assert_eq!(o.curve.domain().start().to_bits(), c.to_bits());
            assert_eq!(o.curve.domain().end().to_bits(), d.to_bits());
        }
    }
}

#[test]
fn a_merge_near_the_edge_of_the_knot_range_stays_in_range() {
    // The second curve's knot is one ulp under the limit above the first's: the
    // merge value is the lower, and nothing leaves the range.
    let (c, d) = (524288.0, 1048576.0);
    let s = 786432.0;
    let k = next_down(s + limit(c, d));
    let out = make_compatible(&[degree_one(c, d, s), degree_one(c, d, k)], tolerance()).unwrap();
    for o in &out {
        for &x in o.curve.knots().as_slice() {
            assert!(x.abs() <= MAX_KNOT, "{x}");
        }
    }
    assert_bits_eq(&merged(&out), &[s], "merged");
}

// ---- nothing to merge: nothing changes ---------------------------------

#[test]
fn knots_far_apart_report_no_shift_and_keep_every_point() {
    let a = curve_with_knots(2, 0.0, 1.0, &[0.25, 0.5], 1.0);
    let b = curve_with_knots(2, 0.0, 1.0, &[0.25, 0.5], 2.0);
    let out = make_compatible(&[a.clone(), b.clone()], tolerance()).unwrap();
    assert_eq!(out[0].curve, a);
    assert_eq!(out[1].curve, b);
    assert_eq!(out[0].knot_shift, 0.0);
    assert_eq!(out[1].knot_shift, 0.0);
}

#[test]
fn a_merge_changes_the_shape_by_a_small_amount_the_shift_accounts_for() {
    // The merged curve differs from its input by about |C'| * knot_shift; this
    // size-1 curve has a derivative under 10 on [0, 1].
    let (c, d, s) = (0.0, 1.0, 0.5);
    let k = next_down(s + limit(c, d));
    let a = curve_with_knots(2, c, d, &[s], 1.0);
    let b = curve_with_knots(2, c, d, &[k], 1.0);
    let out = make_compatible(&[a.clone(), b.clone()], tolerance()).unwrap();
    assert!(shape_gap(&a, &out[0], 1000) <= rounding(1.0));
    let gap = shape_gap(&b, &out[1], 1000);
    assert!(gap <= 10.0 * out[1].knot_shift + rounding(1.0), "{gap:e}");
}
