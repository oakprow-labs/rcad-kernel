//! Part a of P4-10: what `make_compatible` refuses, and in which order.
//!
//! The order of the checks is the order of the steps in the spec: the number of
//! curves, the end weights, the closure, then the weights' scale. Within a
//! step the lowest curve index is reported. Every threshold is tested at, just
//! under and just over it, with its operator stated.

use crate::common;

use common::*;
use nurbs::{KnotVector, NurbsCurve, NurbsError};
use rcad_construct::{ConstructError, make_compatible};

// ---- helpers local to this file ------------------------------------------

fn spline_curve(
    degree: usize,
    knots: Vec<f64>,
    points: Vec<geometry::Point3>,
    weights: Vec<f64>,
) -> NurbsCurve {
    NurbsCurve::new(KnotVector::new(degree, knots).unwrap(), points, weights).unwrap()
}

/// Degree 1, knots `[a, a, b, b]`, weights 1.
fn line_curve(p0: geometry::Point3, p1: geometry::Point3, a: f64, b: f64) -> NurbsCurve {
    spline_curve(1, vec![a, a, b, b], vec![p0, p1], vec![1.0, 1.0])
}

/// A degree 1 curve with first and last weights as given: two points.
fn line_with_end_weights(first: f64, last: f64) -> NurbsCurve {
    spline_curve(
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0)],
        vec![first, last],
    )
}

/// A degree 1 curve on `[0, 1]` whose last point is `gap` from its first along
/// x: closed exactly when `gap` is strictly under the linear tolerance.
fn loop_with_gap(gap: f64) -> NurbsCurve {
    spline_curve(
        1,
        vec![0.0, 0.0, 0.5, 1.0, 1.0],
        vec![p(0.0, 0.0, 0.0), p(1.0, 1.0, 0.0), p(gap, 0.0, 0.0)],
        vec![1.0; 3],
    )
}

fn closed_loop() -> NurbsCurve {
    loop_with_gap(0.0)
}

/// An open curve: first and last points 1 mm apart.
fn open_line() -> NurbsCurve {
    line_curve(p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0), 0.0, 1.0)
}

/// A Bezier curve of `degree` on `[0, 1]`, dyadic points
/// `(t, t^2, (t - 1/2)^3)`, `t = i / 16`.
fn bezier(degree: usize) -> NurbsCurve {
    let mut knots = vec![0.0; degree + 1];
    knots.extend(vec![1.0; degree + 1]);
    let points = (0..=degree)
        .map(|i| {
            let t = i as f64 / 16.0;
            p(t, t * t, (t - 0.5) * (t - 0.5) * (t - 0.5))
        })
        .collect();
    spline_curve(degree, knots, points, vec![1.0; degree + 1])
}

fn weights_too_far_apart() -> ConstructError {
    ConstructError::Nurbs(NurbsError::WeightsTooFarApart)
}

// ---- count: at least one curve -----------------------------------------

#[test]
fn no_curves_is_refused() {
    assert_eq!(
        make_compatible(&[], tolerance()),
        Err(ConstructError::NoCurves)
    );
}

#[test]
fn one_curve_is_accepted() {
    let out = make_compatible(&[open_line()], tolerance()).unwrap();
    assert_eq!(out.len(), 1);
    assert_eq!(out[0].bound, 0.0);
    assert_eq!(out[0].knot_shift, 0.0);
}

#[test]
fn two_curves_are_accepted() {
    let out = make_compatible(&[open_line(), open_line()], tolerance()).unwrap();
    assert_eq!(out.len(), 2);
}

// ---- end weights, compared with == ------------------------------------

#[test]
fn equal_end_weights_pass_whatever_their_size() {
    for w in [0.5, 1.0, 2.0, 3.0, 1e-3, 1e6] {
        let out = make_compatible(&[line_with_end_weights(w, w)], tolerance()).unwrap();
        assert_eq!(out[0].curve.weights(), &[1.0, 1.0], "w = {w}");
    }
}

#[test]
fn end_weights_one_ulp_apart_are_refused_either_way_round() {
    for w in [0.5, 1.0, 2.0, 3.0] {
        let up = next_up(w);
        let down = next_down(w);
        assert_eq!(
            make_compatible(&[line_with_end_weights(w, up)], tolerance()),
            Err(ConstructError::UnequalEndWeights {
                index: 0,
                first: w,
                last: up
            }),
            "{w} then next_up"
        );
        assert_eq!(
            make_compatible(&[line_with_end_weights(w, down)], tolerance()),
            Err(ConstructError::UnequalEndWeights {
                index: 0,
                first: w,
                last: down
            }),
            "{w} then next_down"
        );
        // And with the first weight the neighbour: still unequal.
        assert_eq!(
            make_compatible(&[line_with_end_weights(up, w)], tolerance()),
            Err(ConstructError::UnequalEndWeights {
                index: 0,
                first: up,
                last: w
            }),
            "next_up then {w}"
        );
    }
}

#[test]
fn the_lowest_index_with_unequal_end_weights_is_reported() {
    let curves = [
        line_with_end_weights(1.0, 1.0),
        line_with_end_weights(1.0, 2.0),
        line_with_end_weights(3.0, 1.0),
    ];
    assert_eq!(
        make_compatible(&curves, tolerance()),
        Err(ConstructError::UnequalEndWeights {
            index: 1,
            first: 1.0,
            last: 2.0
        })
    );
}

// ---- closure: closed when the gap is strictly under the tolerance ------

#[test]
fn a_gap_just_under_the_linear_tolerance_is_closed() {
    let gap = next_down(tolerance().linear());
    // With a closed curve: fine.
    assert!(make_compatible(&[closed_loop(), loop_with_gap(gap)], tolerance()).is_ok());
    // With an open one: the open is index 0, the nearly-closed one is closed.
    assert_eq!(
        make_compatible(&[open_line(), loop_with_gap(gap)], tolerance()),
        Err(ConstructError::MixedClosure { open: 0, closed: 1 })
    );
}

#[test]
fn a_gap_exactly_at_the_linear_tolerance_is_open() {
    let gap = tolerance().linear();
    assert!(make_compatible(&[open_line(), loop_with_gap(gap)], tolerance()).is_ok());
    assert_eq!(
        make_compatible(&[closed_loop(), loop_with_gap(gap)], tolerance()),
        Err(ConstructError::MixedClosure { open: 1, closed: 0 })
    );
}

#[test]
fn a_gap_just_over_the_linear_tolerance_is_open() {
    let gap = next_up(tolerance().linear());
    assert!(make_compatible(&[open_line(), loop_with_gap(gap)], tolerance()).is_ok());
    assert_eq!(
        make_compatible(&[closed_loop(), loop_with_gap(gap)], tolerance()),
        Err(ConstructError::MixedClosure { open: 1, closed: 0 })
    );
}

#[test]
fn mixed_closure_names_the_lowest_open_and_the_lowest_closed() {
    let curves = [closed_loop(), open_line(), closed_loop(), open_line()];
    assert_eq!(
        make_compatible(&curves, tolerance()),
        Err(ConstructError::MixedClosure { open: 1, closed: 0 })
    );
    let curves = [open_line(), open_line(), closed_loop()];
    assert_eq!(
        make_compatible(&curves, tolerance()),
        Err(ConstructError::MixedClosure { open: 0, closed: 2 })
    );
}

#[test]
fn all_open_and_all_closed_are_accepted() {
    assert!(make_compatible(&[open_line(), open_line()], tolerance()).is_ok());
    assert!(make_compatible(&[closed_loop(), closed_loop()], tolerance()).is_ok());
}

#[test]
fn closure_follows_the_tolerance_given() {
    // A gap of 1e-4 mm: open at the default 1e-5, closed at 1e-3.
    let curve = loop_with_gap(1e-4);
    let loose = numeric::Tolerance::new(1e-3, 1e-11).unwrap();
    assert!(make_compatible(&[open_line(), curve.clone()], tolerance()).is_ok());
    assert_eq!(
        make_compatible(&[open_line(), curve], loose),
        Err(ConstructError::MixedClosure { open: 0, closed: 1 })
    );
}

// ---- scaling the weights to one: refuse if under f64::MIN_POSITIVE ------
//
// Setup note: if `NurbsCurve::new` itself refuses one of these weights the test
// fails in setup, not in the code under test.

fn quadratic_with_weights(first: f64, middle: f64, last: f64) -> NurbsCurve {
    spline_curve(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![p(0.0, 0.0, 0.0), p(1.0, 1.0, 0.0), p(2.0, 0.0, 0.0)],
        vec![first, middle, last],
    )
}

#[test]
fn a_scaled_weight_of_exactly_min_positive_is_kept() {
    // 2 * MIN_POSITIVE / 2 = MIN_POSITIVE, exact (a power of two). `<`: kept.
    let curve = quadratic_with_weights(2.0, 2.0 * f64::MIN_POSITIVE, 2.0);
    let out = make_compatible(&[curve], tolerance()).unwrap();
    assert_eq!(out[0].curve.weights(), &[1.0, f64::MIN_POSITIVE, 1.0]);
}

#[test]
fn a_scaled_weight_just_under_min_positive_is_refused() {
    // 2 * next_down(MIN_POSITIVE) is normal, and halving it gives back
    // next_down(MIN_POSITIVE), the largest subnormal, exactly. (Halving
    // next_down(2 * MIN_POSITIVE) would not do: it is a tie that rounds to
    // MIN_POSITIVE.)
    let middle = 2.0 * next_down(f64::MIN_POSITIVE);
    assert!(middle.is_normal());
    assert_eq!(middle / 2.0, next_down(f64::MIN_POSITIVE));
    assert_eq!(next_down(2.0 * f64::MIN_POSITIVE) / 2.0, f64::MIN_POSITIVE);
    let curve = quadratic_with_weights(2.0, middle, 2.0);
    assert_eq!(
        make_compatible(&[curve], tolerance()),
        Err(weights_too_far_apart())
    );
}

#[test]
fn a_scaled_weight_just_over_min_positive_is_kept() {
    let curve = quadratic_with_weights(2.0, next_up(2.0 * f64::MIN_POSITIVE), 2.0);
    let out = make_compatible(&[curve], tolerance()).unwrap();
    assert_eq!(out[0].curve.weights()[1], next_up(f64::MIN_POSITIVE));
}

#[test]
fn a_scaled_weight_that_overflows_is_refused() {
    // f64::MAX / 0.5 is infinite.
    let curve = quadratic_with_weights(0.5, f64::MAX, 0.5);
    assert_eq!(
        make_compatible(&[curve], tolerance()),
        Err(weights_too_far_apart())
    );
    // The largest that does not overflow is kept: (MAX / 2) / 0.5 = MAX.
    let curve = quadratic_with_weights(0.5, f64::MAX / 2.0, 0.5);
    let out = make_compatible(&[curve], tolerance()).unwrap();
    assert_eq!(out[0].curve.weights()[1], f64::MAX);
}

#[test]
fn the_scale_check_names_no_index_and_the_first_failing_curve_stops_the_run() {
    let ok = quadratic_with_weights(1.0, 1.0, 1.0);
    let bad = quadratic_with_weights(0.5, f64::MAX, 0.5);
    assert_eq!(
        make_compatible(&[ok, bad], tolerance()),
        Err(weights_too_far_apart())
    );
}

// ---- degree: the largest allowed is 25 ----------------------------------

#[test]
fn degrees_24_and_25_give_25_and_only_the_lower_is_raised_once() {
    let low = bezier(24);
    let high = bezier(25);
    for curves in [[low.clone(), high.clone()], [high.clone(), low.clone()]] {
        let at_low = if curves[0].degree() == 24 { 0 } else { 1 };
        let out = make_compatible(&curves, tolerance()).unwrap();
        for o in &out {
            assert_eq!(o.curve.degree(), 25);
        }
        // Raised once: a Bezier of degree 24 has 25 points, of degree 25, 26;
        // one elevation adds one point (26 -> 27 would be a second raise).
        assert_eq!(out[at_low].curve.control_points().len(), 26);
        assert_eq!(out[1 - at_low].curve.control_points().len(), 26);
        assert!(out[at_low].bound > 0.0);
        assert_eq!(out[1 - at_low].bound, 0.0);
    }
}

// ---- the order of the errors -------------------------------------------

#[test]
fn a_curve_failing_the_end_weights_and_the_closure_reports_the_weights() {
    // Curve 0 is open with unequal end weights, curve 1 is closed.
    let curves = [line_with_end_weights(1.0, 2.0), closed_loop()];
    assert_eq!(
        make_compatible(&curves, tolerance()),
        Err(ConstructError::UnequalEndWeights {
            index: 0,
            first: 1.0,
            last: 2.0
        })
    );
}

#[test]
fn a_later_curve_failing_the_end_weights_beats_an_earlier_closure_mismatch() {
    // Curves 0 (open) and 1 (closed) disagree, but curve 2's weights are
    // checked first.
    let curves = [open_line(), closed_loop(), line_with_end_weights(1.0, 3.0)];
    assert_eq!(
        make_compatible(&curves, tolerance()),
        Err(ConstructError::UnequalEndWeights {
            index: 2,
            first: 1.0,
            last: 3.0
        })
    );
}

#[test]
fn a_curve_failing_the_closure_and_the_scale_reports_the_closure() {
    // Curve 0 is open and would overflow when scaled; curve 1 is closed.
    let curves = [quadratic_with_weights(0.5, f64::MAX, 0.5), closed_loop()];
    assert_eq!(
        make_compatible(&curves, tolerance()),
        Err(ConstructError::MixedClosure { open: 0, closed: 1 })
    );
}

#[test]
fn two_curves_failing_the_end_weights_report_the_lower_index() {
    let curves = [
        line_with_end_weights(1.0, 1.0),
        line_with_end_weights(2.0, 1.0),
        line_with_end_weights(1.0, 5.0),
    ];
    assert_eq!(
        make_compatible(&curves, tolerance()),
        Err(ConstructError::UnequalEndWeights {
            index: 1,
            first: 2.0,
            last: 1.0
        })
    );
}

#[test]
fn an_empty_list_is_reported_before_anything_else() {
    // There is nothing else to fail, but the variant is the first step's.
    assert_eq!(
        make_compatible(&[], tolerance()),
        Err(ConstructError::NoCurves)
    );
}

// ---- Display ------------------------------------------------------------

#[test]
fn the_new_errors_say_what_is_wrong() {
    let errors = [
        ConstructError::NoCurves,
        ConstructError::UnequalEndWeights {
            index: 7,
            first: 1.0,
            last: 2.0,
        },
        ConstructError::MixedClosure { open: 3, closed: 5 },
        ConstructError::KnotAtEnd {
            index: 4,
            knot: 0.25,
        },
    ];
    let texts: Vec<String> = errors.iter().map(|e| e.to_string()).collect();
    for (i, a) in texts.iter().enumerate() {
        assert!(!a.is_empty());
        for b in &texts[i + 1..] {
            assert_ne!(a, b);
        }
    }
    assert!(texts[1].contains('7'), "{}", texts[1]);
    assert!(
        texts[2].contains('3') && texts[2].contains('5'),
        "{}",
        texts[2]
    );
    assert!(texts[3].contains('4'), "{}", texts[3]);
}
