//! Derivatives when the weights, or the knots, are so far apart that the sums
//! they come from leave the range of an `f64`, though the answers don't.
//!
//! Expected values are exact: the curve's polynomials were expanded about `u`
//! in rational arithmetic, from the same `f64` inputs, and divided as power
//! series. That shares no method with the recurrence under test.

use geometry::{Curve, GeometryError, Point3, Side};
use rcad_nurbs::{KnotVector, NurbsCurve};

const SUB: f64 = 5e-324;

/// A curve with `x` as given, `y = -x` and `z = 0`.
fn curve(degree: usize, knots: &[f64], xs: &[f64], weights: &[f64]) -> NurbsCurve {
    let knots = KnotVector::new(degree, knots.to_vec()).unwrap();
    let points = xs.iter().map(|&x| Point3::new(x, -x, 0.0)).collect();
    NurbsCurve::new(knots, points, weights.to_vec()).unwrap()
}

fn bezier(degree: usize, end: f64) -> Vec<f64> {
    let mut t = vec![0.0; degree + 1];
    t.extend(vec![end; degree + 1]);
    t
}

/// Checks orders 1 up against `want`, to a relative error of `limit`.
fn check(c: &NurbsCurve, u: f64, side: Side, want: &[f64], limit: f64) {
    let got = c.derivatives_from(u, want.len(), side).unwrap();
    for (k, want) in want.iter().enumerate() {
        let v = got.get(k + 1).unwrap();
        assert!(
            (v.x / want - 1.0).abs() < limit,
            "order {}: {:e}, not {want:e}",
            k + 1,
            v.x
        );
        assert_eq!((v.y, v.z), (-v.x, 0.0));
    }
}

// Each order divides by the span's length, 1e6, so the small weights' part
// falls out of range by order 7 though the weight sum is 1.
#[test]
fn high_orders_over_a_long_span_keep_the_small_weights_part() {
    let xs = [
        -352.334, 301.869, 71.764, -884.002, -925.009, -860.289, -150.962, -752.396, 254.866,
    ];
    let mut weights = [3e-292; 9];
    weights[0] = 1.0;
    let c = curve(8, &bezier(8, 1e6), &xs, &weights);
    let want = [
        0.008058095999999999,
        9.0086976e-08,
        9.80937552e-13,
        8.189705999999999e-18,
        4.952017056e-23,
        2.2601845727999997e-28,
        7.6006252223999996e-34,
        -8.160768e+250,
    ];
    check(&c, 1e6, Side::Before, &want, 1e-11);
}

#[test]
fn a_very_short_span_does_not_overflow_on_the_way() {
    let weights = [2.36e167, 4.0e-264, 2.6e-161, 2.5e-247];
    let c = curve(
        3,
        &bezier(3, 1.2591116069967207e-198),
        &[0.0, 1.0, 3.0, -2.0],
        &weights,
    );
    let want = [
        4.0383598518642735e-233,
        1.2508504674845464e69,
        5.960633484118796e267,
    ];
    check(&c, 0.0, Side::After, &want, 1e-11);
}

#[test]
fn uneven_weights_across_an_interior_knot() {
    let knots = [0.0, 0.0, 0.0, 0.0, 5e5, 1e6, 1e6, 1e6, 1e6];
    let xs = [0.0, 1.0, 3.0, -2.0, 5.0];
    let c = curve(3, &knots, &xs, &[1.0, 2e-280, 3e-290, 1e-300, 4e-310]);
    let want = [
        9.999999980166667e-15,
        6.666666642333333e-20,
        6.666666631222223e-25,
        8.888888826814815e-30,
        1.4814814686666667e-34,
        2.962962932395062e-39,
    ];
    check(&c, 7e5, Side::After, &want, 1e-11);
}

// At `u = 1` a quadratic's first derivative is `2 (w1 / w2) (P2 - P1)`,
// whatever `w0` is, here 4 (w1 / w2). Weights on both sides of every limit.
#[test]
fn a_huge_weight_with_no_influence_does_not_matter() {
    for (w0, w, ratio) in [
        (1.0, 1e-30, 1.5),
        (1.0, (-99.0_f64).exp2(), 1.0),
        (1.0, (-100.0_f64).exp2(), 1.0),
        (1.0, (-100.0_f64).exp2().next_down(), 1.0),
        (1.0, (-969.0_f64).exp2(), 1.5),
        (1.0, (-969.0_f64).exp2().next_down(), 1.0),
        (1e300, 1e-100, 1.5),
        (f64::MAX, SUB, 1.0),
        (f64::MAX, SUB, 3.0),
    ] {
        let c = curve(2, &bezier(2, 1.0), &[0.0, 1.0, 3.0], &[w0, ratio * w, w]);
        check(&c, 1.0, Side::Before, &[4.0 * (ratio * w / w)], 1e-13);
    }
}

// The second derivative there holds `w0 / w2`, 1e400, which no `f64` can.
#[test]
fn a_derivative_past_the_range_is_still_an_overflow() {
    let w = [1e300, 1.5e-100, 1e-100];
    let c = curve(2, &bezier(2, 1.0), &[0.0, 1.0, 3.0], &w);
    assert!(c.derivatives(1.0, 1).is_ok());
    assert_eq!(c.derivatives(1.0, 2), Err(GeometryError::Overflow));
}

// The first derivative at the start of one quadratic piece over `[0, end]` is
// `2 (P1 - P0) / end` for equal first weights. A last weight of 1e-200 doesn't
// act on it, and sends the work to wide numbers.
#[test]
fn a_derivative_at_the_top_of_the_range_is_right_and_past_it_an_overflow() {
    let below_one = 1.0_f64.next_down();
    for last_weight in [1.0, 1e-200] {
        let slope = |x: f64, end: f64| {
            let c = curve(
                2,
                &bezier(2, end),
                &[0.0, x / 2.0, 0.0],
                &[1.0, 1.0, last_weight],
            );
            c.derivatives(0.0, 1).map(|d| d.get(1).unwrap().x)
        };
        let max = f64::MAX;
        assert_eq!(slope(max.next_down(), 1.0), Ok(max.next_down()));
        assert_eq!(slope(max, 1.0), Ok(max));
        assert_eq!(slope(max, below_one), Err(GeometryError::Overflow));
    }
}
