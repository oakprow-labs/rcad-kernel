//! `point_at` and derivatives when the weights acting on one span differ by
//! more than an `f64` can hold as a ratio.
//!
//! The oracle works with logarithms: each Bernstein term is
//! `log2(basis) + log2(weight)`, the largest is subtracted, and only then are
//! they turned back into numbers. So it cannot underflow, and it shares no
//! code or method with de Boor's algorithm. Its error is about 2000 ulps of
//! 1, from logarithms as large as 2000.

use geometry::{Curve, Point2, Point3};
use rcad_nurbs::{KnotVector, NurbsCurve, NurbsCurve2};

const SUB: f64 = 5e-324;

fn curve(degree: usize, knots: &[f64], xs: &[f64], weights: &[f64]) -> NurbsCurve {
    let points = xs.iter().map(|&x| Point3::new(x, -x, 0.0)).collect();
    let knots = KnotVector::new(degree, knots.to_vec()).unwrap();
    NurbsCurve::new(knots, points, weights.to_vec()).unwrap()
}

fn bezier_knots(degree: usize) -> Vec<f64> {
    let mut t = vec![0.0; degree + 1];
    t.extend(vec![1.0; degree + 1]);
    t
}

/// The rational Bezier curve at `0 < u < 1`.
fn log_oracle(xs: &[f64], weights: &[f64], u: f64) -> f64 {
    let p = xs.len() - 1;
    let mut binom = 1.0_f64;
    let mut logs = Vec::new();
    for (i, w) in weights.iter().enumerate() {
        logs.push(
            binom.log2() + i as f64 * u.log2() + (p - i) as f64 * (1.0 - u).log2() + w.log2(),
        );
        binom = binom * (p - i) as f64 / (i + 1) as f64;
    }
    let top = logs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let (mut sum, mut x) = (0.0, 0.0);
    for (l, c) in logs.iter().zip(xs) {
        let term = (l - top).exp2();
        sum += term;
        x += term * c;
    }
    x / sum
}

/// At a knot of multiplicity 1, a quadratic depends on two control points
/// only, here the middle two with a basis value of 1/2 each. The last weight
/// has none, however large it is.
#[test]
fn a_huge_weight_with_no_influence_at_a_knot_changes_nothing() {
    let knots = [0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0];
    let xs = [0.0, 1.0, 2.0, 3.0];
    for (weights, want) in [
        ([1.0, 1e-200, 1e-300, 1e300], 1.0),
        ([1e-160, 1e-160, 3e-160, 1e155], 1.75),
        ([1.0, SUB, 3.0 * SUB, f64::MAX], 1.75),
        ([f64::MAX, f64::MAX, f64::MAX, SUB], 1.5),
    ] {
        let got = curve(2, &knots, &xs, &weights).point_at(0.5).unwrap().x;
        assert!((got - want).abs() < 1e-14, "{weights:?}: {got}, not {want}");
    }
}

#[test]
fn a_huge_weight_with_a_tiny_basis_value_is_weighed_correctly() {
    let c = curve(2, &bezier_knots(2), &[0.0, 1.0, 5.0], &[1e-200, 1.0, 1e300]);
    assert!(c.point_at(SUB).unwrap().x.abs() < 1e-100);
    // 2u(1 - u) * 1 + u^2 * 1e300 * 5, over a total of 1e-200: 7e-100.
    let x = c.point_at(1e-300).unwrap().x;
    assert!((x / 7e-100 - 1.0).abs() < 1e-12, "{x}");
}

/// Both curve types, degrees 1 to 6, weights anywhere from the smallest
/// subnormal to near `f64::MAX`, and parameters from the middle of the domain
/// down to the smallest subnormal and up to the last number below 1.
#[test]
fn random_weights_over_the_whole_range_match_the_oracle() {
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut unit = move || {
        // xorshift64*; the top 53 bits as a number in [0, 1).
        state ^= state >> 12;
        state ^= state << 25;
        state ^= state >> 27;
        (state.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 11) as f64 / 9_007_199_254_740_992.0
    };
    for case in 0..60_000 {
        let degree = 1 + case % 6;
        let xs: Vec<f64> = (0..=degree).map(|_| 2.0 * unit() - 1.0).collect();
        let weights: Vec<f64> = (0..=degree)
            .map(|_| (2097.0 * unit() - 1074.0).exp2().clamp(SUB, f64::MAX))
            .collect();
        let u = match case % 3 {
            0 => unit(),
            1 => (-1074.0 * unit()).exp2(),
            _ => 1.0 - (-53.0 * unit()).exp2(),
        };
        if !(u > 0.0 && u < 1.0) {
            continue;
        }
        let want = log_oracle(&xs, &weights, u);
        let c = curve(degree, &bezier_knots(degree), &xs, &weights);
        let got = c.point_at(u).unwrap();
        assert!(
            (got.x - want).abs() < 1e-11,
            "{} not {want} at {u:e}: {xs:?} {weights:?}",
            got.x
        );
        assert_eq!(got.y, -got.x);
        let flat = NurbsCurve2::new(
            KnotVector::new(degree, bezier_knots(degree)).unwrap(),
            xs.iter().map(|&x| Point2::new(x, -x)).collect(),
            weights,
        )
        .unwrap();
        assert_eq!(flat.point_at(u).unwrap().u.to_bits(), got.x.to_bits());
    }
}

/// At `u = 1` a quadratic's first derivative is `2 (w1 / w2) (P2 - P1)`,
/// whatever `w0` is, and the weight sum there is `w2`. 2^-969 of the largest
/// weight, and ratios no `f64` can hold, are nothing special.
#[test]
fn derivatives_are_right_when_the_weights_at_u_are_negligible() {
    let xs = [0.0, 1.0, 3.0];
    let limit = (-969.0_f64).exp2();
    for w in [
        [1e190, 1.5e-100, 1e-100],
        [1.0, 1.5 * limit, limit],
        [1.0, 1.5 * limit.next_up(), limit.next_up()],
        [1.0, 1.5 * limit, limit.next_down()],
        // Ratios of 1e-315, 1e-322 and one that is 0 in an `f64`.
        [1e215, 1.5e-100, 1e-100],
        [1e222, 1.5e-100, 1e-100],
        [1e300, 1.5e-100, 1e-100],
    ] {
        let c = curve(2, &bezier_knots(2), &xs, &w);
        let x = c.derivatives(1.0, 1).unwrap().get(1).unwrap().x;
        assert!((x - 6.0).abs() < 1e-12, "{w:?}: {x}");
        assert_eq!(c.point_at(1.0).unwrap().x, 3.0);
    }
}
