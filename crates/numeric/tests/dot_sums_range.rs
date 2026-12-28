//! `compare_dot_sums` at the ends of the `f64` range and at its edges: the order of
//! `sum a.b` against `sum a.c` must be that of the exact sums, whatever overflows, underflows or
//! is absorbed in rounding on the way.
//!
//! The expected order of every case below was computed in exact rationals (Python `fractions`:
//! every `f64` is an exact `Fraction`, and the sums are formed without rounding). The exhaustive tests over a list
//! of extreme values use a case whose exact answer is known without any arithmetic: one term
//! `x * y` against `x * z`.
//!
//! Where a rule has an edge, it is stated: `Less`, `Equal` and `Greater` are those of the exact
//! sums (`<`, `==`, `>`); `None` is for a value that is not finite or for lengths that differ.

use rcad_numeric::compare_dot_sums;
use std::cmp::Ordering::{self, Equal, Greater, Less};

const M: f64 = f64::MAX;
const MP: f64 = f64::MIN_POSITIVE;
const TINY: f64 = 5e-324; // 2^-1074, the least subnormal
const Z: [f64; 3] = [0.0, 0.0, 0.0];

fn next_down(x: f64) -> f64 {
    assert!(x > 0.0);
    f64::from_bits(x.to_bits() - 1)
}

fn next_up(x: f64) -> f64 {
    assert!(x > 0.0);
    f64::from_bits(x.to_bits() + 1)
}

fn pow2(e: i32) -> f64 {
    assert!((-1022..=1023).contains(&e));
    f64::from_bits(((e + 1023) as u64) << 52)
}

fn cmp(a: &[[f64; 3]], b: &[[f64; 3]], c: &[[f64; 3]]) -> Option<Ordering> {
    compare_dot_sums(a, b, c)
}

/// `[x, 0, 0]`.
fn x(v: f64) -> [f64; 3] {
    [v, 0.0, 0.0]
}

// ---------------------------------------------------------------- the top of the range

#[test]
fn products_that_overflow_f64_are_compared_exactly() {
    // M * M overflows, on both sides: equal operands are equal ...
    assert_eq!(cmp(&[x(M)], &[x(M)], &[x(M)]), Some(Equal));
    // ... and one ulp apart is told apart: M * M against M * next_down(M).
    assert_eq!(cmp(&[x(M)], &[x(M)], &[x(next_down(M))]), Some(Greater));
    assert_eq!(cmp(&[x(M)], &[x(next_down(M))], &[x(M)]), Some(Less));
}

#[test]
fn sums_whose_terms_overflow_but_whose_total_does_not_are_exact() {
    // M*M - M*M = 0, against 0: Equal.
    assert_eq!(cmp(&[x(M), x(M)], &[x(M), x(-M)], &[Z, Z]), Some(Equal));
    // M*M - M*next_down(M) = M * 2^971 > 0: Greater; swapped, Less.
    assert_eq!(
        cmp(&[x(M), x(M)], &[x(M), x(-next_down(M))], &[Z, Z]),
        Some(Greater)
    );
    assert_eq!(
        cmp(&[x(M), x(M)], &[Z, Z], &[x(M), x(-next_down(M))]),
        Some(Less)
    );
    // Three terms, M*M + M*M - M*M = M*M, against M*M: Equal (the f64 sum is infinity).
    assert_eq!(
        cmp(&[x(M), x(M), x(M)], &[x(M), x(M), x(-M)], &[x(M), Z, Z]),
        Some(Equal)
    );
}

#[test]
fn every_component_at_the_top_of_the_range_counts() {
    // (M, M, M).(M, M, M) against (M, M, M).(M, M, next_down(M)): only the last product differs.
    let m3 = [M, M, M];
    assert_eq!(cmp(&[m3], &[m3], &[[M, M, next_down(M)]]), Some(Greater));
    // M*M - M*M + 0 = 0 across components.
    assert_eq!(cmp(&[[M, -M, 0.0]], &[[M, M, 0.0]], &[Z]), Some(Equal));
}

// ---------------------------------------------------------------- the bottom of the range

#[test]
fn products_that_underflow_f64_are_not_zero() {
    // MIN_POSITIVE^2 = 2^-2044 is 0 in f64 and greater than 0 exactly.
    assert_eq!(cmp(&[x(MP)], &[x(MP)], &[Z]), Some(Greater));
    assert_eq!(cmp(&[x(MP)], &[x(-MP)], &[Z]), Some(Less));
    // TINY^2 = 2^-2148 likewise.
    assert_eq!(cmp(&[x(TINY)], &[x(TINY)], &[Z]), Some(Greater));
    assert_eq!(cmp(&[x(TINY)], &[x(-TINY)], &[Z]), Some(Less));
    // And they are ordered: TINY*TINY < TINY*(2 TINY).
    assert_eq!(cmp(&[x(TINY)], &[x(TINY)], &[x(2.0 * TINY)]), Some(Less));
    assert_eq!(cmp(&[x(TINY)], &[x(TINY)], &[x(TINY)]), Some(Equal));
}

#[test]
fn many_underflowing_products_add_up() {
    // 4 TINY^2 against 3 TINY^2 + 2 TINY^2: Less (4 < 5), where every f64 product is 0.
    let a = [x(TINY); 4];
    let b = [x(TINY); 4];
    let c = [x(TINY), x(TINY), x(TINY), x(2.0 * TINY)];
    assert_eq!(cmp(&a, &b, &c), Some(Less));
    assert_eq!(cmp(&a, &c, &b), Some(Greater));
}

#[test]
fn the_largest_against_the_smallest_in_one_product() {
    // M * MIN_POSITIVE is an ordinary number; it is ordered against M * next_up(MIN_POSITIVE).
    assert_eq!(cmp(&[x(M)], &[x(MP)], &[x(MP)]), Some(Equal));
    assert_eq!(cmp(&[x(M)], &[x(MP)], &[x(next_up(MP))]), Some(Less));
    // M * TINY against M * 2 TINY.
    assert_eq!(cmp(&[x(M)], &[x(TINY)], &[x(2.0 * TINY)]), Some(Less));
    assert_eq!(cmp(&[x(M)], &[x(2.0 * TINY)], &[x(TINY)]), Some(Greater));
}

// ---------------------------------------------------------------- zero

#[test]
fn negative_zero_is_zero() {
    let neg = [-0.0, -0.0, -0.0];
    let pos = [0.0, 0.0, 0.0];
    assert_eq!(cmp(&[neg], &[neg], &[pos]), Some(Equal));
    assert_eq!(cmp(&[pos], &[neg], &[pos]), Some(Equal));
    // A nonzero a times -0.0 and 0.0.
    assert_eq!(cmp(&[[1.0, 2.0, 3.0]], &[neg], &[pos]), Some(Equal));
    assert_eq!(cmp(&[[M, -M, 1.0]], &[pos], &[neg]), Some(Equal));
    // -0.0 against TINY: the sign of zero does not matter, TINY does.
    assert_eq!(cmp(&[x(1.0)], &[x(-0.0)], &[x(TINY)]), Some(Less));
    assert_eq!(cmp(&[x(1.0)], &[x(TINY)], &[x(-0.0)]), Some(Greater));
}

// ---------------------------------------------------------------- one ulp of the exact result

#[test]
fn sums_that_differ_by_one_ulp_of_the_result_are_told_apart() {
    // a.b = 2^53 + 1 - 2^53 = 1 and a.c = 2^53 + next_up(1.0) - 2^53 = 1 + 2^-52. In f64
    // neither 2^53 + 1 nor 2^53 + (1 + 2^-52) is representable, so the f64 sums cannot tell
    // these two apart, or from 0.
    let a = [x(1.0), x(1.0), x(1.0)];
    let p = pow2(53);
    let b = [x(p), x(1.0), x(-p)];
    let c = [x(p), x(next_up(1.0)), x(-p)];
    assert_eq!(cmp(&a, &b, &c), Some(Less));
    assert_eq!(cmp(&a, &c, &b), Some(Greater));
    assert_eq!(cmp(&a, &b, &b), Some(Equal));
}

#[test]
fn one_ulp_of_a_single_product_decides_at_every_magnitude() {
    for e in [-1022, -500, -52, 0, 52, 500, 970] {
        let a = pow2(e);
        for y in [1.0, 1.5, pow2(-20), pow2(20)] {
            assert_eq!(
                cmp(&[x(a)], &[x(y)], &[x(next_up(y))]),
                Some(Less),
                "{a:e} * {y:e}"
            );
            assert_eq!(cmp(&[x(a)], &[x(next_up(y))], &[x(y)]), Some(Greater));
        }
    }
}

#[test]
fn a_difference_far_below_half_an_ulp_of_the_result_is_still_a_difference() {
    // 2^1000 + 2^500 against 2^1000: the f64 sums are equal, the exact ones are not.
    let a = [x(pow2(500)), x(pow2(500))];
    let b = [x(pow2(500)), x(1.0)];
    let c = [x(pow2(500)), Z];
    assert_eq!(cmp(&a, &b, &c), Some(Greater));
    assert_eq!(cmp(&a, &c, &b), Some(Less));
}

#[test]
fn the_order_in_which_terms_are_added_does_not_matter() {
    // With a constant, the sum is that of the rows of b: a reordering of rows, or of the
    // components of one row, is Equal, though added in f64 order the sums are 0 and 1.
    let a = [[1.0, 1.0, 1.0]; 3];
    let b = [x(M), x(1.0), x(-M)];
    let c = [x(M), x(-M), x(1.0)];
    assert_eq!(cmp(&a, &b, &c), Some(Equal));
    let one_row = [[1.0, 1.0, 1.0]];
    assert_eq!(cmp(&one_row, &[[M, 1.0, -M]], &[[M, -M, 1.0]]), Some(Equal));
    assert_eq!(cmp(&one_row, &[[1.0, M, -M]], &[[-M, M, 1.0]]), Some(Equal));
}

// ---------------------------------------------------------------- empty, lengths, non-finite

#[test]
fn empty_slices_are_equal() {
    assert_eq!(cmp(&[], &[], &[]), Some(Equal));
}

#[test]
fn lengths_that_differ_by_one_are_refused_at_every_n() {
    for n in [0usize, 1, 4] {
        let v = |len: usize| vec![[1.0, 2.0, 3.0]; len];
        let (s, l) = (v(n), v(n + 1));
        assert_eq!(cmp(&s, &s, &l), None, "n, n, n + 1 at n = {n}");
        assert_eq!(cmp(&s, &l, &s), None, "n, n + 1, n at n = {n}");
        assert_eq!(cmp(&l, &s, &s), None, "n + 1, n, n at n = {n}");
        assert_eq!(cmp(&s, &l, &l), None, "n, n + 1, n + 1 at n = {n}");
        assert_eq!(cmp(&l, &s, &l), None, "n + 1, n, n + 1 at n = {n}");
        assert_eq!(cmp(&l, &l, &s), None, "n + 1, n + 1, n at n = {n}");
        // The same length three times is fine.
        assert!(cmp(&s, &s, &s).is_some(), "n = {n}");
    }
    assert_eq!(cmp(&[], &[Z], &[Z, Z]), None);
}

#[test]
fn a_value_that_is_not_finite_refuses_the_comparison_wherever_it_is() {
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for n in [1usize, 4] {
            for slot in 0..3 {
                for component in 0..3 {
                    let mut with_bad = vec![[1.0, 2.0, 3.0]; n];
                    with_bad[n - 1][component] = bad;
                    let fine = vec![[1.0, 2.0, 3.0]; n];
                    let what = format!("{bad} at slot {slot}, component {component}, n = {n}");
                    let (a, b, c) = match slot {
                        0 => (&with_bad, &fine, &fine),
                        1 => (&fine, &with_bad, &fine),
                        _ => (&fine, &fine, &with_bad),
                    };
                    assert_eq!(cmp(a, b, c), None, "{what}");
                }
            }
        }
    }
}

#[test]
fn a_non_finite_value_and_a_length_mismatch_are_refused_together() {
    assert_eq!(cmp(&[[f64::NAN, 0.0, 0.0]], &[Z, Z], &[Z]), None);
    // Finite but at the very top: not refused.
    assert!(cmp(&[[M, M, M]], &[[M, M, M]], &[[-M, -M, -M]]).is_some());
}

// ---------------------------------------------------------------- exhaustive over extreme values

/// Values at the ends of the range, their neighbours, zero of both signs, and ones whose sums
/// round: every one is a finite `f64`.
fn extremes() -> Vec<f64> {
    let mut v = vec![
        M,
        next_down(M),
        MP,
        next_down(MP),
        next_up(MP),
        TINY,
        2.0 * TINY,
        1.0,
        next_up(1.0),
        next_down(1.0),
        pow2(53),
        pow2(-52),
        pow2(500),
        pow2(-500),
    ];
    let negatives: Vec<f64> = v.iter().map(|&u| -u).collect();
    v.extend(negatives);
    v.extend([0.0, -0.0]);
    v
}

/// The exact order of `x * y` against `x * z`, with no arithmetic: zero if `x` is zero, that of
/// `y` against `z` if `x > 0`, the opposite if `x < 0`.
fn expected_one_term(x: f64, y: f64, z: f64) -> Ordering {
    let order = y.partial_cmp(&z).unwrap();
    if x == 0.0 {
        Equal
    } else if x > 0.0 {
        order
    } else {
        order.reverse()
    }
}

#[test]
fn one_product_against_one_product_over_every_triple_of_extreme_values() {
    let values = extremes();
    for &a in &values {
        for &b in &values {
            for &c in &values {
                let want = Some(expected_one_term(a, b, c));
                // In each of the three components, the other two being 0.
                for k in 0..3 {
                    let place = |v: f64| {
                        let mut row = Z;
                        row[k] = v;
                        row
                    };
                    assert_eq!(
                        cmp(&[place(a)], &[place(b)], &[place(c)]),
                        want,
                        "{a:e} * {b:e} against {a:e} * {c:e}, component {k}"
                    );
                }
            }
        }
    }
}

#[test]
fn the_order_is_antisymmetric_and_transitive_at_the_extremes() {
    // Two-term vectors over a handful of values that overflow, underflow and absorb.
    let basis = [M, -M, 1.0, TINY, pow2(53), -0.0];
    let mut rows: Vec<Vec<[f64; 3]>> = Vec::new();
    for &p in &basis {
        for &q in &basis {
            rows.push(vec![x(p), x(q)]);
        }
    }
    for a in rows.iter().step_by(5) {
        for b in &rows {
            for c in &rows {
                let bc = cmp(a, b, c).unwrap();
                let cb = cmp(a, c, b).unwrap();
                assert_eq!(bc, cb.reverse(), "antisymmetry");
                if b == c {
                    assert_eq!(bc, Equal);
                }
            }
        }
        // Transitivity: b <= c and c <= d give b <= d.
        for b in rows.iter().step_by(3) {
            for c in rows.iter().step_by(2) {
                for d in rows.iter().step_by(3) {
                    let (bc, cd, bd) = (
                        cmp(a, b, c).unwrap(),
                        cmp(a, c, d).unwrap(),
                        cmp(a, b, d).unwrap(),
                    );
                    if bc != Greater && cd != Greater {
                        assert_ne!(bd, Greater, "b <= c <= d");
                    }
                    if bc == Less && cd != Greater {
                        assert_eq!(bd, Less, "b < c <= d");
                    }
                }
            }
        }
    }
}
