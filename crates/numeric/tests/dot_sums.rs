//! `compare_dot_sums`: the order of `sum a.b` against `sum a.c`, exactly.
//!
//! The oracles are exact. Small-integer cases are checked in the test against `i128` brute force
//! on a seeded LCG; the extreme cases are worked out with Python `fractions` in
//! `oracle/dot_sums.py` (every `f64` is an exact `Fraction`), and the order each one prints is
//! written next to the case.

use rcad_numeric::compare_dot_sums;
use std::cmp::Ordering::{self, Equal, Greater, Less};

const Z: [f64; 3] = [0.0, 0.0, 0.0];
const TINY: f64 = 5e-324; // 2^-1074, the least subnormal (f64::from_bits(1))

fn next_down(x: f64) -> f64 {
    f64::from_bits(x.to_bits() - 1)
}

fn pow2(e: i32) -> f64 {
    assert!((-1022..=1023).contains(&e));
    f64::from_bits(((e + 1023) as u64) << 52)
}

fn cmp(a: &[[f64; 3]], b: &[[f64; 3]], c: &[[f64; 3]]) -> Option<Ordering> {
    compare_dot_sums(a, b, c)
}

/// A seeded linear congruential generator (Knuth's MMIX constants; no crates). The high bits
/// are used, as the low bits of an LCG are weak.
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 >> 11
    }
    fn int(&mut self, bound: i64) -> i64 {
        (self.next() % (2 * bound as u64 + 1)) as i64 - bound
    }
    fn vecs(&mut self, n: usize, bound: i64) -> Vec<[i64; 3]> {
        (0..n)
            .map(|_| [self.int(bound), self.int(bound), self.int(bound)])
            .collect()
    }
}

fn to_f64(v: &[[i64; 3]]) -> Vec<[f64; 3]> {
    v.iter()
        .map(|&[x, y, z]| [x as f64, y as f64, z as f64])
        .collect()
}

fn brute(a: &[[i64; 3]], b: &[[i64; 3]]) -> i128 {
    a.iter()
        .zip(b)
        .map(|(p, q)| (0..3).map(|i| p[i] as i128 * q[i] as i128).sum::<i128>())
        .sum()
}

// ---------------------------------------------------------------- small integers

#[test]
fn small_integers_agree_with_i128_brute_force() {
    let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
    for round in 0..2000 {
        let n = 1 + round % 7;
        let (a, b, c) = (rng.vecs(n, 50), rng.vecs(n, 50), rng.vecs(n, 50));
        let want = brute(&a, &b).cmp(&brute(&a, &c));
        assert_eq!(
            cmp(&to_f64(&a), &to_f64(&b), &to_f64(&c)),
            Some(want),
            "round {round}"
        );
    }
}

#[test]
fn small_integers_with_many_ties_agree_with_brute_force() {
    // Entries in {-1, 0, 1}: ties are frequent, so `Equal` is exercised as much as `Less`.
    let mut rng = Rng(0xD1B5_4A32_D192_ED03);
    let mut equal = 0;
    for round in 0..2000 {
        let n = 1 + round % 4;
        let (a, b, c) = (rng.vecs(n, 1), rng.vecs(n, 1), rng.vecs(n, 1));
        let want = brute(&a, &b).cmp(&brute(&a, &c));
        equal += (want == Equal) as usize;
        assert_eq!(
            cmp(&to_f64(&a), &to_f64(&b), &to_f64(&c)),
            Some(want),
            "round {round}"
        );
    }
    assert!(
        equal > 100,
        "the generator should produce ties, got {equal}"
    );
}

#[test]
fn exactly_one_apart_is_ordered() {
    // sum a.b = 1, sum a.c = 0: the smallest difference an integer sum has.
    let a = [[1.0, 0.0, 0.0]];
    assert_eq!(cmp(&a, &[[1.0, 0.0, 0.0]], &[Z]), Some(Greater));
    assert_eq!(cmp(&a, &[Z], &[[1.0, 0.0, 0.0]]), Some(Less));
    assert_eq!(cmp(&a, &[[1.0, 0.0, 0.0]], &[[1.0, 0.0, 0.0]]), Some(Equal));
}

#[test]
fn empty_slices_are_equal() {
    assert_eq!(cmp(&[], &[], &[]), Some(Equal));
}

#[test]
fn negative_zero_is_zero() {
    let a = [[1.0, 1.0, 1.0]];
    assert_eq!(cmp(&a, &[[-0.0, -0.0, -0.0]], &[Z]), Some(Equal));
}

// ---------------------------------------------------------------- properties

#[test]
fn swapping_b_and_c_reverses_the_order() {
    let mut rng = Rng(42);
    for _ in 0..500 {
        let n = 1 + (rng.next() % 5) as usize;
        let (a, b, c) = (
            to_f64(&rng.vecs(n, 20)),
            to_f64(&rng.vecs(n, 20)),
            to_f64(&rng.vecs(n, 20)),
        );
        let forward = cmp(&a, &b, &c).unwrap();
        assert_eq!(cmp(&a, &c, &b), Some(forward.reverse()));
        assert_eq!(cmp(&a, &b, &b), Some(Equal));
    }
}

#[test]
fn transitive_over_three_candidates() {
    let mut rng = Rng(7);
    for _ in 0..500 {
        let n = 1 + (rng.next() % 4) as usize;
        let a = to_f64(&rng.vecs(n, 9));
        let (b, c, d) = (
            to_f64(&rng.vecs(n, 9)),
            to_f64(&rng.vecs(n, 9)),
            to_f64(&rng.vecs(n, 9)),
        );
        let (bc, cd, bd) = (
            cmp(&a, &b, &c).unwrap(),
            cmp(&a, &c, &d).unwrap(),
            cmp(&a, &b, &d).unwrap(),
        );
        if bc != Greater && cd != Greater {
            assert_ne!(bd, Greater, "b <= c <= d must give b <= d");
        }
        if bc == Less && cd == Less {
            assert_eq!(bd, Less);
        }
    }
}

#[test]
fn permuting_where_a_is_equal_gives_equal() {
    // a[0] == a[2]: swapping b[0] and b[2] does not change sum a.b.
    let a = [[3.0, -1.0, 2.0], [5.0, 5.0, 5.0], [3.0, -1.0, 2.0]];
    let b = [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0]];
    let c = [b[2], b[1], b[0]];
    assert_eq!(cmp(&a, &b, &c), Some(Equal));
}

#[test]
fn permuting_c_against_b_when_a_is_constant_gives_equal_for_every_permutation() {
    // a constant: sum a.b_j = a . (sum b_j) whatever the order of the b_j.
    let a = [[2.0, -3.0, 5.0]; 4];
    let b = [
        [1.0, 2.0, 3.0],
        [-4.0, 5.0, 6.0],
        [7.0, -8.0, 9.0],
        [0.5, 0.25, -0.125],
    ];
    let mut rng = Rng(2024);
    for _ in 0..50 {
        let mut order = [0usize, 1, 2, 3];
        for i in (1..4).rev() {
            order.swap(i, (rng.next() % (i as u64 + 1)) as usize);
        }
        let c: Vec<[f64; 3]> = order.iter().map(|&i| b[i]).collect();
        assert_eq!(cmp(&a, &b, &c), Some(Equal), "order {order:?}");
    }
}

#[test]
fn permuting_where_a_differs_is_not_equal_here() {
    // The same swap with a[0] != a[2]: 3*7 + ... vs the swapped sum. Worked by hand:
    // a = (1,0,0), (2,0,0), (3,0,0); b = (1,0,0), (1,0,0), (4,0,0): sum a.b = 1 + 2 + 12 = 15.
    // c = b with b[0] and b[2] swapped: (4,..), (1,..), (1,..): 4 + 2 + 3 = 9.
    let a = [[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [3.0, 0.0, 0.0]];
    let b = [[1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [4.0, 0.0, 0.0]];
    let c = [b[2], b[1], b[0]];
    assert_eq!(cmp(&a, &b, &c), Some(Greater));
}

// ---------------------------------------------------------------- not exact in f64

#[test]
fn absorbed_term_is_not_lost() {
    // oracle/dot_sums.py: absorbed_term -> Greater (sum a.b = 1, sum a.c = 0).
    // In f64, 2^53 + 1 rounds to 2^53 and the sum is 0.
    let big = 2f64.powi(53);
    let a = [[1.0, 0.0, 0.0]; 3];
    let b = [[big, 0.0, 0.0], [1.0, 0.0, 0.0], [-big, 0.0, 0.0]];
    assert_eq!(cmp(&a, &b, &[Z; 3]), Some(Greater));
    // absorbed_term_negative -> Less (sum a.b = -1).
    let b = [[big, 0.0, 0.0], [-1.0, 0.0, 0.0], [-big, 0.0, 0.0]];
    assert_eq!(cmp(&a, &b, &[Z; 3]), Some(Less));
}

#[test]
fn products_that_overflow_still_cancel() {
    // oracle/dot_sums.py: overflow_cancels_to_equal -> Equal (M*M - M*M = 0 exactly).
    // In f64 each product is inf and inf - inf is NaN.
    let m = f64::MAX;
    let a = [[m, 0.0, 0.0], [m, 0.0, 0.0]];
    let b = [[m, 0.0, 0.0], [-m, 0.0, 0.0]];
    assert_eq!(cmp(&a, &b, &[Z, Z]), Some(Equal));
}

#[test]
fn products_that_overflow_leave_the_true_remainder() {
    // oracle/dot_sums.py: overflow_leaves_a_remainder -> Greater: M*M - M*next_down(M) = M * 2^971 > 0.
    let m = f64::MAX;
    let a = [[m, 0.0, 0.0], [m, 0.0, 0.0]];
    let b = [[m, 0.0, 0.0], [-next_down(m), 0.0, 0.0]];
    assert_eq!(cmp(&a, &b, &[Z, Z]), Some(Greater));
    assert_eq!(cmp(&a, &[Z, Z], &b), Some(Less));
}

#[test]
fn products_that_underflow_are_not_zero() {
    // oracle/dot_sums.py: underflow_is_not_zero -> Greater (2^-2148 > 0, though f64 gives 0);
    // underflow_negative -> Less.
    let a = [[TINY, 0.0, 0.0]];
    assert_eq!(cmp(&a, &[[TINY, 0.0, 0.0]], &[Z]), Some(Greater));
    assert_eq!(cmp(&a, &[[-TINY, 0.0, 0.0]], &[Z]), Some(Less));
    assert_eq!(
        cmp(&a, &[[TINY, 0.0, 0.0]], &[[TINY, 0.0, 0.0]]),
        Some(Equal)
    );
}

#[test]
fn a_least_subnormal_difference_between_large_sums_is_seen() {
    // A huge pair cancels; what is left is 1 * 2^-1074 against 0. sum a.b = M*M - M*M + 1*TINY,
    // sum a.c = M*M - M*M + 0.
    let m = f64::MAX;
    let a = [[m, 0.0, 0.0], [m, 0.0, 0.0], [1.0, 0.0, 0.0]];
    let b = [[m, 0.0, 0.0], [-m, 0.0, 0.0], [TINY, 0.0, 0.0]];
    let c = [[m, 0.0, 0.0], [-m, 0.0, 0.0], [0.0, 0.0, 0.0]];
    assert_eq!(cmp(&a, &b, &c), Some(Greater));
}

// ---------------------------------------------------------------- dynamic range

#[test]
fn scaling_by_a_power_of_two_keeps_the_order() {
    // Scaling all three by 2^s multiplies both sums by 2^(2s): the order is the same.
    let mut rng = Rng(99);
    let cases: Vec<_> = (0..40)
        .map(|_| {
            let n = 1 + (rng.next() % 4) as usize;
            (
                to_f64(&rng.vecs(n, 6)),
                to_f64(&rng.vecs(n, 6)),
                to_f64(&rng.vecs(n, 6)),
            )
        })
        .collect();
    for (a, b, c) in &cases {
        let want = cmp(a, b, c).unwrap();
        for s in (-40..=40).chain([-500, -300, 300, 500]) {
            let f = pow2(s);
            let sc = |v: &Vec<[f64; 3]>| v.iter().map(|p| p.map(|x| x * f)).collect::<Vec<_>>();
            assert_eq!(cmp(&sc(a), &sc(b), &sc(c)), Some(want), "s = {s}");
        }
    }
}

#[test]
fn operands_at_opposite_ends_of_the_range() {
    // a ~ 2^500, b ~ 2^-500, c ~ 2^-500: every product is about 1, none overflows, and the
    // order is that of the integers: sum a.b = 1*3 + 2*1 = 5; sum a.c = 1*1 + 2*2 = 5 -> Equal;
    // with c = (1, 1.5): 1 + 3 = 4 -> Greater.
    let (hi, lo) = (pow2(500), pow2(-500));
    let a = [[hi, 0.0, 0.0], [2.0 * hi, 0.0, 0.0]];
    let b = [[3.0 * lo, 0.0, 0.0], [lo, 0.0, 0.0]];
    let c_equal = [[lo, 0.0, 0.0], [2.0 * lo, 0.0, 0.0]];
    let c_less = [[lo, 0.0, 0.0], [1.5 * lo, 0.0, 0.0]];
    assert_eq!(cmp(&a, &b, &c_equal), Some(Equal));
    assert_eq!(cmp(&a, &b, &c_less), Some(Greater));
}

// ---------------------------------------------------------------- refusals

#[test]
fn non_finite_values_give_none() {
    let ok = [[1.0, 2.0, 3.0]];
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let broken = [[1.0, bad, 3.0]];
        assert_eq!(cmp(&broken, &ok, &ok), None, "a has {bad}");
        assert_eq!(cmp(&ok, &broken, &ok), None, "b has {bad}");
        assert_eq!(cmp(&ok, &ok, &broken), None, "c has {bad}");
    }
}

#[test]
fn the_largest_finite_values_are_accepted() {
    let m = [[f64::MAX, -f64::MAX, f64::MAX]];
    assert!(cmp(&m, &m, &m).is_some());
    assert_eq!(cmp(&m, &m, &m), Some(Equal));
}

#[test]
fn different_lengths_give_none() {
    let one = [[1.0, 2.0, 3.0]];
    let two = [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]];
    assert_eq!(cmp(&one, &two, &two), None);
    assert_eq!(cmp(&two, &one, &two), None);
    assert_eq!(cmp(&two, &two, &one), None);
    assert_eq!(cmp(&[], &one, &one), None);
}

#[test]
fn non_finite_with_mismatched_lengths_is_none() {
    // Both refusals give None; the order of the checks is not observable. Pinned so a change
    // to Some(..) in either case is noticed.
    let nan = [[f64::NAN, 0.0, 0.0]];
    let two = [[0.0; 3], [0.0; 3]];
    assert_eq!(cmp(&nan, &two, &two), None);
}
