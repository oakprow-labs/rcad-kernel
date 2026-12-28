//! Behavioural tests for exact coincidence: two points are coincident when
//! they are strictly closer than the linear tolerance, decided from the
//! coordinates without rounding.
//!
//! The oracle is an independent check in `i128`, as in
//! `crates/topology/tests/degenerate.rs`: every value written as an integer
//! times one power of two, then the squared gaps summed exactly. It only
//! handles values near the tolerance's scale, so the sweeps stay there; the
//! extremes are worked out by hand.

use rcad_numeric::{Tolerance, coincident};

fn tol(linear: f64) -> Tolerance {
    Tolerance::new(linear, 1e-11).unwrap()
}

/// `x` as `m * 2^e` exactly, with `m` odd, or `None` for zero.
fn parts(x: f64) -> Option<(i128, i32)> {
    if x == 0.0 {
        return None;
    }
    let bits = x.to_bits();
    let biased = ((bits >> 52) & 0x7ff) as i32;
    let fraction = (bits & ((1 << 52) - 1)) as i128;
    let (mantissa, exponent) = match biased {
        0 => (fraction, -1074),
        _ => (fraction | 1 << 52, biased - 1075),
    };
    let zeros = mantissa.trailing_zeros();
    let sign = if x < 0.0 { -1 } else { 1 };
    Some((sign * (mantissa >> zeros), exponent + zeros as i32))
}

/// Whether `p` and `q` are less than `t` apart, in exact integers.
fn oracle(p: [f64; 3], q: [f64; 3], t: f64) -> bool {
    let values = [p[0], p[1], p[2], q[0], q[1], q[2], t];
    let lowest = values
        .iter()
        .filter_map(|&x| parts(x).map(|(_, e)| e))
        .min()
        .unwrap();
    let scaled = |x: f64| match parts(x) {
        None => 0,
        Some((m, e)) => {
            let shift = (e - lowest) as u32;
            let width = 128 - m.unsigned_abs().leading_zeros();
            assert!(width + shift <= 126, "{x} is outside the oracle's range");
            m << shift
        }
    };
    let t = scaled(t);
    assert!(t < 1 << 62);
    let mut sum = 0;
    for i in 0..3 {
        let gap: i128 = scaled(p[i]) - scaled(q[i]);
        if gap.abs() >= t {
            return false;
        }
        sum += gap * gap;
    }
    sum < t * t
}

const ORIGIN: [f64; 3] = [0.0, 0.0, 0.0];

// A 3-4-5 triangle with a tolerance of 5, every value exact. Exactly at the
// tolerance is apart (strict <); one unit in the last place inside is within,
// where f64 rounded the distance back up to 5.
#[test]
fn coincidence_is_strict_at_the_tolerance() {
    let five = tol(5.0);
    let four = 4.0f64;
    assert_eq!(coincident(ORIGIN, [3.0, four, 0.0], five), Some(false));
    assert_eq!(
        coincident(ORIGIN, [3.0, four.next_down(), 0.0], five),
        Some(true)
    );
    assert_eq!(
        coincident(ORIGIN, [3.0, four.next_up(), 0.0], five),
        Some(false)
    );
}

// Along one axis the distance is the gap itself.
#[test]
fn one_ulp_either_side_of_the_tolerance_along_an_axis() {
    let t = Tolerance::default();
    let linear = t.linear();
    assert_eq!(coincident(ORIGIN, [linear, 0.0, 0.0], t), Some(false));
    assert_eq!(
        coincident(ORIGIN, [linear.next_down(), 0.0, 0.0], t),
        Some(true)
    );
    assert_eq!(
        coincident(ORIGIN, [0.0, 0.0, -linear.next_up()], t),
        Some(false)
    );
}

// 6e-6 and 8e-6 are stored a little under their decimal values, so exactly
// they are less than 1e-5 apart. Plain f64 computed the distance as 1e-5 and
// called them apart.
#[test]
fn the_rounded_three_four_five_case_is_within() {
    let corner = [6e-6, 8e-6, 0.0];
    assert!(oracle(ORIGIN, corner, 1e-5));
    assert_eq!(coincident(ORIGIN, corner, Tolerance::default()), Some(true));
}

#[test]
fn coincidence_is_symmetric_and_reflexive() {
    let t = Tolerance::default();
    let (p, q) = ([1.0, 2.0, 3.0], [1.0 + 4e-6, 2.0 - 3e-6, 3.0]);
    assert_eq!(coincident(p, q, t), coincident(q, p, t));
    for p in [ORIGIN, [f64::MAX, -f64::MAX, 0.0], [5e-324, 0.0, -0.0]] {
        assert_eq!(coincident(p, p, t), Some(true));
    }
    assert_eq!(
        coincident([0.0, 0.0, 0.0], [-0.0, -0.0, -0.0], t),
        Some(true)
    );
}

#[test]
fn no_answer_for_non_finite_input() {
    let t = Tolerance::default();
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(coincident([bad, 0.0, 0.0], ORIGIN, t), None);
        assert_eq!(coincident(ORIGIN, [0.0, 0.0, bad], t), None);
    }
}

// Gaps too large for an f64, and gaps whose squares would overflow or
// underflow, still get the right answer.
#[test]
fn extremes_of_the_range() {
    let t = Tolerance::default();
    let max = f64::MAX;
    assert_eq!(
        coincident([-max, 0.0, 0.0], [max, 0.0, 0.0], t),
        Some(false)
    );
    assert_eq!(
        coincident([max, max, max], [max, max, max.next_down()], t),
        Some(false)
    );
    // Subnormal gaps are far inside the tolerance.
    let tiny = f64::from_bits(1);
    assert_eq!(coincident(ORIGIN, [tiny, tiny, tiny], t), Some(true));
    // A tolerance of 1e-170 squares to below the smallest f64. Exactly at it
    // is apart; just inside is within.
    let small = tol(1e-170);
    assert_eq!(coincident(ORIGIN, [0.0, 1e-170, 0.0], small), Some(false));
    let inside = 1e-170f64.next_down();
    assert_eq!(coincident(ORIGIN, [0.0, inside, 0.0], small), Some(true));
    assert_eq!(coincident(ORIGIN, [0.0, 1e-165, 0.0], small), Some(false));
    // A tolerance near the largest f64: (3, 4) times 2^1020 against 5 times
    // 2^1020, so the squares would overflow.
    let s = 2.0f64.powi(1020);
    let big = tol(5.0 * s);
    assert_eq!(
        coincident(ORIGIN, [3.0 * s, 4.0 * s, 0.0], big),
        Some(false)
    );
    let nearly = (4.0f64).next_down() * s;
    assert_eq!(coincident(ORIGIN, [3.0 * s, nearly, 0.0], big), Some(true));
}

/// SplitMix64, seeded, so every failure repeats.
struct Seeded(u64);

impl Seeded {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Uniform in `[-1, 1)`.
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 52) as f64 - 1.0
    }
}

// Points whose distance is within a grid step or two of the tolerance, at
// tolerances across the model range and offsets from the origin, compared
// with the oracle. Coordinates lie on a grid of 2^(E-20), where 2^E is the
// tolerance's leading power of two, so every value is exact and the oracle
// stays in range. Many cases land each side of the line.
#[test]
fn matches_the_exact_oracle_near_the_tolerance() {
    let mut rng = Seeded(17);
    let mut counts = [0usize; 2];
    for &linear in &[1e-170, 1e-30, 1e-8, 1e-5, 1e-2, 1.0, 1e3, 1e40] {
        let t = tol(linear);
        let e = linear.log2().floor() as i32;
        let step = 2.0f64.powi(e - 20);
        let radius = linear / step; // in [2^20, 2^21)
        for &offset in &[0.0, 1.0, -3.0] {
            let base = offset * 2.0f64.powi(e);
            for _ in 0..400 {
                let kx = (rng.unit() * radius * 0.7).round();
                let ky = (rng.unit() * radius * 0.7).round();
                let rest = radius * radius - kx * kx - ky * ky;
                let nudge = (rng.next() % 5) as f64 - 2.0;
                let kz = (rest.max(0.0).sqrt().round() + nudge)
                    * if rng.next().is_multiple_of(2) {
                        1.0
                    } else {
                        -1.0
                    };
                let p = [base, base, base];
                let q = [base + kx * step, base + ky * step, base + kz * step];
                let expected = oracle(p, q, linear);
                counts[usize::from(expected)] += 1;
                assert_eq!(coincident(p, q, t), Some(expected), "{p:?} {q:?} {linear}");
                assert_eq!(coincident(q, p, t), Some(expected), "{p:?} {q:?} {linear}");
            }
        }
    }
    // The sweep tests the boundary only if both answers are common.
    assert!(counts[0] > 1000 && counts[1] > 1000, "{counts:?}");
}

/// Plain f64 puts these squared distances on the wrong side of tolerance²
/// (strictly, not just equal to it). Found by a search against exact
/// rationals; they guard the filter's margin.
#[test]
fn rounding_across_the_tolerance_is_settled_exactly() {
    // f64 says apart; exactly within.
    let a = [
        -0.0005831411388805408,
        0.0005971454617832159,
        0.00025615590867739927,
    ];
    let b = [
        -0.00018440025441639695,
        0.00032899740014569943,
        -0.0006208288825800062,
    ];
    assert!(oracle(a, b, 0.001));
    assert_eq!(coincident(a, b, tol(0.001)), Some(true));
    assert_eq!(coincident(b, a, tol(0.001)), Some(true));

    // f64 says within; exactly apart.
    let a = [
        0.009992713681503052,
        -0.1565545434014448,
        -0.03218430096538403,
    ];
    let b = [
        -0.07322303050084074,
        -0.19895541420182852,
        0.003555118105830389,
    ];
    assert!(!oracle(a, b, 0.1));
    assert_eq!(coincident(a, b, tol(0.1)), Some(false));
    assert_eq!(coincident(b, a, tol(0.1)), Some(false));
}

/// Squares of these gaps are subnormal and lose bits, so even a margined
/// f64 comparison says "apart"; the exact squared distance is below
/// tolerance². It guards the filter's range check.
#[test]
fn subnormal_squares_are_not_trusted() {
    let t = 3.1069102341466274e-162;
    let gap = [
        1.6807728564432746e-162,
        1.6414742551325198e-162,
        1.6490223593980724e-162,
    ];
    assert!(oracle(gap, ORIGIN, t));
    assert_eq!(coincident(gap, ORIGIN, tol(t)), Some(true));
    assert_eq!(coincident(ORIGIN, gap, tol(t)), Some(true));
}

/// Within a relative 1ε of tolerance², and on the wrong side in `f64`:
/// exactly within, though `f64` says apart. Found by a search against exact
/// rationals; they guard the size of the filter's margin, which 1ε would get
/// wrong.
#[test]
fn the_filter_margin_is_wide_enough() {
    let cases = [
        (
            [-0.583508650292488, -8.657533175884438, -2.4137812981948614],
            [4.154163001849321, -9.260279106630364, -0.9335229898374557],
            5.0,
        ),
        (
            [
                -7.290204400555847e-06,
                5.868967500640783e-06,
                -8.809826199699131e-06,
            ],
            [
                -5.024594546933022e-06,
                1.516656252600331e-05,
                -5.907802985539541e-06,
            ],
            1e-5,
        ),
    ];
    for (a, b, t) in cases {
        assert!(oracle(a, b, t), "{a:?} {b:?}");
        assert_eq!(coincident(a, b, tol(t)), Some(true), "{a:?} {b:?}");
        assert_eq!(coincident(b, a, tol(t)), Some(true), "{a:?} {b:?}");
    }
}
