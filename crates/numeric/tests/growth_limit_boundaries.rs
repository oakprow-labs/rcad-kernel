//! `Tolerance::GROWTH_LIMIT` and `Tolerance::max_entity_linear` at their
//! boundaries (docs/plan.md T2, part 1). Written before the code, through the
//! public API only.
//!
//! The rule under test: the limit is `fl(10 * s)`, the f64 product rounded to
//! nearest, and may be `+inf` when the product overflows. An entity's stored
//! value `x` passes iff `x <= limit`.
//!
//! Oracles. Every expected limit is a hand-written bit pattern. They were
//! precomputed with Python floats (IEEE binary64, the same rounding as Rust)
//! as `10.0 * s` and printed with `struct.pack('<d', ..)`; the script is
//! scratchpad `build/T2/lim.py` and `lim2.py`. Values of interest:
//!
//! - s = 1e-5 (0x3ee4f8b588e368f1): 10 s rounds to exactly the literal 1e-4
//!   (0x3f1a36e2eb1c432d).
//! - s = 2^-17 (0x3ee0000000000000): 10 s = 5 * 2^-16 exactly
//!   (0x3f14000000000000, 7.62939453125e-05); no rounding.
//! - s = prev(1e-5) (0x...68f0): limit 9.999999999999999e-05 (0x3f1a36e2eb1c432c),
//!   one ulp under the literal 1e-4.
//! - s = next(1e-5) (0x...68f2): limit 0.00010000000000000002 (0x3f1a36e2eb1c432e).
//! - s = 1e-6 (0x3eb0c6f7a0b5ed8d): limit 9.999999999999999e-06
//!   (0x3ee4f8b588e368f0), one ulp under the literal 1e-5 (0x3ee4f8b588e368f1).
//! - s = 5e-324 (0x1): limit 5e-323 (0xa), exact.
//! - s = 0.1 (0x3fb999999999999a): limit exactly 1.0.
//! - s = f64::MAX: limit +inf. The smallest s with an infinite limit is
//!   0x7fb999999999999a; the one below it has limit f64::MAX exactly.
//!
//! Comparison is by bit pattern, so `-0.0`/`0.0` and NaN cannot hide.
//!
//! Mutations these tests must catch: `9.0`/`11.0` for the factor
//! (`growth_limit_is_ten`, every table row); computing in a different order,
//! e.g. `s / 0.1` (the 1e-5 and 1e-6 rows differ from the exact rounding);
//! `s * 10.0` rounded up or truncated (the `prev(1e-5)` and `1e-6` rows);
//! saturating to `f64::MAX` instead of `+inf` (`the_limit_overflows_to_infinity`);
//! reading the angular value (`the_limit_ignores_the_angular_value`).

use rcad_numeric::Tolerance;

const ANGULAR: f64 = 3.0e-9;

fn prev(x: f64) -> f64 {
    f64::from_bits(x.to_bits() - 1)
}
fn next(x: f64) -> f64 {
    f64::from_bits(x.to_bits() + 1)
}

fn session(linear: f64) -> Tolerance {
    Tolerance::new(linear, ANGULAR).unwrap()
}

/// (s bits, expected limit bits), written out by hand.
const TABLE: [(u64, u64); 9] = [
    (0x3ee4_f8b5_88e3_68f1, 0x3f1a_36e2_eb1c_432d), // 1e-5 -> 1e-4
    (0x3ee0_0000_0000_0000, 0x3f14_0000_0000_0000), // 2^-17 -> 5 * 2^-16
    (0x3ee4_f8b5_88e3_68f0, 0x3f1a_36e2_eb1c_432c), // prev(1e-5)
    (0x3ee4_f8b5_88e3_68f2, 0x3f1a_36e2_eb1c_432e), // next(1e-5)
    (0x3eb0_c6f7_a0b5_ed8d, 0x3ee4_f8b5_88e3_68f0), // 1e-6
    (0x0000_0000_0000_0001, 0x0000_0000_0000_000a), // 5e-324 -> 5e-323
    (0x3fb9_9999_9999_999a, 0x3ff0_0000_0000_0000), // 0.1 -> 1.0
    (0x7fb9_9999_9999_9999, 0x7fef_ffff_ffff_ffff), // last s with a finite limit
    (0x7fb9_9999_9999_999a, 0x7ff0_0000_0000_0000), // first s with limit +inf
];

#[test]
fn growth_limit_is_ten() {
    assert_eq!(Tolerance::GROWTH_LIMIT.to_bits(), 10.0_f64.to_bits());
}

#[test]
fn the_limit_matches_the_hand_computed_table_bit_for_bit() {
    for (s, expected) in TABLE {
        let t = session(f64::from_bits(s));
        assert_eq!(
            t.max_entity_linear().to_bits(),
            expected,
            "s = {:e} ({s:#x})",
            f64::from_bits(s)
        );
    }
}

#[test]
fn the_limit_of_f64_max_is_infinite() {
    assert_eq!(f64::MAX.to_bits(), 0x7fef_ffff_ffff_ffff);
    let limit = session(f64::MAX).max_entity_linear();
    assert_eq!(limit.to_bits(), f64::INFINITY.to_bits());
    // So the largest finite value passes `x <= limit`, and is not "above" it.
    assert!(f64::MAX <= limit);
}

#[test]
fn the_limit_overflows_to_infinity_and_does_not_saturate() {
    // The first session with an infinite limit and the last with a finite one
    // are neighbours.
    let last_finite = f64::from_bits(0x7fb9_9999_9999_9999);
    let first_infinite = next(last_finite);
    assert_eq!(
        session(last_finite).max_entity_linear().to_bits(),
        f64::MAX.to_bits()
    );
    assert_eq!(
        session(first_infinite).max_entity_linear().to_bits(),
        f64::INFINITY.to_bits()
    );
    assert_eq!(
        session(prev(f64::MAX)).max_entity_linear().to_bits(),
        f64::INFINITY.to_bits()
    );
}

/// Doc facts, pinned: a decimal 10x of a decimal session is not always the
/// limit.
#[test]
fn the_decimal_ten_times_is_the_limit_for_1e_5_and_one_ulp_off_for_1e_6() {
    // 1e-5: the limit is the literal 1e-4.
    assert_eq!(
        session(1e-5).max_entity_linear().to_bits(),
        1e-4_f64.to_bits()
    );
    // prev(1e-5): the literal 1e-4 is one ulp above the limit.
    let limit = session(prev(1e-5)).max_entity_linear();
    assert_eq!(limit.to_bits(), 9.999999999999999e-05_f64.to_bits());
    assert_eq!(limit.to_bits(), prev(1e-4).to_bits());
    assert!(1e-4 > limit);
    // next(1e-5).
    let limit = session(next(1e-5)).max_entity_linear();
    assert_eq!(limit.to_bits(), 0.00010000000000000002_f64.to_bits());
    assert_eq!(limit.to_bits(), next(1e-4).to_bits());
    // 1e-6: the literal 1e-5 is one ulp above the limit.
    let limit = session(1e-6).max_entity_linear();
    assert_eq!(limit.to_bits(), 9.999999999999999e-06_f64.to_bits());
    assert_eq!(limit.to_bits(), prev(1e-5).to_bits());
    assert!(1e-5 > limit);
    // 0.1: exactly 1.0.
    assert_eq!(
        session(0.1).max_entity_linear().to_bits(),
        1.0_f64.to_bits()
    );
}

#[test]
fn the_limit_is_the_rounded_product_of_the_const_and_the_linear_value() {
    // The same arithmetic, in f64, written out: the value is not reached by
    // another route.
    for (s, _) in TABLE {
        let s = f64::from_bits(s);
        let t = session(s);
        assert_eq!(
            t.max_entity_linear().to_bits(),
            (Tolerance::GROWTH_LIMIT * s).to_bits()
        );
        assert_eq!(t.max_entity_linear().to_bits(), (10.0 * s).to_bits());
    }
}

#[test]
fn the_limit_ignores_the_angular_value() {
    for angular in [5e-324, 1e-12, ANGULAR, 1.0, f64::MAX] {
        let t = Tolerance::new(1e-5, angular).unwrap();
        assert_eq!(t.max_entity_linear().to_bits(), 1e-4_f64.to_bits());
    }
}

#[test]
fn the_limit_does_not_change_the_session() {
    let t = session(1e-5);
    let _ = t.max_entity_linear();
    assert_eq!(t.linear().to_bits(), 1e-5_f64.to_bits());
    assert_eq!(t.angular().to_bits(), ANGULAR.to_bits());
}

/// Inside the 100x guard band: `s < limit < 100 s` whenever the limit is
/// finite.
#[test]
fn the_limit_is_above_s_and_inside_the_guard_band() {
    for (s, expected) in TABLE {
        let s = f64::from_bits(s);
        let limit = session(s).max_entity_linear();
        if limit.is_infinite() {
            assert_eq!(expected, f64::INFINITY.to_bits());
            continue;
        }
        assert!(s < limit, "s = {s:e}");
        // 100 * s can itself overflow for the largest finite limits; compare
        // the limit with s * 100 only where that is finite.
        let hundred = 100.0 * s;
        if hundred.is_finite() {
            assert!(limit < hundred, "s = {s:e}");
        }
    }
}

/// The limit is monotone in `s` over a run of neighbouring values at three
/// scales: a larger session never has a smaller limit, and never a larger one
/// by more than a few ulps (the product spreads the gaps by at most 2).
#[test]
fn the_limit_is_monotone_over_neighbouring_sessions() {
    for start in [1e-5_f64, 2.0_f64.powi(-17), 1e-300] {
        let mut s = start.to_bits();
        let mut last = session(f64::from_bits(s)).max_entity_linear().to_bits();
        for _ in 0..2000 {
            s += 1;
            let limit = session(f64::from_bits(s)).max_entity_linear().to_bits();
            assert!(limit >= last, "s bits {s:#x}");
            assert!(limit - last <= 16, "s bits {s:#x}");
            last = limit;
        }
    }
}

/// Some sessions where the limit is exact in binary: powers of two times 10.
#[test]
fn powers_of_two_scale_exactly() {
    for e in [-1000, -300, -17, -1, 0, 1, 40, 300] {
        let s = 2.0_f64.powi(e);
        let limit = session(s).max_entity_linear();
        // 10 = 5 * 2^1: the mantissa of the limit is that of 1.25, shifted.
        assert_eq!(
            limit.to_bits(),
            (1.25 * 2.0_f64.powi(e + 3)).to_bits(),
            "e = {e}"
        );
    }
}
