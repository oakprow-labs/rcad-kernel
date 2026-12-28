//! Behaviour of `Tolerance::GROWTH_LIMIT` and `Tolerance::max_entity_linear`
//! (T2 part 1), through the public API only. Written before the code.
//!
//! The limit for a session `s` is `fl(10 * s)`, the product rounded to the
//! nearest `f64`. Three things are checked without reading the code's own
//! product back:
//!
//! - for a power of two the product is exact, so the expected bit pattern is
//!   built from the exponent field (`10 * 2^k = 1.25 * 2^(k + 3)`);
//! - for any `s`, the rounding is the nearest one: `s.mul_add(10.0, -limit)`
//!   is the exact error of the product (a fused multiply-add rounds once, and
//!   the error of a product is itself an `f64`), and its size is at most half
//!   the gap to the next float up;
//! - hand-derived values (Python `float` products and their hex) are in
//!   `growth_limit_boundaries.rs`.
//!
//! The design's guard band is 100 times the session's tolerance, so for every
//! finite limit `s < limit < 100 * s`.

use rcad_numeric::Tolerance;

const ANGULAR: f64 = 1e-11;

fn session(linear: f64) -> Tolerance {
    Tolerance::new(linear, ANGULAR).unwrap()
}

/// A fixed-seed LCG (Knuth's MMIX constants). No dependency.
struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0.rotate_right(11)
    }

    /// A float in `[1, 2)`, every mantissa equally likely.
    fn mantissa(&mut self) -> f64 {
        f64::from_bits((1023u64 << 52) | (self.next() >> 12))
    }
}

/// `2^k` for `k` in the normal range, from its bit pattern.
fn pow2(k: i32) -> f64 {
    assert!((-1022..=1023).contains(&k));
    f64::from_bits(u64::try_from(k + 1023).unwrap() << 52)
}

#[test]
fn the_growth_limit_is_ten() {
    assert_eq!(Tolerance::GROWTH_LIMIT.to_bits(), 10.0f64.to_bits());
}

#[test]
fn the_limit_of_a_power_of_two_is_exact() {
    // 10 * 2^k = 1.25 * 2^(k+3): exponent k + 3, mantissa 0.25.
    for k in -1022..=1019 {
        let s = pow2(k);
        let expected = f64::from_bits((u64::try_from(k + 3 + 1023).unwrap() << 52) | (1 << 50));
        assert_eq!(
            session(s).max_entity_linear().to_bits(),
            expected.to_bits(),
            "2^{k}"
        );
    }
}

#[test]
fn the_limit_does_not_depend_on_the_angular_value() {
    for s in [1e-9, 1e-5, 0.3, 700.0] {
        let a = Tolerance::new(s, 1e-11).unwrap().max_entity_linear();
        let b = Tolerance::new(s, 0.5).unwrap().max_entity_linear();
        assert_eq!(a.to_bits(), b.to_bits());
    }
}

#[test]
fn the_limit_is_the_nearest_float_to_ten_times_the_session() {
    let mut random = Lcg(0x5eed_0001);
    for exponent in -30..=10 {
        for _ in 0..200 {
            let s = random.mantissa() * pow2(exponent);
            let limit = session(s).max_entity_linear();
            assert!(limit.is_finite());
            // The exact error of the product, and the gap above the limit.
            let error = s.mul_add(10.0, -limit);
            let gap = limit.next_up() - limit;
            assert!(error.abs() <= gap / 2.0, "{s:e}: {limit:e} error {error:e}");
        }
    }
}

#[test]
fn the_limit_is_inside_the_guard_band_across_the_dynamic_range() {
    let mut random = Lcg(0x5eed_0002);
    for exponent in (-1021..=1019).step_by(3).chain(-30..=10) {
        for _ in 0..40 {
            let s = random.mantissa() * pow2(exponent);
            let limit = session(s).max_entity_linear();
            if limit.is_finite() {
                assert!(s < limit && limit < 100.0 * s, "{s:e} -> {limit:e}");
            } else {
                assert_eq!(limit, f64::INFINITY);
                // Only a session within a factor of a few of the largest
                // float can overflow.
                assert!(s > f64::MAX / 11.0, "{s:e}");
            }
        }
    }
}

#[test]
fn the_limit_is_inside_the_guard_band_for_each_power_of_two_session() {
    for k in -30..=10 {
        let s = pow2(k);
        let limit = session(s).max_entity_linear();
        assert!(s < limit && limit < 100.0 * s, "2^{k}");
        assert_eq!(limit / s, 10.0, "2^{k}");
    }
}

#[test]
fn scaling_the_session_by_a_power_of_two_scales_the_limit_exactly() {
    let mut random = Lcg(0x5eed_0003);
    for _ in 0..500 {
        let s = random.mantissa() * pow2(-20);
        let by = i32::try_from(random.next() % 41).unwrap() - 20;
        let scaled = session(s * pow2(by)).max_entity_linear();
        let base = session(s).max_entity_linear();
        assert_eq!(
            scaled.to_bits(),
            (base * pow2(by)).to_bits(),
            "{s:e} * 2^{by}"
        );
    }
}

#[test]
fn a_looser_session_never_has_a_smaller_limit() {
    let mut random = Lcg(0x5eed_0004);
    for _ in 0..2000 {
        let a = random.mantissa() * pow2(-30 + i32::try_from(random.next() % 41).unwrap());
        let b = a.next_up();
        let (la, lb) = (
            session(a).max_entity_linear(),
            session(b).max_entity_linear(),
        );
        assert!(la <= lb, "{a:e}");
    }
}

#[test]
fn the_limit_is_what_the_session_raised_to_it_has() {
    // The limit is above the session's value, so raising the session to it
    // gives it back.
    for s in [5e-324, 1e-9, 1e-5, 0.25, 1024.0] {
        let t = session(s);
        let raised = t.with_linear_at_least(t.max_entity_linear()).unwrap();
        assert_eq!(raised.linear().to_bits(), t.max_entity_linear().to_bits());
    }
}

#[test]
fn a_limit_that_overflows_is_positive_infinity_and_every_finite_value_is_under_it() {
    for s in [f64::MAX, f64::MAX / 2.0, f64::MAX / 8.0] {
        let limit = session(s).max_entity_linear();
        assert_eq!(limit, f64::INFINITY, "{s:e}");
        assert!(f64::MAX <= limit);
    }
    let limit = session(f64::MAX / 16.0).max_entity_linear();
    assert!(limit.is_finite() && limit > f64::MAX / 16.0);
}
