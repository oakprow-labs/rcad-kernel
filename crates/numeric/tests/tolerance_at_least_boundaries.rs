//! `Tolerance::with_linear_at_least` at its boundaries (docs/plan.md T1,
//! part 1). Written before the code, through the public API only.
//!
//! The rule under test:
//!
//! - validity first: `linear > 0.0 && linear.is_finite()`, else
//!   `Err(ToleranceError::NotPositiveFinite)`, whatever the session's value;
//! - then the comparison is strict: the result's linear is `linear` iff
//!   `linear > self.linear()`, else `self` bit for bit; the angular value is
//!   always `self`'s;
//! - `coincident` is strict (`<`), so with the raised value `m` a gap of
//!   exactly `m` is apart.
//!
//! Oracles. For positive finite `f64`, the order of values is the order of
//! their bit patterns, so `from_bits(bits - 1)` is the next value down and
//! `from_bits(bits + 1)` the next value up; nothing is rounded. The points in
//! the coincidence tests are `[0, 0, 0]` and `[g, 0, 0]`, so the gap is `g`
//! with no arithmetic error and the exact answer is `g < m`. `prev(f64::MAX)`
//! and `next(f64::MAX)` follow from `f64::MAX = 0x7fef_ffff_ffff_ffff`, whose
//! successor `0x7ff0_0000_0000_0000` is `+inf` (refused).
//!
//! Mutations these tests must catch, and the test that catches each:
//! - `>=` for `>` is an equivalent mutant: a value equal to the session's
//!   gives the same `Tolerance` either way, so no test can tell them apart.
//! - `<` for `>` or comparing after rounding: `next_above_the_session_raises`.
//! - comparing before validating: `an_invalid_value_below_the_session_is_still_an_error`.
//! - accepting `0.0`/`-0.0`/subnormal limits wrongly:
//!   `refused_values` and `accepted_extremes`.
//! - dropping the angular value: every equality test uses an angular value
//!   different from the default.
//! - coincidence off by one ulp: the three `coincidence_*` tests.

use rcad_numeric::{Tolerance, ToleranceError, coincident};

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

const SESSIONS: [f64; 4] = [1e-5, 1e-3, 5e-324, f64::MAX];

fn refused() -> [f64; 7] {
    [
        0.0,
        -0.0,
        -5e-324,
        -1.0,
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ]
}

#[test]
fn refused_values() {
    for s in SESSIONS {
        for v in refused() {
            assert_eq!(
                session(s).with_linear_at_least(v),
                Err(ToleranceError::NotPositiveFinite),
                "session {s:e}, value {v:e}"
            );
        }
    }
}

#[test]
fn accepted_extremes() {
    assert_eq!(f64::from_bits(1), 5e-324);
    let t = session(1e-5);
    let tiny = t.with_linear_at_least(5e-324).unwrap();
    assert_eq!(tiny, t);
    let huge = t.with_linear_at_least(f64::MAX).unwrap();
    assert_eq!(huge.linear().to_bits(), f64::MAX.to_bits());
    assert_eq!(huge.angular().to_bits(), ANGULAR.to_bits());
}

/// For each session `s`: `v == s` gives `self`, `prev(s)` gives `self`,
/// `next(s)` gives linear `next(s)`. At `5e-324` there is no valid previous
/// value (`prev` is `0.0`), and at `f64::MAX` no next (`+inf`).
#[test]
fn equal_to_the_session_is_the_session() {
    for s in SESSIONS {
        let t = session(s);
        let same = t.with_linear_at_least(s).unwrap();
        assert_eq!(same, t, "session {s:e}");
        assert_eq!(same.linear().to_bits(), s.to_bits());
        assert_eq!(same.angular().to_bits(), ANGULAR.to_bits());
    }
}

#[test]
fn just_below_the_session_is_the_session() {
    for s in [1e-5, 1e-3, f64::MAX] {
        let t = session(s);
        let below = t.with_linear_at_least(prev(s)).unwrap();
        assert_eq!(below, t, "session {s:e}");
        assert_eq!(below.linear().to_bits(), s.to_bits());
    }
    // `prev(5e-324)` is `0.0`, which is not valid.
    assert_eq!(prev(5e-324), 0.0);
    assert_eq!(
        session(5e-324).with_linear_at_least(prev(5e-324)),
        Err(ToleranceError::NotPositiveFinite)
    );
}

#[test]
fn next_above_the_session_raises() {
    for s in [1e-5, 1e-3, 5e-324] {
        let t = session(s);
        let above = t.with_linear_at_least(next(s)).unwrap();
        assert_eq!(above.linear().to_bits(), next(s).to_bits(), "session {s:e}");
        assert_eq!(above.angular().to_bits(), ANGULAR.to_bits());
        assert_ne!(above, t);
    }
    // There is no value above `f64::MAX`: `+inf` is refused, not "raised".
    assert_eq!(next(f64::MAX), f64::INFINITY);
    assert_eq!(
        session(f64::MAX).with_linear_at_least(next(f64::MAX)),
        Err(ToleranceError::NotPositiveFinite)
    );
}

#[test]
fn an_invalid_value_below_the_session_is_still_an_error() {
    // 0, -1 and NaN all compare "not above" the session, so a check that came
    // after the comparison would return the session instead of an error.
    for s in SESSIONS {
        for v in [0.0, -1.0, f64::NAN] {
            assert_eq!(
                session(s).with_linear_at_least(v),
                Err(ToleranceError::NotPositiveFinite),
                "session {s:e}, value {v:e}"
            );
        }
    }
}

#[test]
fn the_result_is_one_of_the_two_inputs_bit_for_bit() {
    let values = [5e-324, prev(1e-5), 1e-5, next(1e-5), 1e-4, 1e-3, f64::MAX];
    for s in SESSIONS {
        for v in values {
            let got = session(s).with_linear_at_least(v).unwrap().linear();
            let expected = if v > s { v } else { s };
            assert_eq!(
                got.to_bits(),
                expected.to_bits(),
                "session {s:e}, value {v:e}"
            );
        }
    }
}

// ----------------------------------------------------- coincidence at the raised value

fn together(gap: f64, t: Tolerance) -> bool {
    let a = [0.0, 0.0, 0.0];
    let b = [gap, 0.0, 0.0];
    let forward = coincident(a, b, t).unwrap();
    let backward = coincident(b, a, t).unwrap();
    assert_eq!(forward, backward, "symmetric in the points");
    forward
}

/// Raised to `m`: a gap of exactly `m` is apart (`<`, not `<=`), one ulp under
/// is coincident, one ulp over is apart.
fn check_at(raised: Tolerance, m: f64) {
    assert_eq!(raised.linear().to_bits(), m.to_bits());
    assert!(!together(m, raised), "gap == m is apart");
    assert!(together(prev(m), raised), "gap one ulp under m coincides");
    assert!(!together(next(m), raised), "gap one ulp over m is apart");
}

#[test]
fn coincidence_at_a_raised_value() {
    let m = 1e-4;
    check_at(session(1e-5).with_linear_at_least(m).unwrap(), m);
}

#[test]
fn coincidence_does_not_depend_on_the_order_of_raising() {
    let (a, b) = (1e-4, 1e-3);
    let t = session(1e-5);
    let ab = t
        .with_linear_at_least(a)
        .unwrap()
        .with_linear_at_least(b)
        .unwrap();
    let ba = t
        .with_linear_at_least(b)
        .unwrap()
        .with_linear_at_least(a)
        .unwrap();
    assert_eq!(ab, ba);
    check_at(ab, b);
    check_at(ba, b);
}

#[test]
fn coincidence_at_the_session_value_is_unchanged_by_a_lower_raise() {
    // Raising to a value below the session's changes nothing: the boundary
    // stays at the session's own linear value.
    let s = 1e-5;
    let t = session(s).with_linear_at_least(prev(s)).unwrap();
    check_at(t, s);
    let t = session(s).with_linear_at_least(s).unwrap();
    check_at(t, s);
}

#[test]
fn coincidence_with_a_raised_value_equals_a_tolerance_built_with_it() {
    let m = next(1e-5);
    let raised = session(1e-5).with_linear_at_least(m).unwrap();
    let built = session(m);
    assert_eq!(raised, built);
    for gap in [prev(m), m, next(m)] {
        assert_eq!(together(gap, raised), together(gap, built));
    }
}
