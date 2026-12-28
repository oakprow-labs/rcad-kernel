//! Behaviour of `Tolerance::with_linear_at_least` (T1 part 1), through the
//! public API only. Written before the code.
//!
//! The result's linear value is the larger of two `f64`s, which does not
//! round, so every expectation here is a bit pattern of one of the inputs,
//! or a distance that is a power of two (exact in `f64`). Nothing is read
//! back from the code under test except the value being checked.
//!
//! Hand-worked cases for `coincidence`, with s = 2^-17, a = 2^-13, b = 2^-15:
//! the raised linear is max(s, a, b) = a = 2^-13, so two points on an axis
//! are coincident exactly when their gap is strictly under 2^-13 (the gap
//! 2^-13 itself is apart, its neighbours below and above are coincident and
//! apart respectively). The thresholds themselves are in
//! `tolerance_at_least_boundaries.rs`.

use rcad_numeric::{Tolerance, ToleranceError, coincident};

const ANGULAR: f64 = 1e-11;

fn session(linear: f64) -> Tolerance {
    Tolerance::new(linear, ANGULAR).unwrap()
}

fn raise(t: Tolerance, linear: f64) -> Tolerance {
    t.with_linear_at_least(linear).unwrap()
}

/// A fixed-seed LCG (Knuth's MMIX constants). No dependency.
struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        // The high bits are the better ones.
        self.0.rotate_right(11)
    }

    /// A positive finite `f64` with a uniformly chosen exponent field, so
    /// subnormals and values near `f64::MAX` come up as often as any other
    /// binade, and a random fraction.
    fn positive_finite(&mut self) -> f64 {
        loop {
            let exponent = self.next() % 2047; // 0 (subnormal) to 2046 (largest finite)
            let fraction = self.next() & ((1u64 << 52) - 1);
            let value = f64::from_bits(exponent << 52 | fraction);
            if value > 0.0 && value.is_finite() {
                return value;
            }
        }
    }
}

/// Edge values and a deterministic sample over the whole range.
fn values() -> Vec<f64> {
    let mut all = vec![
        5e-324, // f64::from_bits(1), the smallest subnormal
        f64::from_bits(2),
        f64::MIN_POSITIVE,
        f64::MIN_POSITIVE.next_down(), // the largest subnormal
        1e-300,
        1e-12,
        1e-5,
        1e-5_f64.next_down(),
        1e-5_f64.next_up(),
        1e-4,
        1.0,
        1e6,
        1e300,
        f64::MAX.next_down(),
        f64::MAX,
    ];
    let mut lcg = Lcg(0x2545_F491_4F6C_DD1D);
    all.extend((0..100).map(|_| lcg.positive_finite()));
    // The uniform draw rarely lands in the end binades: draw them on purpose.
    for _ in 0..10 {
        let fraction = lcg.next() & ((1u64 << 52) - 1);
        all.push(f64::from_bits(fraction.max(1))); // subnormal
        all.push(f64::from_bits(2046 << 52 | fraction)); // top binade
    }
    all
}

#[test]
fn the_sample_covers_subnormals_and_the_top_of_the_range() {
    // Guards the generator: if it stopped reaching the ends, the sweeps below
    // would prove less than they claim.
    let all = values();
    assert!(all.iter().filter(|x| !x.is_normal()).count() >= 13);
    assert!(all.iter().any(|&x| x < 1e-310));
    assert!(all.iter().any(|&x| x > 1e300));
    assert!(all.iter().all(|&x| x > 0.0 && x.is_finite()));
}

#[test]
fn raising_the_default_to_1e_4_gives_exactly_1e_4_and_keeps_the_angle() {
    let t = Tolerance::default();
    let raised = t.with_linear_at_least(1e-4).unwrap();
    assert_eq!(raised.linear().to_bits(), 1e-4_f64.to_bits());
    assert_eq!(raised.angular().to_bits(), t.angular().to_bits());
    // The original is a value: unchanged.
    assert_eq!(t, Tolerance::default());
}

#[test]
fn a_smaller_value_gives_back_the_session_bit_for_bit() {
    let t = Tolerance::default();
    let same = t.with_linear_at_least(1e-6).unwrap();
    assert_eq!(same, t);
    assert_eq!(same.linear().to_bits(), t.linear().to_bits());
    assert_eq!(same.angular().to_bits(), t.angular().to_bits());
}

#[test]
fn the_angle_is_never_touched() {
    for &s in &values() {
        let t = Tolerance::new(s, 0.123456789).unwrap();
        for &a in &values()[..30] {
            let r = raise(t, a);
            assert_eq!(r.angular().to_bits(), 0.123456789_f64.to_bits());
        }
    }
}

#[test]
fn the_result_is_one_of_the_two_inputs_not_a_rounding_of_them() {
    let all = values();
    for &s in &all {
        let t = session(s);
        for &a in &all {
            let r = raise(t, a).linear();
            assert!(
                r.to_bits() == s.to_bits() || r.to_bits() == a.to_bits(),
                "{s:e} raised to {a:e} gave {r:e}"
            );
        }
    }
}

#[test]
fn the_result_is_the_larger_input() {
    // The larger of two positive finite values, decided by comparing their
    // bit patterns: positive floats order as their bits do.
    let all = values();
    for &s in &all {
        for &a in &all {
            let r = raise(session(s), a).linear();
            let larger = if s.to_bits() >= a.to_bits() { s } else { a };
            assert_eq!(r.to_bits(), larger.to_bits(), "{s:e} {a:e}");
        }
    }
}

#[test]
fn it_is_monotone() {
    let all = values();
    for &s in &all {
        for &a in &all {
            let r = raise(session(s), a).linear();
            assert!(r >= s, "{s:e} {a:e}");
            assert!(r >= a, "{s:e} {a:e}");
        }
    }
}

#[test]
fn order_does_not_matter() {
    let all = values();
    for &s in &all[..40] {
        let t = session(s);
        for &a in &all {
            for &b in all.iter().step_by(3) {
                assert_eq!(
                    raise(raise(t, a), b),
                    raise(raise(t, b), a),
                    "{s:e} {a:e} {b:e}"
                );
            }
        }
    }
}

#[test]
fn it_is_idempotent() {
    let all = values();
    for &s in &all {
        let t = session(s);
        for &a in &all {
            let once = raise(t, a);
            assert_eq!(raise(once, a), once, "{s:e} {a:e}");
        }
    }
}

#[test]
fn raising_by_the_value_already_there_changes_nothing() {
    for &s in &values() {
        let t = session(s);
        assert_eq!(raise(t, s), t);
    }
}

#[test]
fn a_chain_of_raises_gives_the_largest_of_all() {
    let all = values();
    let mut t = session(1e-5);
    let mut largest = 1e-5_f64;
    for &a in &all {
        t = raise(t, a);
        largest = largest.max(a);
        assert_eq!(t.linear().to_bits(), largest.to_bits());
    }
}

#[test]
fn invalid_values_are_refused_even_when_below_the_session() {
    let t = Tolerance::default();
    for bad in [
        0.0,
        -0.0,
        -1e-300,
        -1.0,
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ] {
        assert_eq!(
            t.with_linear_at_least(bad),
            Err(ToleranceError::NotPositiveFinite),
            "{bad:?}"
        );
    }
}

// ------------------------------------------------------------ coincidence

const AXES: [[f64; 3]; 3] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

fn apart(from: [f64; 3], axis: [f64; 3], gap: f64) -> [f64; 3] {
    [
        from[0] + axis[0] * gap,
        from[1] + axis[1] * gap,
        from[2] + axis[2] * gap,
    ]
}

#[test]
fn coincidence_at_the_raised_value_is_strict_and_exact() {
    // s = 2^-17, a = 2^-13, b = 2^-15: raised linear is 2^-13 either way round.
    let (s, a, b) = (2f64.powi(-17), 2f64.powi(-13), 2f64.powi(-15));
    let t = session(s);
    let raised = [raise(raise(t, a), b), raise(raise(t, b), a)];
    for r in raised {
        assert_eq!(r.linear().to_bits(), a.to_bits());
        for axis in AXES {
            // From the origin, so each gap is exactly the number written.
            {
                let from = [0.0; 3];
                for (gap, expected) in [
                    (a.next_down(), Some(true)),
                    (a, Some(false)),
                    (a.next_up(), Some(false)),
                    (b, Some(true)),
                    (2.0 * a, Some(false)),
                    (0.0, Some(true)),
                ] {
                    let to = apart(from, axis, gap);
                    assert_eq!(coincident(from, to, r), expected, "{from:?} {gap:e}");
                    assert_eq!(coincident(to, from, r), expected, "swapped {gap:e}");
                }
            }
        }
    }
}

#[test]
fn coincidence_is_symmetric_in_the_two_values_and_matches_a_plain_tolerance() {
    let sessions = [1e-5, 2f64.powi(-17), 1e-3, 5e-324];
    let raises = [1e-6, 1e-5, 2e-5, 2f64.powi(-13), 0.5, 5e-324];
    let gaps = [
        0.0, 1e-7, 9.9e-6, 1e-5, 1.5e-5, 1.2e-4, 1e-3, 0.1, 1.0, 100.0,
    ];
    for &s in &sessions {
        let t = session(s);
        for &a in &raises {
            for &b in &raises {
                let ab = raise(raise(t, a), b);
                let ba = raise(raise(t, b), a);
                // The hand-written other side: a plain tolerance of the larger.
                let plain = session(s.max(a).max(b));
                assert_eq!(ab, ba);
                assert_eq!(ab, plain);
                for &gap in &gaps {
                    for axis in AXES {
                        let p = [0.5, -0.25, 2.0];
                        let q = apart(p, axis, gap);
                        let expected = coincident(p, q, plain);
                        assert_eq!(coincident(p, q, ab), expected, "{s:e} {a:e} {b:e} {gap:e}");
                        assert_eq!(coincident(q, p, ab), expected);
                        assert_eq!(coincident(p, q, ba), expected);
                        assert_eq!(coincident(q, p, ba), expected);
                    }
                }
            }
        }
    }
}

#[test]
fn coincident_itself_is_unchanged_and_reads_the_linear_value_only() {
    // 5e-5 apart: apart under the session's 1e-5, coincident once raised to 1e-4.
    let t = Tolerance::default();
    let (p, q) = ([0.0; 3], [5e-5, 0.0, 0.0]);
    assert_eq!(coincident(p, q, t), Some(false));
    assert_eq!(coincident(p, q, raise(t, 1e-4)), Some(true));
    // A value below the session leaves the verdict where it was.
    assert_eq!(coincident(p, q, raise(t, 1e-6)), Some(false));
    // The angle plays no part.
    let other = Tolerance::new(1e-5, 0.5).unwrap();
    assert_eq!(coincident(p, q, raise(other, 1e-4)), Some(true));
}
