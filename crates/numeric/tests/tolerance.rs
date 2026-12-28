//! Behavioural tests for `rcad_numeric::Tolerance`, from docs/design.md's
//! "Tolerance model".
//!
//! The public shape under test:
//!
//! - `struct Tolerance { /* private */ }` — a per-entity value (not a global
//!   constant), so Tier 2 tolerant modeling can later carry a looser
//!   `Tolerance` on individual edges/vertices without changing call sites.
//!   Fields are private so phase 2's swap to exact predicates doesn't touch
//!   call sites, and so an invalid `Tolerance` can't be constructed.
//! - `Tolerance::new(linear: f64, angular: f64) -> Result<Self, ToleranceError>`
//!   — rejects non-positive or non-finite values (negative, zero, NaN, or
//!   infinite) for either field. `ToleranceError` is local to `numeric`
//!   rather than a shared kernel-wide error type — see
//!   docs/adr/before-initial-commit-2.md: this is the first fallible API in the codebase, too early to
//!   guess the shape a shared type would need.
//! - `Tolerance::default()` — Parasolid-matching defaults: `1e-5` mm linear,
//!   `1e-11` rad angular, equivalent to `Tolerance::new(1e-5, 1e-11)`.
//! - `fn linear(&self) -> f64` / `fn angular(&self) -> f64` — accessors.
//! - `fn is_zero(&self, value: f64) -> bool` — `value.abs() < self.linear()`.
//! - `fn eq_within(&self, a: f64, b: f64) -> bool` — `(a - b).abs() <
//!   self.linear()`.
//! - `fn is_parallel(&self, angle: f64) -> bool` — true when `angle` (the
//!   angle in radians between two directions, assumed already in `[-PI,
//!   PI]` — e.g. an `atan2` result — with no wraparound normalization) is
//!   within angular tolerance of 0 *or* of π. Antiparallel directions count
//!   as parallel — see docs/adr/before-initial-commit-2.md.
//!
//! All three comparisons are strict (`<`, not `<=`): a value exactly at the
//! tolerance is documented as "coincident below" the threshold, so exactly
//! at the threshold is *not* within tolerance.

use rcad_numeric::Tolerance;
use std::f64::consts::PI;

mod constructor {
    use super::*;

    #[test]
    fn accepts_positive_finite_values() {
        assert!(Tolerance::new(1e-5, 1e-11).is_ok());
    }

    #[test]
    fn rejects_negative_linear() {
        assert!(Tolerance::new(-1e-5, 1e-11).is_err());
    }

    #[test]
    fn rejects_negative_angular() {
        assert!(Tolerance::new(1e-5, -1e-11).is_err());
    }

    #[test]
    fn rejects_zero_linear() {
        assert!(Tolerance::new(0.0, 1e-11).is_err());
    }

    #[test]
    fn rejects_zero_angular() {
        assert!(Tolerance::new(1e-5, 0.0).is_err());
    }

    #[test]
    fn rejects_nan_linear() {
        assert!(Tolerance::new(f64::NAN, 1e-11).is_err());
    }

    #[test]
    fn rejects_nan_angular() {
        assert!(Tolerance::new(1e-5, f64::NAN).is_err());
    }

    #[test]
    fn rejects_infinite_linear() {
        assert!(Tolerance::new(f64::INFINITY, 1e-11).is_err());
    }

    #[test]
    fn rejects_infinite_angular() {
        assert!(Tolerance::new(1e-5, f64::INFINITY).is_err());
    }
}

mod defaults {
    use super::*;

    #[test]
    fn matches_parasolid_values() {
        let t = Tolerance::default();
        assert_eq!(t.linear(), 1e-5);
        assert_eq!(t.angular(), 1e-11);
    }

    #[test]
    fn equals_explicit_construction() {
        let t = Tolerance::new(1e-5, 1e-11).unwrap();
        assert_eq!(t.linear(), Tolerance::default().linear());
        assert_eq!(t.angular(), Tolerance::default().angular());
    }
}

mod is_zero {
    use super::*;

    #[test]
    fn true_at_exactly_zero() {
        let t = Tolerance::default();
        assert!(t.is_zero(0.0));
    }

    #[test]
    fn true_just_under_linear_tolerance() {
        let t = Tolerance::default();
        assert!(t.is_zero(t.linear() * 0.5));
    }

    #[test]
    fn false_exactly_at_linear_tolerance() {
        let t = Tolerance::default();
        assert!(!t.is_zero(t.linear()));
    }

    #[test]
    fn false_just_over_linear_tolerance() {
        let t = Tolerance::default();
        assert!(!t.is_zero(t.linear() * 1.5));
    }

    #[test]
    fn uses_absolute_value_for_negative_input() {
        let t = Tolerance::default();
        assert!(t.is_zero(-t.linear() * 0.5));
        assert!(!t.is_zero(-t.linear()));
        assert!(!t.is_zero(-t.linear() * 1.5));
    }
}

mod eq_within {
    use super::*;

    #[test]
    fn true_for_identical_values() {
        let t = Tolerance::default();
        assert!(t.eq_within(1.0, 1.0));
    }

    #[test]
    fn true_just_under_linear_tolerance() {
        let t = Tolerance::default();
        assert!(t.eq_within(1.0, 1.0 + t.linear() * 0.5));
    }

    #[test]
    fn false_exactly_at_linear_tolerance() {
        let t = Tolerance::default();
        assert!(!t.eq_within(1.0, 1.0 + t.linear()));
    }

    #[test]
    fn false_just_over_linear_tolerance() {
        let t = Tolerance::default();
        assert!(!t.eq_within(1.0, 1.0 + t.linear() * 1.5));
    }

    #[test]
    fn is_symmetric() {
        let t = Tolerance::default();
        let pairs = [
            (1.0, 1.0),
            (1.0, 1.0 + t.linear() * 0.5),
            (1.0, 1.0 + t.linear()),
            (1.0, 1.0 + t.linear() * 1.5),
            (-5.0, -5.0 + t.linear() * 0.5),
        ];
        for (a, b) in pairs {
            assert_eq!(t.eq_within(a, b), t.eq_within(b, a), "a={a}, b={b}");
        }
    }

    // Measured from zero, where the difference is exact. `1.0 + linear` is
    // rounded, and its difference from 1.0 comes back above the threshold.
    #[test]
    fn threshold_is_exclusive() {
        let t = Tolerance::default();
        for sign in [1.0, -1.0] {
            assert!(t.eq_within(0.0, sign * t.linear().next_down()));
            assert!(!t.eq_within(0.0, sign * t.linear()));
            assert!(!t.eq_within(0.0, sign * t.linear().next_up()));
        }
    }

    #[test]
    fn is_not_transitive() {
        // docs/design.md, "Validity rules that follow": if A~B and B~C but
        // A!~C, the chain is a real case eq_within must not paper over —
        // validate() needs its own explicit transitive check rather than
        // trusting pairwise eq_within. Three values, each hop just under
        // tolerance, whose total span exceeds it.
        let t = Tolerance::default();
        let a = 0.0;
        let b = t.linear() * 0.9;
        let c = t.linear() * 1.8;
        assert!(t.eq_within(a, b), "A and B should be within tolerance");
        assert!(t.eq_within(b, c), "B and C should be within tolerance");
        assert!(!t.eq_within(a, c), "A and C should NOT be within tolerance");
    }
}

mod is_parallel {
    use super::*;

    #[test]
    fn true_at_zero_angle() {
        let t = Tolerance::default();
        assert!(t.is_parallel(0.0));
    }

    #[test]
    fn true_just_under_angular_tolerance() {
        let t = Tolerance::default();
        assert!(t.is_parallel(t.angular() * 0.5));
    }

    #[test]
    fn false_exactly_at_angular_tolerance() {
        let t = Tolerance::default();
        assert!(!t.is_parallel(t.angular()));
    }

    #[test]
    fn false_just_over_angular_tolerance() {
        let t = Tolerance::default();
        assert!(!t.is_parallel(t.angular() * 1.5));
    }

    // Antiparallel: a direction and its reverse (angle == PI) count as
    // parallel too. docs/adr/before-initial-commit-2.md — for CAD purposes a line and
    // its reversed direction are the same line. Parasolid's angular
    // precision is the source of the tolerance value; the antiparallel
    // decision itself is ours.
    #[test]
    fn true_at_pi_angle() {
        let t = Tolerance::default();
        assert!(t.is_parallel(PI));
    }

    #[test]
    fn true_just_under_angular_tolerance_from_pi() {
        let t = Tolerance::default();
        assert!(t.is_parallel(PI - t.angular() * 0.5));
    }

    #[test]
    fn false_just_over_angular_tolerance_from_pi() {
        let t = Tolerance::default();
        assert!(!t.is_parallel(PI - t.angular() * 1.5));
    }

    // `PI - t.angular()` isn't exactly representable for the default
    // tolerance, so the recovered `|angle - PI|` is off by a couple of ULPs.
    // With a power of two it is exact, which pins the threshold itself.
    #[test]
    fn threshold_from_pi_is_exclusive() {
        let angular = 2.0_f64.powi(-36);
        let t = Tolerance::new(1e-5, angular).unwrap();
        let at = PI - angular;
        assert_eq!(PI - at, angular, "premise: the subtraction is exact");
        assert!(t.is_parallel(at.next_up()));
        assert!(!t.is_parallel(at));
        assert!(!t.is_parallel(at.next_down()));
    }

    // is_parallel assumes `angle` is already the angle between two
    // directions (e.g. via `atan2`, range `[-PI, PI]`) and does not
    // normalize values outside that range — a full turn is not silently
    // treated as parallel.
    #[test]
    fn does_not_wrap_a_full_turn() {
        let t = Tolerance::default();
        assert!(!t.is_parallel(2.0 * PI));
        assert!(!t.is_parallel(-2.0 * PI));
    }

    #[test]
    fn is_symmetric_under_sign_flip() {
        // Angle sign depends on which direction is measured from which; a
        // parallelism check must not depend on that arbitrary choice.
        let t = Tolerance::default();
        let angles = [
            0.0,
            t.angular() * 0.5,
            t.angular(),
            t.angular() * 1.5,
            PI - t.angular() * 0.5,
            PI,
        ];
        for angle in angles {
            assert_eq!(t.is_parallel(angle), t.is_parallel(-angle), "angle={angle}");
        }
    }
}

mod custom_tolerance {
    use super::*;

    #[test]
    fn looser_linear_tolerance_accepts_gap_default_rejects() {
        let default = Tolerance::default();
        let loose = Tolerance::new(1e-3, default.angular()).unwrap();
        let gap = 2e-4;
        assert!(!default.eq_within(0.0, gap));
        assert!(loose.eq_within(0.0, gap));
    }

    #[test]
    fn tighter_linear_tolerance_rejects_gap_default_accepts() {
        let default = Tolerance::default();
        let tight = Tolerance::new(1e-6, default.angular()).unwrap();
        let gap = 5e-6;
        assert!(default.eq_within(0.0, gap));
        assert!(!tight.eq_within(0.0, gap));
    }

    #[test]
    fn looser_angular_tolerance_accepts_angle_default_rejects() {
        let default = Tolerance::default();
        let loose = Tolerance::new(default.linear(), 1e-3).unwrap();
        let angle = 5e-4;
        assert!(!default.is_parallel(angle));
        assert!(loose.is_parallel(angle));
    }

    #[test]
    fn tighter_angular_tolerance_rejects_angle_default_accepts() {
        let default = Tolerance::default();
        let tight = Tolerance::new(default.linear(), 1e-13).unwrap();
        let angle = 5e-12;
        assert!(default.is_parallel(angle));
        assert!(!tight.is_parallel(angle));
    }
}

mod dynamic_range {
    use super::*;

    #[test]
    fn eq_within_correct_at_documented_model_extent() {
        // ~1 km at mm base units is the documented maximum model extent for
        // the default linear tolerance. The guard band should still be
        // intact here: just-under and just-over the tolerance must remain
        // distinguishable.
        let t = Tolerance::default();
        let x: f64 = 1e6;
        let just_under = x + t.linear() * 0.5;
        let just_over = x + t.linear() * 1.5;
        assert_ne!(
            x, just_under,
            "guard band should keep these distinct at 1km scale"
        );
        assert!(t.eq_within(x, just_under));
        assert_ne!(x, just_over);
        assert!(!t.eq_within(x, just_over));
    }

    #[test]
    fn eq_within_guard_band_exhausted_far_beyond_documented_range() {
        // At 1e12 mm, f64's ULP is wider than the linear tolerance, so two
        // values meant to be twice the tolerance apart round to the same
        // representable f64 and eq_within incorrectly reports them
        // coincident. This is the documented phase-1 failure mode the
        // dynamic-range section warns about, not a bug — it is why the
        // tolerance-to-size ratio is a bounded, documented constraint
        // rather than assumed to hold everywhere.
        let t = Tolerance::default();
        let x: f64 = 1e12;
        let y = x + t.linear() * 2.0;
        assert_eq!(x, y, "premise: guard band is exhausted at this magnitude");
        assert!(
            t.eq_within(x, y),
            "documented guard-band exhaustion: incorrectly reports coincidence"
        );
    }
}

mod nan_and_infinity {
    use super::*;

    // Comparisons are strict `<`; NaN is never `<` anything, so these
    // helpers return false rather than panicking or propagating NaN. Pinned
    // here so the behaviour is a documented choice, not an accident a
    // caller discovers later.

    #[test]
    fn is_zero_false_for_nan() {
        let t = Tolerance::default();
        assert!(!t.is_zero(f64::NAN));
    }

    #[test]
    fn is_zero_false_for_infinity() {
        let t = Tolerance::default();
        assert!(!t.is_zero(f64::INFINITY));
        assert!(!t.is_zero(f64::NEG_INFINITY));
    }

    #[test]
    fn eq_within_false_when_either_side_is_nan() {
        let t = Tolerance::default();
        assert!(!t.eq_within(f64::NAN, 1.0));
        assert!(!t.eq_within(1.0, f64::NAN));
        assert!(!t.eq_within(f64::NAN, f64::NAN));
    }

    #[test]
    fn eq_within_false_for_two_infinities() {
        // INFINITY - INFINITY is NaN, so even two equal infinities are not
        // reported as within tolerance — pinned as the intended behaviour
        // rather than a bug to fix silently later.
        let t = Tolerance::default();
        assert!(!t.eq_within(f64::INFINITY, f64::INFINITY));
    }

    #[test]
    fn is_parallel_false_for_nan() {
        let t = Tolerance::default();
        assert!(!t.is_parallel(f64::NAN));
    }

    #[test]
    fn is_parallel_false_for_infinity() {
        let t = Tolerance::default();
        assert!(!t.is_parallel(f64::INFINITY));
        assert!(!t.is_parallel(f64::NEG_INFINITY));
    }
}
