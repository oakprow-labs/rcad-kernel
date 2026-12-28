//! S8a-1 boundaries of `SignedArea`, a second set beside
//! `signed_area_boundaries.rs`: the strict threshold of `winding()`, NaN and
//! infinity, degenerate corner lists, repeated corners, the exact height at
//! which a sliver is first certified, corners near overflow and corners that
//! are subnormal, and `plus` at overflow.
//!
//! Written before the implementation (spec: S8 section 1.1, 2.1, 3).
//!
//! The threshold is strict, as in `orient2d`'s filter: `winding()` is `Some`
//! only when `|value| > bound`; `value == bound` gives `None`. Two points the
//! spec leaves open are tested only for what is certain:
//! - An infinite value with a finite bound: section 1.1 says `|value| > bound`
//!   gives `Some`, section 3 says any infinite value gives `None`. Either is
//!   safe; the test requires only that the sign is never wrong.
//! - A negative bound is not made by any rule of the spec; that `winding()`
//!   refuses one is tested in `signed_area_boundaries.rs`.

use Winding::{Clockwise, CounterClockwise};
use rcad_geometry::{Point2, SignedArea, Winding};

const ETA: f64 = 5e-324; // 2^-1074, the smallest positive subnormal

fn p(u: f64, v: f64) -> Point2 {
    Point2::new(u, v)
}

/// The sign is right, or the area refuses: never the opposite sign.
fn right_or_none(area: SignedArea, expected: Winding, what: &str) {
    match area.winding() {
        None => {}
        Some(w) => assert_eq!(w, expected, "{what}: wrong sign, {area:?}"),
    }
}

// --- the strict threshold -----------------------------------------------------

fn threshold_values() -> [f64; 6] {
    [1e-300, 1.0, 1e300, f64::MIN_POSITIVE, ETA, f64::MAX]
}

/// `value = b` with `bound = b` is not certified: `<=` refuses.
#[test]
fn value_equal_to_bound_is_none() {
    for b in threshold_values() {
        assert_eq!(SignedArea::new(b, b).winding(), None, "b = {b:e}");
        assert_eq!(SignedArea::new(-b, b).winding(), None, "b = {b:e}");
    }
}

/// One ulp above the bound is certified, with the sign of the value.
#[test]
fn value_one_ulp_above_bound_is_certified() {
    for b in threshold_values() {
        let up = b.next_up();
        if up.is_infinite() {
            // f64::MAX: the next value up is infinite; see the infinite tests.
            continue;
        }
        assert_eq!(
            SignedArea::new(up, b).winding(),
            Some(CounterClockwise),
            "b = {b:e}"
        );
        assert_eq!(
            SignedArea::new(-up, b).winding(),
            Some(Clockwise),
            "b = {b:e}"
        );
    }
}

/// One ulp below the bound is not certified, either sign.
#[test]
fn value_one_ulp_below_bound_is_none() {
    for b in threshold_values() {
        let down = b.next_down();
        assert_eq!(SignedArea::new(down, b).winding(), None, "b = {b:e}");
        assert_eq!(SignedArea::new(-down, b).winding(), None, "b = {b:e}");
    }
}

/// The largest bound: only an infinite value can exceed it, and then the sign
/// is never wrong.
#[test]
fn bound_f64_max_is_exceeded_only_by_infinity() {
    assert_eq!(SignedArea::new(f64::MAX, f64::MAX).winding(), None);
    right_or_none(
        SignedArea::new(f64::INFINITY, f64::MAX),
        CounterClockwise,
        "+inf vs MAX",
    );
    right_or_none(
        SignedArea::new(f64::NEG_INFINITY, f64::MAX),
        Clockwise,
        "-inf vs MAX",
    );
}

/// Bound 0: `value > 0` certifies; 0 and -0.0 do not (`0 <= 0`); the
/// smallest subnormal does.
#[test]
fn bound_zero_certifies_any_nonzero_value() {
    assert_eq!(SignedArea::new(0.0, 0.0).winding(), None);
    assert_eq!(SignedArea::new(-0.0, 0.0).winding(), None);
    assert_eq!(SignedArea::new(0.0, -0.0).winding(), None);
    assert_eq!(SignedArea::new(ETA, 0.0).winding(), Some(CounterClockwise));
    assert_eq!(SignedArea::new(-ETA, 0.0).winding(), Some(Clockwise));
    assert_eq!(
        SignedArea::new(f64::MIN_POSITIVE, 0.0).winding(),
        Some(CounterClockwise)
    );
    assert_eq!(SignedArea::new(-f64::MAX, 0.0).winding(), Some(Clockwise));
}

#[test]
fn zero_is_none() {
    assert_eq!(SignedArea::ZERO.winding(), None);
    assert_eq!(SignedArea::ZERO.value(), 0.0);
    assert_eq!(SignedArea::ZERO.bound(), 0.0);
}

// --- NaN and infinity -----------------------------------------------------------

#[test]
fn nan_value_is_none() {
    for b in [0.0, 1e-300, 1.0, f64::MAX, f64::INFINITY] {
        assert_eq!(SignedArea::new(f64::NAN, b).winding(), None, "bound {b:e}");
    }
}

#[test]
fn nan_bound_is_none() {
    for v in [
        0.0,
        ETA,
        1.0,
        -1.0,
        f64::MAX,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ] {
        assert_eq!(SignedArea::new(v, f64::NAN).winding(), None, "value {v:e}");
    }
    assert_eq!(SignedArea::new(f64::NAN, f64::NAN).winding(), None);
}

#[test]
fn infinite_bound_is_none() {
    for v in [
        0.0,
        1.0,
        -1.0,
        f64::MAX,
        -f64::MAX,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ] {
        assert_eq!(
            SignedArea::new(v, f64::INFINITY).winding(),
            None,
            "value {v:e}"
        );
    }
}

/// Infinite value, finite bound: never the wrong sign (see the module note).
#[test]
fn infinite_value_with_finite_bound_never_has_the_wrong_sign() {
    for b in [0.0, ETA, 1.0, 1e300, f64::MAX] {
        right_or_none(
            SignedArea::new(f64::INFINITY, b),
            CounterClockwise,
            "+inf, finite bound",
        );
        right_or_none(
            SignedArea::new(f64::NEG_INFINITY, b),
            Clockwise,
            "-inf, finite bound",
        );
    }
}

#[test]
fn accessors_return_what_new_was_given() {
    let a = SignedArea::new(-3.5, 0.25);
    assert_eq!(a.value(), -3.5);
    assert_eq!(a.bound(), 0.25);
    assert!(SignedArea::new(f64::NAN, 1.0).value().is_nan());
    assert!(SignedArea::new(1.0, f64::NAN).bound().is_nan());
}

#[test]
fn reversed_negates_the_value_and_keeps_the_bound() {
    for b in threshold_values() {
        for v in [b, b.next_up(), b.next_down(), 0.0] {
            let a = SignedArea::new(v, b);
            let r = a.reversed();
            assert_eq!(r.value(), -v, "v = {v:e}, b = {b:e}");
            assert_eq!(r.bound().to_bits(), b.to_bits());
            assert_eq!(r.reversed().value(), v);
            // The threshold is symmetric.
            match (a.winding(), r.winding()) {
                (None, None) => {}
                (Some(CounterClockwise), Some(Clockwise)) => {}
                (Some(Clockwise), Some(CounterClockwise)) => {}
                other => panic!("v = {v:e}, b = {b:e}: {other:?}"),
            }
        }
    }
}

// --- polygon: too few corners and collinear corners ------------------------------

fn assert_no_area(area: SignedArea, what: &str) {
    assert_eq!(area.value(), 0.0, "{what}");
    assert_eq!(area.winding(), None, "{what}");
    assert!(
        area.bound() >= 0.0 && area.bound().is_finite(),
        "{what}: {area:?}"
    );
}

#[test]
fn polygon_of_zero_one_and_two_corners_has_no_area() {
    assert_no_area(SignedArea::polygon(&[]), "0 corners");
    assert_no_area(SignedArea::polygon(&[p(3.0, 4.0)]), "1 corner");
    assert_no_area(
        SignedArea::polygon(&[p(0.1, 0.2), p(5.5, -7.25)]),
        "2 corners",
    );
    assert_no_area(
        SignedArea::polygon(&[p(1.0, 1.0), p(1.0, 1.0)]),
        "2 equal corners",
    );
    assert_no_area(
        SignedArea::polygon(&[p(-1e300, -1e300), p(1e300, 1e300)]),
        "2 far corners",
    );
}

#[test]
fn polygon_of_three_collinear_corners_is_none() {
    let exact = SignedArea::polygon(&[p(0.0, 0.0), p(1.0, 0.0), p(2.0, 0.0)]);
    assert_eq!(exact.value(), 0.0);
    assert_eq!(exact.winding(), None);
    for corners in [
        [p(0.0, 0.0), p(1.0, 1.0), p(2.0, 2.0)],
        [p(2.0, 2.0), p(1.0, 1.0), p(0.0, 0.0)],
        // Not dyadic: the rounded value may be nonzero, the bound must cover it.
        [p(0.1, 0.1), p(0.2, 0.2), p(0.3, 0.3)],
        [p(0.1, 0.3), p(0.2, 0.6), p(0.7, 2.1)],
        [p(-1e154, 1e154), p(0.0, 0.0), p(1e154, -1e154)],
        [p(1e-300, 1e-300), p(2e-300, 2e-300), p(3e-300, 3e-300)],
        [p(0.0, 0.0), p(1e-9, 1e-9), p(1e9, 1e9)],
    ] {
        let a = SignedArea::polygon(&corners);
        assert_eq!(a.winding(), None, "{corners:?}: {a:?}");
    }
}

// --- polygon: repeated corners ------------------------------------------------------

/// Repeating a corner adds exact zero terms to the sum, so the value is the
/// same bit for bit.
#[test]
fn repeated_corners_add_nothing() {
    let base = [p(0.1, 0.2), p(3.3, 0.7), p(2.9, 5.1), p(-1.3, 4.4)];
    let plain = SignedArea::polygon(&base);
    assert_eq!(plain.winding(), Some(CounterClockwise));
    for i in 0..base.len() {
        let mut repeated = base.to_vec();
        repeated.insert(i, base[i]);
        let a = SignedArea::polygon(&repeated);
        assert_eq!(
            a.value().to_bits(),
            plain.value().to_bits(),
            "repeat corner {i}"
        );
        assert_eq!(a.winding(), Some(CounterClockwise), "repeat corner {i}");
    }
    let doubled: Vec<Point2> = base.iter().flat_map(|&c| [c, c]).collect();
    assert_eq!(
        SignedArea::polygon(&doubled).value().to_bits(),
        plain.value().to_bits()
    );
    let mut closed = base.to_vec();
    closed.push(base[0]);
    assert_eq!(
        SignedArea::polygon(&closed).value().to_bits(),
        plain.value().to_bits()
    );
    // The same polygon traversed the other way is the exact negative.
    let mut rev = base.to_vec();
    rev.reverse();
    let r = SignedArea::polygon(&rev);
    assert_eq!(r.value(), -plain.value());
    assert_eq!(r.winding(), Some(Clockwise));
}

#[test]
fn a_corner_repeated_many_times_has_no_area() {
    assert_no_area(SignedArea::polygon(&[p(0.3, 0.7); 5]), "5 equal corners");
}

// --- polygon: where a sliver is first certified -----------------------------------------

/// The sliver `(0,0), (s,0), (s/2, h)` has exact area `s h / 2`. Bisect over
/// the bit pattern of `h` for the adjacent pair `h_lo < h_hi` where
/// `winding()` goes from `None` to `Some`.
fn flip_height(scale: f64, sign: f64) -> (f64, f64) {
    let area =
        |h: f64| SignedArea::polygon(&[p(0.0, 0.0), p(scale, 0.0), p(scale / 2.0, sign * h)]);
    let mut lo = 0.0f64.to_bits(); // h = 0: collinear, must be None
    let mut hi = 1.0f64.to_bits(); // h = 1: must be certified
    assert_eq!(area(f64::from_bits(lo)).winding(), None, "h = 0");
    assert!(area(f64::from_bits(hi)).winding().is_some(), "h = 1");
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        if area(f64::from_bits(mid)).winding().is_some() {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    (f64::from_bits(lo), f64::from_bits(hi))
}

#[test]
fn a_sliver_flips_from_none_to_certified_at_adjacent_heights() {
    for scale in [1.0, 2.0f64.powi(-100), 2.0f64.powi(100), 2.0f64.powi(-500)] {
        let (h_lo, h_hi) = flip_height(scale, 1.0);
        let corners = |h: f64| [p(0.0, 0.0), p(scale, 0.0), p(scale / 2.0, h)];
        assert_eq!(h_hi, h_lo.next_up(), "scale {scale:e}: not adjacent");
        assert_eq!(
            SignedArea::polygon(&corners(h_lo)).winding(),
            None,
            "scale {scale:e}, h_lo {h_lo:e}"
        );
        assert_eq!(
            SignedArea::polygon(&corners(h_hi)).winding(),
            Some(CounterClockwise),
            "scale {scale:e}, h_hi {h_hi:e}"
        );
        // The mirror image flips at the same height with the sign reversed.
        let (m_lo, m_hi) = flip_height(scale, -1.0);
        assert_eq!(
            (m_lo, m_hi),
            (h_lo, h_hi),
            "scale {scale:e}: mirror flips elsewhere"
        );
        assert_eq!(
            SignedArea::polygon(&[p(0.0, 0.0), p(scale, 0.0), p(scale / 2.0, -h_hi)]).winding(),
            Some(Clockwise)
        );
        assert_eq!(
            SignedArea::polygon(&[p(0.0, 0.0), p(scale, 0.0), p(scale / 2.0, -h_lo)]).winding(),
            None
        );
    }
}

/// The flip is a single step: heights each side of it agree with it.
#[test]
fn a_sliver_has_one_flip_not_a_ragged_edge() {
    let (h_lo, h_hi) = flip_height(1.0, 1.0);
    let area = |h: f64| SignedArea::polygon(&[p(0.0, 0.0), p(1.0, 0.0), p(0.5, h)]);
    let (mut below, mut above) = (h_lo, h_hi);
    for _ in 0..64 {
        below = below.next_down().max(0.0);
        above = above.next_up();
        assert_eq!(area(below).winding(), None, "h = {below:e}");
        assert_eq!(
            area(above).winding(),
            Some(CounterClockwise),
            "h = {above:e}"
        );
    }
    // The bound's absolute term is a few smallest subnormals, so the flip is
    // far below the normal range for a unit sliver.
    assert!(h_hi > 0.0 && h_hi < 1e-300, "flip at {h_hi:e}");
}

// --- polygon: near overflow --------------------------------------------------------------

/// Triangles and squares with legs `s` near overflow: the sign is right or
/// the area refuses, and nothing panics.
#[test]
fn corners_near_overflow_give_the_right_sign_or_none() {
    for s in [1e153, 1e154, 1e155, 1e156, f64::MAX / 2.0, f64::MAX] {
        let ccw = [p(0.0, 0.0), p(s, 0.0), p(0.0, s)];
        let cw = [p(0.0, 0.0), p(0.0, s), p(s, 0.0)];
        right_or_none(SignedArea::polygon(&ccw), CounterClockwise, "ccw");
        right_or_none(SignedArea::polygon(&cw), Clockwise, "cw");
        let big_ccw = [p(-s, -s), p(s, -s), p(s, s), p(-s, s)];
        let mut big_cw = big_ccw;
        big_cw.reverse();
        right_or_none(SignedArea::polygon(&big_ccw), CounterClockwise, "square");
        right_or_none(SignedArea::polygon(&big_cw), Clockwise, "square cw");
        let shifted = [p(s, s), p(s, s / 2.0), p(s / 2.0, s)];
        right_or_none(SignedArea::polygon(&shifted), Clockwise, "shifted");
        // A non-finite result is a refusal, never a certificate.
        let a = SignedArea::polygon(&ccw);
        if !a.value().is_finite() || !a.bound().is_finite() {
            assert_eq!(a.winding(), None, "s = {s:e}: {a:?}");
        }
    }
}

/// 1e154 squared fits (1e308), 1e155 squared does not: neither may be
/// misjudged, and a non-finite area refuses.
#[test]
fn the_1e154_and_1e155_triangles_are_never_misjudged() {
    let t154 = SignedArea::polygon(&[p(0.0, 0.0), p(1e154, 0.0), p(0.0, 1e154)]);
    right_or_none(t154, CounterClockwise, "1e154");
    let t155 = SignedArea::polygon(&[p(0.0, 0.0), p(1e155, 0.0), p(0.0, 1e155)]);
    right_or_none(t155, CounterClockwise, "1e155");
    if !t155.value().is_finite() || !t155.bound().is_finite() {
        assert_eq!(t155.winding(), None, "{t155:?}");
    }
}

// --- polygon: subnormal corners --------------------------------------------------------------

#[test]
fn subnormal_corners_give_the_right_sign_or_none() {
    for k in [1u64, 2, 3, 1 << 10, 1 << 30, (1 << 52) - 1] {
        let s = ETA * k as f64; // exact multiple of 2^-1074
        let ccw = [p(0.0, 0.0), p(s, 0.0), p(0.0, s)];
        let cw = [p(0.0, 0.0), p(0.0, s), p(s, 0.0)];
        right_or_none(SignedArea::polygon(&ccw), CounterClockwise, "ccw");
        right_or_none(SignedArea::polygon(&cw), Clockwise, "cw");
        let sliver = [p(0.0, 0.0), p(1.0, 0.0), p(0.5, s)];
        right_or_none(SignedArea::polygon(&sliver), CounterClockwise, "sliver");
        // The square product underflows to 0; the bound is not 0, so a
        // zero value there cannot be certified.
        let a = SignedArea::polygon(&ccw);
        if a.value() == 0.0 {
            assert_eq!(a.winding(), None, "k = {k}");
        }
    }
    let t = SignedArea::polygon(&[p(0.0, 0.0), p(ETA, 0.0), p(0.0, ETA)]);
    assert_eq!(t.winding(), None, "2^-2149 underflows to 0: not certified");
}

// --- plus ----------------------------------------------------------------------------------------

#[test]
fn plus_of_zero_and_zero_is_zero() {
    assert_eq!(SignedArea::ZERO.plus(SignedArea::ZERO), SignedArea::ZERO);
    assert_eq!(SignedArea::ZERO.plus(SignedArea::ZERO).winding(), None);
}

/// Adding zero keeps the value, and the bound grows by at most the rounding
/// term, about `2.5 * 2^-53 = 2.8e-16` here.
#[test]
fn plus_zero_keeps_the_value() {
    let a = SignedArea::new(2.5, 1e-10);
    for sum in [a.plus(SignedArea::ZERO), SignedArea::ZERO.plus(a)] {
        assert_eq!(sum.value(), 2.5);
        assert!(sum.bound() >= 1e-10 && sum.bound() < 1e-10 + 1e-15);
        assert_eq!(sum.winding(), Some(CounterClockwise));
    }
}

/// Overflow to infinity is a refusal.
#[test]
fn plus_that_overflows_is_none() {
    let big = SignedArea::new(f64::MAX, 0.0);
    let sum = big.plus(big);
    assert!(!sum.value().is_finite() || !sum.bound().is_finite());
    assert_eq!(sum.winding(), None, "{sum:?}");
    let neg = big.reversed().plus(big.reversed());
    assert_eq!(neg.winding(), None, "{neg:?}");
    let wide = SignedArea::new(1.0, f64::MAX);
    assert_eq!(wide.plus(wide).winding(), None);
    let nan = SignedArea::new(f64::INFINITY, 1.0).plus(SignedArea::new(f64::NEG_INFINITY, 1.0));
    assert_eq!(nan.winding(), None);
}

/// The bound of a sum is at least the sum of the bounds, and a sum that
/// cancels exactly is refused.
#[test]
fn plus_adds_bounds_and_cancellation_is_none() {
    let a = SignedArea::new(1.0, 0.125);
    let b = SignedArea::new(-1.0, 0.25);
    let s = a.plus(b);
    assert_eq!(s.value(), 0.0);
    assert!(s.bound() >= 0.375, "{s:?}");
    assert_eq!(s.winding(), None);
}
