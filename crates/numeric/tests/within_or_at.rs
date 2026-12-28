//! `within_or_at`: two points are within the linear tolerance, or exactly at
//! it. It is the non-strict partner of `coincident`, which refuses exactly at
//! the tolerance. Design.md wants geometry kept MORE than 100x apart, so
//! "exactly 100x" must be decidable as its own case.
//!
//! The oracle is arithmetic on integers: a Pythagorean quadruple
//! `a^2 + b^2 + c^2 = d^2` scaled by a power of two is a pair of points whose
//! distance is exactly `d` times the scale, with every coordinate exact in
//! `f64`. The tolerance is then set to that distance, one ulp under it and one
//! ulp over it.

use rcad_numeric::{Tolerance, coincident, within_or_at};

fn tol(linear: f64) -> Tolerance {
    Tolerance::new(linear, 1e-11).unwrap()
}

const ORIGIN: [f64; 3] = [0.0, 0.0, 0.0];

// A 3-4-5 triangle with a tolerance of 5: exactly at it is within, one ulp
// under the tolerance is not, and `coincident` still says apart at 5.
#[test]
fn exactly_at_the_tolerance_is_within() {
    let corner = [3.0, 4.0, 0.0];
    assert_eq!(within_or_at(ORIGIN, corner, tol(5.0)), Some(true));
    assert_eq!(coincident(ORIGIN, corner, tol(5.0)), Some(false));
}

#[test]
fn one_ulp_under_the_tolerance_is_not_within() {
    let corner = [3.0, 4.0, 0.0];
    assert_eq!(
        within_or_at(ORIGIN, corner, tol(5.0f64.next_down())),
        Some(false)
    );
    assert_eq!(
        within_or_at(ORIGIN, corner, tol(5.0f64.next_up())),
        Some(true)
    );
}

// The point one ulp past the 3-4-5 corner is over the tolerance of 5 by an
// amount that f64 rounds away: sqrt(9 + 16.000000000000004) is 5.0 in f64.
#[test]
fn a_point_one_ulp_over_is_not_within() {
    let five = tol(5.0);
    assert_eq!(
        within_or_at(ORIGIN, [3.0, 4.0f64.next_up(), 0.0], five),
        Some(false)
    );
    assert_eq!(
        within_or_at(ORIGIN, [3.0, 4.0f64.next_down(), 0.0], five),
        Some(true)
    );
    assert_eq!(
        within_or_at(ORIGIN, [3.0f64.next_up(), 4.0, 0.0], five),
        Some(false)
    );
}

// The 100x case that the guard band turns on: (60, 80) is exactly 100 away
// from the origin.
#[test]
fn a_hundred_is_within_and_one_ulp_over_is_not() {
    let hundred = tol(100.0);
    assert_eq!(within_or_at(ORIGIN, [60.0, 80.0, 0.0], hundred), Some(true));
    assert_eq!(
        within_or_at(ORIGIN, [60.0, 80.0f64.next_up(), 0.0], hundred),
        Some(false)
    );
    assert_eq!(
        within_or_at(ORIGIN, [60.0, 80.0f64.next_down(), 0.0], hundred),
        Some(true)
    );
}

// All three axes: 2-3-6-7 and 1-4-8-9.
#[test]
fn three_axes_at_the_tolerance() {
    assert_eq!(within_or_at(ORIGIN, [2.0, 3.0, 6.0], tol(7.0)), Some(true));
    assert_eq!(
        within_or_at(ORIGIN, [2.0, 3.0, 6.0], tol(7.0f64.next_down())),
        Some(false)
    );
    assert_eq!(within_or_at(ORIGIN, [1.0, -4.0, 8.0], tol(9.0)), Some(true));
    assert_eq!(
        within_or_at(ORIGIN, [1.0, -4.0, 8.0f64.next_up()], tol(9.0)),
        Some(false)
    );
}

/// Every `(a, b, c, d)` up to 40 with `a^2 + b^2 + c^2 = d^2`, `a <= b <= c`.
fn quadruples() -> Vec<[u32; 4]> {
    let mut all = Vec::new();
    for a in 0..=40u32 {
        for b in a..=40 {
            for c in b..=40 {
                let sum = a * a + b * b + c * c;
                let d = f64::from(sum).sqrt().round() as u32;
                if d > 0 && d * d == sum {
                    all.push([a, b, c, d]);
                }
            }
        }
    }
    all
}

// The sweep: every quadruple, at scales from 2^-40 to 2^400 (the last two make
// squares overflow or underflow, so they run the exact stage), from an offset
// origin, with the signs of the gaps mixed.
#[test]
fn every_pythagorean_quadruple_is_decided_exactly() {
    let all = quadruples();
    assert!(all.len() > 40, "{}", all.len());
    for &exponent in &[-400, -40, 0, 40, 400] {
        let scale = 2.0f64.powi(exponent);
        for &[a, b, c, d] in &all {
            let at = f64::from(d) * scale;
            let base = [3.0 * scale, -5.0 * scale, 7.0 * scale];
            let moved = |x: u32, y: u32, z: u32| {
                [
                    base[0] - f64::from(x) * scale,
                    base[1] + f64::from(y) * scale,
                    base[2] - f64::from(z) * scale,
                ]
            };
            let q = moved(a, b, c);
            let label = format!("({a}, {b}, {c}) {d} at 2^{exponent}");
            assert_eq!(within_or_at(base, q, tol(at)), Some(true), "{label}");
            assert_eq!(within_or_at(q, base, tol(at)), Some(true), "{label}");
            assert_eq!(coincident(base, q, tol(at)), Some(false), "{label}");
            assert_eq!(
                within_or_at(base, q, tol(at.next_down())),
                Some(false),
                "{label}"
            );
            assert_eq!(
                within_or_at(base, q, tol(at.next_up())),
                Some(true),
                "{label}"
            );
        }
    }
}

// Away from the boundary the answer is that of `coincident`.
#[test]
fn off_the_boundary_it_agrees_with_coincident() {
    let t = Tolerance::default();
    for gap in [0.0, 1e-9, 9e-6, 1.1e-5, 1e-3, 1.0] {
        let q = [gap, 0.0, 0.0];
        assert_eq!(
            within_or_at(ORIGIN, q, t),
            coincident(ORIGIN, q, t),
            "{gap}"
        );
    }
}

#[test]
fn it_is_symmetric_and_reflexive() {
    let t = Tolerance::default();
    let (p, q) = ([1.0, 2.0, 3.0], [1.0 + 4e-6, 2.0 - 3e-6, 3.0]);
    assert_eq!(within_or_at(p, q, t), within_or_at(q, p, t));
    for p in [ORIGIN, [f64::MAX, -f64::MAX, 0.0], [5e-324, 0.0, -0.0]] {
        assert_eq!(within_or_at(p, p, t), Some(true));
    }
}

#[test]
fn no_answer_for_non_finite_input() {
    let t = Tolerance::default();
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(within_or_at([bad, 0.0, 0.0], ORIGIN, t), None);
        assert_eq!(within_or_at(ORIGIN, [0.0, 0.0, bad], t), None);
    }
}

// Gaps too large for an f64 are far over any tolerance.
#[test]
fn the_extremes_of_the_range() {
    let t = Tolerance::default();
    let max = f64::MAX;
    assert_eq!(
        within_or_at([-max, 0.0, 0.0], [max, 0.0, 0.0], t),
        Some(false)
    );
    let tiny = f64::from_bits(1);
    assert_eq!(within_or_at(ORIGIN, [tiny, tiny, tiny], t), Some(true));
}
