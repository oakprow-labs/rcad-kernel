//! The zeros of `a1 cos t + b1 sin t + a2 cos 2t + b2 sin 2t` where it changes
//! sign: the stationary points of a squared distance along a conic.
//!
//! With `z = tan(tau / 2)` and `t = turn + tau` the sum is a polynomial of
//! degree 4 in `z` over `(1 + z^2)^2`, whose leading coefficient is the value
//! at `tau = PI`. The turn is chosen so that this is where the sum is
//! largest, which keeps every root at a modest `z`. Between the zeros of a
//! polynomial's slope it has at most one zero, so the real roots of the
//! quartic are found from those of its slope, and so on down to a line.

use std::f64::consts::PI;

/// The angles, in `(turn - PI, turn + PI)` for a turn of the function's own
/// choosing, where the sum changes sign. None if it is zero everywhere.
pub(super) fn zeros(a1: f64, b1: f64, a2: f64, b2: f64) -> Vec<f64> {
    let sum = |t: f64| a1 * t.cos() + b1 * t.sin() + a2 * (2.0 * t).cos() + b2 * (2.0 * t).sin();
    let samples = 16;
    let mut largest = (0.0, 0.0);
    for i in 0..samples {
        let t = 2.0 * PI * i as f64 / samples as f64;
        if sum(t).abs() > largest.0 {
            largest = (sum(t).abs(), t);
        }
    }
    if largest.0 == 0.0 {
        return Vec::new();
    }
    let turn = largest.1 - PI;
    let rotated = |k: f64, cos: f64, sin: f64| {
        let (s, c) = (k * turn).sin_cos();
        (cos * c + sin * s, sin * c - cos * s)
    };
    let (p1, q1) = rotated(1.0, a1, b1);
    let (p2, q2) = rotated(2.0, a2, b2);
    let quartic = [
        p1 + p2,
        2.0 * q1 + 4.0 * q2,
        -6.0 * p2,
        2.0 * q1 - 4.0 * q2,
        p2 - p1,
    ];
    real_roots(&quartic)
        .into_iter()
        .map(|z| turn + 2.0 * z.atan())
        .collect()
}

/// The roots, in order, where the polynomial with coefficients `c`, lowest
/// power first, changes sign.
fn real_roots(c: &[f64]) -> Vec<f64> {
    let Some(degree) = c.iter().rposition(|&x| x != 0.0) else {
        return Vec::new();
    };
    let c = &c[..=degree];
    match degree {
        0 => return Vec::new(),
        1 => return vec![-c[0] / c[1]],
        _ => {}
    }
    let largest = c[..degree].iter().fold(0.0, |m: f64, x| m.max(x.abs()));
    let bound = 1.0 + largest / c[degree].abs();
    let slope: Vec<f64> = c
        .iter()
        .zip(0..)
        .skip(1)
        .map(|(x, i)| x * i as f64)
        .collect();
    let mut cuts = vec![-bound];
    cuts.extend(real_roots(&slope));
    cuts.push(bound);
    let value = |z: f64| c.iter().rev().fold(0.0, |sum, x| sum * z + x);
    sign_changes(&value, &cuts)
}

/// Where `f`, monotone between neighbours of `cuts`, changes sign. A cut where
/// `f` is exactly zero has no sign and is passed over: the change, if there is
/// one, is between the cuts on either side of it.
pub(super) fn sign_changes(f: &impl Fn(f64) -> f64, cuts: &[f64]) -> Vec<f64> {
    let signed: Vec<f64> = cuts.iter().copied().filter(|&t| f(t) != 0.0).collect();
    signed
        .windows(2)
        .filter_map(|ends| bisect(f, ends[0], ends[1]))
        .collect()
}

/// The point between `low` and `high` where `f` changes sign, if it has
/// opposite signs at the two.
fn bisect(f: &impl Fn(f64) -> f64, low: f64, high: f64) -> Option<f64> {
    let (mut low, mut high) = (low, high);
    let rising = match (f(low), f(high)) {
        (a, b) if a < 0.0 && b > 0.0 => true,
        (a, b) if a > 0.0 && b < 0.0 => false,
        _ => return None,
    };
    for _ in 0..200 {
        let mid = 0.5 * (low + high);
        if mid == low || mid == high {
            break;
        }
        if (f(mid) > 0.0) == rising {
            high = mid;
        } else {
            low = mid;
        }
    }
    Some(0.5 * (low + high))
}
