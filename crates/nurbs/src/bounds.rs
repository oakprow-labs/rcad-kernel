//! Bounds on the derivatives of a spline curve, from its control points alone.
//!
//! The curve is `C = c + A / W`, for any fixed point `c`, with
//! `A = sum N_i w_i (P_i - c)` and `W = sum N_i w_i` polynomial on each span.
//! Differencing the control points of `A` and `W` gives those of their
//! derivatives (The NURBS Book, ch. 3.3). A polynomial spline is an average of
//! its control points, so the longest one bounds it over the whole domain, on
//! both sides of a break.
//!
//! From `A = W (C - c)` by Leibniz's rule (ch. 4.3),
//! `C^(k) = (A^(k) - sum_{i=1..k} binom(k, i) W^(i) (C - c)^(k-i)) / W`.
//! With `a_k` and `omega_k` the longest control points of `A^(k)` and `W^(k)`,
//! and `w_min` the smallest weight, which `W` is never below,
//! `b_k = (a_k + sum_{i=1..k} binom(k, i) omega_i b_(k-i)) / w_min`
//! is at least `|C^(k)|`. It starts from `b_0`, the largest `|P_i - c|`.
//!
//! The choice of `c` changes only how tight the bounds are. The middle of the
//! box of the control points keeps `b_0` small, and makes the bounds the same
//! wherever the curve is.

use crate::shared::{Coords, Core};
use crate::surface::BINOMIAL;
use crate::{KnotVector, NurbsCurve, NurbsCurve2, NurbsError};

/// One more than the highest order bounded: how many there are, with 0.
const ORDERS: usize = 5;

/// The control points of `A` and `W` as above, with every weight divided by the
/// largest.
struct Homogeneous<const N: usize> {
    a: Vec<[f64; N]>,
    w: Vec<[f64; 1]>,
    /// The smallest of `w`. The largest is 1, as is each where they are equal.
    smallest: f64,
    /// `b_0`: the largest distance of a control point from `c`.
    radius: f64,
    /// The largest distance of a control point from the origin.
    position: f64,
}

impl<const N: usize> Homogeneous<N> {
    fn new<P: Coords<N>>(points: &[P], weights: &[f64]) -> Result<Self, NurbsError> {
        let mut a: Vec<[f64; N]> = points.iter().map(|p| p.to_array()).collect();
        let position = longest(&a)?;
        let centre = box_centre(&a);
        for point in &mut a {
            for c in 0..N {
                point[c] -= centre[c];
            }
        }
        let radius = longest(&a)?;

        let largest = weights.iter().fold(0.0, |m: f64, &w| m.max(w));
        let w: Vec<[f64; 1]> = weights.iter().map(|w| [w / largest]).collect();
        let smallest = w.iter().fold(1.0, |m: f64, &[w]| m.min(w));
        for (point, &[w]) in a.iter_mut().zip(&w) {
            *point = point.map(|x| w * x);
        }
        Ok(Self {
            a,
            w,
            smallest,
            radius,
            position,
        })
    }
}

impl<P: Coords<N>, const N: usize> Core<P, N> {
    fn derivative_bounds(&self) -> Result<[f64; ORDERS], NurbsError> {
        let Homogeneous {
            mut a,
            mut w,
            smallest,
            radius,
            position,
        } = Homogeneous::new(self.points(), self.weights())?;
        if radius == 0.0 {
            // The curve is one point, even where a weight is rounded to 0.
            return Ok([position, 0.0, 0.0, 0.0, 0.0]);
        }

        let mut b = [radius, 0.0, 0.0, 0.0, 0.0];
        let mut omega = [0.0; ORDERS];
        for k in 1..ORDERS {
            differentiate(self.knots(), &mut a, 1, k);
            differentiate(self.knots(), &mut w, 1, k);
            omega[k] = longest(&w)?;
            let mut sum = longest(&a)?;
            for i in 1..=k {
                sum += BINOMIAL[k][i] * omega[i] * b[k - i];
            }
            b[k] = sum / smallest;
            if !b[k].is_finite() {
                return Err(NurbsError::Overflow);
            }
        }
        b[0] = position;
        Ok(b)
    }
}

/// The middle of the box of `points`, to rounding.
fn box_centre<const N: usize>(points: &[[f64; N]]) -> [f64; N] {
    std::array::from_fn(|c| {
        let (lo, hi) = points
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                (lo.min(p[c]), hi.max(p[c]))
            });
        lo * 0.5 + hi * 0.5
    })
}

/// Turns the control points of the derivative of order `k - 1` of polynomial
/// splines on `knots` into those of order `k`, or into none if `k` is above the
/// degree, where the derivative is 0. There are `lines` splines side by side:
/// control point `i` of the `j`-th is at index `i * lines + j`.
///
/// A control point whose knots all coincide belongs to a basis function that is
/// 0 everywhere, so it is left out by making it 0.
fn differentiate<const M: usize>(
    knots: &KnotVector,
    points: &mut Vec<[f64; M]>,
    lines: usize,
    k: usize,
) {
    let (p, t) = (knots.degree(), knots.as_slice());
    if k > p {
        points.clear();
        return;
    }
    let factor = (p - k + 1) as f64;
    for at in lines..points.len() {
        let (from, to) = (points[at - lines], points[at]);
        let i = at / lines;
        let span = t[i + p] - t[i + k - 1];
        points[at - lines] = if span == 0.0 {
            [0.0; M]
        } else {
            std::array::from_fn(|c| factor * (to[c] - from[c]) / span)
        };
    }
    points.truncate(points.len().saturating_sub(lines));
}

/// The length of the longest of `points`, or 0 if there are none. Fails if a
/// length is too large for an `f64`.
fn longest<const M: usize>(points: &[[f64; M]]) -> Result<f64, NurbsError> {
    let mut longest = 0.0_f64;
    for point in points {
        let length = point.iter().fold(0.0_f64, |length, x| length.hypot(*x));
        if !length.is_finite() {
            return Err(NurbsError::Overflow);
        }
        longest = longest.max(length);
    }
    Ok(longest)
}

impl NurbsCurve {
    /// Bounds on the curve and its derivatives over the whole domain: entry 0
    /// is at least `|C(u)|`, the distance from the origin, and entry `k` at
    /// least `|C^(k)(u)|`, for `k` from 1 to 4. At a break they hold on both
    /// sides.
    ///
    /// They come from the control points and weights, and no point is
    /// evaluated. With equal weights, entry `k` is the length of the longest
    /// control point of the `k`-th derivative, and exactly 0 for `k` above the
    /// degree. With uneven weights the bounds are looser, and more so at each
    /// order. Moving the curve changes entry 0 only.
    ///
    /// They hold to rounding, which can make entry `k` too small by a few times
    /// `f64::EPSILON * r * (2 * p / (h * w))^k`, for a curve of size `r` and
    /// degree `p` with a shortest span of `h` and a smallest weight of `w` times
    /// the largest. That shows only where the terms cancel, and a caller that
    /// needs a strict bound adds an allowance for it.
    ///
    /// Fails with [`NurbsError::Overflow`] if a bound, or a step towards one,
    /// is too large for an `f64`. Weights far apart do that, since entry `k`
    /// grows as the `k`-th power of their ratio.
    pub fn derivative_bounds(&self) -> Result<[f64; 5], NurbsError> {
        self.core.derivative_bounds()
    }
}

impl NurbsCurve2 {
    /// Bounds on the p-curve and its derivatives over the whole domain, as
    /// [`NurbsCurve::derivative_bounds`]. The lengths are those of `(u, v)`
    /// vectors, so each bounds both coordinates.
    pub fn derivative_bounds(&self) -> Result<[f64; 5], NurbsError> {
        self.core.derivative_bounds()
    }
}
