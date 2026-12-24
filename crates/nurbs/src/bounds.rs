//! Bounds on the derivatives of a spline curve or surface, from its control
//! points alone.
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
//!
//! A surface is the same in two parameters. Its net is differenced in `u` and
//! then in `v`, Leibniz's rule is used in each parameter (ch. 4.5), and
//! `b_kl = (a_kl + sum binom(k, i) binom(l, j) omega_ij b_(k-i)(l-j)) / w_min`
//! over `0 <= i <= k` and `0 <= j <= l` but not `i = j = 0`.

use crate::shared::{Coords, Core};
use crate::surface::BINOMIAL;
use crate::{KnotVector, NurbsCurve, NurbsCurve2, NurbsError, NurbsSurface};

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

/// `[i][j]` is for the partial taken `i` times in `u` and `j` times in `v`.
type Partials = [[f64; ORDERS]; ORDERS];

impl NurbsSurface {
    /// Bounds on the surface and its partial derivatives over the whole domain.
    /// Entry `[0][0]` is at least `|S(u, v)|`, the distance from the origin, and
    /// entry `[i][j]` at least the length of the partial taken `i` times in `u`
    /// and `j` times in `v`, for `i` and `j` from 0 to 4 each. At a break they
    /// hold on every side.
    ///
    /// They come from the control net and weights, and no point is evaluated.
    /// With equal weights, entry `[i][j]` is the length of the longest control
    /// point of that partial, and exactly 0 for `i` above the `u` degree or `j`
    /// above the `v` degree. With uneven weights the bounds are looser, and more
    /// so with each order in either parameter. Moving the surface changes entry
    /// `[0][0]` only.
    ///
    /// They hold to rounding. Entry `[0][0]` can be too small by about
    /// `f64::EPSILON` times the distance from the origin. Any other entry `[i][j]`
    /// can be too small by a multiple of `f64::EPSILON` times the larger of the
    /// entry and `r * (2 * p / (g * w))^i * (2 * q / (h * w))^j`, for a surface of
    /// degrees `p` and `q` whose control points are within `r` of the middle of
    /// their box, with shortest spans of `g` in `u` and `h` in `v`, and a smallest
    /// weight of `w` times the largest. In random surfaces the multiple reached 7
    /// for `i + j` up to 4 and 13 over all entries, and in a search for the worst
    /// case 10 and 19. No limit is proven. Next to the bound this is small, unless
    /// the differences of the control points cancel. A caller that needs a strict
    /// bound adds an allowance for it.
    ///
    /// Fails with [`NurbsError::Overflow`] if a bound, or a step towards one, is
    /// too large for an `f64`. Weights far apart do that, since entry `[i][j]`
    /// grows as the `(i + j)`-th power of their ratio.
    pub fn derivative_bounds(&self) -> Result<[[f64; 5]; 5], NurbsError> {
        let net = Homogeneous::new(self.control_points(), self.weights())?;
        let mut b = [[0.0; ORDERS]; ORDERS];
        if net.radius == 0.0 {
            // The surface is one point, even where a weight is rounded to 0.
            b[0][0] = net.position;
            return Ok(b);
        }

        let a = self.longest_partials(&net.a)?;
        let omega = self.longest_partials(&net.w)?;
        b[0][0] = net.radius;
        for (k, l) in (1..ORDERS * ORDERS).map(|n| (n / ORDERS, n % ORDERS)) {
            let mut sum = a[k][l];
            for i in 0..=k {
                for j in 0..=l {
                    if i + j > 0 {
                        sum += BINOMIAL[k][i] * BINOMIAL[l][j] * omega[i][j] * b[k - i][l - j];
                    }
                }
            }
            b[k][l] = sum / net.smallest;
            if !b[k][l].is_finite() {
                return Err(NurbsError::Overflow);
            }
        }
        b[0][0] = net.position;
        Ok(b)
    }

    /// The length of the longest control point of each partial of the polynomial
    /// surface with this surface's knots and the control points `net`.
    fn longest_partials<const M: usize>(&self, net: &[[f64; M]]) -> Result<Partials, NurbsError> {
        let nv = self.v_knots().control_point_count();
        let mut longest_of = [[0.0; ORDERS]; ORDERS];
        let mut in_u = net.to_vec();
        for (k, row) in longest_of.iter_mut().enumerate() {
            if k > 0 {
                differentiate(self.u_knots(), &mut in_u, nv, k);
            }
            let lines = in_u.len() / nv;
            let mut in_v = transposed(&in_u, nv);
            for (l, entry) in row.iter_mut().enumerate() {
                if l > 0 {
                    differentiate(self.v_knots(), &mut in_v, lines, l);
                }
                *entry = longest(&in_v)?;
            }
        }
        Ok(longest_of)
    }
}

/// A net stored in rows of `width`, with its rows and columns exchanged.
fn transposed<T: Copy>(net: &[T], width: usize) -> Vec<T> {
    (0..width)
        .flat_map(|j| net.iter().skip(j).step_by(width).copied())
        .collect()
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
    /// They hold to rounding. Entry 0 can be too small by about `f64::EPSILON`
    /// times the distance from the origin. Entry `k`, from 1 to 4, can be too
    /// small by a multiple of `f64::EPSILON * r * (2 * p / (h * w))^k`, for a
    /// curve of degree `p` whose control points are within `r` of the middle of
    /// their box, with a shortest span of `h` and a smallest weight of `w` times
    /// the largest. In random curves the multiple was at most 2, 3, 6 and 15 for
    /// orders 1 to 4, and a search for the worst case reached 4, 6, 14 and 33. No
    /// limit is proven. Next to the bound this is small, unless the differences
    /// of the control points cancel. A caller that needs a strict bound adds an
    /// allowance for it.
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
