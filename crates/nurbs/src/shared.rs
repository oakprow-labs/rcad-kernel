//! The private core shared by [`NurbsCurve`](crate::NurbsCurve) and
//! [`NurbsCurve2`](crate::NurbsCurve2): storage, checks, evaluation and
//! derivatives, for control points of any dimension `N`.

use crate::wide::{Real, Wide};
use crate::{KnotVector, MAX_DEGREE, NurbsError, deboor};
use geometry::{GeometryError, MAX_DERIVATIVE_ORDER, ParameterRange, Side};

/// A failure while evaluating, which converts without loss into both
/// [`NurbsError`] and [`GeometryError`]: the two kinds evaluation can have.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum EvalError {
    OutOfDomain {
        parameter: f64,
        domain: ParameterRange,
    },
    Overflow,
}

impl From<EvalError> for NurbsError {
    fn from(e: EvalError) -> Self {
        match e {
            EvalError::OutOfDomain { parameter, domain } => {
                Self::ParameterOutOfDomain { parameter, domain }
            }
            EvalError::Overflow => Self::Overflow,
        }
    }
}

impl From<EvalError> for GeometryError {
    fn from(e: EvalError) -> Self {
        match e {
            EvalError::OutOfDomain { parameter, domain } => {
                Self::ParameterOutOfDomain { parameter, domain }
            }
            EvalError::Overflow => Self::Overflow,
        }
    }
}

/// A point type with `N` coordinates.
pub(crate) trait Coords<const N: usize>: Copy {
    fn to_array(self) -> [f64; N];
    fn from_array(a: [f64; N]) -> Self;
}

/// One entry per derivative order, `0..=MAX_DERIVATIVE_ORDER`; index 0 is
/// unused.
pub(crate) type Derivatives<const N: usize> = [[f64; N]; MAX_DERIVATIVE_ORDER + 1];

/// The degree up to which evaluation works in small tables.
pub(crate) const SMALL_DEGREE: usize = 7;

/// The smallest local weight, beside the largest, for which derivatives are
/// worked out in `f64`: 2^-100. Knots reach 2^20, so a product of a scaled
/// weight this small with 16 quotients by a span's length, and one of two
/// such, stays far inside the range of an `f64`.
pub(crate) const FAST_RATIO_MIN: f64 = f64::from_bits((1023 - 100) << 52);

/// Fails if there is not one finite point and one weight for each of the
/// `expected` control points, or a weight is not a positive finite number.
pub(crate) fn check_points<P: Coords<N>, const N: usize>(
    expected: usize,
    points: &[P],
    weights: &[f64],
) -> Result<(), NurbsError> {
    if points.len() != expected {
        return Err(NurbsError::ControlPointCountMismatch {
            expected,
            found: points.len(),
        });
    }
    if weights.len() != expected {
        return Err(NurbsError::WeightCountMismatch {
            expected,
            found: weights.len(),
        });
    }
    if let Some(index) = points
        .iter()
        .position(|p| !p.to_array().iter().all(|c| c.is_finite()))
    {
        return Err(NurbsError::NonFinitePoint { index });
    }
    // `> 0.0` is false for NaN, zero and negatives; infinity is checked
    // separately.
    if let Some(index) = weights.iter().position(|&w| !(w > 0.0 && w.is_finite())) {
        return Err(NurbsError::InvalidWeight {
            index,
            weight: weights[index],
        });
    }
    Ok(())
}

/// A rational B-spline with control points of type `P`, which has `N`
/// coordinates.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Core<P, const N: usize> {
    knots: KnotVector,
    points: Vec<P>,
    weights: Vec<f64>,
}

impl<P: Coords<N>, const N: usize> Core<P, N> {
    /// Fails if there is not one finite point and one weight per control
    /// point of `knots`, or a weight is not a positive finite number.
    pub(crate) fn new(
        knots: KnotVector,
        points: Vec<P>,
        weights: Vec<f64>,
    ) -> Result<Self, NurbsError> {
        check_points(knots.control_point_count(), &points, &weights)?;
        Ok(Self {
            knots,
            points,
            weights,
        })
    }

    /// This spline with each control point replaced by `f` of it, in index
    /// order, and the knots and weights as they are. Nothing is checked
    /// again: the caller's map keeps the points finite.
    pub(crate) fn map_points<E>(&self, f: impl FnMut(&P) -> Result<P, E>) -> Result<Self, E> {
        Ok(Self {
            knots: self.knots.clone(),
            points: self.points.iter().map(f).collect::<Result<_, E>>()?,
            weights: self.weights.clone(),
        })
    }

    pub(crate) fn knots(&self) -> &KnotVector {
        &self.knots
    }

    pub(crate) fn points(&self) -> &[P] {
        &self.points
    }

    pub(crate) fn weights(&self) -> &[f64] {
        &self.weights
    }

    /// The `degree + 1` control points and weights that act on `span`.
    fn local(&self, span: usize) -> ([[f64; N]; MAX_DEGREE + 1], [f64; MAX_DEGREE + 1]) {
        let p = self.knots.degree();
        let mut d = [[0.0; N]; MAX_DEGREE + 1];
        let mut w = [0.0; MAX_DEGREE + 1];
        for j in 0..=p {
            let i = span - p + j;
            d[j] = self.points[i].to_array();
            w[j] = self.weights[i];
        }
        (d, w)
    }

    /// The point at `u`, by de Boor's algorithm on the span
    /// [`KnotVector::find_span`] picks.
    pub(crate) fn point_at(&self, u: f64) -> Result<P, EvalError> {
        let span = self.knots.span(u)?;
        let (d, w) = self.local(span);
        deboor::evaluate(&self.knots, span, d, w, u).map(P::from_array)
    }

    /// The distinct interior knots, ascending: where a derivative may jump.
    pub(crate) fn breaks(&self) -> Vec<f64> {
        self.knots.interior()
    }

    /// The point at `u` and its derivatives up to `order`, as the limit from
    /// `side`, or from the side [`Curve::derivatives`] means when `side` is
    /// `None`. Checks the domain, then the side, then the order, as the
    /// trait's default `derivatives_from` does.
    ///
    /// [`Curve::derivatives`]: geometry::Curve::derivatives
    pub(crate) fn checked_derivatives(
        &self,
        u: f64,
        order: usize,
        side: Option<Side>,
    ) -> Result<(P, Derivatives<N>), GeometryError> {
        let side = self.knots.side_at(u, side)?;
        if order > MAX_DERIVATIVE_ORDER {
            return Err(GeometryError::UnsupportedDerivativeOrder {
                requested: order,
                max: MAX_DERIVATIVE_ORDER,
            });
        }
        // The point is the same from either side, and is always the one
        // `point_at` gives, bit for bit.
        let point = self.point_at(u)?;
        let ders = self.derivatives(u, order, side)?;
        Ok((point, ders))
    }

    /// Derivatives `1..=order` at `u` from `side`, by the quotient-rule
    /// recurrence on the homogeneous curve (The NURBS Book, ch. 4).
    /// `order` is at most [`MAX_DERIVATIVE_ORDER`].
    ///
    /// The curve is `C = A / W`, with `A = sum N_i w_i P_i` and
    /// `W = sum N_i w_i` polynomial on each span. Their derivatives come from
    /// differenced control points (The NURBS Book, ch. 3), evaluated with the
    /// basis functions of the lower degree. Then, from `A = W C` by Leibniz's rule,
    /// `C^(k) = (A^(k) - sum_{i=1..k} binom(k, i) W^(i) C^(k-i)) / W`.
    ///
    /// Two changes leave `C`'s derivatives as they are while keeping the
    /// numbers small: the local weights are divided by their largest, and the
    /// local points are taken relative to the first, which only moves `C`.
    ///
    /// Where the weights are further apart than [`FAST_RATIO_MIN`], or an
    /// `f64` overflows on the way, the same steps are taken in [`Wide`]
    /// numbers. So this fails only if a derivative, or the rounding error of the
    /// terms it is summed from, is too large for an `f64`.
    fn derivatives(&self, u: f64, order: usize, side: Side) -> Result<Derivatives<N>, EvalError> {
        if order == 0 {
            return Ok([[0.0; N]; MAX_DERIVATIVE_ORDER + 1]);
        }
        let p = self.knots.degree();
        let span = self.knots.span_from(u, side)?;
        let (d, w) = self.local(span);
        let finite = |out: &Derivatives<N>| out[1..=order].iter().flatten().all(|c| c.is_finite());

        let largest = w[..=p].iter().fold(0.0, |a: f64, &b| a.max(b));
        if w[..=p].iter().all(|&w| w / largest >= FAST_RATIO_MIN) {
            let out = self.sized_derivatives::<f64>(u, order, span, &d, &w, largest);
            if finite(&out) {
                return Ok(out);
            }
        }
        let out = self.sized_derivatives::<Wide>(u, order, span, &d, &w, largest);
        if finite(&out) {
            Ok(out)
        } else {
            Err(EvalError::Overflow)
        }
    }

    /// [`derivatives_in`](Self::derivatives_in) with a basis table sized by
    /// the degree.
    fn sized_derivatives<R: Real>(
        &self,
        u: f64,
        order: usize,
        span: usize,
        d: &[[f64; N]; MAX_DEGREE + 1],
        w: &[f64; MAX_DEGREE + 1],
        largest: f64,
    ) -> Derivatives<N> {
        if self.knots.degree() <= SMALL_DEGREE {
            self.derivatives_in::<R, { SMALL_DEGREE + 1 }>(u, order, span, d, w, largest)
        } else {
            self.derivatives_in::<R, { MAX_DEGREE + 1 }>(u, order, span, d, w, largest)
        }
    }

    /// The steps of [`derivatives`](Self::derivatives), in `R`. `d` and `w` are
    /// the points and weights that act on `span`, `largest` the largest of `w`.
    fn derivatives_in<R: Real, const D: usize>(
        &self,
        u: f64,
        order: usize,
        span: usize,
        d: &[[f64; N]; MAX_DEGREE + 1],
        w: &[f64; MAX_DEGREE + 1],
        largest: f64,
    ) -> Derivatives<N> {
        let p = self.knots.degree();

        // Homogeneous local control points, scaled and moved as above.
        let mut a = [[R::ZERO; N]; MAX_DEGREE + 1];
        let mut b = [[R::ZERO; 1]; MAX_DEGREE + 1];
        for j in 0..=p {
            let w = R::of(w[j]).div(R::of(largest));
            b[j] = [w];
            for c in 0..N {
                a[j][c] = w.mul(R::of(d[j][c]).sub(R::of(d[0][c])));
            }
        }

        let rows = self.knots.basis_rows::<R, D>(span, u);
        let top = order.min(p);
        // `A^(k)` and `W^(k)` for `k <= top`; above the degree both are 0.
        let ak: [_; MAX_DERIVATIVE_ORDER + 1] = self.knots.differentiate(span, &rows, a, top);
        let wk: [_; MAX_DERIVATIVE_ORDER + 1] = self.knots.differentiate(span, &rows, b, top);

        let w0 = wk[0][0];
        // `C`'s derivatives, with the moved point itself at 0.
        let mut ck = [[R::ZERO; N]; MAX_DERIVATIVE_ORDER + 1];
        for c in 0..N {
            ck[0][c] = ak[0][c].div(w0);
        }
        let mut out = [[0.0; N]; MAX_DERIVATIVE_ORDER + 1];
        // Row `k` of Pascal's triangle, exact in f64 up to order 16.
        let mut binom = [0.0; MAX_DERIVATIVE_ORDER + 1];
        binom[0] = 1.0;
        for k in 1..=order {
            for i in (1..=k).rev() {
                binom[i] += binom[i - 1];
            }
            let mut v = ak[k];
            for i in 1..=k.min(top) {
                let f = R::of(binom[i]).mul(wk[i][0]);
                for c in 0..N {
                    v[c] = v[c].sub(f.mul(ck[k - i][c]));
                }
            }
            for c in 0..N {
                ck[k][c] = v[c].div(w0);
                out[k][c] = ck[k][c].to_f64();
            }
        }
        out
    }
}
