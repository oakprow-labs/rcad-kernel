use crate::NurbsError;
use crate::shared::EvalError;
use crate::wide::Real;
use geometry::{GeometryError, ParameterRange, Side};

/// The highest degree accepted, as OpenCascade allows.
pub const MAX_DEGREE: usize = 25;

/// The largest magnitude of a knot: 2^20, about 1.05e6.
///
/// [`ParameterRange::MAX_ANGLE`] bounds angles only; a spline parameter is
/// often a length. This covers a parameter that is arc length over a model as
/// large as a kilometre in millimetres. A knot is stored to within about
/// `1.1e-16 * |knot|`, so at the bound a parameter is resolved to better than
/// 3e-10, and a p-curve that shares its edge's parameter loses nothing
/// visible.
pub const MAX_KNOT: f64 = 1_048_576.0;

/// A clamped knot vector for a B-spline of a given degree.
///
/// The knots are a flat, non-decreasing list, kept exactly as given: never
/// rescaled, and compared exactly. Each end holds `degree + 1` equal knots, so
/// a curve starts and ends at its end control points. An interior knot is
/// repeated at most `degree` times, so a curve is always continuous.
#[derive(Debug, Clone, PartialEq)]
pub struct KnotVector {
    degree: usize,
    knots: Vec<f64>,
    domain: ParameterRange,
}

/// The `degree + 1` basis functions that are non-zero at a parameter.
#[derive(Debug, Clone, PartialEq)]
pub struct BasisValues {
    /// The knot span the parameter is in, as given by
    /// [`KnotVector::find_span`].
    pub span: usize,
    /// `N[first..=span]` at the parameter, where `first = span - degree`.
    /// Non-negative, and they sum to 1.
    pub values: Vec<f64>,
}

impl BasisValues {
    /// The index of the control point that `values[0]` belongs to.
    pub fn first(&self) -> usize {
        // `values` always holds `degree + 1` entries and `span >= degree`.
        self.span
            .saturating_sub(self.values.len().saturating_sub(1))
    }
}

/// The checks that clamped and unclamped knots share: the degree, the number
/// of knots, that each is finite and at most [`MAX_KNOT`], and their order.
pub(crate) fn check_order(degree: usize, knots: &[f64]) -> Result<(), NurbsError> {
    if degree == 0 || degree > MAX_DEGREE {
        return Err(NurbsError::InvalidDegree { degree });
    }
    let len = knots.len();
    if len < 2 * (degree + 1) {
        return Err(NurbsError::TooFewKnots { degree, len });
    }
    for (index, &value) in knots.iter().enumerate() {
        if !value.is_finite() {
            return Err(NurbsError::KnotNotFinite { index, value });
        }
        if value.abs() > MAX_KNOT {
            return Err(NurbsError::KnotOutOfRange { index, value });
        }
    }
    for (i, pair) in knots.windows(2).enumerate() {
        if pair[1] < pair[0] {
            return Err(NurbsError::KnotsDecreasing { index: i + 1 });
        }
    }
    Ok(())
}

/// Fails if one of `interior`, the knots strictly inside the domain, is there
/// more than `degree` times.
pub(crate) fn check_interior(degree: usize, interior: &[f64]) -> Result<(), NurbsError> {
    for run in interior.chunk_by(|a, b| a == b) {
        if run.len() > degree {
            return Err(NurbsError::InteriorMultiplicityTooHigh {
                knot: run[0],
                multiplicity: run.len(),
                max: degree,
            });
        }
    }
    Ok(())
}

impl KnotVector {
    /// Checks `knots` for `degree`, in this order: degree between 1 and
    /// [`MAX_DEGREE`], at least `2 * (degree + 1)` knots, each finite and no
    /// further from zero than [`MAX_KNOT`] (inclusive), non-decreasing,
    /// clamped at both ends, and no interior knot repeated more than
    /// `degree` times.
    pub fn new(degree: usize, knots: Vec<f64>) -> Result<Self, NurbsError> {
        check_order(degree, &knots)?;
        let len = knots.len();
        // Equal to the one at the end of the first `degree + 1`, and no more.
        let start_clamped = knots[0] == knots[degree] && knots[degree] < knots[degree + 1];
        let end_clamped =
            knots[len - 1] == knots[len - 1 - degree] && knots[len - 2 - degree] < knots[len - 1];
        if !start_clamped || !end_clamped {
            return Err(NurbsError::NotClamped);
        }
        // An empty domain (first knot equal to the last) is not clamped either.
        let domain =
            ParameterRange::new(knots[0], knots[len - 1]).map_err(|_| NurbsError::NotClamped)?;
        check_interior(degree, &knots[degree + 1..len - degree - 1])?;
        Ok(Self {
            degree,
            knots,
            domain,
        })
    }

    pub fn degree(&self) -> usize {
        self.degree
    }

    /// The number of knots.
    pub fn len(&self) -> usize {
        self.knots.len()
    }

    /// Always false: a knot vector holds at least `2 * (degree + 1)` knots.
    pub fn is_empty(&self) -> bool {
        self.knots.is_empty()
    }

    pub fn as_slice(&self) -> &[f64] {
        &self.knots
    }

    /// How many control points a curve on these knots has: knots minus
    /// degree minus one.
    pub fn control_point_count(&self) -> usize {
        self.knots.len() - self.degree - 1
    }

    /// The first and last knot.
    pub fn domain(&self) -> ParameterRange {
        self.domain
    }

    /// How many times `u` appears among the knots, compared exactly. Zero if
    /// `u` is not a knot, or is NaN.
    pub fn multiplicity(&self, u: f64) -> usize {
        self.knots.iter().filter(|&&k| k == u).count()
    }

    /// The span `i` with `knots[i] <= u < knots[i + 1]`, so that a knot
    /// belongs to the span on its right. The last knot is the one exception:
    /// it belongs to the last non-empty span, on its left. A span between
    /// equal knots is empty and never returned.
    ///
    /// Fails if `u` is NaN or outside the domain.
    pub fn find_span(&self, u: f64) -> Result<usize, NurbsError> {
        Ok(self.span(u)?)
    }

    /// [`find_span`](Self::find_span), with the crate's evaluation error.
    pub(crate) fn span(&self, u: f64) -> Result<usize, EvalError> {
        let domain = self.domain();
        if !(domain.start() <= u && u <= domain.end()) {
            return Err(EvalError::OutOfDomain {
                parameter: u,
                domain,
            });
        }
        let last = self.control_point_count() - 1;
        if u == domain.end() {
            // Clamping makes `knots[last + 1]` the end, with `knots[last]`
            // strictly smaller.
            return Ok(last);
        }
        // The number of knots at or below `u`, minus one: the last `i` with
        // `knots[i] <= u`. Always in `degree..=last` here.
        let above = self.knots.partition_point(|&k| k <= u);
        Ok(above - 1)
    }

    /// The distinct interior knots, ascending: where a derivative may jump.
    pub(crate) fn interior(&self) -> Vec<f64> {
        let p = self.degree;
        let mut out: Vec<f64> = Vec::new();
        for &k in &self.knots[p + 1..self.knots.len() - p - 1] {
            if out.last() != Some(&k) {
                out.push(k);
            }
        }
        out
    }

    /// The side a derivative at `u` is taken from: `side` if it is given, and
    /// otherwise `After`, or `Before` at the end of the domain. Fails if `u`
    /// is outside the domain, and then if `side` leaves it.
    pub(crate) fn side_at(&self, u: f64, side: Option<Side>) -> Result<Side, GeometryError> {
        let domain = self.domain;
        domain.check(u)?;
        match side {
            Some(side) => {
                let leaves = match side {
                    Side::After => u == domain.end(),
                    Side::Before => u == domain.start(),
                };
                if leaves {
                    return Err(GeometryError::SideOutOfDomain { parameter: u, side });
                }
                Ok(side)
            }
            None if u == domain.end() => Ok(Side::Before),
            None => Ok(Side::After),
        }
    }

    /// The span whose polynomial piece gives the limit at `u` from `side`.
    ///
    /// `After` is [`span`](Self::span). `Before` is the span `i` with
    /// `knots[i] < u <= knots[i + 1]`, so that a knot belongs to the span on
    /// its left; at the first knot, where nothing lies before, it is the
    /// first span. Away from knots the two agree.
    pub(crate) fn span_from(&self, u: f64, side: Side) -> Result<usize, EvalError> {
        let span = self.span(u)?;
        if side == Side::After || u == self.domain.start() {
            return Ok(span);
        }
        // Inside the domain and above its start, so at least `degree + 1`
        // knots, those at the start, are below `u`, and the result is in
        // `degree..=last`.
        Ok(self.knots.partition_point(|&k| k < u) - 1)
    }

    /// The `degree + 1` basis functions that are non-zero at `u`, by the
    /// recurrence in The NURBS Book (algorithm A2.2). They sum to 1.
    ///
    /// Fails if `u` is NaN or outside the domain.
    pub fn basis_functions(&self, u: f64) -> Result<BasisValues, NurbsError> {
        let span = self.find_span(u)?;
        let p = self.degree;
        let row = self.recurrence::<f64>(span, u, |_, _| {});
        Ok(BasisValues {
            span,
            values: row[..=p].to_vec(),
        })
    }

    /// The non-zero basis functions of every degree up to this one at `u`,
    /// in `span`: `rows[q][j]` is `N[span - q + j, q](u)`. There are `D` rows,
    /// and `D` must be above the degree.
    ///
    /// `span` must be a non-empty span whose closure holds `u`.
    pub(crate) fn basis_rows<R: Real, const D: usize>(
        &self,
        span: usize,
        u: f64,
    ) -> [[R; MAX_DEGREE + 1]; D] {
        let mut rows = [[R::ZERO; MAX_DEGREE + 1]; D];
        rows[0][0] = R::of(1.0);
        self.recurrence::<R>(span, u, |j, row| rows[j] = *row);
        rows
    }

    /// The basis functions of this degree at `u`, in `span`, by the recurrence
    /// in The NURBS Book (algorithm A2.2). `each` sees those of every degree
    /// from 1 up on the way.
    ///
    /// `span` must be a non-empty span whose closure holds `u`.
    fn recurrence<R: Real>(
        &self,
        span: usize,
        u: f64,
        mut each: impl FnMut(usize, &[R; MAX_DEGREE + 1]),
    ) -> [R; MAX_DEGREE + 1] {
        let mut n = [R::ZERO; MAX_DEGREE + 1];
        let mut left = [0.0; MAX_DEGREE + 1];
        let mut right = [0.0; MAX_DEGREE + 1];
        n[0] = R::of(1.0);
        for j in 1..=self.degree {
            left[j] = u - self.knots[span + 1 - j];
            right[j] = self.knots[span + j] - u;
            let mut saved = R::ZERO;
            for r in 0..j {
                // The denominator is a span width of the knots, positive
                // because `knots[span] < knots[span + 1]`.
                let temp = n[r].div(R::of(right[r + 1] + left[j - r]));
                n[r] = saved.add(R::of(right[r + 1]).mul(temp));
                saved = R::of(left[j - r]).mul(temp);
            }
            n[j] = saved;
            each(j, &n);
        }
        n
    }

    /// The derivatives of order `0..=top` of the polynomial spline with the
    /// local control points `a`, which have `M` components each, at a
    /// parameter in `span`. Those of a higher order are left at 0.
    ///
    /// `rows` is [`basis_rows`](Self::basis_rows) at that parameter. `top` is
    /// at most the degree and [`geometry::MAX_DERIVATIVE_ORDER`], and below `O`.
    /// `D` is above the degree.
    ///
    /// The control points of each derivative are differences of those of the
    /// one before (The NURBS Book, ch. 3), summed with the basis functions of
    /// the lower degree.
    pub(crate) fn differentiate<R: Real, const M: usize, const D: usize, const O: usize>(
        &self,
        span: usize,
        rows: &[[R; MAX_DEGREE + 1]],
        mut a: [[R; M]; D],
        top: usize,
    ) -> [[R; M]; O] {
        let t = &self.knots;
        let p = self.degree;
        let first = span - p;
        let mut out = [[R::ZERO; M]; O];
        for k in 0..=top {
            if k > 0 {
                // The control points of the `k`-th derivative, from those of
                // the one before: `(p - k + 1) / (t[g + p + 1] - t[g + k])`
                // times the difference of neighbours. `first + i + k <= span` and
                // `first + i + p + 1 >= span + 1`, so the knot interval
                // holds the non-empty span and the divisor is positive.
                let q = R::of((p - k + 1) as f64);
                for i in 0..=p - k {
                    let g = first + i;
                    let scale = q.div(R::of(t[g + p + 1] - t[g + k]));
                    for c in 0..M {
                        a[i][c] = scale.mul(a[i + 1][c].sub(a[i][c]));
                    }
                }
            }
            // `rows[p - k][i]` is `N[first + k + i, p - k](u)`, the basis
            // function the `i`-th differenced point goes with.
            let basis = &rows[p - k];
            for i in 0..=p - k {
                for c in 0..M {
                    out[k][c] = out[k][c].add(basis[i].mul(a[i][c]));
                }
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    //! `span_from` at the domain's first knot. The curves' public methods
    //! refuse `Side::Before` there before they search for a span, so this
    //! guard is out of the public API's reach; without it the search would
    //! subtract 1 from 0.

    use super::*;

    #[test]
    fn before_at_the_first_knot_is_the_first_span() {
        for degree in 1..=5 {
            for (start, interior, end) in [
                (0.0, vec![], 1.0),
                (-3.0, vec![-1.0, 2.0], 4.0),
                (2.0, vec![2.5], 5.0),
            ] {
                let mut k = vec![start; degree + 1];
                k.extend_from_slice(&interior);
                k.extend(vec![end; degree + 1]);
                let knots = KnotVector::new(degree, k).unwrap();
                assert_eq!(
                    knots.span_from(start, Side::Before).unwrap(),
                    degree,
                    "degree {degree} start {start}"
                );
                assert_eq!(
                    knots.span_from(start, Side::Before),
                    knots.span_from(start, Side::After)
                );
            }
        }
    }
}
