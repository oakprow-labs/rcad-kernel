use crate::schoenberg_whitney::check_columns;
use crate::{BandedLeastSquares, FitError};
use geometry::{Point2, Point3, Vector2, Vector3};
use nurbs::{BasisValues, KnotVector, NurbsCurve, NurbsCurve2};

/// What a fit must do at one end of the knots' domain.
///
/// `P` is a position and `V` a derivative: points and vectors for a curve,
/// rows of `K` numbers for [`least_squares_control_points`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum EndCondition<'a, P, V = P> {
    /// Nothing is prescribed. The end control point is solved for like any
    /// other, so the curve need not start (or end) at a data point.
    Free,
    /// The curve is at `position`, and `derivatives[k - 1]` is its `k`-th
    /// derivative with respect to the parameter, for `k` = 1, 2, ... with no
    /// gaps. An empty list fixes the position alone.
    ///
    /// Derivative `k` is in the data's units per parameter unit to the `k`.
    /// At both ends it is taken as the parameter increases, so a tangent at
    /// the end points out of the curve, not back into it. A zero derivative
    /// is accepted.
    ///
    /// `s` derivatives determine the first (or last) `1 + s` control points,
    /// and the end control point is `position`, bit for bit.
    Fixed { position: P, derivatives: &'a [V] },
}

impl<'a, P: Copy, V> EndCondition<'a, P, V> {
    /// The position and the derivatives, if the end is fixed.
    fn fixed(&self) -> Option<(P, &'a [V])> {
        match *self {
            Self::Free => None,
            Self::Fixed {
                position,
                derivatives,
            } => Some((position, derivatives)),
        }
    }

    pub(crate) fn derivatives(&self) -> &'a [V] {
        self.fixed().map_or(&[], |(_, d)| d)
    }

    fn derivative_count(&self) -> usize {
        self.fixed().map_or(0, |(_, d)| d.len())
    }

    /// How many control points this end determines.
    pub(crate) fn control_point_count(&self) -> usize {
        self.fixed().map_or(0, |(_, d)| 1 + d.len())
    }
}

/// The control points, one per basis function `N_j` of `knots`, that
/// minimise the sum over `i` of `|sum_j N_j(parameters[i]) c_j - rows[i]|^2`
/// subject to the two end conditions (Piegl and Tiller, *The NURBS Book*,
/// section 9.4).
///
/// A row is `K` numbers, such as the coordinates of a point. The end
/// conditions are met by construction: they determine the control points
/// beside the ends, and only the others are solved for.
///
/// `parameters` are non-decreasing and in the knots' domain, both ends
/// included. The first and last need not be the domain's ends. Every row
/// counts, also at equal parameters: three rows at one parameter weigh three
/// times as much as one. Neither knots nor parameters are rescaled. `rows`
/// may be empty when the end conditions determine every control point.
///
/// Each column is fitted on its own: it gives the same bits whatever the
/// others hold and however many there are. A column that holds one value in
/// every row and in both fixed positions, with zero derivatives, gives that
/// value in every control point, bit for bit. Equal input gives equal bits.
///
/// Fails, in this order, with:
///
/// 1. [`FitError::PointCountMismatch`] if there is not one row for each
///    parameter;
/// 2. [`FitError::TooManyDerivatives`] if an end, the start first, has more
///    derivatives than the degree (exactly as many is accepted);
/// 3. [`FitError::TooManyEndConditions`] if the two ends fix more control
///    points than there are (exactly as many is accepted);
/// 4. [`FitError::NonFinitePoint`] for a row, then
///    [`FitError::NonFiniteStart`], then [`FitError::NonFiniteEnd`];
/// 5. the errors of
///    [`check_schoenberg_whitney`](crate::check_schoenberg_whitney), asking
///    only for the basis functions that the end conditions leave free;
/// 6. [`FitError::Overflow`] if an intermediate value or a control point is
///    not finite;
/// 7. [`FitError::RankDeficient`] if the parameters barely determine a
///    control point; `column` is its index in the whole curve.
pub fn least_squares_control_points<const K: usize>(
    knots: &KnotVector,
    parameters: &[f64],
    rows: &[[f64; K]],
    start: EndCondition<'_, [f64; K]>,
    end: EndCondition<'_, [f64; K]>,
) -> Result<Vec<[f64; K]>, FitError> {
    solve_keeping_basis(knots, parameters, rows, start, end, &mut Vec::new())
}

/// [`least_squares_control_points`], which also leaves in `kept` the basis
/// values at each parameter, in order, for a caller that needs them again. It
/// leaves none where the end conditions determine every control point.
pub(crate) fn solve_keeping_basis<const K: usize>(
    knots: &KnotVector,
    parameters: &[f64],
    rows: &[[f64; K]],
    start: EndCondition<'_, [f64; K]>,
    end: EndCondition<'_, [f64; K]>,
    kept: &mut Vec<BasisValues>,
) -> Result<Vec<[f64; K]>, FitError> {
    check_counts(knots, parameters.len(), rows.len(), &start, &end)?;
    if let Some(index) = rows.iter().position(|row| !is_finite(row)) {
        return Err(FitError::NonFinitePoint { index });
    }
    if let Some(order) = non_finite_order(&start) {
        return Err(FitError::NonFiniteStart { order });
    }
    if let Some(order) = non_finite_order(&end) {
        return Err(FitError::NonFiniteEnd { order });
    }

    // The control points `lo..hi` are free.
    let n = knots.control_point_count();
    let lo = start.control_point_count();
    let hi = n - end.control_point_count();
    check_columns(knots, parameters, lo..hi)?;

    let mut control = vec![[0.0; K]; n];
    if let Some((position, derivatives)) = start.fixed() {
        control[..lo].copy_from_slice(&start_control_points(knots, position, derivatives));
    }
    if let Some((position, derivatives)) = end.fixed() {
        control[hi..].copy_from_slice(&end_control_points(knots, position, derivatives));
    }
    if !control.iter().all(is_finite) {
        return Err(FitError::Overflow);
    }
    if lo == hi {
        return Ok(control);
    }

    // Everything is taken relative to one of the values, so that a constant
    // column gives right-hand sides of exactly 0. With a free start, the
    // first row bears on a free control point.
    let origin = start.fixed().map_or(rows[0], |(position, _)| position);
    let bandwidth = (knots.degree() + 1).min(hi - lo);
    let mut system = BandedLeastSquares::<K>::new(hi - lo, bandwidth)?;
    kept.reserve(parameters.len());
    for (&t, row) in parameters.iter().zip(rows) {
        kept.push(knots.basis_functions(t)?);
        let basis = &kept[kept.len() - 1];
        let first = basis.first();
        let from = first.max(lo);
        let to = (first + basis.values.len()).min(hi);
        if from >= to
            || basis.values[from - first..to - first]
                .iter()
                .all(|&b| b == 0.0)
        {
            // Only fixed control points have a say here.
            continue;
        }
        let mut rhs: [f64; K] = std::array::from_fn(|k| row[k] - origin[k]);
        for (j, &b) in (first..).zip(&basis.values) {
            if !(lo..hi).contains(&j) {
                for k in 0..K {
                    rhs[k] -= b * (control[j][k] - origin[k]);
                }
            }
        }
        // A very short span can make even a basis value infinite.
        if !is_finite(&rhs) || !basis.values.iter().all(|b| b.is_finite()) {
            return Err(FitError::Overflow);
        }
        system.add_row(from - lo, &basis.values[from - first..to - first], rhs)?;
    }
    let solution = system.solve().map_err(|error| match error {
        FitError::RankDeficient { ratio, column } => FitError::RankDeficient {
            ratio,
            column: column + lo,
        },
        other => other,
    })?;
    for (c, offset) in control[lo..hi].iter_mut().zip(&solution.coefficients) {
        *c = moved(&origin, 1.0, offset);
    }
    if !control.iter().all(is_finite) {
        return Err(FitError::Overflow);
    }
    Ok(control)
}

/// The curve on exactly `knots`, with weights all 1, that is nearest to
/// `points` at `parameters` in the least-squares sense, subject to the two
/// end conditions.
///
/// The rules for the parameters and the end conditions, and the errors in
/// their order, are those of [`least_squares_control_points`], with a point
/// for a row.
pub fn least_squares_curve(
    knots: KnotVector,
    parameters: &[f64],
    points: &[Point3],
    start: EndCondition<'_, Point3, Vector3>,
    end: EndCondition<'_, Point3, Vector3>,
) -> Result<NurbsCurve, FitError> {
    let rows = point_rows(points);
    let (starts, ends) = (
        vector_rows(start.fixed().map_or(&[], |(_, d)| d)),
        vector_rows(end.fixed().map_or(&[], |(_, d)| d)),
    );
    let control = least_squares_control_points(
        &knots,
        parameters,
        &rows,
        row_condition(&start, point_row, &starts),
        row_condition(&end, point_row, &ends),
    )?;
    curve_from_rows(knots, &control)
}

/// The same as [`least_squares_curve`] for a curve in a surface's parameter
/// space: positions and derivatives are in the surface's `(u, v)`.
pub fn least_squares_curve_2d(
    knots: KnotVector,
    parameters: &[f64],
    points: &[Point2],
    start: EndCondition<'_, Point2, Vector2>,
    end: EndCondition<'_, Point2, Vector2>,
) -> Result<NurbsCurve2, FitError> {
    let rows = point_rows_2d(points);
    let (starts, ends) = (
        vector_rows_2d(start.fixed().map_or(&[], |(_, d)| d)),
        vector_rows_2d(end.fixed().map_or(&[], |(_, d)| d)),
    );
    let control = least_squares_control_points(
        &knots,
        parameters,
        &rows,
        row_condition(&start, point_row_2d, &starts),
        row_condition(&end, point_row_2d, &ends),
    )?;
    curve_from_rows_2d(knots, &control)
}

fn check_counts<const K: usize>(
    knots: &KnotVector,
    parameters: usize,
    points: usize,
    start: &EndCondition<'_, [f64; K]>,
    end: &EndCondition<'_, [f64; K]>,
) -> Result<(), FitError> {
    check_point_count(parameters, points)?;
    check_derivative_count(start.derivative_count(), knots.degree())?;
    check_derivative_count(end.derivative_count(), knots.degree())?;
    let count = start.control_point_count() + end.control_point_count();
    let max = knots.control_point_count();
    if count > max {
        return Err(FitError::TooManyEndConditions { count, max });
    }
    Ok(())
}

pub(crate) fn check_point_count(parameters: usize, points: usize) -> Result<(), FitError> {
    if parameters != points {
        return Err(FitError::PointCountMismatch { parameters, points });
    }
    Ok(())
}

pub(crate) fn check_derivative_count(count: usize, max: usize) -> Result<(), FitError> {
    if count > max {
        return Err(FitError::TooManyDerivatives { count, max });
    }
    Ok(())
}

fn is_finite<const K: usize>(row: &[f64; K]) -> bool {
    row.iter().all(|v| v.is_finite())
}

/// The order of the first part of a fixed end that is not finite, 0 for the
/// position.
fn non_finite_order<const K: usize>(end: &EndCondition<'_, [f64; K]>) -> Option<usize> {
    let (position, derivatives) = end.fixed()?;
    std::iter::once(&position)
        .chain(derivatives)
        .position(|row| !is_finite(row))
}

/// `base + scale * offset`. An offset of 0 leaves the bits of `base` alone,
/// even those of -0.
fn moved<const K: usize>(base: &[f64; K], scale: f64, offset: &[f64; K]) -> [f64; K] {
    std::array::from_fn(|k| {
        if offset[k] == 0.0 {
            base[k]
        } else {
            base[k] + scale * offset[k]
        }
    })
}

/// The first `1 + derivatives.len()` control points of a spline with this
/// position and these derivatives at its start.
///
/// The `k`-th derivative of a spline is a spline too, with the control points
///
/// `c(k, i) = (p - k + 1) / (u[i + p + 1] - u[i + k]) * (c(k-1, i+1) - c(k-1, i))`
///
/// (The NURBS Book, section 3.3), and at a clamped start it equals `c(k, 0)`.
/// Solved for `c(k-1, i+1)`, this gives the first control points of each
/// derivative from those of the next. There are at most `p` derivatives, so
/// every width `u[i + p + 1] - u[i + k]` reaches from the start to beyond it.
fn start_control_points<const K: usize>(
    knots: &KnotVector,
    position: [f64; K],
    derivatives: &[[f64; K]],
) -> Vec<[f64; K]> {
    let (u, p) = (knots.as_slice(), knots.degree());
    control_points_from_end(position, derivatives, |k, i| {
        (u[i + p + 1] - u[i + k]) / (p - k + 1) as f64
    })
}

/// The last `1 + derivatives.len()` control points of a spline with this
/// position and these derivatives at its end: the mirror image of
/// [`start_control_points`], counted from the end. Stepping back along the
/// parameter makes the widths negative.
fn end_control_points<const K: usize>(
    knots: &KnotVector,
    position: [f64; K],
    derivatives: &[[f64; K]],
) -> Vec<[f64; K]> {
    let (u, p) = (knots.as_slice(), knots.degree());
    let n = knots.control_point_count();
    let mut control = control_points_from_end(position, derivatives, |k, r| {
        -(u[n + p - k - r] - u[n - 1 - r]) / (p - k + 1) as f64
    });
    control.reverse();
    control
}

/// The control points from one end inwards. `step(k, i)` is what the `i`-th
/// control point of the `k`-th derivative, counted from that end, is
/// multiplied by to go from one control point of the derivative before to
/// the next.
fn control_points_from_end<const K: usize>(
    position: [f64; K],
    derivatives: &[[f64; K]],
    step: impl Fn(usize, usize) -> f64,
) -> Vec<[f64; K]> {
    // The control points of derivative `k` that are known so far. Of the
    // highest derivative, that is only its value at the end.
    let mut known: Vec<[f64; K]> = Vec::new();
    for k in (0..=derivatives.len()).rev() {
        let mut at = if k == 0 { position } else { derivatives[k - 1] };
        let mut lower = vec![at];
        for (i, c) in known.iter().enumerate() {
            at = moved(&at, step(k + 1, i), c);
            lower.push(at);
        }
        known = lower;
    }
    known
}

/// `end` with its position as a row and its derivatives, already made into
/// rows, as given.
pub(crate) fn row_condition<'b, P: Copy, V, const K: usize>(
    end: &EndCondition<'_, P, V>,
    row: impl Fn(P) -> [f64; K],
    derivatives: &'b [[f64; K]],
) -> EndCondition<'b, [f64; K]> {
    match end.fixed() {
        None => EndCondition::Free,
        Some((position, _)) => EndCondition::Fixed {
            position: row(position),
            derivatives,
        },
    }
}

pub(crate) fn point_row(p: Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

pub(crate) fn point_row_2d(p: Point2) -> [f64; 2] {
    [p.u, p.v]
}

pub(crate) fn point_rows(points: &[Point3]) -> Vec<[f64; 3]> {
    points.iter().map(|&p| point_row(p)).collect()
}

pub(crate) fn point_rows_2d(points: &[Point2]) -> Vec<[f64; 2]> {
    points.iter().map(|&p| point_row_2d(p)).collect()
}

pub(crate) fn vector_rows(vectors: &[Vector3]) -> Vec<[f64; 3]> {
    vectors.iter().map(|v| [v.x, v.y, v.z]).collect()
}

pub(crate) fn vector_rows_2d(vectors: &[Vector2]) -> Vec<[f64; 2]> {
    vectors.iter().map(|v| [v.u, v.v]).collect()
}

/// The curve with these control points and weights all 1.
pub(crate) fn curve_from_rows(
    knots: KnotVector,
    control: &[[f64; 3]],
) -> Result<NurbsCurve, FitError> {
    let points = control.iter().map(|&[x, y, z]| Point3::new(x, y, z));
    let weights = vec![1.0; control.len()];
    Ok(NurbsCurve::new(knots, points.collect(), weights)?)
}

/// The curve in parameter space with these control points and weights all 1.
pub(crate) fn curve_from_rows_2d(
    knots: KnotVector,
    control: &[[f64; 2]],
) -> Result<NurbsCurve2, FitError> {
    let points = control.iter().map(|&[u, v]| Point2::new(u, v));
    let weights = vec![1.0; control.len()];
    Ok(NurbsCurve2::new(knots, points.collect(), weights)?)
}
