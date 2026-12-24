use crate::least_squares::{
    check_derivative_count, check_point_count, curve_from_rows, curve_from_rows_2d, point_rows,
    point_rows_2d, vector_rows, vector_rows_2d,
};
use crate::{EndCondition, FitError, least_squares_control_points};
use geometry::{Point2, Point3, Vector2, Vector3};
use nurbs::{KnotVector, MAX_DEGREE, NurbsCurve, NurbsCurve2, NurbsError};

/// How far [`interpolate_control_points`] may miss a row, relative to the
/// size of the data in each column. A larger miss is
/// [`FitError::NotInterpolated`]; one exactly at the limit is accepted.
pub const INTERPOLATION_RESIDUAL_MAX: f64 = 1e-12;

/// The rounding error allowed for in a residual, relative to the sum of the
/// magnitudes of its terms: a few roundings in each basis value and term.
const SUM_ROUNDING: f64 = 4.0 * f64::EPSILON;

/// Knots for a spline that takes a value at each of `parameters` and has
/// `start_derivatives` and `end_derivatives` derivatives prescribed at its
/// ends: one control point for each value and each derivative.
///
/// The domain is exactly from the first parameter to the last. Each interior
/// knot is the mean of `degree` consecutive parameters, with the end
/// parameters repeated once for each derivative there (Piegl and Tiller,
/// *The NURBS Book*, section 9.2). The knots depend on the parameters and
/// the counts alone, so one call serves every row of a loft.
///
/// Fails, in this order, with:
///
/// 1. [`NurbsError::InvalidDegree`] in [`FitError::Nurbs`], if the degree is
///    not from 1 to [`MAX_DEGREE`];
/// 2. [`FitError::TooFewPoints`] for fewer than two parameters;
/// 3. [`FitError::TooManyDerivatives`] if an end, the start first, has more
///    than `degree - 1` derivatives. With `degree` of them the first mean
///    would fall on the end itself;
/// 4. [`FitError::TooFewConditions`] if parameters and derivatives together
///    are fewer than `degree + 1`. The degree is never lowered;
/// 5. at the first faulty parameter, [`FitError::NonFiniteParameter`], or
///    [`FitError::ParametersNotSorted`] if it is smaller than the one
///    before, or [`FitError::RepeatedParameter`] if it is equal;
/// 6. in [`FitError::Nurbs`], [`NurbsError::KnotOutOfRange`] beyond
///    [`MAX_KNOT`](nurbs::MAX_KNOT), or [`NurbsError::NotClamped`] if
///    parameters beside an end are so close that a mean rounds to the end.
pub fn interpolation_knots(
    degree: usize,
    parameters: &[f64],
    start_derivatives: usize,
    end_derivatives: usize,
) -> Result<KnotVector, FitError> {
    if degree == 0 || degree > MAX_DEGREE {
        return Err(NurbsError::InvalidDegree { degree }.into());
    }
    let m = parameters.len();
    if m < 2 {
        return Err(FitError::TooFewPoints { count: m });
    }
    check_derivative_count(start_derivatives, degree - 1)?;
    check_derivative_count(end_derivatives, degree - 1)?;
    let count = m + start_derivatives + end_derivatives;
    let needed = degree + 1;
    if count < needed {
        return Err(FitError::TooFewConditions { count, needed });
    }
    for (index, &t) in parameters.iter().enumerate() {
        if !t.is_finite() {
            return Err(FitError::NonFiniteParameter { index });
        }
        if index > 0 && t < parameters[index - 1] {
            return Err(FitError::ParametersNotSorted { index });
        }
        if index > 0 && t == parameters[index - 1] {
            return Err(FitError::RepeatedParameter { index });
        }
    }

    let (first, last) = (parameters[0], parameters[m - 1]);
    let mut sites = vec![first; start_derivatives];
    sites.extend_from_slice(parameters);
    sites.extend(std::iter::repeat_n(last, end_derivatives));

    let mut knots = vec![first; degree + 1];
    // Neither the first nor the last site is in a window.
    for window in sites[1..count - 1].windows(degree) {
        // Each window is summed afresh and in order. Its terms are then at
        // least those of the window before, and so is the rounded sum. A
        // rounded mean can leave its window when the parameters are ulps
        // apart, so it is put back.
        let mean = window.iter().sum::<f64>() / degree as f64;
        knots.push(mean.clamp(window[0], window[degree - 1]));
    }
    knots.extend(std::iter::repeat_n(last, degree + 1));
    Ok(KnotVector::new(degree, knots)?)
}

/// The control points of the spline on `knots` that takes `rows[i]` at
/// `parameters[i]` and has the given derivatives at its ends, whose meaning
/// and order are those of [`EndCondition::Fixed`].
///
/// The first and last control points are the first and last rows, bit for
/// bit. The other rows are met to rounding, and this is checked. As in
/// [`least_squares_control_points`], each column is fitted on its own, a
/// constant column with zero derivatives stays constant bit for bit, and
/// equal input gives equal bits.
///
/// # Weighted rows
///
/// A row can be a point times its weight followed by the weight, which is
/// how rational sections are lofted. Give the sections one
/// [`Parameterization`](crate::Parameterization) and one
/// [`interpolation_knots`], then call this with `K = 4` for each control
/// point of a section, on its rows `(w x, w y, w z, w)` across the sections.
/// End derivatives are those of the weighted coordinates, with the weight's
/// own derivative last. A row shared by two surfaces comes out the same in
/// both, since each call is a solve of its own.
///
/// The weights that come back can be zero or negative even if all that went
/// in were positive: check them before dividing. Copy the first and last
/// sections from their source, because `(w x) / w` can differ from `x` in
/// the last bit.
///
/// # Errors
///
/// Fails, in this order, with:
///
/// 1. [`FitError::PointCountMismatch`] if there is not one row for each
///    parameter;
/// 2. [`FitError::TooFewPoints`] for fewer than two;
/// 3. [`FitError::TooManyDerivatives`] if an end, the start first, has more
///    derivatives than the degree;
/// 4. [`FitError::ConditionCountMismatch`] if rows and derivatives together
///    are not as many as the knots' control points;
/// 5. [`FitError::EndParameterMismatch`] if the first parameter is not
///    exactly the domain's start, or the last its end;
/// 6. the errors of [`least_squares_control_points`] from
///    [`FitError::NonFinitePoint`] on. A repeated parameter shows as
///    [`FitError::SchoenbergWhitney`];
/// 7. [`FitError::NotInterpolated`] for the first row missed in some column
///    by more than [`INTERPOLATION_RESIDUAL_MAX`] times the largest
///    magnitude in that column, among the rows and the control points that
///    the end conditions determine. The miss includes what rounding may hide.
///
/// The last one is the sign of data this degree cannot carry: the control
/// points have grown far past the data, because the degree is high or the
/// parameters are much more uneven than the data.
pub fn interpolate_control_points<const K: usize>(
    knots: &KnotVector,
    parameters: &[f64],
    rows: &[[f64; K]],
    start_derivatives: &[[f64; K]],
    end_derivatives: &[[f64; K]],
) -> Result<Vec<[f64; K]>, FitError> {
    check_point_count(parameters.len(), rows.len())?;
    let m = rows.len();
    if m < 2 {
        return Err(FitError::TooFewPoints { count: m });
    }
    let (s, e) = (start_derivatives.len(), end_derivatives.len());
    check_derivative_count(s, knots.degree())?;
    check_derivative_count(e, knots.degree())?;
    let expected = knots.control_point_count();
    let found = m + s + e;
    if found != expected {
        return Err(FitError::ConditionCountMismatch { expected, found });
    }
    let domain = knots.domain();
    for (parameter, knot) in [
        (parameters[0], domain.start()),
        (parameters[m - 1], domain.end()),
    ] {
        if parameter != knot {
            return Err(FitError::EndParameterMismatch { parameter, knot });
        }
    }

    // As many free control points as rows between the ends, so the least
    // residual is 0.
    let control = least_squares_control_points(
        knots,
        parameters,
        rows,
        EndCondition::Fixed {
            position: rows[0],
            derivatives: start_derivatives,
        },
        EndCondition::Fixed {
            position: rows[m - 1],
            derivatives: end_derivatives,
        },
    )?;

    let fixed = control[..=s].iter().chain(&control[expected - 1 - e..]);
    let mut limits = [0.0f64; K];
    for row in rows.iter().chain(fixed) {
        for k in 0..K {
            limits[k] = limits[k].max(row[k].abs());
        }
    }
    for limit in &mut limits {
        *limit *= INTERPOLATION_RESIDUAL_MAX;
    }
    check_residuals(knots, parameters, rows, &control, &limits)?;
    Ok(control)
}

/// The curve of this degree through `points` at `parameters`, with the given
/// derivatives at its ends and weights all 1.
///
/// It is smooth: its first `degree - 1` derivatives are continuous, and at degree
/// 3 so is its curvature, unless it stops. Between two points it can bulge or
/// turn back, and leave the range of the points, above all where the spacing is
/// uneven or the points turn sharply.
/// [`curve_sag_bound`](crate::curve_sag_bound) bounds how far it is from the
/// straight lines between them.
/// [`interpolate_curve_local`](crate::interpolate_curve_local) stays within a
/// quarter of each gap from them, but its curvature jumps at the points.
///
/// Fails with [`FitError::PointCountMismatch`] if there is not one point for
/// each parameter, then as [`interpolation_knots`], which makes the knots,
/// then as [`interpolate_control_points`].
pub fn interpolate_curve(
    degree: usize,
    parameters: &[f64],
    points: &[Point3],
    start_derivatives: &[Vector3],
    end_derivatives: &[Vector3],
) -> Result<NurbsCurve, FitError> {
    check_point_count(parameters.len(), points.len())?;
    let (s, e) = (start_derivatives.len(), end_derivatives.len());
    let knots = interpolation_knots(degree, parameters, s, e)?;
    let control = interpolate_control_points(
        &knots,
        parameters,
        &point_rows(points),
        &vector_rows(start_derivatives),
        &vector_rows(end_derivatives),
    )?;
    curve_from_rows(knots, &control)
}

/// The same as [`interpolate_curve`] for a curve in a surface's parameter
/// space: points and derivatives are in the surface's `(u, v)`.
pub fn interpolate_curve_2d(
    degree: usize,
    parameters: &[f64],
    points: &[Point2],
    start_derivatives: &[Vector2],
    end_derivatives: &[Vector2],
) -> Result<NurbsCurve2, FitError> {
    check_point_count(parameters.len(), points.len())?;
    let (s, e) = (start_derivatives.len(), end_derivatives.len());
    let knots = interpolation_knots(degree, parameters, s, e)?;
    let control = interpolate_control_points(
        &knots,
        parameters,
        &point_rows_2d(points),
        &vector_rows_2d(start_derivatives),
        &vector_rows_2d(end_derivatives),
    )?;
    curve_from_rows_2d(knots, &control)
}

/// Fails if a residual is not finite, then if one is over its column's limit.
///
/// The rank check does not make this needless. The solution leaves residuals
/// of about an ulp of the control points, and those can be many orders of
/// magnitude larger than the data while the system still has full rank.
///
/// The residual counts the rounding of its own sum. Without that, large control
/// points could cancel to a residual of 0 by the same rounding that the solution
/// was made with, and hide a miss.
fn check_residuals<const K: usize>(
    knots: &KnotVector,
    parameters: &[f64],
    rows: &[[f64; K]],
    control: &[[f64; K]],
    limits: &[f64; K],
) -> Result<(), FitError> {
    let mut missed = None;
    for (index, (&t, row)) in parameters.iter().zip(rows).enumerate() {
        let basis = knots.basis_functions(t)?;
        for k in 0..K {
            let (mut sum, mut size) = (0.0, 0.0);
            for (b, c) in basis.values.iter().zip(&control[basis.first()..]) {
                let term = b * (c[k] - row[k]);
                sum += term;
                size += term.abs();
            }
            let residual = sum.abs() + SUM_ROUNDING * size;
            if !residual.is_finite() {
                return Err(FitError::Overflow);
            }
            let limit = limits[k];
            if missed.is_none() && misses(residual, limit) {
                missed = Some(FitError::NotInterpolated {
                    index,
                    residual,
                    limit,
                });
            }
        }
    }
    missed.map_or(Ok(()), Err)
}

fn misses(residual: f64, limit: f64) -> bool {
    residual > limit
}

#[cfg(test)]
mod tests {
    //! The comparison with the limit. A residual is rounding error, so no
    //! input through the public API puts one exactly at the limit.

    use super::misses;

    #[test]
    fn a_residual_exactly_at_the_limit_passes() {
        for limit in [1e-12, 1.0] {
            assert!(!misses(limit, limit));
            assert!(misses(f64::next_up(limit), limit));
            assert!(!misses(f64::next_down(limit), limit));
        }
        assert!(!misses(0.0, 0.0));
    }
}
