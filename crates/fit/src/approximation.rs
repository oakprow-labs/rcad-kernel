use crate::least_squares::solve_keeping_basis;
use crate::least_squares::{
    check_derivative_count, check_point_count, curve_from_rows, curve_from_rows_2d, point_row,
    point_row_2d, point_rows, point_rows_2d, row_condition, vector_rows, vector_rows_2d,
};
#[cfg(doc)]
use crate::least_squares_control_points;
use crate::{EndCondition, FitError, FitTolerance};
use geometry::{Point2, Point3, Vector2, Vector3};
use nurbs::{BasisValues, KnotVector, MAX_DEGREE, NurbsCurve, NurbsCurve2, NurbsError};
use std::fmt;

/// When an approximation is good enough, and how many knots it may use.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ApproximationLimits {
    /// The largest residual accepted at any data point. A residual exactly at
    /// it is accepted.
    pub tolerance: FitTolerance,
    /// The most interior knots. The curve has at most `degree + 1` control
    /// points more than this.
    pub max_interior_knots: usize,
}

/// Why an approximation stopped short of its tolerance.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum StopReason {
    /// Every interior knot allowed was used.
    KnotBudget,
    /// No data parameter is left for a knot in the spans of any point that is
    /// over the tolerance. Points at one parameter but further apart than
    /// twice the tolerance always end here, if no other limit is met first.
    Stalled,
    /// The next knot would leave basis function `basis` without a parameter
    /// of its own: there are too few data points for more knots.
    SchoenbergWhitney { basis: usize },
    /// The next knot would leave control point `column` barely determined,
    /// because parameters there are almost equal.
    RankDeficient { ratio: f64, column: usize },
}

impl fmt::Display for StopReason {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::KnotBudget => write!(f, "no more knots are allowed"),
            Self::Stalled => write!(
                f,
                "no data parameter is left for a knot beside the points over it"
            ),
            Self::SchoenbergWhitney { basis } => write!(
                f,
                "one more knot leaves basis function {basis} without a parameter of its own"
            ),
            Self::RankDeficient { ratio, column } => write!(
                f,
                "one more knot makes the system nearly singular at column {column}: \
                 min |R_ii| / max |R_ii| is {ratio}"
            ),
        }
    }
}

/// What [`approximate_control_points`] gives.
#[derive(Debug, Clone, PartialEq)]
pub struct RowApproximation<const K: usize> {
    pub knots: KnotVector,
    pub control_points: Vec<[f64; K]>,
    /// The largest distance from a row to the spline at its parameter.
    pub max_residual: f64,
    /// The row it belongs to, the first if several tie.
    pub worst_point: usize,
}

/// What [`approximate_curve`] gives.
#[derive(Debug, Clone, PartialEq)]
pub struct CurveApproximation {
    pub curve: NurbsCurve,
    /// The largest distance from a point to the curve at its parameter.
    pub max_residual: f64,
    /// The point it belongs to, the first if several tie.
    pub worst_point: usize,
}

/// What [`approximate_curve_2d`] gives, in the surface's `(u, v)`.
#[derive(Debug, Clone, PartialEq)]
pub struct CurveApproximation2 {
    pub curve: NurbsCurve2,
    /// The largest distance from a point to the curve at its parameter.
    pub max_residual: f64,
    /// The point it belongs to, the first if several tie.
    pub worst_point: usize,
}

/// One spline's data for
/// [`approximate_shared_control_points`](crate::approximate_shared_control_points).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RowSet<'a, const K: usize> {
    pub parameters: &'a [f64],
    pub rows: &'a [[f64; K]],
    pub start: EndCondition<'a, [f64; K]>,
    pub end: EndCondition<'a, [f64; K]>,
}

pub(crate) struct Refined<const K: usize> {
    pub knots: KnotVector,
    pub control_points: Vec<Vec<[f64; K]>>,
    pub max_residual: f64,
    pub worst: (usize, usize),
}

/// A spline of `degree` that passes within a tolerance of every row, with
/// knots only where it needs them.
///
/// It starts with no interior knot and the domain
/// `[parameters[0], parameters[last]]`, and fits by
/// [`least_squares_control_points`]. While a row is over the tolerance, it
/// adds one knot in the span of the worst row and fits again. The knot is the
/// row's own parameter, or the data parameter nearest to the middle of the
/// span if the row is in the outer quarter of it. Every interior knot is thus
/// a data parameter, and none is repeated.
///
/// At degree 2 or more, a corner in the data therefore takes many knots to get
/// near, and between the rows it is still rounded off. It is best fitted as two
/// sides, with the corner as the [fixed](EndCondition::Fixed) end of both, and
/// joined with [`NurbsCurve::join`] or [`NurbsCurve2::join`].
///
/// The end conditions are met exactly, whatever the tolerance. If they
/// determine more than `degree + 1` control points, the fit starts with just
/// enough interior knots for them, spread evenly over the data parameters.
///
/// The residual of a row is the distance from it to the spline at its
/// parameter. It says nothing about the curve between the data: for that, see
/// [`curve_sag_bound`](crate::curve_sag_bound).
///
/// Fails, in this order, with:
///
/// 1. [`NurbsError::InvalidDegree`] in [`FitError::Nurbs`];
/// 2. [`FitError::PointCountMismatch`] if there is not one row for each
///    parameter;
/// 3. [`FitError::TooFewPoints`] for fewer than two;
/// 4. at the first faulty parameter, [`FitError::NonFiniteParameter`], or
///    [`FitError::ParametersNotSorted`] if it is smaller than the one before;
/// 5. [`FitError::EmptyDomain`] if the first and last parameter are equal;
/// 6. [`NurbsError::KnotOutOfRange`] in [`FitError::Nurbs`] if one of them is
///    beyond [`MAX_KNOT`](nurbs::MAX_KNOT);
/// 7. [`FitError::TooManyDerivatives`] if an end, the start first, has more
///    derivatives than the degree;
/// 8. [`FitError::TooManyEndConditions`] if the ends determine more control
///    points than the curve may have, with every knot allowed and every data
///    parameter used;
/// 9. the errors of [`least_squares_control_points`] from
///    [`FitError::NonFinitePoint`] on, from the first fit. The same errors
///    after a knot was added are a [`StopReason`], except for
///    [`FitError::Overflow`];
/// 10. [`FitError::ToleranceNotMet`], with the reason and what was reached.
pub fn approximate_control_points<const K: usize>(
    degree: usize,
    parameters: &[f64],
    rows: &[[f64; K]],
    start: EndCondition<'_, [f64; K]>,
    end: EndCondition<'_, [f64; K]>,
    limits: ApproximationLimits,
) -> Result<RowApproximation<K>, FitError> {
    let set = RowSet {
        parameters,
        rows,
        start,
        end,
    };
    let refined = refine(degree, &[set], limits)?;
    Ok(RowApproximation {
        knots: refined.knots,
        control_points: refined.control_points.into_iter().flatten().collect(),
        max_residual: refined.max_residual,
        worst_point: refined.worst.1,
    })
}

/// The curve of `degree`, with weights all 1, that passes within a tolerance
/// of every point: [`approximate_control_points`] with a point for a row.
/// Its rules and errors hold here too.
pub fn approximate_curve(
    degree: usize,
    parameters: &[f64],
    points: &[Point3],
    start: EndCondition<'_, Point3, Vector3>,
    end: EndCondition<'_, Point3, Vector3>,
    limits: ApproximationLimits,
) -> Result<CurveApproximation, FitError> {
    let (starts, ends) = (
        vector_rows(start.derivatives()),
        vector_rows(end.derivatives()),
    );
    let fit = approximate_control_points(
        degree,
        parameters,
        &point_rows(points),
        row_condition(&start, point_row, &starts),
        row_condition(&end, point_row, &ends),
        limits,
    )?;
    Ok(CurveApproximation {
        curve: curve_from_rows(fit.knots, &fit.control_points)?,
        max_residual: fit.max_residual,
        worst_point: fit.worst_point,
    })
}

/// The same as [`approximate_curve`] for a curve in a surface's parameter
/// space: points, derivatives and the tolerance are in the surface's `(u, v)`.
pub fn approximate_curve_2d(
    degree: usize,
    parameters: &[f64],
    points: &[Point2],
    start: EndCondition<'_, Point2, Vector2>,
    end: EndCondition<'_, Point2, Vector2>,
    limits: ApproximationLimits,
) -> Result<CurveApproximation2, FitError> {
    let (starts, ends) = (
        vector_rows_2d(start.derivatives()),
        vector_rows_2d(end.derivatives()),
    );
    let fit = approximate_control_points(
        degree,
        parameters,
        &point_rows_2d(points),
        row_condition(&start, point_row_2d, &starts),
        row_condition(&end, point_row_2d, &ends),
        limits,
    )?;
    Ok(CurveApproximation2 {
        curve: curve_from_rows_2d(fit.knots, &fit.control_points)?,
        max_residual: fit.max_residual,
        worst_point: fit.worst_point,
    })
}

/// Adds one knot at a time, shared by all of `sets`, until every row of every
/// set is within the tolerance.
pub(crate) fn refine<const K: usize>(
    degree: usize,
    sets: &[RowSet<'_, K>],
    limits: ApproximationLimits,
) -> Result<Refined<K>, FitError> {
    let (first, last) = check_sets(degree, sets)?;
    // Where a knot may go.
    let mut places: Vec<f64> = sets
        .iter()
        .flat_map(|set| set.parameters)
        .copied()
        .filter(|&t| first < t && t < last)
        .collect();
    places.sort_by(f64::total_cmp);
    places.dedup();

    let tolerance = limits.tolerance.distance();
    let mut interior = first_interior_knots(degree, sets, &places, limits.max_interior_knots)?;
    let mut knots = clamped(degree, first, last, &interior)?;
    let (mut control_points, mut basis) = fit_all(&knots, sets)?;
    loop {
        let misses = misses(&knots, sets, &control_points, &basis)?;
        // The first of the largest.
        let worst = misses.iter().copied().min_by(|a, b| b.0.total_cmp(&a.0));
        let worst = worst.ok_or(FitError::NoCurves)?;
        let (max_residual, set, row) = worst;
        if meets(max_residual, tolerance) {
            return Ok(Refined {
                knots,
                control_points,
                max_residual,
                worst: (set, row),
            });
        }
        let stop = |reason| FitError::ToleranceNotMet {
            reason,
            achieved: max_residual,
            tolerance,
            interior_knots: interior.len(),
        };
        if interior.len() >= limits.max_interior_knots {
            return Err(stop(StopReason::KnotBudget));
        }
        let place = |set: usize, row: usize| {
            place_for(knots.as_slice(), &places, sets[set].parameters[row])
        };
        let knot =
            knot_for(&misses, worst, tolerance, place).ok_or_else(|| stop(StopReason::Stalled))?;
        let mut more = interior.clone();
        more.insert(more.partition_point(|&u| u < knot), knot);
        let more_knots = clamped(degree, first, last, &more)?;
        (control_points, basis) = fit_all(&more_knots, sets).map_err(|error| match error {
            FitError::SchoenbergWhitney { basis } => stop(StopReason::SchoenbergWhitney { basis }),
            FitError::RankDeficient { ratio, column } => {
                stop(StopReason::RankDeficient { ratio, column })
            }
            other => other,
        })?;
        (interior, knots) = (more, more_knots);
    }
}

/// The errors in the arguments that need no fit, and the domain.
fn check_sets<const K: usize>(
    degree: usize,
    sets: &[RowSet<'_, K>],
) -> Result<(f64, f64), FitError> {
    if degree == 0 || degree > MAX_DEGREE {
        return Err(NurbsError::InvalidDegree { degree }.into());
    }
    let mut domain = None;
    for (curve, set) in sets.iter().enumerate() {
        check_point_count(set.parameters.len(), set.rows.len())?;
        let count = set.rows.len();
        if count < 2 {
            return Err(FitError::TooFewPoints { count });
        }
        for (index, &t) in set.parameters.iter().enumerate() {
            if !t.is_finite() {
                return Err(FitError::NonFiniteParameter { index });
            }
            if index > 0 && t < set.parameters[index - 1] {
                return Err(FitError::ParametersNotSorted { index });
            }
        }
        let ends = (set.parameters[0], set.parameters[count - 1]);
        if ends.0 == ends.1 {
            return Err(FitError::EmptyDomain { parameter: ends.0 });
        }
        if *domain.get_or_insert(ends) != ends {
            return Err(FitError::DomainMismatch { curve });
        }
    }
    let (first, last) = domain.ok_or(FitError::NoCurves)?;
    // Refuses an end beyond `MAX_KNOT` before anything else is looked at.
    clamped(degree, first, last, &[])?;
    for set in sets {
        check_derivative_count(set.start.derivatives().len(), degree)?;
        check_derivative_count(set.end.derivatives().len(), degree)?;
    }
    Ok((first, last))
}

/// The interior knots to start from: none, unless an end condition needs
/// more control points than a single span has.
fn first_interior_knots<const K: usize>(
    degree: usize,
    sets: &[RowSet<'_, K>],
    places: &[f64],
    budget: usize,
) -> Result<Vec<f64>, FitError> {
    let available = budget.min(places.len());
    let mut needed = 0;
    for set in sets {
        let count = set.start.control_point_count() + set.end.control_point_count();
        let max = degree + 1 + available;
        if count > max {
            return Err(FitError::TooManyEndConditions { count, max });
        }
        needed = needed.max(count.saturating_sub(degree + 1));
    }
    Ok((1..=needed)
        .map(|j| places[j * (places.len() + 1) / (needed + 1) - 1])
        .collect())
}

pub(crate) fn clamped(
    degree: usize,
    first: f64,
    last: f64,
    interior: &[f64],
) -> Result<KnotVector, FitError> {
    let mut knots = vec![first; degree + 1];
    knots.extend_from_slice(interior);
    knots.extend(std::iter::repeat_n(last, degree + 1));
    Ok(KnotVector::new(degree, knots)?)
}

/// The control points of each set, and the basis values that each fit kept.
type Fitted<const K: usize> = (Vec<Vec<[f64; K]>>, Vec<Vec<BasisValues>>);

fn fit_all<const K: usize>(
    knots: &KnotVector,
    sets: &[RowSet<'_, K>],
) -> Result<Fitted<K>, FitError> {
    let fit = |s: &RowSet<'_, K>| {
        let mut kept = Vec::new();
        let control = solve_keeping_basis(knots, s.parameters, s.rows, s.start, s.end, &mut kept)?;
        Ok((control, kept))
    };
    let fitted: Result<Vec<_>, FitError> = sets.iter().map(fit).collect();
    Ok(fitted?.into_iter().unzip())
}

/// The residual, set and index of every row, in the order of sets and rows.
fn misses<const K: usize>(
    knots: &KnotVector,
    sets: &[RowSet<'_, K>],
    control_points: &[Vec<[f64; K]>],
    kept: &[Vec<BasisValues>],
) -> Result<Vec<(f64, usize, usize)>, FitError> {
    let mut all = Vec::new();
    for (s, ((set, control), kept)) in sets.iter().zip(control_points).zip(kept).enumerate() {
        for (i, (&t, row)) in set.parameters.iter().zip(set.rows).enumerate() {
            let fresh;
            let basis = match kept.get(i) {
                Some(basis) => basis,
                None => {
                    fresh = knots.basis_functions(t)?;
                    &fresh
                }
            };
            let mut miss = [0.0; K];
            for (b, c) in basis.values.iter().zip(&control[basis.first()..]) {
                for k in 0..K {
                    miss[k] += b * (c[k] - row[k]);
                }
            }
            all.push((norm(miss)?, s, i));
        }
    }
    Ok(all)
}

/// The knot for the worst of the `misses` over the tolerance that `place` has
/// one for. `misses` is `(residual, set, row)` in the order of sets and rows,
/// `worst` the first of the largest. Among equal residuals the earlier row is
/// looked at first.
fn knot_for(
    misses: &[(f64, usize, usize)],
    worst: (f64, usize, usize),
    tolerance: f64,
    place: impl Fn(usize, usize) -> Option<f64>,
) -> Option<f64> {
    if meets(worst.0, tolerance) {
        return None;
    }
    // The worst row almost always has a place, so the others are only sorted
    // when it has none.
    place(worst.1, worst.2).or_else(|| {
        let mut over: Vec<_> = misses
            .iter()
            .copied()
            .filter(|&(residual, ..)| !meets(residual, tolerance))
            .collect();
        // Stable, so equal residuals keep their order.
        over.sort_by(|a, b| b.0.total_cmp(&a.0));
        over.iter().find_map(|&(_, set, row)| place(set, row))
    })
}

/// Where to add a knot for a row at `at`: one of `places`, which are sorted,
/// inside the span that holds `at`. `None` if that span has no place left.
///
/// A knot at the worst row itself follows a corner in the data. Near an end
/// of the span it would leave a sliver, and the next worst row would be in
/// the rest of the span again, so the span is halved instead. A row on a knot
/// has two spans: the longer is taken, the first of equal ones, and the other
/// if it has no place.
pub(crate) fn place_for(knots: &[f64], places: &[f64], at: f64) -> Option<f64> {
    let (below, above) = (
        knots.partition_point(|&u| u < at),
        knots.partition_point(|&u| u <= at),
    );
    let lo = knots[below.saturating_sub(1)];
    let hi = knots[above.min(knots.len() - 1)];
    let on_knot = below < above;
    let spans = match (on_knot, hi - at > at - lo) {
        (false, _) => [Some((lo, hi)), None],
        (true, false) => [Some((lo, at)), Some((at, hi))],
        (true, true) => [Some((at, hi)), Some((lo, at))],
    };
    spans.into_iter().flatten().find_map(|(a, b)| {
        let quarter = 0.25 * (b - a);
        if !on_knot && at - a >= quarter && b - at >= quarter {
            return Some(at);
        }
        let middle = a + 0.5 * (b - a);
        // The first of equally near places.
        places
            .iter()
            .copied()
            .filter(|&t| a < t && t < b)
            .min_by(|x, y| (x - middle).abs().total_cmp(&(y - middle).abs()))
    })
}

pub(crate) fn meets(residual: f64, tolerance: f64) -> bool {
    residual <= tolerance
}

/// The length of `v`, scaled so that no square overflows or underflows.
pub(crate) fn norm<const K: usize>(v: [f64; K]) -> Result<f64, FitError> {
    if v.iter().any(|x| !x.is_finite()) {
        return Err(FitError::Overflow);
    }
    let m = v.iter().fold(0.0f64, |m, x| m.max(x.abs()));
    if m == 0.0 {
        return Ok(0.0);
    }
    let length = m * v.iter().map(|x| (x / m) * (x / m)).sum::<f64>().sqrt();
    if length.is_finite() {
        Ok(length)
    } else {
        Err(FitError::Overflow)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_tolerance_is_met_at_and_under_not_over() {
        for x in [1e-12, 1.0, 3.5e-300] {
            assert!(meets(x, x));
            assert!(meets(x.next_down(), x));
            assert!(!meets(x.next_up(), x));
        }
        assert!(meets(0.0, f64::MIN_POSITIVE));
    }

    #[test]
    fn a_knot_is_placed_in_the_span_of_the_row() {
        let knots = [0.0, 0.0, 4.0, 16.0, 24.0, 24.0];
        let places: Vec<f64> = (1..24).map(f64::from).collect();
        let place = |at| place_for(&knots, &places, at);
        // Inside the span 4..16: its own place from the quarter on, inclusive.
        assert_eq!(place(7.0), Some(7.0));
        assert_eq!(place(6.0), Some(10.0));
        assert_eq!(place(13.0), Some(13.0));
        assert_eq!(place(14.0), Some(10.0));
        // On a knot: the middle of the longer span, whichever side it is.
        assert_eq!(place(4.0), Some(10.0));
        assert_eq!(place(16.0), Some(10.0));
        // At the ends of the domain.
        assert_eq!(place(0.0), Some(2.0));
        assert_eq!(place(24.0), Some(20.0));
    }

    #[test]
    fn ties_and_empty_spans_when_placing_a_knot() {
        let knots = [0.0, 0.0, 8.0, 16.0, 16.0];
        // Equal spans: the first. Equally near to its middle: the lower.
        assert_eq!(place_for(&knots, &[3.0, 5.0, 8.0, 12.0], 8.0), Some(3.0));
        // The first has no place: the other.
        assert_eq!(place_for(&knots, &[8.0, 9.0], 8.0), Some(9.0));
        assert_eq!(place_for(&knots, &[8.0], 8.0), None);
        // The longer span has no place: the shorter, on either side of the row.
        let longer_above = [0.0, 0.0, 8.0, 24.0, 24.0];
        assert_eq!(place_for(&longer_above, &[3.0, 8.0], 8.0), Some(3.0));
        let longer_below = [0.0, 0.0, 16.0, 24.0, 24.0];
        assert_eq!(place_for(&longer_below, &[16.0, 21.0], 16.0), Some(21.0));
        // A row at an end whose only span is empty.
        assert_eq!(place_for(&knots, &[8.0, 9.0], 0.0), None);
    }

    #[test]
    fn the_knot_is_the_one_a_full_sort_gives() {
        let residuals = [1.0, 3.0, 2.0, 3.0, 0.5, 2.0, 3.0];
        let misses: Vec<(f64, usize, usize)> = residuals
            .iter()
            .enumerate()
            .map(|(i, &r)| (r, i / 4, i % 4))
            .collect();
        let mut sorted = misses.clone();
        sorted.sort_by(|a, b| b.0.total_cmp(&a.0));
        // Every set of rows that have a place, and tolerances at, just under
        // and just over a residual.
        for with_place in 0..1u32 << misses.len() {
            let place = |set: usize, row: usize| {
                let i = 4 * set + row;
                (with_place >> i & 1 == 1).then_some(i as f64)
            };
            for tolerance in [0.5, 2.0, 2.0f64.next_down(), 2.0f64.next_up()] {
                let direct = sorted
                    .iter()
                    .take_while(|&&(residual, ..)| !meets(residual, tolerance))
                    .find_map(|&(_, set, row)| place(set, row));
                assert_eq!(
                    knot_for(&misses, sorted[0], tolerance, place),
                    direct,
                    "rows {with_place:b} tolerance {tolerance}"
                );
            }
        }
    }

    /// The basis values that a fit keeps for the residuals are those at each
    /// parameter, also of a row that only the fixed control points have a say
    /// in, and the residuals are the same with them as without.
    #[test]
    fn residuals_from_the_basis_values_of_the_fit_are_those_worked_out_afresh() {
        let knots = clamped(3, 0.0, 1.0, &[0.25, 0.5, 0.5]).unwrap();
        let parameters = [
            0.0,
            0.0,
            0.25_f64.next_down(),
            0.25,
            0.25_f64.next_up(),
            0.3,
            0.5,
            0.5,
            0.7,
            0.9,
            1.0,
        ];
        let rows: Vec<_> = parameters.iter().map(|&t| [t * t, 1.0 - t]).collect();
        let fixed = |position| EndCondition::Fixed {
            position,
            derivatives: &[],
        };
        let free = RowSet {
            parameters: &parameters,
            rows: &rows,
            start: EndCondition::Free,
            end: EndCondition::Free,
        };
        let held = RowSet {
            start: fixed([0.0, 1.0]),
            end: fixed([1.0, 0.0]),
            ..free
        };
        let sets = [free, held];
        let (control, kept) = fit_all(&knots, &sets).unwrap();
        let bits = |values: &[f64]| values.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        for kept in &kept {
            assert_eq!(kept.len(), parameters.len());
            for (basis, &t) in kept.iter().zip(&parameters) {
                let own = knots.basis_functions(t).unwrap();
                assert_eq!(basis.span, own.span, "{t}");
                assert_eq!(bits(&basis.values), bits(&own.values), "{t}");
            }
        }
        let residuals = |kept: &[Vec<BasisValues>]| {
            let found = misses(&knots, &sets, &control, kept).unwrap();
            found
                .into_iter()
                .map(|(r, set, row)| (r.to_bits(), set, row))
                .collect::<Vec<_>>()
        };
        assert_eq!(residuals(&kept), residuals(&[Vec::new(), Vec::new()]));
    }

    /// Where the ends fix every control point the fit looks at no parameter, so
    /// the residuals work the basis values out.
    #[test]
    fn a_fit_with_every_control_point_fixed_keeps_no_basis_values() {
        let knots = clamped(1, 0.0, 1.0, &[]).unwrap();
        let fixed = |position| EndCondition::Fixed {
            position,
            derivatives: &[],
        };
        let sets = [RowSet {
            parameters: &[0.0, 0.5, 1.0],
            rows: &[[0.0], [3.0], [2.0]],
            start: fixed([0.0]),
            end: fixed([2.0]),
        }];
        let (control, kept) = fit_all(&knots, &sets).unwrap();
        assert!(kept[0].is_empty());
        let found = misses(&knots, &sets, &control, &kept).unwrap();
        assert_eq!(found, [(0.0, 0, 0), (2.0, 0, 1), (0.0, 0, 2)]);
    }

    #[test]
    fn the_norm_does_not_overflow_or_underflow() {
        assert_eq!(norm([3.0, 4.0]).unwrap(), 5.0);
        assert_eq!(norm([0.0, 0.0]).unwrap(), 0.0);
        let big = norm([1e200, 1e200]).unwrap();
        assert!((big / 1e200 - std::f64::consts::SQRT_2).abs() < 4e-16);
        assert_eq!(norm([5e-324, 0.0]).unwrap(), 5e-324);
        // sqrt(2) * MAX is not an f64.
        assert!(matches!(
            norm([f64::MAX, f64::MAX]),
            Err(FitError::Overflow)
        ));
        assert!(matches!(
            norm([f64::INFINITY, 0.0]),
            Err(FitError::Overflow)
        ));
    }
}
