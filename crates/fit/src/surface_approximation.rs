use crate::approximation::{StopReason, clamped, meets, norm, place_for};
use crate::grid::{HeldSides, check_finite, check_grid_count, fit_net, surface_from_rows};
use crate::least_squares::point_rows;
use crate::{Direction, FitError, FitTolerance, ParameterFault};
use geometry::Point3;
use nurbs::{KnotVector, MAX_DEGREE, NurbsError, NurbsSurface};

/// When a surface approximation is good enough, and how many knots it may use.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceLimits {
    /// The largest residual accepted at any grid point. A residual exactly at
    /// it is accepted.
    pub tolerance: FitTolerance,
    pub max_u_interior_knots: usize,
    pub max_v_interior_knots: usize,
}

/// What [`approximate_surface_control_points`] gives.
#[derive(Debug, Clone, PartialEq)]
pub struct GridApproximation<const K: usize> {
    pub u_knots: KnotVector,
    pub v_knots: KnotVector,
    /// Control point `(i, j)` is at `i * nv + j`.
    pub control_points: Vec<[f64; K]>,
    /// The largest distance from a row to the surface at its parameters.
    pub max_residual: f64,
    /// The `u` and `v` index of the row it belongs to, the first if several
    /// tie.
    pub worst: (usize, usize),
}

/// What [`approximate_surface`] gives.
#[derive(Debug, Clone, PartialEq)]
pub struct SurfaceApproximation {
    pub surface: NurbsSurface,
    /// The largest distance from a point to the surface at its parameters.
    pub max_residual: f64,
    /// The `u` and `v` index of the point it belongs to, the first if several
    /// tie.
    pub worst: (usize, usize),
}

/// One fit: its knots, `u` first, its net, and the residual of every row with
/// its `u` and `v` index, the largest first.
struct Fit<const K: usize> {
    interior: [Vec<f64>; 2],
    knots: [KnotVector; 2],
    control_points: Vec<[f64; K]>,
    residuals: Vec<(f64, [usize; 2])>,
}

/// A surface that passes within a tolerance of every row of a grid, with knots
/// only where it needs them. Row `(k, l)` is `rows[k * v_count + l]`, where
/// `v_count` is the number of `v_parameters`.
///
/// It starts with no interior knot and the domain from the first to the last
/// parameter of each direction, and fits by
/// [`least_squares_surface_control_points`]. While a row is over the
/// tolerance, it tries one more knot in `u` and one more in `v`, each placed as
/// [`approximate_control_points`](crate::approximate_control_points) places
/// one, and keeps the fit with the smaller sum of squared residuals, or the one
/// in `u` if they are equal. Every interior knot is a data parameter, and none
/// is repeated.
///
/// A knot never makes that sum larger, but for rounding. It can make the
/// largest residual larger, so a stop reports the last fit and not always the
/// best one.
///
/// A stop gives no fit. To get one, ask again with `achieved` as the tolerance.
/// That often takes fewer knots, since it ends at the first fit that is near
/// enough. Now and then it stops as well, because a knot goes only where a row is
/// over the tolerance. The `achieved` it then gives is larger, and can be asked
/// for in turn.
///
/// The residual of a row is the distance from it to the surface at its
/// parameters. It says nothing about the surface between them. Where two
/// parameters are very close together that can swing far, with no error, so merge
/// such lines of the grid first.
///
/// No boundary is fixed, not even a side of equal rows, which need not be a
/// point. [`approximate_surface`] keeps a side that is one point.
///
/// Fails, in this order, with:
///
/// 1. [`NurbsError::InvalidDegree`] in [`FitError::Nurbs`], `u_degree` first;
/// 2. [`FitError::GridCountMismatch`] unless `rows.len()` is the product of
///    the parameter counts;
/// 3. [`FitError::TooFewPoints`] for fewer than two parameters, `u` first;
/// 4. for `u`, then for `v`: [`FitError::GridParameters`] at the first
///    parameter that is [`NonFinite`](ParameterFault::NonFinite) or
///    [`NotSorted`](ParameterFault::NotSorted), then
///    [`EmptyDomain`](ParameterFault::EmptyDomain), then
///    [`NurbsError::KnotOutOfRange`] in [`FitError::Nurbs`] for an end beyond
///    [`MAX_KNOT`](nurbs::MAX_KNOT);
/// 5. the errors of [`least_squares_surface_control_points`] from
///    [`FitError::NonFinitePoint`] on, from the first fit. After a knot was
///    added, the same errors rule out that knot, except for
///    [`FitError::Overflow`];
/// 6. [`FitError::SurfaceToleranceNotMet`], with the reason and what was
///    reached. The knot budget is the reason only when both directions have
///    used theirs. If no knot can be added and one was ruled out, that is the
///    reason, `u` first.
///
/// [`least_squares_surface_control_points`]: crate::least_squares_surface_control_points
pub fn approximate_surface_control_points<const K: usize>(
    u_degree: usize,
    v_degree: usize,
    u_parameters: &[f64],
    v_parameters: &[f64],
    rows: &[[f64; K]],
    limits: SurfaceLimits,
) -> Result<GridApproximation<K>, FitError> {
    approximate(
        [u_degree, v_degree],
        [u_parameters, v_parameters],
        rows,
        limits,
        false,
    )
}

/// [`approximate_surface_control_points`], and whether a row is a point, so
/// that a side of the grid that is one point is held.
fn approximate<const K: usize>(
    degrees: [usize; 2],
    parameters: [&[f64]; 2],
    rows: &[[f64; K]],
    limits: SurfaceLimits,
    rows_are_points: bool,
) -> Result<GridApproximation<K>, FitError> {
    for degree in degrees {
        if degree == 0 || degree > MAX_DEGREE {
            return Err(NurbsError::InvalidDegree { degree }.into());
        }
    }
    check_grid_count(parameters[0].len(), parameters[1].len(), rows.len())?;
    for p in parameters {
        if p.len() < 2 {
            return Err(FitError::TooFewPoints { count: p.len() });
        }
    }
    check_parameters(degrees[0], parameters[0], Direction::U)?;
    check_parameters(degrees[1], parameters[1], Direction::V)?;
    check_finite(rows)?;
    // Every fit has the same domain, so its held sides are the same too.
    let held = if rows_are_points {
        let domains = parameters.map(|p| [p[0], p[p.len() - 1]]);
        HeldSides::of_points(domains, parameters, rows)
    } else {
        HeldSides::default()
    };
    // Where a knot may go: `place_for` takes only those inside a span.
    let places = parameters.map(|p| {
        let mut different = p.to_vec();
        different.dedup();
        different
    });
    let budgets = [limits.max_u_interior_knots, limits.max_v_interior_knots];
    let tolerance = limits.tolerance.distance();

    let mut fit = fit_on([Vec::new(), Vec::new()], degrees, parameters, rows, &held)?;
    loop {
        let (max_residual, [k, l]) = fit.residuals[0];
        if meets(max_residual, tolerance) {
            let [u_knots, v_knots] = fit.knots;
            return Ok(GridApproximation {
                u_knots,
                v_knots,
                control_points: fit.control_points,
                max_residual,
                worst: (k, l),
            });
        }
        let used = [fit.interior[0].len(), fit.interior[1].len()];
        let stop = |reason, direction| FitError::SurfaceToleranceNotMet {
            reason,
            direction,
            achieved: max_residual,
            tolerance,
            u_interior_knots: used[0],
            v_interior_knots: used[1],
        };
        if used[0] >= budgets[0] && used[1] >= budgets[1] {
            return Err(stop(StopReason::KnotBudget, None));
        }

        let mut best: Option<(f64, Fit<K>)> = None;
        let mut ruled_out = None;
        for d in 0..2 {
            if used[d] >= budgets[d] {
                continue;
            }
            let Some(knot) = next_knot(&fit, d, &places[d], parameters[d], tolerance) else {
                continue;
            };
            let mut interior = fit.interior.clone();
            let at = interior[d].partition_point(|&u| u < knot);
            interior[d].insert(at, knot);
            let (reason, direction) = match fit_on(interior, degrees, parameters, rows, &held) {
                Ok(trial) => {
                    let sum = sum_of_squares(&trial, max_residual);
                    if best.as_ref().is_none_or(|&(least, _)| sum < least) {
                        best = Some((sum, trial));
                    }
                    continue;
                }
                Err(FitError::GridParameters {
                    direction,
                    fault: ParameterFault::SchoenbergWhitney { basis },
                }) => (StopReason::SchoenbergWhitney { basis }, direction),
                Err(FitError::GridParameters {
                    direction,
                    fault: ParameterFault::RankDeficient { ratio, column },
                }) => (StopReason::RankDeficient { ratio, column }, direction),
                Err(other) => return Err(other),
            };
            ruled_out.get_or_insert((reason, direction));
        }
        fit = match (best, ruled_out) {
            (Some((_, trial)), _) => trial,
            (None, Some((reason, direction))) => return Err(stop(reason, Some(direction))),
            (None, None) => return Err(stop(StopReason::Stalled, None)),
        };
    }
}

/// The surface, with weights all 1, that passes within a tolerance of every
/// point of a grid: [`approximate_surface_control_points`] with a point for a
/// row, but for a side of the grid that is one point, such as a pole. The
/// surface keeps it, as that of
/// [`least_squares_surface`](crate::least_squares_surface) does: every control
/// point of the side is that point, bit for bit.
///
/// The other rules and the errors of [`approximate_surface_control_points`]
/// hold here too. Where a side is held, a fit on the same knots can miss a point
/// by more. It can then take more knots to meet the tolerance, and in rare
/// cases [`FitError::SurfaceToleranceNotMet`] is the answer where rows of
/// numbers would be fitted. A tolerance smaller than the rounding that separates
/// the points of a held side is never met.
pub fn approximate_surface(
    u_degree: usize,
    v_degree: usize,
    u_parameters: &[f64],
    v_parameters: &[f64],
    points: &[Point3],
    limits: SurfaceLimits,
) -> Result<SurfaceApproximation, FitError> {
    let fit = approximate(
        [u_degree, v_degree],
        [u_parameters, v_parameters],
        &point_rows(points),
        limits,
        true,
    )?;
    Ok(SurfaceApproximation {
        surface: surface_from_rows(fit.u_knots, fit.v_knots, &fit.control_points)?,
        max_residual: fit.max_residual,
        worst: fit.worst,
    })
}

fn check_parameters(
    degree: usize,
    parameters: &[f64],
    direction: Direction,
) -> Result<(), FitError> {
    let fault = |fault| Err(FitError::GridParameters { direction, fault });
    for (index, &t) in parameters.iter().enumerate() {
        if !t.is_finite() {
            return fault(ParameterFault::NonFinite { index });
        }
        if index > 0 && t < parameters[index - 1] {
            return fault(ParameterFault::NotSorted { index });
        }
    }
    let (first, last) = (parameters[0], parameters[parameters.len() - 1]);
    if first == last {
        return fault(ParameterFault::EmptyDomain { parameter: first });
    }
    // Refuses an end beyond `MAX_KNOT`.
    clamped(degree, first, last, &[]).map(|_| ())
}

fn fit_on<const K: usize>(
    interior: [Vec<f64>; 2],
    degrees: [usize; 2],
    parameters: [&[f64]; 2],
    rows: &[[f64; K]],
    held: &HeldSides<K>,
) -> Result<Fit<K>, FitError> {
    let knots = |d: usize| {
        let (p, inner): (&[f64], &[f64]) = (parameters[d], &interior[d]);
        clamped(degrees[d], p[0], p[p.len() - 1], inner)
    };
    let knots = [knots(0)?, knots(1)?];
    let control_points = fit_net([&knots[0], &knots[1]], parameters, rows, held)?;
    let residuals = largest_first(&knots, parameters, rows, &control_points)?;
    Ok(Fit {
        interior,
        knots,
        control_points,
        residuals,
    })
}

/// Where the next knot in direction `d` goes: the place for the worst row over
/// the tolerance that has one.
fn next_knot<const K: usize>(
    fit: &Fit<K>,
    d: usize,
    places: &[f64],
    parameters: &[f64],
    tolerance: f64,
) -> Option<f64> {
    // Many rows share a parameter, and one look at it is enough.
    let mut seen = vec![false; parameters.len()];
    fit.residuals
        .iter()
        .take_while(|&&(residual, _)| !meets(residual, tolerance))
        .map(|&(_, row)| row[d])
        .filter(|&i| !std::mem::replace(&mut seen[i], true))
        .find_map(|i| place_for(fit.knots[d].as_slice(), places, parameters[i]))
}

/// The sum of the squared residuals, each over `scale` so that no square
/// overflows or underflows.
fn sum_of_squares<const K: usize>(fit: &Fit<K>, scale: f64) -> f64 {
    fit.residuals
        .iter()
        .map(|&(r, _)| (r / scale) * (r / scale))
        .sum()
}

/// The residual of every row, the largest first, and among equal ones the
/// lowest `u` index, then the lowest `v` index.
fn largest_first<const K: usize>(
    knots: &[KnotVector; 2],
    parameters: [&[f64]; 2],
    rows: &[[f64; K]],
    control_points: &[[f64; K]],
) -> Result<Vec<(f64, [usize; 2])>, FitError> {
    let nv = knots[1].control_point_count();
    let basis = |d: usize| -> Result<Vec<_>, FitError> {
        let at = |&t| Ok(knots[d].basis_functions(t)?);
        parameters[d].iter().map(at).collect()
    };
    let (u_basis, v_basis) = (basis(0)?, basis(1)?);
    let mut all = Vec::with_capacity(rows.len());
    for (k, bu) in u_basis.iter().enumerate() {
        for (l, bv) in v_basis.iter().enumerate() {
            let row = &rows[k * v_basis.len() + l];
            let mut miss = [0.0; K];
            for (i, a) in (bu.first()..).zip(&bu.values) {
                for (j, b) in (bv.first()..).zip(&bv.values) {
                    let c = &control_points[i * nv + j];
                    for x in 0..K {
                        miss[x] += a * b * (c[x] - row[x]);
                    }
                }
            }
            all.push((norm(miss)?, [k, l]));
        }
    }
    // Stable, so equal residuals keep their order.
    all.sort_by(|a, b| b.0.total_cmp(&a.0));
    Ok(all)
}
