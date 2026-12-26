//! The rim between a spline side and a side whose parameter round the axis is the
//! angle. The edge between them is an exact `Circle`. The spline side's `u` is not the
//! angle, so its p-curve is fitted to the inverse of the angle map.

use construct::ConstructError;
use fit::{FitError, FitTolerance, PcurveLimits, fit_pcurve};
use geometry::{Circle, ParameterRange, Point2, Surface};
use numeric::Tolerance;
use nurbs::{AngleMap, NurbsCurve2, NurbsSurface};

/// How far inside the linear tolerance a fit aims.
const AIM: f64 = 100.0;

/// How many times the gap between the circle and the surface a fit asks for. No sample
/// brings the gap down, and a request under twice it can be refused.
const OVER_GAP: f64 = 4.0;

/// The most interior knots of one arc for a fit that may yet be given more room. The
/// time of a fit grows steeply with its knots, and this keeps a full turn to seconds.
const AIM_KNOTS: usize = 600;

/// The p-curve of a rim on its spline side.
pub(crate) struct Rim {
    pub pcurve: NurbsCurve2,
    /// The fit's bound on `|S(p(t)) - C(t)|`.
    pub bound: f64,
}

/// The p-curve of `circle`, at its angle, on `surface` at `v`, where `u` is the
/// parameter of the circle's spline.
///
/// The fit aims at a hundredth of the linear tolerance, or at 4 times the gap between
/// the two shapes if that is more. If it cannot within [`AIM_KNOTS`] knots an arc, it
/// may use all that an edge may hold.
pub(crate) fn fit_rim(
    circle: &Circle,
    surface: &NurbsSurface,
    v: f64,
    tolerance: Tolerance,
) -> Result<Rim, ConstructError> {
    let angles = AngleMap::from_circle(circle);
    let gap = gap(circle, surface, &angles, v)?;
    let (aim, most) = requests(gap, tolerance);
    aim_or_most(aim, most, |request| {
        let limits = limits(request, most)?;
        fit_arcs(circle, surface, &angles, v, limits, tolerance)
    })
}

/// What a fit first asks for, and what it asks for if it cannot come within that. The
/// bound of the second, held, is no more than an edge may hold.
fn requests(gap: f64, tolerance: Tolerance) -> (f64, f64) {
    let most = tolerance.max_entity_linear().next_down();
    let aim = (tolerance.linear() / AIM).max(OVER_GAP * gap).min(most);
    (aim, most)
}

/// The limits of a fit that asks for `request`, where `most` is the last it may ask.
fn limits(request: f64, most: f64) -> Result<PcurveLimits, FitError> {
    let limits = PcurveLimits::new(FitTolerance::new(request)?);
    Ok(match request < most {
        true => limits.with_max_interior_knots(AIM_KNOTS),
        false => limits,
    })
}

/// What `fit` gives for `aim`, or for `most` if it cannot come within `aim`.
fn aim_or_most<T>(
    aim: f64,
    most: f64,
    fit: impl Fn(f64) -> Result<T, ConstructError>,
) -> Result<T, ConstructError> {
    match fit(aim) {
        Err(ConstructError::Fit(
            FitError::PcurveBoundNotMet { .. } | FitError::ToleranceNotMet { .. },
        )) => fit(most),
        fitted => fitted,
    }
}

/// The bound to store on the edge: `None` if it is strictly inside the linear
/// tolerance, as the geometric check asks, and the next `f64` above it otherwise.
pub(crate) fn held(bound: f64, tolerance: Tolerance) -> Option<f64> {
    (bound >= tolerance.linear()).then(|| bound.next_up())
}

/// The largest distance between the circle and the surface at the joins of the angle
/// map, where the angle and the spline's parameter are the same.
fn gap(
    circle: &Circle,
    surface: &NurbsSurface,
    angles: &AngleMap,
    v: f64,
) -> Result<f64, ConstructError> {
    angles.joins().iter().try_fold(0.0, |gap: f64, &t| {
        let apart = surface.evaluate(t, v)? - geometry::Curve::evaluate(circle, t)?;
        Ok(gap.max(apart.length()))
    })
}

/// A fit for each arc of the angle map, joined. The map is only once differentiable
/// where arcs meet, so the p-curve has a break there.
fn fit_arcs(
    circle: &Circle,
    surface: &NurbsSurface,
    angles: &AngleMap,
    v: f64,
    limits: PcurveLimits,
    tolerance: Tolerance,
) -> Result<Rim, ConstructError> {
    // An arc can be shorter than the circle may be. It is only fitted to.
    let finer = Tolerance::new(tolerance.linear() / AIM, tolerance.angular()).map_err(|_| {
        FitError::InvalidTolerance {
            distance: limits.tolerance.distance(),
        }
    })?;
    let map = |t: f64| Point2::new(angles.parameter_at(t).unwrap_or(f64::NAN), v);
    let fit = |ends: &[f64]| -> Result<Rim, ConstructError> {
        let domain = ParameterRange::new(ends[0], ends[1])?;
        let arc = Circle::new(*circle.frame(), circle.radius(), domain, finer)?;
        let fitted = fit_pcurve(&arc, surface, Some(&map), limits)?;
        Ok(Rim {
            pcurve: fitted.curve,
            bound: fitted.bound,
        })
    };
    let mut arcs = angles.joins().windows(2);
    // A circle has a first arc.
    let first = arcs.next().ok_or(FitError::NoCurves)?;
    arcs.try_fold(fit(first)?, |rim, ends| {
        let next = fit(ends)?;
        Ok(Rim {
            pcurve: rim.pcurve.join(&next.pcurve)?,
            bound: rim.bound.max(next.bound),
        })
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use geometry::{Frame, Point3, Vector3};
    use nurbs::{KnotVector, NurbsCurve};

    fn tol() -> Tolerance {
        Tolerance::default()
    }

    /// The arc of radius `radius` over `angle`, and a cone from it down to half of it.
    fn cone(radius: f64, angle: f64) -> (Circle, NurbsSurface) {
        let up = Vector3::new(0.0, 0.0, 1.0);
        let x = Vector3::new(1.0, 0.0, 0.0);
        let circle = |radius, height| {
            let frame = Frame::new(Point3::new(0.0, 0.0, height), up, x, tol()).unwrap();
            let domain = ParameterRange::new(0.0, angle).unwrap();
            Circle::new(frame, radius, domain, tol()).unwrap()
        };
        let [lower, upper] = [circle(radius, 0.0), circle(radius / 2.0, radius)]
            .map(|circle| NurbsCurve::from_circle(&circle).unwrap());
        let rows = lower.control_points().iter().zip(upper.control_points());
        let net = rows.flat_map(|(&a, &b)| [a, b]).collect();
        let weights = lower.weights().iter().flat_map(|&w| [w, w]).collect();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let surface = NurbsSurface::new(lower.knots().clone(), v, net, weights).unwrap();
        (circle(radius, 0.0), surface)
    }

    #[test]
    fn a_bound_is_held_from_the_linear_tolerance_on() {
        let limit = tol().linear();
        assert_eq!(held(limit.next_down(), tol()), None);
        assert_eq!(held(limit, tol()), Some(limit.next_up()));
        assert_eq!(
            held(limit.next_up(), tol()),
            Some(limit.next_up().next_up())
        );
        let most = tol().max_entity_linear();
        assert_eq!(held(most.next_down(), tol()), Some(most));
    }

    /// The bound that a fit gives is at most what it was asked for (`<=`), also
    /// when that is just under, at or just over a bound it gave before.
    #[test]
    fn a_rim_fit_is_within_the_bound_it_was_asked_for() {
        for angle in [1.0, 4.0, std::f64::consts::TAU] {
            let (circle, surface) = cone(10.0, angle);
            let angles = AngleMap::from_circle(&circle);
            let fit = |request| {
                let limits = PcurveLimits::new(FitTolerance::new(request).unwrap());
                fit_arcs(&circle, &surface, &angles, 0.0, limits, tol())
            };
            let bound = fit(1e-6).unwrap().bound;
            assert!(bound <= 1e-6, "{angle}: {bound}");
            for request in [bound.next_down(), bound, bound.next_up()] {
                let found = fit(request).unwrap().bound;
                assert!(found <= request, "{angle}: {found} {request}");
            }
        }
    }

    /// Only a fit that cannot come within its aim is given all that an edge may
    /// hold.
    #[test]
    fn a_fit_that_cannot_reach_its_aim_may_use_all_that_an_edge_holds() {
        let not_met = |request| -> Result<f64, ConstructError> {
            Err(ConstructError::Fit(FitError::PcurveBoundNotMet {
                bound: 2.0,
                tolerance: request,
                samples: 3,
            }))
        };
        let from = |least: f64| {
            aim_or_most(1.0, 3.0, move |request| match request >= least {
                true => Ok(request),
                false => not_met(request),
            })
        };
        assert_eq!(from(1.0), Ok(1.0));
        assert_eq!(from(1.0_f64.next_up()), Ok(3.0));
        assert_eq!(from(3.0), Ok(3.0));
        assert_eq!(from(3.0_f64.next_up()), not_met(3.0));
        let other = ConstructError::Fit(FitError::Overflow);
        let found: Result<f64, _> = aim_or_most(1.0, 3.0, |request| match request < 2.0 {
            true => Err(other),
            false => Ok(request),
        });
        assert_eq!(found, Err(other));
    }

    #[test]
    fn the_requests_are_a_hundredth_or_over_the_gap_and_at_most_what_an_edge_holds() {
        let (limit, most) = (tol().linear(), tol().max_entity_linear());
        let last = most.next_down();
        assert_eq!(requests(0.0, tol()), (limit / 100.0, last));
        assert_eq!(requests(limit / 2.0, tol()), (2.0 * limit, last));
        assert_eq!(requests(most, tol()), (last, last));
        assert_eq!(held(last, tol()), Some(most));
    }

    #[test]
    fn only_a_fit_that_may_be_given_more_room_has_fewer_knots() {
        let knots = |request| limits(request, 1.0).unwrap().max_interior_knots;
        assert_eq!(knots(1.0_f64.next_down()), AIM_KNOTS);
        assert_eq!(knots(1.0), 1_000);
    }

    /// A surface that is off the circle by more than an edge may hold is refused.
    #[test]
    fn a_rim_further_off_than_an_edge_may_hold_is_refused() {
        let (circle, _) = cone(10.0, 1.0);
        let (_, surface) = cone(10.0 + 2.0 * tol().max_entity_linear(), 1.0);
        let error = fit_rim(&circle, &surface, 0.0, tol()).err();
        assert!(
            matches!(
                error,
                Some(ConstructError::Fit(FitError::PcurveBoundNotMet { .. }))
            ),
            "{error:?}"
        );
    }
}
