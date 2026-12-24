//! Fitting a p-curve at its edge's parameter.

use crate::pcurve_bound::{
    EDGE_SLACK, ErrorBound, Interval, between, curve_bounds, is_at, onto_edge, surface_bounds,
};
use crate::{
    ApproximationLimits, EndCondition, FitError, FitTolerance, StopReason, approximate_curve_2d,
};
use geometry::{Curve, ParameterRange, Point2, Surface};
use nurbs::{MAX_DEGREE, NurbsCurve2, NurbsError};

/// The least number of intervals that each smooth piece of the curve is first cut
/// into.
const FIRST_INTERVALS: usize = 8;

/// How many times the error the bound may be.
const FACTOR: f64 = 2.0;

/// How many times the allowance for rounding the bound may be, whatever the error.
/// It is not tied to the request, so that the bound does not depend on that.
const FLOOR: f64 = 8.0;

/// The most points that the bound of one fit adds to its samples.
const MAX_ADDED_POINTS: usize = 65_536;

/// How close [`fit_pcurve`] must come, and what it may use.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct PcurveLimits {
    /// The largest bound on the 3D error accepted. A bound equal to it is
    /// accepted.
    pub tolerance: FitTolerance,
    /// The degree of the p-curve, from 1 to [`MAX_DEGREE`].
    pub degree: usize,
    /// The most interior knots of the p-curve.
    pub max_interior_knots: usize,
    /// The most samples that a p-curve is fitted to. The first round is made
    /// whatever this is.
    ///
    /// A request that cannot be met, because the map is wrong for example, uses
    /// samples up to this number, and the memory and time for them.
    pub max_samples: usize,
}

impl PcurveLimits {
    /// Limits that accept a bound of at most `tolerance`, for a cubic with at most
    /// 1,000 interior knots and 10,000 samples.
    pub fn new(tolerance: FitTolerance) -> Self {
        Self {
            tolerance,
            degree: 3,
            max_interior_knots: 1_000,
            max_samples: 10_000,
        }
    }

    /// Sets the degree of the p-curve.
    #[must_use]
    pub fn with_degree(mut self, degree: usize) -> Self {
        self.degree = degree;
        self
    }

    /// Sets the most interior knots of the p-curve.
    #[must_use]
    pub fn with_max_interior_knots(mut self, count: usize) -> Self {
        self.max_interior_knots = count;
        self
    }

    /// Sets the most samples that a p-curve is fitted to.
    #[must_use]
    pub fn with_max_samples(mut self, count: usize) -> Self {
        self.max_samples = count;
        self
    }
}

/// What [`fit_pcurve`] gives.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct PcurveFit {
    /// The p-curve, on the domain of the curve it was fitted for.
    pub curve: NurbsCurve2,
    /// A bound on the 3D error: `|S(p(t)) - C(t)|` is at most this at every `t` of
    /// the domain. It is what [`pcurve_error_bound`](crate::pcurve_error_bound)
    /// gives over the samples and the points that were added between them. A point
    /// that is outside the surface's domain by rounding only is an error there, and
    /// not here.
    pub bound: f64,
    /// How many samples the p-curve was fitted to.
    pub samples: usize,
}

/// A p-curve for `curve` on `surface`, at the curve's own parameter: `S(p(t))` is
/// near `C(t)` at the same `t`. The fit comes with a bound on the distance between
/// them over the whole domain, and that bound is at most the tolerance (`<=`).
///
/// `map` gives the `(u, v)` of `C(t)` from `t`, by what the caller knows of the two
/// shapes. It is not trusted: the bound measures the p-curve against the curve, so
/// a map that is off shows in it. A map with no answer for some `t` can return a
/// point that is not finite, which is an error here. Without a map the error is
/// [`FitError::NoParameterMap`], whatever the surface is.
///
/// The ends of the p-curve are the map's values at the ends of the domain, bit for
/// bit. Equal inputs give equal bits.
///
/// The geometric check of an edge against its faces is strict (`<`), so a caller
/// that stores the bound as the edge's tolerance stores the next `f64` above it,
/// `bound.next_up()`.
///
/// # How close the bound is
///
/// The bound is at most twice the true error, with two exceptions:
///
/// - Where the p-curve is exact, or nearly, the bound may be up to 8 times the
///   allowance for rounding that [`pcurve_error_bound`](crate::pcurve_error_bound)
///   describes.
/// - Where the points run out, nothing is promised but that it is a bound. No
///   more than 65,536 are added to the samples, and none between two `f64`s next
///   to each other. That happens beside a break of the surface, where the bound
///   comes down slowly: for a p-curve that runs along one, or that crosses one at
///   a parameter so large that its `f64`s are far apart. It also happens for a
///   spline with uneven weights and one span far shorter than the others, whose
///   derivatives have bounds that are far too large.
///
/// # Along the edge of the surface's domain
///
/// The geometric check of a body evaluates the surface at an edge's p-curve, and one
/// `f64` outside the surface's domain is a fault. Rounding is enough to put a point
/// there where the p-curve runs along the domain's own edge. By rounding only is up
/// to `64 * f64::EPSILON` times the end of the domain that is farther from 0 (`<=`).
///
/// - A point of the map that is off the edge by rounding only, on either side, counts
///   as on it.
/// - The p-curve's control points there are moved inside, by `64 * f64::EPSILON`
///   times the value of the edge. At 0 that is nothing, and nothing is needed.
/// - The first and the last point stay as the map gave them. So the map must not be
///   outside at the two ends, or the check fails there.
/// - A point of the p-curve that is still outside by rounding only is taken on the
///   edge. The bound then includes how far that may be from it in space.
/// - Anything further out is [`FitError::Geometry`].
///
/// Closer than about 1/25 of its first or last span to an end that is on the edge, the
/// p-curve is not far enough inside yet, and a point may still round to the outside.
/// The check samples there only if the curve has a break inside that span.
///
/// # Across the seam of a cylinder
///
/// No turn is added to the map or taken off. A path that crosses the seam leaves the
/// domain of a cylinder that ends there, and that is an error. Give a cylinder with
/// the same frame and radius instead whose `u` starts where the path starts, and goes
/// on for at most a turn. The p-curve then runs on past the seam. Whoever reads it on
/// the other cylinder takes `u` modulo a turn. A body does not do that: the surface
/// of a face must hold the p-curves of its edges, so there the edge is split at the
/// seam, or the face is on the cylinder that starts with the path.
///
/// # How it works
///
/// Each piece between two [breaks](Curve::breaks) of the curve is cut into 8 equal
/// intervals, or as many as the degree if that is more. In each round
/// [`approximate_curve_2d`] fits the map at the samples. It aims at the tolerance
/// over 4 times a bound on `|S_u| + |S_v|`, which is a distance in `(u, v)`. Then
/// the bound is taken over the samples, and intervals are cut in two for the bound
/// alone, without another fit, until it is as close as above. If it is over the
/// tolerance, the intervals between samples that hold a part over it are cut in
/// two for the next round. If a fit stops for want of samples, or the p-curve leaves
/// the surface between them, all of them are.
///
/// # Errors
///
/// In this order:
///
/// 1. [`NurbsError::InvalidDegree`] in [`FitError::Nurbs`];
/// 2. for the curve and then the surface, the errors of
///    [`pcurve_error_bound`](crate::pcurve_error_bound) for a shape whose
///    derivatives have no bound;
/// 3. [`FitError::NoParameterMap`];
/// 4. in each round, the errors of [`approximate_curve_2d`], whose distances are in
///    `(u, v)`, such as [`FitError::NonFinitePoint`] for the first sample of the
///    round where the map gives no finite point; then those of
///    `pcurve_error_bound`, such as [`FitError::Geometry`] for a map that leaves the
///    surface;
/// 5. [`FitError::PcurveBoundNotMet`] if the bound is over the tolerance and the
///    next round would take more samples than are allowed, or a sample between two
///    `f64`s next to each other. After a round without a bound it is the reason for
///    that instead: [`FitError::ToleranceNotMet`] if the fit stopped for want of
///    samples, or [`FitError::Geometry`] if the p-curve left the surface between
///    them.
///
/// ```
/// use fit::{FitTolerance, PcurveLimits, fit_pcurve};
/// use geometry::{Circle, Cylinder, Frame, ParameterRange, Point2, Point3, Vector3};
/// use numeric::Tolerance;
///
/// let tolerance = Tolerance::default();
/// let up = Vector3::new(0.0, 0.0, 1.0);
/// let x = Vector3::new(1.0, 0.0, 0.0);
/// let at = |height: f64| Frame::new(Point3::new(0.0, 0.0, height), up, x, tolerance);
/// let turn = ParameterRange::FULL_TURN;
/// let circle = Circle::new(at(0.25)?, 10.0, turn, tolerance)?;
/// let heights = ParameterRange::new(-1.0, 1.0)?;
/// let cylinder = Cylinder::new(at(0.0)?, 10.0, turn, heights, tolerance)?;
///
/// // The cylinder's angle is the circle's parameter, and `v` is the height.
/// let map = |t: f64| Point2::new(t, 0.25);
/// let limits = PcurveLimits::new(FitTolerance::new(1e-6)?);
/// let fit = fit_pcurve(&circle, &cylinder, Some(&map), limits)?;
/// // Exact, so the bound is only rounding.
/// assert!(fit.bound < 1e-11);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn fit_pcurve(
    curve: &dyn Curve,
    surface: &dyn Surface,
    map: Option<&dyn Fn(f64) -> Point2>,
    limits: PcurveLimits,
) -> Result<PcurveFit, FitError> {
    let degree = limits.degree;
    if degree == 0 || degree > MAX_DEGREE {
        return Err(NurbsError::InvalidDegree { degree }.into());
    }
    let (c, s) = (curve_bounds(curve)?, surface_bounds(surface)?);
    let map = map.ok_or(FitError::NoParameterMap)?;

    let tolerance = limits.tolerance.distance();
    // Infinite if the surface does not move at all, and 0 if it moves too fast.
    let target = tolerance / (4.0 * (s[1][0] + s[0][1]));
    let approximation = ApproximationLimits {
        tolerance: FitTolerance::new(target.clamp(f64::MIN_POSITIVE, f64::MAX))?,
        max_interior_knots: limits.max_interior_knots,
    };
    let mut samples = first_samples(curve, degree);
    loop {
        let path = path_of(map, &samples, surface);
        let pcurve = match fit_path(&path, &samples, degree, approximation) {
            Err(error) if wants_samples(&error) => {
                samples = halved(&samples, |_| true, limits.max_samples).ok_or(error)?;
                continue;
            }
            fitted => held_inside(&fitted?, surface)?,
        };
        let error_bound = ErrorBound::new(curve, surface, &pcurve, &c, &s)?.with_edge_slack();
        let mut parts = Vec::with_capacity(samples.len());
        error_bound.each_interval(&error_bound.samples(&samples), |part| parts.push(part))?;
        let parts = match cut_until_close(&error_bound, parts, MAX_ADDED_POINTS) {
            // The samples are on the surface, and the p-curve leaves it between them.
            Err(error @ FitError::Geometry(_)) => {
                samples = halved(&samples, |_| true, limits.max_samples).ok_or(error)?;
                continue;
            }
            parts => parts?,
        };
        // The largest bound inside each interval between samples.
        let mut worst = vec![0.0_f64; samples.len() - 1];
        for part in parts {
            let interval = samples.partition_point(|&t| t <= part.from) - 1;
            worst[interval] = worst[interval].max(part.bound);
        }
        let bound = worst.iter().copied().fold(0.0, f64::max);
        if bound <= tolerance {
            return Ok(PcurveFit {
                curve: pcurve,
                bound,
                samples: samples.len(),
            });
        }
        let not_met = FitError::PcurveBoundNotMet {
            bound,
            tolerance,
            samples: samples.len(),
        };
        let over = |interval: usize| worst[interval] > tolerance;
        samples = halved(&samples, over, limits.max_samples).ok_or(not_met)?;
    }
}

fn first_samples(curve: &dyn Curve, degree: usize) -> Vec<f64> {
    let domain = curve.domain();
    let mut ends = vec![domain.start()];
    ends.extend(curve.breaks());
    ends.push(domain.end());
    let count = FIRST_INTERVALS.max(degree);
    let mut samples = vec![domain.start()];
    for piece in ends.windows(2) {
        let (a, b) = (piece[0], piece[1]);
        samples.extend((1..count).map(|i| a + (b - a) * (i as f64 / count as f64)));
        samples.push(b);
    }
    // A piece of a few neighbouring `f64`s repeats them.
    samples.dedup();
    samples
}

/// The map's points at `samples`. Those between the first and the last are taken on
/// the edge of the domain of `surface` if they are off it by rounding only. A fit of a
/// high degree would make that some thousand times larger.
fn path_of(map: &dyn Fn(f64) -> Point2, samples: &[f64], surface: &dyn Surface) -> Vec<Point2> {
    let mut path: Vec<Point2> = samples.iter().map(|&t| map(t)).collect();
    let (u, v) = (surface.u_domain(), surface.v_domain());
    let last = path.len() - 1;
    for p in &mut path[1..last] {
        *p = Point2::new(without_rounding(u, p.u), without_rounding(v, p.v));
    }
    path
}

/// `value`, or the end of `domain` that it [is at](is_at), on either side of that.
fn without_rounding(domain: ParameterRange, value: f64) -> f64 {
    let ends = [domain.start(), domain.end()];
    let end = ends
        .into_iter()
        .find(|&end| is_at(domain, end, value, EDGE_SLACK));
    end.unwrap_or(value)
}

/// The p-curve through the ends of `path`, whose points are at `samples`, and within
/// the tolerance of `limits` of those between.
fn fit_path(
    path: &[Point2],
    samples: &[f64],
    degree: usize,
    limits: ApproximationLimits,
) -> Result<NurbsCurve2, FitError> {
    let [start, end] = [path[0], path[path.len() - 1]].map(|position| EndCondition::Fixed {
        position,
        derivatives: &[],
    });
    Ok(approximate_curve_2d(degree, samples, path, start, end, limits)?.curve)
}

/// `pcurve` with each control point but the first and the last
/// [just inside](just_inside) the domain of `surface`, where it was at the edge.
fn held_inside(pcurve: &NurbsCurve2, surface: &dyn Surface) -> Result<NurbsCurve2, FitError> {
    let (u, v) = (surface.u_domain(), surface.v_domain());
    let mut points = pcurve.control_points().to_vec();
    let last = points.len() - 1;
    for p in &mut points[1..last] {
        *p = Point2::new(just_inside(u, p.u), just_inside(v, p.v));
    }
    let weights = pcurve.weights().to_vec();
    Ok(NurbsCurve2::new(pcurve.knots().clone(), points, weights)?)
}

/// `value`, or if it is closer than [`EDGE_SLACK`] to an end of `domain`, or past one
/// by rounding only, the value that far inside it. That is for each unit of the end,
/// since the p-curve's rounding goes with its value: at 0 there is none.
///
/// The geometric check samples a p-curve 1/16 of a span from its end. If that end is
/// on the edge and its other control points are this far inside, a p-curve of degree
/// `p` is `1 - (15/16)^p` of the way in there. For every degree that is more than its
/// `p` steps can round by, at `3/2 f64::EPSILON` each.
fn just_inside(domain: ParameterRange, value: f64) -> f64 {
    let value = onto_edge(domain, value, EDGE_SLACK);
    let least = domain.start() + EDGE_SLACK * domain.start().abs();
    let most = domain.end() - EDGE_SLACK * domain.end().abs();
    // A domain of a few `f64`s has no room.
    if domain.check(value).is_ok() && least <= most {
        value.clamp(least, most)
    } else {
        value
    }
}

/// Whether a fit stopped for a reason that more samples can mend.
fn wants_samples(error: &FitError) -> bool {
    use StopReason::{RankDeficient, SchoenbergWhitney, Stalled};
    matches!(
        error,
        FitError::ToleranceNotMet {
            reason: Stalled | SchoenbergWhitney { .. } | RankDeficient { .. },
            ..
        }
    )
}

/// `samples` with the middle of each interval that is `over`. `None` if that is
/// more than `most`, or if a middle is no `f64` between its ends.
fn halved(samples: &[f64], over: impl Fn(usize) -> bool, most: usize) -> Option<Vec<f64>> {
    let last = samples.len() - 1;
    let count = samples.len() + (0..last).filter(|&i| over(i)).count();
    if count > most {
        return None;
    }
    let mut finer = Vec::with_capacity(count);
    for (i, ends) in samples.windows(2).enumerate() {
        finer.push(ends[0]);
        if over(i) {
            finer.push(between(ends[0], ends[1])?);
        }
    }
    finer.push(samples[last]);
    Some(finer)
}

/// `intervals`, cut in two until the bound over each [is close](is_close). They are
/// left as they are once that would take more than `most` points in all, or one
/// between two `f64`s next to each other.
fn cut_until_close(
    error_bound: &ErrorBound,
    mut intervals: Vec<Interval>,
    most: usize,
) -> Result<Vec<Interval>, FitError> {
    let mut left = most;
    loop {
        let largest = intervals.iter().map(Interval::error).fold(0.0, f64::max);
        let moved = intervals.iter().map(Interval::moved).fold(0.0, f64::max);
        let allowance = error_bound.allowance + moved;
        let close = |interval: &Interval| is_close(interval.bound, largest, allowance);
        let over = intervals.iter().filter(|interval| !close(interval)).count();
        if over == 0 || over > left {
            return Ok(intervals);
        }
        let mut finer = Vec::with_capacity(intervals.len() + over);
        for interval in &intervals {
            if close(interval) {
                finer.push(*interval);
            } else if let Some(halves) = error_bound.halves(interval)? {
                finer.extend(halves);
            } else {
                return Ok(intervals);
            }
        }
        left -= over;
        intervals = finer;
    }
}

/// Whether `bound` is at most [`FACTOR`] times the true error, given the `largest`
/// error found, or else at most [`FLOOR`] times the `allowance` (`<=`, both).
/// Rounding may have added up to the allowance to the error found, so that is taken
/// off.
fn is_close(bound: f64, largest: f64, allowance: f64) -> bool {
    bound <= FACTOR * (largest - allowance) || bound <= FLOOR * allowance
}

#[cfg(test)]
mod tests {
    use super::*;
    use geometry::{Circle, Cylinder, Frame, Line, Plane, Point3, Vector3};
    use numeric::Tolerance;
    use nurbs::KnotVector;

    #[test]
    fn a_bound_at_either_limit_is_close_and_one_above_both_is_not() {
        // Twice 1 - 1/16, and 8 times 1/16.
        for (largest, limit) in [(1.0_f64, 1.875_f64), (0.0, 0.5)] {
            for (bound, close) in [
                (limit.next_down(), true),
                (limit, true),
                (limit.next_up(), false),
            ] {
                assert_eq!(is_close(bound, largest, 0.0625), close, "{bound}");
            }
        }
    }

    /// The domain is `[-2, 4]`. Rounding at either end is `2^-44`, which is `64 eps`
    /// of 4, the end farther from 0. The room left inside is `64 eps` of the end
    /// itself: `2^-44` at 4 and `2^-45` at -2. Both ends of each stretch are in it.
    #[test]
    fn a_value_at_the_edge_is_moved_inside_and_one_past_rounding_is_not() {
        let domain = ParameterRange::new(-2.0, 4.0).unwrap();
        let (slack, half) = (2.0_f64.powi(-44), 2.0_f64.powi(-45));
        let (most, least) = (4.0 - slack, -2.0 + half);
        let (over, under) = (4.0 + slack, -2.0 - slack);
        for (value, expected) in [
            (0.0, 0.0),
            (most.next_down(), most.next_down()),
            (most, most),
            (most.next_up(), most),
            (4.0, most),
            (over, most),
            (over.next_up(), over.next_up()),
            (least.next_up(), least.next_up()),
            (least, least),
            (least.next_down(), least),
            (-2.0, least),
            (under, least),
            (under.next_down(), under.next_down()),
        ] {
            assert_eq!(just_inside(domain, value), expected, "{value}");
        }
    }

    /// Within `2^-44` of either end of `[-2, 4]`, inside it or past it (`<=`).
    #[test]
    fn a_point_of_the_map_is_on_the_edge_up_to_64_ulps_on_either_side() {
        let domain = ParameterRange::new(-2.0, 4.0).unwrap();
        let slack = 2.0_f64.powi(-44);
        for end in [-2.0, 4.0] {
            let (low, high): (f64, f64) = (end - slack, end + slack);
            for (value, expected) in [
                (low.next_down(), low.next_down()),
                (low, end),
                (low.next_up(), end),
                (high.next_down(), end),
                (high, end),
                (high.next_up(), high.next_up()),
            ] {
                assert_eq!(without_rounding(domain, value), expected, "{value}");
            }
        }
    }

    /// There is no room to leave beside 0, and rounding there is that of the other
    /// end of the domain.
    #[test]
    fn a_value_past_an_edge_at_zero_is_moved_to_it() {
        let slack = 2.0_f64.powi(-44);
        for sign in [1.0, -1.0] {
            let far: f64 = 4.0 * sign;
            let domain = ParameterRange::new(far.min(0.0), far.max(0.0)).unwrap();
            for (value, expected) in [
                (0.0, 0.0),
                (f64::MIN_POSITIVE, f64::MIN_POSITIVE),
                (-slack, 0.0),
                (-slack.next_up(), -slack.next_up()),
            ] {
                assert_eq!(just_inside(domain, sign * value), sign * expected);
            }
        }
    }

    /// The room at the two ends would overlap, so a value is only put on the edge.
    #[test]
    fn a_domain_of_a_few_numbers_leaves_no_room() {
        let end = 1.0 + 4.0 * f64::EPSILON;
        let domain = ParameterRange::new(1.0, end).unwrap();
        for (value, expected) in [(1.0, 1.0), (end, end), (end.next_up(), end), (0.5, 0.5)] {
            assert_eq!(just_inside(domain, value), expected);
        }
    }

    #[test]
    fn the_ends_of_a_p_curve_stay_and_the_points_between_are_held_inside() {
        let tolerance = Tolerance::default();
        let up = Vector3::new(0.0, 0.0, 1.0);
        let x = Vector3::new(1.0, 0.0, 0.0);
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), up, x, tolerance).unwrap();
        let [u, v] = [2.0, 4.0].map(|end| ParameterRange::new(0.0, end).unwrap());
        let plane = Plane::new(frame, u, v, tolerance).unwrap();
        let knots = KnotVector::new(3, [[0.0; 4], [1.0; 4]].concat()).unwrap();
        let points = [(2.0, 4.0), (2.0, 1.0), (1.0, 4.0), (2.0, 4.0)];
        let points = points.map(|(u, v)| Point2::new(u, v)).to_vec();
        let pcurve = NurbsCurve2::new(knots, points, vec![1.0; 4]).unwrap();
        let held = held_inside(&pcurve, &plane).unwrap();
        let (u, v) = (2.0 - 2.0_f64.powi(-45), 4.0 - 2.0_f64.powi(-44));
        let expected = [(2.0, 4.0), (u, 1.0), (1.0, v), (2.0, 4.0)];
        let held: Vec<(f64, f64)> = held.control_points().iter().map(|p| (p.u, p.v)).collect();
        assert_eq!(held, expected);
    }

    /// Calls `check` with the bound of a p-curve for the circle `v = 0` on a
    /// cylinder, over `[0, 6]`. Its `u` is `t` and its `v` the quadratic with the
    /// control values `v`, so the error at `t` is `|v(t)|`.
    fn with_bound(v: [f64; 3], check: impl FnOnce(&ErrorBound)) {
        let tolerance = Tolerance::default();
        let up = Vector3::new(0.0, 0.0, 1.0);
        let x = Vector3::new(1.0, 0.0, 0.0);
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), up, x, tolerance).unwrap();
        let turn = ParameterRange::new(0.0, 6.0).unwrap();
        let heights = ParameterRange::new(-1.0, 1.0).unwrap();
        let circle = Circle::new(frame, 10.0, turn, tolerance).unwrap();
        let cylinder = Cylinder::new(frame, 10.0, turn, heights, tolerance).unwrap();
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 6.0, 6.0, 6.0]).unwrap();
        let points = [0, 1, 2].map(|i| Point2::new(3.0 * i as f64, v[i]));
        let pcurve = NurbsCurve2::new(knots, points.to_vec(), vec![1.0; 3]).unwrap();
        let c = curve_bounds(&circle).unwrap();
        let s = surface_bounds(&cylinder).unwrap();
        check(&ErrorBound::new(&circle, &cylinder, &pcurve, &c, &s).unwrap());
    }

    fn intervals(bound: &ErrorBound, samples: &[f64]) -> Vec<Interval> {
        let mut intervals = Vec::new();
        bound
            .each_interval(samples, |interval| intervals.push(interval))
            .unwrap();
        intervals
    }

    const EIGHTHS: [f64; 9] = [0.0, 0.75, 1.5, 2.25, 3.0, 3.75, 4.5, 5.25, 6.0];

    /// The error rises along the domain, or falls, so that each end of an interval
    /// is the larger one once.
    #[test]
    fn halves_are_the_intervals_of_samples_twice_as_close() {
        for v in [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0]] {
            with_bound(v, |bound| {
                let whole = intervals(bound, &EIGHTHS);
                assert_eq!(whole.iter().map(Interval::error).fold(0.0, f64::max), 1.0);
                let halves = whole
                    .iter()
                    .flat_map(|interval| bound.halves(interval).unwrap().unwrap());
                let closer = halved(&EIGHTHS, |_| true, 17).unwrap();
                let parts = |i: Interval| [i.from, i.error(), i.bound];
                let halves: Vec<[f64; 3]> = halves.map(parts).collect();
                let expected = intervals(bound, &closer).into_iter().map(parts);
                assert_eq!(halves, expected.collect::<Vec<_>>());
            });
        }
    }

    /// The p-curve is exact, so all 8 intervals are cut in each of many rounds: 8
    /// points are added, then 16.
    #[test]
    fn points_are_added_up_to_the_most_and_not_past_it() {
        with_bound([0.0; 3], |bound| {
            let first = intervals(bound, &EIGHTHS);
            for (most, count) in [
                (0, 8),
                (7, 8),
                (8, 16),
                (9, 16),
                (23, 16),
                (24, 32),
                (25, 32),
            ] {
                let cut = cut_until_close(bound, first.clone(), most).unwrap();
                assert_eq!(cut.len(), count, "at most {most}");
            }
        });
    }

    /// The line at the edge `v = 0` of a plane that goes on to 1000, with a p-curve
    /// that is past the edge by all that counts as rounding, at one end or the other.
    /// That is some 500 times the allowance, and no more points would bring it down.
    #[test]
    fn a_point_moved_to_the_edge_raises_the_allowance() {
        let tolerance = Tolerance::default();
        let up = Vector3::new(0.0, 0.0, 1.0);
        let x = Vector3::new(1.0, 0.0, 0.0);
        let origin = Point3::new(0.0, 0.0, 0.0);
        let frame = Frame::new(origin, up, x, tolerance).unwrap();
        let [unit, far] = [1.0, 1000.0].map(|end| ParameterRange::new(0.0, end).unwrap());
        let plane = Plane::new(frame, unit, far, tolerance).unwrap();
        let line = Line::new(origin, x, unit, tolerance).unwrap();
        let past = -1000.0 * EDGE_SLACK;
        for v in [[past, 0.0], [0.0, past]] {
            let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let points = vec![Point2::new(0.0, v[0]), Point2::new(1.0, v[1])];
            let pcurve = NurbsCurve2::new(knots, points, vec![1.0; 2]).unwrap();
            let c = curve_bounds(&line).unwrap();
            let s = surface_bounds(&plane).unwrap();
            let bound = ErrorBound::new(&line, &plane, &pcurve, &c, &s)
                .unwrap()
                .with_edge_slack();
            let first = intervals(&bound, &[0.0, 1.0]);
            assert!(first[0].bound > 500.0 * bound.allowance);
            assert_eq!(cut_until_close(&bound, first, 100).unwrap().len(), 1);
        }
    }
}
