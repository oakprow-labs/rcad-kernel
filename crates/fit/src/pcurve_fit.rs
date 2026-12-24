//! Fitting a p-curve at its edge's parameter.

use crate::pcurve_bound::{ErrorBound, Interval, between, curve_bounds, surface_bounds};
use crate::{
    ApproximationLimits, EndCondition, FitError, FitTolerance, StopReason, approximate_curve_2d,
};
use geometry::{Curve, Point2, Surface};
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
    /// gives over the samples and the points that were added between them.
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
///   a parameter so large that its `f64`s are far apart. It also happens where the
///   derivatives have bounds that are far too large for most of the domain: for a
///   tight tolerance where the curve or the map has a break, since the p-curve's
///   knots are very close together there, and for a spline with uneven weights and one
///   span far shorter than the others.
///
/// The curve may itself be off the surface, and the map off the curve. No sample brings
/// that distance down, so a tolerance under about twice it takes more samples, and one
/// just over it may be refused, though the error is within it.
///
/// # How it works
///
/// Each piece between two [breaks](Curve::breaks) of the curve is cut into 8 equal
/// intervals, or as many as the degree if that is more. In each round
/// [`approximate_curve_2d`] fits the map at the samples. It aims at the tolerance
/// over 4 times a bound on `|S_u| + |S_v|`, which is a distance in `(u, v)`. Then
/// the bound is taken over the samples, and intervals are cut in two for the bound
/// alone, without another fit, until it is as close as above. If it is over the
/// tolerance, some intervals between samples are cut in two for the next round: of
/// those whose bound is over it, the ones whose own error is over half of it, or if
/// there are none, all of them. If a fit stops for want of samples, or the p-curve
/// leaves the surface between them, every interval is.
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
        let pcurve = match fit_map(map, &samples, degree, approximation) {
            Err(error) if wants_samples(&error) => {
                samples = halved(&samples, |_| true, limits.max_samples).ok_or(error)?;
                continue;
            }
            fitted => fitted?,
        };
        let error_bound = ErrorBound::new(curve, surface, &pcurve, &c, &s)?;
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
        let bound = parts.iter().map(|part| part.bound).fold(0.0, f64::max);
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
        let far = too_far(&samples, &parts, tolerance, error_bound.allowance);
        samples = halved(&samples, |i| far[i], limits.max_samples).ok_or(not_met)?;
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

/// The p-curve through the map's points at the ends of `samples`, and within the
/// tolerance of `limits` of those between.
fn fit_map(
    map: &dyn Fn(f64) -> Point2,
    samples: &[f64],
    degree: usize,
    limits: ApproximationLimits,
) -> Result<NurbsCurve2, FitError> {
    let path: Vec<Point2> = samples.iter().map(|&t| map(t)).collect();
    let [start, end] = [path[0], path[path.len() - 1]].map(|position| EndCondition::Fixed {
        position,
        derivatives: &[],
    });
    Ok(approximate_curve_2d(degree, samples, &path, start, end, limits)?.curve)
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

/// Which intervals between `samples` get another, given the `parts` that they were
/// cut into: each with a part that has a bound over `tolerance`, and an error of its
/// own that is too large for a bound of `tolerance` to be [close](is_close) to it.
///
/// - The parts are cut only as far as the largest error of the whole p-curve asks. So
///   where the error is small, a bound over the tolerance may be nothing but too few
///   points.
/// - An edge or a map that is off by over half the tolerance has such an error whatever
///   the samples are. Once the bound there meets the tolerance, more of them are no use.
///
/// If there is no such part, it is each interval whose bound is over the tolerance.
fn too_far(samples: &[f64], parts: &[Interval], tolerance: f64, allowance: f64) -> Vec<bool> {
    let over: Vec<&Interval> = parts.iter().filter(|part| part.bound > tolerance).collect();
    let far = |part: &&Interval| largest_close(part.error(), allowance) > tolerance;
    let any_far = over.iter().any(far);
    let mut held = vec![false; samples.len() - 1];
    for part in over.iter().filter(|part| !any_far || far(part)) {
        held[samples.partition_point(|&t| t <= part.from) - 1] = true;
    }
    held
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
        let close = |interval: &Interval| is_close(interval.bound, largest, error_bound.allowance);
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
fn is_close(bound: f64, largest: f64, allowance: f64) -> bool {
    bound <= largest_close(largest, allowance) || bound <= FLOOR * allowance
}

/// The largest bound that is sure to be at most [`FACTOR`] times the true error, given
/// the error `found`. Rounding may have added up to the `allowance` to that, so it is
/// taken off.
fn largest_close(found: f64, allowance: f64) -> f64 {
    FACTOR * (found - allowance)
}

#[cfg(test)]
mod tests {
    use super::*;
    use geometry::{Circle, Cylinder, Frame, ParameterRange, Point3, Vector3};
    use numeric::Tolerance;
    use nurbs::{KnotVector, NurbsCurve, NurbsSurface};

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

    /// The documented cap, just under it, at it and just over. The p-curve runs along a
    /// break of the surface, so its bound is far over the floor with each interval, and
    /// all of them are cut at once. A whole fit adds its points in bigger steps, so it
    /// would not tell the cap from one more.
    #[test]
    fn no_more_than_65_536_points_are_added_to_one_fit() {
        let knots = |knots: &[f64]| KnotVector::new(1, knots.to_vec()).unwrap();
        let net = [0.0, 0.5, 1.0].map(|x| [0.0, 1.0].map(|y| Point3::new(x, y, 0.0)));
        let surface = NurbsSurface::new(
            knots(&[0.0, 0.0, 0.5, 1.0, 1.0]),
            knots(&[0.0, 0.0, 1.0, 1.0]),
            net.concat(),
            vec![1.0; 6],
        )
        .unwrap();
        let ends = [0.0, 1.0];
        let edge = ends.map(|t| Point3::new(0.5, t, 0.0)).to_vec();
        let edge = NurbsCurve::new(knots(&[0.0, 0.0, 1.0, 1.0]), edge, vec![1.0; 2]).unwrap();
        let path = ends.map(|t| Point2::new(0.5, t)).to_vec();
        let path = NurbsCurve2::new(edge.knots().clone(), path, vec![1.0; 2]).unwrap();
        let c = curve_bounds(&edge).unwrap();
        let s = surface_bounds(&surface).unwrap();
        let bound = ErrorBound::new(&edge, &surface, &path, &c, &s).unwrap();
        for (count, cut) in [(65_535, 131_070), (65_536, 131_072), (65_537, 65_537)] {
            let samples: Vec<f64> = (0..=count).map(|i| i as f64 / count as f64).collect();
            let first = intervals(&bound, &samples);
            assert_eq!(first.len(), count);
            let parts = cut_until_close(&bound, first, MAX_ADDED_POINTS).unwrap();
            assert_eq!(parts.len(), cut);
        }
    }
}
