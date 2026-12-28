//! Fitting a p-curve at its edge's parameter.

use crate::pcurve_bound::{
    EDGE_SLACK, ErrorBound, Interval, SurfaceBounds, between, curve_bounds, onto_edge,
    surface_bounds,
};
use crate::pcurve_map::OwnMap;
use crate::{
    ApproximationLimits, EndCondition, FitError, FitTolerance, StopReason, approximate_curve_2d,
};
use geometry::{Curve, Curve2, ParameterRange, Point2, Surface};
use nurbs::{KnotVector, MAX_DEGREE, NurbsCurve2, NurbsError};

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

/// Into how many equal steps the geometric check of a body cuts each piece of an edge
/// to sample its p-curve: `Body::GEOMETRY_SAMPLES_PER_PIECE` of `topology`.
const CHECK_STEPS: u8 = 16;

/// How many times a p-curve is moved inside its surface's domain before it is fitted to
/// more samples instead. Beside a break very close to an end, one move can leave it just
/// outside by rounding, and very rarely three do.
const MOST_MOVES: usize = 3;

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
/// point that is not finite, which is an error if it is asked for that `t`. Without one,
/// `(u, v)` is worked out on a `Plane`, a `Cylinder`, a `Cone`, a `Sphere` and a `Torus`,
/// as below.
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
///   allowance for rounding. That is the one of
///   [`pcurve_error_bound`](crate::pcurve_error_bound), plus how far a point is moved
///   in space if it is taken on the edge of the surface's domain, as below. The second
///   can be hundreds of times the first.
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
/// that distance down, so a tolerance between it and twice it is harder to meet than
/// others: it takes more samples, and may be refused.
///
/// # Without a map
///
/// On those the `(u, v)` of a point is read from its place in the surface's own frame.
/// Try [`closed_form_pcurve`](geometry::closed_form_pcurve) first: it is exact,
/// where there is one. On a spline surface the error is [`FitError::NoParameterMap`], and
/// the caller has to give a map.
///
/// - **Turns.** A point gives the angle `u` about the axis, and the angle `v` about the
///   tube of a torus, only up to whole turns. They are followed
///   along all of the curve, not from one sample to the next, so they are right however
///   far it goes between two samples. The path is on the lowest turn that has none of it
///   before the start of the domain. A line up the seam is at the start of the domain.
/// - **Rounding.** A point in space rounds by its distance from the world origin. So a `u`
///   or `v` that is beside an end of the domain, on either side, by no more than `32 *
///   f64::EPSILON` times its terms is taken to be that end (`<=`). Those are the end
///   itself, and the terms that points of the curve and of the surface are added up from,
///   over the surface's speed in `u` or `v`. A curve that is further out is not taken to be
///   on the end. What happens to it is said below.
/// - **The axis.** A curve that meets it has no `u` there, and is the error
///   [`AmbiguousNearest`](geometry::GeometryError::AmbiguousNearest). A curve that ends at
///   a pole of a sphere or the apex of a cone takes the angle of its tangent there. One
///   that passes through one is that error: `u` jumps there, so split the curve. So is one
///   that meets the middle of the tube of a torus.
///
/// # At the edge of the surface's domain
///
/// The geometric check of a body evaluates the surface at an edge's p-curve, and one
/// `f64` outside the surface's domain is a fault. A p-curve that is returned is inside at
/// every point that the check takes, the two ends included. If none is found, it is an
/// error, such as [`FitError::Geometry`].
///
/// Where the path runs along the edge of the domain, rounding puts points of a p-curve
/// outside. Where it only touches the edge, the error of the fit does. So the p-curve is
/// held inside:
///
/// - If it is past the edge at a sample or at a point of the check, or closer to it than
///   `64 * f64::EPSILON` times its largest control value in `u` or in `v`, its control
///   points move away from that edge, by less the farther they are from it. A p-curve that
///   is 0 along an edge at 0 stays as it is, since it does not round.
/// - The first and the last control point stay as the map gave them. So a map that is
///   outside at one of the two ends, by however little, is an error.
/// - A straight p-curve of degree 1 along the edge has no other control point, so it gets
///   a knot in the middle. If [`max_interior_knots`](PcurveLimits::max_interior_knots) is
///   0 it does not, and one that rounds outside is an error.
/// - This is done only where the map is inside too, or outside by rounding only. That is
///   up to `64 * f64::EPSILON` times the end of the domain that is farther from 0
///   (`<=`). The map is asked for this at the points of the check too.
///
/// A p-curve that is still outside at a point of the check is moved again, up to 3 times in
/// all, and then fitted again to more samples. That may not mend one that is outside
/// because the map is, and it is an error once the samples run out. One that is outside by
/// more than rounding at a sample is an error at once.
///
/// Between those points the p-curve is not held. It can be outside there by rounding, very
/// close to an end that is on the edge, or by a part of the error of the fit, where the
/// path touches it. It is also outside there if the map is. The bound takes points there
/// too: one that is outside by rounding only, as above, is taken on the edge, and the bound
/// then includes how far that may be from it in space. One further out means more samples
/// again, or the error.
///
/// # Across the seam of a cylinder
///
/// No turn is added to a map or taken off. With a map or without one, a path that is found
/// to cross the seam leaves the domain of a cylinder that ends there, and that is an
/// error. Two kinds with both ends inside may be returned:
///
/// - If the request is at least as large as the path goes across, a p-curve that stays in
///   the domain.
/// - If the path goes across and back between the points that are looked at, a p-curve
///   that goes across there too, by however much the path does.
///
/// To get the path as it is, give a cylinder with the same frame and radius instead whose
/// `u` starts where the path starts, and goes on for at most a turn. The p-curve then
/// runs on past the seam. Whoever reads it on the other cylinder takes `u` modulo a turn.
/// A body does not do that: the surface of a face must hold the p-curves of its edges, so
/// there the edge is split at the seam, or the face is on the cylinder that starts with
/// the path.
///
/// # How it works
///
/// Each piece between two [breaks](Curve::breaks) of the curve is cut into 8 equal
/// intervals, or as many as the degree if that is more. In each round
/// [`approximate_curve_2d`] fits the map at the samples. It aims at the tolerance
/// over 4 times a bound on `|S_u| + |S_v|`, which is a distance in `(u, v)`. Where
/// that runs out of knots, `u` and `v` are each fitted as the length that a unit
/// step covers on the surface, within the tolerance over 8, so that on a wide
/// cylinder `v` is not asked as closely as the angle. The p-curve is held inside the
/// surface's domain, as above. Then the bound is taken over the samples, and
/// intervals are cut in two for the bound alone, without another fit, until it is as
/// close as above. If it is over the tolerance, some intervals between samples are
/// cut in two for the next round: of those whose
/// bound is over it, the ones whose own error is over half of it, or if there are
/// none, all of them. If a fit stops for want of samples, or the p-curve is outside the
/// surface's domain at a point of the check or between samples, every interval is.
///
/// # Errors
///
/// In this order:
///
/// 1. [`NurbsError::InvalidDegree`] in [`FitError::Nurbs`];
/// 2. for the curve and then the surface, the errors of
///    [`pcurve_error_bound`](crate::pcurve_error_bound) for a shape whose
///    derivatives have no bound;
/// 3. without a map, [`FitError::NoParameterMap`] unless the surface is a `Plane`, a
///    `Cylinder`, a `Cone`, a `Sphere` or a `Torus`. On the last four then those of
///    [`NurbsCurve::restrict`](nurbs::NurbsCurve::restrict), and
///    [`AmbiguousNearest`](geometry::GeometryError::AmbiguousNearest) in
///    [`FitError::Geometry`] for the first point found where the curve meets the axis, up
///    to the rounding above, other than at an end of it on a cone or a sphere; or meets the
///    middle of the tube of a torus; or goes round either so fast that two `f64`s next to
///    each other do not say which way;
/// 4. in each round, the errors of [`approximate_curve_2d`], whose distances are in
///    `(u, v)`, or in lengths once `u` and `v` are fitted as those, such as
///    [`FitError::NonFinitePoint`] for the first sample of the
///    round where the map gives no finite point; then those of
///    `pcurve_error_bound`, such as [`FitError::Geometry`] for a map that leaves the
///    surface. If the map gives no finite point where it is asked between samples, at the
///    edge of the surface's domain, that is [`FitError::NonFinitePoint`] with the index of
///    the next sample;
/// 5. [`FitError::PcurveBoundNotMet`] if the bound is over the tolerance and the
///    next round would take more samples than are allowed, or a sample between two
///    `f64`s next to each other. After a round without a bound it is the reason for
///    that instead: [`FitError::ToleranceNotMet`] if the fit stopped for want of
///    samples, or [`FitError::Geometry`] if the p-curve was outside the surface's
///    domain at a point of the check or between samples.
///
/// ```
/// use rcad_fit::{FitTolerance, PcurveLimits, fit_pcurve};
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
    let map: Box<dyn Fn(f64) -> Result<Point2, FitError> + '_> = match map {
        Some(map) => Box::new(|t| Ok(map(t))),
        None => {
            let own = OwnMap::new(curve, surface, &c, &s)?;
            Box::new(move |t| own.at(t))
        }
    };

    let tolerance = limits.tolerance.distance();
    // Infinite if the surface does not move at all, and 0 if it moves too fast.
    let target = tolerance / (4.0 * (s[1][0] + s[0][1]));
    let approximation = ApproximationLimits {
        tolerance: FitTolerance::new(target.clamp(f64::MIN_POSITIVE, f64::MAX))?,
        max_interior_knots: limits.max_interior_knots,
    };
    let lengths = in_lengths(&s, tolerance, limits.max_interior_knots);
    let mut by_length = false;

    let mut samples = first_samples(curve, degree);
    loop {
        let path: Vec<Point2> = samples.iter().map(|&t| map(t)).collect::<Result<_, _>>()?;
        let again = |(scale, limits)| fit_path(&path, &samples, degree, scale, limits);
        let fitted = match lengths.filter(|_| by_length) {
            Some(lengths) => again(lengths),
            None => match fit_path(&path, &samples, degree, [1.0; 2], approximation) {
                // Where that runs out of knots, the lengths may not.
                Err(error) if wants_knots(&error) => match lengths.map(again) {
                    Some(Err(other)) if !wants_samples(&other) => Err(error),
                    Some(fitted) => {
                        by_length = true;
                        fitted
                    }
                    None => Err(error),
                },
                fitted => fitted,
            },
        };
        let (pcurve, checked) = match fitted {
            Err(error) if wants_samples(&error) => {
                samples = halved(&samples, |_| true, limits.max_samples).ok_or(error)?;
                continue;
            }
            fitted => {
                let fitted = with_inner_point(fitted?, surface, limits.max_interior_knots)?;
                let domain = curve.domain();
                // These are the map's, whatever the samples are.
                check_inside(&fitted, surface, &[domain.start(), domain.end()])?;
                let checked = checked_at(curve, &fitted);
                let finite_map = |t: f64| finite(map(t)?, &samples, t);
                let held = held_inside(fitted, surface, &finite_map, &samples, &checked)?;
                (held, checked)
            }
        };
        let error_bound = ErrorBound::new(curve, surface, &pcurve, &c, &s)?.with_edge_slack();
        let mut parts = Vec::with_capacity(samples.len());
        error_bound.each_interval(&error_bound.samples(&samples), |part| parts.push(part))?;
        let parts = check_inside(&pcurve, surface, &checked)
            .and_then(|()| cut_until_close(&error_bound, parts, MAX_ADDED_POINTS));
        let parts = match parts {
            // The p-curve leaves the surface between samples, or by rounding at one.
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

/// The p-curve through the ends of `path`, whose points are at `samples`, and within
/// the tolerance of `limits` of those between, with `u` and `v` each `scale` times what it
/// is.
fn fit_path(
    path: &[Point2],
    samples: &[f64],
    degree: usize,
    [a, b]: [f64; 2],
    limits: ApproximationLimits,
) -> Result<NurbsCurve2, FitError> {
    let scaled: Vec<Point2> = path.iter().map(|p| Point2::new(p.u * a, p.v * b)).collect();
    let [start, end] = [scaled[0], scaled[scaled.len() - 1]].map(|position| EndCondition::Fixed {
        position,
        derivatives: &[],
    });
    let curve = approximate_curve_2d(degree, samples, &scaled, start, end, limits)?.curve;
    let points = curve.control_points().iter();
    let mut points: Vec<Point2> = points.map(|p| Point2::new(p.u / a, p.v / b)).collect();
    // The ends are the map's bit for bit, which scaling there and back may not keep.
    let last = points.len() - 1;
    (points[0], points[last]) = (path[0], path[path.len() - 1]);
    let weights = curve.weights().to_vec();
    Ok(NurbsCurve2::new(curve.knots().clone(), points, weights)?)
}

/// How to fit `u` and `v` each as the length that a unit step of it covers on the surface
/// of bounds `s` at the most, `None` if that is the fit of `(u, v)` as they are, or if
/// there is no such length. On a cylinder an angle covers the radius and `v` 1.
fn in_lengths(
    s: &SurfaceBounds,
    tolerance: f64,
    max_interior_knots: usize,
) -> Option<([f64; 2], ApproximationLimits)> {
    let scale = [s[1][0], s[0][1]];
    if scale == [1.0; 2] || !scale.iter().all(|&a| a > 0.0 && a.is_finite()) {
        return None;
    }
    // Off by `d` in both lengths together, the point is off by `sqrt(2) d` at the most.
    let target = (tolerance / 8.0).max(f64::MIN_POSITIVE);
    let limits = ApproximationLimits {
        tolerance: FitTolerance::new(target).ok()?,
        max_interior_knots,
    };
    Some((scale, limits))
}

/// `pcurve`, with a knot in its middle if it is one straight piece of degree 1 along the
/// edge of the domain of `surface`. That has no control point between its ends that
/// could be [pulled in](pull_in). It stays as it is if no knot is allowed.
fn with_inner_point(
    pcurve: NurbsCurve2,
    surface: &dyn Surface,
    max_interior_knots: usize,
) -> Result<NurbsCurve2, FitError> {
    let ends = pcurve.domain();
    let middle = between(ends.start(), ends.end());
    let Some(middle) = middle.filter(|_| pcurve.control_points().len() == 2) else {
        return Ok(pcurve);
    };
    let p = pcurve.point_at(middle)?;
    let at_edge = |domain, value: f64| {
        let room = EDGE_SLACK * value.abs();
        past_ends(domain, value)
            .iter()
            .any(|past| past + room > 0.0)
    };
    let along_edge = at_edge(surface.u_domain(), p.u) || at_edge(surface.v_domain(), p.v);
    if along_edge && max_interior_knots > 0 {
        Ok(pcurve.insert_knot(middle, 1)?)
    } else {
        Ok(pcurve)
    }
}

/// `point`, which the map gave for `t`. If it is not finite, the error names the first of
/// the `samples` that is not before `t`.
fn finite(point: Point2, samples: &[f64], t: f64) -> Result<Point2, FitError> {
    if point.u.is_finite() && point.v.is_finite() {
        Ok(point)
    } else {
        let index = samples.partition_point(|&sample| sample < t);
        Err(FitError::NonFinitePoint { index })
    }
}

/// Where the geometric check of a body samples a p-curve. The pieces of that end at the
/// breaks of the curve and of the p-curve.
fn checked_at(curve: &dyn Curve, pcurve: &NurbsCurve2) -> Vec<f64> {
    let domain = curve.domain();
    let ends = vec![domain.start(), domain.end()];
    let mut cuts = [curve.breaks(), pcurve.breaks(), ends].concat();
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let steps = cuts.windows(2).flat_map(|piece| {
        let (start, end) = (piece[0], piece[1]);
        let step = move |i| start + (end - start) * (f64::from(i) / f64::from(CHECK_STEPS));
        (0..CHECK_STEPS).map(step)
    });
    steps.chain([domain.end()]).collect()
}

/// `pcurve`, [moved](moved_inside) at the `samples` that it was fitted to and at the points
/// `checked`, until it is inside at all of the second. It may still be outside at one after
/// [`MOST_MOVES`].
fn held_inside(
    mut pcurve: NurbsCurve2,
    surface: &dyn Surface,
    map: &dyn Fn(f64) -> Result<Point2, FitError>,
    samples: &[f64],
    checked: &[f64],
) -> Result<NurbsCurve2, FitError> {
    let times = [samples, checked].concat();
    for _ in 0..MOST_MOVES {
        pcurve = moved_inside(&pcurve, surface, map, &times)?;
        if check_inside(&pcurve, surface, checked).is_ok() {
            break;
        }
    }
    Ok(pcurve)
}

/// `pcurve`, whose weights are all 1, with both coordinates [pulled in](pull_in) to the
/// domain of `surface` at those of `times` where `map` is inside it, or outside by
/// rounding only.
fn moved_inside(
    pcurve: &NurbsCurve2,
    surface: &dyn Surface,
    map: &dyn Fn(f64) -> Result<Point2, FitError>,
    times: &[f64],
) -> Result<NurbsCurve2, FitError> {
    let found: Vec<Point2> = times
        .iter()
        .map(|&t| pcurve.point_at(t))
        .collect::<Result<_, _>>()?;
    let held = |domain: ParameterRange, coordinate: fn(&Point2) -> f64| {
        let values = pcurve.control_points().iter().map(coordinate).collect();
        let found = times.iter().copied().zip(found.iter().map(coordinate));
        let on_surface = |t| {
            let mapped = onto_edge(domain, coordinate(&map(t)?), EDGE_SLACK);
            Ok(domain.check(mapped).is_ok())
        };
        pull_in(domain, pcurve.knots(), found, on_surface, values)
    };
    let u = held(surface.u_domain(), |p| p.u)?;
    let v = held(surface.v_domain(), |p| p.v)?;
    let points = u.into_iter().zip(v).map(|(u, v)| Point2::new(u, v));
    let weights = pcurve.weights().to_vec();
    Ok(NurbsCurve2::new(
        pcurve.knots().clone(),
        points.collect(),
        weights,
    )?)
}

/// Fails if `pcurve` is outside the domain of `surface` at one of `times`, by however
/// little, as the geometric check of a body does.
fn check_inside(
    pcurve: &NurbsCurve2,
    surface: &dyn Surface,
    times: &[f64],
) -> Result<(), FitError> {
    for &t in times {
        let p = pcurve.point_at(t)?;
        surface.u_domain().check(p.u)?;
        surface.v_domain().check(p.v)?;
    }
    Ok(())
}

/// How far `value` is past the start and past the end of `domain`: less than 0 if it is
/// inside.
fn past_ends(domain: ParameterRange, value: f64) -> [f64; 2] {
    [domain.start() - value, value - domain.end()]
}

/// The control `values` of a spline with weights of 1, moved so that it stays inside
/// `domain`. `found` is the spline's value at each `t` to look at. Those where
/// `on_surface` does not hold are left out: there the map itself is outside, and
/// [`check_inside`] is to find it.
///
/// The spline is to be [`EDGE_SLACK`] inside for each unit of its largest control value,
/// since rounding goes with that: at 0 there is none. If it is closer (`<`) to an end of
/// the domain, or past it, all values but the first and the last move away from that end.
/// A value at that end makes the whole move, one at the other end none, and one between
/// them its share. So the spline keeps its shape.
///
/// The geometric check samples a p-curve 1/16 of a span from its end. If that end is
/// on the edge and its other control points are this far inside, a p-curve of degree
/// `p` is `1 - (15/16)^p` of the way in there. For every degree that is more than its
/// `p` steps can round by, at `3/2 f64::EPSILON` each.
fn pull_in(
    domain: ParameterRange,
    knots: &KnotVector,
    found: impl Iterator<Item = (f64, f64)>,
    on_surface: impl Fn(f64) -> Result<bool, FitError>,
    mut values: Vec<f64>,
) -> Result<Vec<f64>, FitError> {
    let (last, width) = (values.len() - 1, domain.length());
    let room = EDGE_SLACK
        * values
            .iter()
            .fold(0.0_f64, |most, value| most.max(value.abs()));
    // The share that a value makes of the move away from the start, and from the end.
    let shares = |value: f64| [domain.end() - value, value - domain.start()].map(|d| d / width);
    let mut moves = [0.0_f64; 2];
    for (t, value) in found {
        let past = past_ends(domain, value);
        let near = past.map(|past| past + room > 0.0);
        if near == [false; 2] || !on_surface(t)? {
            continue;
        }
        // How much of a move the spline makes here, since its ends stay.
        let mut gains = [0.0; 2];
        let basis = knots.basis_functions(t)?;
        for (i, weight) in (basis.first()..).zip(&basis.values) {
            if 0 < i && i < last {
                let [start, end] = shares(values[i]);
                gains = [gains[0] + weight * start, gains[1] + weight * end];
            }
        }
        for end in 0..2 {
            if near[end] && gains[end] > 0.0 {
                moves[end] = moves[end].max(past[end].max(0.0) / gains[end] + room);
            }
        }
    }
    if moves == [0.0; 2] {
        return Ok(values);
    }
    // Half the domain takes a value at its end to the middle.
    let [up, down] = moves.map(|most| most.min(width / 2.0));
    for value in &mut values[1..last] {
        let [start, end] = shares(*value);
        *value += up * start - down * end;
    }
    Ok(values)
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

/// Whether a fit stopped for want of knots.
fn wants_knots(error: &FitError) -> bool {
    let reason = StopReason::KnotBudget;
    matches!(error, FitError::ToleranceNotMet { reason: found, .. } if *found == reason)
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
    use geometry::{Circle, Cylinder, Frame, GeometryError, Line, Plane, Point3, Vector3};
    use numeric::Tolerance;
    use nurbs::{NurbsCurve, NurbsSurface};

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

    /// On a cylinder of this radius an angle scaled there and back is not always itself.
    #[test]
    fn a_fit_in_lengths_keeps_an_eighth_of_the_tolerance_and_the_ends_of_the_path() {
        let (radius, tolerance, from) = (97.3, 1e-3, 0.7);
        let mut bounds = [[0.0; 5]; 5];
        (bounds[1][0], bounds[0][1]) = (radius, 1.0);
        let ([a, b], limits) = in_lengths(&bounds, tolerance, 1_000).unwrap();
        assert_eq!([a, b], [radius, 1.0]);
        // Far more samples than the fit needs, so that it does not go through each.
        let samples: Vec<f64> = (0..=2000).map(|i| f64::from(i) / 1000.0).collect();
        let at = |t: f64| Point2::new(from + t, 50.0 * (3.0 * t).sin());
        let path: Vec<Point2> = samples.iter().map(|&t| at(t)).collect();
        assert!([path[0].u, path[2000].u].iter().all(|u| u * a / a != *u));
        let curve = fit_path(&path, &samples, 3, [a, b], limits).unwrap();
        let points = curve.control_points();
        assert_eq!([points[0], points[points.len() - 1]], [path[0], path[2000]]);
        let off = |(&t, p): (&f64, &Point2)| {
            let q = curve.evaluate(t).unwrap();
            ((q.u - p.u) * a).hypot((q.v - p.v) * b)
        };
        let worst = samples.iter().zip(&path).map(off).fold(0.0, f64::max);
        assert!(worst <= tolerance / 8.0 + 1e-12, "{worst}");
        assert!(worst > tolerance / 16.0, "{worst}");
    }

    /// The curve has a break at 4 and the p-curve one at 2, so the check cuts `[0, 8]` into
    /// pieces of 2, 2 and 4, and each of those into 16 steps.
    #[test]
    fn a_p_curve_is_checked_at_the_steps_of_the_check_of_a_body() {
        let point = |x: f64| Point3::new(x, 0.0, 0.0);
        let knots = |inner: f64| KnotVector::new(1, vec![0.0, 0.0, inner, 8.0, 8.0]).unwrap();
        let points = [0.0, 4.0, 8.0].map(point).to_vec();
        let curve = NurbsCurve::new(knots(4.0), points, vec![1.0; 3]).unwrap();
        let points = [0.0, 2.0, 8.0].map(|u| Point2::new(u, 0.0)).to_vec();
        let pcurve = NurbsCurve2::new(knots(2.0), points, vec![1.0; 3]).unwrap();
        let fine = (0..32).map(|i| f64::from(i) / 8.0);
        let coarse = (16..=32).map(|i| f64::from(i) / 4.0);
        let expected: Vec<f64> = fine.chain(coarse).collect();
        assert_eq!(checked_at(&curve, &pcurve), expected);
    }

    /// The control `values` of one or two pieces of degree 2 over `[0, 8]` and `[8, 16]`,
    /// pulled in to `domain`. It is looked at in one place, 4, where the first three
    /// count by 1/4, 1/2 and 1/4.
    fn pulled(domain: (f64, f64), on_surface: bool, values: &[f64]) -> Vec<f64> {
        let knots: &[f64] = match values.len() {
            3 => &[0.0, 0.0, 0.0, 8.0, 8.0, 8.0],
            _ => &[0.0, 0.0, 0.0, 8.0, 8.0, 16.0, 16.0, 16.0],
        };
        let knots = KnotVector::new(2, knots.to_vec()).unwrap();
        let domain = ParameterRange::new(domain.0, domain.1).unwrap();
        let found = (values[0] + values[2]) / 4.0 + values[1] / 2.0;
        let found = [(4.0, found)].into_iter();
        pull_in(domain, &knots, found, |_| Ok(on_surface), values.to_vec()).unwrap()
    }

    /// The spline is at 4.5 for a domain that ends at 4. The room is `64 eps` of the
    /// largest value, and the values at the ends do not move.
    ///
    /// - First, the value 12 is 16 from the start of the domain, twice its length, so it
    ///   makes twice the move and brings the spline to 4 less the room. The value 0 makes
    ///   half the move.
    /// - Second, the inner values bring the spline in by half the move. They could also
    ///   take it away from the start, but it is not close to that.
    #[test]
    fn a_spline_past_the_edge_is_moved_inside_and_keeps_its_ends() {
        let [twelve, fourteen] = [12.0, 14.0].map(|most| most * 2.0_f64.powi(-46));
        for (values, expected) in [
            (
                [-2.0, 12.0, -4.0, 0.0, 3.0],
                [-2.0, 11.0 - 2.0 * twelve, -4.0, -0.25 - twelve / 2.0, 3.0],
            ),
            (
                [14.0, 0.0, 4.0, 0.0, 3.0],
                [
                    14.0,
                    -0.5 - fourteen / 2.0,
                    3.0 - fourteen,
                    -0.5 - fourteen / 2.0,
                    3.0,
                ],
            ),
        ] {
            for sign in [1.0, -1.0] {
                let (values, expected) = (values.map(|v| sign * v), expected.map(|v| sign * v));
                assert_eq!(pulled((-4.0, 4.0), true, &values), expected);
                // The map is outside too.
                assert_eq!(pulled((-4.0, 4.0), false, &values), values);
            }
        }
    }

    /// The room is `2^-44`, which is `64 eps` of 4, the largest value. One ulp there is
    /// `2^-51`, and the last value counts by 1/4.
    #[test]
    fn a_spline_is_moved_if_it_is_closer_to_the_edge_than_the_room() {
        let (room, ulp) = (2.0_f64.powi(-44), 2.0_f64.powi(-51));
        for (inside, moves) in [(room + ulp, false), (room, false), (room - ulp, true)] {
            for sign in [1.0, -1.0] {
                let values = [4.0, 4.0, 4.0 - 4.0 * inside].map(|v| sign * v);
                let mut expected = values;
                if moves {
                    expected[1] = sign * (4.0 - room);
                }
                let held = pulled((-4.0, 4.0), true, &values);
                assert_eq!(held, expected, "{inside:e}");
            }
        }
    }

    /// No move brings an end inside, so one that is outside moves nothing.
    #[test]
    fn a_spline_is_not_moved_for_its_ends() {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 8.0, 8.0, 8.0]).unwrap();
        let domain = ParameterRange::new(-4.0, 4.0).unwrap();
        for sign in [1.0, -1.0] {
            let values = [4.5, 1.0, -4.5].map(|v| sign * v).to_vec();
            let found = [(0.0, values[0]), (8.0, values[2])].into_iter();
            let held = pull_in(domain, &knots, found, |_| Ok(true), values.clone());
            assert_eq!(held.unwrap(), values);
        }
    }

    /// Rounding goes with the values, so there is none at 0.
    #[test]
    fn a_spline_at_an_edge_at_zero_stays() {
        for domain in [(0.0, 4.0), (-4.0, 0.0)] {
            assert_eq!(pulled(domain, true, &[0.0; 3]), [0.0; 3]);
        }
    }

    /// The room at each end is more than the whole domain, so it is half of that.
    #[test]
    fn a_domain_of_a_few_numbers_is_not_left_on_the_other_side() {
        let (middle, end) = (1.0 + 2.0 * f64::EPSILON, 1.0 + 4.0 * f64::EPSILON);
        for edge in [1.0, end] {
            assert_eq!(pulled((1.0, end), true, &[edge; 3]), [edge, middle, edge]);
        }
    }

    /// The plane over `[-4, 4]` in `u` and `[-2, 2]` in `v`.
    fn small_plane() -> Plane {
        let tolerance = Tolerance::default();
        let up = Vector3::new(0.0, 0.0, 1.0);
        let x = Vector3::new(1.0, 0.0, 0.0);
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), up, x, tolerance).unwrap();
        let [u, v] = [4.0, 2.0].map(|end: f64| ParameterRange::new(-end, end).unwrap());
        Plane::new(frame, u, v, tolerance).unwrap()
    }

    #[test]
    fn each_coordinate_of_a_p_curve_is_held_inside_its_own_domain() {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        for (ends, inner) in [
            ([(4.0, -1.0), (4.0, 1.0)], (4.0 - 2.0_f64.powi(-44), 0.0)),
            ([(-3.0, 2.0), (3.0, 2.0)], (0.0, 2.0 - 2.0_f64.powi(-45))),
        ] {
            let [start, end] = ends.map(|(u, v)| Point2::new(u, v));
            let middle = Point2::new((start.u + end.u) / 2.0, (start.v + end.v) / 2.0);
            let points = vec![start, middle, end];
            let pcurve = NurbsCurve2::new(knots.clone(), points, vec![1.0; 3]).unwrap();
            let map = |_| Ok(middle);
            let held = moved_inside(&pcurve, &small_plane(), &map, &[0.5]).unwrap();
            let inner = Point2::new(inner.0, inner.1);
            assert_eq!(held.control_points(), [start, inner, end]);
        }
    }

    /// What counts as rounding is `2^-44` for an end at 4 (`<=`). Further out it is the
    /// map that is outside, and the p-curve stays where it is.
    #[test]
    fn a_p_curve_is_held_inside_if_the_map_is_outside_by_rounding_only() {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let most: f64 = 4.0 + 2.0_f64.powi(-44);
        for (mapped, held) in [
            (3.0, true),
            (most.next_down(), true),
            (most, true),
            (most.next_up(), false),
        ] {
            for sign in [1.0, -1.0] {
                let points = [-1.0, 0.0, 1.0].map(|v| Point2::new(sign * 4.0, v));
                let pcurve = NurbsCurve2::new(knots.clone(), points.to_vec(), vec![1.0; 3]);
                let map = |_| Ok(Point2::new(sign * mapped, 0.0));
                let inside = moved_inside(&pcurve.unwrap(), &small_plane(), &map, &[0.5]).unwrap();
                let u = if held { 4.0 - 2.0_f64.powi(-44) } else { 4.0 };
                assert_eq!(inside.control_points()[1].u, sign * u, "{mapped}");
            }
        }
    }

    /// `v` ends at 2, and the p-curve is `inner / 2` there in its middle. One move is at most
    /// half of the domain, 2, so it takes `inner` to `(inner - 2) / 2`, and from 10 to 4. That
    /// is on the edge. So from 46 it takes 3 moves, which is the most, and from 94 it would
    /// take 4.
    #[test]
    fn a_p_curve_is_moved_up_to_3_times() {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let map = |_| Ok(Point2::new(0.0, 0.0));
        for (inner, moved) in [
            (4.0, 4.0),
            (10.0, 4.0),
            (22.0, 4.0),
            (46.0, 4.0),
            (94.0, 10.0),
        ] {
            let points = [0.0, inner, 0.0].map(|v| Point2::new(0.0, v)).to_vec();
            let pcurve = NurbsCurve2::new(knots.clone(), points, vec![1.0; 3]).unwrap();
            let held = held_inside(pcurve, &small_plane(), &map, &[], &[0.5]).unwrap();
            assert!(
                (held.control_points()[1].v - moved).abs() < 1e-12,
                "{inner}"
            );
        }
    }

    /// The p-curve is constant in the coordinate that is past the edge. One ulp is enough, as
    /// it is for the check of a body, and the end itself is inside (`<=`).
    #[test]
    fn a_p_curve_outside_by_one_ulp_at_one_place_fails_the_check() {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        for end in [4.0_f64, 2.0] {
            for (at, inside) in [(end.next_down(), true), (end, true), (end.next_up(), false)] {
                for at in [at, -at] {
                    let points = [0.0, 1.0].map(|along| match end {
                        4.0 => Point2::new(at, along),
                        _ => Point2::new(along, at),
                    });
                    let pcurve = NurbsCurve2::new(knots.clone(), points.to_vec(), vec![1.0; 2]);
                    let error = GeometryError::ParameterOutOfDomain {
                        parameter: at,
                        domain: ParameterRange::new(-end, end).unwrap(),
                    };
                    let expected = if inside { Ok(()) } else { Err(error.into()) };
                    let checked = check_inside(&pcurve.unwrap(), &small_plane(), &[0.5]);
                    assert_eq!(checked, expected);
                }
            }
        }
    }

    /// The limit is `64 eps` of the middle's own value inside the edge, which is between
    /// the two `f64`s here: `2^-44` inside is just more than that of 4, and one ulp
    /// closer is less.
    #[test]
    fn a_straight_p_curve_has_a_knot_only_along_the_edge_and_if_one_is_allowed() {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 8.0, 8.0]).unwrap();
        let away = 4.0 - 2.0_f64.powi(-44);
        for (at, along_edge) in [
            (4.0, true),
            (away.next_up(), true),
            (away, false),
            (0.0, false),
        ] {
            for sign in [1.0, -1.0] {
                let u = [(sign * at, -1.0), (sign * at, 1.0)];
                let v = [(-1.0, sign * at / 2.0), (1.0, sign * at / 2.0)];
                for (ends, allowed) in [(u, 0), (u, 1), (v, 0), (v, 1)] {
                    let points = ends.map(|(u, v)| Point2::new(u, v)).to_vec();
                    let line = NurbsCurve2::new(knots.clone(), points, vec![1.0; 2]).unwrap();
                    let given = with_inner_point(line.clone(), &small_plane(), allowed).unwrap();
                    let expected = if along_edge && allowed > 0 {
                        line.insert_knot(4.0, 1).unwrap()
                    } else {
                        line
                    };
                    assert_eq!(given, expected, "{ends:?}, {allowed}");
                }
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
