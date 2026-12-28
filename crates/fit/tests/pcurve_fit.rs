//! Behavioural tests for `fit_pcurve`: a p-curve at its edge's parameter, with a
//! bound on its 3D error that meets the request and is at most twice the true
//! error.
//!
//! Oracles, none of which evaluates a surface with the library:
//!
//! - the plan's: an oblique ellipse on a cylinder. The plane at tilt `theta`
//!   through the foot of the axis cuts the cylinder of radius `r` in
//!   `(r cos t, r sin t, A cos t)`, `A = r tan(theta)`, an ellipse of radii
//!   `r / cos(theta)` and `r` whose parameter is the cylinder's angle, so its
//!   exact p-curve is `(t, A cos t)`;
//! - a circle on a revolved spline, whose point at `(u, v)` is the profile's
//!   point at `v` turned by the angle of `u`, which the half-angle formula gives.
//!   Its exact p-curve is that angle's inverse, which is only once
//!   differentiable where two arcs of the surface meet;
//! - a level circle on a cylinder, written as a spline of two arcs. The half-angle
//!   formula gives its angle, which is its exact `u`;
//! - a plane's point, worked out from its frame.
//!
//! The true error of a fit is the largest of 201 samples between each two of its
//! knots, and of 201 more around the largest there. The knots can be a millionth of
//! the domain apart, so samples spread over the whole of it could miss it.
//!
//! The limits, the thresholds and the errors are in `pcurve_fit_boundaries.rs`.

use geometry::{
    Circle, Curve, Cylinder, Ellipse, Frame, GeometryError, ParameterRange, Plane, Point2, Point3,
    Surface, Vector3,
};
use numeric::Tolerance;
use nurbs::{AngleMap, KnotVector, NurbsCurve, NurbsSurface};
use rcad_fit::{
    FitError, FitTolerance, PcurveFit, PcurveLimits, StopReason, fit_pcurve, pcurve_error_bound,
};
use std::cell::RefCell;
use std::f64::consts::{PI, TAU};

// ---- helpers ----

fn tol() -> Tolerance {
    Tolerance::new(1e-9, 1e-11).unwrap()
}

fn frame(origin: [f64; 3], z: [f64; 3], x_hint: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(origin[0], origin[1], origin[2]),
        Vector3::new(z[0], z[1], z[2]),
        Vector3::new(x_hint[0], x_hint[1], x_hint[2]),
        tol(),
    )
    .unwrap()
}

/// The frame of the axes, `height` up.
pub(crate) fn upright(height: f64) -> Frame {
    frame([0.0, 0.0, height], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn range(a: f64, b: f64) -> ParameterRange {
    ParameterRange::new(a, b).unwrap()
}

pub(crate) fn limits(request: f64) -> PcurveLimits {
    PcurveLimits::new(FitTolerance::new(request).unwrap())
}

fn uniform(domain: ParameterRange, n: usize) -> Vec<f64> {
    let (a, b) = (domain.start(), domain.end());
    let mut t: Vec<f64> = (0..n)
        .map(|i| a + (b - a) * (i as f64 / n as f64))
        .collect();
    t.push(b);
    t
}

/// The largest of `error` over `domain`, from 201 samples and then 201 more around
/// the largest of those.
fn largest(domain: ParameterRange, error: impl Fn(f64) -> f64) -> f64 {
    let t = uniform(domain, 200);
    let values: Vec<f64> = t.iter().map(|&t| error(t)).collect();
    let worst = (0..t.len())
        .max_by(|&i, &j| values[i].total_cmp(&values[j]))
        .unwrap();
    let around = range(t[worst.max(1) - 1], t[(worst + 1).min(t.len() - 1)]);
    let closer = uniform(around, 200).into_iter().map(error);
    closer.fold(values[worst], f64::max)
}

/// The largest distance between `surface`, in closed form, at the p-curve and
/// `curve` at the same parameter.
pub(crate) fn true_error(
    fit: &PcurveFit,
    curve: impl Fn(f64) -> [f64; 3],
    surface: impl Fn(f64, f64) -> [f64; 3],
) -> f64 {
    let error = |t| {
        let uv = fit.curve.point_at(t).unwrap();
        let (s, c) = (surface(uv.u, uv.v), curve(t));
        ((s[0] - c[0]).powi(2) + (s[1] - c[1]).powi(2) + (s[2] - c[2]).powi(2)).sqrt()
    };
    let mut knots = fit.curve.knots().as_slice().to_vec();
    knots.dedup();
    let spans = knots
        .windows(2)
        .map(|span| largest(range(span[0], span[1]), error));
    spans.fold(0.0, f64::max)
}

/// What a fit promises: a bound that meets the request, covers the true error,
/// and is at most twice it.
pub(crate) fn assert_promise(what: &str, request: f64, fit: &PcurveFit, error: f64) {
    let bound = fit.bound;
    assert!(
        bound <= request,
        "{what}: the bound {bound:e} is over the request"
    );
    assert!(error <= bound, "{what}: {error:e} over the bound {bound:e}");
    assert!(
        bound <= 2.0 * error,
        "{what}: the bound {bound:e} is {} times the true error {error:e}",
        bound / error
    );
}

// ---- the plan's oracle: an oblique ellipse on a cylinder ----

fn cylinder(r: f64) -> Cylinder {
    let heights = range(-2.0 * r, 2.0 * r);
    Cylinder::new(upright(0.0), r, ParameterRange::FULL_TURN, heights, tol()).unwrap()
}

/// The ellipse cut from the cylinder of radius `r` at a tilt of `degrees`.
pub(crate) struct Oblique {
    r: f64,
    amplitude: f64,
    pub(crate) ellipse: Ellipse,
}

impl Oblique {
    pub(crate) fn new(r: f64, degrees: f64, domain: ParameterRange) -> Self {
        let (sin, cos) = degrees.to_radians().sin_cos();
        let tilted = frame([0.0; 3], [-sin, 0.0, cos], [cos, 0.0, sin]);
        Self {
            r,
            amplitude: r * sin / cos,
            ellipse: Ellipse::new(tilted, r / cos, r, domain, tol()).unwrap(),
        }
    }

    pub(crate) fn path(&self, t: f64) -> Point2 {
        Point2::new(t, self.amplitude * t.cos())
    }

    fn fit(&self, limits: PcurveLimits) -> Result<PcurveFit, FitError> {
        fit_pcurve(
            &self.ellipse,
            &cylinder(self.r),
            Some(&|t| self.path(t)),
            limits,
        )
    }

    pub(crate) fn true_error(&self, fit: &PcurveFit) -> f64 {
        let on_cylinder = |u: f64, v: f64| [self.r * u.cos(), self.r * u.sin(), v];
        true_error(
            fit,
            |t| on_cylinder(t, self.amplitude * t.cos()),
            on_cylinder,
        )
    }

    fn check(&self, what: &str, limits: PcurveLimits) {
        let fit = self
            .fit(limits)
            .unwrap_or_else(|error| panic!("{what}: {error}"));
        assert_promise(
            what,
            limits.tolerance.distance(),
            &fit,
            self.true_error(&fit),
        );
    }
}

#[test]
fn the_bound_of_an_oblique_ellipse_is_at_most_twice_its_true_error() {
    for degrees in [30.0, 45.0, 60.0] {
        let edge = Oblique::new(10.0, degrees, ParameterRange::FULL_TURN);
        for request in [1e-3, 1e-5, 1e-7] {
            edge.check(&format!("{degrees} degrees, {request:e}"), limits(request));
        }
    }
}

/// A thousand times the size is as hard as a request a thousand times smaller,
/// and an ellipse that is nearly a circle has a p-curve that is nearly straight.
#[test]
fn the_promise_holds_across_sizes_tilts_and_part_arcs() {
    let whole = ParameterRange::FULL_TURN;
    for (r, degrees, domain) in [
        (1.0, 45.0, whole),
        (100.0, 45.0, whole),
        (1000.0, 45.0, whole),
        (10.0, 1e-4, whole),
        (10.0, 60.0, range(0.4, 5.1)),
    ] {
        let edge = Oblique::new(r, degrees, domain);
        for request in [1e-3, 1e-5] {
            let what = format!("r = {r}, {degrees} degrees, {request:e}");
            edge.check(&what, limits(request));
        }
    }
}

/// The parameters that `fit` asks its map for, round by round. Each round starts at
/// the start of the domain and asks for its samples, at least 9. The map is also asked
/// where a p-curve is at an edge of the domain, to hold it inside. Those runs are
/// shorter here, and are left out.
fn rounds(
    map: impl Fn(f64) -> Point2,
    fit: impl FnOnce(&dyn Fn(f64) -> Point2) -> Result<PcurveFit, FitError>,
) -> (Vec<Vec<f64>>, Result<PcurveFit, FitError>) {
    let asked = RefCell::new(Vec::new());
    let fit = fit(&|t| {
        asked.borrow_mut().push(t);
        map(t)
    });
    let mut rounds: Vec<Vec<f64>> = Vec::new();
    for t in asked.into_inner() {
        match rounds.last_mut() {
            Some(round) if t > round[0] => round.push(t),
            _ => rounds.push(vec![t]),
        }
    }
    rounds.retain(|round| round.len() > 8);
    (rounds, fit)
}

/// `samples` and the middle of each two next to each other.
fn with_middles(samples: &[f64]) -> Vec<f64> {
    let mut finer = vec![samples[0]];
    for pair in samples.windows(2) {
        finer.extend([pair[0] + (pair[1] - pair[0]) / 2.0, pair[1]]);
    }
    finer
}

/// Checks the round after each one that has no fit, which has no bound to say which
/// intervals need more samples: every one of them is cut in two. A limit of the
/// samples of one round makes that the last, so that the error is its reason. Gives
/// those reasons, and what the fit came to with up to 1,000 samples.
fn check_the_rounds_without_a_fit(
    edge: &Oblique,
    map: &dyn Fn(f64) -> Point2,
    limits: PcurveLimits,
) -> (Vec<StopReason>, Result<PcurveFit, FitError>) {
    let fit = |max_samples| {
        let limits = limits.with_max_samples(max_samples);
        rounds(map, |map| {
            fit_pcurve(&edge.ellipse, &cylinder(edge.r), Some(map), limits)
        })
    };
    let (rounds, last) = fit(1_000);
    let mut reasons = Vec::new();
    for two in rounds.windows(2) {
        if let Err(FitError::ToleranceNotMet { reason, .. }) = fit(two[0].len()).1 {
            assert_eq!(two[1], with_middles(&two[0]), "{limits:?}");
            reasons.push(reason);
        }
    }
    (reasons, last)
}

/// In some round of each of these the fit has no sample left where it needs a knot.
/// Whether it does can hang on the last bits of the maths library. These cases stalled for
/// every one of many ways of moving them.
#[test]
fn every_interval_is_cut_after_a_fit_that_stalls() {
    for (degree, degrees, request) in [
        (2, 30.0, 1e-3),
        (2, 60.0, 1e-3),
        (4, 55.0, 3e-4),
        (6, 30.0, 1e-7),
    ] {
        let what = format!("degree {degree}, {degrees} degrees, {request:e}");
        let edge = Oblique::new(10.0, degrees, ParameterRange::FULL_TURN);
        let limits = limits(request).with_degree(degree);
        let (reasons, met) = check_the_rounds_without_a_fit(&edge, &|t| edge.path(t), limits);
        assert!(reasons.contains(&StopReason::Stalled), "{what}");
        let met = met.unwrap();
        assert_promise(&what, request, &met, edge.true_error(&met));
    }
}

/// At degree 11 and 89 equally spaced samples there are too few for the next knot. The
/// map is off by 1e-3, so that every interval needs samples in every round, and they
/// stay equally spaced.
#[test]
fn every_interval_is_cut_after_a_fit_without_enough_samples_for_its_knots() {
    let edge = Oblique::new(10.0, 45.0, ParameterRange::FULL_TURN);
    let off = |t: f64| Point2::new(t, edge.path(t).v + 1e-3);
    let limits = limits(1e-7).with_degree(11);
    let (reasons, refused) = check_the_rounds_without_a_fit(&edge, &off, limits);
    assert!(
        matches!(reasons[..], [StopReason::RankDeficient { .. }, ..]),
        "{reasons:?}"
    );
    assert!(
        matches!(refused, Err(FitError::PcurveBoundNotMet { .. })),
        "{refused:?}"
    );
}

/// The samples are not doubled past the limit, and there is no bound to return.
#[test]
fn a_fit_that_runs_out_of_samples_at_the_limit_says_so() {
    let edge = Oblique::new(10.0, 60.0, ParameterRange::FULL_TURN);
    let error = edge.fit(limits(1e-3).with_degree(2).with_max_samples(130));
    assert!(
        matches!(error, Err(FitError::ToleranceNotMet { .. })),
        "{error:?}"
    );
}

/// A p-curve of a high degree through equally spaced samples swings out between
/// them. On a whole turn this one leaves the surface near the start of `u`, though
/// the map does not. Nothing can be said of the bound there, so every interval is
/// cut in two, and more samples hold the p-curve in.
#[test]
fn a_p_curve_that_leaves_the_surface_between_samples_is_given_more() {
    let revolved = Revolved {
        radii: &[12.0, 8.0],
        heights: &[0.0, 4.0],
        end: TAU,
    };
    let request = 1e-2;
    let fit = |max_samples| {
        let limits = limits(request)
            .with_degree(12)
            .with_max_samples(max_samples);
        rounds(|t| revolved.path(t), |map| revolved.fit(map, limits))
    };
    let (only, left) = fit(13);
    assert!(matches!(
        left,
        Err(FitError::Geometry(
            GeometryError::ParameterOutOfDomain { .. }
        ))
    ));
    let (rounds, met) = fit(10_000);
    assert_eq!(rounds[..2], [only[0].clone(), with_middles(&only[0])]);
    let met = met.unwrap();
    assert!(met.samples > 13);
    assert_promise("degree 12", request, &met, revolved.true_error(&met));
}

#[test]
fn the_p_curve_has_the_domain_of_the_curve_and_the_ends_of_the_map_bit_for_bit() {
    let bits = |p: Point2| [p.u.to_bits(), p.v.to_bits()];
    for domain in [ParameterRange::FULL_TURN, range(0.4, 5.1)] {
        let edge = Oblique::new(10.0, 45.0, domain);
        let curve = edge.fit(limits(1e-5)).unwrap().curve;
        assert_eq!(curve.domain(), domain);
        let points = curve.control_points();
        for (t, control) in [
            (domain.start(), points[0]),
            (domain.end(), points[points.len() - 1]),
        ] {
            let mapped = edge.path(t);
            assert_eq!(bits(control), bits(mapped));
            assert_eq!(bits(curve.point_at(t).unwrap()), bits(mapped));
        }
    }
}

#[test]
fn equal_inputs_give_equal_bits() {
    let edge = Oblique::new(10.0, 45.0, ParameterRange::FULL_TURN);
    let [a, b] = [(); 2].map(|()| edge.fit(limits(1e-5)).unwrap());
    assert_eq!(a.bound.to_bits(), b.bound.to_bits());
    assert_eq!(a.samples, b.samples);
    let bits = |fit: &PcurveFit| -> Vec<u64> {
        let points = fit.curve.control_points().iter();
        let coordinates = points.flat_map(|p| [p.u, p.v]);
        let knots = fit.curve.knots().as_slice().iter().copied();
        knots.chain(coordinates).map(f64::to_bits).collect()
    };
    assert_eq!(bits(&a), bits(&b));
}

// ---- the first exception: a p-curve that is already exact ----

/// The circle at height 0.25 on the cylinder of radius 10.
fn level_circle() -> Circle {
    Circle::new(upright(0.25), 10.0, ParameterRange::FULL_TURN, tol()).unwrap()
}

/// The p-curve is a straight line, exact to rounding, so no bound is within
/// twice its error. The bound stops at 8 times the allowance for rounding, which
/// is what is left of the bound over many samples. It does not go with the
/// request.
#[test]
fn an_exact_p_curve_has_a_bound_of_at_most_eight_times_the_allowance() {
    let (circle, cylinder) = (level_circle(), cylinder(10.0));
    let map = |t: f64| Point2::new(t, 0.25);
    let fit = |request| fit_pcurve(&circle, &cylinder, Some(&map), limits(request)).unwrap();
    let first = fit(1e30);
    let many = uniform(ParameterRange::FULL_TURN, 65_536);
    let allowance = pcurve_error_bound(&circle, &cylinder, &first.curve, &many).unwrap();
    assert!(allowance < 1e-12);
    assert!(
        allowance < first.bound && first.bound <= 8.0 * allowance,
        "{} against {allowance}",
        first.bound
    );
    for request in [1e-3, 1e-9] {
        assert_eq!(fit(request).bound.to_bits(), first.bound.to_bits());
    }
}

/// A request under that is still met, with more samples, down to about the
/// allowance itself. Under the allowance nothing meets it.
#[test]
fn a_request_under_eight_times_the_allowance_takes_more_samples() {
    let (circle, cylinder) = (level_circle(), cylinder(10.0));
    let map = |t: f64| Point2::new(t, 0.25);
    let fit = |request| fit_pcurve(&circle, &cylinder, Some(&map), limits(request));
    let first = fit(1e30).unwrap();
    let request = first.bound / 2.0;
    let less = fit(request).unwrap();
    assert!(less.bound <= request);
    assert!(less.samples > first.samples);
    assert!(fit(first.bound / 16.0).is_err());
}

// ---- a circle on a revolved spline ----

/// The surface that a Bezier profile of `radii` and `heights` sweeps when it is
/// turned from 0 to `end` about the z axis, and the circle halfway along it.
pub(crate) struct Revolved<'a> {
    pub(crate) radii: &'a [f64],
    pub(crate) heights: &'a [f64],
    pub(crate) end: f64,
}

impl Revolved<'_> {
    pub(crate) fn circle_of(&self, radius: f64, height: f64) -> Circle {
        Circle::new(upright(height), radius, range(0.0, self.end), tol()).unwrap()
    }

    fn circle(&self) -> Circle {
        self.circle_of(bezier(self.radii, 0.5), bezier(self.heights, 0.5))
    }

    pub(crate) fn arcs(&self) -> usize {
        AngleMap::from_circle(&self.circle()).joins().len() - 1
    }

    fn path(&self, t: f64) -> Point2 {
        let angles = AngleMap::from_circle(&self.circle());
        Point2::new(angles.parameter_at(t).unwrap(), 0.5)
    }

    fn fit(
        &self,
        map: &dyn Fn(f64) -> Point2,
        limits: PcurveLimits,
    ) -> Result<PcurveFit, FitError> {
        fit_pcurve(&self.circle(), &self.surface(), Some(map), limits)
    }

    fn true_error(&self, fit: &PcurveFit) -> f64 {
        let (r, height) = (bezier(self.radii, 0.5), bezier(self.heights, 0.5));
        let arcs = self.arcs();
        true_error(
            fit,
            |t| [r * t.cos(), r * t.sin(), height],
            |u, v| self.point(arcs, u, v),
        )
    }

    /// Each control point of the unit circle's spline, times each of the profile.
    pub(crate) fn surface(&self) -> NurbsSurface {
        let turn = NurbsCurve::from_circle(&self.circle_of(1.0, 0.0)).unwrap();
        let (mut net, mut weights) = (Vec::new(), Vec::new());
        for (c, &w) in turn.control_points().iter().zip(turn.weights()) {
            for (&r, &z) in self.radii.iter().zip(self.heights) {
                net.push(Point3::new(c.x * r, c.y * r, z));
                weights.push(w);
            }
        }
        let count = self.radii.len();
        let profile = [vec![0.0; count], vec![1.0; count]].concat();
        let profile = KnotVector::new(count - 1, profile).unwrap();
        NurbsSurface::new(turn.knots().clone(), profile, net, weights).unwrap()
    }

    /// The profile's point at `v`, turned by the angle of `u`: with `x` from -1
    /// to 1 along an arc of `a` radians, that is `2 atan(x tan(a / 4))` from the
    /// arc's middle.
    pub(crate) fn point(&self, arcs: usize, u: f64, v: f64) -> [f64; 3] {
        let arc = self.end / arcs as f64;
        let index = ((u / arc) as usize).min(arcs - 1);
        let middle = (index as f64 + 0.5) * arc;
        let x = (u - middle) / (arc / 2.0);
        let (sin, cos) = (middle + 2.0 * (x * (arc / 4.0).tan()).atan()).sin_cos();
        let r = bezier(self.radii, v);
        [r * cos, r * sin, bezier(self.heights, v)]
    }
}

/// The Bezier polynomial with these coefficients, by repeated interpolation.
fn bezier(coefficients: &[f64], v: f64) -> f64 {
    let mut row = coefficients.to_vec();
    while row.len() > 1 {
        row = row
            .windows(2)
            .map(|p| p[0] * (1.0 - v) + p[1] * v)
            .collect();
    }
    row[0]
}

/// P4-26a's case: the circle of radius 10 halfway up a cone and a dome, over 1 to
/// 4 arcs, whole and part turns. The p-curve crosses a break of the surface at
/// each join, where the bound is of first order, and the map is not smooth there.
#[test]
fn a_circle_on_a_revolved_spline_keeps_the_promise() {
    let cone: (&[f64], &[f64]) = (&[12.0, 8.0], &[0.0, 4.0]);
    let dome: (&[f64], &[f64]) = (&[8.0, 11.0, 10.0], &[0.0, 3.0, 4.0]);
    let mut cases = Vec::new();
    for (end, arcs) in [(1.2, 1), (2.5, 2), (PI, 2), (4.0, 3), (5.5, 4), (TAU, 4)] {
        cases.extend([(cone, end, arcs, 1e-3), (dome, end, arcs, 1e-5)]);
    }
    cases.extend([(dome, 4.0, 3, 1e-6), (cone, TAU, 4, 1e-6)]);
    for ((radii, heights), end, arcs, request) in cases {
        let what = format!("{radii:?} over {end} at {request:e}");
        let revolved = Revolved {
            radii,
            heights,
            end,
        };
        assert_eq!(revolved.circle().radius(), 10.0);
        assert_eq!(revolved.arcs(), arcs);
        let fit = revolved
            .fit(&|t| revolved.path(t), limits(request))
            .unwrap_or_else(|error| panic!("{what}: {error}"));
        let error = revolved.true_error(&fit);
        assert_promise(&what, request, &fit, error);
    }
}

// ---- a curve whose speed jumps ----

/// The circle of radius 10 at height 0, as a spline of two arcs of 1.5 radians,
/// over `[0, 1]` and `[1, 1 + slower]`: its speed drops by that factor at 1.
struct TwoArcs {
    slower: f64,
}

impl TwoArcs {
    fn curve(&self) -> NurbsCurve {
        let end = 1.0 + self.slower;
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, end, end, end];
        let half = 0.75_f64;
        let corner = 10.0 / half.cos();
        let points = [(0.0, 10.0), (1.0, corner), (2.0, 10.0), (3.0, corner)];
        let points = points.into_iter().chain([(4.0, 10.0)]);
        NurbsCurve::new(
            KnotVector::new(2, knots).unwrap(),
            points
                .map(|(i, r)| Point3::new(r * (i * half).cos(), r * (i * half).sin(), 0.0))
                .collect(),
            vec![1.0, half.cos(), 1.0, half.cos(), 1.0],
        )
        .unwrap()
    }

    /// With `x` from -1 to 1 along an arc of `a` radians, the angle from its
    /// middle is `2 atan(x tan(a / 4))`.
    fn angle(&self, t: f64) -> f64 {
        let (middle, along) = if t < 1.0 {
            (0.75, t)
        } else {
            (2.25, (t - 1.0) / self.slower)
        };
        middle + 2.0 * ((2.0 * along - 1.0) * 0.375_f64.tan()).atan()
    }
}

/// The p-curve has no knot repeated at the jump, so its error is largest there, and
/// only the intervals beside it need more samples. If every interval whose bound is
/// over the request got them, that would be nearly all in each round: 5,140 samples
/// for the first case, and more than the 10,000 allowed for the next two.
///
/// The path starts at `u = 0`, and the map can be an ulp off there, on either side. So the
/// cylinder goes on past both ends of the path.
#[test]
fn a_curve_whose_speed_jumps_gets_samples_only_where_its_error_is() {
    let around = range(-1.0, 5.0);
    let surface = Cylinder::new(upright(0.0), 10.0, around, range(-1.0, 1.0), tol()).unwrap();
    for (slower, request) in [
        (1.25, 1e-5),
        (1.25, 1e-6),
        (2.0, 1e-5),
        (4.0, 1e-4),
        (10.0, 1e-4),
    ] {
        let what = format!("{slower} times slower at {request:e}");
        let arcs = TwoArcs { slower };
        let map = |t: f64| Point2::new(arcs.angle(t), 0.0);
        let fit = fit_pcurve(&arcs.curve(), &surface, Some(&map), limits(request))
            .unwrap_or_else(|error| panic!("{what}: {error}"));
        assert!(fit.samples < 1_000, "{what}: {} samples", fit.samples);
        let on_cylinder = |u: f64, v: f64| [10.0 * u.cos(), 10.0 * u.sin(), v];
        let error = true_error(&fit, |t| on_cylinder(arcs.angle(t), 0.0), on_cylinder);
        assert_promise(&what, request, &fit, error);
    }
}

// ---- the second exception: an edge along a join of the surface ----

/// The p-curve is exact and runs along the join at `u = 1`, so the bound only
/// halves with the intervals. It stops at 65,536 points more than the fit had:
/// here at 65,536 intervals, which are 65,528 points more. From there on only
/// more samples bring it down, and 1e-5 would take a million.
#[test]
fn an_edge_along_a_join_stops_at_the_cap_on_points() {
    let revolved = Revolved {
        radii: &[8.0, 11.0, 10.0],
        heights: &[0.0, 3.0, 4.0],
        end: 2.0,
    };
    let surface = revolved.surface();
    assert_eq!(surface.u_breaks(), [1.0]);
    let edge = surface.curve_at_u(1.0).unwrap();
    let map = |t: f64| Point2::new(1.0, t);
    let fit = |request| {
        let limits = limits(request).with_degree(1).with_max_samples(100);
        fit_pcurve(&edge, &surface, Some(&map), limits)
    };
    let first = fit(1e-2).unwrap();
    let points = uniform(range(0.0, 1.0), 65_536);
    let capped = pcurve_error_bound(&edge, &surface, &first.curve, &points).unwrap();
    assert_eq!(first.bound.to_bits(), capped.to_bits());
    assert_eq!(first.samples, 9);
    assert!((1e-4..2e-4).contains(&capped), "{capped}");
    assert_eq!(fit(1e-3).unwrap(), first);
    match fit(1e-5) {
        Err(FitError::PcurveBoundNotMet { bound, .. }) => assert!(bound > 1e-5),
        other => panic!("{other:?}"),
    }
}

// ---- spline curves on a plane ----

/// A curve in the plane of a skew frame, with its projection as the map.
fn assert_fits_in_a_plane(
    what: &str,
    degree: usize,
    knots: &[f64],
    points: &[[f64; 2]],
    w: &[f64],
) {
    let f = frame([1.0, 2.0, 3.0], [1.0, 1.0, 1.0], [1.0, 0.0, 0.0]);
    let plane = Plane::new(f, range(-50.0, 50.0), range(-50.0, 50.0), tol()).unwrap();
    let on_plane = |u: f64, v: f64| f.origin() + f.x_axis() * u + f.y_axis() * v;
    let curve = NurbsCurve::new(
        KnotVector::new(degree, knots.to_vec()).unwrap(),
        points.iter().map(|&[u, v]| on_plane(u, v)).collect(),
        w.to_vec(),
    )
    .unwrap();
    let map = |t: f64| {
        let d = curve.evaluate(t).unwrap() - f.origin();
        Point2::new(d.dot(f.x_axis()), d.dot(f.y_axis()))
    };
    let request = 1e-6;
    let fit = fit_pcurve(&curve, &plane, Some(&map), limits(request)).unwrap();
    let coordinates = |p: Point3| [p.x, p.y, p.z];
    let error = true_error(
        &fit,
        |t| coordinates(curve.evaluate(t).unwrap()),
        |u, v| coordinates(on_plane(u, v)),
    );
    assert_promise(what, request, &fit, error);
}

#[test]
fn a_spline_curve_in_a_plane_fits_with_its_projection_as_the_map() {
    assert_fits_in_a_plane(
        "a rational quarter circle",
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[[10.0, 0.0], [10.0, 10.0], [0.0, 10.0]],
        &[1.0, 0.5_f64.sqrt(), 1.0],
    );
    assert_fits_in_a_plane(
        "a quintic with a break at 0.3",
        5,
        &[
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.3, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
        ],
        &[
            [0.0, 0.0],
            [1.0, 2.0],
            [2.0, 3.0],
            [3.5, 2.5],
            [5.0, 0.0],
            [6.0, -4.0],
            [9.0, 1.0],
        ],
        &[1.0; 7],
    );
}

// ---- the map is not trusted ----

#[test]
fn a_map_that_is_off_shows_in_the_bound() {
    let edge = Oblique::new(10.0, 45.0, range(0.4, 5.1));
    let off = 1e-3;
    let map = |t: f64| Point2::new(t, edge.amplitude * t.cos() + off);
    let fit = |request| {
        let limits = limits(request).with_max_samples(1_000);
        fit_pcurve(&edge.ellipse, &cylinder(10.0), Some(&map), limits)
    };
    // No fit to this map is within 1e-5 of the edge.
    match fit(1e-5) {
        Err(FitError::PcurveBoundNotMet {
            bound,
            tolerance,
            samples,
        }) => {
            assert!((off..2.1 * off).contains(&bound), "{bound}");
            assert_eq!(tolerance, 1e-5);
            assert!((500..=1_000).contains(&samples), "{samples}");
        }
        other => panic!("{other:?}"),
    }
    let met = fit(1e-2).unwrap();
    let error = edge.true_error(&met);
    assert!(error > 0.9 * off);
    assert_promise("off by 1e-3", 1e-2, &met, error);
}

/// An edge is normally off its surface by a share of its tolerance, and more samples
/// do not bring that down, only the bound over it. Over half the request, twice the
/// error is over it, so an interval must stop getting samples once its bound is not.
#[test]
fn an_edge_or_a_map_that_is_off_by_a_share_of_the_request_is_met() {
    let (r, whole) = (10.0, ParameterRange::FULL_TURN);
    let edge = Oblique::new(r, 45.0, whole);
    let on_cylinder = |u: f64, v: f64| [r * u.cos(), r * u.sin(), v];
    for request in [1e-3, 1e-4] {
        for share in [0.5, 0.6, 0.8, 0.95] {
            let off = share * request;
            let limits = limits(request).with_max_samples(300);
            let map = |t: f64| Point2::new(t, edge.path(t).v + off);
            let fit = fit_pcurve(&edge.ellipse, &cylinder(r), Some(&map), limits);
            let what = format!("a map off by {off:e}");
            let fit = fit.unwrap_or_else(|error| panic!("{what}: {error}"));
            assert_promise(&what, request, &fit, edge.true_error(&fit));

            // The smaller radius is too large, so the edge is off where it meets that axis.
            let frame = *edge.ellipse.frame();
            let ellipse =
                Ellipse::new(frame, edge.ellipse.x_radius(), r + off, whole, tol()).unwrap();
            let fit = fit_pcurve(&ellipse, &cylinder(r), Some(&|t| edge.path(t)), limits);
            let what = format!("an edge off by {off:e}");
            let fit = fit.unwrap_or_else(|error| panic!("{what}: {error}"));
            let curve = |t: f64| [r * t.cos(), (r + off) * t.sin(), edge.path(t).v];
            let error = true_error(&fit, curve, on_cylinder);
            assert!(error > 0.99 * off, "{what}: {error:e}");
            assert_promise(&what, request, &fit, error);
        }
    }
}
