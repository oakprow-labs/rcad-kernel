//! A bound on the 3D error of a p-curve: how far `S(p(t))` is from `C(t)`.
//!
//! The error `e(t) = S(p(t)) - C(t)` is worked out at samples, and bounded
//! between them. If `f` is twice differentiable on an interval of length `h`,
//! the straight line between its ends is off by at most `h^2/8 sup|f''|`, so
//! `|f| <= max|f| at the ends + h^2/8 sup|f''|`. Used on `e`, and then on `e''`
//! to bound the supremum:
//!
//! `|e| <= max|e| + h^2/8 (max|e''| + h^2/8 sup|e''''|)`, each maximum over the
//! two ends.
//!
//! Both maxima are sampled. Only the fourth derivative is bounded from the
//! shapes: by the chain rule, from bounds on the partials of `S` and on the
//! derivatives of `C` and of `p`'s two coordinates. Where the terms of `e''`
//! cancel, as they do for a good p-curve, the samples see it, and what they
//! miss falls as `h^4`.
//!
//! An interval on which `S` may have a break has no such derivatives. There the
//! bound is of first order: `|e| <= max|e| + h/2 sup|e'|`, which needs only that
//! `S` is continuous.

use crate::FitError;
use geometry::{
    BoundingBox, Circle, Cone, Curve, Curve2, Curve2Derivatives, CurveDerivatives, Cylinder,
    Ellipse, GeometryError, Line, ParameterRange, Plane, Point2, Point3, Side, Sphere, Surface,
    SurfaceDerivatives, Torus, Vector3,
};
use nurbs::{NurbsCurve, NurbsCurve2, NurbsSurface};

/// What rounding is allowed to change, for each unit of the terms that were
/// added up.
pub(crate) const ROUNDING: f64 = 32.0 * f64::EPSILON;

/// How many steps of de Boor's algorithm [`ROUNDING`] is enough for: it allows each
/// `2 f64::EPSILON`. A step that blends equal points moves them by at most `3/2
/// f64::EPSILON` of their size. It also gets the place of `t` in the interval
/// between its two knots wrong, by at most `5/4 f64::EPSILON` of the interval.
const STEPS: f64 = 16.0;

/// How far past an end of the surface's domain, for each unit of its size, a value
/// may be by rounding only. A p-curve takes up to [`MAX_DEGREE`](nurbs::MAX_DEGREE)
/// steps, 25, and a step that blends equal values moves them by at most `3/2
/// f64::EPSILON` of their size.
pub(crate) const EDGE_SLACK: f64 = 64.0 * f64::EPSILON;

/// Bounds on the derivatives of a curve of order 1 to 4. Entry 0 is instead at
/// least the size of the terms that a point of it is added up from, which can be
/// far larger than the point.
pub(crate) type CurveBounds = [f64; 5];

/// The same for the partials of a surface, taken `i` times in `u` and `j` times
/// in `v`. Entry `[0][0]` leaves out the terms `u S_u` and `v S_v` of an analytic
/// surface.
pub(crate) type SurfaceBounds = [[f64; 5]; 5];

/// `value`, or the end of `domain` that it is past if that is by at most `slack` for each
/// unit of the end that is farther from 0 (`<=`). Rounding goes with the numbers that a
/// value was worked out from, so there is some at an end that is 0 too.
pub(crate) fn onto_edge(domain: ParameterRange, value: f64, slack: f64) -> f64 {
    let nearest = value.clamp(domain.start(), domain.end());
    let size = domain.start().abs().max(domain.end().abs());
    if (value - nearest).abs() <= slack * size {
        nearest
    } else {
        value
    }
}

fn from_origin(point: Point3) -> f64 {
    (point - Point3::new(0.0, 0.0, 0.0)).length()
}

/// What a point of a spline counts as in the allowance, if its farthest control
/// point is `size` from the origin and they are all in `hull`.
///
/// Each step rounds the point, which counts as `size`, or in proportion more if
/// there are over [`STEPS`] steps. Each also rounds the place of `t` between two
/// knots, and so the shares of the two points that it blends. That moves the
/// result by up to their distance times the ratio of the largest weight to the
/// smallest, however far from the origin they are.
fn added_up(size: f64, steps: usize, weights: &[f64], hull: BoundingBox) -> f64 {
    let least = weights.iter().fold(f64::INFINITY, |m, &w| m.min(w));
    let most = weights.iter().fold(0.0_f64, |m, &w| m.max(w));
    let shares = most / least * (hull.max() - hull.min()).length();
    let steps = steps as f64 / STEPS;
    // Where all the points are one, the ratio can be infinite. `f64::max` then
    // makes 0 of the NaN.
    size * steps.max(1.0) + steps * shares.max(0.0)
}

fn spline_bounds(spline: &NurbsCurve) -> Result<CurveBounds, FitError> {
    let mut bounds = spline.derivative_bounds()?;
    let (steps, hull) = (spline.degree(), spline.bounding_box()?);
    bounds[0] = added_up(bounds[0], steps, spline.weights(), hull);
    Ok(bounds)
}

pub(crate) fn curve_bounds(curve: &dyn Curve) -> Result<CurveBounds, FitError> {
    let any = curve.as_any();
    if let Some(line) = any.downcast_ref::<Line>() {
        let domain = line.domain();
        let reach = domain.start().abs().max(domain.end().abs());
        Ok([from_origin(line.origin()) + reach, 1.0, 0.0, 0.0, 0.0])
    } else if let Some(circle) = any.downcast_ref::<Circle>() {
        Ok(turning(circle.frame().origin(), circle.radius()))
    } else if let Some(ellipse) = any.downcast_ref::<Ellipse>() {
        let radius = ellipse.x_radius().max(ellipse.y_radius());
        Ok(turning(ellipse.frame().origin(), radius))
    } else if let Some(spline) = any.downcast_ref::<NurbsCurve>() {
        spline_bounds(spline)
    } else {
        Err(FitError::UnsupportedCurve)
    }
}

/// The bounds of a circle, or of an ellipse whose larger radius is `radius`.
fn turning(centre: Point3, radius: f64) -> CurveBounds {
    [from_origin(centre) + radius, radius, radius, radius, radius]
}

pub(crate) fn surface_bounds(surface: &dyn Surface) -> Result<SurfaceBounds, FitError> {
    let any = surface.as_any();
    let mut bounds = [[0.0; 5]; 5];
    if let Some(plane) = any.downcast_ref::<Plane>() {
        bounds[0][0] = from_origin(plane.frame().origin());
        bounds[1][0] = 1.0;
        bounds[0][1] = 1.0;
    } else if let Some(cylinder) = any.downcast_ref::<Cylinder>() {
        for (row, bound) in bounds
            .iter_mut()
            .zip(turning(cylinder.frame().origin(), cylinder.radius()))
        {
            row[0] = bound;
        }
        bounds[0][1] = 1.0;
    } else if let Some(cone) = any.downcast_ref::<Cone>() {
        // The cone widens with `v`, so it is widest at the end of its domain.
        let slope = cone.half_angle().tan();
        let widest = cone.radius() + surface.v_domain().end() * slope;
        for (i, row) in bounds.iter_mut().enumerate().skip(1) {
            row[0] = widest;
            // Once in `v` the radius is its slope.
            if i < 4 {
                row[1] = slope;
            }
        }
        bounds[0][0] = from_origin(cone.frame().origin()) + cone.radius();
        bounds[0][1] = 1.0_f64.hypot(slope);
    } else if let Some(sphere) = any.downcast_ref::<Sphere>() {
        bounds = [[sphere.radius(); 5]; 5];
        bounds[0][0] += from_origin(sphere.frame().origin());
    } else if let Some(torus) = any.downcast_ref::<Torus>() {
        let (major, minor) = (torus.major_radius(), torus.minor_radius());
        bounds = [[minor; 5]; 5];
        for row in bounds.iter_mut().skip(1) {
            row[0] = major + minor;
        }
        bounds[0][0] = from_origin(torus.frame().origin()) + major + minor;
    } else if let Some(spline) = any.downcast_ref::<NurbsSurface>() {
        bounds = spline.derivative_bounds()?;
        let (steps, hull) = (
            spline.u_degree() + spline.v_degree(),
            spline.bounding_box()?,
        );
        bounds[0][0] = added_up(bounds[0][0], steps, spline.weights(), hull);
    } else {
        return Err(FitError::UnsupportedSurface);
    }
    Ok(bounds)
}

/// Bounds on the derivatives of the p-curve's `u` and of its `v`, orders 0 to 4.
///
/// They are kept apart because a surface often bends in one parameter only. On
/// a cylinder one bound for both would multiply `S_uuuu` by the fourth power of
/// the speed of `v`, though only that of `u` belongs there.
fn coordinate_bounds(pcurve: &NurbsCurve2) -> Result<[[f64; 5]; 2], FitError> {
    let along = |coordinate: fn(&Point2) -> f64| {
        let on_axis = |p| Point3::new(coordinate(p), 0.0, 0.0);
        let points = pcurve.control_points().iter().map(on_axis).collect();
        let weights = pcurve.weights().to_vec();
        spline_bounds(&NurbsCurve::new(pcurve.knots().clone(), points, weights)?)
    };
    Ok([along(|p| p.u)?, along(|p| p.v)?])
}

/// A bound on the fourth derivative of `S(u(t), v(t))`: the chain rule with
/// every term taken at its bound and added.
fn fourth_derivative(s: &SurfaceBounds, u: &[f64; 5], v: &[f64; 5]) -> f64 {
    let [_, u1, u2, u3, u4] = *u;
    let [_, v1, v2, v3, v4] = *v;
    let fourth = s[4][0] * u1.powi(4)
        + 4.0 * s[3][1] * u1.powi(3) * v1
        + 6.0 * s[2][2] * (u1 * v1).powi(2)
        + 4.0 * s[1][3] * u1 * v1.powi(3)
        + s[0][4] * v1.powi(4);
    let third = s[3][0] * u1 * u1 * u2
        + s[2][1] * (2.0 * u1 * v1 * u2 + u1 * u1 * v2)
        + s[1][2] * (v1 * v1 * u2 + 2.0 * u1 * v1 * v2)
        + s[0][3] * v1 * v1 * v2;
    let second = 3.0 * (s[2][0] * u2 * u2 + 2.0 * s[1][1] * u2 * v2 + s[0][2] * v2 * v2)
        + 4.0 * (s[2][0] * u1 * u3 + s[1][1] * (u1 * v3 + u3 * v1) + s[0][2] * v1 * v3);
    fourth + 6.0 * third + second + s[1][0] * u4 + s[0][1] * v4
}

/// The error at one sample, and its second derivative on the side of an
/// interval that starts or ends there.
#[derive(Clone, Copy)]
struct Sample {
    uv: Point2,
    error: f64,
    /// How far in space `uv` may be from the p-curve's own point, if that was taken
    /// on the edge of the surface's domain. It is 0 otherwise.
    moved: f64,
    second: f64,
}

/// The part of the domain between two samples that are next to each other.
#[derive(Clone, Copy)]
pub(crate) struct Interval {
    pub(crate) from: f64,
    to: f64,
    start: Sample,
    end: Sample,
    /// The bound over it.
    pub(crate) bound: f64,
}

impl Interval {
    /// The larger of the two errors found at its ends.
    pub(crate) fn error(&self) -> f64 {
        self.start.error.max(self.end.error)
    }

    /// The larger of the distances that its ends were moved to the edge.
    pub(crate) fn moved(&self) -> f64 {
        self.start.moved.max(self.end.moved)
    }
}

/// What the bound needs of the three shapes over the whole domain.
pub(crate) struct ErrorBound<'a> {
    curve: &'a dyn Curve,
    surface: &'a dyn Surface,
    pcurve: &'a NurbsCurve2,
    /// Bounds on `|e'|` and `|e''''|`, the second for where `S` has no break.
    first: f64,
    fourth: f64,
    u_speed: f64,
    v_speed: f64,
    /// Bounds on `|S_u|` and `|S_v|`.
    rates: [f64; 2],
    /// How far past the surface's domain a sample is taken on its edge, as for
    /// [`onto_edge`].
    slack: f64,
    /// How far rounding can move a sampled error.
    pub(crate) allowance: f64,
    /// Where a derivative of `C` or of `p` may jump.
    breaks: Vec<f64>,
    u_breaks: Vec<f64>,
    v_breaks: Vec<f64>,
}

impl<'a> ErrorBound<'a> {
    pub(crate) fn new(
        curve: &'a dyn Curve,
        surface: &'a dyn Surface,
        pcurve: &'a NurbsCurve2,
        c: &CurveBounds,
        s: &SurfaceBounds,
    ) -> Result<Self, FitError> {
        let [u, v] = coordinate_bounds(pcurve)?;
        // `u` and `v` are rounded, by an amount that goes with the largest that
        // `p` is an average of, and the surface multiplies that by its speed.
        // `t` is given exactly.
        let size = s[0][0] + u[0] * s[1][0] + v[0] * s[0][1] + c[0];
        let mut breaks = curve.breaks();
        breaks.extend(pcurve.breaks());
        breaks.sort_by(f64::total_cmp);
        breaks.dedup();
        Ok(Self {
            curve,
            surface,
            pcurve,
            first: s[1][0] * u[1] + s[0][1] * v[1] + c[1],
            fourth: fourth_derivative(s, &u, &v) + c[4],
            u_speed: u[1],
            v_speed: v[1],
            rates: [s[1][0], s[0][1]],
            slack: 0.0,
            allowance: ROUNDING * size,
            breaks,
            u_breaks: surface.u_breaks(),
            v_breaks: surface.v_breaks(),
        })
    }

    /// Takes a sample that is outside the surface's domain by rounding only on the
    /// edge of it, and adds how far that may move the point to the bound. Without
    /// this any sample outside is an error.
    pub(crate) fn with_edge_slack(mut self) -> Self {
        self.slack = EDGE_SLACK;
        self
    }

    /// `parameters`, the ends of the domain and the breaks, ascending and
    /// without repeats, so that `C` and `p` are smooth between neighbours.
    pub(crate) fn samples(&self, parameters: &[f64]) -> Vec<f64> {
        let domain = self.curve.domain();
        let mut samples = vec![domain.start(), domain.end()];
        samples.extend(parameters);
        samples.extend(&self.breaks);
        samples.sort_by(f64::total_cmp);
        samples.dedup();
        samples
    }

    /// Calls `visit` with each interval between neighbours of `samples`, in order.
    pub(crate) fn each_interval(
        &self,
        samples: &[f64],
        mut visit: impl FnMut(Interval),
    ) -> Result<(), FitError> {
        let mut last: Option<Sample> = None;
        for pair in samples.windows(2) {
            let (from, to) = (pair[0], pair[1]);
            let start = match last {
                Some(sample) if !any_within(&self.breaks, from, from) => sample,
                _ => self.sample(from, Side::After)?,
            };
            let end = self.sample(to, Side::Before)?;
            visit(self.interval(from, to, start, end)?);
            last = Some(end);
        }
        Ok(())
    }

    /// The two halves of `whole`, or `None` if no `f64` is strictly between its
    /// ends.
    pub(crate) fn halves(&self, whole: &Interval) -> Result<Option<[Interval; 2]>, FitError> {
        let Some(middle) = between(whole.from, whole.to) else {
            return Ok(None);
        };
        // The middle is not a break: those are all samples already.
        let sample = self.sample(middle, Side::Before)?;
        Ok(Some([
            self.interval(whole.from, middle, whole.start, sample)?,
            self.interval(middle, whole.to, sample, whole.end)?,
        ]))
    }

    fn sample(&self, t: f64, side: Side) -> Result<Sample, FitError> {
        let c = self.curve.derivatives_from(t, 2, side)?;
        let p = self.pcurve.derivatives_from(t, 2, side)?;
        let found = p.point();
        let uv = Point2::new(
            onto_edge(self.surface.u_domain(), found.u, self.slack),
            onto_edge(self.surface.v_domain(), found.v, self.slack),
        );
        let moved = (found.u - uv.u).abs() * self.rates[0] + (found.v - uv.v).abs() * self.rates[1];
        let s = self.surface.derivatives(uv.u, uv.v, 2)?;
        let missing = GeometryError::UnsupportedDerivativeOrder {
            requested: 2,
            max: 1,
        };
        let second = second_derivative(&s, &c, &p).ok_or(missing)?;
        // `f64::max` would drop a NaN.
        if second.is_nan() {
            return Err(FitError::Overflow);
        }
        Ok(Sample {
            uv,
            error: (s.point() - c.point()).length(),
            moved,
            second,
        })
    }

    /// The interval between two samples, with the bound over it.
    fn interval(&self, from: f64, to: f64, a: Sample, b: Sample) -> Result<Interval, FitError> {
        let h = to - from;
        // Within the interval `p` is at most `h / 2` from a sample, in `t`.
        let meets = |breaks: &[f64], a: f64, b: f64, speed: f64| {
            let pad = speed * h / 2.0;
            any_within(breaks, a.min(b) - pad, a.max(b) + pad)
        };
        let between = if meets(&self.u_breaks, a.uv.u, b.uv.u, self.u_speed)
            || meets(&self.v_breaks, a.uv.v, b.uv.v, self.v_speed)
        {
            h / 2.0 * self.first
        } else {
            let factor = h * h / 8.0;
            factor * (a.second.max(b.second) + factor * self.fourth)
        };
        let bound = (a.error + a.moved).max(b.error + b.moved) + between + self.allowance;
        if !bound.is_finite() {
            return Err(FitError::Overflow);
        }
        Ok(Interval {
            from,
            to,
            start: a,
            end: b,
            bound,
        })
    }
}

/// The middle of `[a, b]`, if it is an `f64` strictly between them.
pub(crate) fn between(a: f64, b: f64) -> Option<f64> {
    let middle = a + (b - a) / 2.0;
    (a < middle && middle < b).then_some(middle)
}

/// Whether one of `breaks`, which ascend, is in the closed `[lo, hi]`.
fn any_within(breaks: &[f64], lo: f64, hi: f64) -> bool {
    let next = breaks.partition_point(|&k| k < lo);
    breaks.get(next).is_some_and(|&k| k <= hi)
}

/// `|e''|` with its allowance for rounding, or `None` if a shape gave fewer
/// than two derivatives:
/// `e'' = S_uu u'^2 + 2 S_uv u' v' + S_vv v'^2 + S_u u'' + S_v v'' - C''`.
fn second_derivative(
    s: &SurfaceDerivatives,
    c: &CurveDerivatives,
    p: &Curve2Derivatives,
) -> Option<f64> {
    let (first, second) = (p.get(1)?, p.get(2)?);
    let terms = [
        s.get(2, 0)? * (first.u * first.u),
        s.get(1, 1)? * (2.0 * first.u * first.v),
        s.get(0, 2)? * (first.v * first.v),
        s.get(1, 0)? * second.u,
        s.get(0, 1)? * second.v,
        c.get(2)? * -1.0,
    ];
    let sum = terms.iter().fold(Vector3::ZERO, |sum, &term| sum + term);
    let size: f64 = terms.iter().map(|term| term.length()).sum();
    Some(sum.length() + ROUNDING * size)
}

/// A bound on the 3D error of a p-curve: `|S(p(t)) - C(t)|` is at most this at
/// every `t` of the curve's domain, with `S` the surface, `C` the curve and `p`
/// the p-curve, both at the same `t`.
///
/// It is not the largest error at samples, which says nothing about the points
/// between them. The error and its second derivative are worked out at each
/// sample, and between two samples `h` apart the bound adds
/// `h^2/8 (|e''| + h^2/8 M)`, with `|e''|` the larger of the two second
/// derivatives and `M` a bound on the fourth derivative over the whole domain.
/// So it comes down to the largest error as the samples get closer. For an
/// exact p-curve that is 16 times for each halving of `h`.
///
/// Beside a break of the surface there is no fourth derivative, and the bound
/// adds `h / 2` times a bound on `|e'|`. A p-curve that crosses a break, or runs
/// along one, needs many more samples there. An interval counts as beside a
/// break if the `(u, v)` it can reach holds one, its limits included (`<=`).
///
/// The samples are `parameters`, the two ends of the domain, and the
/// [breaks](Curve::breaks) of the curve and of the p-curve. `parameters` must
/// ascend and be in the domain, and may repeat a value or be empty.
///
/// An allowance for rounding is included, `32 * f64::EPSILON` times the terms
/// that the points are added up from. For a spline curve of a degree above 16, or
/// a spline surface whose two degrees add up to more than that, it is `2 *
/// f64::EPSILON` for each degree instead. The terms can be far larger than the
/// points: on a plane whose frame is 1e6 mm away, the bound is not under about
/// 1e-8 mm.
///
/// Beside a knot a spline rounds by more, the more uneven its weights are. So each
/// spline adds `2 * f64::EPSILON` for each degree, times the diagonal of the box of
/// its control points, times the ratio of its largest weight to its smallest. That
/// is small unless the weights are far apart: for a bicubic patch of 100 mm by
/// 100 mm it is about 4e-13 mm with equal weights, and 4e-10 mm at 1000 to 1.
///
/// The factors are chosen with room to spare, not proved. The bound is for the
/// exact error. An evaluation in `f64` finds that error with rounding of its own,
/// which the bound also covered wherever it was tried.
///
/// The bound holds where `p(t)` stays inside the surface's domain. That is checked
/// at the samples, exactly, and not between them.
///
/// The bound meets a requested tolerance if it is `<=` that, as a fit does. The
/// geometric check of an edge against its faces is strict (`<`), so a caller that
/// stores the bound as the edge's tolerance stores the next `f64` above it,
/// `bound.next_up()`.
///
/// Fails, in this order, with:
///
/// 1. for the curve, [`FitError::UnsupportedCurve`] unless it is a `Line`, a
///    `Circle`, an `Ellipse` or a `NurbsCurve`, or [`FitError::Nurbs`] if it is a
///    spline whose derivatives have no bound that fits an `f64`. Then the same for
///    the surface, with [`FitError::UnsupportedSurface`] unless it is a `Plane`, a
///    `Cylinder`, a `Cone`, a `Sphere`, a `Torus` or a `NurbsSurface`;
/// 2. [`FitError::PcurveDomainMismatch`] if the two curves' domains are not
///    exactly equal;
/// 3. at the first faulty parameter, [`FitError::NonFiniteParameter`],
///    [`FitError::ParameterOutOfDomain`] or [`FitError::ParametersNotSorted`];
/// 4. [`FitError::Nurbs`] as above, for the p-curve;
/// 5. at the first fault along the domain, [`FitError::Geometry`] if a shape
///    cannot be evaluated at a sample, the curve before the surface, or
///    [`FitError::Overflow`] if the bound between two samples, or a step towards
///    it, is too large for an `f64`. Both samples are evaluated before the bound
///    between them.
///
/// ```
/// use rcad_fit::pcurve_error_bound;
/// use geometry::{Frame, Line, ParameterRange, Plane, Point2, Point3, Vector3};
/// use numeric::Tolerance;
/// use nurbs::{KnotVector, NurbsCurve2};
///
/// let tolerance = Tolerance::default();
/// let origin = Point3::new(0.0, 0.0, 0.0);
/// let x = Vector3::new(1.0, 0.0, 0.0);
/// let frame = Frame::new(origin, Vector3::new(0.0, 0.0, 1.0), x, tolerance)?;
/// let range = ParameterRange::new(0.0, 2.0)?;
/// let plane = Plane::new(frame, range, range, tolerance)?;
/// let line = Line::new(origin, x, range, tolerance)?;
///
/// // A p-curve that runs along the line, and bends away from it by 0.01.
/// let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 2.0, 2.0, 2.0])?;
/// let points = [(0.0, 0.0), (1.0, 0.02), (2.0, 0.0)].map(|(u, v)| Point2::new(u, v));
/// let bent = NurbsCurve2::new(knots, points.to_vec(), vec![1.0; 3])?;
///
/// let bound = pcurve_error_bound(&line, &plane, &bent, &[0.5, 1.0, 1.5])?;
/// assert!(0.01 < bound && bound < 0.0126);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn pcurve_error_bound(
    curve: &dyn Curve,
    surface: &dyn Surface,
    pcurve: &NurbsCurve2,
    parameters: &[f64],
) -> Result<f64, FitError> {
    let (c, s) = (curve_bounds(curve)?, surface_bounds(surface)?);
    if pcurve.domain() != curve.domain() {
        return Err(FitError::PcurveDomainMismatch {
            curve: curve.domain(),
            pcurve: pcurve.domain(),
        });
    }
    check_parameters(curve.domain(), parameters)?;
    let bound = ErrorBound::new(curve, surface, pcurve, &c, &s)?;
    let mut largest = 0.0_f64;
    bound.each_interval(&bound.samples(parameters), |interval| {
        largest = largest.max(interval.bound);
    })?;
    Ok(largest)
}

fn check_parameters(domain: ParameterRange, parameters: &[f64]) -> Result<(), FitError> {
    for (index, &parameter) in parameters.iter().enumerate() {
        if !parameter.is_finite() {
            return Err(FitError::NonFiniteParameter { index });
        }
        if domain.check(parameter).is_err() {
            return Err(FitError::ParameterOutOfDomain { index, parameter });
        }
        if index > 0 && parameter < parameters[index - 1] {
            return Err(FitError::ParametersNotSorted { index });
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use geometry::Frame;
    use numeric::Tolerance;
    use nurbs::KnotVector;

    /// Each bound against the largest partial found on a grid: never under it,
    /// and for the cone, sphere and torus not over twice it where there is one.
    #[test]
    fn the_partials_of_a_cone_a_sphere_and_a_torus_are_within_their_bounds() {
        let tolerance = Tolerance::default();
        let up = Vector3::new(0.0, 0.0, 1.0);
        let x = Vector3::new(1.0, 0.0, 0.0);
        let frame = Frame::new(Point3::new(1.0, 2.0, 3.0), up, x, tolerance).unwrap();
        let turn = ParameterRange::FULL_TURN;
        let height = ParameterRange::new(-1.0, 6.0).unwrap();
        let latitude = ParameterRange::new(-1.5, 1.5).unwrap();
        let cone = Cone::new(frame, 2.0, 0.6, turn, height, tolerance).unwrap();
        let sphere = Sphere::new(frame, 3.0, turn, latitude, tolerance).unwrap();
        let torus = Torus::new(frame, 5.0, 2.0, turn, turn, tolerance).unwrap();
        let surfaces: [&dyn Surface; 3] = [&cone, &sphere, &torus];
        for (which, surface) in surfaces.into_iter().enumerate() {
            let bounds = surface_bounds(surface).unwrap();
            let mut found = [[0.0_f64; 5]; 5];
            let (u, v) = (surface.u_domain(), surface.v_domain());
            for i in 0..=48 {
                for j in 0..=48 {
                    let at = |d: ParameterRange, k| d.start() + d.length() * f64::from(k) / 48.0;
                    let on = surface.derivatives(at(u, i), at(v, j), 4).unwrap();
                    for (i, row) in found.iter_mut().enumerate() {
                        for (j, most) in row.iter_mut().enumerate() {
                            if (1..=4).contains(&(i + j)) {
                                *most = most.max(on.get(i, j).unwrap().length());
                            }
                        }
                    }
                }
            }
            for i in 0..5 {
                for j in 0..5 {
                    if !(1..=4).contains(&(i + j)) {
                        continue;
                    }
                    let (bound, most) = (bounds[i][j], found[i][j]);
                    let what = format!("surface {which}, [{i}][{j}]: {bound} and {most}");
                    assert!(most <= bound * (1.0 + 4.0 * f64::EPSILON), "{what}");
                    // A cone is straight in `v`, so those partials are zero.
                    let none = most < 1e-9;
                    assert!(
                        if none {
                            bound == 0.0
                        } else {
                            bound <= 2.0 * most
                        },
                        "{what}"
                    );
                }
            }
        }
    }

    /// The middle of two neighbours rounds to the even one, which is the first of
    /// `1` and `1 + eps` and the second of the next two.
    #[test]
    fn only_an_f64_strictly_between_two_is_their_middle() {
        let first = 1.0_f64;
        let second = first.next_up();
        let third = second.next_up();
        assert_eq!(between(first, second), None);
        assert_eq!(between(second, third), None);
        assert_eq!(between(first, third), Some(second));
    }

    /// `S(u, v) = (2 u, 3 v, 0)`, so that a step in `u` counts double in space and one in
    /// `v` three times.
    fn stretched(u: (f64, f64), v: (f64, f64)) -> NurbsSurface {
        let knots = |(a, b)| KnotVector::new(1, vec![a, a, b, b]).unwrap();
        let corner = |u: f64, v: f64| Point3::new(2.0 * u, 3.0 * v, 0.0);
        let net = [(u.0, v.0), (u.0, v.1), (u.1, v.0), (u.1, v.1)].map(|(u, v)| corner(u, v));
        NurbsSurface::new(knots(u), knots(v), net.to_vec(), vec![1.0; 4]).unwrap()
    }

    /// The bound of a straight p-curve on [`stretched`] over eight equal steps, with the
    /// samples outside by rounding only taken on the edge. In one coordinate, `u` if
    /// `across_u` and else `v`, its ends are at `mapped` and those of its curve at `edge`. In
    /// the other both go from 0 to 8. Nothing rounds where a coordinate has a few digits to
    /// spare.
    fn bound_past(
        across_u: bool,
        domain: (f64, f64),
        edge: [f64; 2],
        mapped: [f64; 2],
    ) -> Result<f64, FitError> {
        let ends = |across: [f64; 2]| match across_u {
            true => [Point2::new(across[0], 0.0), Point2::new(across[1], 8.0)],
            false => [Point2::new(0.0, across[0]), Point2::new(8.0, across[1])],
        };
        let whole = (0.0, 8.0);
        let surface = match across_u {
            true => stretched(domain, whole),
            false => stretched(whole, domain),
        };
        let knots = KnotVector::new(1, vec![0.0, 0.0, 8.0, 8.0]).unwrap();
        let points = ends(edge).map(|p| Point3::new(2.0 * p.u, 3.0 * p.v, 0.0));
        let curve = NurbsCurve::new(knots.clone(), points.to_vec(), vec![1.0; 2]).unwrap();
        let pcurve = NurbsCurve2::new(knots, ends(mapped).to_vec(), vec![1.0; 2]).unwrap();
        let (c, s) = (curve_bounds(&curve)?, surface_bounds(&surface)?);
        let bound = ErrorBound::new(&curve, &surface, &pcurve, &c, &s)?.with_edge_slack();
        let samples: Vec<f64> = (0..=8).map(f64::from).collect();
        let mut largest = 0.0_f64;
        bound.each_interval(&samples, |part| largest = largest.max(part.bound))?;
        Ok(largest)
    }

    /// The end of the domain that is farther from 0 is 4, or -4, in each of these, so
    /// `64 eps` of it is `2^-44`, which is also exact beside 4. A sample that far out is
    /// taken on the edge, and one ulp further out it is an error (`<=`).
    #[test]
    fn a_sample_past_the_edge_is_taken_on_it_up_to_64_ulps() {
        let most = 2.0_f64.powi(-44);
        for (domain, edge) in [
            ((-1.0, 4.0), 4.0),
            ((0.0, 4.0), 0.0),
            ((-4.0, 1.0), -4.0),
            ((-4.0, 0.0), 0.0),
            ((-2.0, 4.0), -2.0),
        ] {
            let (past, under, over): (f64, f64, f64) = if edge == domain.1 {
                let past: f64 = edge + most;
                (past, past.next_down(), past.next_up())
            } else {
                let past: f64 = edge - most;
                (past, past.next_up(), past.next_down())
            };
            for (across_u, rate) in [(true, 2.0), (false, 3.0)] {
                let bound = |mapped| bound_past(across_u, domain, [edge; 2], [mapped; 2]);
                for mapped in [under, past] {
                    // The bound counts the way from the edge, at the surface's speed.
                    let raised = bound(mapped).unwrap() - bound(edge).unwrap();
                    let expected = rate * (mapped - edge).abs();
                    assert!(
                        (raised / expected - 1.0).abs() < 1e-3,
                        "{edge} of {domain:?}: raised by {raised:e}, not {expected:e}"
                    );
                }
                let error = GeometryError::ParameterOutOfDomain {
                    parameter: over,
                    domain: ParameterRange::new(domain.0, domain.1).unwrap(),
                };
                assert_eq!(bound(over), Err(FitError::Geometry(error)));
            }
        }
    }

    /// The curve ends at the edge at 4 and comes from 3, or the other way round, and the
    /// p-curve is `2^-44` past the edge at that end only. It is 7/8 as far off its curve at
    /// the next sample, and no less is missed at the end itself.
    #[test]
    fn a_sample_past_the_edge_at_one_end_raises_the_bound_there() {
        let past = 4.0 + 2.0_f64.powi(-44);
        for (edge, mapped) in [([3.0, 4.0], [3.0, past]), ([4.0, 3.0], [past, 3.0])] {
            for (across_u, rate) in [(true, 2.0), (false, 3.0)] {
                let bound = |mapped| bound_past(across_u, (0.0, 4.0), edge, mapped).unwrap();
                let raised = (bound(mapped) - bound(edge)) / (rate * (past - 4.0));
                assert!((raised - 1.0).abs() < 1e-2, "{edge:?}: {raised}");
            }
        }
    }
}
