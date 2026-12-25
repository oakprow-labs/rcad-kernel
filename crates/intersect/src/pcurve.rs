//! The p-curve of an intersection curve on one of its surfaces, and its 3D
//! error.

use fit::{FitError, FitTolerance, PcurveLimits, fit_pcurve};
use geometry::{
    Circle, Curve, Curve2, Cylinder, Ellipse, Frame, GeometryError, Line, ParameterRange, Plane,
    Point2, Point3, Surface, Vector2, Vector3, closed_form_pcurve,
};
use numeric::Tolerance;
use std::f64::consts::{PI, TAU};
use std::sync::Arc;

#[cfg(test)]
mod tests;

/// A p-curve and an upper bound, in millimetres, on `|S(p(t)) - C(t)|`.
pub(crate) struct Pcurve {
    pub(crate) curve: Arc<dyn Curve2 + Send + Sync>,
    pub(crate) error: f64,
}

/// Why there is no p-curve.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum PcurveError {
    /// The closed form is further than the tolerance from the curve.
    OffSurface { error: f64 },
    /// The fit failed.
    Fit(FitError),
    /// Evaluating a shape failed.
    Geometry(GeometryError),
}

impl From<FitError> for PcurveError {
    fn from(error: FitError) -> Self {
        Self::Fit(error)
    }
}

impl From<GeometryError> for PcurveError {
    fn from(error: GeometryError) -> Self {
        Self::Geometry(error)
    }
}

/// How far in radians a path may start before a cylinder's domain and still be
/// taken to start in it (`<=`).
const ANGLE_SLACK: f64 = 1e-9;

/// How many steps each smooth piece of a curve is sampled in.
const STEPS: u32 = 64;

/// A closed form's bound of at most this times the size of the shapes is
/// rounding (`<=`).
const ROUNDING: f64 = 64.0 * f64::EPSILON;

/// The surfaces of the first stage of the booleans.
enum Carrier<'a> {
    Plane(&'a Plane),
    Cylinder(&'a Cylinder),
}

impl<'a> Carrier<'a> {
    fn of(surface: &'a dyn Surface) -> Result<Self, FitError> {
        let any = surface.as_any();
        let plane = any.downcast_ref::<Plane>().map(Self::Plane);
        plane
            .or_else(|| any.downcast_ref::<Cylinder>().map(Self::Cylinder))
            .ok_or(FitError::UnsupportedSurface)
    }

    fn frame(&self) -> &Frame {
        match self {
            Self::Plane(plane) => plane.frame(),
            Self::Cylinder(cylinder) => cylinder.frame(),
        }
    }

    /// The point of the surface's carrier at `p`, which may be past the ends
    /// of the domain, and its first two derivatives along a path through `p`
    /// with the derivatives `d1` and `d2`.
    fn along(&self, p: Point2, d1: Vector2, d2: Vector2) -> (Point3, Vector3, Vector3) {
        let frame = self.frame();
        let (x, y, z) = (frame.x_axis(), frame.y_axis(), frame.z_axis());
        match self {
            Self::Plane(_) => (
                frame.origin() + x * p.u + y * p.v,
                x * d1.u + y * d1.v,
                x * d2.u + y * d2.v,
            ),
            Self::Cylinder(cylinder) => {
                let (sin, cos) = p.u.sin_cos();
                let out = (x * cos + y * sin) * cylinder.radius();
                let round = (y * cos - x * sin) * cylinder.radius();
                (
                    frame.origin() + out + z * p.v,
                    round * d1.u + z * d1.v,
                    round * d2.u - out * (d1.u * d1.u) + z * d2.v,
                )
            }
        }
    }
}

/// A closed form's bound of at most this is rounding, and is reported as 0.
fn without_rounding(bound: f64, size: f64) -> f64 {
    if bound <= ROUNDING * size { 0.0 } else { bound }
}

/// The distance of the centre of a circle or an ellipse from the world origin.
fn centre_distance(curve: &dyn Curve) -> f64 {
    let any = curve.as_any();
    let frame = any
        .downcast_ref::<Circle>()
        .map(Circle::frame)
        .or_else(|| any.downcast_ref::<Ellipse>().map(Ellipse::frame));
    frame.map_or(0.0, |f| (f.origin() - Point3::new(0.0, 0.0, 0.0)).length())
}

/// An upper bound on `|S(p(t)) - C(t)|` for a closed form `p`.
///
/// For a line the difference is affine in `t`, so its ends bound it. For a
/// circle or an ellipse it is `a + b cos t + c sin t`: its second derivative
/// is at most `sqrt(|D'|^2 + |D''|^2)` at any one `t`, and over a step of
/// length `h` the difference is at most `h^2 / 8` of that over its value at
/// the ends.
fn closed_form_error(
    curve: &dyn Curve,
    surface: &Carrier<'_>,
    pcurve: &dyn Curve2,
) -> Result<f64, GeometryError> {
    let domain = curve.domain();
    let steps = if curve.as_any().is::<Line>() {
        1
    } else {
        STEPS
    };
    let mut worst: f64 = 0.0;
    let mut second = 0.0;
    let mut size: f64 = 0.0;
    for t in along(domain, steps) {
        let c = curve.derivatives(t, 2)?;
        let p = pcurve.derivatives(t, 2)?;
        let [c1, c2] = [1, 2].map(|k| c.get(k).unwrap_or(Vector3::ZERO));
        let [p1, p2] = [1, 2].map(|k| p.get(k).unwrap_or(Vector2::ZERO));
        let (s, s1, s2) = surface.along(p.point(), p1, p2);
        worst = worst.max((s - c.point()).length());
        if steps > 1 {
            second = (s1 - c1).length().hypot((s2 - c2).length());
        }
        size = size.max((c.point() - Point3::new(0.0, 0.0, 0.0)).length());
    }
    let h = domain.length() / f64::from(steps);
    size += (surface.frame().origin() - Point3::new(0.0, 0.0, 0.0)).length();
    size += centre_distance(curve);
    Ok(without_rounding(worst + h * h / 8.0 * second, size))
}

fn along(domain: ParameterRange, steps: u32) -> impl Iterator<Item = f64> {
    (0..=steps).map(move |i| {
        let t = domain.start() + domain.length() * f64::from(i) / f64::from(steps);
        t.min(domain.end())
    })
}

/// A cylinder with the frame and radius of `patch` whose `u` domain is one turn
/// about the path of `curve`, so that a path across the patch's seam is inside
/// it. The path is on the lowest turn that has none of it before the start of
/// the patch's domain.
fn stand_in(
    curve: &dyn Curve,
    patch: &Cylinder,
    tolerance: Tolerance,
) -> Result<Cylinder, GeometryError> {
    let frame = patch.frame();
    let domain = curve.domain();
    let mut ends = vec![domain.start()];
    ends.extend(curve.breaks());
    ends.push(domain.end());
    let mut angle: Option<f64> = None;
    let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
    for piece in ends.windows(2) {
        for t in along(ParameterRange::new(piece[0], piece[1])?, STEPS) {
            let offset = curve.evaluate(t)? - frame.origin();
            let found = offset.dot(frame.y_axis()).atan2(offset.dot(frame.x_axis()));
            let next = match angle {
                Some(near) => found + ((near - found) / TAU).round() * TAU,
                None => found,
            };
            angle = Some(next);
            (low, high) = (low.min(next), high.max(next));
        }
    }
    let turns = ((patch.u_domain().start() - ANGLE_SLACK - low) / TAU).ceil();
    let start = (low + high) / 2.0 + turns * TAU - PI;
    let turn = ParameterRange::new(start, start + TAU)?;
    // The patch may be shorter than the tolerance, which is the caller's and
    // not the one it was built with.
    let heights = patch.v_domain();
    let linear = tolerance.linear().min(heights.length());
    let built = Tolerance::new(linear, tolerance.angular()).unwrap_or(tolerance);
    Cylinder::new(*frame, patch.radius(), turn, heights, built)
}

/// The p-curve of `curve` on the plane or cylinder `surface`, with an error of
/// at most `tolerance.linear()` (`<=`).
///
/// It is the closed form where there is one, and otherwise a fit at the curve's
/// parameter. Either may run past the ends of a cylinder's `u` domain, and is
/// then read modulo a turn. The `v` of a fit, and the `u` and `v` on a plane,
/// are inside the domain; a closed form is not held to it.
pub(crate) fn intersection_pcurve(
    curve: &dyn Curve,
    surface: &dyn Surface,
    tolerance: Tolerance,
) -> Result<Pcurve, PcurveError> {
    let carrier = Carrier::of(surface)?;
    let asked = tolerance.linear();
    if let Some(pcurve) = closed_form_pcurve(curve, surface, tolerance) {
        let error = closed_form_error(curve, &carrier, pcurve.as_ref())?;
        return if error <= asked {
            Ok(Pcurve {
                curve: pcurve,
                error,
            })
        } else {
            Err(PcurveError::OffSurface { error })
        };
    }
    let limits = PcurveLimits::new(FitTolerance::new(asked)?);
    let fit = match carrier {
        Carrier::Plane(plane) => fit_pcurve(curve, plane, None, limits)?,
        Carrier::Cylinder(patch) => {
            let wide = stand_in(curve, patch, tolerance)?;
            fit_pcurve(curve, &wide, None, limits)?
        }
    };
    Ok(Pcurve {
        curve: Arc::new(fit.curve),
        error: fit.bound,
    })
}
