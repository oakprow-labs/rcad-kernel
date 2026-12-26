//! What intersecting an edge's curve with a surface returns.

pub(crate) mod bernstein;
mod carrier;
pub(crate) mod cylinder;
pub(crate) mod plane;
mod spline;
pub(crate) mod trig;

use crate::{Contact, IntersectError};
use geometry::{
    Circle, Curve, Cylinder, Ellipse, Frame, GeometryError, Line, ParameterRange, Plane, Point2,
    Point3, Surface, SurfaceNearest,
};
use numeric::Tolerance;
use nurbs::NurbsCurve;
use std::f64::consts::TAU;

/// One point where a curve meets a surface.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct CurveSurfacePoint {
    /// The point on the curve, at `parameter`.
    pub point: Point3,
    /// The curve's parameter, in its domain and never wrapped.
    pub parameter: f64,
    /// The point in the surface's parameters.
    pub uv: Point2,
    /// Whether the curve crosses the surface here or only touches it.
    pub contact: Contact,
}

impl CurveSurfacePoint {
    /// A point of the given contact. Nothing is checked.
    pub fn new(point: Point3, parameter: f64, uv: Point2, contact: Contact) -> Self {
        Self {
            point,
            parameter,
            uv,
            contact,
        }
    }
}

/// What intersecting a curve with a surface returns.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CurveSurfaceIntersection {
    /// The curve does not meet the surface's patch.
    Empty,
    /// The curve meets the patch at these points, sorted by the curve's
    /// parameter: at least one.
    Points(Vec<CurveSurfacePoint>),
    /// The whole curve is within tolerance of the surface's carrier.
    #[non_exhaustive]
    LiesIn {
        /// The largest distance, in millimetres, from the curve to the
        /// carrier.
        deviation: f64,
    },
}

impl CurveSurfaceIntersection {
    /// `Empty` if `points` is empty, and `Points` otherwise. The points are
    /// to be sorted by parameter. Nothing is checked.
    pub fn from_points(points: Vec<CurveSurfacePoint>) -> Self {
        if points.is_empty() {
            Self::Empty
        } else {
            Self::Points(points)
        }
    }

    /// The curve lies in the surface to within `deviation`.
    pub fn lies_in(deviation: f64) -> Self {
        Self::LiesIn { deviation }
    }

    /// The points; none unless the result is `Points`.
    pub fn points(&self) -> &[CurveSurfacePoint] {
        match self {
            Self::Points(points) => points,
            _ => &[],
        }
    }

    /// Whether the curve does not meet the surface.
    pub fn is_empty(&self) -> bool {
        matches!(self, Self::Empty)
    }
}

/// Where `curve` meets `surface`, as a tolerant intersection.
///
/// Solved in closed form for a [`Line`] with a [`Plane`] or a [`Cylinder`],
/// and for a [`Circle`] or an [`Ellipse`] with a [`Plane`]. A circle or an
/// ellipse with a cylinder is solved numerically, to the rounding of the
/// curve's distance from the axis: its stationary points are found first and
/// each root is bisected between two of them. A [`NurbsCurve`] with a [`Plane`]
/// or a [`Cylinder`] is solved numerically too, by halving its Bezier pieces
/// until each meets the surface, and each side of the tolerance band around it,
/// at most once. A curve of another kind gives
/// [`IntersectError::UnsupportedCurve`], and a surface of another kind
/// [`IntersectError::UnsupportedSurface`].
///
/// The surface is the patch its domains cover. A point is reported if it is
/// less than the linear tolerance from the patch, and its `uv` is the nearest
/// point of the patch. "Lies in" is a statement about the carrier, the whole
/// plane or cylinder, and is made first: if every point of the curve is less
/// than the tolerance from the carrier the result is
/// [`LiesIn`](CurveSurfaceIntersection::LiesIn), with the largest distance.
/// A curve wholly off the patch but in its carrier lies in it all the same,
/// while one that crosses the carrier off the patch is
/// [`Empty`](CurveSurfaceIntersection::Empty).
///
/// Every comparison with the tolerance is strict, like every coincidence, and
/// the ends of the curve's domain are inclusive. Parameters lie in the
/// domain. Otherwise the points are
/// - the roots in the domain, [`Transversal`](Contact::Transversal);
/// - one [`Tangent`](Contact::Tangent) point where the curve's nearest
///   approach to the carrier is less than the tolerance, at the parameter of
///   that approach, whether the curve just reaches the carrier, just misses
///   it, or crosses it twice within the tolerance. Two roots further apart
///   than that are two crossings. A stretch that stays less than the tolerance
///   from the carrier is judged as one: if the curve leaves it on the other
///   side from where it came, it is one `Transversal` point at a root, however
///   often the curve turns back on the way, and otherwise one `Tangent` point,
///   where the curve is furthest towards the carrier or past it;
/// - each end of the curve that is less than the tolerance from the patch, at
///   that end's parameter, though the root itself may be past the end. The two
///   ends of a closed curve are one point, at the start's parameter, or at the
///   end's if only the end is less than the tolerance from the patch: by a
///   rounding error, or because the arc falls short of a turn by less than the
///   tolerance and so counts as closed.
///
/// An end that is one of these points stands for the stretch it is on: the
/// curve from that end for as long as it stays less than the tolerance from
/// the carrier. The end replaces the point of that stretch, whether or not
/// that point is on the patch, and takes its contact; it is `Tangent` if there
/// is none. An end that is not less than the tolerance from the patch is no
/// point and replaces nothing, however near the carrier it is: its stretch has
/// its own point, like any other.
///
/// Where an end cuts a stretch short, the point is found on the part in the
/// domain. It is the `Tangent` one if the whole stretch is a touch whose
/// nearest approach is on that part. Otherwise it is `Transversal` if the
/// curve crosses the carrier an odd number of times on the part, and `Tangent`
/// if not, where the curve turns back furthest towards the carrier or past it;
/// if it does not turn back, the part has no point but the end. The seam of a
/// closed curve cuts nothing short.
///
/// Nothing is known of an open spline past its ends, so there the way it heads
/// decides. Its end is `Transversal` if the curve is on the carrier there, or
/// past it, seen from the side on which the stretch leaves the tolerance, and
/// is on its way through to that side. Otherwise it is `Tangent`, and so is the
/// stretch's own point: where the curve is furthest towards the carrier or
/// past it, or none if that is the end itself. A curve that is level at its end
/// is on its way through only if it leaves the end like an odd power, as `t^3`
/// does. It is not if it would turn back there, as a parabola does at its lowest
/// point, or if it first runs level for the tolerance or more and then turns
/// off.
///
/// "On the carrier" and "level" allow for the rounding of the curve's points and
/// of the end's parameter. If the curve moves too little before its first knot to
/// show through that rounding, the way it heads after the knot decides. So an end
/// that is level only up to a knot very close to it can be `Transversal`, and one
/// that slopes only up to there `Tangent`. If no part of the curve shows where it
/// heads, the end is `Tangent`.
///
/// A spline whose ends are less than the tolerance apart is closed. If one of
/// them is less than the tolerance from the carrier and the other is not, the
/// stretch ends at the seam, and the side the other end is on is the side on
/// which it leaves there. Ends whose distances from the carrier differ by
/// rounding only are taken for one point.
///
/// The point of a stretch is chosen without regard to the patch: if it is off
/// the patch the stretch has none, even if the curve crosses the patch
/// elsewhere on it.
///
/// So a ray that starts less than the tolerance from a surface gets a point at
/// its start: `Transversal` if it crosses the carrier on that stretch, and
/// `Tangent` if not, or if it grazes a cylinder and comes nearest to the axis
/// on that stretch. The points are sorted by parameter.
///
/// # Errors
///
/// [`IntersectError::Geometry`] if a distance is too large for an `f64`, or its
/// square for a spline with a cylinder, or a point cannot be evaluated or is no
/// further than the tolerance from the axis of a cylinder, or if two weights of
/// one Bezier piece of a spline are more than a factor of 2^500 apart.
///
/// [`IntersectError::BudgetExceeded`], for a spline only, if the halving takes
/// more steps in all than 64 times the degree times the number of Bezier
/// pieces, and twice that for a cylinder, or if the spline moves so far between
/// two neighbouring `f64` parameters, or its points round so coarsely there,
/// that no parameter is found that places a crossing, or tells the parts of a
/// fold apart, to within the tolerance. A larger budget would not help the
/// second.
pub fn intersect_curve_surface(
    curve: &dyn Curve,
    surface: &dyn Surface,
    tolerance: Tolerance,
) -> Result<CurveSurfaceIntersection, IntersectError> {
    let shape = Shape::of(curve).ok_or(IntersectError::UnsupportedCurve)?;
    let period = shape.period(tolerance);
    let any = surface.as_any();
    if let Some(plane) = any.downcast_ref::<Plane>() {
        let found = match &shape {
            Shape::Line(line) => plane::line(line, plane)?,
            Shape::Conic(conic) => {
                let frame = plane.frame();
                plane::conic(conic, frame.origin(), frame.z_axis(), tolerance)?
            }
            Shape::Spline(spline) => spline::plane(spline, period.is_some(), plane, tolerance)?,
        };
        finish(curve, period, tolerance, found, |p| plane.nearest_point(p))
    } else if let Some(cylinder) = any.downcast_ref::<Cylinder>() {
        let found = match &shape {
            Shape::Line(line) => cylinder::line(line, cylinder, tolerance)?,
            Shape::Conic(conic) => {
                cylinder::conic(conic, cylinder.frame(), cylinder.radius(), tolerance)?
            }
            Shape::Spline(spline) => {
                spline::cylinder(spline, period.is_some(), cylinder, tolerance)?
            }
        };
        finish(curve, period, tolerance, found, |p| {
            cylinder.nearest_point(p, tolerance)
        })
    } else {
        Err(IntersectError::UnsupportedSurface)
    }
}

/// A circle or an ellipse: the radii along the frame's x and y axes.
#[derive(Clone, Copy)]
pub(crate) struct Conic<'a> {
    pub frame: &'a Frame,
    pub x_radius: f64,
    pub y_radius: f64,
    pub domain: ParameterRange,
}

impl Conic<'_> {
    /// Whether the two ends are one point: a whole turn, or an arc that falls
    /// short of one by less than the tolerance.
    pub fn is_closed(&self, tolerance: Tolerance) -> bool {
        let ((s1, c1), (s2, c2)) = (self.domain.start().sin_cos(), self.domain.end().sin_cos());
        tolerance.is_zero((self.x_radius * (c2 - c1)).hypot(self.y_radius * (s2 - s1)))
    }
}

#[derive(Clone, Copy)]
pub(crate) enum Shape<'a> {
    Line(&'a Line),
    Conic(Conic<'a>),
    Spline(&'a NurbsCurve),
}

impl<'a> Shape<'a> {
    pub fn of(curve: &'a dyn Curve) -> Option<Self> {
        let any = curve.as_any();
        if let Some(line) = any.downcast_ref::<Line>() {
            Some(Self::Line(line))
        } else if let Some(circle) = any.downcast_ref::<Circle>() {
            Some(Self::Conic(Conic {
                frame: circle.frame(),
                x_radius: circle.radius(),
                y_radius: circle.radius(),
                domain: circle.domain(),
            }))
        } else if let Some(ellipse) = any.downcast_ref::<Ellipse>() {
            Some(Self::Conic(Conic {
                frame: ellipse.frame(),
                x_radius: ellipse.x_radius(),
                y_radius: ellipse.y_radius(),
                domain: ellipse.domain(),
            }))
        } else {
            any.downcast_ref::<NurbsCurve>().map(Self::Spline)
        }
    }

    /// How far on in the parameter a closed curve is where it was; `None` for
    /// an open one.
    fn period(&self, tolerance: Tolerance) -> Option<f64> {
        match self {
            Self::Line(_) => None,
            Self::Conic(conic) => conic.is_closed(tolerance).then_some(TAU),
            Self::Spline(spline) => {
                let points = spline.control_points();
                let (start, end) = (points[0], points[points.len() - 1]);
                let closed = start.coincides_with(end, tolerance);
                closed.then_some(spline.domain().length())
            }
        }
    }
}

/// A parameter of the curve where it meets the carrier.
pub(crate) struct Root {
    pub parameter: f64,
    pub contact: Contact,
}

/// What a solver finds out about a curve and a carrier, before the surface's
/// patch and the ends of the curve are considered.
pub(crate) struct Found<'a> {
    /// The largest distance from the carrier of the curve between two
    /// parameters, the first not after the second. They may be out of the
    /// domain of a closed curve.
    pub deviation: Box<dyn Fn(f64, f64) -> f64 + 'a>,
    /// The roots, and the point of nearest approach if it is a touch, all in
    /// the curve's domain.
    pub roots: Vec<Root>,
    /// Where in a turn the distance of a circle or an ellipse from the carrier
    /// turns back; empty for any other curve.
    pub turning: Vec<f64>,
}

/// `value`, or an overflow error if it is not finite.
pub(crate) fn finite(value: f64) -> Result<f64, IntersectError> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(IntersectError::Geometry(GeometryError::Overflow))
    }
}

/// `parameter` if it is in `domain`, or the end of `domain` it is past by no
/// more than the rounding of a sum of terms as large as `scale`; `None` if it
/// is further out.
fn within(parameter: f64, scale: f64, domain: ParameterRange) -> Option<f64> {
    let slack = 16.0 * f64::EPSILON * scale;
    let clamped = parameter.clamp(domain.start(), domain.end());
    ((parameter - clamped).abs() <= slack).then_some(clamped)
}

/// The angle congruent to `angle` modulo a turn that is in `domain`, or the
/// end of `domain` it is a rounding error past, if any.
pub(crate) fn shift_into(angle: f64, domain: ParameterRange) -> Option<f64> {
    shift_between(angle, domain.start(), domain.end())
}

/// As `shift_into`, for the angles from `start` to `end`.
fn shift_between(angle: f64, start: f64, end: f64) -> Option<f64> {
    let slack = 16.0 * f64::EPSILON * (angle.abs() + start.abs() + TAU);
    let shifted = start + (angle - start).rem_euclid(TAU);
    if shifted <= end + slack {
        Some(shifted.min(end))
    } else if shifted - TAU >= start - slack {
        Some(start)
    } else {
        None
    }
}

/// The largest distance from the carrier, between two parameters, of a conic
/// that is `gap` outside it and turns back at the angles in `turning`, each
/// with the gap there. Measuring those points again at another turn could put
/// one within the tolerance here and not in the solver, or the reverse. The
/// distance from another curve is found the same way.
pub(crate) fn farthest(
    gap: impl Fn(f64) -> f64,
    turning: &[(f64, f64)],
    from: f64,
    to: f64,
) -> f64 {
    let between = |a: f64, b: f64| {
        let inside = move |&&(t, _): &&(f64, f64)| shift_between(t, a, b).is_some();
        turning.iter().filter(inside).map(|&(_, g)| g.abs())
    };
    let end = |t: f64| between(t, t).next().unwrap_or_else(|| gap(t).abs());
    between(from, to).fold(end(from).max(end(to)), f64::max)
}

/// The points of a curve that meets its carrier as `found` says, that are
/// on the patch `locate` measures. The ends of a curve with a `period` are one
/// point.
///
/// An end stands for the roots in its band only if it is itself a point of the
/// result: one that is off the patch, by however little, would take them with
/// it.
fn finish(
    curve: &dyn Curve,
    period: Option<f64>,
    tolerance: Tolerance,
    found: Found,
    locate: impl Fn(Point3) -> Result<SurfaceNearest, GeometryError>,
) -> Result<CurveSurfaceIntersection, IntersectError> {
    let domain = curve.domain();
    let Found {
        deviation,
        mut roots,
        ..
    } = found;
    let whole = deviation(domain.start(), domain.end());
    if tolerance.is_zero(whole) {
        return Ok(CurveSurfaceIntersection::lies_in(whole));
    }
    let in_band = |a: f64, b: f64| tolerance.is_zero(deviation(a.min(b), a.max(b)));
    let on_patch = |root: &Root| -> Result<Option<CurveSurfacePoint>, IntersectError> {
        let point = curve.evaluate(root.parameter)?;
        let nearest = locate(point)?;
        let uv = Point2::new(nearest.u, nearest.v);
        let found = CurveSurfacePoint::new(point, root.parameter, uv, root.contact);
        Ok(tolerance.is_zero(nearest.distance).then_some(found))
    };
    let mut points = Vec::new();
    let at_once = if period.is_some() { 2 } else { 1 };
    for end in [domain.start(), domain.end()].chunks(at_once) {
        let Some(&near) = end.iter().find(|&&t| in_band(t, t)) else {
            continue;
        };
        let mut standing = None;
        for &parameter in end {
            if standing.is_none() {
                let contact = Contact::Tangent;
                standing = on_patch(&Root { parameter, contact })?;
            }
        }
        let Some(mut point) = standing else { continue };
        // Rounding may put one end of a closed curve outside the tolerance and
        // not the other, so both sides of the seam are measured from the end
        // that is within it, on across the seam.
        let turns = period.map_or(vec![0.0], |turn| vec![0.0, -turn, turn]);
        // The other end of a closed curve is the same point: a turn on, rounding
        // could put it a step past `near`, out of the tolerance.
        let stands_for = |root: &Root| {
            let mut reached = turns.iter().map(|turn| root.parameter + turn);
            end.contains(&root.parameter) || reached.any(|t| in_band(near, t))
        };
        let (replaced, kept): (Vec<_>, Vec<_>) = roots.into_iter().partition(stands_for);
        roots = kept;
        if let [only] = &replaced[..] {
            point.contact = only.contact;
        }
        points.push(point);
    }
    for root in &roots {
        points.extend(on_patch(root)?);
    }
    points.sort_by(|a, b| a.parameter.total_cmp(&b.parameter));
    Ok(CurveSurfaceIntersection::from_points(points))
}
