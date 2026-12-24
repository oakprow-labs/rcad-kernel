//! Revolved bodies: a planar profile turned about an axis in its plane.

use crate::layered::{LayeredBody, LayeredError, LayeredSurface, build_layered};
use crate::moved_profile::{Motion, Segment, SharedCurve, SharedCurve2, straight};
use crate::on_axis::share_still_edges;
use construct::{ConstructError, Profile, ProfileEdge, RevolvedSurface, revolve_line};
use geometry::{
    Circle, Circle2, Curve, Curve2, Cylinder, Frame, GeometryError, Line, Line2, ParameterRange,
    Plane, Point2, Point3, RigidTransform, Surface, Vector2, Vector3, Winding,
};
use numeric::Tolerance;
use std::f64::consts::TAU;
use std::fmt;
use std::sync::Arc;
use topology::{GeometricError, IdSource};

/// Why a profile was not revolved.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum RevolveError {
    /// The profile has holes, which are not built yet.
    #[non_exhaustive]
    Holes { count: usize },
    /// Edge `segment` of the profile's outer loop sweeps neither a `Plane` nor a
    /// `Cylinder`. Lifted by P4-26 and P4-27.
    #[non_exhaustive]
    UnsupportedSide { segment: usize },
    /// The angle is a full turn, which is not built yet. Lifted by the rest of
    /// P4-24 for a profile with an edge on the axis, and by P4-25 for one clear
    /// of it.
    FullTurn,
    /// The axis or the angle was refused, or the profile does not lie on one side
    /// of the axis in a plane that holds it.
    Construct(ConstructError),
    /// The start of edge `corner` of the profile's outer loop ends up `distance`
    /// from where it was, less than the linear tolerance: the turn is too small,
    /// or stops just short of a full one.
    #[non_exhaustive]
    CapsTooClose { corner: usize, distance: f64 },
    /// The side that edge `segment` of the profile's outer loop sweeps could not
    /// be made, such as for an edge on the axis or with one end on it.
    #[non_exhaustive]
    Side {
        segment: usize,
        error: ConstructError,
    },
    /// The faces could not be put together.
    Layered(LayeredError),
    /// The finished body failed [`Body::validate_geometry`]. The entity that the
    /// error names was in that body, which is gone.
    ///
    /// [`Body::validate_geometry`]: topology::Body::validate_geometry
    Invalid(GeometricError),
}

impl fmt::Display for RevolveError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Holes { count } => {
                write!(f, "the profile has {count} holes, which are not supported")
            }
            Self::UnsupportedSide { segment } => write!(
                f,
                "side {segment} is neither a plane nor a cylinder, which is not supported yet"
            ),
            Self::FullTurn => write!(f, "a full turn is not supported yet"),
            Self::Construct(error) => error.fmt(f),
            Self::CapsTooClose { corner, distance } => write!(
                f,
                "the two ends of the turn are {distance:e} apart at corner {corner}, \
                 less than the linear tolerance"
            ),
            Self::Side { segment, error } => write!(f, "side {segment}: {error}"),
            Self::Layered(error) => error.fmt(f),
            Self::Invalid(error) => write!(f, "the revolved body is not valid: {error}"),
        }
    }
}

impl std::error::Error for RevolveError {}

impl From<ConstructError> for RevolveError {
    fn from(error: ConstructError) -> Self {
        Self::Construct(error)
    }
}

impl From<GeometryError> for RevolveError {
    fn from(error: GeometryError) -> Self {
        Self::Construct(error.into())
    }
}

impl From<LayeredError> for RevolveError {
    fn from(error: LayeredError) -> Self {
        Self::Layered(error)
    }
}

/// Turns `profile` by `angle` radians about the line through `axis_origin` along
/// `axis_direction`, whose own length is ignored, and gives the solid it sweeps,
/// with IDs from `ids` and its change report. So far the angle must be less than
/// a full turn and the profile clear of the axis.
///
/// The turn is anticlockwise seen against the direction (right hand). A
/// clockwise one is a turn about the reversed direction. The start cap is on the
/// profile's plane, and the end cap on that plane turned by `angle`. Every
/// face's normal, with its sense, points out of the solid.
///
/// Each edge of the profile's outer loop sweeps one side: a line along the axis
/// a `Cylinder`, and one square to it a `Plane`, each within the angular
/// tolerance (`<`) if that puts no point of the side off by the linear tolerance
/// or more. The edges of the start cap are the profile's own curves, and each of
/// its corners goes round on a `Circle` whose parameter is the angle.
///
/// The report's roles are those of [`build_layered`](crate::build_layered), with
/// one layer whose uprights are those circles. Their request index is the
/// position in `profile.outer().edges()`, also when the profile turned the
/// caller's loop round. `profile.outer().sources()` gives the caller's curve for
/// it.
///
/// # Errors
///
/// In this order:
/// - [`RevolveError::Holes`] for a profile with holes;
/// - [`RevolveError::UnsupportedSide`] for an edge that is not a line;
/// - [`RevolveError::Construct`] with `Geometry(InvalidDirection)` for an axis
///   direction that is zero or not finite, with `Geometry(NonFinitePoint)` for
///   an origin that is not finite, with [`ConstructError::InvalidAngle`] for an
///   angle that is not positive and finite, and with `Geometry(ExceedsFullTurn)`
///   for one over a full turn;
/// - [`RevolveError::FullTurn`];
/// - [`RevolveError::Construct`] with [`ConstructError::ProfileOnAxis`] if every
///   corner is less than the linear tolerance from the axis, with
///   [`ConstructError::ProfileNotInAxisPlane`] if a corner is the linear tolerance or more from the plane through the axis
///   and the corner farthest from it, and with
///   [`ConstructError::ProfileCrossesAxis`] if one is that far or more past the
///   axis;
/// - [`RevolveError::CapsTooClose`] if a corner off the axis ends up less than
///   the linear tolerance from where it was (`<`);
/// - [`RevolveError::Side`] with what [`revolve_line`] refuses, such as
///   [`ConstructError::ProfileOnAxis`] for an edge less than the linear tolerance
///   from the axis (`<`), and [`RevolveError::UnsupportedSide`] for a line that
///   is neither along the axis nor square to it;
/// - [`RevolveError::Side`] with `Geometry(ExtentBelowTolerance)` for an edge with
///   only one end that near the axis;
/// - [`RevolveError::Layered`] if the body has no IDs left;
/// - [`RevolveError::Invalid`] if the body fails `validate_geometry` with
///   `tolerance`, such as for a profile that was made with a looser one.
///
/// A profile that crosses itself is not found, here or by `Profile`.
pub fn revolve_solid(
    profile: &Profile,
    axis_origin: Point3,
    axis_direction: Vector3,
    angle: f64,
    tolerance: Tolerance,
    ids: IdSource,
) -> Result<LayeredBody, RevolveError> {
    let lines = lines(profile)?;
    let axis = Axis::new(axis_origin, axis_direction)?;
    let normal = profile.frame().z_axis();
    let turn = Turn::new(&lines, normal, axis, check_angle(angle)?, tolerance)?;
    let mut surfaces = Vec::with_capacity(lines.len());
    for (segment, line) in lines.iter().enumerate() {
        let swept = turn.sweep(segment, line);
        let swept = swept.map_err(|error| RevolveError::Side { segment, error })?;
        surfaces.push(swept.ok_or(RevolveError::UnsupportedSide { segment })?);
    }
    turn.check_corners(&surfaces)?;
    let caps = turn.motion.caps(profile)?;
    let mut segments = Vec::with_capacity(lines.len());
    for (segment, (line, surface)) in lines.iter().zip(surfaces).enumerate() {
        let made = turn.segment(segment, line, surface, profile.frame(), &caps[1]);
        segments.push(made.map_err(|error| RevolveError::Side {
            segment,
            error: error.into(),
        })?);
    }
    let arc = |corner| turn.arc(corner);
    let geometry = turn.motion.solid(caps, &segments, arc)?;
    let mut built = share_still_edges(build_layered(geometry, ids)?, &segments)?;
    if turn.motion.against_normal {
        built.invert()?;
    }
    let checked = built.body().validate_geometry(tolerance);
    checked.map_err(RevolveError::Invalid)?;
    Ok(built)
}

/// The profile's edges.
fn lines(profile: &Profile) -> Result<Vec<Line>, RevolveError> {
    let count = profile.holes().len();
    if count > 0 {
        return Err(RevolveError::Holes { count });
    }
    let edges = profile.outer().edges().iter().enumerate();
    edges
        .map(|(segment, edge)| match edge {
            ProfileEdge::Line { curve, .. } => Ok(*curve),
            _ => Err(RevolveError::UnsupportedSide { segment }),
        })
        .collect()
}

/// From 0 to the angle.
fn check_angle(angle: f64) -> Result<ParameterRange, RevolveError> {
    if !(angle.is_finite() && angle > 0.0) {
        return Err(ConstructError::InvalidAngle { angle }.into());
    }
    let domain = ParameterRange::new(0.0, angle)?;
    if angle > TAU {
        return Err(GeometryError::ExceedsFullTurn { domain }.into());
    }
    if angle == TAU {
        return Err(RevolveError::FullTurn);
    }
    Ok(domain)
}

struct Axis {
    origin: Point3,
    /// Of unit length.
    direction: Vector3,
}

impl Axis {
    fn new(origin: Point3, direction: Vector3) -> Result<Self, GeometryError> {
        let direction = direction.normalized()?;
        if !origin.is_finite() {
            return Err(GeometryError::NonFinitePoint);
        }
        Ok(Self { origin, direction })
    }

    /// The point of the axis nearest to `point`, and the way from there to it.
    fn arm(&self, point: Point3) -> (Point3, Vector3) {
        let height = (point - self.origin).dot(self.direction);
        let foot = self.origin + self.direction * height;
        (foot, point - foot)
    }
}

/// A turn that was checked against a profile.
struct Turn {
    axis: Axis,
    /// From 0 to the angle.
    range: ParameterRange,
    /// The way the profile sets off: a unit vector square to its plane.
    forward: Vector3,
    /// How far from the axis each edge of the profile starts.
    radii: Vec<f64>,
    motion: Motion,
}

impl Turn {
    fn new(
        lines: &[Line],
        normal: Vector3,
        axis: Axis,
        range: ParameterRange,
        tolerance: Tolerance,
    ) -> Result<Self, RevolveError> {
        let mut arms = Vec::with_capacity(lines.len());
        let mut farthest = (axis.origin, Vector3::ZERO);
        for line in lines {
            let (foot, arm) = axis.arm(line.evaluate(line.domain().start())?);
            arms.push(arm);
            if arm.length() > farthest.1.length() {
                farthest = (foot, arm);
            }
        }
        let (foot, arm) = farthest;
        if tolerance.is_zero(arm.length()) {
            return Err(ConstructError::ProfileOnAxis.into());
        }
        let start = Frame::new(foot, axis.direction, arm, tolerance)?;
        let (out, forward) = (start.x_axis(), start.y_axis());
        if arms.iter().any(|arm| !tolerance.is_zero(arm.dot(forward))) {
            return Err(ConstructError::ProfileNotInAxisPlane.into());
        }
        if arms.iter().any(|arm| arm.dot(out) <= -tolerance.linear()) {
            return Err(ConstructError::ProfileCrossesAxis.into());
        }

        let radii: Vec<f64> = arms.iter().map(|arm| arm.length()).collect();
        let angle = range.end();
        let chord = 2.0 * (angle / 2.0).sin();
        for (corner, &radius) in radii.iter().enumerate() {
            let distance = radius * chord;
            if !tolerance.is_zero(radius) && tolerance.is_zero(distance) {
                return Err(RevolveError::CapsTooClose { corner, distance });
            }
        }

        let (sin, cos) = angle.sin_cos();
        let turned = out * cos + forward * sin;
        let end = Frame::new(foot, axis.direction, turned, tolerance)?;
        let back = RigidTransform::new(start).inverse()?;
        Ok(Self {
            axis,
            range,
            forward,
            radii,
            motion: Motion {
                transform: RigidTransform::new(end).compose(&back)?,
                against_normal: forward.dot(normal) < 0.0,
                tolerance,
            },
        })
    }

    /// Whether each end of edge `segment` is on the axis: `<` the linear tolerance
    /// from it.
    fn ends_on_axis(&self, segment: usize) -> [bool; 2] {
        let after = (segment + 1) % self.radii.len();
        [segment, after].map(|corner| self.motion.tolerance.is_zero(self.radii[corner]))
    }

    /// What edge `segment`, which is `line`, sweeps, or `None` if that is neither
    /// a plane nor a cylinder.
    fn sweep(&self, segment: usize, line: &Line) -> Result<Option<Swept>, ConstructError> {
        if self.ends_on_axis(segment) == [true, true] {
            return Ok(Some(Swept::Nothing));
        }
        let Axis { origin, direction } = self.axis;
        let tolerance = self.motion.tolerance;
        let made = revolve_line(line, origin, direction, self.range.end(), tolerance)?;
        Ok(match made.surface {
            _ if made.deviation >= tolerance.linear() => None,
            RevolvedSurface::Plane(plane) => Some(Swept::Flat(plane)),
            RevolvedSurface::Cylinder(cylinder) => Some(Swept::Round(cylinder)),
            RevolvedSurface::Spline(_) => None,
        })
    }

    /// Refuses a wall with one end on the axis, and a corner there that is on no
    /// edge along it. [`revolve_line`] already refuses a wall that starts on the
    /// axis, so the side at fault is the wall that ends there or, without one, the
    /// edge that starts there.
    fn check_corners(&self, surfaces: &[Swept]) -> Result<(), RevolveError> {
        for (corner, &extent) in self.radii.iter().enumerate() {
            if !self.motion.tolerance.is_zero(extent) {
                continue;
            }
            let before = corner.checked_sub(1).unwrap_or(surfaces.len() - 1);
            let segment = match (&surfaces[before], &surfaces[corner]) {
                (Swept::Round(_), _) => before,
                (Swept::Nothing, _) | (_, Swept::Nothing) => continue,
                _ => corner,
            };
            return Err(RevolveError::Side {
                segment,
                error: GeometryError::ExtentBelowTolerance { extent }.into(),
            });
        }
        Ok(())
    }

    /// Edge `segment` of the profile, which is `line` on the plane of `frame`, with
    /// what it sweeps.
    fn segment(
        &self,
        segment: usize,
        line: &Line,
        surface: Swept,
        frame: &Frame,
        end_cap: &LayeredSurface,
    ) -> Result<Segment, GeometryError> {
        let on_axis = self.ends_on_axis(segment);
        let line = self.drawn_to_axis(line, on_axis)?;
        let on_cap: SharedCurve2 = Arc::new(on_plane(&line, frame)?);
        let still = matches!(surface, Swept::Nothing);
        let side = match surface {
            Swept::Flat(plane) => self.flat(&line, &plane, on_axis)?,
            Swept::Round(cylinder) => self.round(&line, &cylinder)?,
            Swept::Nothing => Side {
                surface: end_cap.clone(),
                across: [on_cap.clone(), on_cap.clone()],
                arcs: [on_cap.clone(), on_cap.clone()],
            },
        };
        Ok(Segment {
            curves: self.motion.ends(line)?,
            on_cap,
            on_side: side.across,
            uprights: side.arcs,
            side: side.surface,
            still,
        })
    }

    /// `line` with the ends that are on the axis put there exactly, so that they
    /// are in one place at the start of the turn and at its end.
    fn drawn_to_axis(&self, line: &Line, on_axis: [bool; 2]) -> Result<Line, GeometryError> {
        let [start, end] = ends(line);
        let put = |t, on_axis| -> Result<Point3, GeometryError> {
            let point = line.evaluate(t)?;
            Ok(if on_axis {
                self.axis.arm(point).0
            } else {
                point
            })
        };
        match on_axis {
            [false, false] => Ok(*line),
            [at_start, at_end] => Line::between(
                put(start, at_start)?,
                put(end, at_end)?,
                self.motion.tolerance,
            ),
        }
    }

    /// On a plane square to the axis, whose frame has its origin on it.
    fn flat(&self, line: &Line, plane: &Plane, on_axis: [bool; 2]) -> Result<Side, GeometryError> {
        let frame = *plane.frame();
        let near = on_plane(line, &frame)?;
        let (sin, cos) = self.range.end().sin_cos();
        let turned = |u: f64, v: f64| (u * cos - v * sin, u * sin + v * cos);
        let (from, along) = (near.origin(), near.velocity());
        let (u, v) = turned(along.u, along.v);
        let far = straight(turned(from.u, from.v), Vector2::new(u, v), line.domain())?;
        let arc = |t, on_axis| -> Result<SharedCurve2, GeometryError> {
            if on_axis {
                // A corner that stays where it is has no arc: any curve will do.
                return Ok(Arc::new(near));
            }
            let at = near.evaluate(t)?;
            let (centre, start) = (Point2::new(0.0, 0.0), Vector2::new(at.u, at.v));
            let arc = Circle2::new(centre, start, Winding::CounterClockwise, self.range)?;
            Ok(Arc::new(arc))
        };
        let [start, end] = ends(line);
        // The plane was made for a line that may stop just short of the axis.
        let widen = self.motion.tolerance.linear();
        let with_axis = |side: ParameterRange| {
            ParameterRange::new(side.start().min(-widen), side.end().max(widen))
        };
        let plane = Plane::new(
            frame,
            with_axis(plane.u_domain())?,
            with_axis(plane.v_domain())?,
            self.motion.tolerance,
        )?;
        Ok(Side {
            arcs: [arc(start, on_axis[0])?, arc(end, on_axis[1])?],
            across: [Arc::new(near), far],
            surface: self.facing(plane, frame.z_axis(), line),
        })
    }

    /// On a cylinder about the axis, whose `u` is the angle of the turn.
    fn round(&self, line: &Line, cylinder: &Cylinder) -> Result<Side, GeometryError> {
        let frame = *cylinder.frame();
        let rise = line.direction().dot(frame.z_axis());
        let [start, end] = ends(line);
        let across = |u| straight((u, -rise * start), Vector2::new(0.0, rise), line.domain());
        let near = across(0.0)?;
        let [first, last] = [near.evaluate(start)?.v, near.evaluate(end)?.v];
        let arc = |v| straight((0.0, v), Vector2::new(1.0, 0.0), self.range);
        // Rounding can take the p-curve past the height that the cylinder was
        // made with, so it is made again to hold the p-curve.
        let cylinder = Cylinder::new(
            frame,
            cylinder.radius(),
            self.range,
            ParameterRange::new(first.min(last), first.max(last))?,
            self.motion.tolerance,
        )?;
        Ok(Side {
            arcs: [arc(first)?, arc(last)?],
            across: [near, across(self.range.end())?],
            surface: self.facing(cylinder, frame.x_axis(), line),
        })
    }

    /// The surface with its sense, from its normal at the start of the turn.
    fn facing(
        &self,
        surface: impl Surface + Send + Sync + 'static,
        normal: Vector3,
        line: &Line,
    ) -> LayeredSurface {
        let out = line.direction().cross(self.forward);
        LayeredSurface::new(Arc::new(surface), normal.dot(out) > 0.0)
    }

    /// The way of a corner of the profile round the axis, or `None` for one on it.
    fn arc(&self, corner: Point3) -> Result<Option<SharedCurve>, GeometryError> {
        let tolerance = self.motion.tolerance;
        let (foot, arm) = self.axis.arm(corner);
        if tolerance.is_zero(arm.length()) {
            return Ok(None);
        }
        let frame = Frame::new(foot, self.axis.direction, arm, tolerance)?;
        let circle = Circle::new(frame, arm.length(), self.range, tolerance)?;
        Ok(Some(Arc::new(circle)))
    }
}

/// What an edge of the profile sweeps.
enum Swept {
    Flat(Plane),
    Round(Cylinder),
    /// The edge is on the axis.
    Nothing,
}

/// A side with its p-curves.
struct Side {
    surface: LayeredSurface,
    /// Of the line at the start of the turn and at its end.
    across: [SharedCurve2; 2],
    /// Of the arcs at the line's start and at its end.
    arcs: [SharedCurve2; 2],
}

/// The p-curve of `line` on the plane of `frame`.
fn on_plane(line: &Line, frame: &Frame) -> Result<Line2, GeometryError> {
    let on = |v: Vector3| (v.dot(frame.x_axis()), v.dot(frame.y_axis()));
    let (from, along) = (on(line.origin() - frame.origin()), on(line.direction()));
    Line2::new(
        Point2::new(from.0, from.1),
        Vector2::new(along.0, along.1),
        line.domain(),
    )
}

fn ends(line: &Line) -> [f64; 2] {
    [line.domain().start(), line.domain().end()]
}
