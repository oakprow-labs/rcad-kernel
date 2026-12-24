//! Revolved bodies: a planar profile turned about an axis in its plane.

use crate::layered::{
    LayeredBody, LayeredError, LayeredGeometry, LayeredRing, LayeredSides, LayeredSurface,
    build_layered,
};
use crate::moved_profile::{Motion, Segment, SharedCurve, SharedCurve2, straight};
use crate::on_axis::{finish_full_turn, share_still_edges};
use construct::{ConstructError, Profile, ProfileEdge, RevolvedSurface, revolve_line};
use geometry::{
    Circle, Circle2, Curve, Curve2, Cylinder, Frame, GeometryError, Line, Line2, ParameterRange,
    Plane, Point2, Point3, RigidTransform, Surface, Vector2, Vector3, Winding,
};
use numeric::Tolerance;
use std::f64::consts::TAU;
use std::fmt;
use std::sync::Arc;
use topology::{EdgeGeometry, GeometricError, IdSource};

/// Why a profile was not revolved.
///
/// A variant that a later task lifts stays defined and is no longer returned.
/// Matching on a variant with named fields needs `..`, so that fields can be
/// added.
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
    /// The angle is a full turn and the profile is clear of the axis, which makes
    /// a ring. Not built yet. Lifted by P4-25.
    ClearOfAxis,
    /// The angle is a full turn, and the start of edge `corner` of the profile's
    /// outer loop is on the axis with no edge along it there. The solid would
    /// meet itself at that point.
    #[non_exhaustive]
    TouchesAxis { corner: usize },
    /// The angle is a full turn, and the profile leaves the axis again at edge
    /// `segment` of its outer loop. The solid would have a cavity inside, which is
    /// not supported.
    #[non_exhaustive]
    Cavity { segment: usize },
    /// The axis or the angle was refused, or the profile does not lie on one side
    /// of the axis in a plane that holds it.
    Construct(ConstructError),
    /// The start of edge `corner` of the profile's outer loop ends up `distance`
    /// from where it was, less than the linear tolerance: the turn is too small,
    /// or stops just short of a full one.
    #[non_exhaustive]
    CapsTooClose { corner: usize, distance: f64 },
    /// The side that edge `segment` of the profile's outer loop sweeps could not
    /// be made, such as for a line along the axis with only one end on it, or one
    /// too short.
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
    #[non_exhaustive]
    Invalid { error: GeometricError },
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
            Self::ClearOfAxis => write!(
                f,
                "a full turn of a profile clear of the axis is not supported yet"
            ),
            Self::TouchesAxis { corner } => write!(
                f,
                "the profile meets the axis at corner {corner} alone, where a full turn \
                 would make the solid meet itself"
            ),
            Self::Cavity { segment } => write!(
                f,
                "the profile leaves the axis again at edge {segment}: the cavity that a \
                 full turn makes there is not supported"
            ),
            Self::Construct(error) => error.fmt(f),
            Self::CapsTooClose { corner, distance } => write!(
                f,
                "the two ends of the turn are {distance:e} apart at corner {corner}, \
                 less than the linear tolerance"
            ),
            Self::Side { segment, error } => write!(f, "side {segment}: {error}"),
            Self::Layered(error) => error.fmt(f),
            Self::Invalid { error } => write!(f, "the revolved body is not valid: {error}"),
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
/// with IDs from `ids` and its change report.
///
/// The turn is anticlockwise seen against the direction (right hand). A
/// clockwise one is a turn about the reversed direction. Less than a full turn
/// has two caps, one on the profile's plane and one on that plane turned by
/// `angle`. A full turn, which is an angle of [`TAU`] exactly, has none, and so
/// far needs a profile with an edge on the axis. Every face's normal, with its
/// sense, points out of the solid.
///
/// Each edge of the profile's outer loop sweeps one side: a line along the axis
/// a `Cylinder`, and one square to it a `Plane`, each within the angular
/// tolerance (`<`) if that puts no point of the side off by the linear tolerance
/// or more. The edges of the start cap are the profile's own curves, and each of
/// its corners goes round on a `Circle` whose parameter is the angle. After a
/// full turn a cylinder has its seam where the profile was, and a plane has no
/// seam, but a loop for each of its circles.
///
/// An edge with both ends less than the linear tolerance from the axis (`<`) is on
/// it, and sweeps nothing. The caps of a part turn share it, with one vertex at
/// each of its ends. After a full turn it is gone, and a plane that reaches the
/// axis there is a disc with one edge. The solid has such an edge, and the ends
/// of the lines that meet it, on the axis itself.
///
/// The report's roles are those of [`build_layered`], with one layer whose
/// uprights are the circles. Their request index is the position in
/// `profile.outer().edges()`, also when the profile turned the caller's loop
/// round. `profile.outer().sources()` gives the caller's curve for it. What the
/// two ends of the turn share is in ring 0, and so are the vertices and the seams
/// of a full turn.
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
/// - [`RevolveError::Construct`] with [`ConstructError::ProfileOnAxis`] if every
///   corner is less than the linear tolerance from the axis, with
///   [`ConstructError::ProfileNotInAxisPlane`] if a corner is the linear tolerance
///   or more from the plane through the axis and the corner farthest from it, and
///   with [`ConstructError::ProfileCrossesAxis`] if one is that far or more past
///   the axis;
/// - [`RevolveError::CapsTooClose`] if a corner off the axis ends up less than
///   the linear tolerance from where it was (`<`), on less than a full turn;
/// - for a full turn, [`RevolveError::TouchesAxis`] for a corner on the axis with
///   no edge along it, [`RevolveError::ClearOfAxis`] for a profile clear of the
///   axis, and [`RevolveError::Cavity`] for one with edges on the axis that do not
///   follow one another;
/// - [`RevolveError::Side`] with what [`revolve_line`] refuses, such as
///   `Geometry(ExtentBelowTolerance)` with its length for a line along the axis
///   and clear of it that is itself shorter than the linear tolerance (`<`), and
///   [`RevolveError::UnsupportedSide`] for a line that is neither along the axis
///   nor square to it;
/// - [`RevolveError::Side`] with `Geometry(ExtentBelowTolerance)` and the
///   distance of that end, for a line along the axis with only one end on it and
///   for a corner on the axis with no edge along it;
/// - [`RevolveError::Side`] with `Geometry(ExtentBelowTolerance)` for an edge on
///   the axis whose ends are less than the linear tolerance apart along it (`<`);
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
    let round = if turn.full {
        Some(turn.edges_off_axis()?)
    } else {
        None
    };
    let mut surfaces = Vec::with_capacity(lines.len());
    for (segment, line) in lines.iter().enumerate() {
        let swept = turn.sweep(segment, line);
        let swept = swept.map_err(|error| RevolveError::Side { segment, error })?;
        surfaces.push(swept.ok_or(RevolveError::UnsupportedSide { segment })?);
    }
    turn.check_corners(&surfaces)?;
    let flat = |segment: usize| matches!(surfaces[segment], Swept::Flat(_));
    let outward = |segment: usize| turn.radii[segment] < turn.radii[turn.after(segment)];
    let hole_first: Vec<_> = (0..lines.len())
        .map(|segment| flat(segment).then(|| outward(segment)))
        .collect();
    let caps = turn.motion.caps(profile)?;
    let mut segments = Vec::with_capacity(lines.len());
    for (segment, (line, surface)) in lines.iter().zip(surfaces).enumerate() {
        let made = turn.segment(segment, line, surface, profile.frame(), &caps[1]);
        segments.push(made.map_err(|error| RevolveError::Side {
            segment,
            error: error.into(),
        })?);
    }
    let mut built = if let Some(round) = round {
        let built = build_layered(turn.stack(&round, &segments)?, ids)?;
        finish_full_turn(built, &round, &hole_first)?
    } else {
        let geometry = turn
            .motion
            .solid(caps, &segments, |foot| turn.upright(foot))?;
        share_still_edges(build_layered(geometry, ids)?, &segments)?
    };
    // Seen from the end of a part turn the rings go round the profile, and in the
    // stack of a full turn they go round the axis, which is the other way.
    if turn.motion.against_normal != turn.full {
        built.invert()?;
    }
    let checked = built.body().validate_geometry(tolerance);
    checked.map_err(|error| RevolveError::Invalid { error })?;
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
    full: bool,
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
        let full = angle == TAU;
        let chord = 2.0 * (angle / 2.0).sin();
        for (corner, &radius) in radii.iter().enumerate() {
            let distance = radius * chord;
            if !full && !tolerance.is_zero(radius) && tolerance.is_zero(distance) {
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
            full,
            forward,
            radii,
            motion: Motion {
                transform: RigidTransform::new(end).compose(&back)?,
                against_normal: forward.dot(normal) < 0.0,
                tolerance,
            },
        })
    }

    /// The edge, or corner, after `segment`.
    fn after(&self, segment: usize) -> usize {
        (segment + 1) % self.radii.len()
    }

    /// Whether each end of edge `segment` is on the axis: `<` the linear tolerance
    /// from it.
    fn ends_on_axis(&self, segment: usize) -> [bool; 2] {
        let corners = [segment, self.after(segment)];
        corners.map(|corner| self.motion.tolerance.is_zero(self.radii[corner]))
    }

    fn on_axis(&self, segment: usize) -> bool {
        self.ends_on_axis(segment) == [true, true]
    }

    /// The edges that a full turn has a side for, in order from the one that
    /// leaves the axis to the one that comes back to it: at least two, since a
    /// straight edge does not do both.
    fn edges_off_axis(&self) -> Result<Vec<usize>, RevolveError> {
        let count = self.radii.len();
        // The edges that leave the axis: from the end of one along it, or not.
        let leaving = |along: bool| {
            (0..count).filter(move |&segment| {
                let before = (segment + count - 1) % count;
                self.ends_on_axis(segment) == [true, false] && self.on_axis(before) == along
            })
        };
        if let Some(corner) = leaving(false).next() {
            return Err(RevolveError::TouchesAxis { corner });
        }
        let mut leaving = leaving(true);
        let first = leaving.next().ok_or(RevolveError::ClearOfAxis)?;
        if let Some(segment) = leaving.next() {
            return Err(RevolveError::Cavity { segment });
        }
        let round = (first..first + count).map(|segment| segment % count);
        Ok(round
            .take_while(|&segment| !self.on_axis(segment))
            .collect())
    }

    /// What edge `segment`, which is `line`, sweeps, or `None` if that is neither
    /// a plane nor a cylinder.
    fn sweep(&self, segment: usize, line: &Line) -> Result<Option<Swept>, ConstructError> {
        if self.on_axis(segment) {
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

    /// A full turn as a stack of rings along the axis. Each ring is the circle of
    /// one corner. The first and the last of the edges `round` sweep the caps, and
    /// each of the others the side of one layer, whose seam it is.
    fn stack(
        &self,
        round: &[usize],
        segments: &[Segment],
    ) -> Result<LayeredGeometry, GeometryError> {
        let edges: Vec<&Segment> = round.iter().map(|&segment| &segments[segment]).collect();
        // Between edge `k` and the next.
        let ring = |k: usize| -> Result<LayeredRing, GeometryError> {
            let (before, after) = (edges[k], edges[k + 1]);
            let line = &after.curves[0];
            let corner = line.evaluate(line.domain().start())?;
            let circle = EdgeGeometry {
                curve: self.arc(corner)?,
                along: after.uprights[0].clone(),
                against: before.uprights[1].clone(),
            };
            Ok(LayeredRing::new(vec![corner], vec![circle]))
        };
        let last = edges.len() - 1;
        let layer = |k: usize| {
            let seam = EdgeGeometry {
                curve: edges[k].curves[0].clone(),
                along: edges[k].on_side[1].clone(),
                against: edges[k].on_side[0].clone(),
            };
            let sides = LayeredSides::new(vec![seam], vec![edges[k].side.turned_over()]);
            Ok((sides, ring(k)?))
        };
        let layers: Result<_, GeometryError> = (1..last).map(layer).collect();
        let caps = [edges[0], edges[last]].map(|edge| edge.side.turned_over());
        Ok(LayeredGeometry::stack(ring(0)?, layers?, caps))
    }

    /// The path of a corner of the profile, or `None` if it is on the axis.
    fn upright(&self, corner: Point3) -> Result<Option<SharedCurve>, GeometryError> {
        let (_, arm) = self.axis.arm(corner);
        if self.motion.tolerance.is_zero(arm.length()) {
            return Ok(None);
        }
        self.arc(corner).map(Some)
    }

    /// The way of a corner of the profile round the axis.
    fn arc(&self, corner: Point3) -> Result<SharedCurve, GeometryError> {
        let tolerance = self.motion.tolerance;
        let (foot, arm) = self.axis.arm(corner);
        let frame = Frame::new(foot, self.axis.direction, arm, tolerance)?;
        let circle = Circle::new(frame, arm.length(), self.range, tolerance)?;
        Ok(Arc::new(circle))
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
