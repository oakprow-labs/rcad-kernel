//! Revolved bodies: a planar profile turned about an axis in its plane.

use crate::layered::{
    LayeredBody, LayeredError, LayeredGeometry, LayeredRing, LayeredSides, LayeredSurface,
    build_layered,
};
use crate::moved_profile::{Motion, Segment, SharedCurve, SharedCurve2, straight};
use crate::on_axis::{
    UPRIGHT, edges as edges_of, finish_full_turn, share_staying_corners, share_still_edges,
};
use crate::poles::{Pole, add_part_poles, add_poles, build_between_poles};
use crate::rim::{Rim, fit_rim, held};
use crate::ring::close_to_ring;
use construct::{
    ConstructError, Profile, ProfileEdge, Revolution, RevolvedSurface, revolve_circle,
    revolve_line, revolve_spline,
};
use geometry::{
    Circle, Circle2, Cone, Curve, Curve2, Cylinder, Frame, GeometryError, Line, Line2,
    ParameterRange, Plane, Point2, Point3, RigidTransform, Sphere, Surface, Torus, Vector2,
    Vector3, Winding,
};
use numeric::Tolerance;
use nurbs::{NurbsCurve, NurbsCurve2, NurbsSurface};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, TAU};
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
    /// The side of edge `segment` of the profile's outer loop is not built yet: that
    /// of a line within the angular tolerance of along or square to the axis that would
    /// put a point of the side off by the linear tolerance or more, as would a slanted
    /// line with an end past the axis in the profile's plane and further from it than
    /// that, or an arc that is off its sphere or torus by as much. So is an arc of a
    /// sphere with an end past the axis that is as far from it, out of the plane.
    #[non_exhaustive]
    UnsupportedSide { segment: usize },
    /// The angle is a full turn and the profile is clear of the axis, which makes
    /// a ring. Rings were not built at first. No longer returned.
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
    /// be made, such as for a line along the axis with only one end on it or one
    /// too short, or for a spline that comes too close to the axis other than at its
    /// ends.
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
                "side {segment} is of a kind, or in a place, that is not supported yet"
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
/// `angle`. A full turn, which is an angle of [`TAU`] exactly, has none. Of a
/// profile clear of the axis it is a ring, a solid of genus 1. Every face's normal,
/// with its sense, points out of the solid.
///
/// Each edge of the profile's outer loop sweeps one side: a line along the axis
/// a `Cylinder`, and one square to it a `Plane`, each within the angular
/// tolerance (`<`) if that puts no point of the side off by the linear tolerance
/// or more. Any other line sweeps a `Cone`, with a pole at an end on the axis (the
/// apex) as for a spline, below. An arc whose centre is less than the linear tolerance
/// from the axis (`<`) sweeps a `Sphere`, also with a pole at an end on the axis, and any
/// other a `Torus`, as [`revolve_circle`] says. The edges of the start cap are the
/// profile's own curves, but an edge with an end that goes on to the axis is drawn to
/// it, and so is the arc of a sphere whose centre was a little off the axis. Each of the
/// profile's corners goes round on a `Circle` whose parameter is the angle. After a full
/// turn every side but a plane has its seam where the profile was, and a plane has no
/// seam, but a loop for each of its circles.
///
/// A spline sweeps a `NurbsSurface`, with its seam where the spline was after a full
/// turn. Next to a spline or a line square to the axis, the circle or arc at its end
/// is a spline too, whose parameter is the surface's and not the angle, so every
/// p-curve on both of its sides is exact.
///
/// Next to a line along the axis, a slanted one or an arc, which sweep a `Cylinder`, a
/// `Cone`, a `Sphere` or a `Torus`, the edge stays a `Circle` whose parameter is the
/// angle. The p-curve on the spline side is then fitted to the inverse of
/// [`AngleMap`](nurbs::AngleMap), with a knot of full multiplicity where its arcs meet.
/// The fit aims at a hundredth of the linear tolerance, or 4 times the gap between the
/// profile's two edges if that is more. If that would take too long, which it does on a
/// radius very large against the tolerance, the fit may use up to 10 times the
/// tolerance. If its bound is the linear tolerance or more, the edge stores the next
/// `f64` above it.
///
/// An outer loop of one whole circle, or of one closed spline that the profile did not
/// cut at a crease, makes a ring of one side, whose other seam is the circle of the point
/// where it closes.
///
/// An edge with both ends less than the linear tolerance from the axis (`<`) is on
/// it, and sweeps nothing. For a spline all its control points have to be that near, and
/// for an arc its farthest point.
/// The caps of a part turn share it, with one vertex at each of its ends. After a
/// full turn it is gone, and a plane that reaches the axis there is a disc with one
/// edge. The solid has such an edge, and the ends of the edges that meet it, on the
/// axis itself.
///
/// The side of a spline that reaches the axis has a pole there: one vertex, and a
/// [marker](topology::CollapsedSideMarker) for the side of its (u, v) that is that
/// point. A part turn can also meet the axis at a corner with no edge along it, if a
/// spline, a slanted line or the arc of a sphere ends there: the caps then share that
/// vertex. The control points next to a spline's end can be less than the linear tolerance
/// from the axis (`<`) too, and then go on to it with the end. There can be at most one
/// fewer of them than the spline's degree. A spline whose own end is the linear
/// tolerance or more from the axis has no pole there, also if the next edge starts on
/// the axis across a gap.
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
///   the axis. The control points of a spline count as corners in all three, and so do
///   the points of an arc where it is nearest to the axis and farthest from it;
/// - [`RevolveError::CapsTooClose`] if a corner off the axis ends up less than
///   the linear tolerance from where it was (`<`), on less than a full turn;
/// - for a full turn, [`RevolveError::TouchesAxis`] for a corner on the axis with
///   no edge along it, and [`RevolveError::Cavity`] for a profile with edges on the
///   axis that do not follow one another;
/// - for the first edge off the axis whose side cannot be made:
///   - [`RevolveError::Side`] with `Geometry(ExtentBelowTolerance)` and the distance,
///     for a spline with a control point less than the linear tolerance from the axis
///     (`<`) in the profile's plane that does not go on to it with an end, and with
///     what [`revolve_spline`] refuses;
///   - [`RevolveError::Side`] with what [`revolve_line`] refuses, such as
///     `Geometry(ExtentBelowTolerance)` with its length for a line along the axis
///     and clear of it that is itself shorter than the linear tolerance (`<`), and
///     [`RevolveError::UnsupportedSide`] for a line within the angular tolerance of
///     along or square to the axis that is too long to be taken as exactly so;
///   - [`RevolveError::Side`] with what [`revolve_circle`] refuses, such as
///     `Geometry(TorusReachesAxis)` for an arc that is not about a centre on the axis
///     and gets to the linear tolerance from the axis or nearer (`<=`), also if only its
///     corner does, or whose centre is that far or farther past the axis, as for the
///     bulged side of a barrel, which can be given as a spline, and
///     [`RevolveError::UnsupportedSide`] for an arc that is out of the profile's plane
///     by so much that it is off its torus, or its centre off the axis, by the linear
///     tolerance or more, or for a sphere's arc with a corner past the axis that is
///     that far from it only by being out of the plane;
/// - [`RevolveError::Side`] with `Geometry(ExtentBelowTolerance)` and the
///   distance of that end, for a line along the axis with only one end on it and
///   for a corner on the axis with no edge along it;
/// - [`RevolveError::Side`] with [`ConstructError::Fit`], of the spline's segment, if
///   a p-curve next to a side whose parameter is the angle cannot be brought under the
///   largest tolerance an edge may hold, such as for a gap of that size in a
///   profile made with a looser tolerance. A smaller gap in such a profile can be
///   [`RevolveError::Invalid`];
/// - [`RevolveError::Side`] with `Geometry(ExtentBelowTolerance)` for an edge on
///   the axis whose ends are less than the linear tolerance apart along it (`<`);
/// - [`RevolveError::Layered`] if the body has no IDs left;
/// - [`RevolveError::Invalid`] if the body fails `validate_geometry` with
///   `tolerance`, such as for a profile that was made with a looser one.
///
/// [`RevolveError::ClearOfAxis`] is no longer returned.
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
    let count = profile.holes().len();
    if count > 0 {
        return Err(RevolveError::Holes { count });
    }
    let edges = profile.outer().edges();
    let axis = Axis::new(axis_origin, axis_direction)?;
    let normal = profile.frame().z_axis();
    let mut turn = Turn::new(edges, normal, axis, check_angle(angle)?, tolerance)?;
    let round = if turn.full {
        Some(turn.edges_off_axis()?)
    } else {
        None
    };
    let mut sweeps = Vec::with_capacity(edges.len());
    for (segment, edge) in edges.iter().enumerate() {
        let sweep = turn.sweep(segment, edge);
        let sweep = sweep.map_err(|error| RevolveError::Side { segment, error })?;
        sweeps.push(sweep.ok_or(RevolveError::UnsupportedSide { segment })?);
    }
    turn.check_corners(&sweeps)?;
    turn.by_angle = sweeps.iter().map(Sweep::by_angle).collect();
    turn.pointed = sweeps.iter().map(Sweep::can_be_pointed).collect();
    let mut hole_first = Vec::with_capacity(sweeps.len());
    for sweep in &sweeps {
        hole_first.push(match sweep {
            Sweep::Line(line, Swept::Flat(_)) => Some(turn.runs_outward(line)?),
            _ => None,
        });
    }
    let caps = turn.motion.caps(profile)?;
    let mut segments = Vec::with_capacity(edges.len());
    // The corners whose circle's p-curve on a spline side is fitted, with the bounds.
    let mut rims = Vec::new();
    for (segment, sweep) in sweeps.into_iter().enumerate() {
        let made = match sweep {
            Sweep::Nothing => turn.still(&edges[segment], profile.frame(), &caps[1]),
            Sweep::Line(line, swept) => turn.segment(segment, &line, swept, profile.frame()),
            Sweep::Arc(circle, swept) => turn.arc(circle, swept, profile.frame()),
            Sweep::Spline(curve, on_cap, surface) => {
                let on_cap = turn.drawn_on_cap(segment, &curve, on_cap, profile.frame());
                on_cap.and_then(|on_cap| {
                    let fitted = turn.rims(segment, &surface)?;
                    let mut made = turn.spline(curve, on_cap, surface)?;
                    for (k, rim) in fitted.into_iter().enumerate() {
                        if let Some(rim) = rim {
                            made.uprights[k] = Arc::new(rim.pcurve);
                            rims.push(((segment + k) % edges.len(), rim.bound));
                        }
                    }
                    Ok(made)
                })
            }
        };
        segments.push(made.map_err(|error| RevolveError::Side { segment, error })?);
    }
    let mut built = if let Some(round) = round {
        let poles = turn.poles(&round, &segments)?;
        if let [start, end] = &poles[..]
            && start.segment == end.segment
        {
            build_between_poles(start, end, ids)?
        } else {
            let mut built = build_layered(turn.stack(&round, &segments)?, ids)?;
            // A side that is both caps of the stack makes it a ring.
            if let [first, between @ .., last] = &round[..]
                && first == last
            {
                built = close_to_ring(built, between.len(), segments[*first].seam())?;
            }
            add_poles(finish_full_turn(built, &round, &hole_first)?, &poles)?
        }
    } else {
        let uprights = turn.uprights()?;
        let end_cap = caps[1].clone();
        let geometry = turn
            .motion
            .solid(caps, &segments, |corner, _| Ok(uprights[corner].clone()))?;
        let all: Vec<_> = (0..edges.len()).collect();
        let poles = turn.poles(&all, &segments)?;
        let touching = turn.corners_on_axis()?;
        let built = share_still_edges(build_layered(geometry, ids)?, &segments)?;
        let built = share_staying_corners(built, &segments, &touching, &end_cap)?;
        add_part_poles(built, &poles)?
    };
    // Seen from the end of a part turn the rings go round the profile, and in the
    // stack of a full turn they go round the axis, which is the other way.
    if turn.motion.against_normal != turn.full {
        built.invert()?;
    }
    let built = hold(built, &rims, tolerance)?;
    let checked = built.body().validate_geometry(tolerance);
    checked.map_err(|error| RevolveError::Invalid { error })?;
    Ok(built)
}

/// Stores on the circle of each corner of `rims` the bound of its fit, if that is not
/// inside the linear tolerance.
fn hold(
    built: LayeredBody,
    rims: &[(usize, f64)],
    tolerance: Tolerance,
) -> Result<LayeredBody, LayeredError> {
    let (mut body, report) = built.into_parts();
    for (corner, id) in edges_of(&report, UPRIGHT) {
        for &(_, bound) in rims.iter().filter(|rim| rim.0 == corner) {
            let edge = body.edges().handle(id)?;
            body.set_edge_tolerance(edge, held(bound, tolerance))?;
        }
    }
    Ok(LayeredBody::from_parts(body, report))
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

    /// What is only rounding in the distance of `point` from the axis.
    fn rounding(&self, point: Point3) -> f64 {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let size = (point - origin).length() + (self.origin - origin).length();
        16.0 * f64::EPSILON * size
    }

    /// The points inside the arc where it is nearest to the axis or farthest from it, or
    /// goes along it, if it is in a plane with the axis.
    fn extremes(&self, arc: &Circle) -> Result<Vec<Point3>, GeometryError> {
        let (frame, domain) = (arc.frame(), arc.domain());
        let out = frame.z_axis().cross(self.direction);
        let first = frame.y_axis().dot(out).atan2(frame.x_axis().dot(out));
        let turns = ((domain.start() - first) / FRAC_PI_2).ceil();
        let quarters = (0..4).map(|k| first + (turns + f64::from(k)) * FRAC_PI_2);
        let inside = quarters.filter(|&t| t > domain.start() && t < domain.end());
        inside.map(|t| arc.evaluate(t)).collect()
    }
}

/// A turn that was checked against a profile.
struct Turn<'a> {
    edges: &'a [ProfileEdge],
    axis: Axis,
    /// From 0 to the angle.
    range: ParameterRange,
    full: bool,
    /// The way the profile sets off: a unit vector square to its plane.
    forward: Vector3,
    /// How far from the axis each edge of the profile starts or, if that is farther, the
    /// spline before it ends. The end of a line before it does not count: rounding can put
    /// it at the linear tolerance when the start is under that. The end of an arc counts
    /// if it is at the tolerance by more than rounding, and the start is not.
    radii: Vec<f64>,
    /// Whether each edge sweeps a side whose parameter round the axis is the angle.
    by_angle: Vec<bool>,
    /// Whether each edge sweeps a cone, a sphere or a spline side, which can have a pole.
    pointed: Vec<bool>,
    motion: Motion,
}

impl<'a> Turn<'a> {
    fn new(
        edges: &'a [ProfileEdge],
        normal: Vector3,
        axis: Axis,
        range: ParameterRange,
        tolerance: Tolerance,
    ) -> Result<Self, RevolveError> {
        let (mut radii, mut points) = (Vec::with_capacity(edges.len()), Vec::new());
        for edge in edges {
            let start = edge.curve().evaluate(edge.curve().domain().start())?;
            radii.push(axis.arm(start).1.length());
            points.push(start);
            match edge {
                ProfileEdge::Line { .. } => {}
                ProfileEdge::Circle { curve, .. } => points.extend(axis.extremes(curve)?),
                ProfileEdge::Spline { curve, .. } => points.extend(curve.control_points()),
            }
        }
        for (segment, edge) in edges.iter().enumerate() {
            let radius = &mut radii[(segment + 1) % edges.len()];
            match edge {
                ProfileEdge::Line { .. } => {}
                ProfileEdge::Circle { curve, .. } => {
                    let end = curve.evaluate(curve.domain().end())?;
                    let far = axis.arm(end).1.length();
                    let rounding = axis.rounding(end) + 16.0 * f64::EPSILON * curve.radius();
                    if tolerance.is_zero(*radius) && !tolerance.is_zero(far - rounding) {
                        *radius = far;
                    }
                }
                ProfileEdge::Spline { curve, .. } => {
                    if let Some(&end) = curve.control_points().last() {
                        *radius = radius.max(axis.arm(end).1.length());
                    }
                }
            }
        }
        let mut arms = Vec::with_capacity(points.len());
        let mut farthest = (axis.origin, Vector3::ZERO);
        for point in points {
            let (foot, arm) = axis.arm(point);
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
            edges,
            axis,
            range,
            full,
            forward,
            radii,
            by_angle: Vec::new(),
            pointed: Vec::new(),
            motion: Motion {
                transform: RigidTransform::new(end).compose(&back)?,
                against_normal: forward.dot(normal) < 0.0,
                tolerance,
            },
        })
    }

    /// The edge, or corner, after `segment`.
    fn after(&self, segment: usize) -> usize {
        (segment + 1) % self.edges.len()
    }

    /// Where corner `k` is, which is where the circle that it goes round on starts. An arc
    /// that is drawn on to its sphere starts there but for rounding, which must not put
    /// it on the other side of the linear tolerance from the axis.
    fn corner(&self, k: usize) -> Result<Point3, GeometryError> {
        let curve = self.edges[k].curve();
        curve.evaluate(curve.domain().start())
    }

    fn before(&self, segment: usize) -> usize {
        (segment + self.edges.len() - 1) % self.edges.len()
    }

    /// Whether each end of edge `segment` is on the axis: `<` the linear tolerance
    /// from it.
    fn ends_on_axis(&self, segment: usize) -> [bool; 2] {
        let corners = [segment, self.after(segment)];
        corners.map(|corner| self.motion.tolerance.is_zero(self.radii[corner]))
    }

    /// Whether all of edge `segment` is on the axis. A spline can leave the axis and
    /// come back, so its control points decide, and for an arc its farthest point.
    fn on_axis(&self, segment: usize) -> bool {
        let still = match &self.edges[segment] {
            ProfileEdge::Line { .. } => true,
            ProfileEdge::Circle { curve, .. } => {
                let points = self.axis.extremes(curve);
                points.is_ok_and(|points| points.iter().all(|&point| self.near(point)))
            }
            ProfileEdge::Spline { curve, .. } => {
                curve.control_points().iter().all(|&point| self.near(point))
            }
        };
        still && self.ends_on_axis(segment) == [true, true]
    }

    /// Whether `point` is less than the linear tolerance from the axis (`<`).
    fn near(&self, point: Point3) -> bool {
        let (_, arm) = self.axis.arm(point);
        self.motion.tolerance.is_zero(arm.length())
    }

    /// Whether the line of a flat side starts nearer the axis than it ends. Its own ends
    /// decide: the radius of a corner can be that of a spline that ends across a gap, and
    /// for a flat shorter than twice the gap that is the wrong end.
    fn runs_outward(&self, line: &Line) -> Result<bool, GeometryError> {
        let [start, end] = ends(line);
        let radius = |u: f64| Ok::<_, GeometryError>(self.axis.arm(line.evaluate(u)?).1.length());
        Ok(radius(start)? < radius(end)?)
    }

    /// Whether edge `segment` sweeps a spline side.
    fn is_spline(&self, segment: usize) -> bool {
        matches!(self.edges[segment], ProfileEdge::Spline { .. }) && !self.on_axis(segment)
    }

    /// Whether a corner goes round on a spline. The parameter of a spline side is not
    /// the angle, so the circles at its ends have its parameter instead, and so do
    /// their p-curves on a plane next to it. A side whose parameter is the angle keeps
    /// the circle, and the spline side's p-curve is fitted to it.
    fn by_spline(&self, corner: usize) -> bool {
        let sides = [self.before(corner), corner];
        sides.iter().any(|&side| self.is_spline(side))
            && !sides.iter().any(|&side| self.by_angle[side])
    }

    /// The fitted p-curves on the side of spline edge `segment` of the circles at its
    /// start and at its end, where those are circles.
    fn rims(
        &self,
        segment: usize,
        surface: &NurbsSurface,
    ) -> Result<[Option<Rim>; 2], ConstructError> {
        let along = surface.v_domain();
        let rim = |corner: usize, v: f64| {
            let sides = [self.before(corner), corner];
            // On the axis, where a cone can end, there is no circle.
            if self.motion.tolerance.is_zero(self.radii[corner])
                || !sides.iter().any(|&side| self.by_angle[side])
            {
                return Ok(None);
            }
            let circle = self.circle(self.corner(corner)?)?;
            fit_rim(&circle, surface, v, self.motion.tolerance).map(Some)
        };
        Ok([
            rim(segment, along.start())?,
            rim(self.after(segment), along.end())?,
        ])
    }

    /// The edges that a full turn has a side for, in order from the one that
    /// leaves the axis to the one that comes back to it, which for a spline can be the
    /// same. For a profile clear of the axis they go all the way round it, so that the
    /// first one is there again at the end.
    fn edges_off_axis(&self) -> Result<Vec<usize>, RevolveError> {
        let count = self.edges.len();
        // The edges that leave the axis: from the end of one along it, or not.
        let leaving = |along: bool| {
            (0..count).filter(move |&segment| {
                self.ends_on_axis(segment)[0]
                    && !self.on_axis(segment)
                    && self.on_axis(self.before(segment)) == along
            })
        };
        if let Some(corner) = leaving(false).next() {
            return Err(RevolveError::TouchesAxis { corner });
        }
        let mut leaving = leaving(true);
        let Some(first) = leaving.next() else {
            return Ok((0..count).chain([0]).collect());
        };
        if let Some(segment) = leaving.next() {
            return Err(RevolveError::Cavity { segment });
        }
        let round = (first..first + count).map(|segment| segment % count);
        Ok(round
            .take_while(|&segment| !self.on_axis(segment))
            .collect())
    }

    /// What `edge`, which is edge `segment`, sweeps, or `None` if that is not built.
    fn sweep(&self, segment: usize, edge: &ProfileEdge) -> Result<Option<Sweep>, ConstructError> {
        let Axis { origin, direction } = self.axis;
        let (angle, tolerance) = (self.range.end(), self.motion.tolerance);
        if self.on_axis(segment) {
            return Ok(Some(Sweep::Nothing));
        }
        match edge {
            ProfileEdge::Line { curve: line, .. } => {
                let mut made = revolve_line(line, origin, direction, angle, tolerance)?;
                // The corners decide where a cone has its apex. An end of the line is
                // worked out, and rounding can put it on the other side of the limit.
                let on_axis = self.ends_on_axis(segment);
                if matches!(made.surface, RevolvedSurface::Cone(_)) && on_axis != [false; 2] {
                    let drawn = self.drawn_to_axis(line, on_axis)?;
                    made = revolve_line(&drawn, origin, direction, angle, tolerance)?;
                }
                let at_apex = [made.collapsed.v_start, made.collapsed.v_end];
                let swept = match made.surface {
                    _ if made.deviation >= tolerance.linear() => return Ok(None),
                    RevolvedSurface::Plane(plane) => Swept::Flat(plane),
                    RevolvedSurface::Cylinder(cylinder) => Swept::Round(cylinder),
                    RevolvedSurface::Cone(cone) if at_apex != on_axis => {
                        match self.cone_clear_of_axis(line, &cone)? {
                            Some(cone) => Swept::Slant(cone),
                            None => return Ok(None),
                        }
                    }
                    RevolvedSurface::Cone(cone) => Swept::Slant(cone),
                    _ => return Ok(None),
                };
                Ok(Some(Sweep::Line(*line, swept)))
            }
            ProfileEdge::Spline { curve, pcurve } => {
                let curve = self.spline_drawn_to_axis(segment, curve)?;
                let made = revolve_spline(&curve, origin, direction, angle, tolerance)?;
                let RevolvedSurface::Spline(surface) = made.surface else {
                    return Ok(None);
                };
                Ok(Some(Sweep::Spline(curve, pcurve.clone(), surface)))
            }
            ProfileEdge::Circle { curve: circle, .. } => {
                let made = revolve_circle(circle, origin, direction, angle, tolerance)?;
                match &made.surface {
                    RevolvedSurface::Sphere(sphere) => self.arc_of_sphere(segment, circle, sphere),
                    RevolvedSurface::Torus(torus) if made.deviation < tolerance.linear() => {
                        self.arc_of_torus(segment, circle, torus, &made).map(Some)
                    }
                    _ => Ok(None),
                }
            }
        }
    }

    /// The arc of edge `segment` with its sphere, or `None` if being out of the profile's
    /// plane puts the arc's centre the linear tolerance or more from the axis, or a
    /// corner past a pole. The corners decide where there is a pole, as for a cone.
    ///
    /// If an end goes on to the axis or the sphere is not the circle's own, since that is
    /// about a centre a little off the axis, the arc is drawn on to the sphere, with its
    /// latitude for its angle. An end that is not on the axis stays where it is, but for
    /// how the profile leans across the axis.
    fn arc_of_sphere(
        &self,
        segment: usize,
        circle: &Circle,
        sphere: &Sphere,
    ) -> Result<Option<Sweep>, ConstructError> {
        let tolerance = self.motion.tolerance;
        let frame = sphere.frame();
        let (centre, x, z) = (frame.origin(), frame.x_axis(), frame.z_axis());
        let on_axis = self.ends_on_axis(segment);
        let domain = circle.domain();
        let ends = [
            circle.evaluate(domain.start())?,
            circle.evaluate(domain.end())?,
        ];
        let latitude = |k: usize| {
            let from = ends[k] - centre;
            if on_axis[k] {
                FRAC_PI_2.copysign(from.dot(z))
            } else {
                from.dot(z).atan2(from.dot(x))
            }
        };
        let latitudes = [latitude(0), latitude(1)];
        // Past a pole: a corner past the axis, out of the plane and so clear of it.
        let past = latitudes.iter().any(|v| v.abs() > FRAC_PI_2);
        if past || !self.near(circle.frame().origin()) {
            return Ok(None);
        }
        if on_axis == [false; 2] && sphere.radius() == circle.radius() {
            return Ok(Some(Sweep::Arc(*circle, Round::Ball(*sphere, latitudes))));
        }
        let up = (latitudes[1] - latitudes[0]).signum();
        let (centre, normal) = if on_axis == [false; 2] {
            // In a plane with the arc, which may be a little off the axis.
            let across = frame.y_axis();
            let own = circle.frame();
            let off = (own.origin() - centre).dot(across);
            (centre + across * off, own.z_axis())
        } else {
            (centre, x.cross(z) * up)
        };
        let frame = Frame::new(centre, normal, x, tolerance)?;
        let domain = ParameterRange::new(up * latitudes[0], up * latitudes[1])?;
        let drawn = Circle::new(frame, sphere.radius(), domain, tolerance)?;
        Ok(Some(Sweep::Arc(drawn, Round::Ball(*sphere, latitudes))))
    }

    /// The arc of edge `segment` with its torus, which cannot have an end on the axis.
    fn arc_of_torus(
        &self,
        segment: usize,
        circle: &Circle,
        torus: &Torus,
        made: &Revolution,
    ) -> Result<Sweep, ConstructError> {
        let corners = [segment, self.after(segment)];
        for (corner, on_axis) in corners.into_iter().zip(self.ends_on_axis(segment)) {
            if on_axis {
                let distance = self.radii[corner];
                return Err(GeometryError::TorusReachesAxis { distance }.into());
            }
        }
        let domain = circle.domain();
        let ends = [
            made.map.apply(domain.start(), 0.0)?.1,
            made.map.apply(domain.end(), 0.0)?.1,
        ];
        Ok(Sweep::Arc(*circle, Round::Tube(*torus, ends)))
    }

    /// `cone`, which has an end of `line` for its apex though the corner there is clear
    /// of the axis, made again through both ends of the line as they are. `None` if an
    /// end is not on the profile's side of the axis, since a cone has no negative radius.
    /// It can fail with what [`Cone::new`] refuses.
    fn cone_clear_of_axis(&self, line: &Line, cone: &Cone) -> Result<Option<Cone>, GeometryError> {
        let x = cone.frame().x_axis();
        let [start, end] = ends(line);
        let (foot, arm) = self.axis.arm(line.evaluate(start)?);
        let (far_foot, far_arm) = self.axis.arm(line.evaluate(end)?);
        let (first, last) = (arm.dot(x), far_arm.dot(x));
        if first <= 0.0 || last <= 0.0 {
            return Ok(None);
        }
        let (widening, up) = (last - first, (far_foot - foot).dot(self.axis.direction));
        let sense = if widening * up < 0.0 { -1.0 } else { 1.0 };
        let angle = self.range.end();
        let (u, v) = if sense < 0.0 {
            (ParameterRange::new(-angle, 0.0)?, -up)
        } else {
            (self.range, up)
        };
        let tolerance = self.motion.tolerance;
        let half_angle = widening.abs().atan2(up.abs());
        let frame = Frame::new(foot, self.axis.direction * sense, x, tolerance)?;
        let v = ParameterRange::new(v.min(0.0), v.max(0.0))?;
        Cone::new(frame, first, half_angle, u, v, tolerance).map(Some)
    }

    /// The spline of edge `segment` with each end that is on the axis put there exactly,
    /// and with it the control points next to it that are on the axis too. Together they
    /// are at most as many as the degree. One more and a whole piece of the curve would be
    /// on the axis.
    ///
    /// Refuses the spline if any other control point is less than the linear tolerance
    /// from the axis (`<`), measured in the profile's plane. If none is, the curve gets
    /// that far from the axis once after such an end and stays there until the other: it
    /// crosses that distance no more often than its control polygon does.
    fn spline_drawn_to_axis(
        &self,
        segment: usize,
        curve: &NurbsCurve,
    ) -> Result<NurbsCurve, ConstructError> {
        let mut points = curve.control_points().to_vec();
        let mut drawn = vec![false; points.len()];
        for (reversed, on_axis) in [false, true].into_iter().zip(self.ends_on_axis(segment)) {
            for k in 0..curve.degree() {
                let at = if reversed { points.len() - 1 - k } else { k };
                if !on_axis || k > 0 && !self.near(points[at]) {
                    break;
                }
                drawn[at] = true;
            }
        }
        let out = self.forward.cross(self.axis.direction);
        let mut extent = f64::INFINITY;
        for (point, drawn) in points.iter_mut().zip(drawn) {
            let (foot, arm) = self.axis.arm(*point);
            if drawn {
                *point = foot;
            } else {
                extent = extent.min(arm.dot(out).abs());
            }
        }
        if self.motion.tolerance.is_zero(extent) {
            return Err(GeometryError::ExtentBelowTolerance { extent }.into());
        }
        let (knots, weights) = (curve.knots().clone(), curve.weights().to_vec());
        Ok(NurbsCurve::new(knots, points, weights)?)
    }

    /// The p-curve on the plane of `frame` of edge `segment`, which is `drawn`, with
    /// the control points that [`Turn::spline_drawn_to_axis`] moved. Left behind, an
    /// end can be the linear tolerance from the p-curve next to it on a cap, by
    /// rounding.
    fn drawn_on_cap(
        &self,
        segment: usize,
        drawn: &NurbsCurve,
        on_cap: NurbsCurve2,
        frame: &Frame,
    ) -> Result<NurbsCurve2, ConstructError> {
        let ProfileEdge::Spline { curve, .. } = &self.edges[segment] else {
            return Ok(on_cap);
        };
        let moved = curve.control_points().iter().zip(drawn.control_points());
        let points = on_cap.control_points().iter().zip(moved);
        let points = points.map(|(&point, (before, &after))| {
            if *before == after {
                return point;
            }
            let from = after - frame.origin();
            Point2::new(from.dot(frame.x_axis()), from.dot(frame.y_axis()))
        });
        let (knots, weights) = (on_cap.knots().clone(), on_cap.weights().to_vec());
        Ok(NurbsCurve2::new(knots, points.collect(), weights)?)
    }

    /// Refuses a wall with one end on the axis, and a corner there between two walls or
    /// flats that is on no edge along it. A spline, a cone or a sphere has a pole there
    /// instead. A wall that starts on the axis is refused before this, for its radius or
    /// for how far it is from its line, so the side at fault is the wall that ends there
    /// or, without one, the edge that starts there.
    fn check_corners(&self, sweeps: &[Sweep]) -> Result<(), RevolveError> {
        for (corner, &extent) in self.radii.iter().enumerate() {
            if !self.motion.tolerance.is_zero(extent) {
                continue;
            }
            let before = self.before(corner);
            let segment = match (&sweeps[before], &sweeps[corner]) {
                (Sweep::Line(_, Swept::Round(_)), _) => before,
                (Sweep::Nothing, _) | (_, Sweep::Nothing) => continue,
                (one, other) if one.can_be_pointed() || other.can_be_pointed() => continue,
                _ => corner,
            };
            return Err(RevolveError::Side {
                segment,
                error: GeometryError::ExtentBelowTolerance { extent }.into(),
            });
        }
        Ok(())
    }

    /// The ends on the axis of the spline, cone and sphere sides of edges `round`.
    fn poles<'s>(
        &self,
        round: &[usize],
        segments: &'s [Segment],
    ) -> Result<Vec<Pole<'s>>, GeometryError> {
        let mut poles = Vec::new();
        for &segment in round.iter().filter(|&&segment| self.pointed[segment]) {
            let side = &segments[segment];
            let seam = &side.curves[0];
            let corners = [segment, self.after(segment)];
            let ends = [seam.domain().start(), seam.domain().end()];
            for (k, on_axis) in self.ends_on_axis(segment).into_iter().enumerate() {
                if on_axis {
                    poles.push(Pole {
                        segment,
                        side,
                        at_start: k == 0,
                        corner: corners[k],
                        other: corners[1 - k],
                        position: seam.evaluate(ends[k])?,
                    });
                }
            }
        }
        Ok(poles)
    }

    /// An edge of the profile that is on the axis, as a line between its ends there. It
    /// has the end cap for its side.
    fn still(
        &self,
        edge: &ProfileEdge,
        frame: &Frame,
        end_cap: &LayeredSurface,
    ) -> Result<Segment, ConstructError> {
        let (curve, domain) = (edge.curve(), edge.curve().domain());
        let foot = |t| curve.evaluate(t).map(|point| self.axis.arm(point).0);
        let (start, end) = (foot(domain.start())?, foot(domain.end())?);
        let line = Line::between(start, end, self.motion.tolerance)?;
        let on_cap: SharedCurve2 = Arc::new(on_plane(&line, frame)?);
        Ok(Segment {
            curves: self.motion.ends(line)?,
            on_side: [on_cap.clone(), on_cap.clone()],
            uprights: [on_cap.clone(), on_cap.clone()],
            on_cap,
            side: end_cap.clone(),
            still: true,
        })
    }

    /// Edge `segment` of the profile, which is `line` on the plane of `frame`, with
    /// what it sweeps.
    fn segment(
        &self,
        segment: usize,
        line: &Line,
        surface: Swept,
        frame: &Frame,
    ) -> Result<Segment, ConstructError> {
        let line = self.drawn_to_axis(line, self.ends_on_axis(segment))?;
        let side = match surface {
            Swept::Flat(plane) => self.flat(segment, &line, &plane)?,
            Swept::Round(cylinder) => self.round(&line, &cylinder)?,
            Swept::Slant(cone) => self.slant(&line, &cone)?,
        };
        Ok(Segment {
            curves: self.motion.ends(line)?,
            on_cap: Arc::new(on_plane(&line, frame)?),
            on_side: side.across,
            uprights: side.arcs,
            side: side.surface,
            still: false,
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
    fn flat(&self, segment: usize, line: &Line, plane: &Plane) -> Result<Side, ConstructError> {
        let frame = *plane.frame();
        let near = on_plane(line, &frame)?;
        let (sin, cos) = self.range.end().sin_cos();
        let turned = |u: f64, v: f64| (u * cos - v * sin, u * sin + v * cos);
        let (from, along) = (near.origin(), near.velocity());
        let (u, v) = turned(along.u, along.v);
        let far = straight(turned(from.u, from.v), Vector2::new(u, v), line.domain())?;
        let arc = |t, corner| -> Result<SharedCurve2, ConstructError> {
            let tolerance = self.motion.tolerance;
            if tolerance.is_zero(self.radii[corner]) {
                // A corner that stays where it is has no arc: any curve will do.
                return Ok(Arc::new(near));
            }
            if self.by_spline(corner) {
                let circle = self.circle(line.evaluate(t)?)?;
                let (_, arc) = NurbsCurve::from_circle_on_plane(&circle, &frame, tolerance)?;
                return Ok(Arc::new(arc));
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
            arcs: [arc(start, segment)?, arc(end, self.after(segment))?],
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

    /// On a cone about the axis, whose `u` is the angle of the turn, or its negative.
    fn slant(&self, line: &Line, cone: &Cone) -> Result<Side, GeometryError> {
        let frame = *cone.frame();
        let sense = frame.z_axis().dot(self.axis.direction).signum();
        let [start, end] = ends(line);
        // As in `revolve_line`: next to a quarter turn the radius gives `v`.
        let v_at = |t| -> Result<f64, GeometryError> {
            let point = line.evaluate(t)?;
            Ok(if cone.half_angle() > FRAC_PI_4 {
                // In the profile's plane: the line may be a little out of it.
                let radius = self.axis.arm(point).1.dot(frame.x_axis());
                (radius - cone.radius()) / cone.half_angle().tan()
            } else {
                (point - frame.origin()).dot(frame.z_axis())
            })
        };
        let height = v_at(start)?;
        let rise = (v_at(end)? - height) / (end - start);
        let across = |u| {
            let from = (u, height - rise * start);
            straight(from, Vector2::new(0.0, rise), line.domain())
        };
        let near = across(0.0)?;
        let [first, last] = [near.evaluate(start)?.v, near.evaluate(end)?.v];
        let arc = |v| straight((0.0, v), Vector2::new(sense, 0.0), self.range);
        // As for a cylinder, the cone is made again to hold the p-curve.
        let cone = Cone::new(
            frame,
            cone.radius(),
            cone.half_angle(),
            cone.u_domain(),
            ParameterRange::new(first.min(last), first.max(last))?,
            self.motion.tolerance,
        )?;
        let (sin, cos) = cone.half_angle().sin_cos();
        let normal = frame.x_axis() * cos - frame.z_axis() * sin;
        Ok(Side {
            arcs: [arc(first)?, arc(last)?],
            across: [near, across(sense * self.range.end())?],
            surface: self.facing(cone, normal, line),
        })
    }

    /// The arc `circle` of the profile, with its sphere or torus. The `u` of both is the
    /// angle of the turn, and `v` goes from one end of the arc to the other.
    fn arc(&self, circle: Circle, round: Round, frame: &Frame) -> Result<Segment, ConstructError> {
        let (Round::Ball(_, ends) | Round::Tube(_, ends)) = round;
        let domain = circle.domain();
        let mut rise = (ends[1] - ends[0]) / domain.length();
        let mut trim = f64::EPSILON;
        let (across, v) = loop {
            let across = |u| {
                let from = (u, ends[0] - rise * domain.start());
                straight(from, Vector2::new(0.0, rise), domain)
            };
            let near = across(0.0)?;
            let v = [domain.start(), domain.end()].map(|t| near.evaluate(t).map(|p| p.v));
            let [first, last] = v;
            let v = [first?, last?];
            // Rounding can make the turn of a whole circle longer than one.
            if v[0].max(v[1]) <= v[0].min(v[1]) + TAU {
                break ([near, across(self.range.end())?], v);
            }
            rise *= 1.0 - trim;
            trim *= 2.0;
        };
        // As for a cylinder, the surface is made again to hold the p-curve.
        let along = ParameterRange::new(v[0].min(v[1]), v[0].max(v[1]))?;
        let tolerance = self.motion.tolerance;
        // The normal of both is away from the arc's centre, so it is out of the solid if
        // the arc goes the way of the latitude.
        let inwards = rise < 0.0;
        let side = match round {
            Round::Ball(of, _) => {
                let sphere = Sphere::new(*of.frame(), of.radius(), self.range, along, tolerance)?;
                LayeredSurface::new(Arc::new(sphere), inwards)
            }
            Round::Tube(of, _) => {
                let (ring, tube) = (of.major_radius(), of.minor_radius());
                let torus = Torus::new(*of.frame(), ring, tube, self.range, along, tolerance)?;
                LayeredSurface::new(Arc::new(torus), inwards)
            }
        };
        let arc = |v| straight((0.0, v), Vector2::new(1.0, 0.0), self.range);
        Ok(Segment {
            curves: self.motion.ends(circle)?,
            on_cap: Arc::new(circle_on_plane(&circle, frame)?),
            on_side: across,
            uprights: [arc(v[0])?, arc(v[1])?],
            side,
            still: false,
        })
    }

    /// The segment of a spline, whose surface has the parameter of the circles for its
    /// `u` and that of the edge for its `v`.
    fn spline(
        &self,
        curve: NurbsCurve,
        on_cap: NurbsCurve2,
        surface: NurbsSurface,
    ) -> Result<Segment, ConstructError> {
        let (round, along) = (surface.u_domain(), curve.domain());
        let arc = |v| straight((0.0, v), Vector2::new(1.0, 0.0), round);
        let across = |u| straight((u, 0.0), Vector2::new(0.0, 1.0), along);
        Ok(Segment {
            curves: self.motion.ends(curve)?,
            on_cap: Arc::new(on_cap),
            on_side: [across(round.start())?, across(round.end())?],
            uprights: [arc(along.start())?, arc(along.end())?],
            // Its normal is the way round crossed with the edge, and out is the edge
            // crossed with the way round.
            side: LayeredSurface::new(Arc::new(surface), false),
            still: false,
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
    /// each of the others the side of one layer, whose seam it is. For a ring the
    /// caps are on one surface, that of the side which is still to be closed.
    fn stack(
        &self,
        round: &[usize],
        segments: &[Segment],
    ) -> Result<LayeredGeometry, ConstructError> {
        let edges: Vec<&Segment> = round.iter().map(|&segment| &segments[segment]).collect();
        // Between edge `k` and the next.
        let ring = |k: usize| -> Result<LayeredRing, ConstructError> {
            let (before, after) = (edges[k], edges[k + 1]);
            let corner = self.corner(round[k + 1])?;
            let circle = self.circle(corner)?;
            let circle = EdgeGeometry {
                curve: if self.by_spline(round[k + 1]) {
                    Arc::new(NurbsCurve::from_circle(&circle)?)
                } else {
                    Arc::new(circle)
                },
                along: after.uprights[0].clone(),
                against: before.uprights[1].clone(),
            };
            Ok(LayeredRing::new(vec![corner], vec![circle]))
        };
        let last = edges.len() - 1;
        let layer = |k: usize| {
            let side = edges[k].side.turned_over();
            let sides = LayeredSides::new(vec![edges[k].seam()], vec![side]);
            Ok((sides, ring(k)?))
        };
        let layers: Result<_, ConstructError> = (1..last).map(layer).collect();
        let caps = [edges[0], edges[last]].map(|edge| edge.side.turned_over());
        Ok(LayeredGeometry::stack(ring(0)?, layers?, caps))
    }

    /// The path of each corner of the profile, or `None` if it is on the axis.
    fn uprights(&self) -> Result<Vec<Option<SharedCurve>>, ConstructError> {
        let upright = |corner: usize| {
            let at = self.corner(corner)?;
            if self.near(at) {
                return Ok(None);
            }
            let circle = self.circle(at)?;
            let upright: SharedCurve = if self.by_spline(corner) {
                Arc::new(NurbsCurve::from_circle(&circle)?)
            } else {
                Arc::new(circle)
            };
            Ok(Some(upright))
        };
        (0..self.edges.len()).map(upright).collect()
    }

    /// Whether each corner of the profile stays where it is.
    fn corners_on_axis(&self) -> Result<Vec<bool>, GeometryError> {
        let near = |k| self.corner(k).map(|at| self.near(at));
        (0..self.edges.len()).map(near).collect()
    }

    /// The way of a corner of the profile round the axis.
    fn circle(&self, corner: Point3) -> Result<Circle, GeometryError> {
        let tolerance = self.motion.tolerance;
        let (foot, arm) = self.axis.arm(corner);
        let frame = Frame::new(foot, self.axis.direction, arm, tolerance)?;
        Circle::new(frame, arm.length(), self.range, tolerance)
    }
}

/// An edge of the profile with what it sweeps.
enum Sweep {
    /// The edge is on the axis.
    Nothing,
    Line(Line, Swept),
    Arc(Circle, Round),
    /// The edge, its p-curve on the profile's plane, and the surface.
    Spline(NurbsCurve, NurbsCurve2, NurbsSurface),
}

impl Sweep {
    /// Whether its parameter round the axis is the angle.
    fn by_angle(&self) -> bool {
        matches!(
            self,
            Self::Line(_, Swept::Round(_) | Swept::Slant(_)) | Self::Arc(..)
        )
    }

    /// Whether it has a pole where it ends on the axis.
    fn can_be_pointed(&self) -> bool {
        matches!(
            self,
            Self::Line(_, Swept::Slant(_)) | Self::Arc(_, Round::Ball(..)) | Self::Spline(..)
        )
    }
}

/// What an arc of the profile sweeps, with the `v` of its start and of its end.
enum Round {
    Ball(Sphere, [f64; 2]),
    Tube(Torus, [f64; 2]),
}

/// What a line of the profile sweeps.
enum Swept {
    Flat(Plane),
    Round(Cylinder),
    Slant(Cone),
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

/// The p-curve of `circle` on the plane of `frame`, which it is in.
fn circle_on_plane(circle: &Circle, frame: &Frame) -> Result<Circle2, GeometryError> {
    let on = |v: Vector3| Vector2::new(v.dot(frame.x_axis()), v.dot(frame.y_axis()));
    let axes = circle.frame();
    let centre = on(axes.origin() - frame.origin());
    let winding = if axes.z_axis().dot(frame.z_axis()) > 0.0 {
        Winding::CounterClockwise
    } else {
        Winding::Clockwise
    };
    Circle2::new(
        Point2::new(centre.u, centre.v),
        on(axes.x_axis()).normalized()? * circle.radius(),
        winding,
        circle.domain(),
    )
}

fn ends(line: &Line) -> [f64; 2] {
    [line.domain().start(), line.domain().end()]
}

#[cfg(test)]
mod tests {
    use super::*;
    use construct::ProfileCurve;

    /// The bound of a rim is stored on the circle of its corner, and on no other edge
    /// round the axis, from the linear tolerance on.
    #[test]
    fn a_bound_is_stored_on_the_circle_of_its_corner_from_the_linear_tolerance_on() {
        let tolerance = Tolerance::default();
        let corners = [(1.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0)];
        let corners = corners.map(|(x, y)| Point3::new(x, y, 0.0));
        let sides = (0..4).map(|i| {
            let side = Line::between(corners[i], corners[(i + 1) % 4], tolerance);
            ProfileCurve::Line(side.unwrap())
        });
        let angular = tolerance.angular();
        let profile = Profile::new(sides.collect(), Vec::new(), angular, tolerance).unwrap();
        let limit = tolerance.linear();
        for (bound, stored) in [
            (limit.next_down(), None),
            (limit, Some(limit.next_up())),
            (limit.next_up(), Some(limit.next_up().next_up())),
        ] {
            let built = revolve_solid(
                &profile,
                Point3::new(0.0, 0.0, 0.0),
                Vector3::new(0.0, 1.0, 0.0),
                1.0,
                tolerance,
                IdSource::new(),
            );
            let held = hold(built.unwrap(), &[(2, bound)], tolerance).unwrap();
            let (body, report) = held.into_parts();
            let found: Vec<_> = edges_of(&report, UPRIGHT).into_iter().collect();
            assert_eq!(found.len(), 4);
            for (corner, id) in found {
                let edge = body.edges().get(body.edges().handle(id).unwrap());
                let expected = stored.filter(|_| corner == 2);
                assert_eq!(edge.unwrap().tolerance(), expected, "{bound:e} {corner}");
            }
        }
    }
}
