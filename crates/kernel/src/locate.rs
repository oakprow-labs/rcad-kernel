//! Where a point is with respect to a face.
//!
//! The point is first measured against the boundary in space, then, if it is
//! clear of it, placed in the face's `(u, v)` by counting the crossings of a
//! ray with the loops.

mod pairs;

use geometry::{
    Circle, Circle2, Cone, Curve, Curve2, Cylinder, Ellipse, Ellipse2, GeometryError, Line,
    ParameterRange, Plane, Point2, Point3, Sphere, Surface, Torus,
};
use numeric::{Sign, Tolerance, coincident, orient2d};
use nurbs::{MAX_DEGREE, NurbsCurve, NurbsCurve2, NurbsSurface};
use pairs::any_meet;
use std::f64::consts::{PI, TAU};
use std::fmt;
use topology::{Body, Edge, Face, HalfEdge, Handle, LoopBoundary, TopologyError, Vertex};

/// Where a point is with respect to a face.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum PointInFace {
    /// On the face, clear of its boundary.
    Inside,
    /// Not on the face, and clear of its boundary.
    Outside,
    /// Within the tolerance of an edge of the face, and of no vertex.
    OnEdge(Handle<Edge>),
    /// Within the tolerance of a vertex of the face.
    OnVertex(Handle<Vertex>),
}

/// Why a point could not be placed.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum LocateError {
    /// The point has a coordinate that is NaN or infinite.
    NonFinitePoint,
    /// A handle is stale.
    Topology(TopologyError),
    /// A shape could not be evaluated.
    Geometry(GeometryError),
    /// The face is on a surface other than a plane, a cylinder, a cone, a
    /// sphere, a torus or a [`NurbsSurface`], the ones whose nearest point is
    /// known.
    UnsupportedSurface,
    /// An edge is on a curve other than a line, a circle, an ellipse or a
    /// [`NurbsCurve`], the ones whose nearest point is known.
    UnsupportedCurve,
}

impl fmt::Display for LocateError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NonFinitePoint => write!(f, "the point is not finite"),
            Self::Topology(e) => e.fmt(f),
            Self::Geometry(e) => e.fmt(f),
            Self::UnsupportedSurface => write!(
                f,
                "the face is not on a plane, a cylinder, a cone, a sphere, a torus or a spline"
            ),
            Self::UnsupportedCurve => {
                write!(
                    f,
                    "an edge is not on a line, a circle, an ellipse or a spline"
                )
            }
        }
    }
}

impl std::error::Error for LocateError {}

impl From<TopologyError> for LocateError {
    fn from(e: TopologyError) -> Self {
        Self::Topology(e)
    }
}

impl From<GeometryError> for LocateError {
    fn from(e: GeometryError) -> Self {
        Self::Geometry(e)
    }
}

/// Where `point` is with respect to `face` of `body`.
///
/// The point is `OnVertex` if it is strictly closer than the tolerance to a
/// vertex of the face, else `OnEdge` if strictly closer than the tolerance to
/// an edge of one of its loops, whatever side of the face it is on. Exactly at
/// the tolerance is apart, as in [`numeric::coincident`], and that is decided
/// exactly for the point and the foot it is measured to. A vertex or an edge
/// with a stored tolerance counts at the session's `tolerance` widened to it,
/// and the nearer of several that the point is within is returned.
///
/// Otherwise it is `Inside` if the point is on the surface (strictly closer to
/// it than the tolerance) and in the region the loops bound, and `Outside` if
/// it is not: off the surface, or in a hole, or beside the face.
///
/// Distances are in space, in millimetres, since `(u, v)` has mixed units.
/// The region is found in `(u, v)` by counting how many times a ray from the
/// point crosses the loops: odd is inside, so the outer loop and the holes
/// need no orientation. Where the p-curves at a corner do not quite meet, the
/// step from one to the other counts as a part of the loop, so a ray that
/// passes between their ends is counted right. Each crossing of a straight
/// p-curve is decided exactly. A curved p-curve is replaced by a polyline that
/// stays within half the tolerance of it, judged at its midpoint and quarter
/// points. Next to the point the pieces are halved further, until it is clear of
/// them or they are within a millionth of that half of the curve, so that it is
/// placed against the p-curve itself. A piece of a circle, an ellipse or a
/// spline that the point is clear of is not halved at all.
///
/// The face must be on a [`Plane`], a [`Cylinder`], a [`Cone`], a [`Sphere`], a
/// [`Torus`] or a [`NurbsSurface`] and its edges on a [`Line`], a [`Circle`],
/// an [`Ellipse`] or a [`NurbsCurve`]; otherwise the error says which is not.
/// A point at the centre of a circular edge is not an error, nor is one with two
/// places of an elliptic edge as near. Places of a spline edge within the
/// tolerance of one distance, as from the middle of a fitted rim, are told apart
/// by their exact distances; only ones at exactly one distance that halving the
/// spline six times does not part are an error. A point where the
/// surface has no single nearest point (on the axis of a cylinder, cone or
/// sphere, at the centre of a sphere, on the circle that the tube of a torus
/// follows, or the same on a spline surface) or whose nearest point is where a
/// spline surface has no normal (a pole or a collapsed side) is `Outside` unless
/// a vertex or an edge is near it, so a point at the apex of a cone or the pole
/// of a sphere is on the face only as a vertex of it. A loop with a marker is
/// closed straight across the collapsed side, from the end of one p-curve to the
/// start of the next. A collapsed side without its marker may not be. A foot on
/// the seam of a closed spline surface is given at the start of the domain, as
/// for the analytic surfaces.
///
/// Each call measures the whole boundary; for many points on one face, the
/// cost is a pass over its edges each time.
pub fn locate_in_face(
    body: &Body,
    face: Handle<Face>,
    point: Point3,
    tolerance: Tolerance,
) -> Result<PointInFace, LocateError> {
    if !point.is_finite() {
        return Err(LocateError::NonFinitePoint);
    }
    let surface = body.faces().get(face)?.surface();
    locate_within(body, surface, &boundary_of(body, face)?, point, tolerance)
}

/// Where a finite point is with respect to the part of `surface` that
/// `boundary` bounds, as [`locate_in_face`] has it.
pub(crate) fn locate_within(
    body: &Body,
    surface: &(dyn Surface + Send + Sync),
    boundary: &Boundary,
    point: Point3,
    tolerance: Tolerance,
) -> Result<PointInFace, LocateError> {
    if let Some(found) = near_boundary(body, boundary, point, tolerance)? {
        return Ok(found);
    }
    let Some((u, v, speed)) = foot_on_surface(surface, point, tolerance)? else {
        return Ok(PointInFace::Outside);
    };
    if apart(point, surface.evaluate(u, v)?, tolerance)? {
        return Ok(PointInFace::Outside);
    }
    let deviation = uv_deviation(tolerance, speed);
    let at = Point2::new(u, v);
    let fineness = Fineness::about(at, deviation);
    let segments = segments_of(body, surface, &boundary.halfedges, fineness)?;
    if crosses_oddly(&segments, at)? {
        Ok(PointInFace::Inside)
    } else {
        Ok(PointInFace::Outside)
    }
}

/// Where the surface is nearest to `point`, as `(u, v, speed)`, with `speed`
/// the most that a step in `(u, v)` over the whole domain moves in space per
/// unit. `None` where the nearest point is not unique (on the axis of a
/// cylinder, cone or sphere, at the centre of a sphere, on the circle that the
/// tube of a torus follows): the point is then as far from the surface as the
/// radius that its ring of nearest points has, so it is not on it. Also `None`
/// where a spline's nearest point has no normal, at a pole or a collapsed
/// side: that point is a vertex of the face if it is on it at all, and is
/// found as one before this.
fn foot_on_surface(
    surface: &(dyn Surface + Send + Sync),
    point: Point3,
    tolerance: Tolerance,
) -> Result<Option<(f64, f64, f64)>, LocateError> {
    let any = surface.as_any();
    let found = if let Some(plane) = any.downcast_ref::<Plane>() {
        let foot = plane.nearest_point(point)?;
        Ok((foot, 1.0))
    } else if let Some(cylinder) = any.downcast_ref::<Cylinder>() {
        cylinder
            .nearest_point(point, tolerance)
            .map(|foot| (foot, cylinder.radius().max(1.0)))
    } else if let Some(cone) = any.downcast_ref::<Cone>() {
        let reach = cone
            .radius_at(cone.v_domain().start())?
            .max(cone.radius_at(cone.v_domain().end())?);
        let climb = cone.half_angle().cos().recip();
        cone.nearest_point(point, tolerance)
            .map(|foot| (foot, reach.max(climb)))
    } else if let Some(sphere) = any.downcast_ref::<Sphere>() {
        sphere
            .nearest_point(point, tolerance)
            .map(|foot| (foot, sphere.radius()))
    } else if let Some(torus) = any.downcast_ref::<Torus>() {
        torus
            .nearest_point(point, tolerance)
            .map(|foot| (foot, torus.major_radius() + torus.minor_radius()))
    } else if let Some(spline) = any.downcast_ref::<NurbsSurface>() {
        spline
            .nearest_point(point, tolerance)
            .map(|foot| (foot, crate::locate_spline::speed(spline)))
    } else {
        return Err(LocateError::UnsupportedSurface);
    };
    match found {
        Ok((foot, speed)) => Ok(Some((foot.u, foot.v, speed))),
        Err(GeometryError::AmbiguousNearest { .. } | GeometryError::UndefinedNormal { .. }) => {
            Ok(None)
        }
        Err(e) => Err(e.into()),
    }
}

/// How far a p-curve may be from its polyline in `(u, v)`: half the
/// tolerance in space. A step of `d` in `(u, v)` is at most `speed * d` in
/// space, with `speed` the larger of the surface's speeds along `u` and `v`.
fn uv_deviation(tolerance: Tolerance, speed: f64) -> f64 {
    0.5 * tolerance.linear() / speed
}

/// What bounds a face: the halfedges of its loops, and the vertex of a loop
/// that has no edges.
pub(crate) struct Boundary {
    pub(crate) halfedges: Vec<Handle<HalfEdge>>,
    pub(crate) lone: Vec<Handle<Vertex>>,
}

pub(crate) fn boundary_of(body: &Body, face: Handle<Face>) -> Result<Boundary, TopologyError> {
    let face = body.faces().get(face)?;
    let mut found = Boundary {
        halfedges: Vec::new(),
        lone: Vec::new(),
    };
    for bound in std::iter::once(face.outer_loop()).chain(face.inner_loops().iter().copied()) {
        match body.loops().get(bound)?.boundary() {
            LoopBoundary::Vertex(vertex) => found.lone.push(vertex),
            LoopBoundary::HalfEdges(first) => {
                let mut at = first;
                loop {
                    found.halfedges.push(at);
                    at = body.halfedges().get(at)?.next();
                    if at == first {
                        break;
                    }
                }
            }
        }
    }
    Ok(found)
}

/// Whether `a` and `b` are not strictly closer than the tolerance.
fn apart(a: Point3, b: Point3, tolerance: Tolerance) -> Result<bool, LocateError> {
    coincident([a.x, a.y, a.z], [b.x, b.y, b.z], tolerance)
        .map(|near| !near)
        .ok_or(LocateError::Geometry(GeometryError::Overflow))
}

/// The session's tolerance, widened to an entity's stored value.
pub(crate) fn widened(session: Tolerance, stored: Option<f64>) -> Result<Tolerance, LocateError> {
    match stored {
        None => Ok(session),
        Some(x) => session
            .with_linear_at_least(x)
            .map_err(|_| LocateError::Geometry(GeometryError::Overflow)),
    }
}

fn gap_squared(a: Point3, b: Point3) -> f64 {
    let d = a - b;
    d.dot(d)
}

/// The vertex, else the edge, of the face that `point` is strictly within the
/// tolerance of; of several, the nearest.
pub(crate) fn near_boundary(
    body: &Body,
    boundary: &Boundary,
    point: Point3,
    tolerance: Tolerance,
) -> Result<Option<PointInFace>, LocateError> {
    let mut vertex: Option<(f64, Handle<Vertex>)> = None;
    let mut edge: Option<(f64, Handle<Edge>)> = None;
    let mut near_vertex = |handle: Handle<Vertex>| -> Result<(), LocateError> {
        let corner = body.vertices().get(handle)?;
        let reach = widened(tolerance, corner.tolerance())?;
        if !apart(point, corner.position(), reach)? {
            let gap = gap_squared(point, corner.position());
            if vertex.is_none_or(|(best, _)| gap < best) {
                vertex = Some((gap, handle));
            }
        }
        Ok(())
    };
    for &lone in &boundary.lone {
        near_vertex(lone)?;
    }
    for &handle in &boundary.halfedges {
        let halfedge = body.halfedges().get(handle)?;
        near_vertex(halfedge.origin())?;
        let side = body.edges().get(halfedge.edge())?;
        let reach = widened(tolerance, side.tolerance())?;
        let foot = foot_on(side.curve(), point, tolerance)?;
        if !apart(point, foot, reach)? {
            let gap = gap_squared(point, foot);
            if edge.is_none_or(|(best, _)| gap < best) {
                edge = Some((gap, halfedge.edge()));
            }
        }
    }
    Ok(match (vertex, edge) {
        (Some((_, v)), _) => Some(PointInFace::OnVertex(v)),
        (None, Some((_, e))) => Some(PointInFace::OnEdge(e)),
        (None, None) => None,
    })
}

/// The point of the curve nearest to `point`.
///
/// Where every point of a circle is as near, at its centre, the start serves,
/// and where two places of an ellipse are as near, either of them. Feet of a
/// spline that are within the tolerance of one distance, such as all those of a
/// fitted rim from its middle, are told apart by their exact distances.
pub(crate) fn foot_on(
    curve: &(dyn Curve + Send + Sync),
    point: Point3,
    tolerance: Tolerance,
) -> Result<Point3, LocateError> {
    if let Some(spline) = curve.as_any().downcast_ref::<NurbsCurve>() {
        return match crate::locate_spline::foot_on_curve(spline, point, tolerance) {
            Err(GeometryError::AmbiguousNearest { .. }) => {
                let exact = exactly(tolerance)?;
                Ok(crate::locate_spline::foot_on_curve(spline, point, exact)?)
            }
            found => Ok(found?),
        };
    }
    Ok(curve.evaluate(parameter_on(curve, point, tolerance)?)?)
}

/// `tolerance` with almost no length, at which only feet at exactly one
/// distance are a tie.
fn exactly(tolerance: Tolerance) -> Result<Tolerance, LocateError> {
    Tolerance::new(f64::MIN_POSITIVE, tolerance.angular())
        .map_err(|_| LocateError::Geometry(GeometryError::Overflow))
}

/// The parameter of the point of the curve nearest to `point`, as [`foot_on`]
/// has it. Two feet of a spline at the same distance are an error here.
pub(crate) fn parameter_on(
    curve: &(dyn Curve + Send + Sync),
    point: Point3,
    tolerance: Tolerance,
) -> Result<f64, LocateError> {
    let any = curve.as_any();
    let exact = exactly(tolerance)?;
    if let Some(line) = any.downcast_ref::<Line>() {
        Ok(line.nearest_point(point)?.parameter)
    } else if let Some(circle) = any.downcast_ref::<Circle>() {
        match circle.nearest_point(point, tolerance) {
            Ok(found) => Ok(found.parameter),
            Err(GeometryError::AmbiguousNearest { .. }) => {
                match circle.nearest_point(point, exact) {
                    Ok(found) => Ok(found.parameter),
                    Err(GeometryError::AmbiguousNearest { .. }) => Ok(circle.domain().start()),
                    Err(e) => Err(e.into()),
                }
            }
            Err(e) => Err(e.into()),
        }
    } else if let Some(ellipse) = any.downcast_ref::<Ellipse>() {
        match ellipse.nearest_point(point, tolerance) {
            Ok(found) => Ok(found.parameter),
            Err(GeometryError::AmbiguousNearest { .. }) => {
                match ellipse.nearest_point(point, exact) {
                    Ok(found) => Ok(found.parameter),
                    Err(GeometryError::AmbiguousNearest { .. }) => either_foot(ellipse, point),
                    Err(e) => Err(e.into()),
                }
            }
            Err(e) => Err(e.into()),
        }
    } else if let Some(spline) = any.downcast_ref::<NurbsCurve>() {
        Ok(spline.nearest_point(point, tolerance)?.parameter)
    } else {
        Err(LocateError::UnsupportedCurve)
    }
}

/// The parameter of one of the two places of an ellipse that are as near to
/// `point`, which is then in the plane that halves the ellipse along its longer
/// axis, or on the line through its centre square to its plane.
fn either_foot(ellipse: &Ellipse, point: Point3) -> Result<f64, LocateError> {
    let (frame, domain) = (ellipse.frame(), ellipse.domain());
    let (a, b) = (ellipse.x_radius(), ellipse.y_radius());
    let from = point - frame.origin();
    // Where the distance stops changing off the longer axis: the two places
    // mirror each other in it.
    let feet = if a > b {
        let along = a * from.dot(frame.x_axis()) / ((a - b) * (a + b));
        let u = along.clamp(-1.0, 1.0).acos();
        [u, -u]
    } else if b > a {
        let along = b * from.dot(frame.y_axis()) / ((b - a) * (b + a));
        let u = along.clamp(-1.0, 1.0).asin();
        [u, PI - u]
    } else {
        // A round one, from its centre line: every point is as near.
        return Ok(domain.start());
    };
    // An arc may hold one of the two, or neither.
    let held = feet
        .into_iter()
        .map(|u| domain.start() + (u - domain.start()).rem_euclid(TAU))
        .filter(|&u| u <= domain.end());
    let mut nearest = (domain.start(), f64::INFINITY);
    for u in held.chain([domain.start(), domain.end()]) {
        let gap = (ellipse.evaluate(u)? - point).length();
        if gap < nearest.1 {
            nearest = (u, gap);
        }
    }
    Ok(nearest.0)
}

/// How close a polyline keeps to its p-curve in `(u, v)`.
#[derive(Clone, Copy)]
struct Fineness {
    /// The most that any piece may be from the curve.
    deviation: f64,
    /// A point that the polyline must pass on the same side as the curve does,
    /// and how far a piece may be from the curve next to it.
    near: Option<(Point2, f64)>,
    /// What [`bound_of`] says of the part of the curve being flattened.
    bound: Option<(f64, f64)>,
}

/// How much closer than [`Fineness::deviation`] a piece next to the point is.
const CLOSER: f64 = 1.0 / 1_048_576.0;

impl Fineness {
    fn about(point: Point2, deviation: f64) -> Self {
        let size = point.u.abs().max(point.v.abs()).max(1.0);
        let floor = (deviation * CLOSER).max(16.0 * f64::EPSILON * size);
        Self {
            deviation,
            near: Some((point, floor)),
            bound: None,
        }
    }

    /// Whether the chord `a b` will do for a piece that is `off` from it. The
    /// point must be twice that from the chord, so that it is not between the
    /// two.
    fn serves(self, off: f64, a: Point2, b: Point2) -> bool {
        off <= self.deviation
            && self.near.is_none_or(|(point, floor)| {
                off <= floor || distance_to_segment(point, a, b) > 2.0 * off
            })
    }
}

impl From<f64> for Fineness {
    fn from(deviation: f64) -> Self {
        Self {
            deviation,
            near: None,
            bound: None,
        }
    }
}

/// The p-curves of every halfedge as straight segments, as close to them as
/// `fineness` says, and between them the step from the
/// end of each to the start of the next.
///
/// Two p-curves meet at a corner only to within the tolerance
/// ([`Body::validate_geometry`]). Without the step, a ray that passes between
/// their ends misses a crossing, or counts one twice. The p-curves themselves
/// are not moved, so a straight one stays exact. At a corner with a
/// marker the step is the side collapsed there, however long. It stands for the
/// marker's path, which has the same ends and stays at the vertex.
fn segments_of(
    body: &Body,
    surface: &(dyn Surface + Send + Sync),
    halfedges: &[Handle<HalfEdge>],
    fineness: Fineness,
) -> Result<Vec<(Point2, Point2)>, LocateError> {
    let mut segments = Vec::new();
    for &handle in halfedges {
        let mut points = Vec::new();
        flatten(pcurve_of(body, handle)?, fineness, &mut points)?;
        segments.extend(points.windows(2).map(|pair| (pair[0], pair[1])));

        let next = body.halfedges().get(handle)?.next();
        let (_, end) = ends_of(body, handle)?;
        let (start, _) = ends_of(body, next)?;
        let marked = body.halfedges().get(next)?.collapsed_side().is_some();
        if marked || !winds(surface, end, start) {
            segments.push((end, start));
        }
    }
    Ok(segments)
}

fn pcurve_of(body: &Body, handle: Handle<HalfEdge>) -> Result<&dyn Curve2, LocateError> {
    let pcurve = body.halfedges().get(handle)?.pcurve();
    Ok(pcurve.ok_or(TopologyError::FreeHalfEdge)?)
}

/// Where the halfedge's p-curve starts and ends, the way its loop runs.
pub(crate) fn ends_of(
    body: &Body,
    handle: Handle<HalfEdge>,
) -> Result<(Point2, Point2), LocateError> {
    let pcurve = pcurve_of(body, handle)?;
    let domain = pcurve.domain();
    let (start, end) = (
        pcurve.evaluate(domain.start())?,
        pcurve.evaluate(domain.end())?,
    );
    let edge = body.halfedges().get(handle)?.edge();
    if body.edges().get(edge)?.halfedge() == handle {
        Ok((start, end))
    } else {
        Ok((end, start))
    }
}

/// Whether the step from `a` to `b` is a loop coming back to its start after a
/// turn round the surface, and not a gap at a corner: it is then longer than
/// half the domain in `u` or `v`. Such a loop is not closed in `(u, v)`, and a
/// step back across the face would undo its crossings.
pub(crate) fn winds(surface: &(dyn Surface + Send + Sync), a: Point2, b: Point2) -> bool {
    2.0 * (b.u - a.u).abs() > surface.u_domain().length()
        || 2.0 * (b.v - a.v).abs() > surface.v_domain().length()
}

/// How many times a piece is halved at most.
const DEPTH: u32 = 24;

/// The points of a polyline along `curve`, from its start to its end.
fn flatten(
    curve: &dyn Curve2,
    fineness: impl Into<Fineness>,
    points: &mut Vec<Point2>,
) -> Result<(), GeometryError> {
    let mut fineness = fineness.into();
    let domain = curve.domain();
    let mut cuts = vec![domain.start()];
    cuts.extend(curve.breaks());
    cuts.push(domain.end());
    let mut from = (cuts[0], curve.evaluate(cuts[0])?);
    points.push(from.1);
    for &cut in &cuts[1..] {
        let to = (cut, curve.evaluate(cut)?);
        // Between two breaks a spline is in one knot span.
        if fineness.near.is_some() {
            fineness.bound = bound_of(curve, from.0);
        }
        refine(curve, from, to, fineness, DEPTH, points)?;
        from = to;
    }
    Ok(())
}

/// Adds the points after `from` up to and including `to`.
fn refine(
    curve: &dyn Curve2,
    from: (f64, Point2),
    to: (f64, Point2),
    fineness: Fineness,
    depth: u32,
    points: &mut Vec<Point2>,
) -> Result<(), GeometryError> {
    let middle = 0.5 * (from.0 + to.0);
    if depth == 0 || middle <= from.0 || middle >= to.0 {
        points.push(to.1);
        return Ok(());
    }
    // The piece and its chord are then in an ellipse, with `from` and `to` for
    // foci, that leaves the point out: however finely the piece is halved, a ray
    // from the point crosses it as often as the chord, odd or even.
    if let (Some((point, _)), Some((speed, slack))) = (fineness.near, fineness.bound)
        && clear_of(point, from.1, to.1, speed * (to.0 - from.0) + slack)
    {
        points.push(to.1);
        return Ok(());
    }
    let at = |fraction: f64| -> Result<Point2, GeometryError> {
        curve.evaluate(from.0 + fraction * (to.0 - from.0))
    };
    let (quarter, half, three) = (at(0.25)?, at(0.5)?, at(0.75)?);
    let off = [quarter, half, three]
        .into_iter()
        .map(|sample| distance_to_segment(sample, from.1, to.1))
        .fold(0.0, f64::max);
    if fineness.serves(off, from.1, to.1) {
        points.push(to.1);
        return Ok(());
    }
    let mid = (middle, half);
    refine(curve, from, mid, fineness, depth - 1, points)?;
    refine(curve, mid, to, fineness, depth - 1, points)
}

/// Whether the distances from `q` to `a` and `b` add to more than `most`.
fn clear_of(q: Point2, a: Point2, b: Point2, most: f64) -> bool {
    (q.u - a.u).hypot(q.v - a.v) + (q.u - b.u).hypot(q.v - b.v) > most
}

/// Coordinates below this cannot overflow where a circle, an ellipse or a
/// spline is evaluated, so that leaving points of it out leaves out no error.
const HUGE: f64 = 1e300;

/// The most that `curve` moves in `(u, v)` per unit of its parameter, from the
/// break at `from` to the next, and more than rounding can add to the two
/// distances of [`clear_of`]. `None` if that is not known.
fn bound_of(curve: &dyn Curve2, from: f64) -> Option<(f64, f64)> {
    arc_of(curve).or_else(|| span_of(curve, from))
}

/// For a circle or an ellipse, the most that it moves in `(u, v)` per radian,
/// and more than rounding can add to the two distances of [`clear_of`].
fn arc_of(curve: &dyn Curve2) -> Option<(f64, f64)> {
    let any = curve.as_any();
    let (centre, speed) = if let Some(circle) = any.downcast_ref::<Circle2>() {
        let start = circle.start();
        (circle.centre(), start.u.hypot(start.v))
    } else {
        let ellipse = any.downcast_ref::<Ellipse2>()?;
        let (start, quarter) = (ellipse.start(), ellipse.quarter());
        let speed = start.u.hypot(start.v).hypot(quarter.u.hypot(quarter.v));
        (ellipse.centre(), speed)
    };
    let size = centre.u.abs() + centre.v.abs() + speed;
    // A parameter may be a rounding off the piece that it ends, which at the
    // largest angle moves its point by more than the sums round by.
    let slack = 8.0 * ParameterRange::MAX_ANGLE * f64::EPSILON * size + f64::MIN_POSITIVE;
    (size < HUGE).then_some((speed, slack))
}

/// More than the few ulps that each of the at most [`MAX_DEGREE`] levels of de
/// Boor's algorithm rounds by.
const ROUNDINGS: f64 = 8.0 * MAX_DEGREE as f64;

/// [`bound_of`] for the knot span of a spline that starts at `from`.
fn span_of(curve: &dyn Curve2, from: f64) -> Option<(f64, f64)> {
    let spline = curve.as_any().downcast_ref::<NurbsCurve2>()?;
    let (degree, knots) = (spline.degree(), spline.knots().as_slice());
    let span = spline.knots().find_span(from).ok()?;
    let points = &spline.control_points()[span - degree..=span];
    let weights = &spline.weights()[span - degree..=span];
    let (mut low, mut high, mut size) = (points[0], points[0], 0.0_f64);
    for p in points {
        low = Point2::new(low.u.min(p.u), low.v.min(p.v));
        high = Point2::new(high.u.max(p.u), high.v.max(p.v));
        size = size.max(p.u.abs() + p.v.abs());
    }
    let across = (high.u - low.u).hypot(high.v - low.v);
    // With C = A / W, C' = (A' - C W') / W. A' - C W' is the sum over the legs
    // of the control polygon of the derivative's basis N, times p over the
    // knot difference, times w0 (P1 - P0) + (w1 - w0) (P1 - C), and P0 and P1
    // can change places. W is the sum of N times a mean of w0 and w1, and C is
    // in the box of the points.
    let (mut speed, mut widest) = (0.0_f64, 0.0_f64);
    for i in 0..degree {
        let (a, b) = (points[i], points[i + 1]);
        let (w0, w1) = (weights[i], weights[i + 1]);
        let step = (b.u - a.u).hypot(b.v - a.v);
        let spread = (w1 - w0).abs() / w0.min(w1) * across;
        let wide = knots[span + 1 + i] - knots[span + 1 + i - degree];
        speed = speed.max(degree as f64 * (step + spread) / wide);
        widest = widest.max(wide);
    }
    // De Boor's `1 - alpha` rounds by an ulp of the knot difference that alpha
    // is a share of, however small the knots of the span are.
    let reach = knots[span].abs().max(knots[span + 1].abs()) + widest;
    let slack = ROUNDINGS * f64::EPSILON * (size + speed * reach) + f64::MIN_POSITIVE;
    (size < HUGE && slack.is_finite()).then_some((speed, slack))
}

/// The distance in `(u, v)` from `p` to the segment `a b`.
fn distance_to_segment(p: Point2, a: Point2, b: Point2) -> f64 {
    let (du, dv) = (b.u - a.u, b.v - a.v);
    let length = du * du + dv * dv;
    let along = if length > 0.0 {
        (((p.u - a.u) * du + (p.v - a.v) * dv) / length).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (p.u - (a.u + along * du)).hypot(p.v - (a.v + along * dv))
}

/// Whether a ray from `q` towards +u crosses the segments an odd number of
/// times. A segment counts when it has one end above the ray's `v` and the
/// other not, so a ray through a corner counts each side once; whether `q` is
/// left of it is decided exactly.
fn crosses_oddly(segments: &[(Point2, Point2)], q: Point2) -> Result<bool, LocateError> {
    let mut odd = false;
    for &(a, b) in segments {
        if (a.v > q.v) == (b.v > q.v) {
            continue;
        }
        let side = orient2d([a.u, a.v], [b.u, b.v], [q.u, q.v])
            .ok_or(LocateError::Geometry(GeometryError::Overflow))?;
        let ahead = if b.v > a.v {
            side == Sign::Positive
        } else {
            side == Sign::Negative
        };
        if ahead {
            odd = !odd;
        }
    }
    Ok(odd)
}

/// The part of a surface that loops bound, for many points at once. The loops
/// are polylines in `(u, v)` that are within half the tolerance of the p-curves.
pub(crate) struct Region {
    segments: Vec<(Point2, Point2)>,
}

impl Region {
    /// `speed` is the most that a step in `(u, v)` moves in space per unit.
    pub(crate) fn new(
        body: &Body,
        surface: &(dyn Surface + Send + Sync),
        halfedges: &[Handle<HalfEdge>],
        speed: f64,
        tolerance: Tolerance,
    ) -> Result<Self, LocateError> {
        let fineness = Fineness::from(uv_deviation(tolerance, speed));
        let segments = segments_of(body, surface, halfedges, fineness)?;
        Ok(Self { segments })
    }

    /// Whether `at` is in the region. It must be the tolerance or more from the
    /// loops, or it may be put on the wrong side.
    pub(crate) fn holds(&self, at: Point2) -> Result<bool, LocateError> {
        crosses_oddly(&self.segments, at)
    }

    /// The points that the loops go through.
    pub(crate) fn corners(&self) -> impl Iterator<Item = Point2> + '_ {
        self.segments.iter().flat_map(|&(a, b)| [a, b])
    }
}

/// Whether two loops of a face cross or touch in `(u, v)`, each as a polyline
/// that is within half the tolerance of its p-curves. Between two straight
/// pieces that is exact. `true` as well where the surface has no single nearest
/// point at the start of the first, and `false` if either has no edges.
pub(crate) fn loops_cross(
    body: &Body,
    surface: &(dyn Surface + Send + Sync),
    loops: [&[Handle<HalfEdge>]; 2],
    tolerance: Tolerance,
) -> Result<bool, LocateError> {
    let [Some(&first), Some(_)] = loops.map(<[_]>::first) else {
        return Ok(false);
    };
    let (start, _) = ends_of(body, first)?;
    let start = surface.evaluate(start.u, start.v)?;
    let Some((_, _, speed)) = foot_on_surface(surface, start, tolerance)? else {
        return Ok(true);
    };
    let fineness = Fineness::from(uv_deviation(tolerance, speed));
    let ones = segments_of(body, surface, loops[0], fineness)?;
    let others = segments_of(body, surface, loops[1], fineness)?;
    any_meet(&ones, &others, &mut 0, segments_meet)
}

/// Whether two segments have a point in common.
fn segments_meet((a, b): (Point2, Point2), (c, d): (Point2, Point2)) -> Result<bool, LocateError> {
    let apart = |a: f64, b: f64, c: f64, d: f64| a.max(b) < c.min(d) || c.max(d) < a.min(b);
    if apart(a.u, b.u, c.u, d.u) || apart(a.v, b.v, c.v, d.v) {
        return Ok(false);
    }
    // Whether both ends of the other segment are on one side of the line p q.
    let on_one_side = |p: Point2, q: Point2, r: Point2, s: Point2| {
        let side = |x: Point2| {
            orient2d([p.u, p.v], [q.u, q.v], [x.u, x.v])
                .ok_or(LocateError::Geometry(GeometryError::Overflow))
        };
        let (r, s) = (side(r)?, side(s)?);
        Ok::<_, LocateError>(r == s && r != Sign::Zero)
    };
    Ok(!on_one_side(a, b, c, d)? && !on_one_side(c, d, a, b)?)
}

#[cfg(test)]
mod tests {
    use super::*;
    use geometry::Vector2;

    fn circle(radius: f64) -> Circle2 {
        Circle2::new(
            Point2::new(1.0, -2.0),
            Vector2::new(radius, 0.0),
            geometry::Winding::CounterClockwise,
            ParameterRange::FULL_TURN,
        )
        .unwrap()
    }

    #[test]
    fn the_speed_of_a_surface_is_its_largest_step_in_space_per_unit_of_u_or_v() {
        let tol = Tolerance::default();
        let turn = ParameterRange::FULL_TURN;
        let frame = geometry::Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            geometry::Vector3::new(0.0, 0.0, 1.0),
            geometry::Vector3::new(1.0, 0.0, 0.0),
            tol,
        )
        .unwrap();
        let speed = |surface: &(dyn Surface + Send + Sync)| {
            foot_on_surface(
                surface,
                Point3::new(9.0, 1.0, 0.5),
                Tolerance::new(0.25, 1e-11).unwrap(),
            )
            .unwrap()
            .unwrap()
            .2
        };
        let pr = |a: f64, b: f64| ParameterRange::new(a, b).unwrap();
        let cone = Cone::new(frame, 3.0, 0.5_f64.atan(), turn, pr(0.0, 4.0), tol).unwrap();
        assert!((speed(&cone) - 5.0).abs() < 1e-12);
        let flat = Cone::new(frame, 1.0, 1.3, turn, pr(0.0, 0.1), tol).unwrap();
        assert!((speed(&flat) - 1.3_f64.cos().recip()).abs() < 1e-12);
        let sphere = Sphere::new(frame, 7.0, turn, pr(0.0, 1.0), tol).unwrap();
        assert_eq!(speed(&sphere), 7.0);
        let torus = Torus::new(frame, 4.0, 1.0, turn, turn, tol).unwrap();
        assert_eq!(speed(&torus), 5.0);
        let cylinder = Cylinder::new(frame, 0.5, turn, pr(0.0, 1.0), tol).unwrap();
        assert_eq!(speed(&cylinder), 1.0);
    }

    const SIDES: u32 = 256;

    /// A closed polygon of [`SIDES`] sides about the origin, as a spline of
    /// degree 1, with the side that starts at the corner `flat` drawn in by
    /// `by` from the circle of radius 1 through the other corners.
    fn polygon(flat: u32, by: f64) -> NurbsCurve {
        let mut knots = vec![0.0];
        knots.extend((0..=SIDES).map(f64::from));
        knots.push(f64::from(SIDES));
        let points = (0..=SIDES)
            .map(|i| {
                let at = f64::from(i % SIDES) / f64::from(SIDES) * std::f64::consts::TAU;
                let radius = if i == flat || i == flat + 1 {
                    1.0 - by
                } else {
                    1.0
                };
                Point3::new(radius * at.cos(), radius * at.sin(), 0.0)
            })
            .collect::<Vec<_>>();
        let weights = vec![1.0; points.len()];
        NurbsCurve::new(nurbs::KnotVector::new(1, knots).unwrap(), points, weights).unwrap()
    }

    #[test]
    fn a_tie_of_a_spline_is_broken_by_the_exact_distance() {
        let tolerance = Tolerance::default();
        let by = 0.5 * tolerance.linear();
        let centre = Point3::new(0.0, 0.0, 0.0);
        let half_side = std::f64::consts::PI / f64::from(SIDES);
        for flat in [3, 70, 130, 200, 252] {
            let curve = polygon(flat, by);
            let tie = crate::locate_spline::foot_on_curve(&curve, centre, tolerance);
            assert!(
                matches!(tie, Err(GeometryError::AmbiguousNearest { .. })),
                "side {flat} is not a tie: {tie:?}"
            );
            let foot = foot_on(&curve, centre, tolerance).unwrap();
            let found = (foot - centre).length();
            let expected = (1.0 - by) * half_side.cos();
            assert!(
                (found - expected).abs() < 1e-3 * by,
                "side {flat}: {found} is not {expected}"
            );
        }
    }

    // Two sides face the centre, one nearer by half the tolerance, each in its
    // own half of the parameters.
    #[test]
    fn halving_a_tied_spline_keeps_the_nearer_half() {
        let tolerance = Tolerance::default();
        let near = 1.0 - 0.5 * tolerance.linear();
        let knots = vec![0.0, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.0];
        for (left, right) in [(1.0, near), (near, 1.0)] {
            let points = [
                (-left, -0.5),
                (-left, 0.5),
                (-left, 2.0),
                (right, 2.0),
                (right, 0.5),
                (right, -0.5),
            ]
            .map(|(x, y)| Point3::new(x, y, 0.0));
            let knots = nurbs::KnotVector::new(1, knots.clone()).unwrap();
            let curve = NurbsCurve::new(knots, points.to_vec(), vec![1.0; 6]).unwrap();
            let centre = Point3::new(0.0, 0.0, 0.0);
            let tie = curve.nearest_point(centre, tolerance);
            assert!(
                matches!(tie, Err(GeometryError::AmbiguousNearest { .. })),
                "not a tie: {tie:?}"
            );
            let foot = crate::locate_spline::foot_on_curve(&curve, centre, tolerance).unwrap();
            let expected = if right < left { right } else { -left };
            assert!(
                (foot.x - expected).abs() < 1e-3 * tolerance.linear(),
                "{} is not {expected}",
                foot.x
            );
        }
    }

    #[test]
    fn a_straight_p_curve_is_one_segment() {
        let line = geometry::Line2::new(
            Point2::new(0.0, 0.0),
            Vector2::new(3.0, 4.0),
            ParameterRange::new(0.0, 2.0).unwrap(),
        )
        .unwrap();
        let mut points = Vec::new();
        flatten(&line, 1e-12, &mut points).unwrap();
        assert_eq!(points, [Point2::new(0.0, 0.0), Point2::new(6.0, 8.0)]);
    }

    #[test]
    fn a_circle_is_flattened_to_within_the_deviation() {
        for deviation in [1e-1, 1e-3, 1e-5] {
            let curve = circle(2.0);
            let mut points = Vec::new();
            flatten(&curve, deviation, &mut points).unwrap();
            let (first, last) = (points[0], points[points.len() - 1]);
            assert!((first.u - last.u).hypot(first.v - last.v) < 1e-12);
            for i in 0..=1000 {
                let t = f64::from(i) / 1000.0 * std::f64::consts::TAU;
                let on = curve.evaluate(t).unwrap();
                let nearest = points
                    .windows(2)
                    .map(|w| distance_to_segment(on, w[0], w[1]))
                    .fold(f64::INFINITY, f64::min);
                assert!(nearest <= deviation, "{nearest} at {t}, wanted {deviation}");
            }
            // And not many more pieces than the sag needs: 2 sqrt(2 d / r)
            // radians a piece, at most twice that count.
            let needed = std::f64::consts::TAU / (2.0 * (2.0 * deviation / 2.0).sqrt());
            assert!(
                points.len() as f64 <= 4.0 * needed + 8.0,
                "{}",
                points.len()
            );
        }
    }

    /// A p-curve that does not say what it is, so that it is halved all over.
    #[derive(Debug)]
    struct Untold<C>(C);

    impl<C: Curve2 + 'static> Curve2 for Untold<C> {
        fn as_any(&self) -> &dyn std::any::Any {
            self
        }

        fn domain(&self) -> ParameterRange {
            self.0.domain()
        }

        fn evaluate(&self, t: f64) -> Result<Point2, GeometryError> {
            self.0.evaluate(t)
        }

        fn derivatives(
            &self,
            t: f64,
            order: usize,
        ) -> Result<geometry::Curve2Derivatives, GeometryError> {
            self.0.derivatives(t, order)
        }

        fn breaks(&self) -> Vec<f64> {
            self.0.breaks()
        }

        fn restricted(
            &self,
            range: ParameterRange,
        ) -> Result<std::sync::Arc<dyn Curve2 + Send + Sync>, GeometryError> {
            self.0.restricted(range)
        }
    }

    fn polyline(curve: &dyn Curve2, fineness: Fineness) -> Vec<Point2> {
        let mut points = Vec::new();
        flatten(curve, fineness, &mut points).unwrap();
        points
    }

    fn ellipse2(a: f64, b: f64) -> geometry::Ellipse2 {
        geometry::Ellipse2::new(
            Point2::new(1.0, -2.0),
            Vector2::new(a, 0.0),
            Vector2::new(0.0, b),
            ParameterRange::FULL_TURN,
            Tolerance::default(),
        )
        .unwrap()
    }

    // A large rim at half a tolerance of 1e-7 mm is some 500,000 pieces where
    // it is halved all over. Only the pieces next to the point matter.
    #[test]
    fn a_circle_or_an_ellipse_is_not_halved_where_the_point_is_clear_of_it() {
        let (round, oval) = (circle(2500.0), ellipse2(2500.0, 1500.0));
        for curve in [&round as &dyn Curve2, &oval] {
            for (point, most) in [
                (Point2::new(1.0, -2.0), 40),
                (Point2::new(9001.0, -2.0), 3),
                (Point2::new(2501.0 - 1e-3, -2.0), 200),
                (Point2::new(2501.0 + 1e-3, -2.0), 200),
            ] {
                let found = polyline(curve, Fineness::about(point, 5e-8)).len();
                assert!(found <= most, "{found} points about {point:?}");
            }
        }
    }

    /// Which side of the polyline, closed by its last chord, `point` is on.
    fn side(points: &[Point2], point: Point2) -> bool {
        let mut sides: Vec<_> = points.windows(2).map(|w| (w[0], w[1])).collect();
        sides.push((points[points.len() - 1], points[0]));
        crosses_oddly(&sides, point).unwrap()
    }

    /// The points at and next to the ellipse of `axes` and well off it, at many
    /// places round it.
    fn about(centre: Point2, axes: [Vector2; 2]) -> impl Iterator<Item = Point2> {
        let offsets = [0.0, 1e-12, 1e-9, 1e-7, 1e-4, 0.05, 0.4, 1.5];
        (0..48).flat_map(move |i| {
            let (sin, cos) = (f64::from(i) * std::f64::consts::TAU / 48.0).sin_cos();
            offsets.into_iter().flat_map(move |off| {
                [1.0 - off, 1.0 + off].map(|share| {
                    let [start, quarter] = axes;
                    Point2::new(
                        centre.u + share * (start.u * cos + quarter.u * sin),
                        centre.v + share * (start.v * cos + quarter.v * sin),
                    )
                })
            })
        })
    }

    /// A p-curve as it is and [`Untold`], with the axes to ask about.
    type Case = (Box<dyn Curve2>, Box<dyn Curve2>, [Vector2; 2]);

    #[test]
    fn a_point_is_on_the_same_side_of_the_shortened_polyline_as_of_the_full_one() {
        let centre = Point2::new(1.0, -2.0);
        let arc = |winding, from: f64, to: f64| {
            let domain = ParameterRange::new(from, to).unwrap();
            Circle2::new(centre, Vector2::new(2.0, 1.0), winding, domain).unwrap()
        };
        let (ccw, cw) = (
            geometry::Winding::CounterClockwise,
            geometry::Winding::Clockwise,
        );
        let radius = 2.0_f64.hypot(1.0);
        let round = [Vector2::new(radius, 0.0), Vector2::new(0.0, radius)];
        // Far from perpendicular, so that it moves faster than either axis.
        let skew = geometry::Ellipse2::new(
            centre,
            Vector2::new(3.0, 0.0),
            Vector2::new(2.9, 0.5),
            ParameterRange::FULL_TURN,
            Tolerance::default(),
        )
        .unwrap();
        let full = std::f64::consts::TAU;
        let cases: Vec<Case> = [
            arc(ccw, 0.0, full),
            arc(cw, 0.0, full),
            arc(ccw, 0.3, 1.1),
            arc(cw, -2.0, 2.5),
            arc(
                ccw,
                ParameterRange::MAX_ANGLE - full,
                ParameterRange::MAX_ANGLE,
            ),
        ]
        .into_iter()
        .map(|c| {
            let told: Box<dyn Curve2> = Box::new(c);
            let untold: Box<dyn Curve2> = Box::new(Untold(c));
            (told, untold, round)
        })
        .chain([ellipse2(3.0, 0.5), ellipse2(0.5, 3.0), skew].map(|e| {
            let told: Box<dyn Curve2> = Box::new(e);
            let untold: Box<dyn Curve2> = Box::new(Untold(e));
            (told, untold, [e.start(), e.quarter()])
        }))
        .collect();
        for (told, untold, axes) in &cases {
            for point in about(centre, *axes) {
                let sides = [told, untold].map(|curve| {
                    let points = polyline(curve.as_ref(), Fineness::about(point, 1e-4));
                    side(&points, point)
                });
                assert_eq!(sides[0], sides[1], "{point:?} {axes:?}");
            }
        }
    }

    // Small rims far from the origin: the ends of a short piece are rounded by
    // more than it is longer than its chord, which the margin must cover.
    #[test]
    fn a_point_a_rounding_from_a_small_rim_far_away_is_on_the_same_side_of_both() {
        // Spread evenly over 0 to 1, without a pattern in the last bits.
        let spread = |i: u32, step: f64| (f64::from(i) * step).fract();
        for i in 0..2000 {
            let centre = Point2::new(
                63190.0 + spread(i, 0.754_877_666),
                49437.0 + spread(i, 0.569_840_291),
            );
            let rim = Circle2::new(
                centre,
                Vector2::new(0.001 + 0.01 * spread(i, 0.819_172_513), 0.0),
                geometry::Winding::CounterClockwise,
                ParameterRange::FULL_TURN,
            )
            .unwrap();
            let on = rim.evaluate(TAU * spread(i, 0.618_033_989)).unwrap();
            let step = |k: u32| (f64::from(k % 9) - 4.0) * 7.3e-12;
            let point = Point2::new(on.u + step(i), on.v + step(i / 9));
            let deviation = [1e-3, 1e-4, 1e-5, 1e-7][(i % 4) as usize];
            let sides = [&rim as &dyn Curve2, &Untold(rim)]
                .map(|curve| side(&polyline(curve, Fineness::about(point, deviation)), point));
            assert_eq!(sides[0], sides[1], "{i} {point:?}");
        }
    }

    // The two distances from (3, 4) and (-3, -4) to the origin are 5 each.
    #[test]
    fn a_point_is_clear_of_an_arc_only_past_the_length_of_it() {
        let (q, a, b) = (
            Point2::new(0.0, 0.0),
            Point2::new(3.0, 4.0),
            Point2::new(-3.0, -4.0),
        );
        assert!(clear_of(q, a, b, 10.0_f64.next_down()));
        assert!(!clear_of(q, a, b, 10.0));
        assert!(!clear_of(q, a, b, 10.0_f64.next_up()));
    }

    #[test]
    fn an_arc_is_bounded_only_where_no_point_of_it_can_overflow() {
        let sized = |size: f64| arc_of(&circle2_at_origin(size));
        assert!(sized(1e300_f64.next_down()).is_some());
        assert!(sized(1e300).is_none());
        assert!(sized(1e300_f64.next_up()).is_none());
        let line = geometry::Line2::new(
            Point2::new(0.0, 0.0),
            Vector2::new(1.0, 0.0),
            ParameterRange::new(0.0, 1.0).unwrap(),
        )
        .unwrap();
        assert!(arc_of(&line).is_none());
        let (speed, slack) = sized(2.0).unwrap();
        assert_eq!(speed, 2.0);
        // At the largest angle, a parameter is stored to within this turn.
        let turn = ParameterRange::MAX_ANGLE * f64::EPSILON;
        assert!(slack >= 2.0 * speed * turn && slack < 1e-10);
    }

    fn circle2_at_origin(radius: f64) -> Circle2 {
        Circle2::new(
            Point2::new(0.0, 0.0),
            Vector2::new(radius, 0.0),
            geometry::Winding::CounterClockwise,
            ParameterRange::FULL_TURN,
        )
        .unwrap()
    }

    fn spline2(degree: usize, inner: &[f64], points: &[[f64; 2]], weights: &[f64]) -> NurbsCurve2 {
        let end = inner.last().map_or(1.0, |last| last + 1.0);
        let mut knots = vec![0.0; degree + 1];
        knots.extend(inner);
        knots.extend(vec![end; degree + 1]);
        let points = points.iter().map(|&[u, v]| Point2::new(u, v)).collect();
        let knots = nurbs::KnotVector::new(degree, knots).unwrap();
        NurbsCurve2::new(knots, points, weights.to_vec()).unwrap()
    }

    /// A cubic of `spans` knot spans along a wave, as a fitted p-curve is.
    fn wave(spans: u32, size: f64) -> NurbsCurve2 {
        let count = spans + 3;
        let inner: Vec<_> = (1..spans).map(f64::from).collect();
        let points: Vec<_> = (0..count)
            .map(|i| {
                let at = f64::from(i) / f64::from(count - 1) * TAU;
                [size * at, size * at.sin()]
            })
            .collect();
        spline2(3, &inner, &points, &vec![1.0; points.len()])
    }

    /// A cubic whose first span is slow and whose second, short in knots, is
    /// thousands of times as fast.
    fn slow_then_fast(points: &[[f64; 2]; 6]) -> NurbsCurve2 {
        let knots = [[0.0; 4].as_slice(), &[126.0; 2], &[126.002; 4]].concat();
        let knots = nurbs::KnotVector::new(3, knots).unwrap();
        let points = points.map(|[u, v]| Point2::new(u, v)).to_vec();
        NurbsCurve2::new(knots, points, vec![1.0; 6]).unwrap()
    }

    /// Splines of each kind that the bound has to hold for.
    fn splines() -> Vec<NurbsCurve2> {
        let hull = [
            [0.0, 0.0],
            [1.0, 3.0],
            [2.0, -3.0],
            [3.0, 0.0],
            [2.0, 2.0],
            [0.0, 1.5],
            [-1.0, 0.5],
        ];
        let unit = [1.0; 7];
        vec![
            wave(40, 2.0),
            spline2(1, &[1.0, 2.0, 3.0, 4.0, 5.0], &hull, &unit),
            spline2(2, &[1.0, 2.0, 3.0, 4.0], &hull, &unit),
            // Knots of full multiplicity: the curve has corners at them.
            spline2(3, &[1.0, 1.0, 1.0], &hull, &unit),
            spline2(2, &[1.0, 1.0, 2.0, 2.0], &hull, &unit),
            spline2(4, &[1.0, 2.0], &hull, &unit),
            spline2(5, &[1.0], &hull, &unit),
            slow_then_fast(&[
                [0.0, 0.0],
                [1.0, 3.0],
                [2.0, -3.0],
                [3.0, 0.0],
                [2.0, 2.0],
                [0.0, 1.5],
            ]),
            // Weights far apart, which crowd the parameter into one end.
            spline2(
                3,
                &[1.0, 2.0, 3.0],
                &hull,
                &[1.0, 1e3, 1e-3, 1.0, 50.0, 0.02, 1.0],
            ),
            spline2(
                2,
                &[1.0, 2.0, 3.0, 4.0],
                &hull,
                &[1e-6, 1.0, 1e6, 1.0, 1e-6, 1.0, 1.0],
            ),
            // A slow span and a fast one, a long way apart in knots.
            spline2(1, &[1000.0, 1000.001], &hull[..4], &unit[..4]),
        ]
    }

    #[test]
    fn a_spline_is_not_halved_where_the_point_is_clear_of_it() {
        let curve = wave(64, 2500.0);
        let on = curve.evaluate(20.3).unwrap();
        for (point, most) in [
            (Point2::new(7000.0, 6000.0), 70),
            (Point2::new(on.u, on.v + 1e-3), 200),
            (Point2::new(on.u, on.v - 1e-3), 200),
        ] {
            let found = polyline(&curve, Fineness::about(point, 5e-8)).len();
            assert!(found <= most, "{found} points about {point:?}");
        }
    }

    /// Points at, next to and off the curve, at many places along it.
    fn beside(curve: &NurbsCurve2) -> Vec<Point2> {
        let domain = curve.domain();
        let offsets = [0.0, 1e-12, 1e-9, 1e-7, 1e-4, 0.05, 0.4, 1.5];
        let mut ats = curve.breaks();
        ats.extend(
            (0..=60).map(|i| {
                (domain.start() + domain.length() * f64::from(i) / 60.0).min(domain.end())
            }),
        );
        ats.iter()
            .flat_map(|&at| {
                let on = curve.evaluate(at).unwrap();
                offsets.into_iter().flat_map(move |off| {
                    [(off, 0.0), (-off, 0.0), (0.0, off), (0.0, -off)]
                        .map(|(du, dv)| Point2::new(on.u + du, on.v + dv))
                })
            })
            .collect()
    }

    #[test]
    fn a_point_is_on_the_same_side_of_a_shortened_spline_as_of_the_full_one() {
        for (number, curve) in splines().into_iter().enumerate() {
            let untold = Untold(curve.clone());
            for point in beside(&curve) {
                let sides = [&curve as &dyn Curve2, &untold]
                    .map(|c| side(&polyline(c, Fineness::about(point, 1e-4)), point));
                assert_eq!(sides[0], sides[1], "spline {number}, {point:?}");
            }
        }
    }

    // As for small rims far from the origin, but for splines: the points are
    // within a few roundings of the curve.
    #[test]
    fn a_point_a_rounding_from_a_small_spline_far_away_is_on_the_same_side_of_both() {
        let spread = |i: u32, step: f64| (f64::from(i) * step).fract();
        for i in 0..2000 {
            let (u, v) = (
                63190.0 + spread(i, 0.754_877_666),
                49437.0 + spread(i, 0.569_840_291),
            );
            let r = 0.001 + 0.01 * spread(i, 0.819_172_513);
            let points = [[r, 0.0], [r, r], [0.0, r], [-r, r], [-r, 0.0]];
            let curve = spline2(
                2,
                &[1.0, 1.0],
                &points.map(|[x, y]| [u + x, v + y]),
                &[1.0, 0.5_f64.sqrt(), 1.0, 0.5_f64.sqrt(), 1.0],
            );
            let on = curve.evaluate(2.0 * spread(i, 0.618_033_989)).unwrap();
            let step = |k: u32| (f64::from(k % 9) - 4.0) * 7.3e-12;
            let point = Point2::new(on.u + step(i), on.v + step(i / 9));
            let deviation = [1e-3, 1e-4, 1e-5, 1e-7][(i % 4) as usize];
            let sides = [&curve as &dyn Curve2, &Untold(curve.clone())]
                .map(|c| side(&polyline(c, Fineness::about(point, deviation)), point));
            assert_eq!(sides[0], sides[1], "{i} {point:?}");
        }
    }

    #[test]
    fn a_span_is_not_crossed_faster_than_its_bound() {
        for (number, curve) in splines().into_iter().enumerate() {
            let mut cuts = vec![curve.domain().start()];
            cuts.extend(curve.breaks());
            cuts.push(curve.domain().end());
            for pair in cuts.windows(2) {
                let (speed, slack) = span_of(&curve, pair[0]).unwrap();
                let step = (pair[1] - pair[0]) / 500.0;
                let at = |i: u32| {
                    let t = (pair[0] + step * f64::from(i)).min(pair[1]);
                    curve.evaluate(t).unwrap()
                };
                for i in 0..500 {
                    let (a, b) = (at(i), at(i + 1));
                    let moved = (b.u - a.u).hypot(b.v - a.v);
                    assert!(
                        moved <= speed * step + slack,
                        "spline {number}, step {i} from {}: {moved} at {speed}",
                        pair[0]
                    );
                }
            }
        }
    }

    // Degree 1 with equal weights moves along each side at exactly its length
    // over its knots, and each span has the bound of its own side alone.
    #[test]
    fn the_bound_of_a_span_is_taken_from_its_own_control_points() {
        let points = [[0.0, 0.0], [3.0, 4.0], [3.0, 1004.0], [3.0, 1005.0]];
        let curve = spline2(1, &[2.0, 4.0], &points, &[1.0; 4]);
        let speeds = [0.0, 2.0, 4.0].map(|from| span_of(&curve, from).unwrap().0);
        assert_eq!(speeds, [2.5, 500.0, 1.0]);
    }

    // With equal weights the bound is that of the derivative's control points,
    // and unequal ones raise it by their spread.
    #[test]
    fn the_bound_of_a_rational_span_allows_for_its_weights() {
        let points = [[0.0, 0.0], [3.0, 4.0]];
        let speed = |weights: [f64; 2]| {
            let curve = spline2(1, &[], &points, &weights);
            span_of(&curve, 0.0).unwrap().0
        };
        assert_eq!(speed([1.0, 1.0]), 5.0);
        assert_eq!(speed([1e-200, 1e-200]), 5.0);
        // Weights 1 and 4: the fastest is at an end, at 4 times the chord.
        assert_eq!(speed([1.0, 4.0]), 20.0);
        assert_eq!(speed([4.0, 1.0]), 20.0);
        // A light third point does not slow the bound of the first side, which
        // moves at 20 as its own two weights are equal.
        let points = [[0.0, 0.0], [10.0, 0.0], [10.0, 0.001]];
        let curve = spline2(2, &[], &points, &[1.0, 1.0, 0.5]);
        let (bound, _) = span_of(&curve, 0.0).unwrap();
        assert!((20.0..20.01).contains(&bound), "{bound}");
    }

    // The derivative of a span divides by knot differences that reach into the
    // spans next to it. The first leg here has no length, and the second has
    // one of 1 over spans 1 and 100 long.
    #[test]
    fn the_bound_of_a_span_divides_by_the_knots_of_each_leg() {
        let points = [
            [0.0, 0.0],
            [0.0, 0.0],
            [101.0, 0.0],
            [102.0, 0.0],
            [103.0, 0.0],
        ];
        let curve = spline2(2, &[1.0, 101.0], &points, &[1.0; 5]);
        assert_eq!(span_of(&curve, 0.0).unwrap().0, 2.0);
    }

    // De Boor's algorithm rounds `1 - alpha` to within an ulp of the knot
    // difference that alpha is a share of, which can be far longer than the
    // span and its knots are large.
    #[test]
    fn the_margin_of_a_span_allows_for_the_knot_differences_it_is_a_share_of() {
        let knots = vec![-1000.0, -1000.0, -1000.0, -0.001, 0.0, 0.0, 0.0];
        let knots = nurbs::KnotVector::new(2, knots).unwrap();
        let points = [[0.0, 0.0], [1.0, 1.0], [2.0, 0.0], [3.0, 1.0]];
        let points = points.map(|[u, v]| Point2::new(u, v)).to_vec();
        let curve = NurbsCurve2::new(knots, points, vec![1.0, 1.0, 1e8, 1.0]).unwrap();
        let (speed, slack) = span_of(&curve, -0.001).unwrap();
        assert!(
            slack >= ROUNDINGS * f64::EPSILON * speed * 1000.0,
            "{slack}"
        );
    }

    #[test]
    fn a_span_is_bounded_only_where_no_point_of_it_can_overflow() {
        let sized = |size: f64| {
            let curve = spline2(1, &[], &[[0.0, 0.0], [size, 0.0]], &[1.0; 2]);
            span_of(&curve, 0.0)
        };
        assert!(sized(1e300_f64.next_down()).is_some());
        assert!(sized(1e300).is_none());
        assert!(sized(1e300_f64.next_up()).is_none());
        assert!(span_of(&circle2_at_origin(1.0), 0.0).is_none());
        // A parameter a rounding off a large knot moves its point as far.
        let knots = vec![1e6, 1e6, 1e6 + 1.0, 1e6 + 1.0];
        let knots = nurbs::KnotVector::new(1, knots).unwrap();
        let ends = vec![Point2::new(0.0, 0.0), Point2::new(2.0, 0.0)];
        let curve = NurbsCurve2::new(knots, ends, vec![1.0; 2]).unwrap();
        let (speed, slack) = span_of(&curve, 1e6).unwrap();
        assert!(slack >= 2.0 * speed * 1e6 * f64::EPSILON && slack < 1e-6);
        // As is a short piece far from the origin, to within its coordinates.
        let far = spline2(1, &[], &[[6e4, 5e4], [6e4 + 1e-3, 5e4]], &[1.0; 2]);
        let (_, slack) = span_of(&far, 0.0).unwrap();
        assert!((2.0 * 1.1e5 * f64::EPSILON..1e-6).contains(&slack));
    }

    #[test]
    fn an_s_shaped_piece_whose_midpoint_is_on_its_chord_is_still_refined() {
        let knots =
            nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 3.0),
            Point2::new(2.0, -3.0),
            Point2::new(3.0, 0.0),
        ];
        let curve = nurbs::NurbsCurve2::new(knots, points, vec![1.0; 4]).unwrap();
        let middle = curve.evaluate(0.5).unwrap();
        assert!(middle.v.abs() < 1e-12);
        let mut found = Vec::new();
        flatten(&curve, 0.05, &mut found).unwrap();
        assert!(found.len() > 2);
        for i in 0..=400 {
            let on = curve.evaluate(f64::from(i) / 400.0).unwrap();
            let nearest = found
                .windows(2)
                .map(|w| distance_to_segment(on, w[0], w[1]))
                .fold(f64::INFINITY, f64::min);
            assert!(nearest <= 0.05, "{nearest} at {i}");
        }
    }

    #[test]
    fn a_step_longer_than_half_the_domain_in_u_or_v_is_a_turn_and_one_of_half_is_a_gap() {
        let frame = geometry::Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            geometry::Vector3::new(0.0, 0.0, 1.0),
            geometry::Vector3::new(1.0, 0.0, 0.0),
            Tolerance::default(),
        )
        .unwrap();
        let domain = |length: f64| ParameterRange::new(1.0, 1.0 + length).unwrap();
        let plane = Plane::new(frame, domain(4.0), domain(16.0), Tolerance::default()).unwrap();
        for way in [1.0, -1.0] {
            let turns = |u: f64, v: f64| {
                winds(&plane, Point2::new(0.0, 0.0), Point2::new(way * u, way * v))
            };
            assert!(!turns(0.0, 0.0));
            assert!(!turns(2.0_f64.next_down(), 8.0_f64.next_down()));
            assert!(!turns(2.0, 8.0));
            assert!(turns(2.0_f64.next_up(), 0.0));
            assert!(turns(0.0, 8.0_f64.next_up()));
        }
    }

    #[test]
    fn the_deviation_is_half_the_tolerance_over_the_speed_of_the_surface() {
        let tolerance = Tolerance::new(0.25, 1e-11).unwrap();
        assert_eq!(uv_deviation(tolerance, 1.0), 0.125);
        assert_eq!(uv_deviation(tolerance, 4.0), 0.03125);
    }

    #[test]
    fn a_point_a_hair_right_of_a_slanted_side_is_not_left_of_it() {
        // The sign of the cross product in `f64` is positive here and the
        // exact one is negative.
        let (a, b) = (Point2::new(0.1, 0.2), Point2::new(0.7, 0.9));
        let q = Point2::new(0.3867965223521636, 0.5345959427441909);
        assert!(!crosses_oddly(&[(a, b)], q).unwrap());
        assert!(!crosses_oddly(&[(b, a)], q).unwrap());
    }

    /// The ellipse about the origin in the plane `z = 0`, its x axis along x.
    fn oval(x_radius: f64, y_radius: f64, from: f64, to: f64) -> Ellipse {
        let frame = geometry::Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            geometry::Vector3::new(0.0, 0.0, 1.0),
            geometry::Vector3::new(1.0, 0.0, 0.0),
            Tolerance::default(),
        )
        .unwrap();
        let domain = ParameterRange::new(from, to).unwrap();
        Ellipse::new(frame, x_radius, y_radius, domain, Tolerance::default()).unwrap()
    }

    /// That the foot of `point` is in the domain and as near as any of a fine
    /// sweep of it, and its parameter.
    fn nearest_of(ellipse: &Ellipse, point: Point3) -> f64 {
        let at = parameter_on(ellipse, point, Tolerance::default()).unwrap();
        let domain = ellipse.domain();
        let gap = |t: f64| (ellipse.evaluate(t).unwrap() - point).length();
        let swept = (0..=20_000)
            .map(|i| gap(domain.start() + domain.length() * f64::from(i) / 20_000.0))
            .fold(f64::INFINITY, f64::min);
        assert!(gap(at) <= swept + 1e-12, "{} {swept} {point:?}", gap(at));
        at
    }

    /// Where two places are as near, on the longer axis between the centres of
    /// curvature of its ends, at the centre and beside the plane of either.
    #[test]
    fn one_of_two_places_of_an_ellipse_that_are_as_near_is_given() {
        let tau = std::f64::consts::TAU;
        let beside = [
            0.0,
            f64::MIN_POSITIVE,
            f64::MIN_POSITIVE.next_up(),
            1e-300,
            1e-17,
            2.0_f64.powi(-20),
        ];
        for (a, b) in [(5.0, 3.0), (3.0, 5.0), (5.0, 4.999_999), (4.0, 4.0)] {
            let ellipse = oval(a, b, 0.0, tau);
            let reach = (a * a - b * b).abs() / f64::max(a, b);
            for share in [0.0, 0.25, -0.5, 0.999] {
                for off in beside.into_iter().flat_map(|d| [d, -d]) {
                    let x = share * reach;
                    let (x, y) = if a >= b { (x, off) } else { (off, x) };
                    nearest_of(&ellipse, Point3::new(x, y, 0.0));
                    nearest_of(&ellipse, Point3::new(x, y, 2.0));
                }
            }
        }
    }

    /// One step of `f64` inside the end of the stretch that has two places,
    /// where for these radii rounding takes the cosine or sine of either past 1.
    #[test]
    fn a_place_is_given_at_the_end_of_the_stretch_that_has_two() {
        let tau = std::f64::consts::TAU;
        let (long, short) = (5.0_f64, 2.7);
        let x = ((long * long - short * short) / long).next_down();
        let on_x = Point3::new(x, 0.0, 0.0);
        nearest_of(&oval(long, short, -1.0, 1.0), on_x);
        nearest_of(&oval(short, long, 0.0, tau), Point3::new(0.0, x, 0.0));
    }

    /// An arc that holds only one of the two places gives it, and one that holds
    /// neither gives the nearer of its ends.
    #[test]
    fn an_arc_of_an_ellipse_gives_the_place_that_it_holds() {
        use std::f64::consts::{FRAC_PI_2, PI, TAU};
        for (a, b, turn) in [(5.0, 3.0, 0.0), (3.0, 5.0, FRAC_PI_2)] {
            let on_axis = if a >= b {
                Point3::new(1.0, 0.0, 0.0)
            } else {
                Point3::new(0.0, 1.0, 0.0)
            };
            // The two places are a little short of a quarter turn each side of
            // the end of the longer axis.
            for (from, to) in [
                (turn, turn + PI),
                (turn - PI, turn),
                // Each way round, so that either end is the nearer.
                (turn - 0.3, turn + 0.2),
                (turn - 0.2, turn + 0.3),
                (turn + 2.0, turn + 4.0),
                (turn + TAU - 4.0, turn + TAU - 2.0),
                (turn + PI, turn + TAU + PI - 4.0),
            ] {
                nearest_of(&oval(a, b, from, to), on_axis);
                nearest_of(&oval(a, b, from, to), Point3::new(0.0, 0.0, 0.0));
            }
        }
    }

    #[test]
    fn a_ray_counts_a_corner_once_and_a_horizontal_side_not_at_all() {
        // A diamond with its left and right corners at v = 0, and a ray
        // through each of them.
        let corners = [
            Point2::new(0.0, 0.0),
            Point2::new(1.0, -1.0),
            Point2::new(2.0, 0.0),
            Point2::new(1.0, 1.0),
        ];
        let sides: Vec<_> = (0..4).map(|i| (corners[i], corners[(i + 1) % 4])).collect();
        assert!(crosses_oddly(&sides, Point2::new(0.5, 0.0)).unwrap());
        assert!(!crosses_oddly(&sides, Point2::new(-1.0, 0.0)).unwrap());
        assert!(!crosses_oddly(&sides, Point2::new(3.0, 0.0)).unwrap());
        // A square with a side along the ray.
        let square = [
            Point2::new(0.0, 0.0),
            Point2::new(2.0, 0.0),
            Point2::new(2.0, 2.0),
            Point2::new(0.0, 2.0),
        ];
        let sides: Vec<_> = (0..4).map(|i| (square[i], square[(i + 1) % 4])).collect();
        assert!(!crosses_oddly(&sides, Point2::new(-1.0, 0.0)).unwrap());
        assert!(!crosses_oddly(&sides, Point2::new(-1.0, 2.0)).unwrap());
        assert!(crosses_oddly(&sides, Point2::new(1.0, 1.0)).unwrap());
    }

    #[test]
    fn segments_meet_if_they_have_a_point_in_common() {
        let at = |[a, b, c, d]: [f64; 4]| (Point2::new(a, b), Point2::new(c, d));
        let one = [0.0, 0.0, 4.0, 4.0];
        let up = 2.0_f64.next_up();
        for (other, want) in [
            ([0.0, 4.0, 4.0, 0.0], true),
            // An end on the other, just short of it, and at its end.
            ([4.0, 0.0, 2.0, 2.0], true),
            ([4.0, 0.0, up, 2.0], false),
            ([4.0, 4.0, 5.0, 0.0], true),
            ([4.0_f64.next_up(), 4.0, 5.0, 0.0], false),
            // On one line: a part in common, an end, and nothing.
            ([2.0, 2.0, 6.0, 6.0], true),
            ([4.0, 4.0, 6.0, 6.0], true),
            ([5.0, 5.0, 6.0, 6.0], false),
            // Beside it, with its box across that of the other.
            ([1.0, 0.0, 4.0, 3.0], false),
        ] {
            let [a, b, c, d] = other;
            for other in [other, [c, d, a, b]] {
                assert_eq!(segments_meet(at(one), at(other)), Ok(want), "{other:?}");
                assert_eq!(segments_meet(at(other), at(one)), Ok(want), "{other:?}");
            }
        }
        // Boxes that only share a side.
        let (flat, across) = ([0.0, 2.0, 4.0, 2.0], [2.0, 2.0, 2.0, 5.0]);
        assert_eq!(segments_meet(at(flat), at(across)), Ok(true));
    }
}
