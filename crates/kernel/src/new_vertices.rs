//! The new vertices of a boolean: where the edges of each body meet the faces
//! of the other.

mod approach;
mod lying;
mod merge;

use crate::edge_contacts::touching_contacts;
use crate::face_pairs::{FacePairError, faces_by_id, faces_that_can_meet};
use crate::locate::{boundary_of, foot_on, parameter_on, widened};
use crate::touch::{self, Rules, Touched};
use crate::{BooleanFault, EntityRef, LocateError, Operand, PointInFace, locate_in_face};
use approach::passes;
use geometry::{
    Circle, Curve, Cylinder, Ellipse, GeometryError, Line, Plane, Point3, Surface, Vector3,
};
use intersect::{
    Contact, CurveSurfaceIntersection, CurveSurfacePoint, IntersectError, intersect_curve_surface,
};
use lying::{Shared, shared_stretches, shares_only_points};
use merge::{Group, Node, join};
use numeric::Tolerance;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{PI, TAU};
use topology::{Body, Edge, Face, Handle, StableId, TopologyError, Vertex};

const SIDES: [Operand; 2] = [Operand::First, Operand::Second];

/// An edge of one body, and the parameter on its curve.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub(crate) struct EdgeAt {
    pub(crate) side: Operand,
    pub(crate) edge: Handle<Edge>,
    pub(crate) parameter: f64,
}

/// A vertex that lies on both bodies. At the parameter that is listed for it,
/// each edge is within the vertex's tolerance of its position, or its own.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub(crate) struct NewVertex {
    pub(crate) position: Point3,
    pub(crate) tolerance: Option<f64>,
    pub(crate) old: Vec<(Operand, Handle<Vertex>)>,
    pub(crate) edges: Vec<EdgeAt>,
    pub(crate) faces: Vec<(Operand, Handle<Face>)>,
}

/// Why the new vertices were not made.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum NewVertexError {
    /// What the boolean reports.
    Fault(BooleanFault),
    Topology(TopologyError),
    Geometry(GeometryError),
    Locate(LocateError),
    Intersect(IntersectError),
    /// This edge and this face, the one of the first operand first, are of
    /// kinds that the intersector is not solved for.
    UnsupportedPair {
        first: EntityRef,
        second: EntityRef,
        error: IntersectError,
    },
}

impl From<TopologyError> for NewVertexError {
    fn from(e: TopologyError) -> Self {
        Self::Topology(e)
    }
}

impl From<GeometryError> for NewVertexError {
    fn from(e: GeometryError) -> Self {
        Self::Geometry(e)
    }
}

impl From<LocateError> for NewVertexError {
    fn from(e: LocateError) -> Self {
        Self::Locate(e)
    }
}

impl From<IntersectError> for NewVertexError {
    fn from(e: IntersectError) -> Self {
        match e {
            IntersectError::BudgetExceeded { .. } => Self::Fault(BooleanFault::BudgetExceeded {}),
            e => Self::Intersect(e),
        }
    }
}

impl From<FacePairError> for NewVertexError {
    fn from(e: FacePairError) -> Self {
        match e {
            FacePairError::UnsupportedSurface(face) => {
                Self::Fault(BooleanFault::UnsupportedSurface { face })
            }
            FacePairError::Topology(e) => e.into(),
            FacePairError::Geometry(e) => e.into(),
        }
    }
}

/// An edge of an operand, with its ends in the order its curve runs and the
/// faces it bounds.
struct Bound {
    handle: Handle<Edge>,
    ends: [Handle<Vertex>; 2],
    faces: BTreeSet<StableId>,
}

/// An operand, by ID, so that nothing depends on how it is stored.
struct Shape<'a> {
    body: &'a Body,
    faces: BTreeMap<StableId, Handle<Face>>,
    edges: BTreeMap<StableId, Bound>,
    /// The edges that bound each face.
    around: BTreeMap<StableId, BTreeSet<StableId>>,
}

impl<'a> Shape<'a> {
    fn new(body: &'a Body) -> Result<Self, TopologyError> {
        let mut faces = BTreeMap::new();
        let mut edges: BTreeMap<StableId, Bound> = BTreeMap::new();
        let mut around: BTreeMap<StableId, BTreeSet<StableId>> = BTreeMap::new();
        for handle in faces_by_id(body) {
            let face = body.faces().id(handle)?;
            faces.insert(face, handle);
            for halfedge in boundary_of(body, handle)?.halfedges {
                let edge = body.halfedges().get(halfedge)?.edge();
                let first = body.halfedges().get(body.edges().get(edge)?.halfedge())?;
                let last = body.halfedges().get(first.twin())?;
                let id = body.edges().id(edge)?;
                around.entry(face).or_default().insert(id);
                let bound = edges.entry(id).or_insert(Bound {
                    handle: edge,
                    ends: [first.origin(), last.origin()],
                    faces: BTreeSet::new(),
                });
                bound.faces.insert(face);
            }
        }
        Ok(Self {
            body,
            faces,
            edges,
            around,
        })
    }

    fn id_of(&self, edge: Handle<Edge>) -> Result<StableId, TopologyError> {
        self.body.edges().id(edge)
    }

    /// The edges that bound `face`.
    fn bounding(&self, face: StableId) -> impl Iterator<Item = (StableId, &Bound)> {
        let ids = self.around.get(&face).into_iter().flatten();
        ids.map(|&id| (id, &self.edges[&id]))
    }
}

/// A place where an edge of one operand meets a face of the other.
struct Hit {
    /// The operand of the edge.
    side: usize,
    edge: StableId,
    face: StableId,
    parameter: f64,
    at: Point3,
    stored: Option<f64>,
    /// The edge of the face that the point is on, and the parameter nearest to
    /// the point.
    on_edge: Option<(StableId, f64)>,
    /// The vertex of the face that the point is on.
    corner: Option<Handle<Vertex>>,
}

/// Whether a curve whose tangent is at this slope to a surface (the cosine of
/// its angle to the normal) runs along it: it rises by no more than the
/// tolerance in the length of the guard band (`<=`).
fn runs_along(slope: f64) -> bool {
    slope.abs() <= 1.0 / Tolerance::GUARD_BAND
}

/// For each operand, its edges with the faces of the other that each can meet.
type ToMeet = [BTreeSet<(StableId, StableId)>; 2];

/// The hits of the edges against the faces, the edges that lie in the carrier
/// of one, and what was met.
type Met = (Vec<Hit>, Vec<(usize, StableId, StableId)>, ToMeet);

/// The touches are added to `touched`, which keeps them if a later pair is
/// refused.
fn meet(
    shapes: &[Shape; 2],
    rules: impl Into<Rules>,
    touched: &mut Vec<Touched>,
) -> Result<Met, NewVertexError> {
    let rules = rules.into();
    let tolerance = rules.tolerance;
    let [first, second] = shapes;
    let mut todo = ToMeet::default();
    for (a, b) in faces_that_can_meet(first.body, second.body, tolerance)? {
        let ids = [first.body.faces().id(a)?, second.body.faces().id(b)?];
        for side in 0..2 {
            let edges = shapes[side].bounding(ids[side]);
            todo[side].extend(edges.map(|(edge, _)| (edge, ids[1 - side])));
        }
    }

    let (mut hits, mut lying) = (Vec::new(), Vec::new());
    for (side, pairs) in todo.iter().enumerate() {
        let (shape, other) = (&shapes[side], &shapes[1 - side]);
        for &(edge_id, face_id) in pairs {
            let edge = shape.body.edges().get(shape.edges[&edge_id].handle)?;
            let face = other.faces[&face_id];
            let surface = other.body.faces().get(face)?.surface();
            let at = widened(tolerance, edge.tolerance())?;
            let mut names = [EntityRef::edge(edge_id), EntityRef::face(face_id)];
            if side == 1 {
                names.reverse();
            }
            let [first, second] = names;
            let found =
                intersect_curve_surface(edge.curve(), surface, at).map_err(
                    |error| match error {
                        IntersectError::UnsupportedCurve | IntersectError::UnsupportedSurface => {
                            NewVertexError::UnsupportedPair {
                                first,
                                second,
                                error,
                            }
                        }
                        error => error.into(),
                    },
                )?;
            if let CurveSurfaceIntersection::LiesIn { .. } = found {
                lying.push((side, edge_id, face_id));
                continue;
            }
            for hit in found.points() {
                let place = locate_in_face(other.body, face, hit.point, at)?;
                if place == PointInFace::Outside {
                    continue;
                }
                if hit.contact == Contact::Tangent && touches(edge.curve(), surface, hit, at)? {
                    // Only a touch of two faces that has this point inside the
                    // other face is answered.
                    let beside: Vec<_> = shape.edges[&edge_id]
                        .faces
                        .iter()
                        .map(|id| shape.faces[id])
                        .collect();
                    let of = (shape.edges[&edge_id].handle, beside.as_slice());
                    let bodies = [shapes[0].body, shapes[1].body];
                    let from = (side, edge_id, face_id);
                    let at = (face, hit.point, place);
                    let found = touch::inside(bodies, of, at, from, rules)?;
                    let Some(found) = found else {
                        return Err(NewVertexError::Fault(BooleanFault::TangentContact {
                            first,
                            second,
                        }));
                    };
                    let dropped = found.crosses_stood(edge.curve())?;
                    touched.push(found);
                    if dropped {
                        continue;
                    }
                }
                let of = (side, edge_id, face_id);
                let point = (hit.parameter, hit.point);
                hits.push(hit_at(other, of, point, place, edge.tolerance(), at)?);
            }
        }
    }
    Ok((hits, lying, todo))
}

/// The refusal of the first touch of two faces that is taken up, if any is.
pub(crate) fn first_touch(
    first: &Body,
    second: &Body,
    tolerance: Tolerance,
) -> Option<BooleanFault> {
    let shapes = [Shape::new(first).ok()?, Shape::new(second).ok()?];
    let mut touched = Vec::new();
    // What stops the rest of the step does not matter here.
    let _ = meet(&shapes, tolerance, &mut touched);
    let met = touched.first().map(Touched::refusal);
    met.or_else(|| first_stood(first, second, tolerance))
}

/// The refusal of the first two faces with a contact that stands for the line
/// where they touch, if any do.
fn first_stood(first: &Body, second: &Body, tolerance: Tolerance) -> Option<BooleanFault> {
    let bodies = [first, second];
    let (vertices, contacts) = touching_contacts(first, second, tolerance).ok()?;
    let mut faces = contacts.iter().filter_map(|contact| {
        touch::stood_faces(bodies, contact, &vertices, tolerance)
            .ok()?
            .into_iter()
            .next()
    });
    let [f, g] = faces.next()?;
    Some(BooleanFault::TangentContact {
        first: EntityRef::face(first.faces().id(f).ok()?),
        second: EntityRef::face(second.faces().id(g).ok()?),
    })
}

/// The hit of an edge on a face of `other` at a point that is at `place`.
fn hit_at(
    other: &Shape,
    (side, edge, face): (usize, StableId, StableId),
    (parameter, at): (f64, Point3),
    place: PointInFace,
    stored: Option<f64>,
    reach: Tolerance,
) -> Result<Hit, NewVertexError> {
    let corner = match place {
        PointInFace::OnVertex(vertex) => Some(vertex),
        _ => None,
    };
    let on_edge = match place {
        PointInFace::OnEdge(on) => {
            let curve = other.body.edges().get(on)?.curve();
            Some((other.id_of(on)?, parameter_on(curve, at, reach)?))
        }
        _ => None,
    };
    Ok(Hit {
        side,
        edge,
        face,
        parameter,
        at,
        stored,
        on_edge,
        corner,
    })
}

/// A hit for each end of a lying edge that is not outside the face. Where two
/// edges run along one another, no crossing gives the vertex at such an end.
fn lying_ends(
    shapes: &[Shape; 2],
    lying: &[(usize, StableId, StableId)],
    tolerance: Tolerance,
) -> Result<Vec<Hit>, NewVertexError> {
    let mut hits = Vec::new();
    for &(side, edge_id, face_id) in lying {
        let (shape, other) = (&shapes[side], &shapes[1 - side]);
        let edge = shape.body.edges().get(shape.edges[&edge_id].handle)?;
        let at = widened(tolerance, edge.tolerance())?;
        let domain = edge.curve().domain();
        for parameter in [domain.start(), domain.end()] {
            let point = edge.curve().evaluate(parameter)?;
            let place = locate_in_face(other.body, other.faces[&face_id], point, at)?;
            if place != PointInFace::Outside {
                let of = (side, edge_id, face_id);
                let end = (parameter, point);
                hits.push(hit_at(other, of, end, place, edge.tolerance(), at)?);
            }
        }
    }
    Ok(hits)
}

/// How far two circles are from being one: the difference of the radii, the
/// distance between the centres, and the larger radius times the sine of the
/// angle between their planes.
pub(crate) fn circles_apart(one: &Circle, other: &Circle) -> f64 {
    let [a, b] = [one.frame(), other.frame()];
    let radii = (one.radius() - other.radius()).abs();
    let centres = (a.origin() - b.origin()).length();
    let tilt = a.z_axis().cross(b.z_axis()).length();
    radii + centres + one.radius().max(other.radius()) * tilt
}

/// Whether two circle edges are within `reach` of one another for a stretch:
/// their circles are one, strictly, and one of the edges is a whole turn, or
/// the middle between two neighbouring ends that they share, going round, is on
/// both.
fn arcs_run_together(
    one: &Circle,
    other: &Circle,
    reach: Tolerance,
) -> Result<bool, NewVertexError> {
    if circles_apart(one, other) >= reach.linear() {
        return Ok(false);
    }
    // The ends that they share, each with its angle on `one`, on from the start
    // of its domain.
    let (frame, domain) = (one.frame(), one.domain());
    let turned = |angle: f64| domain.start() + (angle - domain.start()).rem_euclid(TAU);
    let mut shared = Vec::new();
    for (arc, onto) in [(one, other), (other, one)] {
        let ends = arc.domain();
        let [start, end] = [arc.evaluate(ends.start())?, arc.evaluate(ends.end())?];
        if ends.length() > PI && start.coincides_with(end, reach) {
            return Ok(true);
        }
        for point in [start, end] {
            if point.coincides_with(foot_on(onto, point, reach)?, reach) {
                let out = point - frame.origin();
                let angle = out.dot(frame.y_axis()).atan2(out.dot(frame.x_axis()));
                shared.push((turned(angle), point));
            }
        }
    }
    shared.sort_by(|a, b| a.0.total_cmp(&b.0));
    let after = shared.iter().skip(1).copied();
    let round = shared.first().map(|&(angle, point)| (angle + TAU, point));
    for (&(from, a), (to, b)) in shared.iter().zip(after.chain(round)) {
        let middle = turned(0.5 * (from + to));
        // Past the end of its domain, `one` is not there.
        if a.coincides_with(b, reach) || domain.check(middle).is_err() {
            continue;
        }
        let middle = one.evaluate(middle)?;
        if middle.coincides_with(foot_on(other, middle, reach)?, reach) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether two straight edges, or two circle edges, are within `reach` of one
/// another for a stretch that is as long as that or more.
fn run_together(
    one: &(dyn Curve + Send + Sync),
    other: &(dyn Curve + Send + Sync),
    reach: Tolerance,
) -> Result<bool, NewVertexError> {
    let circles = [one, other].map(|curve| curve.as_any().downcast_ref::<Circle>());
    if let [Some(one), Some(other)] = circles {
        return arcs_run_together(one, other, reach);
    }
    if !one.as_any().is::<Line>() || !other.as_any().is::<Line>() {
        return Ok(false);
    }
    let mut shared: Vec<Point3> = Vec::new();
    for (curve, onto) in [(one, other), (other, one)] {
        let domain = curve.domain();
        for end in [domain.start(), domain.end()] {
            let point = curve.evaluate(end)?;
            if point.coincides_with(foot_on(onto, point, reach)?, reach) {
                shared.push(point);
            }
        }
    }
    Ok(shared
        .iter()
        .any(|&a| shared.iter().any(|&b| !a.coincides_with(b, reach))))
}

/// A point for each place where an edge passes within the tolerance of an edge
/// of a face that it can meet, and has none yet: its crossings of the faces at
/// that edge may both be far from there.
fn passing(
    shapes: &[Shape; 2],
    todo: &ToMeet,
    met: &[Hit],
    lying: &[(usize, StableId, StableId)],
    tolerance: Tolerance,
) -> Result<Vec<Hit>, NewVertexError> {
    let lies = |side, edge| lying.iter().any(|&(s, e, _)| (s, e) == (side, edge));
    let mut found = Vec::new();
    for (side, pairs) in todo.iter().enumerate() {
        let (shape, other) = (&shapes[side], &shapes[1 - side]);
        // Each edge of the other body once, with one of the faces it bounds.
        let near: BTreeMap<(StableId, StableId), StableId> = pairs
            .iter()
            .flat_map(|&(edge, face)| other.bounding(face).map(move |(on, _)| ((edge, on), face)))
            .collect();
        for ((edge_id, on_id), face_id) in near {
            let edge = shape.body.edges().get(shape.edges[&edge_id].handle)?;
            let on = other.body.edges().get(other.edges[&on_id].handle)?;
            let reach = widened(widened(tolerance, edge.tolerance())?, on.tolerance())?;
            // Two edges that run together have no one place where they pass,
            // and the ends of the one that lies give their vertices.
            if (lies(side, edge_id) || lies(1 - side, on_id))
                && run_together(edge.curve(), on.curve(), reach)?
            {
                continue;
            }
            for (parameter, on_parameter) in passes(edge.curve(), on.curve(), reach)? {
                let at = edge.curve().evaluate(parameter)?;
                if !crossed(shapes, met, (side, edge_id), on_id, at, reach) {
                    found.push(Hit {
                        side,
                        edge: edge_id,
                        face: face_id,
                        parameter,
                        at,
                        stored: edge.tolerance(),
                        on_edge: Some((on_id, on_parameter)),
                        corner: None,
                    });
                }
            }
        }
    }
    Ok(found)
}

/// Whether a crossing of the two edges, found from either, stands for a point
/// where they pass: one within the guard band of it that is on the other edge,
/// or on a vertex at its end.
fn crossed(
    shapes: &[Shape; 2],
    met: &[Hit],
    (side, edge): (usize, StableId),
    on: StableId,
    at: Point3,
    reach: Tolerance,
) -> bool {
    met.iter().any(|hit| {
        let of = |from: usize, edge: StableId, other: StableId| {
            let ends = &shapes[1 - from].edges[&other].ends;
            hit.side == from
                && hit.edge == edge
                && (hit.on_edge.is_some_and(|(on, _)| on == other)
                    || hit.corner.is_some_and(|corner| ends.contains(&corner)))
        };
        (of(side, edge, on) || of(1 - side, on, edge))
            && (hit.at - at).length() <= reach.guard_band()
    })
}

/// Whether a point marked as a touch is one. An end of an edge that only stops
/// on a surface is marked so too, and is one only if the edge runs along it.
fn touches(
    curve: &(dyn Curve + Send + Sync),
    surface: &(dyn Surface + Send + Sync),
    hit: &CurveSurfacePoint,
    at: Tolerance,
) -> Result<bool, NewVertexError> {
    let domain = curve.domain();
    if hit.parameter != domain.start() && hit.parameter != domain.end() {
        return Ok(true);
    }
    let along: Vector3 = curve.tangent(hit.parameter, at)?;
    let normal = surface.normal(hit.uv.u, hit.uv.v)?;
    Ok(runs_along(along.dot(normal) / along.length()))
}

/// Refuses an edge that lies in the carrier of a face and reaches it, at an
/// end, where it meets another face, or by passing an edge of the face, unless
/// it only touches it at points, or runs along it at the session tolerance and
/// is straight, or `curved` is set and it is a circle or ellipse in a flat face,
/// or a circle in a wall whose stretches are all inside it or along circle edges
/// of it: such a stretch is judged as a contact.
fn check_lying(
    shapes: &[Shape; 2],
    hits: &[Hit],
    lying: &[(usize, StableId, StableId)],
    tolerance: Tolerance,
    curved: bool,
) -> Result<(), NewVertexError> {
    for &(side, edge_id, face_id) in lying {
        let (shape, other) = (&shapes[side], &shapes[1 - side]);
        let edge = shape.body.edges().get(shape.edges[&edge_id].handle)?;
        let face = other.faces[&face_id];
        let at = widened(tolerance, edge.tolerance())?;
        let domain = edge.curve().domain();
        let mut points = vec![
            edge.curve().evaluate(domain.start())?,
            edge.curve().evaluate(domain.end())?,
        ];
        let cuts = hits.iter().filter(|h| h.side == side && h.edge == edge_id);
        points.extend(cuts.map(|h| h.at));
        let mut contacts = Vec::new();
        for point in points {
            if locate_in_face(other.body, face, point, at)? != PointInFace::Outside {
                contacts.push(point);
            }
        }
        // Both faces at an edge of the face may be crossed far from that edge.
        let bounds = other
            .bounding(face_id)
            .map(|(_, bound)| other.body.edges().get(bound.handle))
            .collect::<Result<Vec<_>, _>>()?;
        for on in &bounds {
            for (t, _) in passes(edge.curve(), on.curve(), widened(at, on.tolerance())?)? {
                contacts.push(edge.curve().evaluate(t)?);
            }
        }
        let surface = other.body.faces().get(face)?.surface().as_any();
        let flat = surface.is::<Plane>();
        let face = (other.body, face);
        let curve = edge.curve();
        let any = curve.as_any();
        let conic = any.is::<Circle>() || any.is::<Ellipse>();
        let can_run = any.is::<Line>() || curved && conic && flat;
        let in_wall = curved && any.is::<Circle>() && surface.is::<Cylinder>();
        if !contacts.is_empty()
            && !shares_only_points(face, curve, &bounds, &contacts, tolerance, at)?
            && !match shared_stretches(face, curve, &bounds, tolerance)? {
                Shared::Nowhere => false,
                Shared::InsideOrAlongCircles => can_run || in_wall,
                Shared::AlongAnother => can_run,
            }
        {
            return Err(NewVertexError::Fault(BooleanFault::EdgeOnFace {
                edge: EntityRef::edge(edge_id),
                face: EntityRef::face(face_id),
            }));
        }
    }
    Ok(())
}

/// The operand and handle of each vertex among the nodes.
type OldVertices = Vec<(usize, Handle<Vertex>)>;

/// A hit, as the joining sees it. An edge that the point is on is cut at its
/// nearest point, so the vertex must cover that too.
fn hit_node(shapes: &[Shape; 2], hit: &Hit) -> Result<Node, NewVertexError> {
    let mut of = [None; 2];
    of[hit.side] = Some(EntityRef::edge(hit.edge));
    of[1 - hit.side] = Some(EntityRef::face(hit.face));
    let mut reach = Vec::new();
    if let Some((on, parameter)) = hit.on_edge {
        let other = &shapes[1 - hit.side];
        let edge = other.body.edges().get(other.edges[&on].handle)?;
        of[1 - hit.side] = Some(EntityRef::edge(on));
        reach.push((edge.curve().evaluate(parameter)?, edge.tolerance()));
    }
    Ok(Node {
        at: hit.at,
        stored: hit.stored,
        old: None,
        of,
        reach,
    })
}

/// The points of the hits, then every vertex of both operands.
fn nodes(shapes: &[Shape; 2], hits: &[Hit]) -> Result<(Vec<Node>, OldVertices), NewVertexError> {
    let mut nodes = hits
        .iter()
        .map(|hit| hit_node(shapes, hit))
        .collect::<Result<Vec<_>, _>>()?;
    let mut old = Vec::new();
    for (side, shape) in shapes.iter().enumerate() {
        let mut ends: BTreeMap<StableId, Vec<(Point3, Option<f64>)>> = BTreeMap::new();
        for bound in shape.edges.values() {
            let edge = shape.body.edges().get(bound.handle)?;
            let domain = edge.curve().domain();
            for (vertex, end) in bound.ends.into_iter().zip([domain.start(), domain.end()]) {
                let reach = (edge.curve().evaluate(end)?, edge.tolerance());
                ends.entry(shape.body.vertices().id(vertex)?)
                    .or_default()
                    .push(reach);
            }
        }
        let mut vertices = Vec::new();
        for (handle, vertex) in shape.body.vertices().iter() {
            vertices.push((shape.body.vertices().id(handle)?, handle, vertex));
        }
        vertices.sort_by_key(|&(id, ..)| id);
        for (id, handle, vertex) in vertices {
            let mut of = [None; 2];
            of[side] = Some(EntityRef::vertex(id));
            nodes.push(Node {
                at: vertex.position(),
                stored: vertex.tolerance(),
                old: Some(side),
                of,
                reach: ends.remove(&id).unwrap_or_default(),
            });
            old.push((side, handle));
        }
    }
    Ok((nodes, old))
}

/// What a vertex is on: its old vertices, the edges through it and the faces
/// around them.
fn describe(
    shapes: &[Shape; 2],
    group: &Group,
    hits: &[&Hit],
    old: OldVertices,
) -> Result<NewVertex, TopologyError> {
    let mut edges: BTreeMap<(usize, StableId), f64> = BTreeMap::new();
    // An edge that ends at an old vertex is on it at that end.
    for &(side, vertex) in &old {
        for (&id, bound) in &shapes[side].edges {
            let domain = shapes[side]
                .body
                .edges()
                .get(bound.handle)?
                .curve()
                .domain();
            for (end, parameter) in bound.ends.into_iter().zip([domain.start(), domain.end()]) {
                if end == vertex {
                    edges.entry((side, id)).or_insert(parameter);
                }
            }
        }
    }
    let ended: BTreeSet<_> = edges.keys().copied().collect();
    let mut faces: BTreeSet<(usize, StableId)> = BTreeSet::new();
    for hit in hits {
        faces.insert((1 - hit.side, hit.face));
        let key = (hit.side, hit.edge);
        if !ended.contains(&key) {
            let parameter = edges.entry(key).or_insert(hit.parameter);
            *parameter = parameter.min(hit.parameter);
        }
    }
    // An edge that a point is on may have no hit of its own.
    for hit in hits {
        if let Some((on, parameter)) = hit.on_edge {
            edges.entry((1 - hit.side, on)).or_insert(parameter);
        }
    }
    for &(side, id) in edges.keys() {
        faces.extend(
            shapes[side].edges[&id]
                .faces
                .iter()
                .map(|&face| (side, face)),
        );
    }
    Ok(NewVertex {
        position: group.at,
        tolerance: group.tolerance,
        old: old.into_iter().map(|(side, v)| (SIDES[side], v)).collect(),
        edges: edges
            .into_iter()
            .map(|((side, id), parameter)| EdgeAt {
                side: SIDES[side],
                edge: shapes[side].edges[&id].handle,
                parameter,
            })
            .collect(),
        faces: faces
            .into_iter()
            .map(|(side, id)| (SIDES[side], shapes[side].faces[&id]))
            .collect(),
    })
}

/// The vertices of a boolean of `first` and `second` that lie on both: where an
/// edge of one meets a face of the other, inside it or on its boundary, or
/// passes within the tolerance of an edge of it, joined with each other and with
/// the vertices of both. They are in the order of
/// their positions, by x, then y, then z, and what each is on is in the order
/// of the operand and then the ID.
///
/// Both bodies must have passed [`check_operands`](crate::check_operands) at
/// `tolerance`. These are what the boolean has before it looks at the
/// contacts, and bodies that cross along a stretch are refused.
#[cfg(test)]
pub(crate) fn new_vertices(
    first: &Body,
    second: &Body,
    tolerance: Tolerance,
) -> Result<Vec<NewVertex>, NewVertexError> {
    Ok(crate::edge_contacts::touching_contacts(first, second, tolerance)?.0)
}

/// For each operand, its edges with the faces of the other that each can meet,
/// and whether the edge lies in the carrier of the face.
pub(crate) type Near = [Vec<(Handle<Edge>, Handle<Face>, bool)>; 2];

/// The vertices of a boolean, with straight edges let run along faces and
/// edges, and a vertex at each end of such a stretch. A curved edge that shares
/// a stretch with a face is refused, but if `curved` is set, a circle or
/// ellipse in a flat face is let run in it too, and a circle in a wall or along
/// circle edges of it. With them, the points where faces touch.
pub(crate) fn new_vertices_along(
    first: &Body,
    second: &Body,
    rules: impl Into<Rules>,
    curved: bool,
) -> Result<(Vec<NewVertex>, Near, Vec<Touched>), NewVertexError> {
    let rules = rules.into();
    let tolerance = rules.tolerance;
    let shapes = [Shape::new(first)?, Shape::new(second)?];
    let mut touched = Vec::new();
    let (mut hits, lying, todo) = meet(&shapes, rules, &mut touched)?;
    check_lying(&shapes, &hits, &lying, tolerance, curved)?;
    hits.extend(lying_ends(&shapes, &lying, tolerance)?);
    hits.extend(passing(&shapes, &todo, &hits, &lying, tolerance)?);
    let near = [0, 1].map(|side| {
        let handles = |&(edge, face): &(StableId, StableId)| {
            (
                shapes[side].edges[&edge].handle,
                shapes[1 - side].faces[&face],
                lying.contains(&(side, edge, face)),
            )
        };
        todo[side].iter().map(handles).collect()
    });
    Ok((vertices_of(&shapes, &hits, tolerance)?, near, touched))
}

/// The hits and the vertices of both operands, joined.
fn vertices_of(
    shapes: &[Shape; 2],
    hits: &[Hit],
    tolerance: Tolerance,
) -> Result<Vec<NewVertex>, NewVertexError> {
    let (nodes, old) = nodes(shapes, hits)?;
    let mut found = Vec::new();
    for group in join(&nodes, tolerance)? {
        let on: Vec<&Hit> = group.members.iter().filter_map(|&i| hits.get(i)).collect();
        let olds: Vec<_> = group
            .members
            .iter()
            .filter_map(|&i| old.get(i.checked_sub(hits.len())?).copied())
            .collect();
        let of_both = [0, 1]
            .iter()
            .all(|&side| olds.iter().any(|&(s, _)| s == side));
        if !on.is_empty() || of_both {
            found.push(describe(shapes, &group, &on, olds)?);
        }
    }
    Ok(found)
}

#[cfg(test)]
mod tests;
