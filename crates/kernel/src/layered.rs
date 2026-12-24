//! The one routine that makes extruded, lofted and swept bodies: rings of
//! edges stacked in layers, with side faces between them. A cap at each end
//! makes a solid. Without them it is a sheet, open at both ends.

use crate::boolean::counts;
use crate::report::{EntityRef, Entry, Report};
use geometry::{Point3, Surface};
use std::collections::BTreeSet;
use std::fmt;
use std::sync::Arc;
use topology::{
    Body, BodyKind, Corner, EdgeGeometry, Face, FaceGeometry, HalfEdge, Handle, IdSource,
    TopologyError,
};

/// The fewest segments a ring can have: one closed edge.
const MIN_SEGMENTS: usize = 1;

/// The surface of one face, and whether its normal points out of the solid, or
/// to the front of the sheet.
#[derive(Clone)]
#[non_exhaustive]
pub struct LayeredSurface {
    surface: Arc<dyn Surface + Send + Sync>,
    same_sense: bool,
}

impl LayeredSurface {
    pub fn new(surface: Arc<dyn Surface + Send + Sync>, same_sense: bool) -> Self {
        Self {
            surface,
            same_sense,
        }
    }

    /// The same surface, facing the other way.
    pub(crate) fn turned_over(&self) -> Self {
        Self {
            surface: self.surface.clone(),
            same_sense: !self.same_sense,
        }
    }
}

/// The points and edges of one ring.
#[non_exhaustive]
pub struct LayeredRing {
    points: Vec<Point3>,
    edges: Vec<EdgeGeometry>,
}

impl LayeredRing {
    /// Edge `i` runs from point `i` to point `i + 1`, and the last one back to
    /// point 0, so a ring of one point has one closed edge. The ring goes
    /// anticlockwise seen from the end of the stack.
    ///
    /// The `along` p-curve of each edge is on the face after the ring (a side,
    /// or the end cap), and `against` on the face before it (the start cap, or
    /// a side). A sheet has no face past its ends: there, give the edge's other
    /// p-curve again. It is not read.
    pub fn new(points: Vec<Point3>, edges: Vec<EdgeGeometry>) -> Self {
        Self { points, edges }
    }
}

/// What joins two neighbouring rings: the uprights and the side surfaces.
#[non_exhaustive]
pub struct LayeredSides {
    uprights: Vec<EdgeGeometry>,
    surfaces: Vec<LayeredSurface>,
}

impl LayeredSides {
    /// Upright `i` runs from point `i` of the earlier ring to point `i` of the
    /// later one. Side `i` is between edge `i` of both, so it has uprights `i`
    /// and `i + 1`.
    ///
    /// The `along` p-curve of upright `i` is on side `i - 1` (the last side for
    /// upright 0), and `against` on side `i`. With one segment both are on side
    /// 0, and the upright is its seam: `along` is where the side ends, going
    /// round with the ring, and `against` where it starts.
    pub fn new(uprights: Vec<EdgeGeometry>, surfaces: Vec<LayeredSurface>) -> Self {
        Self { uprights, surfaces }
    }
}

/// All the geometry of a layered body, for [`build_layered`].
#[non_exhaustive]
pub struct LayeredGeometry {
    start: LayeredRing,
    /// The sides of each layer, with the ring at its end. A sheet has at least
    /// one. The caps of a solid with none share the start ring.
    layers: Vec<(LayeredSides, LayeredRing)>,
    /// At the start and at the end. A sheet has none.
    caps: Option<[LayeredSurface; 2]>,
}

impl LayeredGeometry {
    /// A solid of one layer, with a cap at each end.
    /// [`with_layer`](Self::with_layer) adds more.
    pub fn solid(
        start: LayeredRing,
        start_cap: LayeredSurface,
        sides: LayeredSides,
        end: LayeredRing,
        end_cap: LayeredSurface,
    ) -> Self {
        Self {
            start,
            layers: vec![(sides, end)],
            caps: Some([start_cap, end_cap]),
        }
    }

    /// A solid of any number of layers.
    pub(crate) fn stack(
        start: LayeredRing,
        layers: Vec<(LayeredSides, LayeredRing)>,
        caps: [LayeredSurface; 2],
    ) -> Self {
        Self {
            start,
            layers,
            caps: Some(caps),
        }
    }

    /// A sheet of one layer, open at both ends.
    /// [`with_layer`](Self::with_layer) adds more.
    pub fn sheet(start: LayeredRing, sides: LayeredSides, end: LayeredRing) -> Self {
        Self {
            start,
            layers: vec![(sides, end)],
            caps: None,
        }
    }

    /// Adds a layer past the end. The ring that was the end is then between two
    /// layers, and a solid's end cap closes the new `end`.
    ///
    /// Every ring has the p-curves of the finished stack: the `along` p-curves
    /// of a ring that another layer follows are on that layer's sides, not on
    /// the end cap.
    #[must_use]
    pub fn with_layer(mut self, sides: LayeredSides, end: LayeredRing) -> Self {
        self.layers.push((sides, end));
        self
    }

    /// Checks every list against the points of the start ring, and returns the
    /// number of segments.
    fn segments(&self) -> Result<usize, LayeredError> {
        let segments = self.start.points.len();
        if segments < MIN_SEGMENTS {
            return Err(LayeredError::TooFewSegments {
                found: segments,
                minimum: MIN_SEGMENTS,
            });
        }
        let first = (LayeredPart::RingEdges { ring: 0 }, self.start.edges.len());
        let layers = self.layers.iter().enumerate();
        let later = layers.flat_map(|(layer, (sides, end))| {
            let ring = layer + 1;
            [
                (LayeredPart::RingPoints { ring }, end.points.len()),
                (LayeredPart::RingEdges { ring }, end.edges.len()),
                (LayeredPart::Uprights { layer }, sides.uprights.len()),
                (LayeredPart::Sides { layer }, sides.surfaces.len()),
            ]
        });
        let mut lists = std::iter::once(first).chain(later);
        match lists.find(|&(_, found)| found != segments) {
            Some((part, found)) => Err(LayeredError::WrongCount {
                part,
                found,
                expected: segments,
            }),
            None => Ok(segments),
        }
    }
}

/// What an entity of a layered body is. Rings and layers are numbered from 0 at
/// the start; layer `k` is between rings `k` and `k + 1`.
///
/// The request of a layered body is the segments of its ring. The entry of a
/// side or a ring edge names its segment `i`. That of an upright or a vertex
/// names its point `i`, where segment `i` starts. A cap names nothing.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum LayeredRole {
    /// The face that closes the start of a solid.
    StartCap,
    /// The face that closes the end of a solid.
    EndCap,
    /// A side face.
    Side { layer: usize },
    /// An edge of a ring. After a full turn, which has ring 0 only, the seam of a
    /// side.
    RingEdge { ring: usize },
    /// An edge from one ring to the next, along the path of its point. With one
    /// segment, the seam of the layer's side. After a full turn, the closed circle
    /// of its point.
    Upright { layer: usize },
    /// A vertex of a ring.
    RingVertex { ring: usize },
}

/// One of the lists in a [`LayeredGeometry`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum LayeredPart {
    RingPoints { ring: usize },
    RingEdges { ring: usize },
    Uprights { layer: usize },
    Sides { layer: usize },
}

impl fmt::Display for LayeredPart {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::RingPoints { ring } => write!(f, "points of ring {ring}"),
            Self::RingEdges { ring } => write!(f, "edges of ring {ring}"),
            Self::Uprights { layer } => write!(f, "uprights of layer {layer}"),
            Self::Sides { layer } => write!(f, "sides of layer {layer}"),
        }
    }
}

/// Why a layered body was not built.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum LayeredError {
    /// The start ring has `found` points; exactly `minimum` is accepted.
    #[non_exhaustive]
    TooFewSegments { found: usize, minimum: usize },
    /// A list does not have one item for each point of the start ring.
    #[non_exhaustive]
    WrongCount {
        part: LayeredPart,
        found: usize,
        expected: usize,
    },
    /// An Euler operator failed, such as for a point that is not finite.
    Topology(TopologyError),
}

impl fmt::Display for LayeredError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::TooFewSegments { found, minimum } => {
                write!(f, "ring has {found} segments, expected at least {minimum}")
            }
            Self::WrongCount {
                part,
                found,
                expected,
            } => write!(f, "{found} {part}, expected {expected}"),
            Self::Topology(error) => error.fmt(f),
        }
    }
}

impl std::error::Error for LayeredError {}

impl From<TopologyError> for LayeredError {
    fn from(error: TopologyError) -> Self {
        Self::Topology(error)
    }
}

/// A layered body and its change report.
#[non_exhaustive]
pub struct LayeredBody {
    body: Body,
    report: Report<LayeredRole>,
}

impl LayeredBody {
    pub(crate) fn from_parts(body: Body, report: Report<LayeredRole>) -> Self {
        Self { body, report }
    }

    pub fn body(&self) -> &Body {
        &self.body
    }

    /// Where each face, edge and vertex came from. There are no operands, so
    /// every entry is [`Entry::Made`].
    pub fn report(&self) -> &Report<LayeredRole> {
        &self.report
    }

    /// The body and its report, by value.
    pub fn into_parts(self) -> (Body, Report<LayeredRole>) {
        (self.body, self.report)
    }

    /// Turns the body inside out. Every entity keeps its ID, so the report
    /// stays true.
    pub(crate) fn invert(&mut self) -> Result<(), LayeredError> {
        Ok(self.body.invert()?)
    }
}

impl fmt::Debug for LayeredBody {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "LayeredBody {{ body: {} }}", counts(&self.body))
    }
}

/// Builds a layered body from its geometry, through Euler operators alone, with
/// IDs from `ids`.
///
/// It guarantees the structure and not the geometry, as the operators do. That
/// the curves, p-curves and surfaces meet, and that the rings agree with the
/// face senses, is for the caller to check with [`Body::validate_geometry`].
/// Neither it nor [`Body::validate`] finds a solid that is inside out as a
/// whole, with rings and senses both turned: check that [`Body::volume`] is
/// positive. Nor do they find a stack that folds back through itself, whose
/// volume can be positive too: give the rings in their order along the stack.
/// The rings of a sheet may go either way round: that says which side is its
/// front, and [`Body::invert`] turns it over.
///
/// A ring must not shrink to a point, with edges that all stay there, such as a
/// spline whose control points are equal. `validate` refuses such a ring only at
/// the start or end of a solid, where it leaves a cap with no area. Between two
/// layers it passes every check, in a solid as in a sheet, and the volume of a
/// solid pinched there looks right. At an end of a sheet it passes too.
///
/// Fails with [`LayeredError::TooFewSegments`] for a start ring with no points,
/// [`LayeredError::WrongCount`] if a list does not match the start ring's
/// points, or [`LayeredError::Topology`] if a point is not finite or the body
/// has no room or no IDs left.
pub fn build_layered(
    geometry: LayeredGeometry,
    ids: IdSource,
) -> Result<LayeredBody, LayeredError> {
    let segments = geometry.segments()?;
    let LayeredGeometry {
        start,
        layers,
        caps,
    } = geometry;
    // The operators need a face at each end. A sheet's are removed once its
    // sides are there, so any surface does for them.
    let [start_cap, end_cap] = match &caps {
        Some([start, end]) => [start, end],
        None => [&layers[0].0.surfaces[0]; 2],
    };
    // The face past a ring is the end cap, or starts as the last side of the
    // layer there: `add_layer` cuts the other sides off it.
    let past = |ring: usize| {
        let layer = layers.get(ring);
        let face = layer.map_or(end_cap, |(sides, _)| &sides.surfaces[segments - 1]);
        face.surface.clone()
    };

    let mut body = Body::new(ids);
    let start_loop = body.make_vertex_face_shell(start.points[0], start_cap.surface.clone())?;
    let feet = close_ring(&mut body, Corner::LoneVertex(start_loop), &start, past(0))?;
    let (mut rings, mut risers) = (vec![feet], Vec::with_capacity(layers.len()));
    let mut below = &start;
    for (layer, (sides, end)) in layers.iter().enumerate() {
        let past = past(layer + 1);
        let [heads, rising] = add_layer(&mut body, &rings[layer], below, sides, end, past)?;
        rings.push(heads);
        risers.push(rising);
        below = end;
    }

    let mut report = Report::new();
    let mut made = |entity, role, index: Option<usize>| {
        let entry = Entry::Made {
            role,
            from: BTreeSet::new(),
            request: index.into_iter().collect(),
        };
        report.set(entity, entry);
    };
    for (ring, halfedges) in rings.iter().enumerate() {
        for (i, &halfedge) in halfedges.iter().enumerate() {
            let halfedge = body.halfedges().get(halfedge)?;
            let vertex = EntityRef::vertex(body.vertices().id(halfedge.origin())?);
            let edge = EntityRef::edge(body.edges().id(halfedge.edge())?);
            made(vertex, LayeredRole::RingVertex { ring }, Some(i));
            made(edge, LayeredRole::RingEdge { ring }, Some(i));
        }
    }
    for (layer, risers) in risers.iter().enumerate() {
        for (i, &riser) in risers.iter().enumerate() {
            let edge = body.halfedges().get(riser)?.edge();
            let edge = EntityRef::edge(body.edges().id(edge)?);
            made(edge, LayeredRole::Upright { layer }, Some(i));
        }
    }
    let on_start = body.halfedges().get(rings[0][0])?.twin();
    let on_end = rings[layers.len()][0];
    let mut faces = Vec::new();
    if caps.is_some() {
        faces.push((on_start, start_cap, LayeredRole::StartCap, None));
        faces.push((on_end, end_cap, LayeredRole::EndCap, None));
    } else {
        let ends = [face_of(&body, on_start)?, face_of(&body, on_end)?];
        body.remove_faces(&ends)?;
        body.set_kind(BodyKind::Sheet);
    }
    for (layer, (feet, (sides, _))) in rings.iter().zip(&layers).enumerate() {
        for (i, (&foot, surface)) in feet.iter().zip(&sides.surfaces).enumerate() {
            faces.push((foot, surface, LayeredRole::Side { layer }, Some(i)));
        }
    }
    for (halfedge, surface, role, index) in faces {
        let face = face_of(&body, halfedge)?;
        body.set_face_sense(face, surface.same_sense)?;
        made(EntityRef::face(body.faces().id(face)?), role, index);
    }
    Ok(LayeredBody { body, report })
}

/// Draws a ring from the vertex at `at`, which is its point 0, and closes it
/// with a face on `surface`. Returns the halfedge along each edge, all on the
/// new face.
fn close_ring(
    body: &mut Body,
    mut at: Corner,
    ring: &LayeredRing,
    surface: Arc<dyn Surface + Send + Sync>,
) -> Result<Vec<Handle<HalfEdge>>, TopologyError> {
    let last = ring.edges.len() - 1;
    let mut halfedges = Vec::with_capacity(ring.edges.len());
    for (edge, &point) in ring.edges.iter().zip(&ring.points[1..]) {
        let out = body.make_edge_vertex(at, point, shared(edge))?;
        at = Corner::Before(body.halfedges().get(out)?.twin());
        halfedges.push(out);
    }
    let face = FaceGeometry {
        surface,
        pcurves: ring.edges[..last]
            .iter()
            .map(|edge| edge.along.clone())
            .collect(),
    };
    // With one edge, the ring closes where it starts.
    let first = halfedges.first().map_or(at, |&first| Corner::Before(first));
    halfedges.push(body.make_edge_face(at, first, shared(&ring.edges[last]), Some(face))?);
    Ok(halfedges)
}

/// Builds a layer on the ring `below`, whose halfedges on the face past it are
/// `feet`. That face becomes the layer's last side, and the one past the ring
/// `end` is on `past`. Returns the halfedges along `end`, as [`close_ring`]
/// does, and those up the uprights.
fn add_layer(
    body: &mut Body,
    feet: &[Handle<HalfEdge>],
    below: &LayeredRing,
    sides: &LayeredSides,
    end: &LayeredRing,
    past: Arc<dyn Surface + Send + Sync>,
) -> Result<[Vec<Handle<HalfEdge>>; 2], TopologyError> {
    let LayeredSides { uprights, surfaces } = sides;
    let first = shared(&uprights[0]);
    let rising = body.make_edge_vertex(Corner::Before(feet[0]), end.points[0], first)?;
    let top = Corner::Before(body.halfedges().get(rising)?.twin());
    let heads = close_ring(body, top, end, past)?;

    let mut risers = vec![rising];
    for i in 1..feet.len() {
        let side = i - 1;
        let head = body.halfedges().get(heads[side])?.twin();
        let face = FaceGeometry {
            surface: surfaces[side].surface.clone(),
            pcurves: vec![
                end.edges[side].against.clone(),
                uprights[side].against.clone(),
                below.edges[side].along.clone(),
            ],
        };
        risers.push(body.make_edge_face(
            Corner::Before(feet[i]),
            Corner::Before(head),
            shared(&uprights[i]),
            Some(face),
        )?);
    }
    Ok([heads, risers])
}

/// The same geometry again, sharing its shapes.
fn shared(edge: &EdgeGeometry) -> EdgeGeometry {
    EdgeGeometry {
        curve: edge.curve.clone(),
        along: edge.along.clone(),
        against: edge.against.clone(),
    }
}

/// The face a halfedge is on. Fails for a free one.
fn face_of(body: &Body, halfedge: Handle<HalfEdge>) -> Result<Handle<Face>, TopologyError> {
    let parent = body.halfedges().get(halfedge)?.parent_loop();
    let parent = parent.ok_or(TopologyError::FreeHalfEdge)?;
    Ok(body.loops().get(parent)?.face())
}
