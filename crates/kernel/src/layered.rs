//! The one routine that makes extruded, lofted and swept bodies: rings of
//! edges stacked in layers, with side faces between them and a cap at each end.

use crate::boolean::counts;
use crate::report::{EntityRef, Entry, Report};
use geometry::{Point3, Surface};
use std::collections::BTreeSet;
use std::fmt;
use std::sync::Arc;
use topology::{
    Body, Corner, EdgeGeometry, Face, FaceGeometry, HalfEdge, Handle, IdSource, TopologyError,
};

/// The fewest segments a ring can have. Lifted when rings of one closed edge
/// and of two edges are built.
const MIN_SEGMENTS: usize = 3;

/// The surface of one face, and whether its normal points out of the solid.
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
}

/// The points and edges of one ring.
#[non_exhaustive]
pub struct LayeredRing {
    points: Vec<Point3>,
    edges: Vec<EdgeGeometry>,
}

impl LayeredRing {
    /// Edge `i` runs from point `i` to point `i + 1`, and the last one back to
    /// point 0. The ring goes anticlockwise seen from the end of the stack.
    ///
    /// The `along` p-curve of each edge is on the face after the ring (a side,
    /// or the end cap), and `against` on the face before it (the start cap, or
    /// a side).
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
    /// upright 0), and `against` on side `i`.
    pub fn new(uprights: Vec<EdgeGeometry>, surfaces: Vec<LayeredSurface>) -> Self {
        Self { uprights, surfaces }
    }
}

/// All the geometry of a layered body, for [`build_layered`].
#[non_exhaustive]
pub struct LayeredGeometry {
    start: LayeredRing,
    start_cap: LayeredSurface,
    sides: LayeredSides,
    end: LayeredRing,
    end_cap: LayeredSurface,
}

impl LayeredGeometry {
    /// A solid of one layer, with a cap at each end.
    pub fn solid(
        start: LayeredRing,
        start_cap: LayeredSurface,
        sides: LayeredSides,
        end: LayeredRing,
        end_cap: LayeredSurface,
    ) -> Self {
        Self {
            start,
            start_cap,
            sides,
            end,
            end_cap,
        }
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
        let lists = [
            (LayeredPart::RingEdges { ring: 0 }, self.start.edges.len()),
            (LayeredPart::RingPoints { ring: 1 }, self.end.points.len()),
            (LayeredPart::RingEdges { ring: 1 }, self.end.edges.len()),
            (
                LayeredPart::Uprights { layer: 0 },
                self.sides.uprights.len(),
            ),
            (LayeredPart::Sides { layer: 0 }, self.sides.surfaces.len()),
        ];
        match lists.into_iter().find(|&(_, found)| found != segments) {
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
    /// The face that closes the start.
    StartCap,
    /// The face that closes the end.
    EndCap,
    /// A side face.
    Side { layer: usize },
    /// An edge of a ring.
    RingEdge { ring: usize },
    /// An edge from one ring to the next.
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
/// positive.
///
/// Fails with [`LayeredError::TooFewSegments`] for a ring of fewer than 3
/// points, [`LayeredError::WrongCount`] if a list does not match the start
/// ring's points, or [`LayeredError::Topology`] if a point is not finite or
/// the body has no room or no IDs left.
pub fn build_layered(
    geometry: LayeredGeometry,
    ids: IdSource,
) -> Result<LayeredBody, LayeredError> {
    let segments = geometry.segments()?;
    let LayeredGeometry {
        start,
        start_cap,
        sides,
        end,
        end_cap,
    } = geometry;
    let LayeredSides { uprights, surfaces } = sides;

    let mut body = Body::new(ids);
    let start_loop = body.make_vertex_face_shell(start.points[0], start_cap.surface.clone())?;
    // The face past the ring starts as the last side: the other sides are cut
    // off it below.
    let past = surfaces[segments - 1].surface.clone();
    let feet = close_ring(&mut body, Corner::LoneVertex(start_loop), &start, past)?;

    let first = shared(&uprights[0]);
    let rising = body.make_edge_vertex(Corner::Before(feet[0]), end.points[0], first)?;
    let top = Corner::Before(body.halfedges().get(rising)?.twin());
    let heads = close_ring(&mut body, top, &end, end_cap.surface.clone())?;

    let mut risers = vec![rising];
    for i in 1..segments {
        let side = i - 1;
        let head = body.halfedges().get(heads[side])?.twin();
        let face = FaceGeometry {
            surface: surfaces[side].surface.clone(),
            pcurves: vec![
                end.edges[side].against.clone(),
                uprights[side].against.clone(),
                start.edges[side].along.clone(),
            ],
        };
        risers.push(body.make_edge_face(
            Corner::Before(feet[i]),
            Corner::Before(head),
            shared(&uprights[i]),
            Some(face),
        )?);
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
    for (ring, halfedges) in [&feet, &heads].into_iter().enumerate() {
        for (i, &halfedge) in halfedges.iter().enumerate() {
            let halfedge = body.halfedges().get(halfedge)?;
            let vertex = EntityRef::vertex(body.vertices().id(halfedge.origin())?);
            let edge = EntityRef::edge(body.edges().id(halfedge.edge())?);
            made(vertex, LayeredRole::RingVertex { ring }, Some(i));
            made(edge, LayeredRole::RingEdge { ring }, Some(i));
        }
    }
    for (i, &riser) in risers.iter().enumerate() {
        let edge = body.halfedges().get(riser)?.edge();
        let edge = EntityRef::edge(body.edges().id(edge)?);
        made(edge, LayeredRole::Upright { layer: 0 }, Some(i));
    }
    let start_face = body.halfedges().get(feet[0])?.twin();
    let mut faces = vec![
        (start_face, start_cap, LayeredRole::StartCap, None),
        (heads[0], end_cap, LayeredRole::EndCap, None),
    ];
    for (i, (&foot, surface)) in feet.iter().zip(surfaces).enumerate() {
        faces.push((foot, surface, LayeredRole::Side { layer: 0 }, Some(i)));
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
    let first = Corner::Before(halfedges[0]);
    halfedges.push(body.make_edge_face(at, first, shared(&ring.edges[last]), Some(face))?);
    Ok(halfedges)
}

/// The same geometry again, sharing its shapes.
fn shared(edge: &EdgeGeometry) -> EdgeGeometry {
    EdgeGeometry {
        curve: edge.curve.clone(),
        along: edge.along.clone(),
        against: edge.against.clone(),
    }
}

/// The face a halfedge is on, which every halfedge of a solid has.
fn face_of(body: &Body, halfedge: Handle<HalfEdge>) -> Result<Handle<Face>, TopologyError> {
    let parent = body.halfedges().get(halfedge)?.parent_loop();
    let parent = parent.ok_or(TopologyError::FreeHalfEdge)?;
    Ok(body.loops().get(parent)?.face())
}
