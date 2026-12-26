//! The one routine that makes extruded, lofted and swept bodies: rings of
//! edges stacked in layers, with side faces between them. A cap at each end
//! makes a solid. Without them it is a sheet, open at both ends. Each hole is
//! another such stack inside the first, from cap to cap.

use crate::boolean::counts;
use crate::report::{EntityRef, Entry, Report};
use geometry::{Point3, Surface};
use std::collections::BTreeSet;
use std::fmt;
use std::sync::Arc;
use topology::{
    Body, BodyKind, CollapsedSideMarker, Corner, EdgeGeometry, Face, FaceGeometry, HalfEdge,
    Handle, IdSource, TopologyError,
};

/// The fewest segments a ring can have: one closed edge.
const MIN_SEGMENTS: usize = 1;

/// The surface of one face, and whether its normal points out of the solid, or
/// to the front of the sheet.
#[derive(Clone)]
#[non_exhaustive]
pub struct LayeredSurface {
    pub(crate) surface: Arc<dyn Surface + Send + Sync>,
    pub(crate) same_sense: bool,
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
    /// Set for a ring that has shrunk to one point: the marker of each side there.
    markers: Option<Vec<CollapsedSideMarker>>,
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
        Self {
            points,
            edges,
            markers: None,
        }
    }

    /// A ring that has shrunk to `point`, at the start or the end of a stack: one
    /// vertex and no edges, where every upright of the first layer starts or of the
    /// last layer ends. `markers[i]` is that of side `i` of that layer at `point`, and
    /// the number of sides is their number.
    ///
    /// A solid has no cap there, and the cap given for that end is not read. A stack
    /// with holes has no such ring. A layer may run from a point to a point.
    pub(crate) fn apex(point: Point3, markers: Vec<CollapsedSideMarker>) -> Self {
        Self {
            points: vec![point],
            edges: Vec::new(),
            markers: Some(markers),
        }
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

/// The rings and sides of one loop, from the start to the end.
struct Tube {
    start: LayeredRing,
    /// The sides of each layer, with the ring at its end. A sheet has at least
    /// one. The caps of a solid with none share the start ring.
    layers: Vec<(LayeredSides, LayeredRing)>,
}

impl Tube {
    fn segments(&self) -> usize {
        let markers = self.start.markers.as_ref();
        markers.map_or(self.start.points.len(), Vec::len)
    }

    /// Checks that there are as many layers as `layers`, and every list against
    /// the points of the start ring. A ring that is one point has one point and a
    /// marker for each segment, and is allowed only at an end of a stack that
    /// `apex_allowed`. A start that is a point sets the number of segments by its
    /// markers, and needs a layer, as its sides are cut off the first one.
    fn check(&self, layers: usize, apex_allowed: bool) -> Result<(), LayeredError> {
        let segments = self.segments();
        let layers = if self.start.markers.is_some() {
            layers.max(1)
        } else {
            layers
        };
        if segments < MIN_SEGMENTS {
            return Err(LayeredError::TooFewSegments {
                found: segments,
                minimum: MIN_SEGMENTS,
            });
        }
        let first = match self.start.markers {
            Some(_) => (
                LayeredPart::RingPoints { ring: 0 },
                self.start.points.len(),
                usize::from(apex_allowed),
            ),
            None => (
                LayeredPart::RingEdges { ring: 0 },
                self.start.edges.len(),
                segments,
            ),
        };
        let later = (0..layers).flat_map(|layer| {
            let ring = layer + 1;
            let is_apex = |end: &LayeredRing| end.markers.is_some();
            // A layer that is missing has nothing in its lists.
            let found = self.layers.get(layer).map_or([0; 4], |(sides, end)| {
                let edges = end.markers.as_ref().map_or(end.edges.len(), Vec::len);
                [
                    end.points.len(),
                    edges,
                    sides.uprights.len(),
                    sides.surfaces.len(),
                ]
            });
            let points = match self.layers.get(layer) {
                Some((_, end)) if is_apex(end) => usize::from(apex_allowed && ring == layers),
                _ => segments,
            };
            let parts = [
                LayeredPart::RingPoints { ring },
                LayeredPart::RingEdges { ring },
                LayeredPart::Uprights { layer },
                LayeredPart::Sides { layer },
            ];
            let expected = [points, segments, segments, segments];
            parts
                .into_iter()
                .zip(found)
                .zip(expected)
                .map(|((part, found), expected)| (part, found, expected))
        });
        let mut lists = std::iter::once(first).chain(later);
        match lists.find(|&(_, found, expected)| found != expected) {
            Some((part, found, expected)) => Err(LayeredError::WrongCount {
                part,
                found,
                expected,
            }),
            None => Ok(()),
        }
    }
}

/// All the geometry of a layered body, for [`build_layered`].
#[non_exhaustive]
pub struct LayeredGeometry {
    outer: Tube,
    holes: Vec<Tube>,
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
        Self::stack(start, vec![(sides, end)], [start_cap, end_cap])
    }

    /// A solid of any number of layers.
    pub(crate) fn stack(
        start: LayeredRing,
        layers: Vec<(LayeredSides, LayeredRing)>,
        caps: [LayeredSurface; 2],
    ) -> Self {
        Self {
            outer: Tube { start, layers },
            holes: Vec::new(),
            caps: Some(caps),
        }
    }

    /// A sheet of one layer, open at both ends.
    /// [`with_layer`](Self::with_layer) adds more.
    pub fn sheet(start: LayeredRing, sides: LayeredSides, end: LayeredRing) -> Self {
        let layers = vec![(sides, end)];
        Self {
            outer: Tube { start, layers },
            holes: Vec::new(),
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
        self.outer.layers.push((sides, end));
        self
    }

    /// Adds a hole, inside the rings that are there and clear of every other hole.
    /// In a solid it is a tunnel from cap to cap, and in a sheet an open shell of
    /// its own.
    ///
    /// Its rings go clockwise seen from the end of the stack, so that the solid is
    /// on the same side of them as of the outer ones, and it has as many layers.
    /// Everything else is as for the outer rings.
    #[must_use]
    pub(crate) fn with_hole(
        mut self,
        start: LayeredRing,
        layers: Vec<(LayeredSides, LayeredRing)>,
    ) -> Self {
        self.holes.push(Tube { start, layers });
        self
    }

    /// The outer one first.
    fn tubes(&self) -> impl Iterator<Item = &Tube> {
        std::iter::once(&self.outer).chain(&self.holes)
    }
}

/// What an entity of a layered body is. Rings and layers are numbered from 0 at
/// the start; layer `k` is between rings `k` and `k + 1`.
///
/// The request of a layered body is the segments of its outer ring, and after them
/// those of each hole in turn. The entry of a side or a ring edge names its segment
/// `i`. That of an upright or a vertex names its point `i`, where segment `i`
/// starts. A cap names nothing.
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
    /// A vertex of a ring. The one vertex of a ring that is a point is made for all
    /// its points: its request has every position.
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
    /// A start ring has `found` points; exactly `minimum` is accepted.
    #[non_exhaustive]
    TooFewSegments { found: usize, minimum: usize },
    /// A list does not have one item for each point of its start ring.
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
/// It also finds a solid that is inside out as a whole, with rings and senses
/// both turned, which [`Body::validate`] does not. Neither finds a stack that
/// folds back through itself, whose volume can still be positive: give the rings
/// in their order along the stack.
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
    let layers = geometry.tubes().map(|tube| tube.layers.len()).max();
    let layers = layers.unwrap_or_default();
    let alone = geometry.holes.is_empty();
    geometry
        .tubes()
        .try_for_each(|tube| tube.check(layers, alone))?;
    let outer = &geometry.outer;
    // The operators need a face at each end. A sheet's are removed once its
    // sides are there, so any surface does for them.
    let [start_cap, end_cap] = match &geometry.caps {
        Some([start, end]) => [start, end],
        None => [&outer.layers[0].0.surfaces[0]; 2],
    };
    // A start that is a point has no cap: the face there is the last side of its
    // layer, once the other sides are cut off it.
    let first_face = match outer.start.markers {
        Some(_) => &outer.layers[0].0.surfaces[outer.segments() - 1],
        None => start_cap,
    };

    let mut body = Body::new(ids);
    let surface = first_face.surface.clone();
    let start_loop = body.make_vertex_face_shell(outer.start.points[0], surface)?;
    let walls = add_tube(&mut body, Corner::LoneVertex(start_loop), outer, end_cap)?;
    // A ring that is one point has no edges, and no face to close it.
    let on_start = walls.rings[0]
        .first()
        .map(|&first| body.halfedges().get(first));
    let on_start = on_start.transpose()?.map(HalfEdge::twin);
    let on_end = walls.rings[layers].first().copied();
    let mut drawn = vec![walls];
    for hole in &geometry.holes {
        // `check` allows no point in a stack with holes.
        let on_start = on_start.ok_or(TopologyError::LoopHasNoEdges)?;
        let on_end = on_end.ok_or(TopologyError::LoopHasNoEdges)?;
        drawn.push(add_tunnel(&mut body, on_start, on_end, hole, end_cap)?);
    }

    let mut faces = Vec::new();
    if geometry.caps.is_some() {
        if let Some(on_start) = on_start {
            faces.push((on_start, start_cap, LayeredRole::StartCap, None));
        }
        if let Some(on_end) = on_end {
            faces.push((on_end, end_cap, LayeredRole::EndCap, None));
        }
    } else {
        let ends = on_start.into_iter().chain(on_end);
        let ends = ends.map(|halfedge| face_of(&body, halfedge));
        body.remove_faces(&ends.collect::<Result<Vec<_>, _>>()?)?;
        body.set_kind(BodyKind::Sheet);
    }
    let mut report = Report::new();
    let mut made = |entity, role, request: &[usize]| {
        let entry = Entry::Made {
            role,
            from: BTreeSet::new(),
            request: request.iter().copied().collect(),
        };
        report.set(entity, entry);
    };
    let mut first = 0;
    for (tube, drawn) in geometry.tubes().zip(&drawn) {
        for (ring, halfedges) in drawn.rings.iter().enumerate() {
            for (i, &halfedge) in (first..).zip(halfedges) {
                let halfedge = body.halfedges().get(halfedge)?;
                let vertex = EntityRef::vertex(body.vertices().id(halfedge.origin())?);
                let edge = EntityRef::edge(body.edges().id(halfedge.edge())?);
                made(vertex, LayeredRole::RingVertex { ring }, &[i]);
                made(edge, LayeredRole::RingEdge { ring }, &[i]);
            }
        }
        for (layer, risers) in drawn.risers.iter().enumerate() {
            for (i, &riser) in (first..).zip(risers) {
                let edge = body.halfedges().get(riser)?.edge();
                let edge = EntityRef::edge(body.edges().id(edge)?);
                made(edge, LayeredRole::Upright { layer }, &[i]);
            }
        }
        // The one vertex of a ring that is a point is made for all its points.
        let points: Vec<_> = (first..first + tube.segments()).collect();
        let at_start = tube.start.markers.is_some();
        if let Some(&riser) = drawn.risers.first().and_then(|risers| risers.first())
            && at_start
        {
            let apex = point_vertex(&body, riser, false)?;
            made(apex, LayeredRole::RingVertex { ring: 0 }, &points);
        }
        let at_end = tube
            .layers
            .last()
            .is_some_and(|(_, end)| end.markers.is_some());
        if let Some(&riser) = drawn.risers.last().and_then(|risers| risers.first())
            && at_end
        {
            let apex = point_vertex(&body, riser, true)?;
            let ring = tube.layers.len();
            made(apex, LayeredRole::RingVertex { ring }, &points);
        }
        for (layer, (sides, _)) in tube.layers.iter().enumerate() {
            let feet = drawn.on_sides(layer, at_start);
            for (i, (foot, surface)) in (first..).zip(feet.into_iter().zip(&sides.surfaces)) {
                faces.push((foot, surface, LayeredRole::Side { layer }, Some(i)));
            }
        }
        first += tube.segments();
    }
    for (halfedge, surface, role, index) in faces {
        let face = face_of(&body, halfedge)?;
        body.set_face_sense(face, surface.same_sense)?;
        made(
            EntityRef::face(body.faces().id(face)?),
            role,
            index.as_slice(),
        );
    }
    // Last, since an operator refuses to touch the corner of a marker.
    for (tube, drawn) in geometry.tubes().zip(&drawn) {
        let starts = tube.start.markers.as_ref().into_iter().flatten();
        let first_risers = drawn.risers.first().into_iter().flatten();
        // Side `i` goes down upright `i`, across the point, and up upright `i + 1`.
        for (marker, &up) in starts.zip(first_risers.cycle().skip(1)) {
            body.set_collapsed_side(up, marker.clone())?;
        }
        let ends = tube.layers.last().and_then(|(_, end)| end.markers.as_ref());
        let last_risers = drawn.risers.last().into_iter().flatten();
        // Side `i` goes up upright `i + 1`, across the point, and down upright `i`.
        for (marker, &riser) in ends.into_iter().flatten().zip(last_risers) {
            let down = body.halfedges().get(riser)?.twin();
            body.set_collapsed_side(down, marker.clone())?;
        }
    }
    Ok(LayeredBody { body, report })
}

/// Where a tube is in the body.
struct Drawn {
    /// The halfedges along each ring, on the face past it. A ring that is a point
    /// has none.
    rings: Vec<Vec<Handle<HalfEdge>>>,
    /// Those up the uprights of each layer.
    risers: Vec<Vec<Handle<HalfEdge>>>,
}

impl Drawn {
    /// A halfedge on each side of `layer`, in order. Where the layer starts at a
    /// point, there is no ring to take them from, and side `i` has the one up
    /// upright `i + 1`.
    fn on_sides(&self, layer: usize, starts_at_point: bool) -> Vec<Handle<HalfEdge>> {
        match self.risers.get(layer) {
            Some(risers) if layer == 0 && starts_at_point => risers
                .iter()
                .cycle()
                .skip(1)
                .take(risers.len())
                .copied()
                .collect(),
            _ => self.rings[layer].clone(),
        }
    }
}

/// The vertex that a ring which is a point is, from the halfedge `riser` up the first
/// upright of the layer: it starts there, or it ends there if `at_end`.
fn point_vertex(
    body: &Body,
    riser: Handle<HalfEdge>,
    at_end: bool,
) -> Result<EntityRef, TopologyError> {
    let riser = if at_end {
        body.halfedges().get(riser)?.twin()
    } else {
        riser
    };
    let apex = body.halfedges().get(riser)?.origin();
    Ok(EntityRef::vertex(body.vertices().id(apex)?))
}

/// Builds a tube from the vertex at `at`, which is point 0 of its start ring. The
/// face past its last ring is on the surface of `end_cap`.
fn add_tube(
    body: &mut Body,
    at: Corner,
    tube: &Tube,
    end_cap: &LayeredSurface,
) -> Result<Drawn, TopologyError> {
    // The face past a ring is the end cap, or starts as the last side of the
    // layer there: `add_layer` cuts the other sides off it.
    let past = |ring: usize| {
        let layer = tube.layers.get(ring);
        let face = layer.map_or(end_cap, |(sides, _)| &sides.surfaces[tube.segments() - 1]);
        face.surface.clone()
    };
    let (mut rings, mut risers, mut below, done) = match tube.layers.first() {
        Some((sides, end)) if tube.start.markers.is_some() => {
            let [heads, rising] = add_start_layer(body, at, sides, end, past(1))?;
            (vec![Vec::new(), heads], vec![rising], end, 1)
        }
        _ => {
            let feet = close_ring(body, at, &tube.start, past(0))?;
            (vec![feet], Vec::new(), &tube.start, 0)
        }
    };
    for (layer, (sides, end)) in tube.layers.iter().enumerate().skip(done) {
        let [heads, rising] = add_layer(body, &rings[layer], below, sides, end, past(layer + 1))?;
        rings.push(heads);
        risers.push(rising);
        below = end;
    }
    Ok(Drawn { rings, risers })
}

/// Builds a hole from the start cap to the end cap, which are the faces of
/// `on_start` and `on_end`. It is a hole with a floor until the floor, which lies
/// on the end cap, is taken out and its loop goes to the cap: that makes the
/// tunnel.
fn add_tunnel(
    body: &mut Body,
    on_start: Handle<HalfEdge>,
    on_end: Handle<HalfEdge>,
    hole: &Tube,
    end_cap: &LayeredSurface,
) -> Result<Drawn, TopologyError> {
    // An edge from the outer ring holds the hole's until that is there. Any curve
    // does for it.
    let bridge = shared(&hole.start.edges[0]);
    let bridge = body.make_edge_vertex(Corner::Before(on_start), hole.start.points[0], bridge)?;
    let at = Corner::Before(body.halfedges().get(bridge)?.twin());
    let drawn = add_tube(body, at, hole, end_cap)?;
    body.kill_edge_make_hole(bridge)?;
    let floor = drawn.rings[hole.layers.len()][0];
    let end = face_of(body, on_end)?;
    body.kill_face_make_handle(floor, end, None)?;
    Ok(drawn)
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
    if end.markers.is_some() {
        return Ok([Vec::new(), add_apex_layer(body, feet, below, sides, end)?]);
    }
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

/// Builds the first layer of a tube that starts at a point, from the lone vertex at
/// `at` to `end`, which is a ring on `past` or another point. Returns the halfedges
/// along `end`, as [`close_ring`] does (none for a point), and those up the
/// uprights.
///
/// The face the shell started with is the layer's last side. Each upright but the
/// first cuts a side off it, from the point to the corner `end` has there, and
/// the sides come in order.
fn add_start_layer(
    body: &mut Body,
    at: Corner,
    sides: &LayeredSides,
    end: &LayeredRing,
    past: Arc<dyn Surface + Send + Sync>,
) -> Result<[Vec<Handle<HalfEdge>>; 2], TopologyError> {
    let LayeredSides { uprights, surfaces } = sides;
    let first = body.make_edge_vertex(at, end.points[0], shared(&uprights[0]))?;
    let heads = if end.markers.is_some() {
        Vec::new()
    } else {
        let top = Corner::Before(body.halfedges().get(first)?.twin());
        close_ring(body, top, end, past)?
    };
    let from = Corner::Before(first);
    let mut risers = vec![first];
    for i in 1..surfaces.len() {
        let side = i - 1;
        // Where side `side` meets its upright `i`, and the halfedges it takes from
        // the face: the edge of `end` that runs back, if there is one, and the
        // upright before.
        let (to, back) = match heads.get(side) {
            Some(&head) => (head, Some(end.edges[side].against.clone())),
            None => (risers[side], None),
        };
        let to = Corner::Before(body.halfedges().get(to)?.twin());
        let face = FaceGeometry {
            surface: surfaces[side].surface.clone(),
            pcurves: back
                .into_iter()
                .chain([uprights[side].against.clone()])
                .collect(),
        };
        risers.push(body.make_edge_face(from, to, shared(&uprights[i]), Some(face))?);
    }
    Ok([heads, risers])
}

/// Builds a layer on the ring `below`, whose halfedges on the face past it are
/// `feet`, that ends at the point of `end`. That face becomes the layer's last side,
/// and no face is past the point. Returns the halfedges up the uprights.
///
/// Each upright but the first splits a side off the face, with the corner at the
/// point that the one before it made.
fn add_apex_layer(
    body: &mut Body,
    feet: &[Handle<HalfEdge>],
    below: &LayeredRing,
    sides: &LayeredSides,
    end: &LayeredRing,
) -> Result<Vec<Handle<HalfEdge>>, TopologyError> {
    let LayeredSides { uprights, surfaces } = sides;
    let rising =
        body.make_edge_vertex(Corner::Before(feet[0]), end.points[0], shared(&uprights[0]))?;
    let mut risers = vec![rising];
    let mut down = body.halfedges().get(rising)?.twin();
    for i in 1..feet.len() {
        let side = i - 1;
        let face = FaceGeometry {
            surface: surfaces[side].surface.clone(),
            pcurves: vec![
                uprights[side].against.clone(),
                below.edges[side].along.clone(),
            ],
        };
        let up = body.make_edge_face(
            Corner::Before(feet[i]),
            Corner::Before(down),
            shared(&uprights[i]),
            Some(face),
        )?;
        down = body.halfedges().get(up)?.twin();
        risers.push(up);
    }
    Ok(risers)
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
pub(crate) fn face_of(
    body: &Body,
    halfedge: Handle<HalfEdge>,
) -> Result<Handle<Face>, TopologyError> {
    let parent = body.halfedges().get(halfedge)?.parent_loop();
    let parent = parent.ok_or(TopologyError::FreeHalfEdge)?;
    Ok(body.loops().get(parent)?.face())
}

#[cfg(test)]
mod tests;
