//! Splitting the faces of one operand of a boolean along the new arcs.

mod corner;
mod pieces;

use crate::arc_edges::ArcEdge;
use crate::edge_contacts::Lie;
use crate::locate::{LocateError, ends_of, widened};
use crate::new_vertices::NewVertex;
use crate::split_edges::SplitEdges;
use crate::{BooleanFault, EntityRef, Operand};
use corner::{Direction, is_between};
use geometry::{
    Circle2, Curve, Ellipse2, GeometryError, Line2, Point2, Point3, SignedArea, Surface, Winding,
};
use numeric::Tolerance;
use nurbs::{NurbsCurve2, NurbsError};
use pieces::Way;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;
use topology::{
    Body, Corner, EdgeGeometry, Entity, Face, HalfEdge, Handle, Loop, LoopBoundary, StableId,
    TopologyError, Vertex,
};

/// An operand with its faces split.
pub(crate) struct SplitFaces {
    /// A copy of the body that was given, on its ID source. Each piece of a
    /// face that was split names that face as its one parent.
    pub(crate) body: Body,
    /// For each new vertex, its vertex in `body`, or `None` if it has none. The
    /// vertex of an arc that had none is only in `body`.
    pub(crate) vertices: Vec<Option<Handle<Vertex>>>,
    /// For each arc, the halfedge that runs the way its curve does.
    pub(crate) arcs: Vec<Handle<HalfEdge>>,
    /// The IDs of the operand's faces, which no piece of a split face has.
    pub(crate) faces: BTreeSet<StableId>,
    /// Where the other body touches a face and no arc runs: the new vertices
    /// that have none here, once for each face they are listed on.
    pub(crate) touches: Vec<Touch>,
    /// Where an edge of the other body runs inside a face and only touches it.
    pub(crate) stretches: Vec<TouchedStretch>,
    /// The arcs along contacts, each as in `arcs`, with where the faces on the
    /// left and on the right of its curve go.
    pub(crate) labels: Vec<(Handle<HalfEdge>, [Lie; 2])>,
    /// The pairs of faces that are on one another, this operand's first, by
    /// their IDs in the operands: whether both solids are on one side of them.
    pub(crate) overlaps: BTreeMap<[StableId; 2], bool>,
}

/// A place on a face that the other body touches.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Touch {
    /// The ID that the face has in the operand, which its pieces name.
    pub(crate) face: StableId,
    pub(crate) at: Point3,
    /// The tolerance that the new vertex stores.
    pub(crate) tolerance: Option<f64>,
}

/// A stretch inside a face that the other body touches.
#[derive(Clone)]
pub(crate) struct TouchedStretch {
    /// The ID that the face has in the operand, which its pieces name.
    pub(crate) face: StableId,
    pub(crate) ends: [Point3; 2],
    /// The part of a curved edge that runs there. A straight stretch, `None`,
    /// is the chord between the ends.
    pub(crate) curve: Option<Arc<dyn Curve + Send + Sync>>,
    /// The larger tolerance that the new vertices at its ends store.
    pub(crate) tolerance: Option<f64>,
}

/// Why the faces were not split. Faces are named by their IDs in the operands,
/// in pairs that of the first operand first.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum SplitFaceError {
    /// What the boolean reports.
    Fault(BooleanFault),
    /// An arc runs past the end of its curve, or is a turn off its face, and
    /// its shape is not one that can be moved.
    UnsupportedCurve {
        faces: [EntityRef; 2],
    },
    /// The end of an arc is outside the domain of a face's surface by the
    /// tolerance or more, or a rim leaves a flat face's domain however it is
    /// drawn.
    OffPatch {
        faces: [EntityRef; 2],
        at: Point3,
    },
    /// The face falls apart, and nothing tells which piece one of its holes is
    /// in: the two are strictly closer than the tolerance at a corner or the middle
    /// of an edge of either, or cross with no vertex there, or the new piece goes
    /// round the surface.
    FaceHasHoles {
        face: EntityRef,
    },
    /// An arc has no vertex and is not closed on the face: in (u, v) its curve
    /// ends the tolerance or more from where it starts.
    NotOnBoundary {
        face: EntityRef,
    },
    /// An arc that starts and ends in one corner of its face, and leaves it in
    /// one direction at both ends.
    ClosedAtCorner {
        faces: [EntityRef; 2],
        at: Point3,
    },
    /// The arc leaves its vertex into `found` corners of the face, not one. None
    /// for one that starts off the face, or strictly closer than the tolerance
    /// to a boundary that it is not said to be on.
    NoCorner {
        faces: [EntityRef; 2],
        at: Point3,
        found: usize,
    },
    /// The corners at the two ends of an arc are not on one piece of the face, or
    /// it closes a curve inside the face that crosses the outer loop with no vertex
    /// there, or is as close to it as [`FaceHasHoles`](Self::FaceHasHoles) has it.
    EndsApart {
        faces: [EntityRef; 2],
    },
    /// The arc does not part the face: a chain that it is on has a loose end, or
    /// is the only one between two loops.
    LooseChain {
        faces: [EntityRef; 2],
    },
    /// The arc splits the loop of a hole, or closes a curve inside the face, and
    /// the areas in (u, v) do not tell which part is a hole.
    SidesUnclear {
        faces: [EntityRef; 2],
    },
    Topology(TopologyError),
    Geometry(GeometryError),
    Locate(LocateError),
    Nurbs(NurbsError),
}

impl From<TopologyError> for SplitFaceError {
    fn from(e: TopologyError) -> Self {
        Self::Topology(e)
    }
}

impl From<GeometryError> for SplitFaceError {
    fn from(e: GeometryError) -> Self {
        Self::Geometry(e)
    }
}

impl From<LocateError> for SplitFaceError {
    fn from(e: LocateError) -> Self {
        Self::Locate(e)
    }
}

impl From<NurbsError> for SplitFaceError {
    fn from(e: NurbsError) -> Self {
        Self::Nurbs(e)
    }
}

/// One end of an arc on a face.
struct End {
    at: Point3,
    place: Point2,
    way: Direction,
}

/// What is split, and what has been made.
struct Work<'a> {
    body: Body,
    side: usize,
    edges: &'a [ArcEdge],
    new: &'a [NewVertex],
    vertices: Vec<Option<Handle<Vertex>>>,
    arcs: Vec<Option<Handle<HalfEdge>>>,
    tolerance: Tolerance,
}

impl Work<'_> {
    /// The halfedges of a loop, in order.
    fn around(&self, bound: Handle<Loop>) -> Result<Vec<Handle<HalfEdge>>, TopologyError> {
        let LoopBoundary::HalfEdges(first) = self.body.loops().get(bound)?.boundary() else {
            return Ok(Vec::new());
        };
        let mut found = vec![first];
        let mut at = self.body.halfedges().get(first)?.next();
        while at != first {
            found.push(at);
            at = self.body.halfedges().get(at)?.next();
        }
        Ok(found)
    }

    fn surface(&self, face: Handle<Face>) -> Result<&(dyn Surface + Send + Sync), TopologyError> {
        Ok(self.body.faces().get(face)?.surface())
    }

    /// The end of `arc` where its curve starts, or where it ends.
    fn end(&self, arc: &ArcEdge, from_start: bool) -> Result<End, SplitFaceError> {
        let surface = self.surface(arc.faces[self.side])?;
        let pcurve = arc.pcurves[self.side].as_ref();
        let curve = arc.curve.as_ref();
        let (way, place) = Direction::leaving(curve, pcurve, surface, from_start, self.tolerance)?;
        let domain = curve.domain();
        let end = if from_start {
            domain.start()
        } else {
            domain.end()
        };
        let at = curve.evaluate(end)?;
        Ok(End { at, place, way })
    }

    /// The direction from a vertex along `halfedge`, which starts there, or
    /// back along it if it ends there, and the place in (u, v).
    fn beside(
        &self,
        halfedge: Handle<HalfEdge>,
        starts: bool,
        surface: &dyn Surface,
    ) -> Result<(Direction, Point2), SplitFaceError> {
        let side = self.body.halfedges().get(halfedge)?;
        let edge = self.body.edges().get(side.edge())?;
        let pcurve = side.pcurve().ok_or(TopologyError::FreeHalfEdge)?;
        let from_start = (edge.halfedge() == halfedge) == starts;
        let curve = edge.curve();
        let tolerance = self.tolerance;
        Ok(Direction::leaving(
            curve, pcurve, surface, from_start, tolerance,
        )?)
    }

    /// The one corner at `vertex`, on the pieces of a face that `loops` bound,
    /// that `arc` leaves into.
    fn corner(
        &self,
        loops: &[Handle<Loop>],
        vertex: Handle<Vertex>,
        arc: &ArcEdge,
        from_start: bool,
    ) -> Result<Corner, SplitFaceError> {
        let face = self.body.faces().get(arc.faces[self.side])?;
        let surface = face.surface();
        let End { at, way, .. } = self.end(arc, from_start)?;
        let mut found = Vec::new();
        for &bound in loops {
            if self.body.loops().get(bound)?.boundary() == LoopBoundary::Vertex(vertex) {
                return Ok(Corner::LoneVertex(bound));
            }
            for out in self.around(bound)? {
                let halfedge = self.body.halfedges().get(out)?;
                if halfedge.origin() != vertex {
                    continue;
                }
                let (right, _) = self.beside(out, true, surface)?;
                let (left, _) = self.beside(halfedge.prev(), false, surface)?;
                let all_round = halfedge.prev() == halfedge.twin();
                // The face is on the left of its loop in (u, v), or on the right
                // if the normal of its surface points into the solid.
                let (right, left) = if face.same_sense() {
                    (right, left)
                } else {
                    (left, right)
                };
                match is_between(right, way, left, all_round, self.tolerance)? {
                    Some(true) => found.push(out),
                    Some(false) => {}
                    None => {
                        let [first, second] = arc.names;
                        let fault = BooleanFault::TangentContact { first, second };
                        return Err(SplitFaceError::Fault(fault));
                    }
                }
            }
        }
        match found[..] {
            [corner] => Ok(Corner::Before(corner)),
            _ => Err(SplitFaceError::NoCorner {
                faces: arc.names,
                at,
                found: found.len(),
            }),
        }
    }

    /// Makes the vertex at the far end of `arc`, and its edge from `corner`.
    /// The arc's curve starts at the corner if `from_start`, and else ends
    /// there. Returns the halfedge that runs the way the curve does.
    fn grow(
        &mut self,
        arc: &ArcEdge,
        corner: Corner,
        from_start: bool,
        far: usize,
    ) -> Result<Handle<HalfEdge>, SplitFaceError> {
        let new = &self.new[far];
        let shapes = geometry_of(arc, self.side);
        let made = self.body.make_edge_vertex(corner, new.position, shapes)?;
        let back = self.body.halfedges().get(made)?.twin();
        let vertex = self.body.halfedges().get(back)?.origin();
        self.body.set_vertex_tolerance(vertex, new.tolerance)?;
        self.vertices[far] = Some(vertex);
        if from_start {
            Ok(made)
        } else {
            self.turned(arc, made)
        }
    }

    /// Puts an edge that runs the way the arc's curve does in the place of that
    /// of `made`, which was made to run against it, and returns the halfedge
    /// that does so. It goes beside the old one, on the side of `made`, which
    /// cuts off a face between the two, and the old one is taken out again. An
    /// edge alone in its loop gets a spur first, so that there are two corners.
    fn turned(
        &mut self,
        arc: &ArcEdge,
        made: Handle<HalfEdge>,
    ) -> Result<Handle<HalfEdge>, SplitFaceError> {
        let mut after = self.body.halfedges().get(made)?.next();
        let spur = if after == made {
            after = self.spur(arc, Corner::Before(made))?;
            Some(after)
        } else {
            None
        };
        let (from, to) = (Corner::Before(after), Corner::Before(made));
        let shapes = geometry_of(arc, self.side);
        let halfedge = self.body.make_edge_face(from, to, shapes, None)?;
        self.body.kill_edge_face(made, None)?;
        if let Some(spur) = spur {
            self.body.kill_edge_vertex(spur)?;
        }
        Ok(halfedge)
    }

    /// Stores on the edge of `halfedge` the tolerance that it needs to reach
    /// its vertices and, in (u, v), the edges next to it.
    fn loosen(&mut self, arc: &ArcEdge, halfedge: Handle<HalfEdge>) -> Result<(), SplitFaceError> {
        let mut stored = arc.tolerance;
        let twin = self.body.halfedges().get(halfedge)?.twin();
        let surface = self.surface(arc.faces[self.side])?;
        for (out, from_start) in [(halfedge, true), (twin, false)] {
            let end = self.end(arc, from_start)?;
            let start = self.body.halfedges().get(out)?;
            let vertex = self.body.vertices().get(start.origin())?;
            let reach = widened(self.tolerance, vertex.tolerance())?;
            let before = self.beside(start.prev(), false, surface)?.1;
            let other = if out == halfedge { twin } else { halfedge };
            let after = self.body.halfedges().get(other)?.next();
            let after = self.beside(after, true, surface)?.1;
            let gaps = [
                (end.at - vertex.position()).length(),
                gap(surface, end.place, before)?,
                gap(surface, end.place, after)?,
            ];
            for gap in gaps {
                // Up by what the length can be rounded by.
                let gap = gap * (1.0 + 4.0 * f64::EPSILON);
                if gap >= reach.linear() {
                    stored = Some(stored.unwrap_or(0.0).max(gap));
                }
            }
        }
        if stored.is_some_and(|stored| stored > self.tolerance.max_entity_linear()) {
            let from = arc.names.to_vec();
            let fault = BooleanFault::ToleranceExceeded { from };
            return Err(SplitFaceError::Fault(fault));
        }
        let edge = self.body.halfedges().get(halfedge)?.edge();
        Ok(self.body.set_edge_tolerance(edge, stored)?)
    }

    /// Whether `vertex` is on one of these loops.
    fn is_on(&self, loops: &[Handle<Loop>], vertex: Handle<Vertex>) -> Result<bool, TopologyError> {
        for &bound in loops {
            if self.body.loops().get(bound)?.boundary() == LoopBoundary::Vertex(vertex) {
                return Ok(true);
            }
            for halfedge in self.around(bound)? {
                if self.body.halfedges().get(halfedge)?.origin() == vertex {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// The place in `left` of the first arc with an end on `loops`.
    fn next_arc(
        &self,
        loops: &[Handle<Loop>],
        left: &[usize],
    ) -> Result<Option<usize>, TopologyError> {
        for (place, &arc) in left.iter().enumerate() {
            for end in self.ends(arc) {
                if let Some(vertex) = self.vertex(end)
                    && self.is_on(loops, vertex)?
                {
                    return Ok(Some(place));
                }
            }
        }
        Ok(None)
    }

    /// The corners that `arc` leaves its first and its second vertex into.
    fn corners(
        &self,
        loops: &[Handle<Loop>],
        arc: &ArcEdge,
        [from, to]: [Handle<Vertex>; 2],
    ) -> Result<[Corner; 2], SplitFaceError> {
        let from = self.corner(loops, from, arc, true)?;
        Ok([from, self.corner(loops, to, arc, false)?])
    }

    fn loop_at(&self, corner: Corner) -> Result<Handle<Loop>, TopologyError> {
        match corner {
            Corner::LoneVertex(bound) => Ok(bound),
            Corner::Before(halfedge) => self.loop_of(halfedge),
        }
    }

    /// The vertices at the two ends of an arc, as places in the list of new
    /// ones. An arc with none has a place after them.
    fn ends(&self, index: usize) -> [usize; 2] {
        let own = self.new.len() + index;
        self.edges[index].ends.unwrap_or([own; 2])
    }

    /// The vertex at this place, if it has been made.
    fn vertex(&self, end: usize) -> Option<Handle<Vertex>> {
        self.vertices.get(end).copied().flatten()
    }

    fn loop_of(&self, halfedge: Handle<HalfEdge>) -> Result<Handle<Loop>, TopologyError> {
        let halfedge = self.body.halfedges().get(halfedge)?;
        halfedge.parent_loop().ok_or(TopologyError::FreeHalfEdge)
    }

    /// Adds an arc that has an end on `loops`, all of which are of one face, if
    /// that does not split the face: it ends at a new vertex, or joins two
    /// loops, and the one that is gone is taken from `loops`. Returns whether it
    /// was added.
    fn attach(
        &mut self,
        loops: &mut Vec<Handle<Loop>>,
        index: usize,
    ) -> Result<bool, SplitFaceError> {
        let arc = &self.edges[index];
        let face = arc.names[self.side];
        let [start, end] = self.ends(index);
        let halfedge = match [start, end].map(|end| self.vertex(end)) {
            [Some(from), Some(to)] => {
                let [from, to] = self.corners(loops, arc, [from, to])?;
                let [first, second] = [self.loop_at(from)?, self.loop_at(to)?];
                if first == second {
                    return Ok(false);
                }
                let shapes = geometry_of(arc, self.side);
                let face = self.body.loops().get(second)?.face();
                if self.body.faces().get(face)?.outer_loop() == second {
                    let made = self.body.make_edge_kill_hole(to, from, shapes)?;
                    loops.retain(|&bound| bound != first);
                    self.turned(arc, made)?
                } else {
                    loops.retain(|&bound| bound != second);
                    self.body.make_edge_kill_hole(from, to, shapes)?
                }
            }
            [Some(from), None] => {
                let corner = self.corner(loops, from, arc, true)?;
                self.grow(arc, corner, true, end)?
            }
            [None, Some(to)] => {
                let corner = self.corner(loops, to, arc, false)?;
                self.grow(arc, corner, false, start)?
            }
            [None, None] => return Err(SplitFaceError::NotOnBoundary { face }),
        };
        self.arcs[index] = Some(halfedge);
        self.loosen(arc, halfedge)?;
        Ok(true)
    }

    /// Adds an arc that splits a piece of a face, with both ends on one of
    /// `loops`. Adds the loop of the new piece to them.
    fn close(&mut self, loops: &mut Vec<Handle<Loop>>, index: usize) -> Result<(), SplitFaceError> {
        let arc = &self.edges[index];
        let faces = arc.names;
        let [Some(start), Some(end)] = self.ends(index).map(|end| self.vertex(end)) else {
            let face = faces[self.side];
            return Err(SplitFaceError::NotOnBoundary { face });
        };
        let [from, to] = self.corners(loops, arc, [start, end])?;
        let bound = self.loop_at(from)?;
        if self.loop_at(to)? != bound {
            return Err(SplitFaceError::EndsApart { faces });
        }
        // Between two corners there is nothing to choose.
        let alone = from != to || self.is_alone(arc, from)?;
        let piece = self.body.loops().get(bound)?.face();
        let piece = self.body.faces().get(piece)?;
        let outer = piece.outer_loop();
        let is_hole = outer != bound;
        let others: Vec<_> = piece
            .inner_loops()
            .iter()
            .copied()
            .filter(|&hole| hole != bound)
            .collect();
        let mut way = Way {
            corners: [from, to],
            along: true,
            alone,
        };
        let mut parted = self.part(arc, way, &[])?;
        if is_hole && !self.is_round(parted.made, bound, arc)? {
            self.rejoin(&parted)?;
            way = Way {
                corners: [to, from],
                along: false,
                alone: !alone,
            };
            parted = self.part(arc, way, &[])?;
        }
        // Its tolerance counts where the loops are compared.
        self.loosen(arc, parted.halfedge)?;
        if is_hole && self.touch(outer, parted.made)? {
            return Err(SplitFaceError::EndsApart { faces });
        }
        let inside = self.holes_in(&others, parted.made, faces[self.side])?;
        if !inside.is_empty() {
            self.rejoin(&parted)?;
            parted = self.part(arc, way, &inside)?;
            self.loosen(arc, parted.halfedge)?;
            loops.retain(|bound| !inside.contains(bound));
        }
        loops.push(parted.made);
        loops.extend(parted.holes);
        self.arcs[index] = Some(parted.halfedge);
        Ok(())
    }

    /// Whether `made` is the outer loop, and `other` the hole, of the two that
    /// `arc` made of the loop of a hole.
    ///
    /// Their signed areas add up to that of the hole, which is negative for a
    /// face on the left of its loops, and zero for a curve that is closed inside
    /// the face. So the outer one is larger by the area of the hole at least,
    /// however small its piece is.
    fn is_round(
        &self,
        made: Handle<Loop>,
        other: Handle<Loop>,
        arc: &ArcEdge,
    ) -> Result<bool, SplitFaceError> {
        let face = self.body.loops().get(made)?.face();
        let anticlockwise = self.body.faces().get(face)?.same_sense();
        let areas = [self.area(made)?, self.area(other)?];
        let [Some(made), Some(other)] = areas else {
            return Err(SplitFaceError::SidesUnclear { faces: arc.names });
        };
        match made.plus(other.reversed()).winding() {
            Some(found) => Ok((found == Winding::CounterClockwise) == anticlockwise),
            None => Err(SplitFaceError::SidesUnclear { faces: arc.names }),
        }
    }

    /// The area in (u, v) that a loop goes round, positive if anticlockwise.
    /// `None` if it has a p-curve of an unknown kind, or goes round the surface.
    ///
    /// Where two sides do not quite meet, their corner can be anywhere between
    /// the two ends, which widens the bound by the area that this can move, to
    /// first order.
    fn area(&self, bound: Handle<Loop>) -> Result<Option<SignedArea>, SplitFaceError> {
        if self.goes_round(bound)? {
            return Ok(None);
        }
        let mut corners = Vec::new();
        let mut bulges = SignedArea::ZERO;
        for handle in self.around(bound)? {
            let (start, end) = ends_of(&self.body, handle)?;
            corners.extend([start, end]);
            let halfedge = self.body.halfedges().get(handle)?;
            let pcurve = halfedge.pcurve().ok_or(TopologyError::FreeHalfEdge)?;
            let any = pcurve.as_any();
            let bulge = if any.is::<Line2>() {
                SignedArea::ZERO
            } else if let Some(circle) = any.downcast_ref::<Circle2>() {
                circle.chord_area()
            } else if let Some(ellipse) = any.downcast_ref::<Ellipse2>() {
                ellipse.chord_area()
            } else if let Some(spline) = any.downcast_ref::<NurbsCurve2>() {
                spline.chord_area()?
            } else {
                return Ok(None);
            };
            let along = self.body.edges().get(halfedge.edge())?.halfedge() == handle;
            bulges = bulges.plus(if along { bulge } else { bulge.reversed() });
        }
        let apart = |a: Point2, b: Point2| (a.u - b.u).hypot(a.v - b.v);
        let ends = corners.iter().skip(1).step_by(2);
        let starts = corners.iter().step_by(2).cycle().skip(1);
        let gaps: f64 = ends
            .zip(starts)
            .map(|(&end, &start)| apart(end, start))
            .sum();
        let reach = corners.iter().map(|&at| apart(at, corners[0]));
        let loose = SignedArea::new(0.0, gaps * reach.fold(0.0, f64::max));
        Ok(Some(SignedArea::polygon(&corners).plus(bulges).plus(loose)))
    }

    /// Splits `face`, whose ID is `id`, along the arcs in `left`.
    ///
    /// First come the arcs that split nothing: they join the holes to each other
    /// and to the outer loop while all are still on one face. Where no arc that is
    /// left reaches a loop, one gets a vertex inside the face to start from. The
    /// arcs that are left over then split it.
    fn split(
        &mut self,
        id: StableId,
        face: Handle<Face>,
        mut left: Vec<usize>,
    ) -> Result<(), SplitFaceError> {
        let bounds = self.body.faces().get(face)?;
        let mut loops = vec![bounds.outer_loop()];
        loops.extend(bounds.inner_loops());
        let added = left.clone();
        let mut closing = Vec::new();
        while !left.is_empty() {
            let Some(place) = self.next_arc(&loops, &left)? else {
                loops.push(self.start_inside(face, left[0])?);
                continue;
            };
            let index = left.remove(place);
            if !self.attach(&mut loops, index)? {
                closing.push(index);
            }
        }
        for index in closing {
            self.close(&mut loops, index)?;
        }
        for index in added {
            if let Some(halfedge) = self.arcs[index] {
                let twin = self.body.halfedges().get(halfedge)?.twin();
                if self.loop_of(halfedge)? == self.loop_of(twin)? {
                    let faces = self.edges[index].names;
                    return Err(SplitFaceError::LooseChain { faces });
                }
            }
        }
        self.body.renew_id(Entity::Face(face))?;
        for bound in loops {
            let piece = self.body.loops().get(bound)?.face();
            self.body.set_parents(Entity::Face(piece), &[id])?;
        }
        Ok(())
    }
}

fn geometry_of(arc: &ArcEdge, side: usize) -> EdgeGeometry {
    EdgeGeometry {
        curve: arc.curve.clone(),
        along: arc.pcurves[side].clone(),
        against: arc.pcurves[side].clone(),
    }
}

/// How far apart in space two places of a surface near each other are, to first
/// order at the first, as the geometric check has it.
fn gap(surface: &dyn Surface, a: Point2, b: Point2) -> Result<f64, GeometryError> {
    let d = surface.derivatives(a.u, a.v, 1)?;
    let along = |i, j| d.get(i, j).ok_or(GeometryError::InvalidDirection);
    Ok((along(1, 0)? * (b.u - a.u) + along(0, 1)? * (b.v - a.v)).length())
}

/// A copy of the operand `side`, whose edges were cut at `new`, with each face
/// split along the arcs that are on it. `edges` are the arcs, as
/// [`arc_edges`](crate::arc_edges::arc_edges) makes them.
///
/// An arc that is already an edge of this operand, as
/// [`contact_edges`](crate::arc_edges::contact_edges) makes them, is that edge:
/// nothing is added for it.
///
/// The arcs are added one by one, each from an end that is on the boundary of
/// the face or on an arc already there. Where a vertex has several corners, the
/// arc goes into the one that its direction in (u, v) is in, and it is a
/// [`TangentContact`](BooleanFault::TangentContact) if it leaves along an edge:
/// exactly, for two straight p-curves, and else by less than the angular
/// tolerance (`<`).
///
/// Arcs that do not reach the boundary get a vertex inside the face to start
/// from, and so does a closed one with no vertex. The curve that they close
/// then becomes a hole of what is round it. It must be closed in (u, v), so one
/// round a cylinder has to meet the seam.
///
/// The arcs must not cross each other or themselves except at a vertex. A chain
/// that crosses itself is split with no error, and `validate` finds its loop.
///
/// The arcs may join the holes of a face to each other and to its outer loop.
/// Any other hole goes to the piece that it is in, and is
/// [`FaceHasHoles`](SplitFaceError::FaceHasHoles) if a corner of either, or
/// the middle of an edge, is strictly closer than the tolerance (`<`) to the
/// other. `split` is left as it was, also where this fails.
pub(crate) fn split_faces(
    split: &SplitEdges,
    side: Operand,
    edges: &[ArcEdge],
    new: &[NewVertex],
    tolerance: Tolerance,
) -> Result<SplitFaces, SplitFaceError> {
    let side = usize::from(side == Operand::Second);
    let mut on: BTreeMap<StableId, (Handle<Face>, Vec<usize>)> = BTreeMap::new();
    let mut made = vec![None; edges.len()];
    for (index, arc) in edges.iter().enumerate() {
        if let Some(halfedge) = arc.held.as_ref().and_then(|held| held.of(side)) {
            made[index] = Some(halfedge);
            continue;
        }
        let face = arc.faces[side];
        let id = split.body.faces().id(face)?;
        on.entry(id).or_insert((face, Vec::new())).1.push(index);
    }
    let mut work = Work {
        body: split.body.duplicate(),
        side,
        edges,
        new,
        vertices: split.vertices.clone(),
        arcs: made,
        tolerance,
    };
    let faces = split.body.faces();
    let faces = faces.iter().map(|(face, _)| faces.id(face));
    let faces = faces.collect::<Result<_, _>>()?;
    for (id, (face, arcs)) in on {
        work.split(id, face, arcs)?;
    }
    // Without those of the arcs that had none.
    work.vertices.truncate(new.len());
    let mut touches = Vec::new();
    let elsewhere = new.iter().zip(&work.vertices);
    for (vertex, _) in elsewhere.filter(|(_, here)| here.is_none()) {
        for &(of, face) in &vertex.faces {
            if usize::from(of == Operand::Second) == side {
                touches.push(Touch {
                    face: split.body.faces().id(face)?,
                    at: vertex.position,
                    tolerance: vertex.tolerance,
                });
            }
        }
    }
    let labels = edges.iter().zip(&work.arcs);
    let labels = labels.filter_map(|(edge, &made)| Some((made?, edge.sides?[side])));
    Ok(SplitFaces {
        labels: labels.collect(),
        overlaps: BTreeMap::new(),
        faces,
        touches,
        stretches: Vec::new(),
        body: work.body,
        vertices: work.vertices,
        // Every arc is on one face, and that face took all of its arcs.
        arcs: work.arcs.into_iter().flatten().collect(),
    })
}

#[cfg(test)]
mod tests;
