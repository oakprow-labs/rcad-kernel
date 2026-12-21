//! Euler operators: the only way to change a [`Body`]'s structure.
//!
//! After Mäntylä, *An Introduction to Solid Modeling* (1988). Each operator
//! keeps the Euler-Poincaré formula true, has an inverse, and either succeeds
//! or leaves the body as it was.
//!
//! They guarantee structure, not geometry. That a curve really joins its
//! edge's vertices, or that a p-curve matches it, is for validation to check.
//!
//! A [collapsed-side marker](crate::CollapsedSideMarker) is a path between two
//! neighbouring halfedges of a loop, on their face's surface. Which side of a
//! change it belongs on needs geometry, so an operator never chooses: it fails
//! with [`TopologyError::CornerHasMarker`], after its other checks on the body
//! and its arguments, if there is a marker at a corner where it adds or
//! removes an edge, or on a halfedge it removes, frees or gives a p-curve of
//! another surface. Any other marker stays on its halfedge.

use crate::entities::HalfEdgeSide;
use crate::{Body, Edge, Face, HalfEdge, Handle, Loop, LoopBoundary, Shell, TopologyError, Vertex};
use geometry::{Curve, Curve2, Point3, Surface};
use std::sync::Arc;

/// The geometry of a new edge.
pub struct EdgeGeometry {
    /// Runs from the edge's first vertex to its second.
    pub curve: Arc<dyn Curve + Send + Sync>,
    /// The p-curve of the halfedge running the way `curve` does.
    pub along: Arc<dyn Curve2 + Send + Sync>,
    /// The p-curve of the halfedge running against `curve`. It still has
    /// `curve`'s parameter; see [`Curve2`]. The same as `along` if both
    /// halfedges are on one face, except on a seam.
    pub against: Arc<dyn Curve2 + Send + Sync>,
}

/// The surface of a new face, when it is not the one being split.
pub struct FaceGeometry {
    pub surface: Arc<dyn Surface + Send + Sync>,
    /// P-curves on `surface` for the existing halfedges that move to the new
    /// face, in loop order.
    pub pcurves: Vec<Arc<dyn Curve2 + Send + Sync>>,
}

/// A place in a loop where an edge can be attached.
///
/// A vertex is not enough to say where: one with several edges has a corner
/// between each two that are neighbours, and an edge can go into any of them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Corner {
    /// The only vertex of a loop that has no edges.
    LoneVertex(Handle<Loop>),
    /// The start of this halfedge, between it and the one before it.
    Before(Handle<HalfEdge>),
}

/// What is at a [`Corner`].
struct Place {
    vertex: Handle<Vertex>,
    parent_loop: Handle<Loop>,
    /// The halfedges ending and starting here, unless the vertex is alone.
    neighbours: Option<(Handle<HalfEdge>, Handle<HalfEdge>)>,
}

impl Body {
    /// MVFS: makes a shell of one face on `surface`, bounded by a single
    /// vertex at `position`. Returns the face's loop.
    ///
    /// Fails with [`TopologyError::NonFinitePosition`] if `position` is not
    /// finite, or if the body has no room for more entities.
    pub fn make_vertex_face_shell(
        &mut self,
        position: Point3,
        surface: Arc<dyn Surface + Send + Sync>,
    ) -> Result<Handle<Loop>, TopologyError> {
        if !position.is_finite() {
            return Err(TopologyError::NonFinitePosition);
        }
        let face = self.faces.next_handle()?;
        let vertex = self.vertices.insert(Vertex {
            position,
            outgoing: None,
            tolerance: None,
        })?;
        let boundary = LoopBoundary::Vertex(vertex);
        let outer = match self.loops.insert(Loop { face, boundary }) {
            Ok(outer) => outer,
            Err(error) => {
                self.vertices.remove(vertex)?;
                return Err(error);
            }
        };
        let shell = match self.shells.insert(Shell { faces: vec![face] }) {
            Ok(shell) => shell,
            Err(error) => {
                self.vertices.remove(vertex)?;
                self.loops.remove(outer)?;
                return Err(error);
            }
        };
        if let Err(error) = self.faces.insert(Face {
            shell,
            outer,
            inner: Vec::new(),
            surface,
            same_sense: true,
        }) {
            self.vertices.remove(vertex)?;
            self.loops.remove(outer)?;
            self.shells.remove(shell)?;
            return Err(error);
        }
        Ok(outer)
    }

    /// KVFS, the inverse of
    /// [`make_vertex_face_shell`](Self::make_vertex_face_shell): removes a
    /// shell whose only boundary is the lone vertex of `outer`.
    ///
    /// Fails with [`TopologyError::LoopHasEdges`] if `outer` has edges,
    /// [`TopologyError::NotOuterLoop`] if it is a hole,
    /// [`TopologyError::FaceHasOtherLoops`] if its face has holes, or
    /// [`TopologyError::ShellHasOtherFaces`] if the shell has other faces.
    pub fn kill_vertex_face_shell(&mut self, outer: Handle<Loop>) -> Result<(), TopologyError> {
        let bound = self.loops.get(outer)?;
        let LoopBoundary::Vertex(vertex) = bound.boundary else {
            return Err(TopologyError::LoopHasEdges);
        };
        let face_handle = bound.face;
        let face = self.faces.get(face_handle)?;
        let shell = face.shell;
        if face.outer != outer {
            return Err(TopologyError::NotOuterLoop);
        }
        if !face.inner.is_empty() {
            return Err(TopologyError::FaceHasOtherLoops);
        }
        if self.shells.get(shell)?.faces.len() != 1 {
            return Err(TopologyError::ShellHasOtherFaces);
        }
        self.vertices.remove(vertex)?;
        self.loops.remove(outer)?;
        self.faces.remove(face_handle)?;
        self.shells.remove(shell)?;
        Ok(())
    }

    /// MEV: makes a vertex at `position`, and an edge to it from the vertex at
    /// `corner`. Both sides of the edge are in the corner's loop.
    ///
    /// Returns the halfedge running to the new vertex, which is the way the
    /// edge's curve must run. To continue from the new vertex, use the corner
    /// before its twin.
    ///
    /// Fails with [`TopologyError::LoopHasEdges`] if `corner` is the lone
    /// vertex of a loop that has edges, [`TopologyError::FreeHalfEdge`] if it
    /// is before a free halfedge, [`TopologyError::NonFinitePosition`] if
    /// `position` is not finite, [`TopologyError::CornerHasMarker`] if `corner`
    /// has a marker, or if the body has no room for more entities.
    pub fn make_edge_vertex(
        &mut self,
        corner: Corner,
        position: Point3,
        geometry: EdgeGeometry,
    ) -> Result<Handle<HalfEdge>, TopologyError> {
        if !position.is_finite() {
            return Err(TopologyError::NonFinitePosition);
        }
        let start = self.place(corner)?;
        self.refuse_marker_at(&start)?;
        let end = self.vertices.insert(Vertex {
            position,
            outgoing: None,
            tolerance: None,
        })?;
        let (out, back) = match self.insert_edge(start.vertex, end, start.parent_loop, geometry) {
            Ok(pair) => pair,
            Err(error) => {
                self.vertices.remove(end)?;
                return Err(error);
            }
        };
        self.vertices.get_mut(end)?.outgoing = Some(back);
        self.attach(&start, back, out)?;
        if start.neighbours.is_none() {
            self.loops.get_mut(start.parent_loop)?.boundary = LoopBoundary::HalfEdges(out);
        }
        Ok(out)
    }

    /// KEV, the inverse of [`make_edge_vertex`](Self::make_edge_vertex):
    /// removes the edge of `halfedge` and the vertex `halfedge` points to.
    ///
    /// Fails with [`TopologyError::FreeHalfEdge`] if `halfedge` is free,
    /// [`TopologyError::ClosedEdge`] if both ends of the edge are one vertex,
    /// [`TopologyError::VertexHasOtherEdges`] if that vertex is the end of any
    /// other edge, or [`TopologyError::CornerHasMarker`] if a corner at either
    /// end of the edge has a marker.
    pub fn kill_edge_vertex(&mut self, halfedge: Handle<HalfEdge>) -> Result<(), TopologyError> {
        let out = self.halfedges.get(halfedge)?;
        let (start, twin) = (out.origin, out.twin);
        let (edge, parent_loop) = (out.edge, out.require_loop()?);
        let end = self.halfedges.get(twin)?.origin;
        if end == start {
            return Err(TopologyError::ClosedEdge);
        }
        // A loop turns straight back only at a vertex with a single edge.
        if out.next != twin {
            return Err(TopologyError::VertexHasOtherEdges);
        }
        self.refuse_markers_at_ends(halfedge)?;

        let next = self.detach(twin, halfedge)?;
        let bound = self.loops.get_mut(parent_loop)?;
        match next {
            None => bound.boundary = LoopBoundary::Vertex(start),
            Some(next) => {
                let removed = [halfedge, twin].map(LoopBoundary::HalfEdges);
                if removed.contains(&bound.boundary) {
                    bound.boundary = LoopBoundary::HalfEdges(next);
                }
            }
        }
        self.halfedges.remove(halfedge)?;
        self.halfedges.remove(twin)?;
        self.edges.remove(edge)?;
        self.vertices.remove(end)?;
        Ok(())
    }

    /// MEF: makes an edge between two corners of one loop, splitting its face
    /// in two. Returns the halfedge running from `from` to `to`, which is the
    /// way the edge's curve must run.
    ///
    /// That halfedge is on the new face, along with those from `to` round to
    /// `from`. The rest of the loop, and any other loops of the face, stay
    /// where they are. To take a hole along, join it to the part that moves
    /// with [`make_edge_kill_hole`](Self::make_edge_kill_hole), and cut it free
    /// again afterwards.
    ///
    /// The two corners can be the same. The edge is then closed, and bounds
    /// the new face alone.
    ///
    /// With no `face`, the new face is on the surface of the old one and the
    /// halfedges that move keep their p-curves.
    ///
    /// Fails with [`TopologyError::CornersInDifferentLoops`],
    /// [`TopologyError::LoopHasEdges`] or [`TopologyError::FreeHalfEdge`] as
    /// for [`make_edge_vertex`](Self::make_edge_vertex), the latter also if a
    /// halfedge that would move is free, [`TopologyError::WrongPcurveCount`]
    /// if `face` does not have one p-curve for each halfedge that moves,
    /// [`TopologyError::CornerHasMarker`] if either corner has a marker or, with
    /// a `face`, a halfedge that moves does, or if the body has no room for more
    /// entities.
    pub fn make_edge_face(
        &mut self,
        from: Corner,
        to: Corner,
        geometry: EdgeGeometry,
        face: Option<FaceGeometry>,
    ) -> Result<Handle<HalfEdge>, TopologyError> {
        let closed = from == to;
        let (from, to) = (self.place(from)?, self.place(to)?);
        let old_loop = from.parent_loop;
        if to.parent_loop != old_loop {
            return Err(TopologyError::CornersInDifferentLoops);
        }
        let moved = match (from.neighbours, to.neighbours) {
            (Some((_, end)), Some((_, first))) => self.run(first, end)?,
            _ => Vec::new(),
        };
        let old_face = self.faces.get(self.loops.get(old_loop)?.face)?;
        let shell = old_face.shell;
        let same_sense = old_face.same_sense;
        let (surface, pcurves) = match face {
            Some(face) => (face.surface, Some(face.pcurves)),
            None => (old_face.surface.clone(), None),
        };
        check_count(&moved, pcurves.as_deref())?;
        self.refuse_marker_at(&from)?;
        self.refuse_marker_at(&to)?;
        if pcurves.is_some() {
            self.refuse_markers(&moved)?;
        }

        let new_face = self.faces.next_handle()?;
        let new_loop = self.loops.insert(Loop {
            face: new_face,
            boundary: LoopBoundary::HalfEdges(self.halfedges.next_handle()?),
        })?;
        if let Err(error) = self.faces.insert(Face {
            shell,
            outer: new_loop,
            inner: Vec::new(),
            surface,
            same_sense,
        }) {
            self.loops.remove(new_loop)?;
            return Err(error);
        }
        let (out, back) = match self.insert_edge(from.vertex, to.vertex, new_loop, geometry) {
            Ok(pair) => pair,
            Err(error) => {
                self.loops.remove(new_loop)?;
                self.faces.remove(new_face)?;
                return Err(error);
            }
        };
        if closed {
            self.link(out, out)?;
            self.attach(&from, back, back)?;
        } else {
            self.attach(&from, back, out)?;
            self.attach(&to, out, back)?;
        }
        self.halfedges.get_mut(back)?.set_loop(old_loop)?;
        self.reassign(&moved, new_loop, pcurves)?;
        // What it named before may have moved.
        self.loops.get_mut(old_loop)?.boundary = LoopBoundary::HalfEdges(back);
        self.shells.get_mut(shell)?.faces.push(new_face);
        Ok(out)
    }

    /// KEF, the inverse of [`make_edge_face`](Self::make_edge_face): removes
    /// the edge of `halfedge` and the face `halfedge` is on, which becomes
    /// part of the face on the other side.
    ///
    /// `pcurves` are for the killed face's other halfedges, on the surface of
    /// the face they move to, in loop order from the one after `halfedge`.
    /// With `None` they keep the ones they have, which is right only if both
    /// faces are on one surface.
    ///
    /// Fails with [`TopologyError::FreeHalfEdge`] if either side of the edge or
    /// a halfedge that would move is free, [`TopologyError::EdgeInsideLoop`] if
    /// both sides are in one loop, [`TopologyError::FaceHasOtherLoops`] if the
    /// face to be removed has holes, [`TopologyError::WrongPcurveCount`], or
    /// [`TopologyError::CornerHasMarker`] if a corner at either end of the edge
    /// has a marker or, with `pcurves`, a halfedge that moves does.
    pub fn kill_edge_face(
        &mut self,
        halfedge: Handle<HalfEdge>,
        pcurves: Option<Vec<Arc<dyn Curve2 + Send + Sync>>>,
    ) -> Result<(), TopologyError> {
        let out = self.halfedges.get(halfedge)?;
        let (vertex, twin, next) = (out.origin, out.twin, out.next);
        let (edge, old_loop) = (out.edge, out.require_loop()?);
        let back = self.halfedges.get(twin)?;
        let (kept_loop, twin_next) = (back.require_loop()?, back.next);
        if kept_loop == old_loop {
            return Err(TopologyError::EdgeInsideLoop);
        }
        let old_face = self.loops.get(old_loop)?.face;
        let face = self.faces.get(old_face)?;
        let shell = face.shell;
        if !face.inner.is_empty() {
            return Err(TopologyError::FaceHasOtherLoops);
        }
        let moved = self.run(next, halfedge)?;
        check_count(&moved, pcurves.as_deref())?;
        self.refuse_markers_at_ends(halfedge)?;
        if pcurves.is_some() {
            self.refuse_markers(&moved)?;
        }

        // A halfedge alone in its loop leaves nothing to link to.
        let rest = if next == halfedge {
            self.detach(twin, twin)?
        } else if twin_next == twin {
            self.detach(halfedge, halfedge)?
        } else {
            self.detach(halfedge, twin)?;
            self.detach(twin, halfedge)?
        };
        self.loops.get_mut(kept_loop)?.boundary = boundary_of(rest, vertex);
        self.reassign(&moved, kept_loop, pcurves)?;
        self.shells
            .get_mut(shell)?
            .faces
            .retain(|&face| face != old_face);
        self.halfedges.remove(halfedge)?;
        self.halfedges.remove(twin)?;
        self.edges.remove(edge)?;
        self.faces.remove(old_face)?;
        self.loops.remove(old_loop)?;
        Ok(())
    }

    /// KEMH: removes an edge that has one loop on both sides, splitting the
    /// loop in two. The part `halfedge` runs to becomes a hole in the same
    /// face, and is returned; the part it runs from stays the loop it was.
    /// Either can be left a lone vertex.
    ///
    /// Which part is really the hole depends on the geometry, so it is for
    /// the caller to choose `halfedge` or its twin.
    ///
    /// Fails with [`TopologyError::FreeHalfEdge`] if either side of the edge or
    /// a halfedge that would move is free, [`TopologyError::EdgeBetweenLoops`]
    /// if the sides are in different loops, [`TopologyError::CornerHasMarker`]
    /// if a corner at either end of the edge has a marker, or if the body has no
    /// room for another loop.
    pub fn kill_edge_make_hole(
        &mut self,
        halfedge: Handle<HalfEdge>,
    ) -> Result<Handle<Loop>, TopologyError> {
        let out = self.halfedges.get(halfedge)?;
        let (start, twin, next) = (out.origin, out.twin, out.next);
        let (edge, old_loop) = (out.edge, out.require_loop()?);
        let back = self.halfedges.get(twin)?;
        let end = back.origin;
        if back.require_loop()? != old_loop {
            return Err(TopologyError::EdgeBetweenLoops);
        }
        let moved = self.run(next, twin)?;
        self.refuse_markers_at_ends(halfedge)?;
        let face = self.loops.get(old_loop)?.face;
        let hole = self.loops.insert(Loop {
            face,
            boundary: boundary_of(moved.first().copied(), end),
        })?;

        let rest = self.detach(twin, halfedge)?;
        self.detach(halfedge, twin)?;
        self.loops.get_mut(old_loop)?.boundary = boundary_of(rest, start);
        self.reassign(&moved, hole, None)?;
        self.faces.get_mut(face)?.inner.push(hole);
        self.halfedges.remove(halfedge)?;
        self.halfedges.remove(twin)?;
        self.edges.remove(edge)?;
        Ok(hole)
    }

    /// MEKH, the inverse of
    /// [`kill_edge_make_hole`](Self::kill_edge_make_hole): makes an edge from
    /// `from` to a corner of a hole in the same face, making the hole part of
    /// the loop of `from`. Returns the halfedge running to the hole, which is
    /// the way the edge's curve must run.
    ///
    /// Fails with [`TopologyError::NotAnotherHole`] if `hole` is not in an
    /// inner loop of the face, or is in the loop of `from`,
    /// [`TopologyError::LoopHasEdges`] or [`TopologyError::FreeHalfEdge`] as
    /// for [`make_edge_vertex`](Self::make_edge_vertex), the latter also if a
    /// halfedge that would move is free, [`TopologyError::CornerHasMarker`] if
    /// either corner has a marker, or if the body has no room for more entities.
    pub fn make_edge_kill_hole(
        &mut self,
        from: Corner,
        hole: Corner,
        geometry: EdgeGeometry,
    ) -> Result<Handle<HalfEdge>, TopologyError> {
        let (from, to) = (self.place(from)?, self.place(hole)?);
        let (kept_loop, old_loop) = (from.parent_loop, to.parent_loop);
        let face = self.loops.get(kept_loop)?.face;
        if old_loop == kept_loop || !self.faces.get(face)?.inner.contains(&old_loop) {
            return Err(TopologyError::NotAnotherHole);
        }
        let moved = match to.neighbours {
            Some((last, first)) => {
                let mut moved = self.run(first, last)?;
                self.halfedges.get(last)?.require_loop()?;
                moved.push(last);
                moved
            }
            None => Vec::new(),
        };
        self.refuse_marker_at(&from)?;
        self.refuse_marker_at(&to)?;

        let (out, back) = self.insert_edge(from.vertex, to.vertex, kept_loop, geometry)?;
        self.attach(&from, back, out)?;
        self.attach(&to, out, back)?;
        self.reassign(&moved, kept_loop, None)?;
        if from.neighbours.is_none() {
            self.loops.get_mut(kept_loop)?.boundary = LoopBoundary::HalfEdges(out);
        }
        self.faces
            .get_mut(face)?
            .inner
            .retain(|&inner| inner != old_loop);
        self.loops.remove(old_loop)?;
        Ok(out)
    }

    /// Fails with [`TopologyError::LoopHasEdges`] if `corner` is the lone
    /// vertex of a loop that has edges, or [`TopologyError::FreeHalfEdge`] if
    /// it is before a free halfedge.
    fn place(&self, corner: Corner) -> Result<Place, TopologyError> {
        match corner {
            Corner::LoneVertex(parent_loop) => match self.loops.get(parent_loop)?.boundary {
                LoopBoundary::Vertex(vertex) => Ok(Place {
                    vertex,
                    parent_loop,
                    neighbours: None,
                }),
                LoopBoundary::HalfEdges(_) => Err(TopologyError::LoopHasEdges),
            },
            Corner::Before(next) => {
                let halfedge = self.halfedges.get(next)?;
                Ok(Place {
                    vertex: halfedge.origin,
                    parent_loop: halfedge.require_loop()?,
                    neighbours: Some((halfedge.prev, next)),
                })
            }
        }
    }

    /// Fails with [`TopologyError::CornerHasMarker`] if one of `halfedges` has a
    /// marker.
    pub(crate) fn refuse_markers(
        &self,
        halfedges: &[Handle<HalfEdge>],
    ) -> Result<(), TopologyError> {
        for &halfedge in halfedges {
            if self.halfedges.get(halfedge)?.collapsed_side().is_some() {
                return Err(TopologyError::CornerHasMarker);
            }
        }
        Ok(())
    }

    /// The same, for the corners on both sides of both ends of the edge of
    /// `halfedge`, all of which change if the edge goes.
    pub(crate) fn refuse_markers_at_ends(
        &self,
        halfedge: Handle<HalfEdge>,
    ) -> Result<(), TopologyError> {
        let out = self.halfedges.get(halfedge)?;
        let after_twin = self.halfedges.get(out.twin)?.next;
        self.refuse_markers(&[halfedge, out.next, out.twin, after_twin])
    }

    /// The same, for a corner an edge would be attached at.
    fn refuse_marker_at(&self, place: &Place) -> Result<(), TopologyError> {
        match place.neighbours {
            Some((_, next)) => self.refuse_markers(&[next]),
            None => Ok(()),
        }
    }

    /// The halfedges from `first` up to but not including `end`, which must be
    /// in the same loop. Fails with [`TopologyError::FreeHalfEdge`] if one of
    /// them is free, so that a caller can move them all once it has started.
    fn run(
        &self,
        first: Handle<HalfEdge>,
        end: Handle<HalfEdge>,
    ) -> Result<Vec<Handle<HalfEdge>>, TopologyError> {
        let mut run = Vec::new();
        let mut at = first;
        while at != end {
            let halfedge = self.halfedges.get(at)?;
            halfedge.require_loop()?;
            run.push(at);
            at = halfedge.next;
        }
        Ok(run)
    }

    /// Moves halfedges to another loop, with new p-curves if there are any.
    fn reassign(
        &mut self,
        moved: &[Handle<HalfEdge>],
        parent_loop: Handle<Loop>,
        pcurves: Option<Vec<Arc<dyn Curve2 + Send + Sync>>>,
    ) -> Result<(), TopologyError> {
        for &halfedge in moved {
            self.halfedges.get_mut(halfedge)?.set_loop(parent_loop)?;
        }
        for (&halfedge, pcurve) in moved.iter().zip(pcurves.into_iter().flatten()) {
            self.halfedges.get_mut(halfedge)?.side = HalfEdgeSide::OnFace {
                parent_loop,
                pcurve,
                collapsed: None,
            };
        }
        Ok(())
    }

    /// Links one end of a new edge into `place`: `arriving` ends there and
    /// `leaving` starts there.
    fn attach(
        &mut self,
        place: &Place,
        arriving: Handle<HalfEdge>,
        leaving: Handle<HalfEdge>,
    ) -> Result<(), TopologyError> {
        match place.neighbours {
            Some((prev, next)) => {
                self.link(prev, leaving)?;
                self.link(arriving, next)
            }
            None => {
                self.vertices.get_mut(place.vertex)?.outgoing = Some(leaving);
                self.link(arriving, leaving)
            }
        }
    }

    /// Undoes [`attach`](Self::attach), leaving the edge itself in place.
    /// Returns the halfedge that now starts at that corner, or `None` if the
    /// vertex has no other edges.
    fn detach(
        &mut self,
        arriving: Handle<HalfEdge>,
        leaving: Handle<HalfEdge>,
    ) -> Result<Option<Handle<HalfEdge>>, TopologyError> {
        let next = self.halfedges.get(arriving)?.next;
        let removed = self.halfedges.get(leaving)?;
        let (vertex, prev, edge) = (removed.origin, removed.prev, removed.edge);
        if next == leaving {
            self.vertices.get_mut(vertex)?.outgoing = None;
            return Ok(None);
        }
        // Compares edges because both halfedges of a closed one start here.
        if let Some(outgoing) = self.vertices.get(vertex)?.outgoing
            && self.halfedges.get(outgoing)?.edge == edge
        {
            self.vertices.get_mut(vertex)?.outgoing = Some(next);
        }
        self.link(prev, next)?;
        Ok(Some(next))
    }

    /// Adds an edge and its two halfedges, the first from `start` to `end`
    /// and followed by the second. The links into the rest of the loop, and
    /// from the vertices, are left to the caller.
    fn insert_edge(
        &mut self,
        start: Handle<Vertex>,
        end: Handle<Vertex>,
        parent_loop: Handle<Loop>,
        geometry: EdgeGeometry,
    ) -> Result<(Handle<HalfEdge>, Handle<HalfEdge>), TopologyError> {
        let edge = self.edges.next_handle()?;
        let out = self.halfedges.next_handle()?;
        // Until the second exists, `out` stands in for it.
        let halfedge = |origin, pcurve| HalfEdge {
            origin,
            twin: out,
            next: out,
            prev: out,
            edge,
            side: HalfEdgeSide::OnFace {
                parent_loop,
                pcurve,
                collapsed: None,
            },
        };
        self.halfedges.insert(halfedge(start, geometry.along))?;
        let back = match self.halfedges.insert(halfedge(end, geometry.against)) {
            Ok(back) => back,
            Err(error) => {
                self.halfedges.remove(out)?;
                return Err(error);
            }
        };
        if let Err(error) = self.edges.insert(Edge {
            halfedge: out,
            curve: geometry.curve,
            tolerance: None,
        }) {
            self.halfedges.remove(out)?;
            self.halfedges.remove(back)?;
            return Err(error);
        }
        self.halfedges.get_mut(out)?.twin = back;
        self.link(out, back)?;
        Ok((out, back))
    }

    /// Makes `second` follow `first`.
    pub(crate) fn link(
        &mut self,
        first: Handle<HalfEdge>,
        second: Handle<HalfEdge>,
    ) -> Result<(), TopologyError> {
        self.halfedges.get_mut(first)?.next = second;
        self.halfedges.get_mut(second)?.prev = first;
        Ok(())
    }
}

/// The boundary containing `halfedge`, or the lone `vertex` if there is none.
fn boundary_of(halfedge: Option<Handle<HalfEdge>>, vertex: Handle<Vertex>) -> LoopBoundary {
    halfedge.map_or(LoopBoundary::Vertex(vertex), LoopBoundary::HalfEdges)
}

fn check_count(
    moved: &[Handle<HalfEdge>],
    pcurves: Option<&[Arc<dyn Curve2 + Send + Sync>]>,
) -> Result<(), TopologyError> {
    match pcurves {
        Some(pcurves) if pcurves.len() != moved.len() => Err(TopologyError::WrongPcurveCount),
        _ => Ok(()),
    }
}

// Inline for states the public API cannot reach: running out of IDs partway,
// and shells that only later operators can build.
#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::IdSource;
    use geometry::{Frame, Line, Line2, ParameterRange, Plane, Point2, Vector2, Vector3};
    use numeric::Tolerance;

    const START: Point3 = Point3::new(0.0, 0.0, 0.0);
    const END: Point3 = Point3::new(1.0, 0.0, 0.0);

    pub(crate) fn plane() -> Arc<Plane> {
        let t = Tolerance::default();
        let (z, x) = (Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0));
        let side = ParameterRange::new(-2.0, 2.0).unwrap();
        let frame = Frame::new(START, z, x, t).unwrap();
        Arc::new(Plane::new(frame, side, side, t).unwrap())
    }

    pub(crate) fn segment() -> EdgeGeometry {
        let line = Line::between(START, END, Tolerance::default()).unwrap();
        let origin = Point2::new(0.0, 0.0);
        let pcurve = Line2::new(origin, Vector2::new(1.0, 0.0), line.domain()).unwrap();
        let pcurve = Arc::new(pcurve);
        EdgeGeometry {
            curve: Arc::new(line),
            along: pcurve.clone(),
            against: pcurve,
        }
    }

    fn counts(body: &Body) -> [usize; 6] {
        [
            body.vertices.len(),
            body.halfedges.len(),
            body.edges.len(),
            body.loops.len(),
            body.faces.len(),
            body.shells.len(),
        ]
    }

    // Each operator makes four entities, so it can fail at four points.
    #[test]
    fn running_out_of_ids_partway_changes_nothing() {
        let exhausted = Err(TopologyError::IdsExhausted);
        for remaining in 0..4 {
            let mut body = Body::new(IdSource::with_remaining(remaining));
            let made = body.make_vertex_face_shell(START, plane());
            assert_eq!(made, exhausted.map(|()| unreachable!()));
            assert_eq!(counts(&body), [0; 6], "{remaining} left");

            let mut body = Body::new(IdSource::with_remaining(4 + remaining));
            let outer = body.make_vertex_face_shell(START, plane()).unwrap();
            let boundary = body.loops.get(outer).unwrap().boundary;
            let made = body.make_edge_vertex(Corner::LoneVertex(outer), END, segment());
            assert_eq!(made.map(|_| ()), exhausted);
            assert_eq!(counts(&body), [1, 0, 0, 1, 1, 1], "{remaining} left");
            assert_eq!(body.loops.get(outer).unwrap().boundary, boundary);
        }
        let mut body = Body::new(IdSource::with_remaining(8));
        let outer = body.make_vertex_face_shell(START, plane()).unwrap();
        let made = body.make_edge_vertex(Corner::LoneVertex(outer), END, segment());
        assert!(made.is_ok());
    }

    /// Everything the operators below link together.
    fn state(body: &Body) -> String {
        let halfedges = body.halfedges.iter();
        let links: Vec<_> = halfedges
            .map(|(h, e)| (h, e.next, e.prev, e.parent_loop()))
            .collect();
        let loops = body.loops.iter();
        let loops: Vec<_> = loops.map(|(h, l)| (h, l.face, l.boundary)).collect();
        let faces = body.faces.iter();
        let faces: Vec<_> = faces.map(|(h, f)| (h, f.inner.clone())).collect();
        let shells = body.shells.iter();
        let shells: Vec<_> = shells.map(|(h, s)| (h, s.faces.clone())).collect();
        format!("{:?}", (counts(body), links, loops, faces, shells))
    }

    // Splitting a face makes five entities.
    #[test]
    fn running_out_of_ids_while_splitting_a_face_changes_nothing() {
        for remaining in 0..=5 {
            let mut body = Body::new(IdSource::with_remaining(8 + remaining));
            let outer = body.make_vertex_face_shell(START, plane()).unwrap();
            let out = body
                .make_edge_vertex(Corner::LoneVertex(outer), END, segment())
                .unwrap();
            let back = body.halfedges.get(out).unwrap().twin;
            let before = state(&body);
            let (from, to) = (Corner::Before(out), Corner::Before(back));
            let made = body.make_edge_face(from, to, segment(), None);
            assert_eq!(made.is_ok(), remaining == 5);
            if remaining < 5 {
                assert_eq!(made, Err(TopologyError::IdsExhausted));
                assert_eq!(state(&body), before, "{remaining} left");
            }
        }
    }

    #[test]
    fn face_with_a_hole_is_not_killed() {
        let mut body = Body::new(IdSource::new());
        let outer = body.make_vertex_face_shell(START, plane()).unwrap();
        let corner = Corner::LoneVertex(outer);
        let out = body
            .make_edge_face(corner, corner, segment(), None)
            .unwrap();
        let hole = body.make_vertex_face_shell(END, plane()).unwrap();
        let bound = body.halfedges.get(out).unwrap().parent_loop().unwrap();
        let face = body.loops.get(bound).unwrap().face;
        body.faces.get_mut(face).unwrap().inner.push(hole);
        let before = counts(&body);
        let refused = Err(TopologyError::FaceHasOtherLoops);
        assert_eq!(body.kill_edge_face(out, None), refused);
        assert_eq!(counts(&body), before);
        body.faces.get_mut(face).unwrap().inner.clear();
        assert_eq!(body.kill_edge_face(out, None), Ok(()));
    }

    // Cutting a hole free makes a loop, and joining it makes three entities.
    #[test]
    fn running_out_of_ids_while_changing_holes_changes_nothing() {
        for remaining in 0..=4 {
            let mut body = Body::new(IdSource::with_remaining(8 + remaining));
            let outer = body.make_vertex_face_shell(START, plane()).unwrap();
            let out = body
                .make_edge_vertex(Corner::LoneVertex(outer), END, segment())
                .unwrap();
            let before = state(&body);
            let cut = body.kill_edge_make_hole(out);
            let Ok(hole) = cut else {
                assert_eq!((cut, remaining), (Err(TopologyError::IdsExhausted), 0));
                assert_eq!(state(&body), before);
                continue;
            };
            let before = state(&body);
            let (from, to) = (Corner::LoneVertex(outer), Corner::LoneVertex(hole));
            let made = body.make_edge_kill_hole(from, to, segment());
            assert_eq!(made.is_ok(), remaining == 4);
            if remaining < 4 {
                assert_eq!(made, Err(TopologyError::IdsExhausted));
                assert_eq!(state(&body), before, "{remaining} left");
            }
        }
    }

    #[test]
    fn shell_with_another_loop_is_not_killed() {
        let refused = Err(TopologyError::ShellHasOtherFaces);
        let holes = Err(TopologyError::FaceHasOtherLoops);
        let mut body = Body::new(IdSource::new());
        let outer = body.make_vertex_face_shell(START, plane()).unwrap();
        let other = body.make_vertex_face_shell(END, plane()).unwrap();
        let face = body.loops.get(outer).unwrap().face;
        let shell = body.faces.get(face).unwrap().shell;

        body.faces.get_mut(face).unwrap().inner.push(other);
        assert_eq!(body.kill_vertex_face_shell(outer), holes);
        body.faces.get_mut(face).unwrap().inner.clear();

        let second = body.loops.get(other).unwrap().face;
        body.shells.get_mut(shell).unwrap().faces.push(second);
        assert_eq!(body.kill_vertex_face_shell(outer), refused);
        body.shells.get_mut(shell).unwrap().faces.pop();

        assert_eq!(counts(&body), [2, 0, 0, 2, 2, 2]);
        assert_eq!(body.kill_vertex_face_shell(outer), Ok(()));
    }

    /// A face with a free halfedge on its boundary, and a hole to join to.
    struct HalfFree {
        body: Body,
        free: Handle<HalfEdge>,
        /// The twin of `free`, on the face that has the hole.
        held: Handle<HalfEdge>,
        /// A lone vertex.
        hole: Handle<Loop>,
    }

    fn half_free() -> HalfFree {
        let mut body = Body::new(IdSource::new());
        let outer = body.make_vertex_face_shell(START, plane()).unwrap();
        let ab = body
            .make_edge_vertex(Corner::LoneVertex(outer), END, segment())
            .unwrap();
        let ba = body.halfedges.get(ab).unwrap().twin;
        let free = body
            .make_edge_face(Corner::Before(ab), Corner::Before(ba), segment(), None)
            .unwrap();
        let spur = body
            .make_edge_vertex(Corner::Before(ab), END, segment())
            .unwrap();
        let hole = body.kill_edge_make_hole(spur).unwrap();
        let halfedge = body.halfedges.get_mut(free).unwrap();
        halfedge.side = HalfEdgeSide::Free;
        let held = halfedge.twin;
        HalfFree {
            body,
            free,
            held,
            hole,
        }
    }

    #[test]
    fn operators_refuse_a_free_halfedge_and_change_nothing() {
        type Call = fn(&mut HalfFree) -> Result<(), TopologyError>;
        fn mev(f: &mut HalfFree, position: Point3) -> Result<(), TopologyError> {
            let made = f
                .body
                .make_edge_vertex(Corner::Before(f.free), position, segment());
            made.map(|_| ())
        }
        fn mef(body: &mut Body, from: Corner, to: Corner) -> Result<(), TopologyError> {
            body.make_edge_face(from, to, segment(), None).map(|_| ())
        }
        fn mekh(body: &mut Body, from: Corner, hole: Corner) -> Result<(), TopologyError> {
            body.make_edge_kill_hole(from, hole, segment()).map(|_| ())
        }
        use Corner::{Before, LoneVertex};
        use TopologyError::{FreeHalfEdge, NonFinitePosition, VertexHasOtherEdges};
        let calls: [(&str, TopologyError, Call); 14] = [
            ("MEV", FreeHalfEdge, |f| mev(f, END)),
            ("MEV at NaN", NonFinitePosition, |f| {
                mev(f, Point3::new(0.0, f64::NAN, 0.0))
            }),
            ("MEF free, free", FreeHalfEdge, |f| {
                mef(&mut f.body, Before(f.free), Before(f.free))
            }),
            ("MEF free, held", FreeHalfEdge, |f| {
                mef(&mut f.body, Before(f.free), Before(f.held))
            }),
            ("MEF held, free", FreeHalfEdge, |f| {
                mef(&mut f.body, Before(f.held), Before(f.free))
            }),
            ("MEKH free, hole", FreeHalfEdge, |f| {
                mekh(&mut f.body, Before(f.free), LoneVertex(f.hole))
            }),
            ("MEKH held, free", FreeHalfEdge, |f| {
                mekh(&mut f.body, Before(f.held), Before(f.free))
            }),
            ("MEKH free, free", FreeHalfEdge, |f| {
                mekh(&mut f.body, Before(f.free), Before(f.free))
            }),
            ("KEV free", FreeHalfEdge, |f| {
                f.body.kill_edge_vertex(f.free)
            }),
            ("KEF free", FreeHalfEdge, |f| {
                f.body.kill_edge_face(f.free, None)
            }),
            ("KEMH free", FreeHalfEdge, |f| {
                f.body.kill_edge_make_hole(f.free).map(|_| ())
            }),
            // The other side of the edge has to be on a face too.
            ("KEF held", FreeHalfEdge, |f| {
                f.body.kill_edge_face(f.held, None)
            }),
            ("KEMH held", FreeHalfEdge, |f| {
                f.body.kill_edge_make_hole(f.held).map(|_| ())
            }),
            ("KEV held", VertexHasOtherEdges, |f| {
                f.body.kill_edge_vertex(f.held)
            }),
        ];
        for (name, expected, call) in calls {
            let mut fixture = half_free();
            let before = state(&fixture.body);
            assert_eq!(call(&mut fixture), Err(expected), "{name}");
            assert_eq!(state(&fixture.body), before, "{name}");
        }
    }

    // The free halfedge is none of those the call names, only one that would
    // move to another loop.
    #[test]
    fn operators_refuse_to_move_a_free_halfedge_and_change_nothing() {
        /// Three edges in a row. Their loop is `ab bc cd dc cb ba`.
        struct Chain {
            body: Body,
            outer: Handle<Loop>,
            ab: Handle<HalfEdge>,
            ba: Handle<HalfEdge>,
            bc: Handle<HalfEdge>,
            cb: Handle<HalfEdge>,
            cd: Handle<HalfEdge>,
            dc: Handle<HalfEdge>,
        }
        fn chain() -> Chain {
            let mut body = Body::new(IdSource::new());
            let outer = body.make_vertex_face_shell(START, plane()).unwrap();
            let mut add = |corner| {
                let out = body.make_edge_vertex(corner, END, segment()).unwrap();
                (out, body.halfedges.get(out).unwrap().twin)
            };
            let (ab, ba) = add(Corner::LoneVertex(outer));
            let (bc, cb) = add(Corner::Before(ba));
            let (cd, dc) = add(Corner::Before(cb));
            Chain {
                body,
                outer,
                ab,
                ba,
                bc,
                cb,
                cd,
                dc,
            }
        }
        fn check(
            name: &str,
            mut body: Body,
            free: Handle<HalfEdge>,
            call: impl Fn(&mut Body) -> Result<(), TopologyError>,
        ) {
            body.halfedges.get_mut(free).unwrap().side = HalfEdgeSide::Free;
            let before = state(&body);
            assert_eq!(call(&mut body), Err(TopologyError::FreeHalfEdge), "{name}");
            assert_eq!(state(&body), before, "{name}");
        }
        use Corner::{Before, LoneVertex};
        // Which of the moved halfedges is free: the first, two inside, the last.
        type Pick = fn(&Chain) -> Handle<HalfEdge>;
        let picks: [(&str, Pick); 4] = [
            ("bc", |c| c.bc),
            ("cd", |c| c.cd),
            ("dc", |c| c.dc),
            ("cb", |c| c.cb),
        ];
        for (name, pick) in picks {
            let c = chain();
            let (free, ab) = (pick(&c), c.ab);
            check(&format!("KEMH {name}"), c.body, free, |body| {
                body.kill_edge_make_hole(ab).map(|_| ())
            });

            let c = chain();
            let (free, ab, ba) = (pick(&c), c.ab, c.ba);
            check(&format!("MEF {name}"), c.body, free, |body| {
                let made = body.make_edge_face(Before(ba), Before(ab), segment(), None);
                made.map(|_| ())
            });

            let mut c = chain();
            let made = c
                .body
                .make_edge_face(Before(c.ba), Before(c.ab), segment(), None);
            let (free, out) = (pick(&c), made.unwrap());
            check(&format!("KEF {name}"), c.body, free, |body| {
                body.kill_edge_face(out, None)
            });

            // The hole's loop is `bc cd dc cb`, so `cb` is before the corner.
            let mut c = chain();
            c.body.kill_edge_make_hole(c.ab).unwrap();
            let (free, outer, bc) = (pick(&c), c.outer, c.bc);
            check(&format!("MEKH {name}"), c.body, free, |body| {
                let made = body.make_edge_kill_hole(LoneVertex(outer), Before(bc), segment());
                made.map(|_| ())
            });
        }
    }

    #[test]
    fn kill_edge_vertex_checks_for_a_free_halfedge_before_a_closed_edge() {
        let mut body = Body::new(IdSource::new());
        let outer = body.make_vertex_face_shell(START, plane()).unwrap();
        let ab = body
            .make_edge_vertex(Corner::LoneVertex(outer), END, segment())
            .unwrap();
        let closed = body
            .make_edge_face(Corner::Before(ab), Corner::Before(ab), segment(), None)
            .unwrap();
        assert_eq!(
            body.kill_edge_vertex(closed),
            Err(TopologyError::ClosedEdge)
        );
        body.halfedges.get_mut(closed).unwrap().side = HalfEdgeSide::Free;
        let before = state(&body);
        assert_eq!(
            body.kill_edge_vertex(closed),
            Err(TopologyError::FreeHalfEdge)
        );
        assert_eq!(state(&body), before);
    }
}
