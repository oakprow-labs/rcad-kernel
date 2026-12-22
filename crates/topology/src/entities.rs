//! The entity types. Their fields are visible only inside this crate, so that
//! Euler operators are the only code that can link them together.

use crate::{Handle, TopologyError};
use geometry::{Curve, Curve2, Point3, Surface};
use std::sync::Arc;

/// A corner of the boundary.
#[derive(Clone)]
pub struct Vertex {
    pub(crate) position: Point3,
    pub(crate) outgoing: Option<Handle<HalfEdge>>,
    pub(crate) tolerance: Option<f64>,
}

impl Vertex {
    pub fn position(&self) -> Point3 {
        self.position
    }

    /// One of the halfedges starting here. `None` only for a vertex with no
    /// edges yet, as in a body's first face.
    pub fn outgoing(&self) -> Option<Handle<HalfEdge>> {
        self.outgoing
    }

    /// The linear tolerance stored for this vertex, in millimetres, or `None`
    /// if it has none and the session's tolerance applies. Set with
    /// [`Body::set_vertex_tolerance`](crate::Body::set_vertex_tolerance).
    pub fn tolerance(&self) -> Option<f64> {
        self.tolerance
    }
}

/// What is on a halfedge's side of its edge.
#[derive(Clone)]
pub(crate) enum HalfEdgeSide {
    /// A face: the loop the halfedge is in, and its p-curve on that face.
    OnFace {
        parent_loop: Handle<Loop>,
        pcurve: Arc<dyn Curve2 + Send + Sync>,
        collapsed: Option<CollapsedSideMarker>,
    },
    /// Nothing: the halfedge is on an open boundary.
    Free,
}

/// The loop's path in (u, v) along a side of its face that has collapsed to a
/// point, such as a cone's apex or a sphere's pole.
///
/// It sits on the halfedge that starts at that point, and covers the corner
/// just before it, the one [`Corner::Before`](crate::Corner::Before) names. It
/// is not an edge: it has no twin and no 3D curve, and no count includes it.
///
/// The path goes from where the previous halfedge ends in (u, v) to where this
/// halfedge starts. If [`is_reversed`](Self::is_reversed) is `false`, the
/// first of those is the start of the p-curve's domain and the second its end;
/// if `true`, the other way round.
#[derive(Clone)]
#[non_exhaustive]
pub struct CollapsedSideMarker {
    pcurve: Arc<dyn Curve2 + Send + Sync>,
    reversed: bool,
}

impl CollapsedSideMarker {
    /// The path along `pcurve`, run from the end of its domain to the start if
    /// `reversed`. Nothing is checked.
    pub fn new(pcurve: Arc<dyn Curve2 + Send + Sync>, reversed: bool) -> Self {
        Self { pcurve, reversed }
    }

    pub fn pcurve(&self) -> &(dyn Curve2 + Send + Sync) {
        &*self.pcurve
    }

    /// Whether the loop runs from the end of the p-curve's domain to its
    /// start.
    pub fn is_reversed(&self) -> bool {
        self.reversed
    }

    /// The p-curve's parameters where the loop enters the path and where it
    /// leaves it.
    pub(crate) fn entry_and_exit(&self) -> (f64, f64) {
        let domain = self.pcurve.domain();
        if self.reversed {
            (domain.end(), domain.start())
        } else {
            (domain.start(), domain.end())
        }
    }

    /// The same path, run the other way.
    pub(crate) fn flipped(&self) -> Self {
        Self::new(self.pcurve.clone(), !self.reversed)
    }
}

impl std::fmt::Debug for CollapsedSideMarker {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("CollapsedSideMarker")
            .field("reversed", &self.reversed)
            .finish_non_exhaustive()
    }
}

/// One side of an edge. It runs along the boundary of one loop, or, if it is
/// free, along an open boundary: it has no loop and no p-curve, and its twin
/// is on a face.
#[derive(Clone)]
pub struct HalfEdge {
    pub(crate) origin: Handle<Vertex>,
    pub(crate) twin: Handle<HalfEdge>,
    pub(crate) next: Handle<HalfEdge>,
    pub(crate) prev: Handle<HalfEdge>,
    pub(crate) edge: Handle<Edge>,
    pub(crate) side: HalfEdgeSide,
}

impl HalfEdge {
    /// The vertex this halfedge starts at. It ends at its twin's origin.
    pub fn origin(&self) -> Handle<Vertex> {
        self.origin
    }

    /// The other side of the same edge, running the opposite way. On a seam
    /// it lies on the same face.
    pub fn twin(&self) -> Handle<HalfEdge> {
        self.twin
    }

    /// The halfedge after this one in its loop, or round the opening if it is
    /// free.
    pub fn next(&self) -> Handle<HalfEdge> {
        self.next
    }

    /// The halfedge before this one in its loop, or round the opening if it is
    /// free.
    pub fn prev(&self) -> Handle<HalfEdge> {
        self.prev
    }

    pub fn edge(&self) -> Handle<Edge> {
        self.edge
    }

    /// The loop this halfedge is in, or `None` for a free halfedge: one with
    /// no face on its side of the edge, on an open boundary.
    pub fn parent_loop(&self) -> Option<Handle<Loop>> {
        match self.side {
            HalfEdgeSide::OnFace { parent_loop, .. } => Some(parent_loop),
            HalfEdgeSide::Free => None,
        }
    }

    /// The edge's path in the (u, v) space of this halfedge's face, or `None`
    /// for a free halfedge. There is one exactly when there is a
    /// [`parent_loop`](Self::parent_loop).
    ///
    /// Shares the parameter of the edge's curve, so it runs the way that
    /// curve does and not necessarily the way this halfedge does. See
    /// [`Curve2`].
    pub fn pcurve(&self) -> Option<&(dyn Curve2 + Send + Sync)> {
        match &self.side {
            HalfEdgeSide::OnFace { pcurve, .. } => Some(&**pcurve),
            HalfEdgeSide::Free => None,
        }
    }

    /// The path along the collapsed side just before this halfedge starts, if
    /// one was set with
    /// [`Body::set_collapsed_side`](crate::Body::set_collapsed_side). A free
    /// halfedge has none.
    pub fn collapsed_side(&self) -> Option<&CollapsedSideMarker> {
        match &self.side {
            HalfEdgeSide::OnFace { collapsed, .. } => collapsed.as_ref(),
            HalfEdgeSide::Free => None,
        }
    }

    /// The loop, or [`TopologyError::FreeHalfEdge`] for a free halfedge.
    pub(crate) fn require_loop(&self) -> Result<Handle<Loop>, TopologyError> {
        self.parent_loop().ok_or(TopologyError::FreeHalfEdge)
    }

    /// Moves to another loop, keeping the p-curve. Fails with
    /// [`TopologyError::FreeHalfEdge`], changing nothing, if it is free.
    pub(crate) fn set_loop(&mut self, to: Handle<Loop>) -> Result<(), TopologyError> {
        match &mut self.side {
            HalfEdgeSide::OnFace { parent_loop, .. } => {
                *parent_loop = to;
                Ok(())
            }
            HalfEdgeSide::Free => Err(TopologyError::FreeHalfEdge),
        }
    }
}

/// A pair of twin halfedges and the 3D curve they share.
#[derive(Clone)]
pub struct Edge {
    pub(crate) halfedge: Handle<HalfEdge>,
    pub(crate) curve: Arc<dyn Curve + Send + Sync>,
    pub(crate) tolerance: Option<f64>,
}

impl Edge {
    /// The halfedge running the way the curve's parameter increases. Its twin
    /// runs against it.
    pub fn halfedge(&self) -> Handle<HalfEdge> {
        self.halfedge
    }

    pub fn curve(&self) -> &(dyn Curve + Send + Sync) {
        &*self.curve
    }

    /// The linear tolerance stored for this edge, in millimetres, or `None`
    /// if it has none and the session's tolerance applies. Set with
    /// [`Body::set_edge_tolerance`](crate::Body::set_edge_tolerance).
    pub fn tolerance(&self) -> Option<f64> {
        self.tolerance
    }
}

/// One closed boundary of a face.
#[derive(Clone)]
pub struct Loop {
    pub(crate) face: Handle<Face>,
    pub(crate) boundary: LoopBoundary,
}

impl Loop {
    pub fn face(&self) -> Handle<Face> {
        self.face
    }

    pub fn boundary(&self) -> LoopBoundary {
        self.boundary
    }
}

/// What a [`Loop`] consists of.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LoopBoundary {
    /// A single vertex with no edges, as in a body's first face. Nothing else
    /// links such a vertex to its face.
    Vertex(Handle<Vertex>),
    /// The cycle of halfedges containing this one.
    HalfEdges(Handle<HalfEdge>),
}

/// A region of a surface, bounded by loops.
#[derive(Clone)]
pub struct Face {
    pub(crate) shell: Handle<Shell>,
    pub(crate) outer: Handle<Loop>,
    pub(crate) inner: Vec<Handle<Loop>>,
    /// Shared, because splitting a face leaves two on the same surface.
    pub(crate) surface: Arc<dyn Surface + Send + Sync>,
    /// Whether the surface's normal, `S_u × S_v`, points out of the solid, or
    /// for a sheet toward its front.
    pub(crate) same_sense: bool,
}

impl Face {
    pub fn shell(&self) -> Handle<Shell> {
        self.shell
    }

    pub fn outer_loop(&self) -> Handle<Loop> {
        self.outer
    }

    /// The boundaries of the face's holes, in no meaningful order.
    pub fn inner_loops(&self) -> &[Handle<Loop>] {
        &self.inner
    }

    pub fn surface(&self) -> &(dyn Surface + Send + Sync) {
        &*self.surface
    }

    /// Whether the surface's normal, `S_u × S_v`, points out of the solid
    /// (`true`) or into it (`false`); for a sheet, toward its front (`true`)
    /// or away from it. It decides which way the face's loops must wind in
    /// (u, v): see [`Body::validate`](crate::Body::validate).
    pub fn same_sense(&self) -> bool {
        self.same_sense
    }
}

/// A connected set of faces; open if it has a free halfedge.
#[derive(Clone)]
pub struct Shell {
    pub(crate) faces: Vec<Handle<Face>>,
}

impl Shell {
    /// The shell's faces, in no meaningful order.
    pub fn faces(&self) -> &[Handle<Face>] {
        &self.faces
    }
}

// Inline because the tests free a halfedge by hand.
#[cfg(test)]
mod tests {
    use super::*;
    use crate::euler::tests::{plane, segment};
    use crate::{Body, Corner, IdSource};

    #[test]
    fn a_halfedge_has_a_loop_and_a_pcurve_or_neither() {
        let mut body = Body::new(IdSource::new());
        let start = Point3::new(0.0, 0.0, 0.0);
        let end = Point3::new(1.0, 0.0, 0.0);
        let outer = body.make_vertex_face_shell(start, plane()).unwrap();
        let other = body.make_vertex_face_shell(start, plane()).unwrap();
        let geometry = segment();
        let along = geometry.along.clone();
        let made = body
            .make_edge_vertex(Corner::LoneVertex(outer), end, geometry)
            .unwrap();
        let halfedge = body.halfedges.get_mut(made).unwrap();
        let is_along = |h: &HalfEdge| std::ptr::addr_eq(h.pcurve().unwrap(), &*along);
        assert_eq!(halfedge.parent_loop(), Some(outer));
        assert_eq!(halfedge.require_loop(), Ok(outer));
        assert!(is_along(halfedge));

        assert_eq!(halfedge.set_loop(other), Ok(()));
        assert_eq!(halfedge.parent_loop(), Some(other));
        assert!(is_along(halfedge));

        halfedge.side = HalfEdgeSide::Free;
        assert_eq!(halfedge.parent_loop(), None);
        assert!(halfedge.pcurve().is_none());
        assert_eq!(halfedge.require_loop(), Err(TopologyError::FreeHalfEdge));
        assert_eq!(halfedge.set_loop(outer), Err(TopologyError::FreeHalfEdge));
        assert_eq!(halfedge.parent_loop(), None);
        assert!(halfedge.pcurve().is_none());
    }
}
