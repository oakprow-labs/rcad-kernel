//! Splitting an edge at a new vertex, and joining two edges back into one.
//!
//! Neither is in design.md's classic set (MVFS, MEV, MEF, KEMH); SEMV and JEKV
//! are only their usual letters. MEV only grows an edge from a corner, so a
//! vertex inside an edge needs an operator of its own. Both keep
//! the Euler-Poincaré formula true (V and E change together), check structure
//! only, and either succeed or leave the body as it was.

use crate::entities::HalfEdgeSide;
use crate::{
    Body, Edge, EdgeGeometry, HalfEdge, Handle, Loop, LoopBoundary, Shell, TopologyError, Vertex,
};
use geometry::{Curve2, Point3};
use std::sync::Arc;

/// What an operator has made so far, to be removed again if a later step
/// cannot be made.
#[derive(Default)]
pub(crate) struct Made {
    pub(crate) vertices: Vec<Handle<Vertex>>,
    pub(crate) halfedges: Vec<Handle<HalfEdge>>,
    pub(crate) edges: Vec<Handle<Edge>>,
    pub(crate) shells: Vec<Handle<Shell>>,
}

/// One side of a new edge: where its halfedge starts, and its loop, or `None`
/// for a free side.
type Side = (Handle<Vertex>, Option<Handle<Loop>>);

impl Body {
    /// SEMV: splits `edge` in two at a new vertex at `position`. V+1, E+1,
    /// and nothing else changes. Returns the halfedge that starts at the new
    /// vertex and runs the way the old curve did (the direction of
    /// `edge`'s own halfedge); the first half is that halfedge's `prev`. Unlike
    /// [`make_edge_vertex`](Self::make_edge_vertex), which returns the
    /// halfedge running to its new vertex, this returns the one running from
    /// it, so it can be passed straight to
    /// [`join_edges_kill_vertex`](Self::join_edges_kill_vertex).
    ///
    /// Both halves are new edges, with new halfedges and new IDs; the old edge
    /// and its halfedges are removed. The halves run the way the old curve
    /// did: `first` from its start to the new vertex, `second` from the new
    /// vertex to its end. Each half's own halfedge is on the side of the old
    /// one, and, as for any new edge, gets `along`, while the other side gets
    /// `against`. A free side stays free, and the p-curve given for it is not
    /// used. Both halves keep the old edge's stored tolerance; the new vertex
    /// has none. Loops and vertices that named an old halfedge name the half
    /// on the same side that starts where it did.
    ///
    /// No geometry is checked: `position` and the curves are the caller's.
    ///
    /// Fails, with the body as it was, with
    /// [`TopologyError::NonFinitePosition`] if `position` is not finite,
    /// [`TopologyError::StaleHandle`] if `edge` is not in this body,
    /// [`TopologyError::CornerHasMarker`] if a corner at either end of the edge
    /// has a marker, or
    /// [`TopologyError::ArenaFull`] or [`TopologyError::IdsExhausted`] if the
    /// vertex, the two edges and their four halfedges cannot all be made
    /// (seven IDs; those used before the failure are not given back).
    pub fn split_edge_make_vertex(
        &mut self,
        edge: Handle<Edge>,
        position: Point3,
        first: EdgeGeometry,
        second: EdgeGeometry,
    ) -> Result<Handle<HalfEdge>, TopologyError> {
        if !position.is_finite() {
            return Err(TopologyError::NonFinitePosition);
        }
        let old = self.edges.get(edge)?;
        let (h, tolerance) = (old.halfedge, old.tolerance);
        let along = self.halfedges.get(h)?;
        let (t, start, h_next, h_prev) = (along.twin, along.origin, along.next, along.prev);
        let h_loop = along.parent_loop();
        let back = self.halfedges.get(t)?;
        let (end, t_next, t_prev) = (back.origin, back.next, back.prev);
        let t_loop = back.parent_loop();
        self.refuse_markers_at_ends(h)?;

        let mut made = Made::default();
        let halves = (|| {
            let middle = self.vertices.insert(Vertex {
                position,
                outgoing: None,
                tolerance: None,
            })?;
            made.vertices.push(middle);
            let (h1, t1) = self.make_edge(
                &mut made,
                (start, h_loop),
                (middle, t_loop),
                first,
                tolerance,
                (h, edge),
            )?;
            let (h2, t2) = self.make_edge(
                &mut made,
                (middle, h_loop),
                (end, t_loop),
                second,
                tolerance,
                (h, edge),
            )?;
            Ok((middle, h1, t1, h2, t2))
        })();
        let (middle, h1, t1, h2, t2) = match halves {
            Ok(halves) => halves,
            Err(error) => {
                self.unmake(made)?;
                return Err(error);
            }
        };

        // Where an old halfedge was, the new chain starts with `first_of` and
        // ends with `last_of`.
        let first_of = |x| match x {
            x if x == h => h1,
            x if x == t => t2,
            x => x,
        };
        let last_of = |x| match x {
            x if x == h => h2,
            x if x == t => t1,
            x => x,
        };
        self.link(last_of(h_prev), h1)?;
        self.link(h1, h2)?;
        self.link(h2, first_of(h_next))?;
        self.link(last_of(t_prev), t2)?;
        self.link(t2, t1)?;
        self.link(t1, first_of(t_next))?;
        self.vertices.get_mut(middle)?.outgoing = Some(h2);
        self.rename(&[start, end], &[h_loop, t_loop], first_of)?;

        self.halfedges.remove(h)?;
        self.halfedges.remove(t)?;
        self.edges.remove(edge)?;
        Ok(h2)
    }

    /// JEKV, the inverse of
    /// [`split_edge_make_vertex`](Self::split_edge_make_vertex): removes the
    /// vertex `halfedge` starts at, and joins the two edges that meet there
    /// into one new edge, with new halfedges and a new ID. V-1, E-1. Returns
    /// the new halfedge on the side of `halfedge`. Unlike
    /// [`kill_edge_vertex`](Self::kill_edge_vertex), which removes the vertex
    /// its halfedge runs to, this removes the vertex `halfedge` starts at, so
    /// that `join(split(e))` needs no lookup.
    ///
    /// `geometry.curve` runs the way `halfedge` does: from the start of the
    /// halfedge before it to the end of `halfedge`. The new edge's own
    /// halfedge is on that side and gets `along`; the other side gets
    /// `against`. A free side stays free, and the p-curve given for it is not
    /// used. The new edge keeps the larger of the two edges' stored
    /// tolerances, a stored one being larger than none. Loops and vertices
    /// that named a removed halfedge name the new one on its side.
    ///
    /// The checks run in this order, and each runs before any change:
    ///
    /// 1. [`TopologyError::StaleHandle`] if `halfedge` is not in this body;
    /// 2. [`TopologyError::ClosedEdge`] if the vertex is the only one of a
    ///    closed edge, so that both of its ends there are one edge;
    /// 3. [`TopologyError::VertexHasOneEdge`] if only one edge ends there;
    /// 4. [`TopologyError::VertexHasOtherEdges`] if more than two edge ends
    ///    are there;
    /// 5. [`TopologyError::CornerHasMarker`] if a corner at either end of
    ///    either edge has a marker;
    /// 6. [`TopologyError::ArenaFull`] or [`TopologyError::IdsExhausted`] if
    ///    the edge and its two halfedges cannot all be made (three IDs; those
    ///    used before the failure are not given back).
    pub fn join_edges_kill_vertex(
        &mut self,
        halfedge: Handle<HalfEdge>,
        geometry: EdgeGeometry,
    ) -> Result<Handle<HalfEdge>, TopologyError> {
        let h2 = halfedge;
        let second = self.halfedges.get(h2)?;
        let (t2, h1, middle, e2) = (second.twin, second.prev, second.origin, second.edge);
        let (h_loop, h_next) = (second.parent_loop(), second.next);
        let first = self.halfedges.get(h1)?;
        let (t1, start, h_prev, e1) = (first.twin, first.origin, first.prev, first.edge);
        let back = self.halfedges.get(t2)?;
        let (end, t_prev, t_loop) = (back.origin, back.prev, back.parent_loop());
        if e1 == e2 {
            return Err(if end == middle {
                TopologyError::ClosedEdge
            } else {
                TopologyError::VertexHasOneEdge
            });
        }
        let t_next = self.halfedges.get(t1)?.next;
        if self.halfedges.get(t1)?.prev != t2 {
            return Err(TopologyError::VertexHasOtherEdges);
        }
        self.refuse_markers_at_ends(h1)?;
        self.refuse_markers_at_ends(h2)?;
        let tolerance = match (self.edges.get(e1)?.tolerance, self.edges.get(e2)?.tolerance) {
            (Some(a), Some(b)) => Some(a.max(b)),
            (a, b) => a.or(b),
        };

        let mut made = Made::default();
        let joined = self.make_edge(
            &mut made,
            (start, h_loop),
            (end, t_loop),
            geometry,
            tolerance,
            (h2, e2),
        );
        let (j, jt) = match joined {
            Ok(joined) => joined,
            Err(error) => {
                self.unmake(made)?;
                return Err(error);
            }
        };

        let first_of = |x| match x {
            x if x == h1 => j,
            x if x == t2 => jt,
            x => x,
        };
        let last_of = |x| match x {
            x if x == h2 => j,
            x if x == t1 => jt,
            x => x,
        };
        self.link(last_of(h_prev), j)?;
        self.link(j, first_of(h_next))?;
        self.link(last_of(t_prev), jt)?;
        self.link(jt, first_of(t_next))?;
        let named = |x| match x {
            x if x == h1 || x == h2 => j,
            x if x == t1 || x == t2 => jt,
            x => x,
        };
        self.rename(&[start, end], &[h_loop, t_loop], named)?;

        for gone in [h1, h2, t1, t2] {
            self.halfedges.remove(gone)?;
        }
        self.edges.remove(e1)?;
        self.edges.remove(e2)?;
        self.vertices.remove(middle)?;
        Ok(j)
    }

    /// Adds an edge and its two halfedges, `along` from `own` and `against`
    /// from `other`, linked only to each other. `stand_in` is a live halfedge
    /// and edge, named until the real links are made.
    fn make_edge(
        &mut self,
        made: &mut Made,
        own: Side,
        other: Side,
        geometry: EdgeGeometry,
        tolerance: Option<f64>,
        stand_in: (Handle<HalfEdge>, Handle<Edge>),
    ) -> Result<(Handle<HalfEdge>, Handle<HalfEdge>), TopologyError> {
        let (h, e) = stand_in;
        let halfedge = |(origin, parent_loop): Side, pcurve| HalfEdge {
            origin,
            twin: h,
            next: h,
            prev: h,
            edge: e,
            side: side(parent_loop, pcurve),
        };
        let out = self.halfedges.insert(halfedge(own, geometry.along))?;
        made.halfedges.push(out);
        let back = self.halfedges.insert(halfedge(other, geometry.against))?;
        made.halfedges.push(back);
        let edge = self.edges.insert(Edge {
            halfedge: out,
            curve: geometry.curve,
            tolerance,
        })?;
        made.edges.push(edge);
        for (one, twin) in [(out, back), (back, out)] {
            let halfedge = self.halfedges.get_mut(one)?;
            halfedge.twin = twin;
            halfedge.edge = edge;
        }
        self.link(out, back)?;
        self.link(back, out)?;
        Ok((out, back))
    }

    /// Removes what an operator made before it failed.
    pub(crate) fn unmake(&mut self, made: Made) -> Result<(), TopologyError> {
        for shell in made.shells {
            self.shells.remove(shell)?;
        }
        for edge in made.edges {
            self.edges.remove(edge)?;
        }
        for halfedge in made.halfedges {
            self.halfedges.remove(halfedge)?;
        }
        for vertex in made.vertices {
            self.vertices.remove(vertex)?;
        }
        Ok(())
    }

    /// Points the outgoing halfedges of `vertices`, and the halfedges `loops`
    /// name, at `to(old)`.
    fn rename(
        &mut self,
        vertices: &[Handle<Vertex>],
        loops: &[Option<Handle<Loop>>],
        to: impl Fn(Handle<HalfEdge>) -> Handle<HalfEdge>,
    ) -> Result<(), TopologyError> {
        for &vertex in vertices {
            let vertex = self.vertices.get_mut(vertex)?;
            vertex.outgoing = vertex.outgoing.map(&to);
        }
        for &parent_loop in loops.iter().flatten() {
            let bound = self.loops.get_mut(parent_loop)?;
            if let LoopBoundary::HalfEdges(named) = bound.boundary {
                bound.boundary = LoopBoundary::HalfEdges(to(named));
            }
        }
        Ok(())
    }
}

fn side(parent_loop: Option<Handle<Loop>>, pcurve: Arc<dyn Curve2 + Send + Sync>) -> HalfEdgeSide {
    match parent_loop {
        Some(parent_loop) => HalfEdgeSide::OnFace {
            parent_loop,
            pcurve,
            collapsed: None,
        },
        None => HalfEdgeSide::Free,
    }
}
