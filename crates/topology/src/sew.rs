//! Sewing two free halfedges into one edge (P5-7).
//!
//! Not one of design.md's classic operators: it is the "sewing" design.md
//! lists among the changes beyond them, and it keeps the Euler-Poincaré
//! formula with the boundary count `B`. The caller says which halfedges pair
//! up and which vertices survive; nothing is compared by position. Like the
//! other operators it checks structure only, and either succeeds or leaves the
//! body as it was.

use crate::entities::HalfEdgeSide;
use crate::{Body, HalfEdge, Handle, Shell, TopologyError, Vertex};
use geometry::Curve2;
use std::sync::Arc;

impl Body {
    /// Sews the free halfedge `gone` to the free halfedge `keep`: the two
    /// halfedges on faces beside them become twins of one edge, `keep`'s, and
    /// `keep`, `gone` and `gone`'s edge are removed. Returns the twin of
    /// `keep`, the halfedge on a face on `keep`'s side of the sewn edge.
    ///
    /// `keep` runs from P to Q, and `gone` from Q' to P'. Since twins run
    /// opposite ways, P and P' become one vertex, `survivors[0]`, and Q and
    /// Q' another, `survivors[1]`. Each survivor must be one of the two
    /// vertices at its end, and keeps its handle, ID and position; the other
    /// is removed, unless it is the same vertex. Where `keep` or `gone` is
    /// closed, all four ends become one vertex, so both survivors must name
    /// the same one of them. A merged vertex keeps the larger of the stored
    /// tolerances, a stored one being larger than none, and so does the edge.
    ///
    /// Nothing is compared by position, so the body cannot tell whether the
    /// halfedges really run opposite ways. It refuses a pairing only when a
    /// survivor names `gone`'s vertex at the wrong end of `keep`; a caller
    /// who names `keep`'s own two vertices always gets P and P' merged.
    ///
    /// `keep`'s edge keeps its curve, and its own halfedge still runs the way
    /// the curve does: if that was `keep`, it is now the halfedge on `gone`'s
    /// side, which runs the way `keep` did. That halfedge gets `pcurve`, or
    /// with `None` keeps its own, which is right only if it already shares
    /// the parameter of `keep`'s curve and runs its way, as for
    /// [`kill_face_make_handle`](Self::kill_face_make_handle). No geometry is
    /// checked. Collapsed-side markers stay on their halfedges: the loops do not
    /// change, and `pcurve` is on the surface the halfedge was on.
    ///
    /// If the two sides are in different shells, the shell on `keep`'s side
    /// takes the other's faces, after its own, and the other shell is
    /// removed: S-1. If they are in one shell and in two boundary cycles, the
    /// genus goes up by one; within one cycle, that cycle splits in two
    /// unless the halfedges are next to each other. Two halfedges next to
    /// each other close the fan of the vertex between them. Nothing is made,
    /// so no ID is needed; removed IDs are not given back.
    ///
    /// The checks run in this order, and each runs before any change:
    ///
    /// 1. [`TopologyError::StaleHandle`] if `keep`, `gone` or a survivor is
    ///    not in this body;
    /// 2. [`TopologyError::NotFreeHalfEdge`] if `keep` or `gone` is on a
    ///    face;
    /// 3. [`TopologyError::SameHalfEdge`] if they are the same halfedge;
    /// 4. [`TopologyError::HalfEdgesRunSameWay`] if `survivors[0]` is Q' or
    ///    `survivors[1]` is P', and that vertex is not also at the survivor's
    ///    own end;
    /// 5. [`TopologyError::VertexNotAtEnd`] if a survivor is not one of the
    ///    vertices at its end, or the ends are one vertex and the survivors
    ///    differ.
    pub fn sew_edges(
        &mut self,
        keep: Handle<HalfEdge>,
        gone: Handle<HalfEdge>,
        survivors: [Handle<Vertex>; 2],
        pcurve: Option<Arc<dyn Curve2 + Send + Sync>>,
    ) -> Result<Handle<HalfEdge>, TopologyError> {
        let a = self.halfedges.get(keep)?;
        let b = self.halfedges.get(gone)?;
        for survivor in survivors {
            self.vertices.get(survivor)?;
        }
        if a.parent_loop().is_some() || b.parent_loop().is_some() {
            return Err(TopologyError::NotFreeHalfEdge);
        }
        if keep == gone {
            return Err(TopologyError::SameHalfEdge);
        }
        let (fa, p, ap, an, kept_edge) = (a.twin, a.origin, a.prev, a.next, a.edge);
        let (fb, q2, bp, bn, gone_edge) = (b.twin, b.origin, b.prev, b.next, b.edge);
        let q = self.halfedges.get(fa)?.origin;
        let p2 = self.halfedges.get(fb)?.origin;

        // Which ends become one vertex: P with P' and Q with Q', or all four
        // if either halfedge is closed.
        let one = p == q || p2 == q2;
        let at = |v, end: usize| match (one, end) {
            (true, _) => [p, q, p2, q2].contains(&v),
            (false, 0) => v == p || v == p2,
            (false, _) => v == q || v == q2,
        };
        let [s0, s1] = survivors;
        if (s0 == q2 && !at(q2, 0)) || (s1 == p2 && !at(p2, 1)) {
            return Err(TopologyError::HalfEdgesRunSameWay);
        }
        if !at(s0, 0) || !at(s1, 1) || (one && s0 != s1) {
            return Err(TopologyError::VertexNotAtEnd);
        }

        // Each vertex that goes, with the survivor it becomes.
        let mut merged: Vec<(Handle<Vertex>, Handle<Vertex>)> = Vec::new();
        for (vertex, survivor) in [(p, s0), (p2, s0), (q, s1), (q2, s1)] {
            if vertex != survivor && merged.iter().all(|&(v, _)| v != vertex) {
                merged.push((vertex, survivor));
            }
        }
        let mut moved = Vec::new();
        for &(vertex, survivor) in &merged {
            for halfedge in self.fan(vertex)? {
                moved.push((halfedge, survivor));
            }
        }
        let mut tolerances = Vec::new();
        for survivor in [s0, s1] {
            let mut tolerance = self.vertices.get(survivor)?.tolerance;
            for &(vertex, into) in &merged {
                if into == survivor {
                    tolerance = larger(tolerance, self.vertices.get(vertex)?.tolerance);
                }
            }
            tolerances.push((survivor, tolerance));
        }
        let edge_tolerance = larger(
            self.edges.get(kept_edge)?.tolerance,
            self.edges.get(gone_edge)?.tolerance,
        );
        // The free halfedge that ends at each merged vertex is followed by
        // the one that starts there; at most one of each, by B2.
        let far = usize::from(!one);
        let ends = [(ap, 0), (bp, far)];
        let starts = [(bn, 0), (an, far)];
        let live = |&(h, _): &(Handle<HalfEdge>, usize)| h != keep && h != gone;
        let mut links = Vec::new();
        for (end, k) in ends.into_iter().filter(live) {
            if let Some((start, _)) = starts.into_iter().filter(live).find(|&(_, j)| j == k) {
                links.push((end, start));
            }
        }
        let (kept_shell, gone_shell) = (self.shell_of(fa)?, self.shell_of(fb)?);

        for (end, start) in links {
            self.link(end, start)?;
        }
        for (halfedge, survivor) in moved {
            self.halfedges.get_mut(halfedge)?.origin = survivor;
        }
        self.halfedges.get_mut(fa)?.twin = fb;
        let sewn = self.halfedges.get_mut(fb)?;
        sewn.twin = fa;
        sewn.edge = kept_edge;
        if let (Some(given), HalfEdgeSide::OnFace { pcurve, .. }) = (pcurve, &mut sewn.side) {
            *pcurve = given;
        }
        let edge = self.edges.get_mut(kept_edge)?;
        if edge.halfedge == keep {
            edge.halfedge = fb;
        }
        edge.tolerance = edge_tolerance;
        for ((survivor, tolerance), start) in tolerances.into_iter().zip([fb, fa]) {
            let vertex = self.vertices.get_mut(survivor)?;
            vertex.tolerance = tolerance;
            if vertex.outgoing.is_none_or(|h| h == keep || h == gone) {
                vertex.outgoing = Some(start);
            }
        }
        if kept_shell != gone_shell {
            let faces = self.shells.remove(gone_shell)?.faces;
            for &face in &faces {
                self.faces.get_mut(face)?.shell = kept_shell;
            }
            self.shells.get_mut(kept_shell)?.faces.extend(faces);
        }

        self.halfedges.remove(keep)?;
        self.halfedges.remove(gone)?;
        self.edges.remove(gone_edge)?;
        for (vertex, _) in merged {
            self.vertices.remove(vertex)?;
        }
        Ok(fa)
    }

    /// The halfedges that start at `vertex`, walking `twin` then `next`.
    /// A walk that does not close within the number of halfedges in the body
    /// means the body breaks B2's fan invariant; it is reported as
    /// `StaleHandle`, before anything is changed.
    pub(crate) fn fan(
        &self,
        vertex: Handle<Vertex>,
    ) -> Result<Vec<Handle<HalfEdge>>, TopologyError> {
        let Some(first) = self.vertices.get(vertex)?.outgoing else {
            return Ok(Vec::new());
        };
        let mut fan = vec![first];
        let mut at = self.halfedges.get(self.halfedges.get(first)?.twin)?.next;
        while at != first {
            if fan.len() > self.halfedges.len() {
                return Err(TopologyError::StaleHandle);
            }
            fan.push(at);
            at = self.halfedges.get(self.halfedges.get(at)?.twin)?.next;
        }
        Ok(fan)
    }

    /// The shell of the face that `halfedge` is on.
    fn shell_of(&self, halfedge: Handle<HalfEdge>) -> Result<Handle<Shell>, TopologyError> {
        let parent_loop = self.halfedges.get(halfedge)?.require_loop()?;
        Ok(self.faces.get(self.loops.get(parent_loop)?.face)?.shell)
    }
}

/// The larger of two stored tolerances, a stored one being larger than none.
fn larger(a: Option<f64>, b: Option<f64>) -> Option<f64> {
    match (a, b) {
        (Some(a), Some(b)) => Some(a.max(b)),
        (a, b) => a.or(b),
    }
}
