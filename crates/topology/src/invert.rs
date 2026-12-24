//! Turning a body inside out.

use crate::{Body, TopologyError};

#[cfg(test)]
mod tests;

impl Body {
    /// Turns the body inside out, in one step: every face's
    /// [sense](crate::Face::same_sense) is flipped and every loop is reversed,
    /// free cycles included. Each halfedge stays on its face with its
    /// p-curve, but now runs the other way: it starts where its twin started,
    /// and its `next` and `prev` are exchanged. Each edge's own halfedge
    /// becomes its twin, which is the one that still runs along the curve, and
    /// each vertex's outgoing halfedge becomes the twin of the one it had.
    ///
    /// A [collapsed-side marker](crate::CollapsedSideMarker) stays at its
    /// corner: it moves to the halfedge that now starts there, which is the one
    /// that was before it, and its direction is flipped.
    ///
    /// Curves, surfaces and p-curves are not touched, and every entity keeps
    /// its handle and ID. Inverting twice gives the body back, bit for bit in
    /// its [record](Self::record).
    ///
    /// Only the whole body can be inverted: one face alone would no longer
    /// pair with its neighbours. An inverted solid describes the space outside
    /// it, and is not a result a feature should return. It still passes
    /// [`validate`](Self::validate), which does not say which side is outside;
    /// [`validate_geometry`](Self::validate_geometry) refuses it with
    /// [`GeometricError::ShellInsideOut`](crate::GeometricError::ShellInsideOut).
    /// Flipping senses with [`set_face_sense`](Self::set_face_sense) alone
    /// does not do this: it leaves the loops as they were, and
    /// [`validate`](Self::validate) reports them as wound the wrong way.
    ///
    /// An empty body, a face bounded by a lone vertex (only its sense flips),
    /// and free halfedges are all handled. A body that fails
    /// [`validate_structure`](Self::validate_structure) in some other way is
    /// turned over by the same rule and is as broken as before.
    ///
    /// Fails with [`TopologyError::StaleHandle`], changing nothing, if a link
    /// it follows is not in the body. It reads every link before it writes
    /// any, in this order: each halfedge's twin, each vertex's outgoing
    /// halfedge, each edge's own halfedge, each marked halfedge's `prev`.
    /// Faces are taken from the body's own list, so no face link is followed
    /// and none can fail; a loop whose face is missing is one of the "broken
    /// in some other way" bodies above. Also fails, changing nothing, with
    /// [`TopologyError::FreeHalfEdge`] if the halfedge before a marked one is
    /// free, which no operator leaves behind.
    pub fn invert(&mut self) -> Result<(), TopologyError> {
        // Read phase: every link followed is read before anything is written,
        // so a stale handle leaves the body as it was.
        let mut origins = Vec::new();
        for (handle, halfedge) in self.halfedges.iter() {
            let twin = self.halfedges.get(halfedge.twin)?;
            origins.push((handle, twin.origin));
        }
        let mut outgoing = Vec::new();
        for (handle, vertex) in self.vertices.iter() {
            if let Some(halfedge) = vertex.outgoing {
                outgoing.push((handle, self.halfedges.get(halfedge)?.twin));
            }
        }
        let mut own = Vec::new();
        for (handle, edge) in self.edges.iter() {
            own.push((handle, self.halfedges.get(edge.halfedge)?.twin));
        }
        let mut markers = Vec::new();
        for (handle, halfedge) in self.halfedges.iter() {
            if let Some(marker) = halfedge.collapsed_side() {
                self.halfedges.get(halfedge.prev)?.require_loop()?;
                markers.push((handle, halfedge.prev, marker.flipped()));
            }
        }
        let faces: Vec<_> = self.faces.iter().map(|(handle, _)| handle).collect();

        // Write phase: the handles were just read from live stores.
        for (handle, origin) in origins {
            let halfedge = self.halfedges.get_mut(handle)?;
            halfedge.origin = origin;
            std::mem::swap(&mut halfedge.next, &mut halfedge.prev);
        }
        for (handle, halfedge) in outgoing {
            self.vertices.get_mut(handle)?.outgoing = Some(halfedge);
        }
        for (handle, halfedge) in own {
            self.edges.get_mut(handle)?.halfedge = halfedge;
        }
        for &(handle, ..) in &markers {
            self.remove_collapsed_side(handle)?;
        }
        for (_, prev, marker) in markers {
            self.set_collapsed_side(prev, marker)?;
        }
        for handle in faces {
            let face = self.faces.get_mut(handle)?;
            face.same_sense = !face.same_sense;
        }
        Ok(())
    }
}
