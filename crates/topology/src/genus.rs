//! The operators that add a handle to a shell, a hole right through a solid,
//! and take it away: Mäntylä's KFMRH and MFKRH (Mäntylä 1988, "An
//! Introduction to Solid Modeling"), restricted to faces of one shell.
//!
//! "Handle" here means genus + 1, as in the book. It has nothing to do with
//! [`Handle<T>`](crate::Handle), the arena reference.
//!
//! Neither operator relinks anything. `next`, `prev`, `twin`, `origin` and
//! every vertex's `outgoing` stay as they are, so the rotation round each
//! vertex does not change. Only which face a loop belongs to does. Like the
//! other operators they either succeed or leave the body as it was.
//!
//! Joining two shells through a face, which KFMRH does in the book when the
//! faces are in different shells, and splitting one in the inverse, are not
//! done here. Both are refused with a typed error.

use crate::entities::HalfEdgeSide;
use crate::{Body, Face, FaceGeometry, HalfEdge, Handle, Loop, LoopBoundary, TopologyError};
use geometry::Curve2;
use std::collections::HashSet;
use std::sync::Arc;

impl Body {
    /// KFMRH ("kill face, make ring and hole", Mäntylä), for a hole through a
    /// solid. Removes the face of `halfedge`, and its one loop becomes a hole
    /// (an inner loop, the book's "ring") of `into`, a face of the same
    /// shell. F-1, G+1. "Handle" means genus + 1 and is unrelated to the
    /// arena [`Handle`].
    ///
    /// The loop keeps its handle, ID and the halfedge it names, and becomes
    /// the last hole of `into`. Nothing is relinked and no ID is used, so it
    /// cannot run out of room. The removed face's ID is not given back.
    /// `pcurves[k]` goes on the k-th halfedge from `halfedge` along `next`;
    /// with `None` they keep theirs, which is right only if the two faces are
    /// on one surface. `into` may lie beside the removed face and share edges
    /// with it, as on a torus; it may have holes already.
    ///
    /// The checks run in this order, and each runs before any change:
    ///
    /// 1. [`TopologyError::StaleHandle`] if `halfedge` is not in this body;
    /// 2. [`TopologyError::StaleHandle`] if `into` is not;
    /// 3. [`TopologyError::FreeHalfEdge`] if `halfedge` is free;
    /// 4. [`TopologyError::FaceHasOtherLoops`] if its face has any hole, a
    ///    lone vertex included (this also covers `halfedge` being in a hole);
    /// 5. [`TopologyError::SameFace`] if `into` is that face;
    /// 6. [`TopologyError::DifferentShells`] if `into` is in another shell;
    /// 7. [`TopologyError::WrongPcurveCount`] unless `pcurves` is `None` or
    ///    has one p-curve for each halfedge of the loop;
    /// 8. [`TopologyError::CornerHasMarker`] if `pcurves` is given and a
    ///    halfedge of the loop has a marker. With `None` the markers stay.
    ///
    /// Returns the loop.
    pub fn kill_face_make_handle(
        &mut self,
        halfedge: Handle<HalfEdge>,
        into: Handle<Face>,
        pcurves: Option<Vec<Arc<dyn Curve2 + Send + Sync>>>,
    ) -> Result<Handle<Loop>, TopologyError> {
        let first = self.halfedges.get(halfedge)?;
        self.faces.get(into)?;
        let hole = first.require_loop()?;
        let face = self.loops.get(hole)?.face;
        let face_data = self.faces.get(face)?;
        if !face_data.inner.is_empty() {
            return Err(TopologyError::FaceHasOtherLoops);
        }
        if into == face {
            return Err(TopologyError::SameFace);
        }
        let shell = face_data.shell;
        if self.faces.get(into)?.shell != shell {
            return Err(TopologyError::DifferentShells);
        }
        let cycle = self.next_cycle(halfedge)?;
        if pcurves.as_ref().is_some_and(|p| p.len() != cycle.len()) {
            return Err(TopologyError::WrongPcurveCount);
        }
        if pcurves.is_some() {
            self.refuse_markers(&cycle)?;
        }

        self.replace_pcurves(&cycle, hole, pcurves)?;
        self.loops.get_mut(hole)?.face = into;
        self.faces.get_mut(into)?.inner.push(hole);
        self.faces.remove(face)?;
        self.shells.get_mut(shell)?.faces.retain(|&f| f != face);
        Ok(hole)
    }

    /// MFKRH, the inverse of [`kill_face_make_handle`](Self::kill_face_make_handle):
    /// the hole that `halfedge` is in becomes the outer loop of a new face,
    /// in the same shell. F+1, G-1.
    ///
    /// The face is last in its shell's list and has no holes. Its surface is
    /// `face.surface`, or, with `None`, the surface of the face the hole was
    /// in; `face.pcurves[k]` goes on the k-th halfedge from `halfedge` along
    /// `next`, and with `None` they keep theirs. Its sense is copied from the
    /// face the hole was in, as [`make_edge_face`](Self::make_edge_face) does;
    /// change it with [`set_face_sense`](Self::set_face_sense). The loop keeps
    /// its handle, ID and the halfedge it names, and leaves the old face's
    /// holes, whose order is otherwise kept. Nothing is relinked.
    ///
    /// The checks run in this order, and each runs before any change:
    ///
    /// 1. [`TopologyError::StaleHandle`] if `halfedge` is not in this body;
    /// 2. [`TopologyError::FreeHalfEdge`] if it is free;
    /// 3. [`TopologyError::NotInnerLoop`] if its loop is the outer loop of its
    ///    face;
    /// 4. [`TopologyError::WrongPcurveCount`] unless `face` is `None` or has
    ///    one p-curve for each halfedge of the loop;
    /// 5. [`TopologyError::ShellWouldSplit`] if, once the loop was a face of
    ///    its own, the shell would not be one part: two faces are joined when
    ///    an edge has one on each side, and a free side joins nothing;
    /// 6. [`TopologyError::CornerHasMarker`] if `face` is given and a halfedge
    ///    of the loop has a marker. With `None` the markers stay;
    /// 7. [`TopologyError::ArenaFull`] or [`TopologyError::IdsExhausted`] if
    ///    the face cannot be made (one ID is needed).
    ///
    /// Returns the new face.
    pub fn make_face_kill_handle(
        &mut self,
        halfedge: Handle<HalfEdge>,
        face: Option<FaceGeometry>,
    ) -> Result<Handle<Face>, TopologyError> {
        let hole = self.halfedges.get(halfedge)?.require_loop()?;
        let old = self.loops.get(hole)?.face;
        let old_data = self.faces.get(old)?;
        if old_data.outer == hole {
            return Err(TopologyError::NotInnerLoop);
        }
        let (shell, same_sense) = (old_data.shell, old_data.same_sense);
        let cycle = self.next_cycle(halfedge)?;
        if face
            .as_ref()
            .is_some_and(|f| f.pcurves.len() != cycle.len())
        {
            return Err(TopologyError::WrongPcurveCount);
        }
        if !self.stays_connected(hole, old)? {
            return Err(TopologyError::ShellWouldSplit);
        }
        if face.is_some() {
            self.refuse_markers(&cycle)?;
        }

        let (surface, pcurves) = match face {
            Some(face) => (face.surface, Some(face.pcurves)),
            None => (old_data.surface.clone(), None),
        };
        let new = self.faces.insert(Face {
            shell,
            outer: hole,
            inner: Vec::new(),
            surface,
            same_sense,
        })?;
        self.replace_pcurves(&cycle, hole, pcurves)?;
        self.loops.get_mut(hole)?.face = new;
        self.faces.get_mut(old)?.inner.retain(|&l| l != hole);
        self.shells.get_mut(shell)?.faces.push(new);
        Ok(new)
    }

    /// Puts `pcurves[k]` on the k-th halfedge of `cycle`, all in `parent_loop`.
    /// With `None` nothing changes. Fails only on a stale handle, so callers
    /// run it after every other check.
    fn replace_pcurves(
        &mut self,
        cycle: &[Handle<HalfEdge>],
        parent_loop: Handle<Loop>,
        pcurves: Option<Vec<Arc<dyn Curve2 + Send + Sync>>>,
    ) -> Result<(), TopologyError> {
        for (&halfedge, pcurve) in cycle.iter().zip(pcurves.into_iter().flatten()) {
            self.halfedges.get_mut(halfedge)?.side = HalfEdgeSide::OnFace {
                parent_loop,
                pcurve,
                collapsed: None,
            };
        }
        Ok(())
    }

    /// Whether, with `hole` made a face of its own, that face and `old` are
    /// still in one part of the shell. Walks from the new face across the
    /// twins that are on faces, counting the halfedges of `hole` as on the new
    /// face and every other as on its own face.
    fn stays_connected(
        &self,
        hole: Handle<Loop>,
        old: Handle<Face>,
    ) -> Result<bool, TopologyError> {
        // `None` stands for the new face.
        let mut seen: HashSet<Option<Handle<Face>>> = HashSet::from([None]);
        let mut todo = vec![None];
        while let Some(at) = todo.pop() {
            let loops = match at {
                None => vec![hole],
                Some(face) => {
                    let data = self.faces.get(face)?;
                    std::iter::once(data.outer)
                        .chain(data.inner.iter().copied())
                        .filter(|&l| l != hole)
                        .collect()
                }
            };
            for l in loops {
                let LoopBoundary::HalfEdges(start) = self.loops.get(l)?.boundary else {
                    continue;
                };
                for h in self.next_cycle(start)? {
                    let twin = self.halfedges.get(self.halfedges.get(h)?.twin)?;
                    let Some(across) = twin.parent_loop() else {
                        continue;
                    };
                    let to = if across == hole {
                        None
                    } else {
                        Some(self.loops.get(across)?.face)
                    };
                    if to == Some(old) {
                        return Ok(true);
                    }
                    if seen.insert(to) {
                        todo.push(to);
                    }
                }
            }
        }
        Ok(false)
    }
}
