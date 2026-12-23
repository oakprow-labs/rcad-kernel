//! Operators that remove a face and leave an open boundary, and put one back.
//!
//! The removed face's halfedges are kept and become free, in the same cycle,
//! so nothing is renumbered and the inverse is exact. They keep the
//! Euler-Poincaré formula true with the boundary count `B`, and, like the
//! classic operators, either succeed or leave the body as it was.

use crate::entities::HalfEdgeSide;
use crate::{
    Body, Face, FaceGeometry, HalfEdge, Handle, Loop, LoopBoundary, Shell, TopologyError, Vertex,
};
use std::collections::{HashMap, HashSet};

impl Body {
    /// Removes `face`, and turns its outer loop into a cycle of free
    /// halfedges, in the same order. F-1, L-1, B+1. Nothing is made, moved or
    /// renumbered, so it needs no IDs. Returns the halfedge the loop named.
    ///
    /// The checks run in this order, and each runs before any change:
    ///
    /// 1. [`TopologyError::StaleHandle`] if `face` is not in this body;
    /// 2. [`TopologyError::FaceHasOtherLoops`] if it has any hole, a lone
    ///    vertex included;
    /// 3. [`TopologyError::LoopHasNoEdges`] if its outer loop is a lone
    ///    vertex;
    /// 4. [`TopologyError::OnlyFaceOfShell`] if it is its shell's only face;
    /// 5. [`TopologyError::EdgeWouldBeWire`] if the other side of an edge of
    ///    the loop is free or on this face (a seam or a spur);
    /// 6. [`TopologyError::PinchedBoundary`] if a vertex of the loop already
    ///    starts a free halfedge, or the loop starts at it twice;
    /// 7. [`TopologyError::CornerHasMarker`] if a halfedge of the loop has a
    ///    marker.
    pub fn remove_face(&mut self, face: Handle<Face>) -> Result<Handle<HalfEdge>, TopologyError> {
        let face_data = self.faces.get(face)?;
        let (outer, shell) = (face_data.outer, face_data.shell);
        if !face_data.inner.is_empty() {
            return Err(TopologyError::FaceHasOtherLoops);
        }
        let LoopBoundary::HalfEdges(named) = self.loops.get(outer)?.boundary else {
            return Err(TopologyError::LoopHasNoEdges);
        };
        if self.shells.get(shell)?.faces.len() <= 1 {
            return Err(TopologyError::OnlyFaceOfShell);
        }

        let cycle = self.next_cycle(named)?;
        for &handle in &cycle {
            let twin = self.halfedges.get(self.halfedges.get(handle)?.twin)?;
            match twin.parent_loop() {
                None => return Err(TopologyError::EdgeWouldBeWire),
                Some(other) if other == outer => return Err(TopologyError::EdgeWouldBeWire),
                Some(_) => {}
            }
        }
        let mut origins = HashSet::new();
        for &handle in &cycle {
            let origin = self.halfedges.get(handle)?.origin;
            if !origins.insert(origin) || self.starts_free_halfedge(handle)? {
                return Err(TopologyError::PinchedBoundary);
            }
        }
        self.refuse_markers(&cycle)?;

        for &handle in &cycle {
            self.halfedges.get_mut(handle)?.side = HalfEdgeSide::Free;
        }
        self.loops.remove(outer)?;
        self.faces.remove(face)?;
        self.shells.get_mut(shell)?.faces.retain(|&f| f != face);
        Ok(named)
    }

    /// The inverse of [`remove_face`](Self::remove_face): puts a new face on
    /// the cycle of free halfedges that `boundary` is in. F+1, L+1, B-1.
    /// `geometry.pcurves[k]` goes on the k-th halfedge from `boundary` along
    /// `next`, and the new loop names `boundary`. The face is in the shell of
    /// the face beside `boundary`, last in its list, has no holes, and has
    /// its sense set to `true`: set it with
    /// [`set_face_sense`](Self::set_face_sense). No geometry is checked.
    ///
    /// Fails, with the body as it was, with [`TopologyError::StaleHandle`],
    /// [`TopologyError::NotFreeHalfEdge`] if `boundary` is on a face,
    /// [`TopologyError::WrongPcurveCount`] unless `geometry.pcurves` has one
    /// p-curve for each halfedge of the cycle, or
    /// [`TopologyError::ArenaFull`] or [`TopologyError::IdsExhausted`] if the
    /// loop and the face cannot both be made (two IDs are needed; one that
    /// was used is not given back).
    pub fn cap_boundary(
        &mut self,
        boundary: Handle<HalfEdge>,
        geometry: FaceGeometry,
    ) -> Result<Handle<Face>, TopologyError> {
        if self.halfedges.get(boundary)?.parent_loop().is_some() {
            return Err(TopologyError::NotFreeHalfEdge);
        }
        let cycle = self.next_cycle(boundary)?;
        for &handle in &cycle {
            if self.halfedges.get(handle)?.parent_loop().is_some() {
                return Err(TopologyError::NotFreeHalfEdge);
            }
        }
        if geometry.pcurves.len() != cycle.len() {
            return Err(TopologyError::WrongPcurveCount);
        }
        // The face on the other side of the first edge, which is where the
        // cap belongs.
        let beside = self.halfedges.get(self.halfedges.get(boundary)?.twin)?;
        let shell = self
            .faces
            .get(self.loops.get(beside.require_loop()?)?.face)?
            .shell;

        let face = self.faces.next_handle()?;
        let outer = self.loops.insert(Loop {
            face,
            boundary: LoopBoundary::HalfEdges(boundary),
        })?;
        let inserted = self.faces.insert(Face {
            shell,
            outer,
            inner: Vec::new(),
            surface: geometry.surface,
            same_sense: true,
        });
        if let Err(error) = inserted {
            self.loops.remove(outer)?;
            return Err(error);
        }
        for (handle, pcurve) in cycle.into_iter().zip(geometry.pcurves) {
            self.halfedges.get_mut(handle)?.side = HalfEdgeSide::OnFace {
                parent_loop: outer,
                pcurve,
                collapsed: None,
            };
        }
        self.shells.get_mut(shell)?.faces.push(face);
        Ok(face)
    }

    /// Removes a set of faces, with those of their edges and vertices that
    /// nothing left uses, and frees the halfedges that now have a face on one
    /// side only.
    /// Repeats and order do not matter, and an empty slice does nothing. A
    /// shell that falls apart becomes one shell for each part: the part with
    /// the shell's first remaining face keeps its handle and ID, the others
    /// are new, in the order of their first faces, each needing one ID. A
    /// shell with no faces left goes.
    ///
    /// Fails, with the body as it was, with [`TopologyError::StaleHandle`]
    /// for the first stale handle in `faces`,
    /// [`TopologyError::PinchedBoundary`] if two free halfedges would start
    /// at one vertex, [`TopologyError::CornerHasMarker`] if a halfedge on one of
    /// the faces has a marker, or [`TopologyError::ArenaFull`] or
    /// [`TopologyError::IdsExhausted`] if there is no room for the new shells.
    pub fn remove_faces(&mut self, faces: &[Handle<Face>]) -> Result<(), TopologyError> {
        for &face in faces {
            self.faces.get(face)?;
        }
        let gone: HashSet<_> = faces.iter().copied().collect();
        if gone.is_empty() {
            return Ok(());
        }
        let plan = self.plan_removal(&gone)?;

        // The only step that can fail once the plan is made.
        let mut made: Vec<(Handle<Shell>, Vec<Handle<Face>>)> = Vec::new();
        for share in &plan.shells {
            for part in share.parts.iter().skip(1) {
                match self.shells.insert(Shell {
                    faces: part.clone(),
                }) {
                    Ok(shell) => made.push((shell, part.clone())),
                    Err(error) => {
                        for (shell, _) in made {
                            self.shells.remove(shell)?;
                        }
                        return Err(error);
                    }
                }
            }
        }
        self.apply_removal(&gone, plan, made)
    }

    /// Works out what [`remove_faces`](Self::remove_faces) will do, changing
    /// nothing. See there for the rules.
    fn plan_removal(&self, gone: &HashSet<Handle<Face>>) -> Result<Removal, TopologyError> {
        let face_of = |halfedge: &HalfEdge| -> Result<Option<Handle<Face>>, TopologyError> {
            match halfedge.parent_loop() {
                Some(parent_loop) => Ok(Some(self.loops.get(parent_loop)?.face)),
                None => Ok(None),
            }
        };
        let is_gone = |face: Option<Handle<Face>>| face.is_some_and(|f| gone.contains(&f));

        let mut dying = HashSet::new();
        let mut freed = Vec::new();
        let mut free = Vec::new();
        let mut first_at: HashMap<Handle<Vertex>, Handle<HalfEdge>> = HashMap::new();
        let mut free_at: HashMap<Handle<Vertex>, Handle<HalfEdge>> = HashMap::new();
        let mut pinched = false;
        let mut marked = false;
        let mut joins = Vec::new();
        for (handle, halfedge) in self.halfedges.iter() {
            let own = face_of(halfedge)?;
            let twin = face_of(self.halfedges.get(halfedge.twin)?)?;
            marked |= is_gone(own) && halfedge.collapsed_side().is_some();
            let survives = match own {
                Some(_) if is_gone(own) => twin.is_some() && !is_gone(twin),
                Some(_) => true,
                None => !is_gone(twin),
            };
            if !survives {
                dying.insert(handle);
                continue;
            }
            first_at.entry(halfedge.origin).or_insert(handle);
            if own.is_none() || is_gone(own) {
                free.push(handle);
                pinched |= free_at.insert(halfedge.origin, handle).is_some();
                if own.is_some() {
                    freed.push(handle);
                }
            } else if let (Some(own), Some(twin)) = (own, twin)
                && !gone.contains(&twin)
            {
                joins.push((own, twin));
            }
        }
        if pinched {
            return Err(TopologyError::PinchedBoundary);
        }
        if marked {
            return Err(TopologyError::CornerHasMarker);
        }
        let mut relinks = Vec::with_capacity(free.len());
        for &handle in &free {
            let end = self.halfedges.get(self.halfedges.get(handle)?.twin)?.origin;
            // A valid body always has the next one; this guards the others.
            let next = free_at.get(&end).ok_or(TopologyError::StaleHandle)?;
            relinks.push((handle, *next));
        }

        // A vertex goes if what is removed used it and nothing left starts
        // there: the origin of a halfedge that goes, or the lone vertex of a
        // loop that goes.
        let mut touched = HashSet::new();
        for &handle in &dying {
            touched.insert(self.halfedges.get(handle)?.origin);
        }
        for (_, bound) in self.loops.iter() {
            if let LoopBoundary::Vertex(vertex) = bound.boundary
                && gone.contains(&bound.face)
            {
                touched.insert(vertex);
            }
        }
        let dead_vertices = (self.vertices.iter())
            .map(|(handle, _)| handle)
            .filter(|v| touched.contains(v) && !first_at.contains_key(v))
            .collect();

        // Faces that share a surviving edge are in one part.
        let mut parent: HashMap<Handle<Face>, Handle<Face>> = HashMap::new();
        fn root(
            parent: &mut HashMap<Handle<Face>, Handle<Face>>,
            face: Handle<Face>,
        ) -> Handle<Face> {
            let mut at = face;
            while let Some(&up) = parent.get(&at) {
                if up == at {
                    break;
                }
                let grand = parent.get(&up).copied().unwrap_or(up);
                parent.insert(at, grand);
                at = grand;
            }
            at
        }
        for (a, b) in joins {
            let (ra, rb) = (root(&mut parent, a), root(&mut parent, b));
            if ra != rb {
                parent.insert(ra, rb);
            }
        }
        let mut shells = Vec::new();
        for (handle, shell) in self.shells.iter() {
            if !shell.faces.iter().any(|f| gone.contains(f)) {
                continue;
            }
            let mut roots: Vec<Handle<Face>> = Vec::new();
            let mut parts: Vec<Vec<Handle<Face>>> = Vec::new();
            for &face in shell.faces.iter().filter(|f| !gone.contains(f)) {
                let at = root(&mut parent, face);
                match roots.iter().position(|&r| r == at) {
                    Some(i) => parts[i].push(face),
                    None => {
                        roots.push(at);
                        parts.push(vec![face]);
                    }
                }
            }
            shells.push(Share {
                shell: handle,
                parts,
            });
        }
        Ok(Removal {
            dying,
            freed,
            relinks,
            first_at,
            dead_vertices,
            shells,
        })
    }

    /// Makes the changes of a [`Removal`], once its new shells are made.
    fn apply_removal(
        &mut self,
        gone: &HashSet<Handle<Face>>,
        plan: Removal,
        made: Vec<(Handle<Shell>, Vec<Handle<Face>>)>,
    ) -> Result<(), TopologyError> {
        for (shell, faces) in made {
            for face in faces {
                self.faces.get_mut(face)?.shell = shell;
            }
        }
        let mut emptied = Vec::new();
        for share in plan.shells {
            match share.parts.into_iter().next() {
                Some(faces) => self.shells.get_mut(share.shell)?.faces = faces,
                None => emptied.push(share.shell),
            }
        }
        for handle in plan.freed {
            self.halfedges.get_mut(handle)?.side = HalfEdgeSide::Free;
        }
        for (handle, next) in plan.relinks {
            self.halfedges.get_mut(handle)?.next = next;
            self.halfedges.get_mut(next)?.prev = handle;
        }
        let moved: Vec<_> = (self.vertices.iter())
            .filter(|(handle, _)| !plan.dead_vertices.contains(handle))
            .filter_map(|(handle, vertex)| Some((handle, vertex.outgoing?)))
            .filter(|(_, outgoing)| plan.dying.contains(outgoing))
            .map(|(handle, _)| handle)
            .collect();
        for handle in moved {
            self.vertices.get_mut(handle)?.outgoing = plan.first_at.get(&handle).copied();
        }

        // In storage order, so that a slot is reused the way it would be had
        // the faces been removed one at a time.
        let dead_halfedges: Vec<_> = (self.halfedges.iter())
            .map(|(handle, _)| handle)
            .filter(|handle| plan.dying.contains(handle))
            .collect();
        let dead_edges: Vec<_> = (self.edges.iter())
            .filter(|(_, edge)| plan.dying.contains(&edge.halfedge))
            .map(|(handle, _)| handle)
            .collect();
        let dead_loops: Vec<_> = (self.loops.iter())
            .filter(|(_, bound)| gone.contains(&bound.face))
            .map(|(handle, _)| handle)
            .collect();
        let dead_faces: Vec<_> = (self.faces.iter())
            .map(|(handle, _)| handle)
            .filter(|handle| gone.contains(handle))
            .collect();
        for handle in dead_halfedges {
            self.halfedges.remove(handle)?;
        }
        for handle in dead_edges {
            self.edges.remove(handle)?;
        }
        for handle in plan.dead_vertices {
            self.vertices.remove(handle)?;
        }
        for handle in dead_loops {
            self.loops.remove(handle)?;
        }
        for handle in dead_faces {
            self.faces.remove(handle)?;
        }
        for handle in emptied {
            self.shells.remove(handle)?;
        }
        Ok(())
    }

    /// The halfedges of the cycle containing `start`, in order along `next`,
    /// beginning with `start`. Stops, with an error, if the cycle does not
    /// close within the number of halfedges in the body.
    pub(crate) fn next_cycle(
        &self,
        start: Handle<HalfEdge>,
    ) -> Result<Vec<Handle<HalfEdge>>, TopologyError> {
        let mut cycle = vec![start];
        let mut at = self.halfedges.get(start)?.next;
        while at != start {
            if cycle.len() > self.halfedges.len() {
                return Err(TopologyError::StaleHandle);
            }
            cycle.push(at);
            at = self.halfedges.get(at)?.next;
        }
        Ok(cycle)
    }

    /// Whether a free halfedge starts at the origin of `start`, found by
    /// walking the fan of halfedges round that vertex.
    fn starts_free_halfedge(&self, start: Handle<HalfEdge>) -> Result<bool, TopologyError> {
        let mut at = start;
        for _ in 0..=self.halfedges.len() {
            let halfedge = self.halfedges.get(at)?;
            if halfedge.parent_loop().is_none() {
                return Ok(true);
            }
            at = self.halfedges.get(halfedge.prev)?.twin;
            if at == start {
                return Ok(false);
            }
        }
        Err(TopologyError::StaleHandle)
    }
}

/// What [`Body::remove_faces`] will change, worked out before it changes
/// anything.
struct Removal {
    /// Halfedges that go, with their edges.
    dying: HashSet<Handle<HalfEdge>>,
    /// Surviving halfedges of removed faces, which become free.
    freed: Vec<Handle<HalfEdge>>,
    /// Each surviving free halfedge and the one that follows it.
    relinks: Vec<(Handle<HalfEdge>, Handle<HalfEdge>)>,
    /// The first surviving halfedge starting at each vertex.
    first_at: HashMap<Handle<Vertex>, Handle<HalfEdge>>,
    dead_vertices: Vec<Handle<Vertex>>,
    shells: Vec<Share>,
}

/// How a shell that loses faces is shared out.
struct Share {
    shell: Handle<Shell>,
    /// The connected parts of its remaining faces, in order of their first
    /// face. The first keeps the shell. None: the shell goes.
    parts: Vec<Vec<Handle<Face>>>,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::IdSource;
    use crate::euler::tests::plane;
    use geometry::Point3;

    // Inline because the public API cannot make a vertex that nothing uses:
    // the test inserts one by hand. remove_faces removes only what the faces
    // it is given leave unused, so a vertex they never touched stays.
    #[test]
    fn a_vertex_the_removed_faces_never_used_stays() {
        let mut body = Body::new(IdSource::new());
        let gone = body
            .make_vertex_face_shell(Point3::new(0.0, 0.0, 0.0), plane())
            .unwrap();
        let kept = body
            .make_vertex_face_shell(Point3::new(1.0, 0.0, 0.0), plane())
            .unwrap();
        let alone = body
            .vertices
            .insert(Vertex {
                position: Point3::new(2.0, 0.0, 0.0),
                outgoing: None,
                tolerance: None,
            })
            .unwrap();
        let LoopBoundary::Vertex(gone_vertex) = body.loops.get(gone).unwrap().boundary else {
            panic!("a new shell's loop is a lone vertex");
        };
        let face = body.loops.get(gone).unwrap().face;

        body.remove_faces(&[face]).unwrap();
        assert!(body.vertices.get(gone_vertex).is_err());
        assert!(body.vertices.get(alone).is_ok());
        assert!(body.loops.get(kept).is_ok());
        assert_eq!(body.vertices.len(), 2);
    }
}
