use crate::entities::HalfEdgeSide;
use crate::{
    CollapsedSideMarker, Edge, Entities, Entity, Face, HalfEdge, Handle, IdSource, Loop, Shell,
    StableId, TopologyError, Vertex,
};

/// Whether a body is meant to enclose a volume. It is stated when the body is
/// built, and the body's free halfedges are the fact it is checked against: see
/// [`Body::validate`]. Neither is worked out from the other.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum BodyKind {
    /// Encloses a volume, so has no free halfedge. Each face's sense says which
    /// way is out.
    #[default]
    Solid,
    /// A surface with no inside. It may have free halfedges or none. Each
    /// face's sense says which side is the front.
    Sheet,
}

/// The topology of one model: a store for each entity type.
///
/// Other crates can only read it. Changes go through Euler operators, which
/// keep the links between entities consistent:
///
/// ```compile_fail,E0596
/// use rcad_topology::{Body, Handle, Vertex};
/// fn remove(body: &mut Body, handle: Handle<Vertex>) {
///     let _ = body.vertices().remove(handle);
/// }
/// ```
pub struct Body {
    pub(crate) vertices: Entities<Vertex>,
    pub(crate) halfedges: Entities<HalfEdge>,
    pub(crate) edges: Entities<Edge>,
    pub(crate) loops: Entities<Loop>,
    pub(crate) faces: Entities<Face>,
    pub(crate) shells: Entities<Shell>,
    pub(crate) kind: BodyKind,
}

/// Whether a stored tolerance, if there is one, is positive and finite.
pub(crate) fn check_tolerance(tolerance: Option<f64>) -> Result<(), TopologyError> {
    match tolerance {
        Some(value) if !(value > 0.0 && value.is_finite()) => Err(TopologyError::InvalidTolerance),
        _ => Ok(()),
    }
}

impl Body {
    /// A solid with no entities, which takes their IDs from `ids`.
    ///
    /// Pass a clone of the same [`IdSource`] to every body of a model.
    pub fn new(ids: IdSource) -> Self {
        Self {
            vertices: Entities::new(ids.clone()),
            halfedges: Entities::new(ids.clone()),
            edges: Entities::new(ids.clone()),
            loops: Entities::new(ids.clone()),
            faces: Entities::new(ids.clone()),
            shells: Entities::new(ids),
            kind: BodyKind::Solid,
        }
    }

    /// Whether the body is a solid or a sheet. [`Body::new`] makes a solid.
    pub fn kind(&self) -> BodyKind {
        self.kind
    }

    /// Sets the kind, which only [`validate`](Self::validate) reads. It checks
    /// nothing and cannot fail, so a solid can be built face by face with its
    /// kind set first. No operator changes the kind.
    pub fn set_kind(&mut self, kind: BodyKind) {
        self.kind = kind;
    }

    /// Stores a linear tolerance, in millimetres, on a vertex, or clears it
    /// with `None`. A vertex with none uses the session's tolerance. A stored
    /// value acts as the session's, or as a larger value, once combined with
    /// it by [`Tolerance::with_linear_at_least`](numeric::Tolerance::with_linear_at_least):
    /// one below the session's is stored as given and has no effect.
    ///
    /// Only the vertex changes: not its edges, and not its ID. An operator
    /// that splits an entity copies the value to both pieces, and one that
    /// merges two keeps the larger value, as
    /// [`split_edge_make_vertex`](Self::split_edge_make_vertex) and
    /// [`join_edges_kill_vertex`](Self::join_edges_kill_vertex) do for edges.
    ///
    /// Fails, leaving the body as it was, with
    /// [`TopologyError::StaleHandle`] if the vertex is not in this body, or,
    /// checked second, [`TopologyError::InvalidTolerance`] if the value is
    /// zero, negative, NaN or infinite. There is no upper limit here, because
    /// the body does not know the session's tolerance:
    /// [`validate`](Self::validate) and
    /// [`validate_structure`](Self::validate_structure) refuse a value above
    /// [`Tolerance::max_entity_linear`](numeric::Tolerance::max_entity_linear)
    /// with [`Fault::ToleranceTooLoose`](crate::Fault::ToleranceTooLoose). So
    /// loosening a vertex can make a valid body invalid; validate again.
    pub fn set_vertex_tolerance(
        &mut self,
        vertex: Handle<Vertex>,
        tolerance: Option<f64>,
    ) -> Result<(), TopologyError> {
        let vertex = self.vertices.get_mut(vertex)?;
        check_tolerance(tolerance)?;
        vertex.tolerance = tolerance;
        Ok(())
    }

    /// Stores a linear tolerance on an edge, or clears it with `None`. It is
    /// kept apart from the tolerances of the edge's vertices, and follows the
    /// same rules as [`set_vertex_tolerance`](Self::set_vertex_tolerance),
    /// including its errors and what a split or a merge must do with it.
    pub fn set_edge_tolerance(
        &mut self,
        edge: Handle<Edge>,
        tolerance: Option<f64>,
    ) -> Result<(), TopologyError> {
        let edge = self.edges.get_mut(edge)?;
        check_tolerance(tolerance)?;
        edge.tolerance = tolerance;
        Ok(())
    }

    /// The IDs `entity` came from, in the order they were set; empty if none
    /// were. They may name entities that no longer exist, and nothing follows
    /// them: [`validate`](Self::validate) reads them only to refuse an entity
    /// that names itself, with [`Fault::SelfParent`](crate::Fault::SelfParent).
    /// They are saved with the body by [`record`](Self::record).
    ///
    /// Fails with [`TopologyError::StaleHandle`] if the entity is not in this
    /// body.
    pub fn parents(&self, entity: Entity) -> Result<&[StableId], TopologyError> {
        match entity {
            Entity::Vertex(h) => self.vertices.parents(h),
            Entity::HalfEdge(h) => self.halfedges.parents(h),
            Entity::Edge(h) => self.edges.parents(h),
            Entity::Loop(h) => self.loops.parents(h),
            Entity::Face(h) => self.faces.parents(h),
            Entity::Shell(h) => self.shells.parents(h),
        }
    }

    /// Replaces the IDs `entity` came from; an empty list clears them. The
    /// list is kept as given, in order, with repeats and of any length, and
    /// nothing is checked, so it may name the entity itself, which
    /// [`validate`](Self::validate) then refuses. No operator of `Body`
    /// sets parents: the caller that knows where an entity came from does. The
    /// list goes when the entity is removed, stays with it through
    /// [`renew_id`](Self::renew_id), and is copied with it by
    /// [`copy_from`](Self::copy_from) and
    /// [`copy_from_with_new_ids`](Self::copy_from_with_new_ids), which renames
    /// the parents that were in the copied body and drops the others, whose IDs the new IDs could now equal.
    ///
    /// Fails, changing nothing, with [`TopologyError::StaleHandle`] if the
    /// entity is not in this body.
    pub fn set_parents(
        &mut self,
        entity: Entity,
        parents: &[StableId],
    ) -> Result<(), TopologyError> {
        match entity {
            Entity::Vertex(h) => self.vertices.set_parents(h, parents),
            Entity::HalfEdge(h) => self.halfedges.set_parents(h, parents),
            Entity::Edge(h) => self.edges.set_parents(h, parents),
            Entity::Loop(h) => self.loops.set_parents(h, parents),
            Entity::Face(h) => self.faces.set_parents(h, parents),
            Entity::Shell(h) => self.shells.set_parents(h, parents),
        }
    }

    pub fn vertices(&self) -> &Entities<Vertex> {
        &self.vertices
    }

    pub fn halfedges(&self) -> &Entities<HalfEdge> {
        &self.halfedges
    }

    pub fn edges(&self) -> &Entities<Edge> {
        &self.edges
    }

    pub fn loops(&self) -> &Entities<Loop> {
        &self.loops
    }

    pub fn faces(&self) -> &Entities<Face> {
        &self.faces
    }

    pub fn shells(&self) -> &Entities<Shell> {
        &self.shells
    }

    /// Sets whether the surface's normal points out of the solid, which is
    /// what [`Face::same_sense`] reports. Faces start with `true`, and a face
    /// made by splitting another starts with the sense of the one it split.
    ///
    /// This does not rewind the face's loops. Reversing a face means setting
    /// its sense to match the way its loops already wind, or the other way
    /// round; [`validate`](Self::validate) reports a body where they
    /// disagree.
    ///
    /// Fails with [`TopologyError::StaleHandle`] if `face` is not in this body.
    pub fn set_face_sense(
        &mut self,
        face: Handle<Face>,
        same_sense: bool,
    ) -> Result<(), TopologyError> {
        self.faces.get_mut(face)?.same_sense = same_sense;
        Ok(())
    }

    /// Marks the corner just before `halfedge` starts as a collapsed side of
    /// its face, replacing any marker there. No geometry is checked.
    ///
    /// An Euler operator that would attach at, remove or move to another
    /// surface a marked corner fails with [`TopologyError::CornerHasMarker`]:
    /// take the marker off first with
    /// [`remove_collapsed_side`](Self::remove_collapsed_side).
    /// [`invert`](Self::invert) keeps it at its corner.
    /// [`validate`](Self::validate) follows its path when it judges which way
    /// the loop winds, and [`validate_geometry`](Self::validate_geometry)
    /// checks that the path meets the p-curves on either side of it and that the
    /// surface stays at the vertex along it.
    /// [`record`](Self::record) saves the marker with the body.
    ///
    /// Fails, changing nothing, with [`TopologyError::StaleHandle`] if
    /// `halfedge` is not in this body, or with
    /// [`TopologyError::FreeHalfEdge`] if it is on no face.
    pub fn set_collapsed_side(
        &mut self,
        halfedge: Handle<HalfEdge>,
        marker: CollapsedSideMarker,
    ) -> Result<(), TopologyError> {
        match &mut self.halfedges.get_mut(halfedge)?.side {
            HalfEdgeSide::OnFace { collapsed, .. } => {
                *collapsed = Some(marker);
                Ok(())
            }
            HalfEdgeSide::Free => Err(TopologyError::FreeHalfEdge),
        }
    }

    /// Takes the marker off the corner just before `halfedge` starts, and
    /// returns it, or `None` if there was none.
    ///
    /// Fails with [`TopologyError::StaleHandle`] if `halfedge` is not in this
    /// body.
    pub fn remove_collapsed_side(
        &mut self,
        halfedge: Handle<HalfEdge>,
    ) -> Result<Option<CollapsedSideMarker>, TopologyError> {
        Ok(match &mut self.halfedges.get_mut(halfedge)?.side {
            HalfEdgeSide::OnFace { collapsed, .. } => collapsed.take(),
            HalfEdgeSide::Free => None,
        })
    }
}

// Inline because only this crate can link entities. Shows that the types can
// express what the first Euler operators produce.
#[cfg(test)]
mod tests {
    use super::*;
    use crate::entities::HalfEdgeSide;
    use crate::{Handle, LoopBoundary, StableId};
    use geometry::{
        Curve, Curve2, Cylinder, Frame, Line, Line2, ParameterRange, Plane, Point2, Point3,
        Surface, Vector2, Vector3,
    };
    use numeric::Tolerance;
    use std::collections::HashSet;
    use std::f64::consts::TAU;
    use std::sync::Arc;

    const START: Point3 = Point3::new(0.0, 0.0, 0.0);
    const END: Point3 = Point3::new(1.0, 0.0, 0.0);

    fn frame() -> Frame {
        let z = Vector3::new(0.0, 0.0, 1.0);
        let x = Vector3::new(1.0, 0.0, 0.0);
        Frame::new(START, z, x, Tolerance::default()).unwrap()
    }

    fn plane() -> Arc<Plane> {
        let side = ParameterRange::new(-2.0, 2.0).unwrap();
        Arc::new(Plane::new(frame(), side, side, Tolerance::default()).unwrap())
    }

    /// One face on `surface` whose only boundary is a vertex at `position`.
    fn seed(
        ids: IdSource,
        surface: Arc<dyn Surface + Send + Sync>,
        position: Point3,
    ) -> (Body, Handle<Vertex>, Handle<Loop>) {
        let mut body = Body::new(ids);
        let vertex = body
            .vertices
            .insert(Vertex {
                position,
                outgoing: None,
                tolerance: None,
            })
            .unwrap();
        let face = body.faces.next_handle().unwrap();
        let outer = body
            .loops
            .insert(Loop {
                face,
                boundary: LoopBoundary::Vertex(vertex),
            })
            .unwrap();
        let shell = body.shells.insert(Shell { faces: vec![face] }).unwrap();
        body.faces
            .insert(Face {
                shell,
                outer,
                inner: Vec::new(),
                surface,
                same_sense: true,
            })
            .unwrap();
        (body, vertex, outer)
    }

    fn all_ids(body: &Body) -> Vec<StableId> {
        fn of<T>(entities: &Entities<T>) -> impl Iterator<Item = StableId> {
            entities
                .iter()
                .map(|(handle, _)| entities.id(handle).unwrap())
        }
        of(body.vertices())
            .chain(of(body.halfedges()))
            .chain(of(body.edges()))
            .chain(of(body.loops()))
            .chain(of(body.faces()))
            .chain(of(body.shells()))
            .collect()
    }

    #[test]
    fn lone_vertex_is_reachable_from_its_shell() {
        let (body, vertex, outer) = seed(IdSource::new(), plane(), START);
        let (shell_handle, shell) = body.shells().iter().next().unwrap();
        let face = body.faces().get(shell.faces()[0]).unwrap();
        assert_eq!(face.shell(), shell_handle);
        assert_eq!(face.outer_loop(), outer);
        assert!(face.inner_loops().is_empty());
        assert_eq!(face.surface().evaluate(0.0, 0.0), Ok(START));

        let outer = body.loops().get(outer).unwrap();
        assert_eq!(outer.face(), shell.faces()[0]);
        assert_eq!(outer.boundary(), LoopBoundary::Vertex(vertex));
        assert_eq!(body.vertices().get(vertex).unwrap().outgoing(), None);
    }

    // As on a seam, both halfedges lie on one face, so only the halfedge
    // tells the two sides apart.
    #[test]
    fn twins_can_share_a_face() {
        let ids = IdSource::new();
        let (mut body, start, outer) = seed(ids.clone(), plane(), START);
        let line = Line::between(START, END, Tolerance::default()).unwrap();
        let origin = Point2::new(0.0, 0.0);
        let pcurve = Line2::new(origin, Vector2::new(1.0, 0.0), line.domain()).unwrap();
        let pcurve: Arc<dyn Curve2 + Send + Sync> = Arc::new(pcurve);
        let end = body
            .vertices
            .insert(Vertex {
                position: END,
                outgoing: None,
                tolerance: None,
            })
            .unwrap();
        let edge = body.edges.next_handle().unwrap();
        let halfedge = |origin, other| HalfEdge {
            origin,
            twin: other,
            next: other,
            prev: other,
            edge,
            side: HalfEdgeSide::OnFace {
                parent_loop: outer,
                pcurve: pcurve.clone(),
                collapsed: None,
            },
        };
        // The first is its own twin until the second exists.
        let there = body.halfedges.next_handle().unwrap();
        body.halfedges.insert(halfedge(start, there)).unwrap();
        let back = body.halfedges.insert(halfedge(end, there)).unwrap();
        *body.halfedges.get_mut(there).unwrap() = halfedge(start, back);
        body.edges
            .insert(Edge {
                halfedge: there,
                curve: Arc::new(line),
                tolerance: None,
            })
            .unwrap();
        body.vertices.get_mut(start).unwrap().outgoing = Some(there);
        body.vertices.get_mut(end).unwrap().outgoing = Some(back);
        body.loops.get_mut(outer).unwrap().boundary = LoopBoundary::HalfEdges(there);

        for (this, other, origin) in [(there, back, start), (back, there, end)] {
            let halfedge = body.halfedges().get(this).unwrap();
            assert_eq!(halfedge.origin(), origin);
            assert_eq!(halfedge.twin(), other);
            assert_eq!(halfedge.next(), other);
            assert_eq!(halfedge.prev(), other);
            assert_eq!(halfedge.edge(), edge);
            assert_eq!(halfedge.parent_loop(), Some(outer));
            assert_eq!(body.vertices().get(origin).unwrap().outgoing(), Some(this));
        }

        // This body has entities of all six types, and shares its source with
        // another. No two of them may have the same ID.
        let (other, ..) = seed(ids, plane(), START);
        let all: Vec<_> = all_ids(&body).into_iter().chain(all_ids(&other)).collect();
        assert_eq!(all.len(), 8 + 4);
        assert_eq!(all.iter().collect::<HashSet<_>>().len(), all.len());

        // The edge's own halfedge runs the way its curve does.
        let edge = body.edges().get(edge).unwrap();
        let along = body.halfedges().get(edge.halfedge()).unwrap();
        let origin = body.vertices().get(along.origin()).unwrap();
        let curve = edge.curve();
        assert_eq!(
            curve.evaluate(curve.domain().start()),
            Ok(origin.position())
        );
    }

    // The two sides of a seam share an edge and a face. Their p-curves are a
    // turn apart, and each reaches the edge's curve at the same parameter.
    #[test]
    fn each_side_of_a_seam_has_its_own_pcurve() {
        let t = Tolerance::default();
        let height = ParameterRange::new(0.0, 3.0).unwrap();
        let cylinder = Cylinder::new(frame(), 1.0, ParameterRange::FULL_TURN, height, t).unwrap();
        let (bottom, top) = (Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 3.0));
        let (mut body, start, outer) = seed(IdSource::new(), Arc::new(cylinder), bottom);
        let end = body
            .vertices
            .insert(Vertex {
                position: top,
                outgoing: None,
                tolerance: None,
            })
            .unwrap();
        let edge = body.edges.next_handle().unwrap();
        let side = |origin, other, u| HalfEdge {
            origin,
            twin: other,
            next: other,
            prev: other,
            edge,
            side: HalfEdgeSide::OnFace {
                parent_loop: outer,
                pcurve: Arc::new(
                    Line2::new(Point2::new(u, 0.0), Vector2::new(0.0, 1.0), height).unwrap(),
                ),
                collapsed: None,
            },
        };
        let up = body.halfedges.next_handle().unwrap();
        body.halfedges.insert(side(start, up, TAU)).unwrap();
        let down = body.halfedges.insert(side(end, up, 0.0)).unwrap();
        body.halfedges.get_mut(up).unwrap().twin = down;
        let seam = Line::between(bottom, top, t).unwrap();
        body.edges
            .insert(Edge {
                halfedge: up,
                curve: Arc::new(seam),
                tolerance: None,
            })
            .unwrap();

        let curve = body.edges().get(edge).unwrap().curve();
        for (handle, u) in [(up, TAU), (down, 0.0)] {
            let halfedge = body.halfedges().get(handle).unwrap();
            let face = body
                .loops()
                .get(halfedge.parent_loop().unwrap())
                .unwrap()
                .face();
            let surface = body.faces().get(face).unwrap().surface();
            assert_eq!(halfedge.pcurve().unwrap().domain(), curve.domain());
            for parameter in [0.0, 1.0, 3.0] {
                let p = halfedge.pcurve().unwrap().evaluate(parameter).unwrap();
                assert_eq!(p.u, u);
                let gap = surface.evaluate(p.u, p.v).unwrap() - curve.evaluate(parameter).unwrap();
                assert!(t.is_zero(gap.length() * 100.0), "{gap:?}");
            }
        }
    }
}
