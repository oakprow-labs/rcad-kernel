//! Putting two bodies into one, and giving an entity a new ID.

use crate::entities::HalfEdgeSide;
use crate::{
    Body, Edge, Entities, Entity, Face, HalfEdge, Handle, Loop, LoopBoundary, Shell, StableId,
    TopologyError, Vertex,
};
use std::cell::Cell;
use std::collections::HashMap;

/// Which new ID each entity of a copied body was given: see
/// [`Body::copy_from_with_new_ids`]. One map serves all six kinds, since no
/// two entities share an ID.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct IdMap {
    /// In order of old ID.
    pairs: Vec<(StableId, StableId)>,
}

impl IdMap {
    /// The new ID of the entity that had `old` in the copied body, or `None`
    /// if no entity did.
    pub fn get(&self, old: StableId) -> Option<StableId> {
        self.pairs
            .binary_search_by_key(&old, |&(from, _)| from)
            .ok()
            .map(|index| self.pairs[index].1)
    }

    /// The number of entities copied.
    pub fn len(&self) -> usize {
        self.pairs.len()
    }

    pub fn is_empty(&self) -> bool {
        self.pairs.is_empty()
    }

    /// Each `(old, new)` pair, in order of old ID. The new IDs rise in the
    /// same order.
    pub fn iter(&self) -> impl Iterator<Item = (StableId, StableId)> + '_ {
        self.pairs.iter().copied()
    }
}

/// Where each entity of a source body goes in the target.
struct Moves {
    vertices: HashMap<Handle<Vertex>, Handle<Vertex>>,
    halfedges: HashMap<Handle<HalfEdge>, Handle<HalfEdge>>,
    edges: HashMap<Handle<Edge>, Handle<Edge>>,
    loops: HashMap<Handle<Loop>, Handle<Loop>>,
    faces: HashMap<Handle<Face>, Handle<Face>>,
    shells: HashMap<Handle<Shell>, Handle<Shell>>,
}

/// The handles the entities of `source` will have in `target`, in the order
/// `source` lists them.
fn plan<T>(
    target: &Entities<T>,
    source: &Entities<T>,
) -> Result<HashMap<Handle<T>, Handle<T>>, TopologyError> {
    let upcoming = target.upcoming_handles(source.len())?;
    Ok(source.iter().map(|(old, _)| old).zip(upcoming).collect())
}

fn to<T>(
    moves: &HashMap<Handle<T>, Handle<T>>,
    old: Handle<T>,
) -> Result<Handle<T>, TopologyError> {
    moves.get(&old).copied().ok_or(TopologyError::StaleHandle)
}

impl Moves {
    fn vertex(&self, v: &Vertex) -> Result<Vertex, TopologyError> {
        Ok(Vertex {
            outgoing: v.outgoing.map(|h| to(&self.halfedges, h)).transpose()?,
            ..v.clone()
        })
    }

    fn halfedge(&self, h: &HalfEdge) -> Result<HalfEdge, TopologyError> {
        let side = match &h.side {
            HalfEdgeSide::OnFace {
                parent_loop,
                pcurve,
                collapsed,
            } => HalfEdgeSide::OnFace {
                parent_loop: to(&self.loops, *parent_loop)?,
                pcurve: pcurve.clone(),
                collapsed: collapsed.clone(),
            },
            HalfEdgeSide::Free => HalfEdgeSide::Free,
        };
        Ok(HalfEdge {
            origin: to(&self.vertices, h.origin)?,
            twin: to(&self.halfedges, h.twin)?,
            next: to(&self.halfedges, h.next)?,
            prev: to(&self.halfedges, h.prev)?,
            edge: to(&self.edges, h.edge)?,
            side,
        })
    }

    fn edge(&self, e: &Edge) -> Result<Edge, TopologyError> {
        Ok(Edge {
            halfedge: to(&self.halfedges, e.halfedge)?,
            ..e.clone()
        })
    }

    fn loop_(&self, l: &Loop) -> Result<Loop, TopologyError> {
        let boundary = match l.boundary {
            LoopBoundary::Vertex(v) => LoopBoundary::Vertex(to(&self.vertices, v)?),
            LoopBoundary::HalfEdges(h) => LoopBoundary::HalfEdges(to(&self.halfedges, h)?),
        };
        Ok(Loop {
            face: to(&self.faces, l.face)?,
            boundary,
        })
    }

    fn face(&self, f: &Face) -> Result<Face, TopologyError> {
        Ok(Face {
            shell: to(&self.shells, f.shell)?,
            outer: to(&self.loops, f.outer)?,
            inner: f
                .inner
                .iter()
                .map(|&l| to(&self.loops, l))
                .collect::<Result<_, _>>()?,
            ..f.clone()
        })
    }

    fn shell(&self, s: &Shell) -> Result<Shell, TopologyError> {
        Ok(Shell {
            faces: s
                .faces
                .iter()
                .map(|&f| to(&self.faces, f))
                .collect::<Result<_, _>>()?,
        })
    }
}

/// Every entity of one kind, rebuilt for the target, with its ID in `source`.
type Ready<T> = Vec<(T, StableId)>;

fn ready<T, U>(
    source: &Entities<T>,
    rebuild: impl Fn(&T) -> Result<U, TopologyError>,
) -> Result<Ready<U>, TopologyError> {
    source
        .iter()
        .map(|(handle, value)| Ok((rebuild(value)?, source.id(handle)?)))
        .collect()
}

fn put<T>(
    target: &mut Entities<T>,
    source: &Entities<T>,
    entities: Ready<T>,
    id: &impl Fn(StableId) -> Result<StableId, TopologyError>,
) -> Result<(), TopologyError> {
    for (value, old) in entities {
        let new = id(old)?;
        let handle = target.insert_with_id(value, new)?;
        let parents: Vec<StableId> = source
            .handle(old)
            .and_then(|h| source.parents(h))?
            .iter()
            .filter_map(|&parent| id(parent).ok())
            .collect();
        target.set_parents(handle, &parents)?;
    }
    Ok(())
}

impl Body {
    /// Every ID in the body, of any kind, in order.
    fn sorted_ids(&self) -> Vec<StableId> {
        fn of<T>(entities: &Entities<T>) -> impl Iterator<Item = StableId> + '_ {
            entities
                .iter()
                .filter_map(|(handle, _)| entities.id(handle).ok())
        }
        let mut ids: Vec<StableId> = of(&self.vertices)
            .chain(of(&self.halfedges))
            .chain(of(&self.edges))
            .chain(of(&self.loops))
            .chain(of(&self.faces))
            .chain(of(&self.shells))
            .collect();
        ids.sort_unstable();
        ids
    }

    fn has_id(&self, id: StableId) -> bool {
        self.vertices.handle(id).is_ok()
            || self.halfedges.handle(id).is_ok()
            || self.edges.handle(id).is_ok()
            || self.loops.handle(id).is_ok()
            || self.faces.handle(id).is_ok()
            || self.shells.handle(id).is_ok()
    }

    /// Adds every entity of `source` to this body, each under the ID `id`
    /// gives it. Fails, changing nothing, if there is no room for them or
    /// `source` has a dangling link; `before_insert` is the last step that can
    /// fail, and runs before anything is added.
    fn transfer(
        &mut self,
        source: &Body,
        id: impl Fn(StableId) -> Result<StableId, TopologyError>,
        before_insert: impl FnOnce() -> Result<(), TopologyError>,
    ) -> Result<(), TopologyError> {
        let vertices = plan(&self.vertices, &source.vertices)?;
        let halfedges = plan(&self.halfedges, &source.halfedges)?;
        let edges = plan(&self.edges, &source.edges)?;
        let loops = plan(&self.loops, &source.loops)?;
        let faces = plan(&self.faces, &source.faces)?;
        let shells = plan(&self.shells, &source.shells)?;
        let moves = Moves {
            vertices,
            halfedges,
            edges,
            loops,
            faces,
            shells,
        };
        let vertices = ready(&source.vertices, |v| moves.vertex(v))?;
        let halfedges = ready(&source.halfedges, |h| moves.halfedge(h))?;
        let edges = ready(&source.edges, |e| moves.edge(e))?;
        let loops = ready(&source.loops, |l| moves.loop_(l))?;
        let faces = ready(&source.faces, |f| moves.face(f))?;
        let shells = ready(&source.shells, |s| moves.shell(s))?;
        before_insert()?;
        put(&mut self.vertices, &source.vertices, vertices, &id)?;
        put(&mut self.halfedges, &source.halfedges, halfedges, &id)?;
        put(&mut self.edges, &source.edges, edges, &id)?;
        put(&mut self.loops, &source.loops, loops, &id)?;
        put(&mut self.faces, &source.faces, faces, &id)?;
        put(&mut self.shells, &source.shells, shells, &id)
    }

    /// Adds every entity of `source` to this body, each keeping its ID. The
    /// links, tolerances, face senses and free halfedges come with them, and
    /// the geometry is shared, not copied. This body keeps its own
    /// [kind](Body::kind), and `source` is not changed.
    ///
    /// If the two bodies take their IDs from clones of one [`IdSource`](crate::IdSource), an
    /// ID live in both is refused with [`TopologyError::SharedId`], naming
    /// the smallest. Otherwise the sources are unrelated and an ID in one
    /// may mean something else in the other: every ID of `source` must then
    /// be above the last one this body's source has given out, or the copy is
    /// refused with [`TopologyError::IdNotFresh`], naming the smallest. That
    /// also keeps a retired ID of this body from coming back as another
    /// entity. A body loaded with [`Body::from_record`] and a new source is
    /// such an unrelated one: copy it with
    /// [`copy_from_with_new_ids`](Self::copy_from_with_new_ids), or load it
    /// with the model's source.
    ///
    /// After the copy this body's source never gives out an ID up to the
    /// largest the source's own source has given out. A second body from that
    /// same unrelated source is then always refused, whatever its IDs. A
    /// source shared with the copied body keeps no record of retired IDs, so
    /// an entity removed from this body, or renewed with
    /// [`renew_id`](Self::renew_id), can be copied into it again under its old
    /// ID, from a body that still holds it and clashes with nothing live.
    ///
    /// Fails, with this body as it was, with the errors above, or with
    /// [`TopologyError::ArenaFull`] if there is no room, or
    /// [`TopologyError::StaleHandle`] if `source` has a link to an entity it
    /// does not hold.
    pub fn copy_from(&mut self, source: &Body) -> Result<(), TopologyError> {
        let ids = source.sorted_ids();
        let own = self.vertices.source().clone();
        let theirs = source.vertices.source();
        if own.same_sequence(theirs) {
            if let Some(&id) = ids.iter().find(|&&id| self.has_id(id)) {
                return Err(TopologyError::SharedId { id });
            }
        } else if let Some(&id) = ids
            .iter()
            .find(|&&id| own.last().is_some_and(|last| id <= last))
        {
            return Err(TopologyError::IdNotFresh { id });
        }
        self.transfer(source, Ok, || Ok(()))?;
        for id in ids.iter().copied().chain(theirs.last()) {
            own.skip_past(id);
        }
        Ok(())
    }

    /// Adds every entity of `source` to this body under a new ID, and says
    /// which. The new IDs come from this body's source, are above every ID it
    /// has given out, and follow the order of the old ones across all kinds.
    /// Everything else is as in [`copy_from`](Self::copy_from). Use this to copy
    /// a body that has IDs in common with this one.
    ///
    /// Fails, with this body and its source as they were, with
    /// [`TopologyError::ArenaFull`] if there is no room,
    /// [`TopologyError::StaleHandle`] if `source` has a link to an entity it
    /// does not hold, or [`TopologyError::IdsExhausted`] if the source cannot
    /// give out an ID for each entity.
    pub fn copy_from_with_new_ids(&mut self, source: &Body) -> Result<IdMap, TopologyError> {
        let olds = source.sorted_ids();
        let own = self.vertices.source().clone();
        let count = u64::try_from(olds.len()).map_err(|_| TopologyError::IdsExhausted)?;
        let base: Cell<u64> = Cell::new(0);
        let new_id = |old: StableId| {
            let rank = olds
                .binary_search(&old)
                .map_err(|_| TopologyError::UnknownId)?;
            let number = u64::try_from(rank)
                .ok()
                .and_then(|rank| base.get().checked_add(rank)?.checked_add(1))
                .ok_or(TopologyError::IdsExhausted)?;
            StableId::new(number).ok_or(TopologyError::IdsExhausted)
        };
        self.transfer(source, new_id, || {
            base.set(own.take(count)?);
            Ok(())
        })?;
        olds.iter()
            .map(|&old| Ok((old, new_id(old)?)))
            .collect::<Result<_, TopologyError>>()
            .map(|pairs| IdMap { pairs })
    }

    /// A body with the same entities, handles and IDs, on the same ID source,
    /// sharing the geometry. It cannot fail, and its handles are the
    /// original's. There is no `Clone` for [`Body`] because a copy keeps every
    /// ID, which is only right where the caller means it: the two bodies then
    /// clash, so [`copy_from`](Self::copy_from) refuses one into the other.
    pub fn duplicate(&self) -> Body {
        Body {
            vertices: self.vertices.duplicate(),
            halfedges: self.halfedges.duplicate(),
            edges: self.edges.duplicate(),
            loops: self.loops.duplicate(),
            faces: self.faces.duplicate(),
            shells: self.shells.duplicate(),
            kind: self.kind,
        }
    }

    /// Gives `entity` a new ID from the body's source and retires its old one:
    /// no entity will ever have it again, and
    /// [`handle`](Entities::handle) no longer finds it. The entity's handle
    /// and everything else about it stay as they were. For a piece left by an
    /// operator that split a face in place, so that each piece has its own ID.
    ///
    /// Fails, changing nothing, with [`TopologyError::StaleHandle`] if the
    /// entity is not in this body, or [`TopologyError::IdsExhausted`].
    pub fn renew_id(&mut self, entity: Entity) -> Result<StableId, TopologyError> {
        match entity {
            Entity::Vertex(h) => self.vertices.renew_id(h),
            Entity::HalfEdge(h) => self.halfedges.renew_id(h),
            Entity::Edge(h) => self.edges.renew_id(h),
            Entity::Loop(h) => self.loops.renew_id(h),
            Entity::Face(h) => self.faces.renew_id(h),
            Entity::Shell(h) => self.shells.renew_id(h),
        }
    }
}
