//! Where each entity of a boolean's result is from, and what became of each entity
//! of the operands.

use super::{AssembleError, Assembled, names_at, side_index};
use crate::arc_edges::{ArcEdge, Held};
use crate::edge_contacts::Lie;
use crate::face_groups::Pieces;
use crate::new_vertices::NewVertex;
use crate::split_faces::SplitFaces;
use crate::{BooleanRole, EntityRef, Entry, Inventory, Kind, Report, ReportError};
use std::collections::{BTreeMap, BTreeSet};
use topology::{Body, Edge, Entity, Handle, StableId, TopologyError, Vertex};

/// The result, and the report on it so far.
struct History {
    made: Assembled,
    report: Report<BooleanRole>,
}

impl History {
    /// Says that `entity` is new, and what of the operands it is made from.
    fn set_made(
        &mut self,
        entity: Entity,
        name: EntityRef,
        role: BooleanRole,
        from: &[EntityRef],
    ) -> Result<(), TopologyError> {
        self.made.body.set_parents(entity, &ids(from))?;
        let entry = Entry::Made {
            role,
            from: from.iter().copied().collect(),
            request: BTreeSet::new(),
        };
        self.report.set(name, entry);
        Ok(())
    }

    /// The edge of an arc is made from the arc's two faces, not from the pieces of
    /// them beside it. So is the one vertex of an arc that is not at a new vertex.
    fn tell_arc(&mut self, arc: &ArcEdge, edge: Handle<Edge>) -> Result<(), TopologyError> {
        let body = &self.made.body;
        let name = EntityRef::edge(body.edges().id(edge)?);
        let start = body.edges().get(edge)?.halfedge();
        let start = body.halfedges().get(start)?.origin();
        let role = BooleanRole::IntersectionEdge {};
        self.set_made(Entity::Edge(edge), name, role, &arc.names)?;
        if arc.ends.is_none() {
            self.tell_new_vertex(start, &arc.names)?;
        }
        Ok(())
    }

    /// The edge that was sewn from an edge of each operand is a third one, with
    /// a new ID and both as its parents.
    fn tell_merged(&mut self, arc: &ArcEdge, edge: Handle<Edge>) -> Result<(), TopologyError> {
        let id = self.made.body.renew_id(Entity::Edge(edge))?;
        (self.made.body).set_parents(Entity::Edge(edge), &ids(&arc.names))?;
        let entry = Entry::Merged(arc.names.into_iter().collect());
        self.report.set(EntityRef::edge(id), entry);
        Ok(())
    }

    /// A face that was on one of the other operand, with both solids on one
    /// side, is a third one too. `of` are the two faces.
    fn tell_overlap(&mut self, face: StableId, of: [EntityRef; 2]) -> Result<(), TopologyError> {
        // A subtraction drops both copies.
        let Ok(face) = self.made.body.faces().handle(face) else {
            return Ok(());
        };
        let id = self.made.body.renew_id(Entity::Face(face))?;
        (self.made.body).set_parents(Entity::Face(face), &ids(&of))?;
        let entry = Entry::Merged(of.into_iter().collect());
        self.report.set(EntityRef::face(id), entry);
        Ok(())
    }

    /// Whether `edge` has the ID of the edge of the arc `index` in `split`.
    fn has_edge_of(
        &self,
        edge: Handle<Edge>,
        split: &SplitFaces,
        index: usize,
    ) -> Result<bool, TopologyError> {
        let own = split.body.halfedges().get(split.arcs[index])?.edge();
        Ok(self.made.body.edges().id(edge)? == split.body.edges().id(own)?)
    }

    /// The edge of the second operand that was drawn on a face of the first is a
    /// piece of it.
    fn tell_drawn(&mut self, of: EntityRef, edge: Handle<Edge>) -> Result<(), TopologyError> {
        let name = EntityRef::edge(self.made.body.edges().id(edge)?);
        (self.made.body).set_parents(Entity::Edge(edge), &[of.id])?;
        self.report.set(name, Entry::Piece(of));
        Ok(())
    }

    fn tell_new_vertex(
        &mut self,
        vertex: Handle<Vertex>,
        from: &[EntityRef],
    ) -> Result<(), TopologyError> {
        let name = EntityRef::vertex(self.made.body.vertices().id(vertex)?);
        let role = BooleanRole::IntersectionVertex {};
        self.set_made(Entity::Vertex(vertex), name, role, from)
    }

    /// The vertex at `new` is one of an operand if only one had a vertex there. If
    /// both had and it is `sewn`, on an arc, it is both of them and neither.
    fn tell_vertex(
        &mut self,
        operands: [&Body; 2],
        new: &NewVertex,
        vertex: Handle<Vertex>,
        sewn: bool,
    ) -> Result<(), TopologyError> {
        let olds: Vec<_> = (new.old.iter())
            .map(|&(side, old)| operands[side_index(side)].vertices().id(old))
            .map(|id| id.map(EntityRef::vertex))
            .collect::<Result<_, _>>()?;
        if sewn && olds.len() > 1 {
            let id = self.made.body.renew_id(Entity::Vertex(vertex))?;
            (self.made.body).set_parents(Entity::Vertex(vertex), &ids(&olds))?;
            let entry = Entry::Merged(olds.into_iter().collect());
            self.report.set(EntityRef::vertex(id), entry);
            return Ok(());
        }
        let name = EntityRef::vertex(self.made.body.vertices().id(vertex)?);
        if olds.contains(&name) {
            self.report.set(name, Entry::Kept);
            Ok(())
        } else {
            self.tell_new_vertex(vertex, &names_at(operands, new)?)
        }
    }
}

fn ids(entities: &[EntityRef]) -> Vec<StableId> {
    entities.iter().map(|entity| entity.id).collect()
}

/// The pieces that an operand's edges and faces were split into, each with what it
/// is a piece of.
fn pieces_of(
    operand: &Body,
    split: &Body,
) -> Result<BTreeMap<EntityRef, EntityRef>, TopologyError> {
    let had = Inventory::of(operand);
    let mut pieces = BTreeMap::new();
    let edges = split.edges().iter().map(|(edge, _)| Entity::Edge(edge));
    let faces = split.faces().iter().map(|(face, _)| Entity::Face(face));
    for entity in edges.chain(faces) {
        let (kind, id) = match entity {
            Entity::Edge(edge) => (Kind::Edge, split.edges().id(edge)?),
            Entity::Face(face) => (Kind::Face, split.faces().id(face)?),
            _ => continue,
        };
        // What was not split can have parents too, of an operation before.
        let piece = EntityRef { kind, id };
        if !had.contains(piece)
            && let Some(&id) = split.parents(entity)?.first()
        {
            pieces.insert(piece, EntityRef { kind, id });
        }
    }
    Ok(pieces)
}

/// The faces of the first operand's split body that are on faces of the second
/// with both solids on one side, each with the two faces of the operands. Each
/// is bounded by arcs, so all are found beside them.
fn overlaps(
    splits: [&SplitFaces; 2],
    arcs: &[ArcEdge],
) -> Result<BTreeMap<StableId, [EntityRef; 2]>, TopologyError> {
    let [first, second] = splits;
    let pieces = [Pieces::of(first)?, Pieces::of(second)?];
    let mut found = BTreeMap::new();
    for (index, arc) in arcs.iter().enumerate() {
        let Some(sides) = arc.sides else {
            continue;
        };
        // Faces that face one way are on the same side of the arc.
        for (side, &lie) in sides[0].iter().enumerate() {
            if lie != (Lie::On { same: true }) {
                continue;
            }
            let [a, b] = [0, 1].map(|rank: usize| pieces[rank].beside(splits[rank].arcs[index]));
            let [a, b] = [a?[side], b?[side]];
            let names = [pieces[0].name(a)?, pieces[1].name(b)?];
            found.insert(first.body.faces().id(a)?, names);
        }
    }
    Ok(found)
}

/// That splitting gave nothing new a number that the other operand has, before it
/// was split or after. The result names its entities by number alone, so such a
/// piece could be told as one of the other operand.
fn check_new_ids(operands: &[Inventory; 2], splits: [&Body; 2]) -> Result<(), AssembleError> {
    let new = [0, 1].map(|rank: usize| -> Vec<_> {
        let split = Inventory::of(splits[rank]);
        let is_new = |of: &EntityRef| !operands[rank].contains(*of);
        split.iter().filter(is_new).collect()
    });
    let find = |new: &[EntityRef], taken: BTreeSet<StableId>| {
        let mut new = new.iter().copied();
        new.find(|entity| taken.contains(&entity.id))
    };
    for (new, other) in new.iter().zip([&operands[1], &operands[0]]) {
        if let Some(entity) = find(new, other.iter().map(|of| of.id).collect()) {
            let error = ReportError::NewEntityReusesId { entity };
            return Err(AssembleError::History(error));
        }
    }
    match find(&new[0], new[1].iter().map(|of| of.id).collect()) {
        Some(entity) => Err(AssembleError::SharedNewId { entity }),
        None => Ok(()),
    }
}

/// Writes into `made` what its new entities are from, and accounts for it: one
/// entry for each vertex, edge and face of the result, and one fate for each of
/// the operands'. The other arguments are those that `made` was
/// [assembled](super::assemble) from.
///
/// A vertex or edge that is one of each operand is a third one, with a new ID
/// and both as its parents, and so is a face that is on one of the other
/// operand where both solids are on one side. What is kept whole has its ID and
/// its parents as before, also if it is turned over, but for an edge of the
/// second operand that is drawn inside a face of the first: a piece of it. An
/// edge that was cut is in pieces, also where the other operand only touches
/// it.
///
/// # Errors
///
/// [`AssembleError::History`] if the operands have an ID in common, or if an ID that
/// was given to something new is also in one of them.
/// [`AssembleError::SharedNewId`] if splitting gave one ID to something new of
/// each, in the result or not. All of these need operands with IDs of two
/// unrelated sources.
pub(crate) fn record_history(
    made: Assembled,
    operands: [&Body; 2],
    splits: [&SplitFaces; 2],
    arcs: &[ArcEdge],
    new: &[NewVertex],
) -> Result<(Assembled, Report<BooleanRole>), AssembleError> {
    let (edges, vertices) = (made.arcs.clone(), made.vertices.clone());
    let report = Report::new();
    let mut history = History { made, report };
    let mut sewn = BTreeSet::new();
    for (index, (arc, edge)) in arcs.iter().zip(edges).enumerate() {
        if let Some(edge) = edge {
            match arc.held {
                // Sewn, it has the ID of the second operand's piece. Else it is
                // the one that was drawn on the first's face.
                Some(Held::One(1, _)) if !history.has_edge_of(edge, splits[1], index)? => {
                    history.tell_drawn(arc.names[1], edge)?;
                }
                None => history.tell_arc(arc, edge)?,
                // An operand's own edge is kept or a piece of one, not made.
                Some(Held::One(..)) => {}
                Some(Held::Both { .. }) => history.tell_merged(arc, edge)?,
            }
            sewn.extend(arc.ends.into_iter().flatten());
        }
    }
    for (place, (new, vertex)) in new.iter().zip(vertices).enumerate() {
        if let Some(vertex) = vertex {
            history.tell_vertex(operands, new, vertex, sewn.contains(&place))?;
        }
    }

    for (face, of) in overlaps(splits, arcs)? {
        history.tell_overlap(face, of)?;
    }

    let History { made, mut report } = history;
    let result = Inventory::of(&made.body);
    let mut pieces = pieces_of(operands[0], &splits[0].body)?;
    pieces.extend(pieces_of(operands[1], &splits[1].body)?);
    for entity in result.iter() {
        if report.entry(entity).is_none() {
            let of = pieces.get(&entity).copied();
            report.set(entity, of.map_or(Entry::Kept, Entry::Piece));
        }
    }
    let operands = operands.map(Inventory::of);
    let fates = report.fates();
    for entity in operands.iter().flat_map(Inventory::iter) {
        if !fates.contains_key(&entity) {
            report.mark_removed(entity);
        }
    }
    report
        .check(&operands, &result, 0)
        .map_err(AssembleError::History)?;
    check_new_ids(&operands, splits.map(|split| &split.body))?;
    Ok((made, report))
}
