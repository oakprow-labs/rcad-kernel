//! Putting the faces that a boolean keeps of its two operands together into one
//! body.

pub(crate) mod history;

use crate::arc_edges::ArcEdge;
use crate::arc_edges::{Held, SharedPcurve};
use crate::edge_contacts::{EdgeContact, Lie, Place};
use crate::face_groups::choose::{Choice, ChosenGroup};
use crate::face_groups::{Pieces, face_of};
use crate::face_pairs::faces_by_id;
use crate::locate::widened;
use crate::new_vertices::NewVertex;
use crate::split_faces::SplitFaces;
use crate::{
    BooleanFault, EntityRef, LocateError, Operand, PointInFace, ReportError, locate_in_face,
};
use geometry::Point3;
use numeric::Tolerance;
use std::collections::{BTreeSet, HashMap, HashSet};
use topology::{Body, Edge, Face, HalfEdge, Handle, StableId, TopologyError, Vertex};

/// The body that a boolean makes, and where the new arcs and vertices are in it.
pub(crate) struct Assembled {
    pub(crate) body: Body,
    /// For each arc, its edge in `body`, or `None` if no face beside it is kept.
    pub(crate) arcs: Vec<Option<Handle<Edge>>>,
    /// For each new vertex, its vertex in `body`, or `None` if nothing that ends
    /// there is kept.
    pub(crate) vertices: Vec<Option<Handle<Vertex>>>,
}

/// Why the body was not made. Entities are named by their IDs in the operands, a
/// piece of a face by that of the face that was split.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum AssembleError {
    /// What the boolean reports.
    Fault(BooleanFault),
    /// Of the faces beside the arc of these two, `kept` are kept: not none, nor
    /// one of each operand with the two running opposite ways along it.
    Unpaired { faces: [EntityRef; 2], kept: usize },
    /// What is to be done with this face is not said.
    NoChoice { face: EntityRef },
    /// These two faces share an edge that is no arc, and not the same is to be
    /// done with both.
    Torn { faces: [EntityRef; 2] },
    /// The entities do not each have one origin or one fate: an ID that is in one
    /// operand is also in the other, or was given to something new.
    History(ReportError),
    /// Splitting gave the ID of this entity to something new of each operand, so
    /// the two have unrelated ID sources.
    SharedNewId { entity: EntityRef },
    /// A face could not be measured, or the two operands do not fit into one
    /// body.
    Locate(LocateError),
}

impl From<TopologyError> for AssembleError {
    fn from(e: TopologyError) -> Self {
        Self::Locate(e.into())
    }
}

impl From<LocateError> for AssembleError {
    fn from(e: LocateError) -> Self {
        Self::Locate(e)
    }
}

/// An operand whose faces were split, and what is done with each face.
struct Part<'a> {
    pieces: Pieces<'a>,
    choices: HashMap<Handle<Face>, Choice>,
}

/// For each operand, the side of each arc that is kept, and which arcs are not
/// to be cut.
struct Pairs {
    sides: [Vec<Option<KeptSide>>; 2],
    uncut: Vec<bool>,
}

/// The side of an arc on a face that is kept.
#[derive(Clone, Copy)]
struct KeptSide {
    halfedge: Handle<HalfEdge>,
    /// Whether it runs the way the arc's curve does in the result.
    along: bool,
}

impl<'a> Part<'a> {
    fn new(split: &'a SplitFaces, groups: &[ChosenGroup]) -> Result<Self, AssembleError> {
        let pieces = Pieces::of(split)?;
        let mut choices = HashMap::new();
        for chosen in groups {
            choices.extend(chosen.group.faces.iter().map(|&f| (f, chosen.choice)));
        }
        let part = Self { pieces, choices };
        part.check_choices()?;
        Ok(part)
    }

    /// That each face has a choice, and faces that are not parted by an arc have
    /// one choice.
    fn check_choices(&self) -> Result<(), AssembleError> {
        let body = self.pieces.body;
        for face in faces_by_id(body) {
            self.choice(face)?;
        }
        for (handle, halfedge) in body.halfedges().iter() {
            if self.pieces.arcs.contains(&halfedge.edge()) {
                continue;
            }
            let faces = [face_of(body, handle)?, face_of(body, halfedge.twin())?];
            if self.choice(faces[0])? != self.choice(faces[1])? {
                let faces = [self.pieces.name(faces[0])?, self.pieces.name(faces[1])?];
                return Err(AssembleError::Torn { faces });
            }
        }
        Ok(())
    }

    fn choice(&self, face: Handle<Face>) -> Result<Choice, AssembleError> {
        match self.choices.get(&face) {
            Some(&choice) => Ok(choice),
            None => Err(AssembleError::NoChoice {
                face: self.pieces.name(face)?,
            }),
        }
    }

    /// The sides of `arc`, the halfedge that runs along its curve, that are kept.
    fn kept_sides(&self, arc: Handle<HalfEdge>) -> Result<Vec<KeptSide>, AssembleError> {
        let twin = self.pieces.body.halfedges().get(arc)?.twin();
        let faces = self.pieces.beside(arc)?;
        let mut kept = Vec::new();
        for ((halfedge, along), face) in [(arc, true), (twin, false)].into_iter().zip(faces) {
            let along = match self.choice(face)? {
                Choice::Keep => along,
                Choice::TurnOver => !along,
                Choice::Drop => continue,
            };
            kept.push(KeptSide { halfedge, along });
        }
        Ok(kept)
    }

    /// The operand cut open along `arcs`, but those that are `uncut`, so that
    /// no two groups share an edge or a vertex, and the ID of the free halfedge
    /// beside each side in `kept`.
    fn cut(
        &self,
        arcs: &[Handle<HalfEdge>],
        kept: &[Option<KeptSide>],
        uncut: &[bool],
    ) -> Result<(Body, Vec<Option<StableId>>), TopologyError> {
        let mut body = self.pieces.body.duplicate();
        let mut free = Vec::with_capacity(arcs.len());
        for ((&arc, kept), &uncut) in arcs.iter().zip(kept).zip(uncut) {
            if uncut {
                free.push(None);
                continue;
            }
            // What is on this side of the cut keeps the edge and its vertices.
            let halfedge = kept.map_or(arc, |side| side.halfedge);
            body.cut_edge(halfedge)?;
            let twin = body.halfedges().get(halfedge)?.twin();
            let twin = body.halfedges().id(twin)?;
            free.push(kept.map(|_| twin));
        }
        Ok((body, free))
    }

    /// The faces of `cut` with this choice, on their own.
    fn only(&self, cut: &Body, choice: Choice) -> Result<Body, TopologyError> {
        let mut body = cut.duplicate();
        let others: Vec<_> = (self.choices.iter())
            .filter_map(|(&face, &of)| (of != choice).then_some(face))
            .collect();
        body.remove_faces(&others)?;
        if choice == Choice::TurnOver {
            body.invert()?;
        }
        Ok(body)
    }
}

/// What is kept of the two operands, in one body.
struct Joined {
    body: Body,
    /// The vertices that each operand brought. The same number can also be the ID
    /// of a dropped vertex of the other, if the two have ID sources of their own.
    vertices: [HashSet<StableId>; 2],
}

impl Joined {
    fn new(parts: &[Part; 2], cuts: [&Body; 2]) -> Result<Self, TopologyError> {
        let mut body = parts[0].only(cuts[0], Choice::Keep)?;
        let mut vertices = [ids_of_vertices(&body)?, HashSet::new()];
        for (rank, choice) in [
            (0, Choice::TurnOver),
            (1, Choice::Keep),
            (1, Choice::TurnOver),
        ] {
            let part = parts[rank].only(cuts[rank], choice)?;
            vertices[rank].extend(ids_of_vertices(&part)?);
            // Unrelated IDs matter only where there is something of both.
            if body.faces().is_empty() {
                body = part;
            } else if !part.faces().is_empty() {
                body.copy_from(&part)?;
            }
        }
        Ok(Self { body, vertices })
    }

    /// The vertex that has this ID in the operand `rank`, if it is in the body.
    fn vertex_of(&self, rank: usize, id: StableId) -> Option<Handle<Vertex>> {
        let kept = self.vertices[rank].contains(&id);
        let vertex = self.body.vertices().handle(id).ok();
        vertex.filter(|_| kept)
    }
}

fn ids_of_vertices(body: &Body) -> Result<HashSet<StableId>, TopologyError> {
    let vertices = body.vertices();
    vertices.iter().map(|(v, _)| vertices.id(v)).collect()
}

/// The vertices of the operands at the new ones, as they are in the result.
/// Those of the first operand come first.
struct OldVertices(HashMap<Handle<Vertex>, usize>);

impl OldVertices {
    fn of(joined: &Joined, operands: [&Body; 2], new: &[NewVertex]) -> Result<Self, TopologyError> {
        let mut ranks = HashMap::new();
        for &(side, vertex) in new.iter().flat_map(|new| &new.old) {
            let rank = side_index(side);
            let id = operands[rank].vertices().id(vertex)?;
            if let Some(vertex) = joined.vertex_of(rank, id) {
                ranks.insert(vertex, rank);
            }
        }
        Ok(Self(ranks))
    }

    /// The one that stays when these become one vertex: that of the first
    /// operand, else that of the second, else the first of them.
    fn survivor(&self, first: Handle<Vertex>, others: &[Handle<Vertex>]) -> Handle<Vertex> {
        let rank = |vertex: &Handle<Vertex>| self.0.get(vertex).copied().unwrap_or(2);
        let least = |a, b| if rank(&b) < rank(&a) { b } else { a };
        others.iter().copied().fold(first, least)
    }
}

fn side_index(side: Operand) -> usize {
    usize::from(side == Operand::Second)
}

/// The vertices that a halfedge starts and ends at.
fn ends_of(body: &Body, halfedge: Handle<HalfEdge>) -> Result<[Handle<Vertex>; 2], TopologyError> {
    let start = body.halfedges().get(halfedge)?;
    let end = body.halfedges().get(start.twin())?;
    Ok([start.origin(), end.origin()])
}

/// Sews the free halfedges with these IDs together. The edge is that of the
/// first, with the larger of the two stored tolerances. `pcurve` is for the
/// second's face, if it had it along another curve.
fn sew(
    body: &mut Body,
    pair: [StableId; 2],
    old: &OldVertices,
    pcurve: Option<SharedPcurve>,
) -> Result<Handle<Edge>, TopologyError> {
    let [keep, gone] = [
        body.halfedges().handle(pair[0])?,
        body.halfedges().handle(pair[1])?,
    ];
    let [start, end] = ends_of(body, keep)?;
    let [other_end, other_start] = ends_of(body, gone)?;
    let survivors = if start == end || other_start == other_end {
        [old.survivor(start, &[end, other_start, other_end]); 2]
    } else {
        [
            old.survivor(start, &[other_start]),
            old.survivor(end, &[other_end]),
        ]
    };
    let sewn = body.sew_edges(keep, gone, survivors, pcurve)?;
    Ok(body.halfedges().get(sewn)?.edge())
}

/// The edge in `body` of the arc `index`, which the first operand has whole. It
/// stores at least what the second's edge there does, if that has one.
fn keep_whole(
    body: &mut Body,
    splits: [&SplitFaces; 2],
    arc: &ArcEdge,
    index: usize,
) -> Result<Handle<Edge>, TopologyError> {
    let edge_of = |split: &SplitFaces| -> Result<_, TopologyError> {
        Ok(split.body.halfedges().get(split.arcs[index])?.edge())
    };
    let [first, second] = splits;
    let edge = body
        .edges()
        .handle(first.body.edges().id(edge_of(first)?)?)?;
    if matches!(arc.held, Some(Held::Both { .. } | Held::One(1, _))) {
        let own = body.edges().get(edge)?.tolerance();
        let other = second.body.edges().get(edge_of(second)?)?.tolerance();
        // And what the arc itself needs, as a sewn edge does.
        let stored = own.into_iter().chain(other).chain(arc.tolerance);
        body.set_edge_tolerance(edge, stored.reduce(f64::max))?;
    }
    Ok(edge)
}

/// What a refusal names at a new vertex: for each operand its vertex there, else
/// the edges through it, else its faces.
fn names_at(operands: [&Body; 2], new: &NewVertex) -> Result<Vec<EntityRef>, TopologyError> {
    let mut names = Vec::new();
    for (rank, body) in operands.into_iter().enumerate() {
        let on = |side: Operand| side_index(side) == rank;
        let mut found = Vec::new();
        for &(_, vertex) in new.old.iter().filter(|(side, _)| on(*side)) {
            found.push(EntityRef::vertex(body.vertices().id(vertex)?));
        }
        if found.is_empty() {
            for at in new.edges.iter().filter(|at| on(at.side)) {
                found.push(EntityRef::edge(body.edges().id(at.edge)?));
            }
        }
        if found.is_empty() {
            for &(_, face) in new.faces.iter().filter(|(side, _)| on(*side)) {
                found.push(EntityRef::face(body.faces().id(face)?));
            }
        }
        names.extend(found);
    }
    Ok(names)
}

/// The two operands, and what is to be made of them.
struct Assembly<'a> {
    operands: [&'a Body; 2],
    splits: [&'a SplitFaces; 2],
    parts: [Part<'a>; 2],
    new: &'a [NewVertex],
    tolerance: Tolerance,
}

impl Assembly<'_> {
    /// Refuses a result that would touch itself along a stretch: where both
    /// operands keep what they have there, four sides meet at it.
    fn check_contacts(&self, contacts: &[EdgeContact]) -> Result<(), AssembleError> {
        for contact in contacts.iter().filter(|contact| !contact.crosses) {
            let ends = contact.ends.map(|end| self.new[end].position);
            let middle = contact.middle(self.operands, ends)?;
            let reach = self.reach_to_faces(&self.new[contact.ends[0]])?;
            if self.keeps_at(0, contact.of[0], middle, reach)?
                && self.keeps_at(1, contact.of[1], middle, reach)?
            {
                let mut at = Vec::new();
                for (operand, place) in self.operands.into_iter().zip(contact.of) {
                    at.push(match place {
                        Place::In(face) => EntityRef::face(operand.faces().id(face)?),
                        Place::On(edge) => EntityRef::edge(operand.edges().id(edge)?),
                    });
                }
                let fault = BooleanFault::NonManifoldResult { at };
                return Err(AssembleError::Fault(fault));
            }
        }
        Ok(())
    }

    /// Whether the operand `rank` keeps a face, or a piece of one, that holds
    /// `middle` of those at `place`: the face itself, or the two at the edge.
    fn keeps_at(
        &self,
        rank: usize,
        place: Place,
        middle: Point3,
        reach: Tolerance,
    ) -> Result<bool, AssembleError> {
        let operand = self.operands[rank];
        let faces = match place {
            Place::In(face) => vec![face],
            Place::On(edge) => {
                let halfedge = operand.edges().get(edge)?.halfedge();
                let twin = operand.halfedges().get(halfedge)?.twin();
                vec![face_of(operand, halfedge)?, face_of(operand, twin)?]
            }
        };
        let names = faces
            .into_iter()
            .map(|face| operand.faces().id(face).map(EntityRef::face))
            .collect::<Result<Vec<_>, _>>()?;
        let part = &self.parts[rank];
        let body = part.pieces.body;
        for face in faces_by_id(body) {
            if names.contains(&part.pieces.name(face)?)
                && part.choice(face)? != Choice::Drop
                && locate_in_face(body, face, middle, reach)? != PointInFace::Outside
            {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The side of each arc that is kept of each operand: of both or of none.
    /// Where faces are on one another, both kept sides can be the first's, and
    /// that arc is not cut.
    fn pairs(&self, arcs: &[ArcEdge]) -> Result<Pairs, AssembleError> {
        let mut pairs = [Vec::new(), Vec::new()];
        let mut uncut = Vec::with_capacity(arcs.len());
        let [first, second] = self.splits.map(|split| &split.arcs);
        for ((arc, &a), &b) in arcs.iter().zip(first).zip(second) {
            let a = self.parts[0].kept_sides(a)?;
            let b = self.parts[1].kept_sides(b)?;
            let on = |lie: &Lie| matches!(lie, Lie::On { .. });
            let beside_overlap = arc.sides.is_some_and(|sides| sides[0].iter().any(on));
            let whole = beside_overlap && a.len() == 2 && b.is_empty();
            uncut.push(whole);
            let (a, b) = match (&a[..], &b[..]) {
                ([], []) => (None, None),
                _ if whole => (None, None),
                (&[a], &[b]) if a.along != b.along => (Some(a), Some(b)),
                ([_, _], [_, _]) => {
                    let at = arc.names.to_vec();
                    let fault = BooleanFault::NonManifoldResult { at };
                    return Err(AssembleError::Fault(fault));
                }
                _ => {
                    return Err(AssembleError::Unpaired {
                        faces: arc.names,
                        kept: a.len() + b.len(),
                    });
                }
            };
            pairs[0].push(a);
            pairs[1].push(b);
        }
        Ok(Pairs {
            sides: pairs,
            uncut,
        })
    }

    /// The vertex of the result at each new vertex, if there is one. The boundary of
    /// a solid comes to a point once: it is refused if two parts of it meet there
    /// and nowhere around it.
    fn vertices(
        &self,
        joined: &Joined,
        arcs: &[ArcEdge],
        edges: &[Option<Handle<Edge>>],
    ) -> Result<Vec<Option<Handle<Vertex>>>, AssembleError> {
        let body = &joined.body;
        let mut found = vec![BTreeSet::new(); self.new.len()];
        for (arc, &edge) in arcs.iter().zip(edges) {
            if let (Some(places), Some(edge)) = (arc.ends, edge) {
                let ends = ends_of(body, body.edges().get(edge)?.halfedge())?;
                for (place, end) in places.into_iter().zip(ends) {
                    found[place].insert(body.vertices().id(end)?);
                }
            }
        }
        let mut vertices = Vec::with_capacity(self.new.len());
        for (place, (new, mut found)) in self.new.iter().zip(found).enumerate() {
            let mut inside_a_face = false;
            for (rank, split) in self.splits.into_iter().enumerate() {
                match split.vertices[place] {
                    Some(vertex) => {
                        let id = split.body.vertices().id(vertex)?;
                        if joined.vertex_of(rank, id).is_some() {
                            found.insert(id);
                        }
                    }
                    None => inside_a_face |= self.keeps_face_at(rank, new)?,
                }
            }
            if found.len() + usize::from(inside_a_face) > 1 {
                let at = names_at(self.operands, new)?;
                let fault = BooleanFault::NonManifoldResult { at };
                return Err(AssembleError::Fault(fault));
            }
            let vertex = found.first().map(|&id| body.vertices().handle(id));
            vertices.push(vertex.transpose()?);
        }
        Ok(vertices)
    }

    /// Whether `new`, which is no vertex of the operand `rank`, is on a face of it
    /// that is kept. It is then on no arc, or it would be one.
    ///
    /// Only the faces that `new` lists count, and of one that was split every piece
    /// that is within reach.
    fn keeps_face_at(&self, rank: usize, new: &NewVertex) -> Result<bool, AssembleError> {
        let part = &self.parts[rank];
        let body = part.pieces.body;
        let mut listed = BTreeSet::new();
        for &(side, face) in &new.faces {
            if side_index(side) == rank {
                listed.insert(EntityRef::face(self.operands[rank].faces().id(face)?));
            }
        }
        let reach = self.reach_to_faces(new)?;
        for face in faces_by_id(body) {
            if listed.contains(&part.pieces.name(face)?)
                && part.choice(face)? != Choice::Drop
                && locate_in_face(body, face, new.position, reach)? != PointInFace::Outside
            {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// What `new` is strictly closer than to each face that it lists: its own
    /// tolerance to where an edge meets the face, and that of the edge from there.
    fn reach_to_faces(&self, new: &NewVertex) -> Result<Tolerance, AssembleError> {
        let mut widest = self.tolerance;
        for at in &new.edges {
            let edge = self.operands[side_index(at.side)].edges().get(at.edge)?;
            widest = widened(widest, edge.tolerance())?;
        }
        let own = widened(widest, new.tolerance)?;
        Ok(widened(own, Some(own.linear() + widest.linear()))?)
    }
}

/// The body whose boundary is the faces that `chosen` keeps of the two operands,
/// those to be turned over seen from their other side.
///
/// `operands` are the two bodies before they were split and `splits` after, by
/// `arcs` and `new`, `contacts` are the stretches where the two touch without
/// crossing, and `chosen` is what
/// [`choose_groups`](crate::face_groups::choose::choose_groups) gives for them.
/// All of these are only read.
///
/// Both split bodies are cut open along the arcs, and what is not kept is taken
/// out. The two sides that are left along each arc, one of each operand, are
/// then sewn together. Where faces of both are on one another, the copy that is
/// kept is the first's, and an arc with both kept sides of the first is left as
/// it is. What is kept whole keeps its ID, but for an edge or a vertex of the
/// second operand that such an arc draws inside a face of the first. Where
/// vertices of both operands become one, that of the first operand stays, with
/// a tolerance that covers all that ends there.
/// [`record_history`](history::record_history) then gives it an ID of its own.
///
/// The result has a shell for each connected part of its boundary, and none if
/// nothing is kept. A cavity is a shell that is inside out, and is not refused
/// here.
///
/// # Errors
///
/// [`BooleanFault::NonManifoldResult`] if four kept sides meet along an arc or
/// a contact, or if
/// two parts of the boundary that is kept meet in one point and nowhere around
/// it, as `new` has it: at the tolerances that the operands store, not only at
/// `tolerance`. Any other number of kept sides but none and two, or two that do
/// not run opposite ways, is [`AssembleError::Unpaired`], and so are two of one
/// operand, but for the first's beside an overlap. If something of both
/// operands is kept and their IDs are of two unrelated sources, they are mostly
/// refused, as [`copy_from`](topology::Body::copy_from) has it. If only one of
/// them is kept, it does not matter where the IDs are from.
pub(crate) fn assemble(
    operands: [&Body; 2],
    splits: [&SplitFaces; 2],
    chosen: [&[ChosenGroup]; 2],
    arcs: &[ArcEdge],
    (new, contacts): (&[NewVertex], &[EdgeContact]),
    tolerance: Tolerance,
) -> Result<Assembled, AssembleError> {
    let parts = [
        Part::new(splits[0], chosen[0])?,
        Part::new(splits[1], chosen[1])?,
    ];
    let assembly = Assembly {
        operands,
        splits,
        parts,
        new,
        tolerance,
    };
    assembly.check_contacts(contacts)?;
    let Pairs { sides: kept, uncut } = assembly.pairs(arcs)?;
    let [first, second] = &assembly.parts;
    let (first_cut, first_free) = first.cut(&splits[0].arcs, &kept[0], &uncut)?;
    // The second keeps neither side of an uncut arc, but is cut there too, so
    // that no two of its groups share the edge.
    let none = vec![false; arcs.len()];
    let (second_cut, second_free) = second.cut(&splits[1].arcs, &kept[1], &none)?;
    let mut joined = Joined::new(&assembly.parts, [&first_cut, &second_cut])?;
    let old = OldVertices::of(&joined, operands, new)?;
    let mut edges = Vec::with_capacity(arcs.len());
    let frees = first_free.into_iter().zip(second_free);
    for (index, (arc, free)) in arcs.iter().zip(frees).enumerate() {
        edges.push(match free {
            (Some(a), Some(b)) => {
                // An arc that is the edge of one operand keeps that edge and
                // its ID.
                let mut pair = [a, b];
                let mut pcurve = None;
                match &arc.held {
                    Some(Held::One(1, _)) => pair.reverse(),
                    Some(Held::Both { pcurves, .. }) => {
                        let along = kept[1][index]
                            .is_some_and(|side| side.halfedge == splits[1].arcs[index]);
                        pcurve = Some(pcurves[usize::from(!along)].clone());
                    }
                    Some(Held::One(..)) | None => {}
                }
                let edge = sew(&mut joined.body, pair, &old, pcurve)?;
                if matches!(arc.held, Some(Held::Both { .. })) {
                    let own = joined.body.edges().get(edge)?.tolerance();
                    let stored = own.into_iter().chain(arc.tolerance).reduce(f64::max);
                    joined.body.set_edge_tolerance(edge, stored)?;
                }
                Some(edge)
            }
            _ if uncut[index] => Some(keep_whole(&mut joined.body, splits, arc, index)?),
            _ => None,
        });
    }
    let vertices = assembly.vertices(&joined, arcs, &edges)?;
    let mut body = joined.body;
    for place in arcs.iter().filter_map(|arc| arc.ends).flatten() {
        if let Some(vertex) = vertices[place] {
            let own = body.vertices().get(vertex)?.tolerance();
            let tolerance = own.into_iter().chain(new[place].tolerance);
            body.set_vertex_tolerance(vertex, tolerance.reduce(f64::max))?;
        }
    }
    Ok(Assembled {
        body,
        arcs: edges,
        vertices,
    })
}

#[cfg(test)]
mod tests;
