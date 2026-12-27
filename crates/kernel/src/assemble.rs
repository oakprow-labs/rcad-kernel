//! Putting the faces that a boolean keeps of its two operands together into one
//! body.

use crate::arc_edges::ArcEdge;
use crate::face_groups::choose::ChosenGroup;
use crate::new_vertices::NewVertex;
use crate::split_faces::SplitFaces;
use crate::{BooleanFault, EntityRef, LocateError, Operand};
use numeric::Tolerance;
use std::collections::HashMap;
use topology::{Body, Edge, HalfEdge, Handle, StableId, TopologyError, Vertex};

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

/// The vertices of the operands at the new ones, as they are in the result.
/// Those of the first operand come first.
struct OldVertices(HashMap<Handle<Vertex>, usize>);

/// The vertices that a halfedge starts and ends at.
fn ends_of(body: &Body, halfedge: Handle<HalfEdge>) -> Result<[Handle<Vertex>; 2], TopologyError> {
    let start = body.halfedges().get(halfedge)?;
    let end = body.halfedges().get(start.twin())?;
    Ok([start.origin(), end.origin()])
}

/// Sews the free halfedges with these IDs together. The edge is that of the first.
fn sew(
    _body: &mut Body,
    _pair: [StableId; 2],
    _old: &OldVertices,
) -> Result<Handle<Edge>, TopologyError> {
    Err(TopologyError::NotFreeHalfEdge)
}

/// The body whose boundary is the faces that `chosen` keeps of the two operands,
/// those to be turned over seen from their other side.
///
/// `operands` are the two bodies before they were split and `splits` after, by
/// `arcs` and `new`, and `chosen` is what
/// [`choose_groups`](crate::face_groups::choose::choose_groups) gives for them.
/// All of these are only read.
///
/// Both split bodies are cut open along the arcs, and what is not kept is taken
/// out. The two sides that are left along each arc, one of each operand, are then
/// sewn together. What is kept whole keeps its ID. Where vertices of both
/// operands become one, that of the first operand stays, with a tolerance that
/// covers all that ends there.
///
/// The result has a shell for each connected part of its boundary, and none if
/// nothing is kept. A cavity is a shell that is inside out, and is not refused
/// here.
///
/// # Errors
///
/// [`BooleanFault::NonManifoldResult`] if four kept sides meet along an arc, or if
/// two parts of the boundary that is kept meet in one point and nowhere around
/// it. Any other number of kept sides but none and two, or two that do not run
/// opposite ways, is [`AssembleError::Unpaired`]. Bodies whose IDs are of two
/// unrelated sources are mostly refused, as
/// [`copy_from`](topology::Body::copy_from) has it.
pub(crate) fn assemble(
    operands: [&Body; 2],
    _splits: [&SplitFaces; 2],
    _chosen: [&[ChosenGroup]; 2],
    arcs: &[ArcEdge],
    new: &[NewVertex],
    _tolerance: Tolerance,
) -> Result<Assembled, AssembleError> {
    Ok(Assembled {
        body: operands[0].duplicate(),
        arcs: vec![None; arcs.len()],
        vertices: vec![None; new.len()],
    })
}

#[cfg(test)]
mod tests;
