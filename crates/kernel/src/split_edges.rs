//! Cutting the edges of one operand of a boolean at its new vertices.

use crate::Operand;
use crate::locate::{LocateError, widened};
use crate::new_vertices::NewVertex;
use geometry::GeometryError;
use numeric::Tolerance;
use topology::{Body, Edge, Entity, Handle, StableId, TopologyError, Vertex};

/// An operand with its edges cut.
pub(crate) struct SplitEdges {
    /// A copy of the operand, on its ID source. Each piece of an edge that was
    /// cut names that edge as its one parent.
    pub(crate) body: Body,
    /// For each new vertex, its vertex in `body`, or `None` if it has none on
    /// this operand.
    pub(crate) vertices: Vec<Option<Handle<Vertex>>>,
}

/// Why the edges were not cut. Each edge is named by its ID in the operand.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum SplitError {
    OffEdge { edge: StableId },
    SecondVertex { edge: StableId },
    ThroughEnd { edge: StableId },
    Topology(TopologyError),
    Geometry(GeometryError),
    Locate(LocateError),
}

pub(crate) fn split_edges(
    body: &Body,
    _side: Operand,
    vertices: &[NewVertex],
    _tolerance: Tolerance,
) -> Result<SplitEdges, SplitError> {
    Ok(SplitEdges {
        body: body.duplicate(),
        vertices: vec![None; vertices.len()],
    })
}

#[cfg(test)]
mod tests;
