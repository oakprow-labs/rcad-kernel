//! Joining the points that coincide, with the predicate of `validate()`.

use super::NewVertexError;
use crate::EntityRef;
use geometry::Point3;
use numeric::Tolerance;

/// A point where an edge meets a face, or a vertex of an operand.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Node {
    pub(super) at: Point3,
    /// The tolerance stored on the edge or vertex it is from.
    pub(super) stored: Option<f64>,
    /// The operand, 0 or 1, if this is a vertex of one.
    pub(super) old: Option<usize>,
    /// The entity of each operand that it is on.
    pub(super) of: [Option<EntityRef>; 2],
    /// The points that a vertex made of this node must cover, each with the
    /// tolerance stored on what ends there.
    pub(super) reach: Vec<(Point3, Option<f64>)>,
}

/// Nodes that are one vertex.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Group {
    /// Indices into the nodes, ascending.
    pub(super) members: Vec<usize>,
    pub(super) at: Point3,
    pub(super) tolerance: Option<f64>,
}

pub(super) fn join(_nodes: &[Node], _tolerance: Tolerance) -> Result<Vec<Group>, NewVertexError> {
    Ok(Vec::new())
}
