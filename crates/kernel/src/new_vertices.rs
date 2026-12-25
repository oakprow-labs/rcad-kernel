//! The new vertices of a boolean: where the edges of each body meet the faces
//! of the other.

mod merge;

use crate::{BooleanFault, Operand};
use geometry::Point3;
use numeric::Tolerance;
use topology::{Body, Edge, Face, Handle, Vertex};

/// An edge of one body, and the parameter on its curve.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub(crate) struct EdgeAt {
    pub(crate) side: Operand,
    pub(crate) edge: Handle<Edge>,
    pub(crate) parameter: f64,
}

/// A vertex that lies on both bodies.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub(crate) struct NewVertex {
    pub(crate) position: Point3,
    pub(crate) tolerance: Option<f64>,
    pub(crate) old: Vec<(Operand, Handle<Vertex>)>,
    pub(crate) edges: Vec<EdgeAt>,
    pub(crate) faces: Vec<(Operand, Handle<Face>)>,
}

#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub(crate) enum NewVertexError {
    Fault(BooleanFault),
}

pub(crate) fn new_vertices(
    _first: &Body,
    _second: &Body,
    _tolerance: Tolerance,
) -> Result<Vec<NewVertex>, NewVertexError> {
    Ok(Vec::new())
}

#[cfg(test)]
mod tests;
