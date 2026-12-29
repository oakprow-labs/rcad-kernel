//! The stretches where an edge of one operand of a boolean runs along a face or
//! an edge of the other, and whether the two bodies cross there or only touch.

use crate::new_vertices::{NewVertex, NewVertexError};
use geometry::{Point3, Vector3};
use numeric::Tolerance;
use topology::{Body, Edge, Face, Handle};

/// Where a contact is on one of the operands.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Place {
    In(Handle<Face>),
    On(Handle<Edge>),
}

/// A stretch between two new vertices that is on both bodies.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub(crate) struct EdgeContact {
    /// Indices into the new vertices, ascending.
    pub(crate) ends: [usize; 2],
    /// Where it is on the first operand and on the second.
    pub(crate) of: [Place; 2],
    /// Whether the boundaries cross there, or only touch.
    pub(crate) crosses: bool,
}

pub(crate) fn edge_contacts(
    _first: &Body,
    _second: &Body,
    _tolerance: Tolerance,
) -> Result<(Vec<NewVertex>, Vec<EdgeContact>), NewVertexError> {
    Ok((Vec::new(), Vec::new()))
}

fn judged(
    _bodies: [&Body; 2],
    _of: [Place; 2],
    _middle: Point3,
    _tolerance: Tolerance,
) -> Result<bool, NewVertexError> {
    Ok(false)
}

fn alternate(
    _a: [Vector3; 2],
    _b: [Vector3; 2],
    _along: Vector3,
    _angular: f64,
) -> Result<bool, [usize; 2]> {
    Ok(false)
}

fn overlapping(
    _faces: [(&Body, Handle<Face>); 2],
    _ways: [Vector3; 2],
    _from: Point3,
    _tolerance: Tolerance,
) -> Result<bool, NewVertexError> {
    Ok(false)
}

#[cfg(test)]
mod tests;
