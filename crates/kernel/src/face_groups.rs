//! The connected groups of faces of an operand whose faces were split, and
//! points well inside them to ask about.

mod inside;

use crate::split_faces::SplitFaces;
use crate::{BooleanFault, EntityRef, LocateError};
use geometry::Point3;
use numeric::Tolerance;
use topology::{Face, Handle};

/// A point of a face, well inside it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct InsidePoint {
    pub(crate) face: Handle<Face>,
    pub(crate) at: Point3,
}

/// Faces that are connected through edges that are not arcs.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct FaceGroup {
    /// In the order of their IDs.
    pub(crate) faces: Vec<Handle<Face>>,
    pub(crate) inside: [InsidePoint; 2],
}

/// Why the groups were not found. Faces are named by their IDs in the operand,
/// a piece by that of the face that was split.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum FaceGroupError {
    /// What the boolean reports.
    Fault(BooleanFault),
    OneSided {
        face: EntityRef,
    },
    NoInsidePoint {
        faces: Vec<EntityRef>,
        found: usize,
    },
    Locate(LocateError),
}

pub(crate) fn face_groups(
    _split: &SplitFaces,
    _tolerance: Tolerance,
) -> Result<Vec<FaceGroup>, FaceGroupError> {
    Ok(Vec::new())
}

#[cfg(test)]
mod tests;
