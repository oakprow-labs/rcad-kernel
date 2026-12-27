//! Which side of the other operand each group of faces is on, and which groups
//! a boolean keeps.

use super::{FaceGroup, FaceGroupError};
use crate::locate_solid::PointInSolidError;
use crate::split_faces::SplitFaces;
use crate::{EntityRef, Operand, Operation};
use geometry::Point3;
use numeric::Tolerance;
use topology::Body;

/// Which side of the other operand's boundary a group of faces is on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Side {
    /// In the space that the other operand's faces enclose.
    Inside,
    Outside,
}

/// What a boolean does with a group of faces.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Choice {
    /// The group bounds the result as it is.
    Keep,
    /// It bounds the result, but from the other side: its faces are turned over.
    TurnOver,
    Drop,
}

/// A group of faces of one operand, and what is done with it.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct ChosenGroup {
    pub(crate) group: FaceGroup,
    pub(crate) side: Side,
    pub(crate) choice: Choice,
}

/// Why no choice was made. Entities are named by their IDs in the operands, a
/// piece of a face by that of the face that was split.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum ChooseError {
    /// The groups of an operand were not found.
    Groups(FaceGroupError),
    /// No point can be placed against an operand: it is a sheet, or one of its
    /// faces could not be measured.
    Operand(PointInSolidError),
    /// This point of `face` could not be placed against the other operand.
    NotPlaced {
        face: EntityRef,
        at: Point3,
        error: PointInSolidError,
    },
    /// This point of `face` is on the other operand's boundary: on the face, the
    /// edge or the vertex `on`.
    OnOther {
        face: EntityRef,
        at: Point3,
        on: EntityRef,
    },
    /// Of these two points of one group one is inside the other operand and one
    /// is outside, so the boundary of that comes through the group with no arc.
    Disagree {
        faces: [EntityRef; 2],
        at: [Point3; 2],
    },
    /// The groups on both sides of an arc on this face are on one side of the
    /// other operand, whose boundary comes through the face there.
    SameSide { face: EntityRef, side: Side },
}

pub(crate) fn choice(_operation: Operation, _operand: Operand, _side: Side) -> Choice {
    Choice::Drop
}

pub(crate) fn choose_groups(
    _operation: Operation,
    _operands: [&Body; 2],
    _splits: [&SplitFaces; 2],
    _tolerance: Tolerance,
) -> Result<[Vec<ChosenGroup>; 2], ChooseError> {
    Ok([Vec::new(), Vec::new()])
}

pub(super) fn placed_groups(
    _split: &SplitFaces,
    _other: &Body,
    _tolerance: Tolerance,
) -> Result<Vec<(FaceGroup, Side)>, ChooseError> {
    Ok(Vec::new())
}
