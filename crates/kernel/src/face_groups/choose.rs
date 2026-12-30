//! Which side of the other operand each group of faces is on, and which groups
//! a boolean keeps.

use super::{FaceGroup, FaceGroupError, InsidePoint, Pieces, face_groups};
use crate::edge_contacts::Lie;
use crate::locate_solid::{PointInSolid, PointInSolidError, Solid};
use crate::split_faces::SplitFaces;
use crate::{EntityRef, Operand, Operation};
use geometry::Point3;
use numeric::Tolerance;
use std::collections::{HashMap, HashSet};
use topology::{Body, TopologyError};

/// Which side of the other operand's boundary a group of faces is on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Side {
    /// In the space that the other operand's faces enclose.
    Inside,
    Outside,
    /// On a face of the other, with both solids on one side of the two.
    OnSame,
    /// On a face of the other, with one solid on each side of the two.
    OnOpposite,
}

impl From<Lie> for Side {
    fn from(lie: Lie) -> Self {
        match lie {
            Lie::Inside => Self::Inside,
            Lie::Outside => Self::Outside,
            Lie::On { same: true } => Self::OnSame,
            Lie::On { same: false } => Self::OnOpposite,
        }
    }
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
    /// The group of this face is on `side` of the other operand, and a contact
    /// that bounds it says that the face goes to `label` there.
    Mislabelled {
        face: EntityRef,
        label: Side,
        side: Side,
    },
}

impl From<FaceGroupError> for ChooseError {
    fn from(e: FaceGroupError) -> Self {
        Self::Groups(e)
    }
}

impl From<TopologyError> for ChooseError {
    fn from(e: TopologyError) -> Self {
        Self::Groups(e.into())
    }
}

/// What `operation` does with a group of faces of `operand` that is on `side` of
/// the other operand.
///
/// The boundary of a union is what each operand has outside the other, and that
/// of an intersection what each has inside. A subtraction is the intersection of
/// the first operand with the space outside the second. That space has the
/// second's faces too, but they face the other way.
///
/// Where faces of the two are on one another, one copy at most bounds the
/// result, and it is the first operand's: in a union and an intersection if both
/// solids are on one side of it, and in a subtraction if they are on two.
pub(crate) fn choice(operation: Operation, operand: Operand, side: Side) -> Choice {
    match (operation, operand, side) {
        (Operation::Union, _, Side::Outside)
        | (Operation::Intersection, _, Side::Inside)
        | (Operation::Subtraction, Operand::First, Side::Outside | Side::OnOpposite)
        | (Operation::Union | Operation::Intersection, Operand::First, Side::OnSame) => {
            Choice::Keep
        }
        (Operation::Subtraction, Operand::Second, Side::Inside) => Choice::TurnOver,
        (Operation::Union, _, Side::Inside)
        | (Operation::Intersection, _, Side::Outside)
        | (Operation::Subtraction, Operand::First, Side::Inside)
        | (Operation::Subtraction, Operand::Second, Side::Outside)
        | (_, _, Side::OnSame | Side::OnOpposite) => Choice::Drop,
    }
}

/// The groups of faces of each operand, as [`face_groups`] has them, each with
/// what `operation` does with it. `operands` are the two bodies before they were
/// split, and `splits` the same two, in the same order, after.
///
/// Both must pass [`check_operands`](crate::check_operands). Turned inside out,
/// they are not refused here: the choice is the same, and what is kept is
/// inside out too.
///
/// Both points of a group are placed against the other operand, as
/// [`locate_in_solid`](crate::locate_solid::locate_in_solid) does it. One that is
/// strictly closer than the tolerance (`<`) to its boundary is on it, which is an
/// error unless it is on a face that the split operand lists as on the point's
/// own. The two must agree, in a subtraction only on what is done with them.
/// As a second check the groups on the two sides of an arc must not be on one
/// side, unless faces are on one another there, and each group must be where
/// the labels of its arcs say, again in a subtraction only as to the choice.
///
/// # Errors
///
/// [`ChooseError`]. Nothing is chosen unless every group is placed. Faces of the
/// two operands on one surface that lie on each other and are not listed are
/// only noticed here if a point is there;
/// [`touching_contacts`](crate::edge_contacts::touching_contacts) refuses them
/// before.
pub(crate) fn choose_groups(
    operation: Operation,
    operands: [&Body; 2],
    splits: [&SplitFaces; 2],
    tolerance: Tolerance,
) -> Result<[Vec<ChosenGroup>; 2], ChooseError> {
    let chosen = |operand, split, other| -> Result<_, ChooseError> {
        let alike = |one, two| match operation {
            Operation::Subtraction => {
                choice(operation, operand, one) == choice(operation, operand, two)
            }
            Operation::Union | Operation::Intersection => one == two,
        };
        let placed = groups_alike(split, other, tolerance, alike)?;
        let chosen = placed.into_iter().map(|(group, side)| ChosenGroup {
            group,
            side,
            choice: choice(operation, operand, side),
        });
        Ok(chosen.collect())
    };
    Ok([
        chosen(Operand::First, splits[0], operands[1])?,
        chosen(Operand::Second, splits[1], operands[0])?,
    ])
}

/// The groups of faces of `split`, each with the side of `other` that it is on.
#[cfg(test)]
pub(super) fn placed_groups(
    split: &SplitFaces,
    other: &Body,
    tolerance: Tolerance,
) -> Result<Vec<(FaceGroup, Side)>, ChooseError> {
    groups_alike(split, other, tolerance, |one, two| one == two)
}

/// [`placed_groups`], with `alike` saying which sides need not be told apart.
fn groups_alike(
    split: &SplitFaces,
    other: &Body,
    tolerance: Tolerance,
    alike: impl Fn(Side, Side) -> bool,
) -> Result<Vec<(FaceGroup, Side)>, ChooseError> {
    let solid = Solid::new(other, tolerance).map_err(ChooseError::Operand)?;
    let pieces = Pieces::of(split)?;
    let mut placed = Vec::new();
    for group in face_groups(split, tolerance)? {
        let [one, two] = group.inside;
        let side = side_of(&pieces, one, solid.as_ref(), split)?;
        if !alike(side_of(&pieces, two, solid.as_ref(), split)?, side) {
            return Err(ChooseError::Disagree {
                faces: [pieces.name(one.face)?, pieces.name(two.face)?],
                at: [one.at, two.at],
            });
        }
        placed.push((group, side));
    }
    let mut sides = HashMap::new();
    for (group, side) in &placed {
        sides.extend(group.faces.iter().map(|&face| (face, *side)));
    }
    let overlapped: HashSet<_> = split
        .labels
        .iter()
        .filter(|(_, label)| label.iter().any(|lie| matches!(lie, Lie::On { .. })))
        .map(|&(arc, _)| arc)
        .collect();
    for &arc in &split.arcs {
        let [face, beyond] = pieces.beside(arc)?;
        if let (Some(&side), Some(&other)) = (sides.get(&face), sides.get(&beyond))
            && side == other
            && !overlapped.contains(&arc)
        {
            let face = pieces.name(face)?;
            return Err(ChooseError::SameSide { face, side });
        }
    }
    for &(arc, label) in &split.labels {
        for (face, lie) in pieces.beside(arc)?.into_iter().zip(label) {
            let label = Side::from(lie);
            if let Some(&side) = sides.get(&face)
                && !alike(label, side)
            {
                let face = pieces.name(face)?;
                return Err(ChooseError::Mislabelled { face, label, side });
            }
        }
    }
    Ok(placed)
}

/// The side of `other` that a point is on; a body with no faces is `None`.
fn side_of(
    pieces: &Pieces,
    InsidePoint { face, at }: InsidePoint,
    other: Option<&Solid>,
    split: &SplitFaces,
) -> Result<Side, ChooseError> {
    let Some(other) = other else {
        return Ok(Side::Outside);
    };
    let place = match other.locate(at) {
        Ok(place) => place,
        Err(error) => {
            let face = pieces.name(face)?;
            return Err(ChooseError::NotPlaced { face, at, error });
        }
    };
    let on = match place {
        PointInSolid::Inside => return Ok(Side::Inside),
        PointInSolid::Outside => return Ok(Side::Outside),
        PointInSolid::OnFace(on) => {
            let id = other.body.faces().id(on)?;
            if let Some(&same) = split.overlaps.get(&[pieces.name(face)?.id, id]) {
                return Ok(Side::from(Lie::On { same }));
            }
            EntityRef::face(id)
        }
        PointInSolid::OnEdge(on) => EntityRef::edge(other.body.edges().id(on)?),
        PointInSolid::OnVertex(on) => EntityRef::vertex(other.body.vertices().id(on)?),
    };
    let face = pieces.name(face)?;
    Err(ChooseError::OnOther { face, at, on })
}
