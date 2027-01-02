//! A boolean from two operands to a checked result (docs/plan.md P5-30).
//!
//! [`run`] takes the steps of P5-21 to P5-29 in turn, and [`checked`] gives
//! back nothing that has not passed every check.

use super::{
    BooleanError, BooleanFault, BooleanOptions, BooleanResult, BooleanRole, Operation, counts,
};
use crate::arc_edges::{arc_edges, contact_edges};
use crate::assemble::history::record_history;
use crate::assemble::{AssembleError, Assembled, assemble};
use crate::edge_contacts::{keep_off, part_nothing, touching_contacts};
use crate::face_groups::FaceGroupError;
use crate::face_groups::choose::{ChooseError, choose_groups};
use crate::new_arcs::{NewArcError, new_arcs};
use crate::new_vertices::{NewVertexError, first_touch};
use crate::split_edges::{SplitError, split_edges};
use crate::split_faces::{SplitFaceError, split_faces};
use crate::touch::Rules;
use crate::{Operand, Report, check_operands};
use numeric::Tolerance;
use std::fmt;
use topology::{Body, GeometricError, MeasureError};

/// A boolean that gave no result. Both operands come back as they were given.
pub(crate) enum RunError {
    /// The fault is one that the boolean reports.
    Refused(BooleanError),
    /// No step's fault names it: `boolean` says which fault stands for it.
    Failed {
        failure: Box<Failure>,
        operands: Box<(Body, Body)>,
    },
}

impl fmt::Debug for RunError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused(error) => error.fmt(f),
            Self::Failed { failure, operands } => write!(
                f,
                "Failed {{ failure: {failure:?}, first: {}, second: {} }}",
                counts(&operands.0),
                counts(&operands.1)
            ),
        }
    }
}

/// Why there is no result, without the operands.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Why {
    Fault(BooleanFault),
    Failed(Failure),
}

/// What no step's [`BooleanFault`] names: a step that could not do its work, or a
/// result that does not pass. Handles in these may be of bodies that are not
/// kept.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Failure {
    NewVertices(NewVertexError),
    NewArcs(NewArcError),
    SplitEdges(SplitError),
    /// Also the edges of the arcs, which have the same error.
    SplitFaces(SplitFaceError),
    Choose(ChooseError),
    Assemble(AssembleError),
    /// The result is not a sound body.
    Invalid(GeometricError),
    /// Which way out a shell of the result is cannot be told.
    Undecided(MeasureError),
}

/// For [`BooleanError`]'s source. The text is for logs.
impl fmt::Display for Failure {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::error::Error for Failure {}

/// A step's error is the boolean's fault where it holds one.
macro_rules! from_step {
    ($($error:ident => $failure:ident: $($fault:pat_param)|+ => $found:ident),* $(,)?) => {$(
        impl From<$error> for Why {
            fn from(e: $error) -> Self {
                match e {
                    $($fault)|+ => Self::Fault($found),
                    e => Self::Failed(Failure::$failure(e)),
                }
            }
        }
    )*};
}

from_step!(
    NewVertexError => NewVertices: NewVertexError::Fault(fault) => fault,
    NewArcError => NewArcs: NewArcError::Fault(fault) => fault,
    SplitFaceError => SplitFaces: SplitFaceError::Fault(fault) => fault,
    ChooseError => Choose: ChooseError::Groups(FaceGroupError::Fault(fault)) => fault,
    AssembleError => Assemble: AssembleError::Fault(fault) => fault,
);

impl From<SplitError> for Why {
    fn from(e: SplitError) -> Self {
        Self::Failed(Failure::SplitEdges(e))
    }
}

/// What a result that `validate_geometry` refuses is to the boolean. A shell that
/// is inside out is the wall of a cavity.
pub(crate) fn refusal(error: GeometricError) -> Why {
    match error {
        GeometricError::ShellInsideOut { .. } => Why::Fault(BooleanFault::VoidResult {}),
        GeometricError::ShellUndecided { error, .. } => Why::Failed(Failure::Undecided(error)),
        error => Why::Failed(Failure::Invalid(error)),
    }
}

/// The result that [`record_history`] tells of, if it passes
/// [`validate_geometry`](Body::validate_geometry) at `tolerance`. That runs
/// [`validate`](Body::validate) first, then compares the shapes, and only then
/// asks each shell for the sign of its volume, which means nothing for a body
/// that fails before. An empty body passes. `first` and `second` are only
/// handed back.
pub(crate) fn checked(
    (made, report): (Assembled, Report<BooleanRole>),
    first: Body,
    second: Body,
    tolerance: Tolerance,
) -> Result<BooleanResult, RunError> {
    match made.body.validate_geometry(tolerance) {
        Ok(()) => Ok(BooleanResult::new(made.body, report)),
        Err(error) => Err(gave_none(refusal(error), first, second, tolerance)),
    }
}

/// A call that takes up a touch gives a body, `NonManifoldResult` or
/// `VoidResult`. Whatever else stops it is of what is not solved yet beside the
/// line, and is told as the refusal of the touch.
fn gave_none(why: Why, first: Body, second: Body, tolerance: Tolerance) -> RunError {
    let why = match why {
        Why::Fault(BooleanFault::NonManifoldResult { .. } | BooleanFault::VoidResult {}) => why,
        why => first_touch(&first, &second, tolerance).map_or(why, Why::Fault),
    };
    match why {
        Why::Fault(fault) => RunError::Refused(BooleanError::new(fault, first, second)),
        Why::Failed(failure) => RunError::Failed {
            failure: Box::new(failure),
            operands: Box::new((first, second)),
        },
    }
}

/// The steps between the check of the operands and that of the result.
fn steps(
    operation: Operation,
    operands: [&Body; 2],
    rules: Rules,
) -> Result<(Assembled, Report<BooleanRole>), Why> {
    let tolerance = rules.tolerance;
    let [first, second] = operands;
    let (new, mut contacts) = touching_contacts(first, second, rules)?;
    let arcs = new_arcs(first, second, (&new, &contacts), rules)?;
    let mut arcs = arc_edges(first, second, &arcs, tolerance)?;
    let cuts = [
        split_edges(first, Operand::First, &new, tolerance)?,
        split_edges(second, Operand::Second, &new, tolerance)?,
    ];
    let cut = [&cuts[0], &cuts[1]];
    part_nothing(operation, &mut contacts);
    arcs.extend(contact_edges(operands, cut, &contacts, tolerance)?);
    let split = |cut, side| split_faces(cut, side, &arcs, &new, tolerance);
    let [mut a, mut b] = [
        split(&cuts[0], Operand::First)?,
        split(&cuts[1], Operand::Second)?,
    ];
    keep_off(operands, [&mut a, &mut b], &contacts, &new, tolerance)?;
    let splits = [&a, &b];
    let chosen = choose_groups(operation, operands, splits, tolerance)?;
    let chosen = [&chosen[0][..], &chosen[1][..]];
    let made = assemble(
        operands,
        splits,
        chosen,
        &arcs,
        (&new, &contacts),
        tolerance,
    )?;
    Ok(record_history(made, operands, splits, &arcs, &new)?)
}

/// The boolean `operation` of two bodies: [`check_operands`], the steps, and
/// [`checked`].
///
/// # Errors
///
/// [`RunError`], with both operands. They are only read, though the source of
/// their IDs may have given some out.
pub(crate) fn run(
    operation: Operation,
    first: Body,
    second: Body,
    options: BooleanOptions,
) -> Result<BooleanResult, RunError> {
    let tolerance = options.tolerance();
    let (first, second) = check_operands(first, second, options).map_err(RunError::Refused)?;
    let found = match steps(operation, [&first, &second], tolerance.into()) {
        Ok(made) => checked(made, first, second, tolerance),
        Err(why) => Err(gave_none(why, first, second, tolerance)),
    };
    match found {
        Err(RunError::Refused(error))
            if matches!(error.fault(), BooleanFault::TangentContact { .. }) =>
        {
            as_without_lines(operation, error, tolerance)
        }
        found => found,
    }
}

/// The lines that seams and edges stand for only add answers. Where a call is
/// refused as a touch with them, what it answers without them stands: a body,
/// `NonManifoldResult` or `VoidResult`.
fn as_without_lines(
    operation: Operation,
    refused: BooleanError,
    tolerance: Tolerance,
) -> Result<BooleanResult, RunError> {
    let fault = refused.fault().clone();
    let (first, second) = refused.into_operands();
    let rules = Rules {
        tolerance,
        lines: false,
    };
    let made = steps(operation, [&first, &second], rules).and_then(|made| {
        let sound = made.0.body.validate_geometry(tolerance);
        sound.map(|()| made).map_err(refusal)
    });
    let fault = match made {
        Ok((made, report)) => return Ok(BooleanResult::new(made.body, report)),
        Err(Why::Fault(
            found @ (BooleanFault::NonManifoldResult { .. } | BooleanFault::VoidResult {}),
        )) => found,
        Err(_) => fault,
    };
    Err(RunError::Refused(BooleanError::new(fault, first, second)))
}
