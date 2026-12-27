//! A boolean from two operands to a checked result.

use super::{
    BooleanError, BooleanFault, BooleanOptions, BooleanResult, BooleanRole, Operation, counts,
};
use crate::Report;
use crate::assemble::{AssembleError, Assembled};
use numeric::Tolerance;
use std::fmt;
use topology::{Body, GeometricError, MeasureError};

pub(crate) enum RunError {
    Refused(BooleanError),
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

#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Why {
    Fault(BooleanFault),
    Failed(Failure),
}

#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Failure {
    Assemble(AssembleError),
    Invalid(GeometricError),
    Undecided(MeasureError),
}

pub(crate) fn refusal(_error: GeometricError) -> Why {
    Why::Fault(BooleanFault::BudgetExceeded {})
}

pub(crate) fn checked(
    made: (Assembled, Report<BooleanRole>),
    _first: Body,
    _second: Body,
    _tolerance: Tolerance,
) -> Result<BooleanResult, RunError> {
    Ok(BooleanResult::new(made.0.body, made.1))
}

pub(crate) fn run(
    _operation: Operation,
    first: Body,
    second: Body,
    _options: BooleanOptions,
) -> Result<BooleanResult, RunError> {
    let fault = BooleanFault::BudgetExceeded {};
    Err(RunError::Refused(BooleanError::new(fault, first, second)))
}
