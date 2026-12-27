//! The types of a boolean operation: what is asked, what comes back, and why
//! a call fails.
//!
//! A boolean takes both operands by value. When it fails, it hands them back
//! inside its [`BooleanError`], unchanged, so that the caller never loses a
//! model to a refusal.

use crate::check::name;
use crate::report::{EntityRef, Report};
use numeric::Tolerance;
use std::fmt;
use topology::{Body, GeometricError};

/// Which boolean to make.
///
/// `Intersection` is the boolean of two bodies, not the `intersect` crate.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Operation {
    /// Everything in either operand.
    Union,
    /// Only what is in both operands.
    Intersection,
    /// The first operand minus the second: what is in the first and outside
    /// the second.
    Subtraction,
}

/// One of the two operands of a boolean, in the order they were given.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Operand {
    /// The operand given first.
    First,
    /// The operand given second.
    Second,
}

impl fmt::Display for Operand {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::First => "first",
            Self::Second => "second",
        })
    }
}

/// What a boolean may be told. Today only the tolerance; made with
/// [`Default`] and the setters, so that adding an option breaks nobody.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct BooleanOptions {
    tolerance: Tolerance,
}

impl Default for BooleanOptions {
    /// The kernel's default tolerance: 1e-5 linear, 1e-11 angular.
    fn default() -> Self {
        Self {
            tolerance: Tolerance::default(),
        }
    }
}

impl BooleanOptions {
    /// The tolerance the operation works to.
    pub fn tolerance(&self) -> Tolerance {
        self.tolerance
    }

    /// These options with another tolerance.
    pub fn with_tolerance(mut self, tolerance: Tolerance) -> Self {
        self.tolerance = tolerance;
        self
    }
}

/// Why an operand was refused.
///
/// Entities named by a [`GeometricError`] are by handle, valid against the
/// operands that come back with the error.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum InvalidOperandCause {
    /// `validate()` or the geometric check failed.
    #[non_exhaustive]
    Invalid {
        operand: Operand,
        error: GeometricError,
    },
    /// A stored tolerance is over the growth limit.
    #[non_exhaustive]
    ToleranceOverLimit {
        operand: Operand,
        entity: EntityRef,
        stored: f64,
        limit: f64,
    },
    /// Both operands have an entity with this ID. It belongs to neither
    /// operand alone, so there is no `operand` field.
    #[non_exhaustive]
    SharedId { entity: EntityRef },
}

/// What went wrong in a boolean. Entities are named by stable ID, and only
/// those of the operands.
///
/// A variant that a later task lifts stays defined and is no longer returned;
/// removing one would break callers, and keeping one costs nothing. In a pair
/// named `first` and `second`, `first` is of the first operand. Matching on a
/// variant needs `..`, so that fields can be added.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum BooleanFault {
    /// An operand is not fit to work on. Stays: the caller may repair it, or
    /// copy it with new IDs.
    #[non_exhaustive]
    InvalidOperand { cause: InvalidOperandCause },
    /// The size of the two operands together is over `limit` tolerances;
    /// exactly the limit is accepted. Stays.
    #[non_exhaustive]
    ModelTooLarge { ratio: f64, limit: f64 },
    /// Two features that do not coincide are `distance` apart, which is not
    /// over `limit`: exactly the limit is refused. Partly lifted by P5-43.
    #[non_exhaustive]
    GuardBandViolation {
        first: EntityRef,
        second: EntityRef,
        distance: f64,
        limit: f64,
    },
    /// An operand is a sheet. Lifted by P5-49 and P5-50.
    #[non_exhaustive]
    SheetOperand { operand: Operand },
    /// An operand has a cavity. `face` is of the cavity's shell. Lifted by
    /// P5-48.
    #[non_exhaustive]
    VoidOperand { operand: Operand, face: EntityRef },
    /// The result would have a cavity. Lifted by P5-48.
    #[non_exhaustive]
    VoidResult {},
    /// A face is on neither a plane nor a cylinder. Lifted by P5-59, P5-68
    /// and P5-71.
    #[non_exhaustive]
    UnsupportedSurface { face: EntityRef },
    /// Two faces on one surface overlap. Lifted by P5-38, P5-39, P5-59 and
    /// P5-70.
    #[non_exhaustive]
    CoincidentFaces { first: EntityRef, second: EntityRef },
    /// An edge lies in a face of the other operand. Lifted by P5-37.
    #[non_exhaustive]
    EdgeOnFace { edge: EntityRef, face: EntityRef },
    /// Two faces, or an edge of one operand and a face of the other, touch
    /// without crossing. Lifted by P5-41, P5-59 and P5-69.
    #[non_exhaustive]
    TangentContact { first: EntityRef, second: EntityRef },
    /// Two branches of the intersection of two faces cross. Lifted by P5-42,
    /// P5-59 and P5-69.
    #[non_exhaustive]
    SingularIntersection { first: EntityRef, second: EntityRef },
    /// Vertices, or points where edges meet faces, chain within tolerance, but
    /// not all of them are within it of each other. `vertices` lists the
    /// vertices of the operands among them, or, where there is none, the edges
    /// and faces that the points are on. It is never empty. Stays.
    #[non_exhaustive]
    AmbiguousVertices { vertices: Vec<EntityRef> },
    /// A new entity from these operand entities (never none) would pass the
    /// growth limit.
    /// Stays; the limit is provisional.
    #[non_exhaustive]
    ToleranceExceeded { from: Vec<EntityRef> },
    /// Four kept sides meet at an edge, or two fans at a vertex. A non-goal.
    #[non_exhaustive]
    NonManifoldResult { at: Vec<EntityRef> },
    /// A stated step or retry count ran out. Stays: a hang over FFI is worse.
    #[non_exhaustive]
    BudgetExceeded {},
}

/// Entities as 'face 1', 'face 1 and edge 2', or 'a, b and c'.
fn names(entities: &[EntityRef]) -> String {
    match entities {
        [] => String::new(),
        [only] => name(only),
        [init @ .., last] => {
            let init: Vec<_> = init.iter().map(name).collect();
            format!("{} and {}", init.join(", "), name(last))
        }
    }
}

impl fmt::Display for InvalidOperandCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Invalid { operand, error } => {
                write!(f, "the {operand} operand is not valid: {error}")
            }
            Self::ToleranceOverLimit {
                operand,
                entity,
                stored,
                limit,
            } => write!(
                f,
                "the {operand} operand has {} with tolerance {stored}, over the limit {limit}",
                name(entity)
            ),
            Self::SharedId { entity } => {
                write!(f, "{} has the same ID in both operands", name(entity))
            }
        }
    }
}

/// One lower-case sentence per variant. The wording is not API: a caller
/// switches on the variant.
impl fmt::Display for BooleanFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidOperand { cause } => cause.fmt(f),
            Self::ModelTooLarge { ratio, limit } => write!(
                f,
                "the model is {ratio} tolerances across, over the limit of {limit}"
            ),
            Self::GuardBandViolation {
                first,
                second,
                distance,
                limit,
            } => write!(
                f,
                "{} and {} are {distance} apart, within the limit of {limit}",
                name(first),
                name(second)
            ),
            Self::SheetOperand { operand } => write!(f, "the {operand} operand is a sheet"),
            Self::VoidOperand { operand, face } => {
                write!(f, "the {operand} operand has a cavity, with {}", name(face))
            }
            Self::VoidResult {} => f.write_str("the result would have a cavity"),
            Self::UnsupportedSurface { face } => {
                write!(f, "{} is neither a plane nor a cylinder", name(face))
            }
            Self::CoincidentFaces { first, second } => write!(
                f,
                "{} and {} lie on one surface and overlap",
                name(first),
                name(second)
            ),
            Self::EdgeOnFace { edge, face } => {
                write!(f, "{} lies in {}", name(edge), name(face))
            }
            Self::TangentContact { first, second } => write!(
                f,
                "{} and {} touch without crossing",
                name(first),
                name(second)
            ),
            Self::SingularIntersection { first, second } => write!(
                f,
                "the intersection of {} and {} crosses itself",
                name(first),
                name(second)
            ),
            Self::AmbiguousVertices { vertices } => write!(
                f,
                "{} {} within tolerance in a chain",
                names(vertices),
                if vertices.len() == 1 { "is" } else { "are" }
            ),
            Self::ToleranceExceeded { from } => write!(
                f,
                "a new entity from {} would pass the tolerance limit",
                names(from)
            ),
            Self::NonManifoldResult { at } => {
                write!(f, "the result is not a manifold at {}", names(at))
            }
            Self::BudgetExceeded {} => f.write_str("the step or retry budget ran out"),
        }
    }
}

/// A boolean that failed: why, and both operands, unchanged.
///
/// The operands always come back exactly as given, on every failure path,
/// `InvalidOperand` included. The code that makes a boolean works on a copy,
/// or changes nothing until its checks have passed. The operands are boxed:
/// two bodies are too large for a `Result`'s error to hold inline.
#[non_exhaustive]
pub struct BooleanError {
    fault: BooleanFault,
    operands: Box<(Body, Body)>,
}

impl BooleanError {
    pub(crate) fn new(fault: BooleanFault, first: Body, second: Body) -> Self {
        Self {
            fault,
            operands: Box::new((first, second)),
        }
    }

    /// What went wrong.
    pub fn fault(&self) -> &BooleanFault {
        &self.fault
    }

    /// The first and second operand, as they were given.
    pub fn into_operands(self) -> (Body, Body) {
        *self.operands
    }
}

impl fmt::Display for BooleanError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.fault.fmt(f)
    }
}

impl fmt::Debug for BooleanError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "BooleanError {{ fault: {:?}, first: {}, second: {} }}",
            self.fault,
            counts(&self.operands.0),
            counts(&self.operands.1)
        )
    }
}

impl std::error::Error for BooleanError {}

pub(crate) fn counts(body: &Body) -> String {
    format!(
        "{} vertices, {} edges, {} faces",
        body.vertices().len(),
        body.edges().len(),
        body.faces().len()
    )
}

/// What a boolean made that is of neither operand, in its change report.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) enum BooleanRole {
    /// An edge where a face of the first operand and a face of the second cross.
    /// It is made from these two.
    IntersectionEdge,
    /// A vertex where the boundaries of both operands meet. It is made from what
    /// each has there: its vertex, else the edges through the point, else the face.
    /// On a closed intersection edge that no edge of an operand meets, it is made
    /// from the two faces.
    IntersectionVertex,
}

/// The body a boolean made, with its change report. The report has no public
/// accessor yet.
#[non_exhaustive]
pub struct BooleanResult {
    body: Body,
    report: Report<BooleanRole>,
}

impl BooleanResult {
    pub(crate) fn new(body: Body, report: Report<BooleanRole>) -> Self {
        Self { body, report }
    }

    /// Where everything in the result is from.
    #[cfg_attr(not(test), expect(dead_code))]
    pub(crate) fn report(&self) -> &Report<BooleanRole> {
        &self.report
    }

    /// The result.
    pub fn body(&self) -> &Body {
        &self.body
    }

    /// The result, by value.
    pub fn into_body(self) -> Body {
        self.body
    }
}

impl fmt::Debug for BooleanResult {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "BooleanResult {{ body: {} }}", counts(&self.body))
    }
}

// Only tests call this, until booleans are public.
#[cfg(test)]
mod mapping_tests;
#[cfg_attr(not(test), expect(dead_code))]
pub(crate) mod run;
#[cfg(test)]
mod tests;
