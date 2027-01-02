//! The types of a boolean operation: what is asked, what comes back, and why
//! a call fails.
//!
//! A boolean takes both operands by value. When it fails, it hands them back
//! inside its [`BooleanError`], unchanged, so that the caller never loses a
//! model to a refusal.

use crate::assemble::AssembleError;
use crate::check::name;
use crate::face_groups::FaceGroupError;
use crate::face_groups::choose::ChooseError;
use crate::locate::LocateError;
use crate::locate_solid::PointInSolidError;
use crate::new_arcs::NewArcError;
use crate::new_vertices::NewVertexError;
use crate::report::{EntityRef, Report};
use crate::split_edges::SplitError;
use crate::split_faces::SplitFaceError;
use crate::{Inventory, ReportError};
use numeric::Tolerance;
use run::{Failure, RunError};
use std::fmt;
use topology::{Body, GeometricError, MeasureError, TopologyError};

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
#[derive(Debug, Clone, PartialEq)]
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
    /// The operands take their IDs from unrelated sources, and the numbers
    /// clash. Give every body of a model a clone of one
    /// [`IdSource`](topology::IdSource).
    #[non_exhaustive]
    UnrelatedIdSources {},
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
    /// Two faces on one surface overlap. No call gives this yet: flat faces
    /// and cylinder walls that overlap are answered. Lifted by P5-59 and
    /// P5-70.
    #[non_exhaustive]
    CoincidentFaces { first: EntityRef, second: EntityRef },
    /// An edge lies in a face of the other operand: faces overlap there, or the
    /// edge is curved and not a circle or ellipse in a flat face, or the two
    /// cross along it in a way that is not solved.
    /// Flat faces on one another are answered, and so are walls of one
    /// cylinder, as a plug in a hole or two drums that overlap. A circle or
    /// ellipse edge in a cylinder's wall, or along an edge of the other body,
    /// is refused, but for a circle in a wall that is one cylinder with a wall
    /// beside the circle, and a circle along a circle edge where the two are
    /// one circle and the walls leave it in opposite directions or are such
    /// walls.
    /// Bodies that only touch along a straight edge are answered, and so are
    /// bodies that cross along a straight edge of one that is inside a face of
    /// the other or on an edge of it. Where a face at the contact is curved,
    /// the edge must run along that face, or the two edges along each other,
    /// within the angular tolerance: one that leans by more is refused. So are
    /// two edges that part by the tolerance or more before the end of the
    /// stretch.
    #[non_exhaustive]
    EdgeOnFace { edge: EntityRef, face: EntityRef },
    /// Two faces, or an edge of one operand and a face of the other, touch
    /// without crossing. Planes and walls that touch along a line are answered
    /// where it is inside both faces, or where a straight seam or edge stands for
    /// it. Lifted by P5-41, P5-59 and P5-69.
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
    /// Where these two meet is not solved yet, or not within the tolerance.
    /// `first` is of the first operand; each is a face or an edge.
    #[non_exhaustive]
    UnsupportedPair { first: EntityRef, second: EntityRef },
    /// The kernel could not make a result that it can vouch for. `at` names the
    /// operand entities concerned where they are known, and can be empty.
    #[non_exhaustive]
    Unsolved { at: Vec<EntityRef> },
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
            Self::UnrelatedIdSources {} => f.write_str(
                "the operands take their IDs from unrelated sources, and the numbers clash",
            ),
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
            Self::UnsupportedPair { first, second } => write!(
                f,
                "{} and {} meet in a way that is not solved",
                name(first),
                name(second)
            ),
            Self::Unsolved { at } => {
                f.write_str("the kernel could not make a result that it can vouch for")?;
                if at.is_empty() {
                    Ok(())
                } else {
                    write!(f, ", at {}", names(at))
                }
            }
        }
    }
}

/// A boolean that failed: why, and both operands, unchanged.
///
/// The operands always come back with the same entities, IDs and geometry, on
/// every failure path, `InvalidOperand` included. The code that makes a boolean
/// works on a copy, or changes nothing until its checks have passed. Only the
/// counter of their [`IdSource`](topology::IdSource) may have moved on. The
/// operands are boxed: two bodies are too large for a `Result`'s error to hold
/// inline.
///
/// [`source`](std::error::Error::source), where there is one, is what the step
/// that failed said. It is for logs: its type and text are not API.
#[non_exhaustive]
pub struct BooleanError {
    fault: BooleanFault,
    operands: Box<(Body, Body)>,
    failure: Option<Box<Failure>>,
}

impl BooleanError {
    pub(crate) fn new(fault: BooleanFault, first: Body, second: Body) -> Self {
        Self {
            fault,
            operands: Box::new((first, second)),
            failure: None,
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

impl std::error::Error for BooleanError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        self.failure.as_deref().map(|failure| failure as _)
    }
}

pub(crate) fn counts(body: &Body) -> String {
    format!(
        "{} vertices, {} edges, {} faces",
        body.vertices().len(),
        body.edges().len(),
        body.faces().len()
    )
}

/// The boolean `operation` of two solids.
///
/// `first` is the target and `second` the tool: a subtraction is `first` minus
/// `second`. Nothing else is told but the tolerance, in `options`.
///
/// # Result
///
/// On `Ok` the body has passed
/// [`validate_geometry`](Body::validate_geometry) at `options.tolerance()`.
/// That check does not find faces or shells that cross each other, so it is no
/// proof that the body is right.
///
/// - An empty result is `Ok`, with a body that has no shells.
/// - Separate pieces are one body with several shells.
/// - A result with a cavity is refused for now, with
///   [`VoidResult`](BooleanFault::VoidResult).
/// - A tool that misses the target of a subtraction is `Ok`: the target is as
///   it was, and the report marks every entity of the tool removed.
///
/// # Tolerance
///
/// It is the one value in `options`, by default 1e-5 linear and 1e-11 angular.
/// The kernel never tries again with a looser one. A fitted edge of the result
/// may store a larger tolerance. Features within 100 tolerances of each other
/// may be refused, but not every such near miss is.
///
/// # Not supported yet
///
/// Flat faces of the two may lie on one another, as where one box stands on
/// another or two are flush. A tool that only stands on the target of a
/// subtraction leaves no mark on its faces. Where both solids are on one side,
/// the overlap is a face with a new ID and both faces as parents. An edge of
/// the second body that ends up inside a face of the first is a piece of it
/// with a new ID, and its ends are new vertices, so for them the order of the
/// operands changes IDs.
///
/// Circle edges of the two that are one circle may run along one another where
/// the walls leave them in opposite directions, as where a drum stands on a drum
/// of its own radius: the stretch they share is one edge of the result.
///
/// Walls on one cylinder may lie on one another: with one solid on each side,
/// as a plug in a hole or a collar on a shaft, or with both on one side, as two
/// drums that overlap. There a union and an intersection keep the first body's
/// wall and a subtraction neither. A seam of the second body inside a wall of
/// the first is not drawn, so IDs and counts can depend on the order of the
/// operands.
///
/// These are a typed error: an edge in a face but for the cases that
/// [`EdgeOnFace`](BooleanFault::EdgeOnFace) says are answered, tangent contact
/// but for the cases that
/// [`TangentContact`](BooleanFault::TangentContact) says are answered,
/// equal cylinders that cross, a sheet, a cavity, and any face that is on
/// neither a plane nor a cylinder, even one far from the other body.
/// Nor is an edge on a curve type of the caller's own: a call with one may be
/// refused. A later version may give a body for the same call. Which fault a
/// case gives, and the order of the checks, are not promised.
///
/// # Operands
///
/// Both are taken by value and used up when the call succeeds. To keep one,
/// copy it first with [`Body::duplicate`], and take its
/// [`Inventory`](crate::Inventory) first to run
/// [`Report::check`](crate::Report::check) afterwards. On `Err` both come back
/// through [`BooleanError::into_operands`] with the same entities, IDs and
/// geometry. The ID counter that they share may have moved on, so the `last_id`
/// of a saved record can differ. A panic is outside this promise.
///
/// Give every body of a model a clone of one
/// [`IdSource`](topology::IdSource): other bodies may be refused. Handles, the
/// order of entities and the texts of messages are not promised.
///
/// # Errors
///
/// [`BooleanError`], with the [`BooleanFault`] and both operands.
#[doc(alias = "unite")]
#[doc(alias = "subtract")]
#[doc(alias = "intersect")]
pub fn boolean(
    first: Body,
    second: Body,
    operation: Operation,
    options: BooleanOptions,
) -> Result<BooleanResult, BooleanError> {
    run::run(operation, first, second, options).map_err(public_error)
}

fn public_error(error: RunError) -> BooleanError {
    match error {
        RunError::Refused(error) => error,
        RunError::Failed { failure, operands } => BooleanError {
            fault: public_fault(&failure, [&operands.0, &operands.1]),
            operands,
            failure: Some(failure),
        },
    }
}

/// What a failure says to the caller.
enum Told {
    Fault(BooleanFault),
    /// Where the two meet is not solved.
    Pair(EntityRef, EntityRef),
    /// The numbers of unrelated ID sources clash.
    Unrelated,
    /// No more than that there is no result, at these.
    At(Vec<EntityRef>),
}

/// The fault that stands for `failure`. Of the entities that it names, only
/// those of the operands are told.
fn public_fault(failure: &Failure, operands: [&Body; 2]) -> BooleanFault {
    match told(failure) {
        Told::Fault(fault) => fault,
        Told::Pair(first, second) => BooleanFault::UnsupportedPair { first, second },
        Told::Unrelated => BooleanFault::InvalidOperand {
            cause: InvalidOperandCause::UnrelatedIdSources {},
        },
        Told::At(mut at) => {
            let of = operands.map(Inventory::of);
            at.retain(|&entity| of.iter().any(|of| of.contains(entity)));
            BooleanFault::Unsolved { at }
        }
    }
}

// Every match below names each variant of the crate's own errors, so that a new
// one has to be given its row.
fn told(failure: &Failure) -> Told {
    match failure {
        Failure::NewVertices(error) => of_new_vertices(error),
        Failure::NewArcs(error) => of_new_arcs(error),
        Failure::SplitEdges(error) => of_split_edges(error),
        Failure::SplitFaces(error) => of_split_faces(error),
        Failure::Choose(error) => of_choose(error),
        Failure::Assemble(error) => of_assemble(error),
        // Its handles are of a result that is dropped.
        Failure::Invalid(_) => nowhere(),
        Failure::Undecided(error) => match error {
            MeasureError::Topology(error) => of_topology(error),
            // `MeasureError` is another crate's, and may grow.
            _ => nowhere(),
        },
    }
}

fn of_new_vertices(error: &NewVertexError) -> Told {
    match error {
        NewVertexError::Fault(fault) => Told::Fault(fault.clone()),
        NewVertexError::UnsupportedPair {
            first,
            second,
            error: _,
        } => Told::Pair(*first, *second),
        NewVertexError::Topology(error) => of_topology(error),
        NewVertexError::Locate(error) => of_locate(error),
        NewVertexError::Intersect(_) | NewVertexError::Geometry(_) => nowhere(),
    }
}

fn of_new_arcs(error: &NewArcError) -> Told {
    match error {
        NewArcError::Fault(fault) => Told::Fault(fault.clone()),
        NewArcError::UnsupportedPair {
            first,
            second,
            error: _,
        } => Told::Pair(*first, *second),
        NewArcError::EndWithoutVertex { first, second, .. }
        | NewArcError::MidpointOnBoundary { first, second, .. } => Told::At(vec![*first, *second]),
        NewArcError::Topology(error) => of_topology(error),
        NewArcError::Locate(error) => of_locate(error),
        NewArcError::OddVertex { .. } | NewArcError::Geometry(_) => nowhere(),
    }
}

fn of_split_edges(error: &SplitError) -> Told {
    match error {
        SplitError::OffEdge { edge }
        | SplitError::SecondVertex { edge }
        | SplitError::ThroughEnd { edge } => Told::At(vec![EntityRef::edge(*edge)]),
        SplitError::Topology(error) => of_topology(error),
        SplitError::Locate(error) => of_locate(error),
        SplitError::Geometry(_) => nowhere(),
    }
}

fn of_split_faces(error: &SplitFaceError) -> Told {
    match error {
        SplitFaceError::Fault(fault) => Told::Fault(fault.clone()),
        SplitFaceError::UnsupportedCurve { faces }
        | SplitFaceError::OffPatch { faces, .. }
        | SplitFaceError::ClosedAtCorner { faces, .. }
        | SplitFaceError::NoCorner { faces, .. }
        | SplitFaceError::EndsApart { faces }
        | SplitFaceError::LooseChain { faces }
        | SplitFaceError::SidesUnclear { faces } => Told::At(faces.to_vec()),
        SplitFaceError::FaceHasHoles { face } | SplitFaceError::NotOnBoundary { face } => {
            Told::At(vec![*face])
        }
        SplitFaceError::Topology(error) => of_topology(error),
        SplitFaceError::Locate(error) => of_locate(error),
        SplitFaceError::Geometry(_) | SplitFaceError::Nurbs(_) => nowhere(),
    }
}

fn of_choose(error: &ChooseError) -> Told {
    match error {
        ChooseError::Groups(error) => match error {
            FaceGroupError::Fault(fault) => Told::Fault(fault.clone()),
            FaceGroupError::OneSided { face } => Told::At(vec![*face]),
            FaceGroupError::NoInsidePoint { faces, .. } => Told::At(faces.clone()),
            FaceGroupError::Locate(error) => of_locate(error),
        },
        ChooseError::Operand(error) => of_point(error),
        ChooseError::NotPlaced { face, error, .. } => match of_point(error) {
            Told::At(mut at) => {
                at.retain(|named| named != face);
                at.insert(0, *face);
                Told::At(at)
            }
            told => told,
        },
        ChooseError::OnOther { face, on, .. } => Told::At(vec![*face, *on]),
        ChooseError::Disagree { faces, .. } => Told::At(faces.to_vec()),
        ChooseError::SameSide { face, .. } | ChooseError::Mislabelled { face, .. } => {
            Told::At(vec![*face])
        }
    }
}

fn of_assemble(error: &AssembleError) -> Told {
    match error {
        AssembleError::Fault(fault) => Told::Fault(fault.clone()),
        AssembleError::Unpaired { faces, .. } | AssembleError::Torn { faces } => {
            Told::At(faces.to_vec())
        }
        AssembleError::NoChoice { face } => Told::At(vec![*face]),
        AssembleError::History(error) => of_history(error),
        AssembleError::SharedNewId { .. } => Told::Unrelated,
        AssembleError::Locate(error) => of_locate(error),
    }
}

fn of_history(error: &ReportError) -> Told {
    match error {
        ReportError::SharedOperandId { .. } | ReportError::NewEntityReusesId { .. } => {
            Told::Unrelated
        }
        ReportError::MissingEntry { entity }
        | ReportError::EntryForUnknown { entity }
        | ReportError::NotAnOperand { entity }
        | ReportError::UnknownSource { entity, .. }
        | ReportError::WrongSourceKind { entity, .. }
        | ReportError::TooFewMerged { entity, .. }
        | ReportError::RequestOutOfRange { entity, .. }
        | ReportError::RemovedNotOperand { entity }
        | ReportError::MixedFates { entity, .. }
        | ReportError::NoFate { entity } => Told::At(vec![*entity]),
    }
}

fn nowhere() -> Told {
    Told::At(Vec::new())
}

fn of_topology(error: &TopologyError) -> Told {
    if matches!(error, TopologyError::IdNotFresh { .. }) {
        Told::Unrelated
    } else {
        nowhere()
    }
}

fn of_locate(error: &LocateError) -> Told {
    match error {
        LocateError::Topology(error) => of_topology(error),
        LocateError::NonFinitePoint
        | LocateError::Geometry(_)
        | LocateError::UnsupportedSurface
        | LocateError::UnsupportedCurve => nowhere(),
    }
}

fn of_point(error: &PointInSolidError) -> Told {
    match error {
        PointInSolidError::Locate(error) => of_locate(error),
        PointInSolidError::UnsupportedSurface(face) => Told::At(vec![*face]),
        PointInSolidError::NotASolid | PointInSolidError::BudgetExceeded => nowhere(),
    }
}

/// What a boolean made that is of neither operand, in its change report.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum BooleanRole {
    /// An edge where a face of one operand crosses a face of the other. It is
    /// made from these two.
    #[non_exhaustive]
    IntersectionEdge {},
    /// A vertex where the boundaries of both operands meet. It is made from what
    /// each has there: its vertex, else the edges through the point, else the
    /// face. On a closed intersection edge that no edge of an operand meets, it
    /// is made from the two faces.
    #[non_exhaustive]
    IntersectionVertex {},
}

/// The body a boolean made, with its change report.
#[non_exhaustive]
pub struct BooleanResult {
    body: Body,
    report: Report<BooleanRole>,
}

impl BooleanResult {
    pub(crate) fn new(body: Body, report: Report<BooleanRole>) -> Self {
        Self { body, report }
    }

    /// What became of each entity of the operands, and where each entity of the
    /// result came from.
    pub fn report(&self) -> &Report<BooleanRole> {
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

#[cfg(test)]
mod mapping_tests;
pub(crate) mod run;
#[cfg(test)]
mod tests;
