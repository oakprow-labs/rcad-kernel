use crate::{Direction, ParameterFault, StopReason};
use geometry::{GeometryError, ParameterRange};
use nurbs::NurbsError;
use std::fmt;

/// Error returned by fallible operations in the `fit` crate.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum FitError {
    /// A fit tolerance was zero, negative, NaN or infinite.
    InvalidTolerance { distance: f64 },
    /// A parameterization exponent was outside `[0, 1]`, or NaN.
    InvalidExponent { exponent: f64 },
    /// Fewer than two points were given.
    TooFewPoints { count: usize },
    /// A point had a NaN or infinite coordinate.
    NonFinitePoint { index: usize },
    /// A point equalled the one before it.
    RepeatedPoint { index: usize },
    /// Distance `index` between neighbouring points was NaN or negative.
    InvalidDistance { index: usize },
    /// A parameter came out equal to the one before it although the points
    /// differ: the step was lost to rounding beside the total.
    CoincidentParameters { index: usize },
    /// A result was not finite although every input was.
    Overflow,
    /// A least-squares system had no columns or a zero bandwidth.
    InvalidShape { columns: usize, bandwidth: usize },
    /// A least-squares system's storage, `columns * bandwidth` values, is
    /// too large to size or to allocate.
    ShapeTooLarge { columns: usize, bandwidth: usize },
    /// A row was empty or wider than the bandwidth.
    InvalidRowWidth {
        row: usize,
        width: usize,
        bandwidth: usize,
    },
    /// A row reached past the last column.
    RowOutOfBounds {
        row: usize,
        first: usize,
        width: usize,
        columns: usize,
    },
    /// A row started at an earlier column than the row before it.
    RowsOutOfOrder {
        row: usize,
        first: usize,
        previous: usize,
    },
    /// A row's values or right-hand side held a NaN or infinity.
    NonFiniteRow { row: usize },
    /// The smallest `|R_ii|` over the largest was below
    /// [`RANK_RATIO_MIN`](crate::RANK_RATIO_MIN); `column` holds the
    /// smallest, the first of them if several tie.
    RankDeficient { ratio: f64, column: usize },
    /// A parameter was smaller than the one before it.
    ParametersNotSorted { index: usize },
    /// A parameter was outside the knot vector's domain, or NaN.
    ParameterOutOfDomain { index: usize, parameter: f64 },
    /// The Schoenberg-Whitney condition fails: basis function `basis` has no
    /// parameter of its own inside its support.
    SchoenbergWhitney { basis: usize },
    /// There was not one point for each parameter.
    PointCountMismatch { parameters: usize, points: usize },
    /// More derivatives were prescribed at one end than the degree allows.
    TooManyDerivatives { count: usize, max: usize },
    /// The two ends together fix more control points than there are.
    TooManyEndConditions { count: usize, max: usize },
    /// What is prescribed at the start had a NaN or infinite coordinate: the
    /// position for order 0, otherwise the derivative of that order.
    NonFiniteStart { order: usize },
    /// As [`NonFiniteStart`](Self::NonFiniteStart), at the end.
    NonFiniteEnd { order: usize },
    /// The knots or the curve could not be made.
    Nurbs(NurbsError),
    /// A parameter was NaN or infinite.
    NonFiniteParameter { index: usize },
    /// A parameter equalled the one before it.
    RepeatedParameter { index: usize },
    /// The points and end derivatives together were fewer than the degree
    /// plus one.
    TooFewConditions { count: usize, needed: usize },
    /// The points and end derivatives together were not as many as the
    /// knots' control points.
    ConditionCountMismatch { expected: usize, found: usize },
    /// The first or last parameter was not exactly the first or last knot.
    EndParameterMismatch { parameter: f64, knot: f64 },
    /// An interpolating curve missed row `index` by up to `residual` in some
    /// column, its rounding error included, more than the `limit` for that
    /// column: see
    /// [`interpolate_control_points`](crate::interpolate_control_points).
    NotInterpolated {
        index: usize,
        residual: f64,
        limit: f64,
    },
    /// The first and last parameter were equal, which leaves no domain.
    EmptyDomain { parameter: f64 },
    /// An approximation stopped for `reason` before every point was within
    /// `tolerance`. The last fit it made had `interior_knots` interior knots,
    /// and `achieved` is its largest residual.
    ToleranceNotMet {
        reason: StopReason,
        achieved: f64,
        tolerance: f64,
        interior_knots: usize,
    },
    /// No curves were given to approximate.
    NoCurves,
    /// The parameters of curve `curve` do not start and end exactly where
    /// those of the first curve do.
    DomainMismatch { curve: usize },
    /// A grid did not have one point for each pair of parameters.
    GridCountMismatch { expected: usize, found: usize },
    /// No line of the grid along `direction` has any length, so nothing gives
    /// that direction its parameters.
    CollapsedGrid { direction: Direction },
    /// The parameters of one direction of a grid were at fault.
    GridParameters {
        direction: Direction,
        fault: ParameterFault,
    },
    /// A surface approximation stopped for `reason` before every point was
    /// within `tolerance`. `direction` is the one whose next knot would not
    /// fit, for the reasons that are about one knot, and `None` for the
    /// others. `achieved` is the largest residual of the last fit made, which
    /// had the two counts of interior knots.
    SurfaceToleranceNotMet {
        reason: StopReason,
        direction: Option<Direction>,
        achieved: f64,
        tolerance: f64,
        u_interior_knots: usize,
        v_interior_knots: usize,
    },
    /// A curve, a p-curve or a surface could not be evaluated where it was
    /// needed. A p-curve that is outside the surface's domain there is one
    /// case.
    Geometry(GeometryError),
    /// No bound on the derivatives of a curve of this type is known. There is
    /// one for a `Line`, a `Circle`, an `Ellipse` and a `NurbsCurve`.
    UnsupportedCurve,
    /// No bound on the derivatives of a surface of this type is known. There
    /// is one for a `Plane`, a `Cylinder`, a `Cone`, a `Sphere`, a `Torus` and a
    /// `NurbsSurface`.
    UnsupportedSurface,
    /// The domain of a p-curve was not exactly that of its curve.
    PcurveDomainMismatch {
        curve: ParameterRange,
        pcurve: ParameterRange,
    },
    /// No map from a curve's parameter to `(u, v)` was given to fit a p-curve
    /// to, and there is none that is known for the surface. There is one for a
    /// `Plane`, a `Cylinder`, a `Cone`, a `Sphere` and a `Torus`.
    NoParameterMap,
    /// The fit of a p-curve stopped with a `bound` on its 3D error over the
    /// `tolerance`. It was fitted to `samples` samples, and more would have gone
    /// over the limit, or closer together than `f64`s are.
    PcurveBoundNotMet {
        bound: f64,
        tolerance: f64,
        samples: usize,
    },
}

impl From<NurbsError> for FitError {
    fn from(error: NurbsError) -> Self {
        Self::Nurbs(error)
    }
}

impl From<GeometryError> for FitError {
    fn from(error: GeometryError) -> Self {
        Self::Geometry(error)
    }
}

/// What an end prescribes at `order`, for a message.
fn write_not_finite(f: &mut fmt::Formatter<'_>, end: &str, order: usize) -> fmt::Result {
    match order {
        0 => write!(f, "the {end} position has a coordinate that is not finite"),
        _ => write!(
            f,
            "{end} derivative {order} has a coordinate that is not finite"
        ),
    }
}

impl fmt::Display for FitError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidTolerance { distance } => {
                write!(
                    f,
                    "fit tolerance {distance} is not a positive finite distance"
                )
            }
            Self::InvalidExponent { exponent } => {
                write!(f, "parameterization exponent {exponent} is not in [0, 1]")
            }
            Self::TooFewPoints { count } => {
                write!(f, "{count} points are too few; at least 2 are needed")
            }
            Self::NonFinitePoint { index } => {
                write!(f, "point {index} has a coordinate that is not finite")
            }
            Self::RepeatedPoint { index } => {
                write!(f, "point {index} equals the point before it")
            }
            Self::InvalidDistance { index } => {
                write!(f, "distance {index} is NaN or negative")
            }
            Self::CoincidentParameters { index } => write!(
                f,
                "parameter {index} equals the one before it: the step was lost to rounding"
            ),
            Self::Overflow => write!(f, "a result was not finite"),
            Self::InvalidShape { columns, bandwidth } => write!(
                f,
                "a system needs at least one column and a bandwidth of at least 1, \
                 not {columns} columns and bandwidth {bandwidth}"
            ),
            Self::ShapeTooLarge { columns, bandwidth } => write!(
                f,
                "a system of {columns} columns and bandwidth {bandwidth} is too large to store"
            ),
            Self::InvalidRowWidth {
                row,
                width,
                bandwidth,
            } => write!(f, "row {row} has {width} values; it needs 1 to {bandwidth}"),
            Self::RowOutOfBounds {
                row,
                first,
                width,
                columns,
            } => write!(
                f,
                "row {row} starts at column {first} with {width} values, past the last of {columns} columns"
            ),
            Self::RowsOutOfOrder {
                row,
                first,
                previous,
            } => write!(
                f,
                "row {row} starts at column {first}, before the previous row's {previous}"
            ),
            Self::NonFiniteRow { row } => write!(f, "row {row} holds a value that is not finite"),
            Self::RankDeficient { ratio, column } => write!(
                f,
                "the system is nearly singular: min |R_ii| / max |R_ii| is {ratio}, \
                 smallest at column {column}"
            ),
            Self::ParametersNotSorted { index } => {
                write!(f, "parameter {index} is smaller than the one before it")
            }
            Self::ParameterOutOfDomain { index, parameter } => write!(
                f,
                "parameter {index} is {parameter}, outside the knots' domain"
            ),
            Self::SchoenbergWhitney { basis } => write!(
                f,
                "basis function {basis} has no parameter of its own inside its support"
            ),
            Self::EmptyDomain { parameter } => write!(
                f,
                "the first and last parameter are both {parameter}, which leaves no domain"
            ),
            Self::ToleranceNotMet {
                reason,
                achieved,
                tolerance,
                interior_knots,
            } => write!(
                f,
                "with {interior_knots} interior knots the largest residual is {achieved}, \
                 over the tolerance {tolerance}: {reason}"
            ),
            Self::NoCurves => write!(f, "no curves were given"),
            Self::DomainMismatch { curve } => write!(
                f,
                "the parameters of curve {curve} do not start and end with those of the first"
            ),
            Self::GridCountMismatch { expected, found } => {
                write!(f, "the grid needs {expected} points, found {found}")
            }
            Self::CollapsedGrid { direction } => {
                write!(f, "no line of the grid along {direction} has any length")
            }
            Self::GridParameters { direction, fault } => {
                write!(f, "in the {direction} direction, {fault}")
            }
            Self::SurfaceToleranceNotMet {
                reason,
                direction,
                achieved,
                tolerance,
                u_interior_knots,
                v_interior_knots,
            } => {
                write!(
                    f,
                    "with {u_interior_knots} interior knots in u and {v_interior_knots} in v \
                     the largest residual is {achieved}, over the tolerance {tolerance}: "
                )?;
                if let Some(direction) = direction {
                    write!(f, "in the {direction} direction, ")?;
                }
                write!(f, "{reason}")
            }
            Self::PointCountMismatch { parameters, points } => {
                write!(f, "{parameters} parameters do not match {points} points")
            }
            Self::TooManyDerivatives { count, max } => write!(
                f,
                "{count} derivatives at one end are too many; at most {max} are allowed"
            ),
            Self::TooManyEndConditions { count, max } => write!(
                f,
                "the two ends fix {count} control points, but there are only {max}"
            ),
            Self::NonFiniteStart { order } => write_not_finite(f, "start", *order),
            Self::NonFiniteEnd { order } => write_not_finite(f, "end", *order),
            Self::Nurbs(error) => error.fmt(f),
            Self::NonFiniteParameter { index } => write!(f, "parameter {index} is not finite"),
            Self::RepeatedParameter { index } => {
                write!(f, "parameter {index} equals the one before it")
            }
            Self::TooFewConditions { count, needed } => write!(
                f,
                "{count} points and derivatives are too few; the degree needs {needed}"
            ),
            Self::ConditionCountMismatch { expected, found } => write!(
                f,
                "the knots need {expected} points and derivatives, found {found}"
            ),
            Self::EndParameterMismatch { parameter, knot } => write!(
                f,
                "the parameters must start and end where the knots do, \
                 but one end is at {parameter} and its knot at {knot}"
            ),
            Self::NotInterpolated {
                index,
                residual,
                limit,
            } => write!(
                f,
                "the curve misses row {index} by {residual}, more than {limit}"
            ),
            Self::Geometry(error) => error.fmt(f),
            Self::UnsupportedCurve => write!(
                f,
                "no bound on the derivatives of a curve of this type is known"
            ),
            Self::UnsupportedSurface => write!(
                f,
                "no bound on the derivatives of a surface of this type is known"
            ),
            Self::PcurveDomainMismatch { curve, pcurve } => write!(
                f,
                "the p-curve's domain [{}, {}] is not the curve's [{}, {}]",
                pcurve.start(),
                pcurve.end(),
                curve.start(),
                curve.end()
            ),
            Self::NoParameterMap => write!(
                f,
                "no map from the curve's parameter to (u, v) was given, and none is known \
                 for this surface"
            ),
            Self::PcurveBoundNotMet {
                bound,
                tolerance,
                samples,
            } => write!(
                f,
                "with {samples} samples the bound on the p-curve's 3D error is {bound}, \
                 over the tolerance {tolerance}"
            ),
        }
    }
}

impl std::error::Error for FitError {}
