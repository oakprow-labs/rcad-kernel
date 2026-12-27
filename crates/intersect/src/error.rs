//! Why an intersection could not be computed.

use geometry::{GeometryError, Point3};
use std::error::Error;
use std::fmt;

/// Why an intersection function gave no answer.
///
/// Not an answer such as "no intersection": that is a value of the result.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum IntersectError {
    /// The curve, or the pair of curves, is not of a kind the function is
    /// solved for.
    UnsupportedCurve,
    /// A curve that is to lie in a surface does not: it is the tolerance or
    /// more from it somewhere.
    #[non_exhaustive]
    CurveNotOnSurface {},
    /// The surface is not of a kind the function is solved for, or the two
    /// surfaces do not lie in a way it is solved for.
    UnsupportedSurface,
    /// The two surfaces touch, or nearly do, so that which curves they meet in
    /// is not decided: it could be none or a small loop, or one curve that
    /// crosses itself, two, or a loop that almost does.
    ///
    /// `point` is where, in model space: halfway
    /// between the two where they are nearest to a touch. It is that of the
    /// whole surfaces, and can be outside the patches.
    #[non_exhaustive]
    SingularIntersection { point: Point3 },
    /// The search for the points stopped without an answer: it used up its
    /// steps, or the curve moves by the tolerance or more between two
    /// neighbouring `f64` parameters, so that none is found near enough to a
    /// crossing. More steps would not help in the second case.
    #[non_exhaustive]
    BudgetExceeded {},
    /// A curve or a p-curve of the result cannot be had within the tolerance.
    #[non_exhaustive]
    ToleranceNotMet {},
    /// Evaluating a curve or a surface failed.
    Geometry(GeometryError),
}

impl fmt::Display for IntersectError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnsupportedCurve => {
                write!(f, "this curve, or this pair of curves, is not supported")
            }
            Self::CurveNotOnSurface {} => write!(f, "a curve does not lie in the surface"),
            Self::UnsupportedSurface => write!(f, "this surface is not supported"),
            Self::SingularIntersection { point } => write!(
                f,
                "the surfaces touch near ({}, {}, {})",
                point.x, point.y, point.z
            ),
            Self::BudgetExceeded {} => {
                write!(f, "no answer within the step budget or parameter precision")
            }
            Self::ToleranceNotMet {} => write!(f, "no curve within the tolerance"),
            Self::Geometry(error) => write!(f, "geometry failed: {error}"),
        }
    }
}

impl Error for IntersectError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match self {
            Self::Geometry(error) => Some(error),
            _ => None,
        }
    }
}

impl From<GeometryError> for IntersectError {
    fn from(error: GeometryError) -> Self {
        Self::Geometry(error)
    }
}
