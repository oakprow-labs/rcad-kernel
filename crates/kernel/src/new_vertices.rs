//! The new vertices of a boolean, where the edges of each body meet the faces
//! of the other. So far: joining the points that coincide.

mod merge;

use crate::{BooleanFault, LocateError};
use geometry::GeometryError;

/// Why the new vertices were not made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub(crate) enum NewVertexError {
    /// What the boolean reports.
    Fault(BooleanFault),
    Geometry(GeometryError),
    Locate(LocateError),
}

impl From<LocateError> for NewVertexError {
    fn from(e: LocateError) -> Self {
        Self::Locate(e)
    }
}

#[cfg(test)]
mod tests;
