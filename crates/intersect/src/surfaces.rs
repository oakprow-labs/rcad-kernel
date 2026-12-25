//! What intersecting two surfaces computes.

use crate::{IntersectError, SurfaceIntersection};
use geometry::Surface;
use numeric::Tolerance;

/// Where `first` meets `second`.
pub fn intersect_surfaces(
    _first: &dyn Surface,
    _second: &dyn Surface,
    _tolerance: Tolerance,
) -> Result<SurfaceIntersection, IntersectError> {
    Err(IntersectError::UnsupportedSurface)
}
