//! Intersections of curves and surfaces, and the booleans built on them.
//!
//! The types a boolean takes and returns live in `kernel`, which owns whole
//! bodies. The mathematics of intersecting two shapes, without a body, lives
//! here: [`intersect_surfaces`] intersects two surfaces and returns a
//! [`SurfaceIntersection`], and [`intersect_curve_surface`] intersects a curve
//! with a surface and returns a [`CurveSurfaceIntersection`].

mod curve_surface;
mod error;
mod pcurve;
mod result;
mod surfaces;

pub use curve_surface::{CurveSurfaceIntersection, CurveSurfacePoint, intersect_curve_surface};
pub use error::IntersectError;
pub use surfaces::intersect_surfaces;

pub use result::{
    Contact, CurveParameter, Facing, IntersectionCurve, IntersectionPoint, PointKind,
    SurfaceIntersection,
};
