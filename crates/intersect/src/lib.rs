//! Intersections of curves and surfaces, and the booleans built on them.
//!
//! The types a boolean takes and returns live in `kernel`, which owns whole
//! bodies. The mathematics of intersecting two shapes, without a body, lives
//! here: [`SurfaceIntersection`] is what intersecting two surfaces returns,
//! and [`CurveSurfaceIntersection`] what intersecting a curve with a surface
//! does.

mod curve_surface;
mod error;
#[cfg_attr(
    not(test),
    expect(dead_code, reason = "its first callers are tasks P5-13 to P5-15")
)]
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
