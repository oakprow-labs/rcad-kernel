//! Intersections of curves and surfaces, and the booleans built on them.
//!
//! The types a boolean takes and returns live in `kernel`, which owns whole
//! bodies. The mathematics of intersecting two shapes, without a body, lives
//! here: [`SurfaceIntersection`] is what intersecting two surfaces returns,
//! [`CurveSurfaceIntersection`] what intersecting a curve with a surface does,
//! and [`CurveCurveIntersection`] what intersecting two curves of one surface
//! does.

mod curve_curve;
mod curve_surface;
mod error;
mod result;

pub use curve_curve::{
    CurveCurveIntersection, CurveCurvePoint, CurveOverlap, intersect_curve_curve,
};
pub use curve_surface::{CurveSurfaceIntersection, CurveSurfacePoint, intersect_curve_surface};
pub use error::IntersectError;

pub use result::{
    Contact, CurveParameter, Facing, IntersectionCurve, IntersectionPoint, PointKind,
    SurfaceIntersection,
};
