//! The edges that the new arcs of a boolean become: each arc with one curve and
//! a p-curve on each of its two faces, on exactly the range of the arc.

use crate::EntityRef;
use crate::new_arcs::NewArc;
use crate::split_faces::SplitFaceError;
use geometry::{
    Circle, Circle2, Curve, Curve2, Cylinder, Ellipse, Ellipse2, Line2, ParameterRange, Point2,
    Point3, Surface,
};
use intersect::IntersectionCurve;
use numeric::{Tolerance, coincident};
use nurbs::NurbsCurve2;
use std::f64::consts::TAU;
use std::sync::Arc;
use topology::{Body, Face, Handle};

type SharedCurve = Arc<dyn Curve + Send + Sync>;
type SharedPcurve = Arc<dyn Curve2 + Send + Sync>;

/// How near the end of a closed curve's domain an arc that begins or ends there
/// is taken to do so exactly, in units of the rounding of that end (`<=`).
const AT_END: f64 = 64.0;

/// How far a closed curve that is run past its end may be from a full turn
/// long, in radians (`<=`).
const TURN_SLACK: f64 = 1e-12;

/// How often an end that a part of a spline rounds past a domain is moved.
const ROUNDINGS: usize = 8;

/// An arc as an edge. It is one object, for the pieces of both bodies.
#[derive(Clone)]
pub(crate) struct ArcEdge {
    /// A face of the first body and a face of the second, and their names.
    pub(crate) faces: [Handle<Face>; 2],
    pub(crate) names: [EntityRef; 2],
    /// The vertices where `curve` starts and ends, as [`NewArc::ends`].
    pub(crate) ends: Option<[usize; 2]>,
    pub(crate) curve: SharedCurve,
    /// On each face's surface and inside its domain at both ends, with the
    /// range of `curve`.
    pub(crate) pcurves: [SharedPcurve; 2],
    /// The tolerance that the edge must store, if it needs one.
    pub(crate) tolerance: Option<f64>,
}

/// The edges of `arcs`, in their order.
pub(crate) fn arc_edges(
    _first: &Body,
    _second: &Body,
    _arcs: &[NewArc],
    _tolerance: Tolerance,
) -> Result<Vec<ArcEdge>, SplitFaceError> {
    Ok(Vec::new())
}

fn across_end(
    _spline: &NurbsCurve2,
    _range: ParameterRange,
    _surface: &dyn Surface,
) -> Result<Option<(NurbsCurve2, f64)>, SplitFaceError> {
    Ok(None)
}

#[cfg(test)]
mod tests;
