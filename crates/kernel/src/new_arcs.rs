//! The new arcs of a boolean: the pieces of the curves where a face of one body
//! meets a face of the other, cut at the new vertices.

use crate::locate::widened;
use crate::new_vertices::NewVertex;
use crate::{BooleanFault, LocateError, Operand, PointInFace, locate_in_face};
use geometry::{GeometryError, Point3};
use intersect::{IntersectError, IntersectionCurve};
use numeric::Tolerance;
use topology::{Body, Face, Handle};

/// A piece of the curve of two faces that is inside both.
#[derive(Debug, Clone)]
pub(crate) struct NewArc {
    pub(crate) faces: [Handle<Face>; 2],
    pub(crate) curve: IntersectionCurve,
    pub(crate) from: f64,
    pub(crate) to: f64,
    pub(crate) ends: Option<[usize; 2]>,
    pub(crate) tolerance: Option<f64>,
}

impl NewArc {
    pub(crate) fn point(&self, t: f64) -> Result<Point3, GeometryError> {
        self.curve.curve.evaluate(t)
    }
}

/// Why the new arcs were not made.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum NewArcError {
    Fault(BooleanFault),
    UnsupportedPair { error: IntersectError },
    EndWithoutVertex {},
    Locate(LocateError),
}

fn judged(_first: PointInFace, _second: PointInFace) -> Option<bool> {
    None
}

pub(crate) fn new_arcs(
    _first: &Body,
    _second: &Body,
    _vertices: &[NewVertex],
    _tolerance: Tolerance,
) -> Result<Vec<NewArc>, NewArcError> {
    Ok(Vec::new())
}

#[cfg(test)]
mod tests;
