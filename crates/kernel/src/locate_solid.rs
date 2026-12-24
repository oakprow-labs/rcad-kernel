//! Where a point is with respect to a solid: on one of its faces, or on which
//! side of them, by following a ray from the point and counting the faces it
//! crosses.

use crate::face_pairs::FacePairError;
use crate::{EntityRef, LocateError};
use geometry::{Curve, GeometryError, Line, Point3, Vector3};
use numeric::Tolerance;
use topology::{Body, Edge, Face, Handle, TopologyError, Vertex};

/// Where a point is with respect to a solid.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum PointInSolid {
    Inside,
    Outside,
    OnFace(Handle<Face>),
    OnEdge(Handle<Edge>),
    OnVertex(Handle<Vertex>),
}

/// Why a point could not be placed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum PointInSolidError {
    /// The body is a sheet, which has no inside.
    NotASolid,
    /// The face is on a surface that no ray can be judged with.
    UnsupportedSurface(EntityRef),
    /// Every ray of the list was in doubt.
    BudgetExceeded,
    /// A face or an edge could not be measured from a point.
    Locate(LocateError),
}

impl From<LocateError> for PointInSolidError {
    fn from(e: LocateError) -> Self {
        Self::Locate(e)
    }
}

impl From<TopologyError> for PointInSolidError {
    fn from(e: TopologyError) -> Self {
        Self::Locate(e.into())
    }
}

impl From<GeometryError> for PointInSolidError {
    fn from(e: GeometryError) -> Self {
        Self::Locate(e.into())
    }
}

impl From<FacePairError> for PointInSolidError {
    fn from(e: FacePairError) -> Self {
        match e {
            FacePairError::UnsupportedSurface(face) => Self::UnsupportedSurface(face),
            FacePairError::Topology(e) => e.into(),
            FacePairError::Geometry(e) => e.into(),
        }
    }
}

const DIRECTIONS: [[f64; 3]; 24] = [[1.0, 0.0, 0.0]; 24];

pub(crate) fn locate_in_solid(
    body: &Body,
    point: Point3,
    tolerance: Tolerance,
) -> Result<PointInSolid, PointInSolidError> {
    let solid = Solid::new(body, tolerance)?;
    for [x, y, z] in DIRECTIONS {
        if let Some(side) = solid.cast(point, Vector3::new(x, y, z))? {
            return Ok(side);
        }
    }
    Err(PointInSolidError::BudgetExceeded)
}

struct Solid<'a> {
    _body: &'a Body,
}

impl<'a> Solid<'a> {
    fn new(body: &'a Body, _tolerance: Tolerance) -> Result<Self, PointInSolidError> {
        Ok(Self { _body: body })
    }

    fn cast(
        &self,
        _start: Point3,
        _direction: Vector3,
    ) -> Result<Option<PointInSolid>, PointInSolidError> {
        Ok(None)
    }
}

fn passes_near(_ray: &Line, _curve: &dyn Curve, _reach: f64) -> Result<bool, LocateError> {
    Ok(true)
}

#[cfg(test)]
mod tests;
