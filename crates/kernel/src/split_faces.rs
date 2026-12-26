//! Splitting the faces of one operand of a boolean along the new arcs that
//! start and end on their boundaries.

mod corner;

use crate::arc_edges::ArcEdge;
use crate::locate::{LocateError, widened, winds};
use crate::new_vertices::NewVertex;
use crate::split_edges::SplitEdges;
use crate::{BooleanFault, EntityRef, Operand};
use corner::{Direction, is_between};
use geometry::{GeometryError, Point2, Point3, Surface};
use numeric::Tolerance;
use nurbs::NurbsError;
use std::collections::BTreeMap;
use topology::{
    Body, Corner, EdgeGeometry, Entity, Face, HalfEdge, Handle, Loop, LoopBoundary, StableId,
    TopologyError, Vertex,
};

/// An operand with its faces split.
pub(crate) struct SplitFaces {
    /// A copy of the body that was given, on its ID source. Each piece of a
    /// face that was split names that face as its one parent.
    pub(crate) body: Body,
    /// For each new vertex, its vertex in `body`, or `None` if it has none.
    pub(crate) vertices: Vec<Option<Handle<Vertex>>>,
    /// For each arc, the halfedge that runs the way its curve does.
    pub(crate) arcs: Vec<Handle<HalfEdge>>,
}

/// Why the faces were not split. Faces are named by their IDs in the operands,
/// in pairs that of the first operand first.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum SplitFaceError {
    /// What the boolean reports.
    Fault(BooleanFault),
    /// An arc runs past the end of its curve, or is a turn off its face, and
    /// its shape is not one that can be moved.
    UnsupportedCurve {
        faces: [EntityRef; 2],
    },
    /// The end of an arc is outside the domain of a face's surface by the
    /// tolerance or more.
    OffPatch {
        faces: [EntityRef; 2],
        at: Point3,
    },
    /// The face has holes, which this does not split yet.
    FaceHasHoles {
        face: EntityRef,
    },
    /// No arc that is left on the face reaches its boundary: they are closed.
    NotOnBoundary {
        face: EntityRef,
    },
    /// An arc that starts and ends in one corner of its face.
    ClosedAtCorner {
        faces: [EntityRef; 2],
        at: Point3,
    },
    /// The arc leaves its vertex into `found` corners of the face, not one.
    NoCorner {
        faces: [EntityRef; 2],
        at: Point3,
        found: usize,
    },
    /// The corners at the two ends of an arc are not on one piece of the face.
    EndsApart {
        faces: [EntityRef; 2],
    },
    /// The arc does not part the face: a chain that it is on has a loose end.
    LooseChain {
        faces: [EntityRef; 2],
    },
    Topology(TopologyError),
    Geometry(GeometryError),
    Locate(LocateError),
    Nurbs(NurbsError),
}

impl From<TopologyError> for SplitFaceError {
    fn from(e: TopologyError) -> Self {
        Self::Topology(e)
    }
}

impl From<GeometryError> for SplitFaceError {
    fn from(e: GeometryError) -> Self {
        Self::Geometry(e)
    }
}

impl From<LocateError> for SplitFaceError {
    fn from(e: LocateError) -> Self {
        Self::Locate(e)
    }
}

impl From<NurbsError> for SplitFaceError {
    fn from(e: NurbsError) -> Self {
        Self::Nurbs(e)
    }
}

/// A copy of the operand `side` with each face split along the arcs on it.
pub(crate) fn split_faces(
    split: &SplitEdges,
    _side: Operand,
    _edges: &[ArcEdge],
    _new: &[NewVertex],
    _tolerance: Tolerance,
) -> Result<SplitFaces, SplitFaceError> {
    Ok(SplitFaces {
        body: split.body.duplicate(),
        vertices: split.vertices.clone(),
        arcs: Vec::new(),
    })
}

#[cfg(test)]
mod tests;
