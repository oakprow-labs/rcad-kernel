//! Which faces of two bodies can meet: those whose boxes are close enough.
//!
//! This only rules pairs out. A pair it gives may still turn out to be apart;
//! a pair it leaves out is apart.

use crate::EntityRef;
use crate::locate::boundary_of;
use geometry::{BoundingBox, Cylinder, GeometryError, Plane, Point3, Vector3};
use numeric::Tolerance;
use topology::{Body, Face, Handle, TopologyError};

/// Why the faces that can meet were not found.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum FacePairError {
    /// The face is on neither a plane nor a cylinder.
    UnsupportedSurface(EntityRef),
    Topology(TopologyError),
    Geometry(GeometryError),
}

impl From<TopologyError> for FacePairError {
    fn from(e: TopologyError) -> Self {
        Self::Topology(e)
    }
}

impl From<GeometryError> for FacePairError {
    fn from(e: GeometryError) -> Self {
        Self::Geometry(e)
    }
}

/// A face of the first body and a face of the second.
pub(crate) type FacePair = (Handle<Face>, Handle<Face>);

/// Where a face is: a box that holds all of it, and the largest tolerance of
/// its edges and vertices, never less than the operation's.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Extent {
    bounds: BoundingBox,
    tolerance: f64,
}

impl Extent {
    /// Whether the boxes are at most the larger tolerance apart on every axis.
    /// Exactly at it counts (`<=`).
    ///
    /// The gaps are rounded, but rounding is monotonic and the tolerance is an
    /// `f64`: a gap within the tolerance is never rounded over it.
    fn can_meet(&self, other: &Self) -> bool {
        let reach = self.tolerance.max(other.tolerance);
        let within = |low: Point3, high: Point3| {
            let gap = low - high;
            gap.x <= reach && gap.y <= reach && gap.z <= reach
        };
        within(self.bounds.min(), other.bounds.max())
            && within(other.bounds.min(), self.bounds.max())
    }
}

/// The pairs of a face of `first` and a face of `second` that can meet, in the
/// order of the first face's ID and then the second's.
///
/// Both bodies must have passed [`check_operands`](crate::check_operands) at
/// `tolerance`.
pub(crate) fn faces_that_can_meet(
    first: &Body,
    second: &Body,
    tolerance: Tolerance,
) -> Result<Vec<FacePair>, FacePairError> {
    let (first_faces, first_extents) = extents_of(first, tolerance)?;
    let (second_faces, second_extents) = extents_of(second, tolerance)?;
    Ok(close_pairs(&first_extents, &second_extents)
        .into_iter()
        .map(|(a, b)| (first_faces[a], second_faces[b]))
        .collect())
}

/// Every face in the order of its ID, and the extent of each.
fn extents_of(
    body: &Body,
    tolerance: Tolerance,
) -> Result<(Vec<Handle<Face>>, Vec<Extent>), FacePairError> {
    let mut faces: Vec<_> = body.faces().iter().map(|(handle, _)| handle).collect();
    faces.sort_by_key(|&face| body.faces().id(face).ok());
    let extents = faces
        .iter()
        .map(|&face| extent_of(body, face, tolerance))
        .collect::<Result<_, _>>()?;
    Ok((faces, extents))
}

/// The extent of a face, from its boundary.
///
/// The boundary is enough on a plane, and on a cylinder too: the straight line
/// through a point of the face along the axis stays on the surface and leaves
/// the face at a boundary point on each side, so the point is between two
/// boundary points and in every box that holds them.
///
/// An edge's curve may be up to the edge's tolerance from the surface, and a
/// vertex up to its own from the curve, so the box is grown by the largest.
fn extent_of(
    body: &Body,
    handle: Handle<Face>,
    tolerance: Tolerance,
) -> Result<Extent, FacePairError> {
    let surface = body.faces().get(handle)?.surface().as_any();
    if !surface.is::<Plane>() && !surface.is::<Cylinder>() {
        let id = body.faces().id(handle)?;
        return Err(FacePairError::UnsupportedSurface(EntityRef::face(id)));
    }
    let boundary = boundary_of(body, handle)?;
    let mut vertices = boundary.lone;
    let mut boxes = Vec::new();
    let mut widest = tolerance.linear();
    for halfedge in boundary.halfedges {
        let halfedge = body.halfedges().get(halfedge)?;
        vertices.push(halfedge.origin());
        let edge = body.edges().get(halfedge.edge())?;
        boxes.push(edge.curve().bounding_box()?);
        widest = widest.max(edge.tolerance().unwrap_or(0.0));
    }
    for vertex in vertices {
        let vertex = body.vertices().get(vertex)?;
        boxes.push(BoundingBox::from_corners(
            vertex.position(),
            vertex.position(),
        )?);
        widest = widest.max(vertex.tolerance().unwrap_or(0.0));
    }
    let around = boxes
        .into_iter()
        .reduce(BoundingBox::union)
        .ok_or(GeometryError::NonFiniteBoundingBox)?;
    let grow = Vector3::new(widest, widest, widest);
    Ok(Extent {
        bounds: BoundingBox::from_corners(around.min() - grow, around.max() + grow)?,
        tolerance: widest,
    })
}

/// The indices of every extent of `first` and of `second` that can meet, in
/// order.
fn close_pairs(first: &[Extent], second: &[Extent]) -> Vec<(usize, usize)> {
    let firsts = first.iter().enumerate().map(|(i, e)| (true, i, e));
    let seconds = second.iter().enumerate().map(|(i, e)| (false, i, e));
    let mut sorted: Vec<_> = firsts.chain(seconds).collect();
    sorted.sort_by(|(_, _, a), (_, _, b)| a.bounds.min().x.total_cmp(&b.bounds.min().x));
    let widest = sorted
        .iter()
        .map(|(_, _, e)| e.tolerance)
        .fold(0.0, f64::max);

    let mut pairs = Vec::new();
    for (k, &(is_first, i, a)) in sorted.iter().enumerate() {
        // Sorted by the low x, so a gap along x over every tolerance ends the
        // search.
        for &(other_is_first, j, b) in sorted[k + 1..]
            .iter()
            .take_while(|(_, _, b)| b.bounds.min().x - a.bounds.max().x <= widest)
        {
            if is_first != other_is_first && a.can_meet(b) {
                pairs.push(if is_first { (i, j) } else { (j, i) });
            }
        }
    }
    pairs.sort_unstable();
    pairs
}

#[cfg(test)]
mod tests;
