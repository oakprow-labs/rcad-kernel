//! The connected groups of faces of an operand whose faces were split, and two
//! points well inside each.
//!
//! The new arcs are where the boundary of the other body comes through this one,
//! so it comes through no group between its arcs. All of a group is inside the
//! other body, or all of it is outside, and a point of it tells which.

pub(crate) mod choose;
mod inside;

use crate::edge_contacts::Lie;
use crate::face_pairs::faces_by_id;
use crate::locate::boundary_of;
use crate::split_faces::{SplitFaces, Touch, TouchedStretch};
use crate::{BooleanFault, EntityRef, LocateError};
use geometry::{GeometryError, Point3};
use inside::Outline;
use numeric::Tolerance;
use std::collections::{BTreeSet, HashMap, HashSet};
use topology::{Body, Edge, Entity, Face, HalfEdge, Handle, StableId, TopologyError};

/// A point of a face, well inside it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct InsidePoint {
    pub(crate) face: Handle<Face>,
    pub(crate) at: Point3,
}

/// Faces that are connected through edges that are not arcs.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct FaceGroup {
    /// In the order of their IDs.
    pub(crate) faces: Vec<Handle<Face>>,
    /// On two faces if two have such a point, and else in two places of one.
    pub(crate) inside: [InsidePoint; 2],
}

/// Why the groups were not found. Faces are named by their IDs in the operand,
/// a piece by that of the face that was split.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum FaceGroupError {
    /// What the boolean reports.
    Fault(BooleanFault),
    /// An arc on this face has one group on both sides. Then the arcs do not part
    /// what is inside the other body from what is outside.
    OneSided { face: EntityRef },
    /// These are the faces of a group in which only `found` points well inside a
    /// face were found, not two. They are too thin or too small, or so long and
    /// thin that the search gave up.
    NoInsidePoint { faces: Vec<EntityRef>, found: usize },
    /// A face or an edge could not be measured.
    Locate(LocateError),
}

impl From<LocateError> for FaceGroupError {
    fn from(e: LocateError) -> Self {
        Self::Locate(e)
    }
}

impl From<TopologyError> for FaceGroupError {
    fn from(e: TopologyError) -> Self {
        Self::Locate(e.into())
    }
}

impl From<GeometryError> for FaceGroupError {
    fn from(e: GeometryError) -> Self {
        Self::Locate(e.into())
    }
}

/// The groups of faces of `split` that its arcs bound, in the order of the
/// lowest ID in each, with two points of each.
///
/// Each point is at least 16 tolerances (`>=`) from every edge and vertex of its
/// face, or 16 of those that the edge or the vertex stores, if they are larger.
/// It is as far from the places and the stretches where the other body touches
/// the face, which are on that body though no arc runs there.
/// They are on the two largest faces that have one, each at least half as far in
/// as any point of its face is, or the best of 256 places. Two points on one
/// face are 16 tolerances or more from each other too.
///
/// Faces that only share a vertex are not connected.
///
/// # Errors
///
/// [`FaceGroupError::OneSided`] if an arc does not part two groups and is not
/// labelled as on the other body in the same way on both sides, and
/// [`FaceGroupError::NoInsidePoint`] if a group does not have two such points, or
/// if 4096 places of each face do not find them. A face that is on neither a
/// plane nor a cylinder is [`BooleanFault::UnsupportedSurface`].
pub(crate) fn face_groups(
    split: &SplitFaces,
    tolerance: Tolerance,
) -> Result<Vec<FaceGroup>, FaceGroupError> {
    let pieces = Pieces::of(split)?;
    let groups = pieces.connected()?;
    pieces.check_sides(&groups, &split.arcs, &split.labels)?;
    let mut found = Vec::new();
    for faces in groups {
        let inside = pieces.two_inside(&faces, (&split.touches, &split.stretches), tolerance)?;
        found.push(FaceGroup { faces, inside });
    }
    Ok(found)
}

fn edge_of(body: &Body, halfedge: Handle<HalfEdge>) -> Result<Handle<Edge>, TopologyError> {
    Ok(body.halfedges().get(halfedge)?.edge())
}

pub(crate) fn face_of(
    body: &Body,
    halfedge: Handle<HalfEdge>,
) -> Result<Handle<Face>, TopologyError> {
    let bound = body.halfedges().get(halfedge)?.parent_loop();
    let bound = bound.ok_or(TopologyError::FreeHalfEdge)?;
    Ok(body.loops().get(bound)?.face())
}

/// A body, those of its edges that are arcs, and the IDs of the faces it had
/// before it was split.
pub(crate) struct Pieces<'a> {
    pub(crate) body: &'a Body,
    had: &'a BTreeSet<StableId>,
    pub(crate) arcs: HashSet<Handle<Edge>>,
}

impl<'a> Pieces<'a> {
    pub(crate) fn of(split: &'a SplitFaces) -> Result<Self, TopologyError> {
        let body = &split.body;
        let arcs = split.arcs.iter().map(|&arc| edge_of(body, arc));
        let arcs = arcs.collect::<Result<_, _>>()?;
        let had = &split.faces;
        Ok(Self { body, had, arcs })
    }

    /// The faces on the two sides of an arc.
    pub(crate) fn beside(&self, arc: Handle<HalfEdge>) -> Result<[Handle<Face>; 2], TopologyError> {
        let twin = self.body.halfedges().get(arc)?.twin();
        Ok([face_of(self.body, arc)?, face_of(self.body, twin)?])
    }

    /// The groups of faces, each in the order of their IDs, and in the order of
    /// their first.
    fn connected(&self) -> Result<Vec<Vec<Handle<Face>>>, TopologyError> {
        let order = faces_by_id(self.body);
        let place: HashMap<_, usize> = order.iter().copied().zip(0..).collect();
        let mut seen = HashSet::new();
        let mut groups = Vec::new();
        for &face in &order {
            if !seen.insert(face) {
                continue;
            }
            let mut group = vec![face];
            let mut next = 0;
            while let Some(&face) = group.get(next) {
                next += 1;
                for halfedge in boundary_of(self.body, face)?.halfedges {
                    let halfedge = self.body.halfedges().get(halfedge)?;
                    if !self.arcs.contains(&halfedge.edge()) {
                        let beyond = face_of(self.body, halfedge.twin())?;
                        if seen.insert(beyond) {
                            group.push(beyond);
                        }
                    }
                }
            }
            group.sort_by_key(|face| place.get(face));
            groups.push(group);
        }
        Ok(groups)
    }

    /// That each arc has two groups beside it, unless both its sides are on a
    /// face of the other body in one way, as along a seam on a seam: such an
    /// arc parts nothing.
    fn check_sides(
        &self,
        groups: &[Vec<Handle<Face>>],
        arcs: &[Handle<HalfEdge>],
        labels: &[(Handle<HalfEdge>, [Lie; 2])],
    ) -> Result<(), FaceGroupError> {
        let mut group_of = HashMap::new();
        for (index, faces) in groups.iter().enumerate() {
            group_of.extend(faces.iter().map(|&face| (face, index)));
        }
        for &arc in arcs {
            let [face, beyond] = self.beside(arc)?;
            let within = || {
                labels.iter().any(|&(of, [left, right])| {
                    of == arc && left == right && matches!(left, Lie::On { .. })
                })
            };
            if group_of.get(&face) == group_of.get(&beyond) && !within() {
                let face = self.name(face)?;
                return Err(FaceGroupError::OneSided { face });
            }
        }
        Ok(())
    }

    /// The face of the operand that `face` is, or is a piece of. A piece has an
    /// ID that the operand did not have; any other face keeps its own, and may
    /// have parents from an earlier operation.
    pub(crate) fn name(&self, face: Handle<Face>) -> Result<EntityRef, TopologyError> {
        let mut id = self.body.faces().id(face)?;
        if !self.had.contains(&id) {
            let parents = self.body.parents(Entity::Face(face))?;
            id = parents.first().copied().unwrap_or(id);
        }
        Ok(EntityRef::face(id))
    }

    /// A point well inside each of the two largest of these faces that have one,
    /// or two of the one that has.
    fn two_inside(
        &self,
        faces: &[Handle<Face>],
        (touches, stretches): (&[Touch], &[TouchedStretch]),
        tolerance: Tolerance,
    ) -> Result<[InsidePoint; 2], FaceGroupError> {
        let mut outlines = Vec::new();
        for &face in faces {
            let mut outline = Outline::of(self.body, face, tolerance)?;
            if !touches.is_empty() || !stretches.is_empty() {
                let id = self.name(face)?.id;
                for touch in touches.iter().filter(|touch| touch.face == id) {
                    outline.keep_off(touch.at, touch.tolerance)?;
                }
                for stretch in stretches.iter().filter(|stretch| stretch.face == id) {
                    match &stretch.curve {
                        Some(curve) => outline.keep_off_curve(curve.as_ref(), stretch.tolerance)?,
                        None => outline.keep_off_stretch(stretch.ends, stretch.tolerance)?,
                    }
                }
            }
            outlines.push(outline);
        }
        outlines.sort_by(|a, b| b.size().total_cmp(&a.size()));
        let mut first: Option<(&Outline, InsidePoint)> = None;
        for outline in &outlines {
            if let Some(at) = outline.find(None)? {
                let face = outline.face;
                let here = InsidePoint { face, at };
                if let Some((_, first)) = first {
                    return Ok([first, here]);
                }
                first = Some((outline, here));
            }
        }
        if let Some((outline, first)) = first
            && let Some(at) = outline.find(Some(first.at))?
        {
            let face = first.face;
            return Ok([first, InsidePoint { face, at }]);
        }
        let names = faces.iter().map(|&face| self.name(face));
        // Two pieces of one face have one name.
        let names = names.collect::<Result<BTreeSet<_>, _>>()?;
        let faces = names.into_iter().collect();
        let found = usize::from(first.is_some());
        Err(FaceGroupError::NoInsidePoint { faces, found })
    }
}

#[cfg(test)]
mod tests;
