//! Saving a [`Body`] as plain data, and loading it back.
//!
//! Entities refer to each other by [`StableId`], since handles do not outlive
//! the body. Geometry is saved as the records of the `records` crate.
//!
//! With the `serde` feature, a record can be written as JSON. That format is
//! for debugging and tests only: it carries no promise that a later version
//! of this crate can read it.

use crate::body::check_tolerance;
use crate::entities::HalfEdgeSide;
use crate::{
    Body, BodyKind, CollapsedSideMarker, Edge, Entities, Entity, Face, HalfEdge, Handle, IdSource,
    Loop, LoopBoundary, Shell, StableId, TopologyError, ValidationError, Vertex,
};
use geometry::Point3;
use numeric::Tolerance;
use records::{Curve2Record, CurveRecord, RecordError, SurfaceRecord};
use std::collections::HashSet;
use std::fmt;
use std::num::NonZeroU32;

/// A whole body as plain data. Each list is in order of ID.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct BodyRecord {
    /// The last ID the body's source had given out. Loading carries on after
    /// it, so that an ID removed before saving is not given out again.
    pub last_id: Option<StableId>,
    /// Left out of JSON for a solid, and a solid when left out.
    #[cfg_attr(feature = "serde", serde(default, skip_serializing_if = "is_solid"))]
    pub kind: BodyKind,
    pub vertices: Vec<VertexRecord>,
    pub halfedges: Vec<HalfEdgeRecord>,
    pub edges: Vec<EdgeRecord>,
    pub loops: Vec<LoopRecord>,
    pub faces: Vec<FaceRecord>,
    pub shells: Vec<ShellRecord>,
    /// The parents of each entity that has any, in order of its ID. Left out of
    /// JSON when empty, and empty when left out.
    #[cfg_attr(
        feature = "serde",
        serde(default, skip_serializing_if = "Vec::is_empty")
    )]
    pub parents: Vec<ParentsRecord>,
}

/// The IDs of the entities one entity came from. They may name entities that
/// are not in the record.
#[derive(Debug, Clone, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct ParentsRecord {
    /// The entity, of any kind, that the parents belong to.
    pub id: StableId,
    pub parents: Vec<StableId>,
}

/// A saved [`Vertex`].
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct VertexRecord {
    pub id: StableId,
    pub position: Point3,
    pub outgoing: Option<StableId>,
    /// The vertex's linear tolerance. Left out of JSON when `None`, and `None`
    /// when left out.
    #[cfg_attr(
        feature = "serde",
        serde(default, skip_serializing_if = "Option::is_none")
    )]
    pub tolerance: Option<f64>,
}

/// A saved [`HalfEdge`].
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct HalfEdgeRecord {
    pub id: StableId,
    pub origin: StableId,
    pub twin: StableId,
    pub next: StableId,
    pub prev: StableId,
    pub edge: StableId,
    /// The loop this halfedge is in, or `None` for a free halfedge. It is
    /// `Some` exactly when `pcurve` is. Left out of JSON when `None`.
    #[cfg_attr(
        feature = "serde",
        serde(default, skip_serializing_if = "Option::is_none")
    )]
    pub parent_loop: Option<StableId>,
    /// The p-curve on that loop's face, or `None` for a free halfedge. Left
    /// out of JSON when `None`.
    #[cfg_attr(
        feature = "serde",
        serde(default, skip_serializing_if = "Option::is_none")
    )]
    pub pcurve: Option<Curve2Record>,
    /// The path along the collapsed side just before this halfedge starts, or
    /// `None` if there is no marker there. Always `None` for a free halfedge.
    /// Left out of JSON when `None`, and `None` when left out.
    #[cfg_attr(
        feature = "serde",
        serde(default, skip_serializing_if = "Option::is_none")
    )]
    pub collapsed_side: Option<CollapsedSideRecord>,
}

/// A saved [`CollapsedSideMarker`]. JSON must have both fields.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct CollapsedSideRecord {
    pub pcurve: Curve2Record,
    /// Whether the loop runs from the end of the p-curve's domain to its
    /// start.
    pub reversed: bool,
}

impl CollapsedSideRecord {
    /// The record of `marker`, or `None` if its p-curve has none.
    fn of(marker: &CollapsedSideMarker) -> Option<Self> {
        Some(Self {
            pcurve: Curve2Record::of(marker.pcurve())?,
            reversed: marker.is_reversed(),
        })
    }

    fn build(&self, tolerance: Tolerance) -> Result<CollapsedSideMarker, RecordError> {
        let pcurve = self.pcurve.build(tolerance)?;
        Ok(CollapsedSideMarker::new(pcurve, self.reversed))
    }
}

/// A saved [`Edge`].
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct EdgeRecord {
    pub id: StableId,
    pub halfedge: StableId,
    pub curve: CurveRecord,
    /// The edge's linear tolerance. Left out of JSON when `None`, and `None`
    /// when left out.
    #[cfg_attr(
        feature = "serde",
        serde(default, skip_serializing_if = "Option::is_none")
    )]
    pub tolerance: Option<f64>,
}

/// A saved [`Loop`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct LoopRecord {
    pub id: StableId,
    pub face: StableId,
    pub boundary: BoundaryRecord,
}

/// A saved [`LoopBoundary`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum BoundaryRecord {
    Vertex(StableId),
    HalfEdges(StableId),
}

/// A saved [`Face`].
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct FaceRecord {
    pub id: StableId,
    pub shell: StableId,
    pub outer: StableId,
    pub inner: Vec<StableId>,
    pub surface: SurfaceRecord,
    /// Left out of JSON when `true`, and `true` when left out, so that files
    /// written before faces had a sense still load, and say the same.
    #[cfg_attr(
        feature = "serde",
        serde(default = "same_sense_default", skip_serializing_if = "is_true")
    )]
    pub same_sense: bool,
}

#[cfg(feature = "serde")]
fn same_sense_default() -> bool {
    true
}

#[cfg(feature = "serde")]
fn is_solid(kind: &BodyKind) -> bool {
    *kind == BodyKind::Solid
}

#[cfg(feature = "serde")]
fn is_true(value: &bool) -> bool {
    *value
}

/// A saved [`Shell`].
#[derive(Debug, Clone, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct ShellRecord {
    pub id: StableId,
    pub faces: Vec<StableId>,
}

/// Why [`Body::from_record`] refused a record.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum LoadError {
    /// Two entities, of the same kind or not, have this ID.
    DuplicateId(StableId),
    /// A link names this ID, and no entity of the kind it needs has it.
    UnknownId(StableId),
    /// A curve or surface record was refused by its constructor.
    Geometry(RecordError),
    /// The body has no room for the record's entities.
    Topology(TopologyError),
    /// A vertex or an edge has a tolerance that is not positive and finite.
    /// Carries its ID.
    InvalidTolerance(StableId),
    /// A halfedge has a loop and no p-curve. Carries the halfedge's ID.
    LoopWithoutPcurve(StableId),
    /// A halfedge has a p-curve, its own or that of a collapsed side, and no
    /// loop. Carries the halfedge's ID.
    PcurveWithoutLoop(StableId),
    /// The entities link up into a body that does not pass
    /// [`validate_structure`](Body::validate_structure).
    Invalid(ValidationError),
}

impl fmt::Display for LoadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DuplicateId(id) => write!(f, "two entities have ID {id:?}"),
            Self::UnknownId(id) => write!(f, "no entity of the right kind has ID {id:?}"),
            Self::Geometry(error) => write!(f, "geometry: {error}"),
            Self::Topology(error) => write!(f, "topology: {error}"),
            Self::InvalidTolerance(id) => {
                write!(
                    f,
                    "entity {id:?} has a tolerance that is not positive and finite"
                )
            }
            Self::LoopWithoutPcurve(id) => {
                write!(f, "halfedge {id:?} has a loop but no p-curve")
            }
            Self::PcurveWithoutLoop(id) => {
                write!(f, "halfedge {id:?} has a p-curve but no loop")
            }
            Self::Invalid(error) => write!(f, "invalid body: {error}"),
        }
    }
}

impl std::error::Error for LoadError {}

impl From<RecordError> for LoadError {
    fn from(error: RecordError) -> Self {
        Self::Geometry(error)
    }
}

impl From<TopologyError> for LoadError {
    fn from(error: TopologyError) -> Self {
        Self::Topology(error)
    }
}

/// The records of every entity in `entities`, in order of ID.
fn records<T, R>(
    entities: &Entities<T>,
    record: impl Fn(StableId, &T) -> Result<R, TopologyError>,
) -> Result<Vec<R>, TopologyError> {
    let mut records = entities
        .iter()
        .map(|(handle, value)| {
            let id = entities.id(handle)?;
            Ok((id, record(id, value)?))
        })
        .collect::<Result<Vec<_>, TopologyError>>()?;
    records.sort_by_key(|&(id, _)| id);
    Ok(records.into_iter().map(|(_, record)| record).collect())
}

/// A handle to stand in for a link until the second pass of loading sets it.
fn unlinked<T>() -> Handle<T> {
    Handle::new(u32::MAX, NonZeroU32::MIN)
}

/// The handle of the entity with `id`, or why there is none.
fn find<T>(entities: &Entities<T>, id: StableId) -> Result<Handle<T>, LoadError> {
    entities.handle(id).map_err(|_| LoadError::UnknownId(id))
}

impl Body {
    /// Sets the parents of the live entity with `id`, whatever its kind.
    fn set_parents_of(&mut self, id: StableId, parents: &[StableId]) -> Result<(), LoadError> {
        let entity = self
            .vertices
            .handle(id)
            .map(Entity::Vertex)
            .or_else(|_| self.halfedges.handle(id).map(Entity::HalfEdge))
            .or_else(|_| self.edges.handle(id).map(Entity::Edge))
            .or_else(|_| self.loops.handle(id).map(Entity::Loop))
            .or_else(|_| self.faces.handle(id).map(Entity::Face))
            .or_else(|_| self.shells.handle(id).map(Entity::Shell))
            .map_err(|_| LoadError::UnknownId(id))?;
        Ok(self.set_parents(entity, parents)?)
    }

    /// The body as plain data, from which [`from_record`](Self::from_record)
    /// rebuilds it.
    ///
    /// Fails with [`TopologyError::NoGeometryRecord`] if a curve or surface
    /// is of a kind the `records` crate cannot rebuild, or with
    /// [`TopologyError::StaleHandle`] if a link is dangling. A free halfedge
    /// has no loop and no p-curve in its record. The body's [kind](Self::kind)
    /// is saved too, and so is the marker of each
    /// [collapsed side](crate::HalfEdge::collapsed_side), whose p-curve needs a
    /// record like any other.
    pub fn record(&self) -> Result<BodyRecord, TopologyError> {
        let no_record = TopologyError::NoGeometryRecord;
        Ok(BodyRecord {
            last_id: self.vertices.source().last(),
            kind: self.kind,
            vertices: records(&self.vertices, |id, vertex| {
                Ok(VertexRecord {
                    id,
                    position: vertex.position,
                    outgoing: vertex.outgoing.map(|h| self.halfedges.id(h)).transpose()?,
                    tolerance: vertex.tolerance,
                })
            })?,
            halfedges: records(&self.halfedges, |id, halfedge| {
                Ok(HalfEdgeRecord {
                    id,
                    origin: self.vertices.id(halfedge.origin)?,
                    twin: self.halfedges.id(halfedge.twin)?,
                    next: self.halfedges.id(halfedge.next)?,
                    prev: self.halfedges.id(halfedge.prev)?,
                    edge: self.edges.id(halfedge.edge)?,
                    parent_loop: halfedge
                        .parent_loop()
                        .map(|bound| self.loops.id(bound))
                        .transpose()?,
                    pcurve: halfedge
                        .pcurve()
                        .map(|pcurve| Curve2Record::of(pcurve).ok_or(no_record))
                        .transpose()?,
                    collapsed_side: halfedge
                        .collapsed_side()
                        .map(|marker| CollapsedSideRecord::of(marker).ok_or(no_record))
                        .transpose()?,
                })
            })?,
            edges: records(&self.edges, |id, edge| {
                Ok(EdgeRecord {
                    id,
                    halfedge: self.halfedges.id(edge.halfedge)?,
                    curve: CurveRecord::of(&*edge.curve).ok_or(no_record)?,
                    tolerance: edge.tolerance,
                })
            })?,
            loops: records(&self.loops, |id, bound| {
                Ok(LoopRecord {
                    id,
                    face: self.faces.id(bound.face)?,
                    boundary: match bound.boundary {
                        LoopBoundary::Vertex(h) => BoundaryRecord::Vertex(self.vertices.id(h)?),
                        LoopBoundary::HalfEdges(h) => {
                            BoundaryRecord::HalfEdges(self.halfedges.id(h)?)
                        }
                    },
                })
            })?,
            faces: records(&self.faces, |id, face| {
                Ok(FaceRecord {
                    id,
                    shell: self.shells.id(face.shell)?,
                    outer: self.loops.id(face.outer)?,
                    inner: face
                        .inner
                        .iter()
                        .map(|&h| self.loops.id(h))
                        .collect::<Result<_, _>>()?,
                    surface: SurfaceRecord::of(&*face.surface).ok_or(no_record)?,
                    same_sense: face.same_sense,
                })
            })?,
            shells: records(&self.shells, |id, shell| {
                Ok(ShellRecord {
                    id,
                    faces: shell
                        .faces
                        .iter()
                        .map(|&h| self.faces.id(h))
                        .collect::<Result<_, _>>()?,
                })
            })?,
            parents: {
                let mut lists = self.vertices.parent_lists();
                lists.extend(self.halfedges.parent_lists());
                lists.extend(self.edges.parent_lists());
                lists.extend(self.loops.parent_lists());
                lists.extend(self.faces.parent_lists());
                lists.extend(self.shells.parent_lists());
                lists.sort_unstable_by_key(|&(id, _)| id);
                lists
                    .into_iter()
                    .map(|(id, parents)| ParentsRecord {
                        id,
                        parents: parents.to_vec(),
                    })
                    .collect()
            },
        })
    }

    /// Rebuilds a body saved by [`record`](Self::record), with the same IDs.
    /// Geometry is rebuilt through its constructors with `tolerance`, and the
    /// result must pass [`validate_structure`](Self::validate_structure) with it.
    /// Winding is not checked: a record from before faces had a sense has
    /// every sense `true`, and should still load; call
    /// [`validate`](Self::validate) on a body that is finished. The record's
    /// kind is loaded, but not checked against the free halfedges, so an open
    /// solid loads. A stored tolerance on a vertex or an edge is loaded as it
    /// is, and refused with [`LoadError::InvalidTolerance`] if it is not
    /// positive and finite. That is checked as each entity is made, so before
    /// the geometry of an edge is built and before any link is followed. A
    /// value above [`Tolerance::max_entity_linear`] of `tolerance` is refused
    /// by the validation, as [`LoadError::Invalid`] with
    /// [`Fault::ToleranceTooLoose`](crate::Fault::ToleranceTooLoose), after the
    /// link checks and before coincidence.
    ///
    /// The marker of a collapsed side is loaded as it is: call
    /// [`validate_geometry`](Self::validate_geometry) to check that it fits. One
    /// on a free halfedge is refused with [`LoadError::PcurveWithoutLoop`], and
    /// one whose p-curve cannot be built with [`LoadError::Geometry`].
    ///
    /// A record's parents are loaded as they are, and may name IDs that are
    /// not in the record. An entry for an ID that no entity has is refused with
    /// [`LoadError::UnknownId`], and two entries for one ID with
    /// [`LoadError::DuplicateId`]. An entity that names itself is refused by
    /// the validation, as [`LoadError::Invalid`] with
    /// [`Fault::SelfParent`](crate::Fault::SelfParent).
    ///
    /// `ids` is advanced past every ID in the record, so it never gives one
    /// of them out again. It should be a new source, or one whose IDs cannot
    /// clash with the record's: loading does not know what else it gave out.
    ///
    /// Fails, leaving `ids` as it was, with a [`LoadError`] saying why.
    pub fn from_record(
        record: &BodyRecord,
        ids: IdSource,
        tolerance: Tolerance,
    ) -> Result<Body, LoadError> {
        let all = record
            .vertices
            .iter()
            .map(|r| r.id)
            .chain(record.halfedges.iter().map(|r| r.id))
            .chain(record.edges.iter().map(|r| r.id))
            .chain(record.loops.iter().map(|r| r.id))
            .chain(record.faces.iter().map(|r| r.id))
            .chain(record.shells.iter().map(|r| r.id));
        let mut seen = HashSet::new();
        for id in all {
            if !seen.insert(id) {
                return Err(LoadError::DuplicateId(id));
            }
        }

        // First every entity, with its geometry but no links, so that each
        // ID has a handle to link to.
        let mut body = Body::new(ids.clone());
        body.kind = record.kind;
        for r in &record.vertices {
            check_tolerance(r.tolerance).map_err(|_| LoadError::InvalidTolerance(r.id))?;
            let vertex = Vertex {
                position: r.position,
                outgoing: None,
                tolerance: r.tolerance,
            };
            body.vertices.insert_with_id(vertex, r.id)?;
        }
        for r in &record.halfedges {
            let halfedge = HalfEdge {
                origin: unlinked(),
                twin: unlinked(),
                next: unlinked(),
                prev: unlinked(),
                edge: unlinked(),
                side: match (r.parent_loop, &r.pcurve, &r.collapsed_side) {
                    (Some(_), Some(pcurve), collapsed) => HalfEdgeSide::OnFace {
                        parent_loop: unlinked(),
                        pcurve: pcurve.build(tolerance)?,
                        collapsed: match collapsed {
                            Some(marker) => Some(marker.build(tolerance)?),
                            None => None,
                        },
                    },
                    (None, None, None) => HalfEdgeSide::Free,
                    (Some(_), None, _) => return Err(LoadError::LoopWithoutPcurve(r.id)),
                    (None, ..) => return Err(LoadError::PcurveWithoutLoop(r.id)),
                },
            };
            body.halfedges.insert_with_id(halfedge, r.id)?;
        }
        for r in &record.edges {
            check_tolerance(r.tolerance).map_err(|_| LoadError::InvalidTolerance(r.id))?;
            let edge = Edge {
                halfedge: unlinked(),
                curve: r.curve.build(tolerance)?,
                tolerance: r.tolerance,
            };
            body.edges.insert_with_id(edge, r.id)?;
        }
        for r in &record.loops {
            let bound = Loop {
                face: unlinked(),
                boundary: LoopBoundary::Vertex(unlinked()),
            };
            body.loops.insert_with_id(bound, r.id)?;
        }
        for r in &record.faces {
            let face = Face {
                shell: unlinked(),
                outer: unlinked(),
                inner: Vec::new(),
                surface: r.surface.build(tolerance)?,
                same_sense: r.same_sense,
            };
            body.faces.insert_with_id(face, r.id)?;
        }
        for r in &record.shells {
            let shell = Shell { faces: Vec::new() };
            body.shells.insert_with_id(shell, r.id)?;
        }

        // Then the links.
        for r in &record.vertices {
            let outgoing = match r.outgoing {
                Some(id) => Some(find(&body.halfedges, id)?),
                None => None,
            };
            let handle = find(&body.vertices, r.id)?;
            body.vertices.get_mut(handle)?.outgoing = outgoing;
        }
        for r in &record.halfedges {
            let origin = find(&body.vertices, r.origin)?;
            let twin = find(&body.halfedges, r.twin)?;
            let next = find(&body.halfedges, r.next)?;
            let prev = find(&body.halfedges, r.prev)?;
            let edge = find(&body.edges, r.edge)?;
            let parent_loop = match r.parent_loop {
                Some(id) => Some(find(&body.loops, id)?),
                None => None,
            };
            let handle = find(&body.halfedges, r.id)?;
            let halfedge = body.halfedges.get_mut(handle)?;
            halfedge.origin = origin;
            halfedge.twin = twin;
            halfedge.next = next;
            halfedge.prev = prev;
            halfedge.edge = edge;
            if let Some(parent_loop) = parent_loop {
                halfedge.set_loop(parent_loop)?;
            }
        }
        for r in &record.edges {
            let halfedge = find(&body.halfedges, r.halfedge)?;
            let handle = find(&body.edges, r.id)?;
            body.edges.get_mut(handle)?.halfedge = halfedge;
        }
        for r in &record.loops {
            let face = find(&body.faces, r.face)?;
            let boundary = match r.boundary {
                BoundaryRecord::Vertex(id) => LoopBoundary::Vertex(find(&body.vertices, id)?),
                BoundaryRecord::HalfEdges(id) => {
                    LoopBoundary::HalfEdges(find(&body.halfedges, id)?)
                }
            };
            let handle = find(&body.loops, r.id)?;
            let bound = body.loops.get_mut(handle)?;
            bound.face = face;
            bound.boundary = boundary;
        }
        for r in &record.faces {
            let shell = find(&body.shells, r.shell)?;
            let outer = find(&body.loops, r.outer)?;
            let inner = r
                .inner
                .iter()
                .map(|&id| find(&body.loops, id))
                .collect::<Result<_, _>>()?;
            let handle = find(&body.faces, r.id)?;
            let face = body.faces.get_mut(handle)?;
            face.shell = shell;
            face.outer = outer;
            face.inner = inner;
        }
        for r in &record.shells {
            let faces = r
                .faces
                .iter()
                .map(|&id| find(&body.faces, id))
                .collect::<Result<_, _>>()?;
            let handle = find(&body.shells, r.id)?;
            body.shells.get_mut(handle)?.faces = faces;
        }

        let mut listed = HashSet::new();
        for r in &record.parents {
            if !listed.insert(r.id) {
                return Err(LoadError::DuplicateId(r.id));
            }
            if !seen.contains(&r.id) {
                return Err(LoadError::UnknownId(r.id));
            }
            body.set_parents_of(r.id, &r.parents)?;
        }

        body.validate_structure(tolerance)
            .map_err(LoadError::Invalid)?;
        for id in seen.into_iter().chain(record.last_id) {
            ids.skip_past(id);
        }
        Ok(body)
    }
}

// Inline because the tests free a halfedge by hand.
#[cfg(test)]
mod tests {
    use super::*;
    use crate::Corner;
    use crate::euler::tests::{plane, segment};

    #[test]
    fn the_record_of_a_free_halfedge_has_no_loop_and_no_pcurve() {
        let mut body = Body::new(IdSource::new());
        let start = Point3::new(0.0, 0.0, 0.0);
        let end = Point3::new(1.0, 0.0, 0.0);
        let outer = body.make_vertex_face_shell(start, plane()).unwrap();
        let made = body
            .make_edge_vertex(Corner::LoneVertex(outer), end, segment())
            .unwrap();
        let twin = body.halfedges.get(made).unwrap().twin;
        let record = body.record().unwrap();
        assert!(record.halfedges.iter().all(|h| h.parent_loop.is_some()));
        assert!(record.halfedges.iter().all(|h| h.pcurve.is_some()));

        body.halfedges.get_mut(made).unwrap().side = HalfEdgeSide::Free;
        let record = body.record().unwrap();
        let of = |h| {
            let id = body.halfedges.id(h).unwrap();
            record
                .halfedges
                .iter()
                .find(|r| r.id == id)
                .unwrap()
                .clone()
        };
        assert_eq!(of(made).parent_loop, None);
        assert_eq!(of(made).pcurve, None);
        assert!(of(twin).parent_loop.is_some());
        assert!(of(twin).pcurve.is_some());
    }

    #[test]
    fn a_free_halfedge_with_a_dangling_edge_is_reported_as_stale() {
        let mut body = Body::new(IdSource::new());
        let start = Point3::new(0.0, 0.0, 0.0);
        let end = Point3::new(1.0, 0.0, 0.0);
        let outer = body.make_vertex_face_shell(start, plane()).unwrap();
        let made = body
            .make_edge_vertex(Corner::LoneVertex(outer), end, segment())
            .unwrap();
        let halfedge = body.halfedges.get_mut(made).unwrap();
        halfedge.side = HalfEdgeSide::Free;
        let edge = halfedge.edge;
        body.edges.remove(edge).unwrap();
        assert_eq!(body.record(), Err(TopologyError::StaleHandle));
    }
}
