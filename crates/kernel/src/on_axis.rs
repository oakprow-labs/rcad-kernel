//! What a revolved body needs at the axis: Euler steps after
//! [`build_layered`](crate::build_layered), which gives every edge of a ring a
//! side and every corner an upright.

use crate::check::Inventory;
use crate::layered::{LayeredBody, LayeredError, LayeredRole};
use crate::moved_profile::Segment;
use crate::report::{EntityRef, Entry, Kind, Report};
use topology::StableId;

pub(crate) const START_VERTEX: LayeredRole = LayeredRole::RingVertex { ring: 0 };
pub(crate) const START_EDGE: LayeredRole = LayeredRole::RingEdge { ring: 0 };
const END_EDGE: LayeredRole = LayeredRole::RingEdge { ring: 1 };
pub(crate) const UPRIGHT: LayeredRole = LayeredRole::Upright { layer: 0 };
pub(crate) const SIDE: LayeredRole = LayeredRole::Side { layer: 0 };

/// Makes the caps of a stack of one layer share each edge that stays where it is,
/// with one vertex at each of its ends. The start's edges and vertices are the
/// ones that are left.
pub(crate) fn share_still_edges(
    built: LayeredBody,
    segments: &[Segment],
) -> Result<LayeredBody, LayeredError> {
    let (mut body, mut report) = built.into_parts();
    // The side merges into the end cap, which leaves the start's edge there.
    for (segment, id) in edges(&report, END_EDGE) {
        if segments[segment].still {
            let on_cap = body.edges().get(body.edges().handle(id)?)?.halfedge();
            let on_side = body.halfedges().get(on_cap)?.twin();
            body.kill_edge_face(on_side, None)?;
        }
    }
    for (corner, id) in edges(&report, UPRIGHT) {
        let before = corner.checked_sub(1).unwrap_or(segments.len() - 1);
        let up = body.edges().get(body.edges().handle(id)?)?.halfedge();
        // An edge of the end that stops where the upright does now runs on down
        // it to the start's vertex, or comes up it from there.
        let (segment, second) = match (segments[before].still, segments[corner].still) {
            (false, false) => continue,
            (true, true) => {
                body.kill_edge_vertex(up)?;
                continue;
            }
            (false, true) => (before, body.halfedges().get(up)?.twin()),
            (true, false) => (corner, body.halfedges().get(up)?.next()),
        };
        let joined = body.join_edges_kill_vertex(second, segments[segment].far())?;
        let joined = body.edges().id(body.halfedges().get(joined)?.edge())?;
        report.set(EntityRef::edge(joined), made(END_EDGE, segment));
    }
    let left = Inventory::of(&body);
    report.retain(|entity| left.contains(entity));
    Ok(LayeredBody::from_parts(body, report))
}

/// Turns a stack of rings of one circle into the solid of a full turn. Edge
/// `round[0]` of the profile made the start cap, the last one the end cap, and
/// each of the others a layer. In a ring, which [`close_to_ring`] closed, those two
/// are the same edge and one side. The parts get the names that they have at the
/// start of a part turn.
///
/// For an edge whose side is flat, `hole_first` has whether the circle it starts
/// from is the smaller one. That side gets a loop for each of its circles, and no
/// seam.
///
/// [`close_to_ring`]: crate::ring::close_to_ring
pub(crate) fn finish_full_turn(
    built: LayeredBody,
    round: &[usize],
    hole_first: &[Option<bool>],
) -> Result<LayeredBody, LayeredError> {
    let (mut body, report) = built.into_parts();
    let mut renamed = Report::new();
    for (entity, entry) in report.entries() {
        let Entry::Made { role, .. } = entry else {
            continue;
        };
        let (role, at) = match *role {
            LayeredRole::StartCap => (SIDE, 0),
            LayeredRole::EndCap => (SIDE, round.len() - 1),
            LayeredRole::Side { layer } => (SIDE, layer + 1),
            LayeredRole::RingEdge { ring } => (UPRIGHT, ring + 1),
            LayeredRole::RingVertex { ring } => (START_VERTEX, ring + 1),
            LayeredRole::Upright { layer } => (START_EDGE, layer + 1),
        };
        let segment = round[at];
        if let (START_EDGE, Some(hole_first)) = (role, hole_first[segment]) {
            let seam = body.edges().get(body.edges().handle(entity.id)?)?;
            let mut to_hole = seam.halfedge();
            if hole_first {
                to_hole = body.halfedges().get(to_hole)?.twin();
            }
            body.kill_edge_make_hole(to_hole)?;
            continue;
        }
        renamed.set(entity, made(role, segment));
    }
    Ok(LayeredBody::from_parts(body, renamed))
}

/// The edges that were made as `role`, each with its position in the request.
pub(crate) fn edges(report: &Report<LayeredRole>, role: LayeredRole) -> Vec<(usize, StableId)> {
    let edges = report.entries().filter_map(|(entity, entry)| match entry {
        Entry::Made {
            role: made,
            request,
            ..
        } if entity.kind == Kind::Edge && *made == role => Some((*request.first()?, entity.id)),
        _ => None,
    });
    edges.collect()
}

pub(crate) fn made(role: LayeredRole, segment: usize) -> Entry<LayeredRole> {
    Entry::Made {
        role,
        from: Default::default(),
        request: [segment].into(),
    }
}
