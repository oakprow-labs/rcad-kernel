//! What a revolved body needs at the axis: Euler steps after
//! [`build_layered`](crate::build_layered), which gives every edge of a ring a
//! side and every corner an upright.

use crate::check::Inventory;
use crate::layered::{LayeredBody, LayeredError, LayeredRole};
use crate::moved_profile::Segment;
use crate::report::{EntityRef, Entry, Kind, Report};
use topology::StableId;

const END_EDGE: LayeredRole = LayeredRole::RingEdge { ring: 1 };
const UPRIGHT: LayeredRole = LayeredRole::Upright { layer: 0 };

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

/// The edges that were made as `role`, each with its position in the request.
fn edges(report: &Report<LayeredRole>, role: LayeredRole) -> Vec<(usize, StableId)> {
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

fn made(role: LayeredRole, segment: usize) -> Entry<LayeredRole> {
    Entry::Made {
        role,
        from: Default::default(),
        request: [segment].into(),
    }
}
