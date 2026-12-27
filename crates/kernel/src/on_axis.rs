//! What a revolved body needs at the axis: Euler steps after
//! [`build_layered`](crate::build_layered), which gives every edge of a ring a
//! side and every corner an upright.

use crate::check::Inventory;
use crate::layered::{LayeredBody, LayeredError, LayeredRole, LayeredSurface, face_of};
use crate::moved_profile::Segment;
use crate::report::{EntityRef, Entry, Kind, Report};
use topology::{Body, Corner, FaceGeometry, StableId, TopologyError};

pub(crate) const START_VERTEX: LayeredRole = LayeredRole::RingVertex { ring: 0 };
pub(crate) const START_EDGE: LayeredRole = LayeredRole::RingEdge { ring: 0 };
pub(crate) const END_EDGE: LayeredRole = LayeredRole::RingEdge { ring: 1 };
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

/// Makes the caps of a stack of one layer share the vertex of each corner that
/// stays where it is between two edges that move. `staying` has whether each corner
/// stays, and `end_cap` is the surface of the caps' end.
///
/// No operator draws an edge to a point, so the end cap's edge past the corner is
/// taken out, the upright goes into the edge before the corner, and the edge and
/// the cap are made again from the start's vertex.
pub(crate) fn share_staying_corners(
    built: LayeredBody,
    segments: &[Segment],
    staying: &[bool],
    end_cap: &LayeredSurface,
) -> Result<LayeredBody, LayeredError> {
    let (mut body, mut report) = built.into_parts();
    let corners = (0..segments.len()).filter(|&corner| {
        let before = corner.checked_sub(1).unwrap_or(segments.len() - 1);
        staying[corner] && !segments[before].still && !segments[corner].still
    });
    for corner in corners {
        let before = corner.checked_sub(1).unwrap_or(segments.len() - 1);
        let side = named(&report, Kind::Face, SIDE, corner)?;
        let side = body.faces().handle(side)?;
        let halfedge_on = |body: &Body, role, segment| {
            let edge = named(&report, Kind::Edge, role, segment)?;
            let halfedge = body.edges().get(body.edges().handle(edge)?)?.halfedge();
            Ok::<_, TopologyError>((halfedge, body.halfedges().get(halfedge)?.twin()))
        };
        let (one, other) = halfedge_on(&body, END_EDGE, corner)?;
        let on_cap = if face_of(&body, one)? == side {
            other
        } else {
            one
        };
        let (one, other) = halfedge_on(&body, START_EDGE, corner)?;
        let near = if face_of(&body, one)? == side {
            one
        } else {
            other
        };
        let (up, _) = halfedge_on(&body, UPRIGHT, corner)?;
        let cap = body.halfedges().get(on_cap)?;
        let next = cap.next();
        let far = body.halfedges().get(next)?.origin();
        body.kill_edge_face(on_cap, None)?;
        // A loop of one edge leaves the upright alone at its end.
        let alone = next == on_cap;
        if alone {
            body.kill_edge_vertex(up)?;
        } else {
            let down = body.halfedges().get(up)?.twin();
            let joined = body.join_edges_kill_vertex(down, segments[before].far())?;
            let joined = body.edges().id(body.halfedges().get(joined)?.edge())?;
            report.set(EntityRef::edge(joined), made(END_EDGE, before));
        }
        let mut to = near;
        let mut pcurves = Vec::new();
        if !alone {
            while body.halfedges().get(to)?.origin() != far {
                to = body.halfedges().get(to)?.next();
            }
            let mut halfedge = to;
            while halfedge != near {
                let moved = body.halfedges().get(halfedge)?;
                let edge = body.edges().id(moved.edge())?;
                let wanted = EntityRef::edge(edge);
                let mut entries = report.entries();
                let segment = entries
                    .find(|&(entity, _)| entity == wanted)
                    .map(|(_, entry)| entry);
                let Some(Entry::Made { request, .. }) = segment else {
                    return Err(TopologyError::StaleHandle.into());
                };
                let segment = request.first().and_then(|&k| segments.get(k));
                let segment = segment.ok_or(TopologyError::StaleHandle)?;
                pcurves.push(segment.on_cap.clone());
                halfedge = moved.next();
            }
        }
        let geometry = segments[corner].far();
        let face = FaceGeometry {
            surface: end_cap.surface.clone(),
            pcurves,
        };
        let (from, to) = (Corner::Before(near), Corner::Before(to));
        let out = body.make_edge_face(from, to, geometry, Some(face))?;
        let cap = face_of(&body, out)?;
        body.set_face_sense(cap, end_cap.same_sense)?;
        report.set(EntityRef::face(body.faces().id(cap)?), cap_entry());
        let edge = body.edges().id(body.halfedges().get(out)?.edge())?;
        report.set(EntityRef::edge(edge), made(END_EDGE, corner));
        let left = Inventory::of(&body);
        report.retain(|entity| left.contains(entity));
    }
    Ok(LayeredBody::from_parts(body, report))
}

fn cap_entry() -> Entry<LayeredRole> {
    Entry::Made {
        role: LayeredRole::EndCap,
        from: Default::default(),
        request: Default::default(),
    }
}

/// The entity of `kind` that was made as `role` for edge `segment` of the profile.
pub(crate) fn named(
    report: &Report<LayeredRole>,
    kind: Kind,
    role: LayeredRole,
    segment: usize,
) -> Result<StableId, TopologyError> {
    let wanted = made(role, segment);
    let mut entries = report.entries();
    let found = entries.find(|(entity, entry)| entity.kind == kind && **entry == wanted);
    let found = found.map(|(entity, _)| entity.id);
    found.ok_or(TopologyError::StaleHandle)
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
