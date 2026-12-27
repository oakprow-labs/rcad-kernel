//! Closes a stack to a ring, for a full turn of a profile clear of the axis.

use crate::check::Inventory;
use crate::layered::{LayeredBody, LayeredError, LayeredPart, LayeredRole, face_of};
use crate::on_axis::{edges, made};
use crate::report::EntityRef;
use topology::{Corner, EdgeGeometry};

/// Makes the two caps of a stack of `layers` layers, which are on one surface, into
/// the side of one more layer: from the last ring on to the first. Every ring is one
/// closed edge, so the layer has one upright, `seam`.
///
/// The seam gets its name as part of that layer. The side is still the end cap.
pub(crate) fn close_to_ring(
    built: LayeredBody,
    layers: usize,
    seam: EdgeGeometry,
) -> Result<LayeredBody, LayeredError> {
    let (mut body, mut report) = built.into_parts();
    // The halfedge on the face past a ring.
    let past = |ring| {
        let found = edges(&report, LayeredRole::RingEdge { ring });
        let [(_, id)] = found[..] else {
            return Err(LayeredError::WrongCount {
                part: LayeredPart::RingEdges { ring },
                found: found.len(),
                expected: 1,
            });
        };
        Ok(body.edges().get(body.edges().handle(id)?)?.halfedge())
    };
    let on_start = body.halfedges().get(past(0)?)?.twin();
    let on_end = past(layers)?;
    let side = face_of(&body, on_end)?;
    body.kill_face_make_handle(on_start, side, None)?;
    let (from, to) = (Corner::Before(on_end), Corner::Before(on_start));
    let up = body.make_edge_kill_hole(from, to, seam)?;
    let up = body.edges().id(body.halfedges().get(up)?.edge())?;
    let left = Inventory::of(&body);
    report.retain(|entity| left.contains(entity));
    report.set(
        EntityRef::edge(up),
        made(LayeredRole::Upright { layer: layers }, 0),
    );
    Ok(LayeredBody::from_parts(body, report))
}
