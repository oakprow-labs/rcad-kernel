//! Cutting the edges of one operand of a boolean at its new vertices.

use crate::Operand;
use crate::locate::{LocateError, widened};
use crate::new_vertices::NewVertex;
use geometry::{GeometryError, ParameterRange, Point3};
use numeric::{Tolerance, coincident};
use std::collections::BTreeMap;
use topology::{
    Body, Edge, EdgeGeometry, Entity, HalfEdge, Handle, StableId, TopologyError, Vertex,
};

/// An operand with its edges cut.
pub(crate) struct SplitEdges {
    /// A copy of the operand, on its ID source. Each piece of an edge that was
    /// cut names that edge as its one parent.
    pub(crate) body: Body,
    /// For each new vertex, its vertex in `body`, or `None` if it has none on
    /// this operand. A vertex the operand already had keeps its own position
    /// and tolerance, not those of the new vertex.
    pub(crate) vertices: Vec<Option<Handle<Vertex>>>,
}

/// Why the edges were not cut. Each edge is named by its ID in the operand.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum SplitError {
    /// The curve is not at the vertex's position at the parameter given for it.
    OffEdge {
        edge: StableId,
    },
    /// The vertex is already elsewhere on this operand, so cutting the edge
    /// would put a second one at the same place.
    SecondVertex {
        edge: StableId,
    },
    /// The position is at an end of the edge, and the parameter is not: the
    /// curve leaves that end and comes back.
    ThroughEnd {
        edge: StableId,
    },
    Topology(TopologyError),
    Geometry(GeometryError),
    Locate(LocateError),
}

impl From<TopologyError> for SplitError {
    fn from(e: TopologyError) -> Self {
        Self::Topology(e)
    }
}

impl From<GeometryError> for SplitError {
    fn from(e: GeometryError) -> Self {
        Self::Geometry(e)
    }
}

impl From<LocateError> for SplitError {
    fn from(e: LocateError) -> Self {
        Self::Locate(e)
    }
}

/// One new vertex on one edge.
struct Cut {
    parameter: f64,
    /// Its place in the list of new vertices.
    vertex: usize,
}

/// Whether the two are one point: strictly within the tolerance, as
/// `validate()` has two vertices.
fn at_point(a: Point3, b: Point3, tolerance: Tolerance) -> bool {
    coincident([a.x, a.y, a.z], [b.x, b.y, b.z], tolerance) == Some(true)
}

/// The vertex at the end of `edge` that `new`, at `parameter` of its curve, is
/// already at, or `None` if the edge is to be cut there.
fn end_at(
    body: &Body,
    edge: Handle<Edge>,
    id: StableId,
    new: &NewVertex,
    parameter: f64,
    tolerance: Tolerance,
) -> Result<Option<Handle<Vertex>>, SplitError> {
    let edge = body.edges().get(edge)?;
    let curve = edge.curve();
    let domain = curve.domain();
    let own = widened(tolerance, new.tolerance)?;
    let off = SplitError::OffEdge { edge: id };
    if !(domain.start()..=domain.end()).contains(&parameter)
        || !at_point(
            curve.evaluate(parameter)?,
            new.position,
            widened(own, edge.tolerance())?,
        )
    {
        return Err(off);
    }
    let first = body.halfedges().get(edge.halfedge())?;
    let last = body.halfedges().get(first.twin())?;
    let mut through = false;
    for (vertex, end) in [
        (first.origin(), domain.start()),
        (last.origin(), domain.end()),
    ] {
        let found = body.vertices().get(vertex)?;
        let at = widened(own, found.tolerance())?;
        if !at_point(new.position, found.position(), at) {
            continue;
        }
        // The stretch between must stay at the vertex too.
        let between = curve.evaluate(end + (parameter - end) / 2.0)?;
        if at_point(between, found.position(), at) {
            return Ok(Some(vertex));
        }
        through = true;
    }
    if through {
        return Err(SplitError::ThroughEnd { edge: id });
    }
    Ok(None)
}

/// The shapes of the part of `edge` on `range`, at the parameter they have.
fn part(
    body: &Body,
    edge: Handle<Edge>,
    range: ParameterRange,
    tolerance: Tolerance,
) -> Result<EdgeGeometry, SplitError> {
    let edge = body.edges().get(edge)?;
    let along = body.halfedges().get(edge.halfedge())?;
    let against = body.halfedges().get(along.twin())?;
    // A free side has no p-curve, and drops the one it is given.
    let either = [along.pcurve(), against.pcurve()];
    let either = either.into_iter().flatten().next();
    let either = either.ok_or(TopologyError::FreeHalfEdge)?;
    let restricted = |side: &HalfEdge| side.pcurve().unwrap_or(either).restricted(range);
    Ok(EdgeGeometry {
        curve: edge.curve().restricted(range, tolerance)?,
        along: restricted(along)?,
        against: restricted(against)?,
    })
}

/// Splits `edge` at `parameter`, keeping the markers of collapsed sides at its
/// ends. Returns the halfedge from the new vertex to the old end.
fn split_at(
    body: &mut Body,
    edge: Handle<Edge>,
    parameter: f64,
    position: Point3,
    tolerance: Tolerance,
) -> Result<Handle<HalfEdge>, SplitError> {
    let old = body.edges().get(edge)?;
    let domain = old.curve().domain();
    let h = old.halfedge();
    let out = body.halfedges().get(h)?;
    let t = out.twin();
    let corners = [h, out.next(), t, body.halfedges().get(t)?.next()];
    let first = ParameterRange::new(domain.start(), parameter)?;
    let second = ParameterRange::new(parameter, domain.end())?;
    let first = part(body, edge, first, tolerance)?;
    let second = part(body, edge, second, tolerance)?;

    // The operator refuses a marked corner: take the markers off and put them
    // back on the halfedges that start where the old ones did.
    let mut markers = Vec::new();
    for corner in corners {
        if let Some(marker) = body.remove_collapsed_side(corner)? {
            markers.push((corner, marker));
        }
    }
    let h2 = body.split_edge_make_vertex(edge, position, first, second)?;
    let h1 = body.halfedges().get(h2)?.prev();
    let t2 = body.halfedges().get(h2)?.twin();
    for (corner, marker) in markers {
        let corner = match corner {
            x if x == h => h1,
            x if x == t => t2,
            x => x,
        };
        body.set_collapsed_side(corner, marker)?;
    }
    Ok(h2)
}

/// A copy of `body`, the operand `side`, with each edge cut at the new vertices
/// that are on it. A new vertex at an end of an edge cuts nothing: it is the
/// vertex there. It is at the end if it is strictly within the tolerance of the
/// vertex, at the larger of the session's and their stored ones, so that a cut
/// exactly at the tolerance is made. The result does not depend on the order of
/// `vertices`.
///
/// `body` is left as it was, also where this fails.
pub(crate) fn split_edges(
    body: &Body,
    side: Operand,
    vertices: &[NewVertex],
    tolerance: Tolerance,
) -> Result<SplitEdges, SplitError> {
    let mut made = vec![None; vertices.len()];
    let mut cuts: BTreeMap<StableId, (Handle<Edge>, Vec<Cut>)> = BTreeMap::new();
    for (vertex, new) in vertices.iter().enumerate() {
        made[vertex] = new.old.iter().find(|&&(s, _)| s == side).map(|&(_, v)| v);
        for on in new.edges.iter().filter(|on| on.side == side) {
            let id = body.edges().id(on.edge)?;
            let parameter = on.parameter;
            let (_, of_edge) = cuts.entry(id).or_insert((on.edge, Vec::new()));
            of_edge.push(Cut { parameter, vertex });
        }
    }

    let mut body = body.duplicate();
    for (id, (edge, mut of_edge)) in cuts {
        // By position and tolerance too, so that the order they were given in
        // never shows. The looser of two at one point comes first.
        of_edge.sort_by(|a, b| {
            let [v, w] = [a, b].map(|cut| &vertices[cut.vertex]);
            let [p, q] = [v.position, w.position];
            let along = a.parameter.total_cmp(&b.parameter);
            along
                .then(p.x.total_cmp(&q.x))
                .then(p.y.total_cmp(&q.y))
                .then(p.z.total_cmp(&q.z))
                .then_with(|| {
                    w.tolerance
                        .unwrap_or(0.0)
                        .total_cmp(&v.tolerance.unwrap_or(0.0))
                })
        });
        // The cuts run up the curve, so the next one is on the last piece.
        let mut last = edge;
        let mut pieces = Vec::new();
        for cut in of_edge {
            let new = &vertices[cut.vertex];
            let end = end_at(&body, last, id, new, cut.parameter, tolerance)?;
            if made[cut.vertex].is_some_and(|already| end != Some(already)) {
                return Err(SplitError::SecondVertex { edge: id });
            }
            if let Some(end) = end {
                made[cut.vertex] = Some(end);
                continue;
            }
            let h2 = split_at(&mut body, last, cut.parameter, new.position, tolerance)?;
            let second = body.halfedges().get(h2)?;
            let (middle, next) = (second.origin(), second.edge());
            let first = body.halfedges().get(second.prev())?.edge();
            body.set_vertex_tolerance(middle, new.tolerance)?;
            made[cut.vertex] = Some(middle);
            pieces.push(first);
            last = next;
        }
        if !pieces.is_empty() {
            pieces.push(last);
        }
        for piece in pieces {
            body.set_parents(Entity::Edge(piece), &[id])?;
        }
    }
    Ok(SplitEdges {
        body,
        vertices: made,
    })
}

#[cfg(test)]
mod tests;
