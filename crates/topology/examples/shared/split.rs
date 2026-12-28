//! The change the `modify` example makes: splitting a square face in two
//! with a diagonal edge.
//!
//! Shared by the `modify` example and `tests/examples.rs`.

use geometry::{Curve, Frame, Line, Line2, Point2, Point3, Vector2};
use numeric::Tolerance;
use rcad_topology::{Body, Corner, EdgeGeometry, HalfEdge, Handle, LoopBoundary};
use records::SurfaceRecord;
use std::error::Error;
use std::sync::Arc;

/// Splits the first face that is a quadrilateral on a plane, with an edge
/// from the start of its loop's first halfedge to the start of its third.
///
/// The face should be convex, or the diagonal may leave it. Fails, leaving
/// `body` as it was, if no face fits.
pub fn split_a_square_face(body: &mut Body, tolerance: Tolerance) -> Result<(), Box<dyn Error>> {
    // Find the face, and its plane's frame.
    let mut found = None;
    for (_, face) in body.faces().iter() {
        let Some(SurfaceRecord::Plane { frame, .. }) = SurfaceRecord::of(face.surface()) else {
            continue;
        };
        let LoopBoundary::HalfEdges(first) = body.loops().get(face.outer_loop())?.boundary() else {
            continue;
        };
        let bound = halfedges(body, first)?;
        if bound.len() == 4 {
            let frame = Frame::new(frame.origin, frame.z_axis, frame.x_axis, tolerance)?;
            found = Some((bound, frame));
            break;
        }
    }
    let Some((bound, frame)) = found else {
        return Err("no face is a quadrilateral on a plane".into());
    };

    // The new edge runs between two opposite corners.
    let position = |h: Handle<HalfEdge>| -> Result<Point3, Box<dyn Error>> {
        let origin = body.halfedges().get(h)?.origin();
        Ok(body.vertices().get(origin)?.position())
    };
    let (from, to) = (position(bound[0])?, position(bound[2])?);
    let line = Line::between(from, to, tolerance)?;

    // Its p-curve on the plane: the same line, in the plane's (u, v). A plane
    // is not stretched, so a unit-speed line has a unit-speed p-curve. Both
    // halfedges are on this plane, so they share it.
    let uv = |p: Point3| {
        let offset = p - frame.origin();
        Point2::new(offset.dot(frame.x_axis()), offset.dot(frame.y_axis()))
    };
    let (a, b) = (uv(from), uv(to));
    let length = line.domain().length();
    let velocity = Vector2::new((b.u - a.u) / length, (b.v - a.v) / length);
    let pcurve = Arc::new(Line2::new(a, velocity, line.domain())?);
    let geometry = EdgeGeometry {
        curve: Arc::new(line),
        along: pcurve.clone(),
        against: pcurve,
    };

    // MEF. The new face, on the same plane since no `FaceGeometry` is given,
    // takes the halfedges from `to` round to `from`.
    body.make_edge_face(
        Corner::Before(bound[0]),
        Corner::Before(bound[2]),
        geometry,
        None,
    )?;
    Ok(())
}

/// The halfedges of a loop from `first`, following `next`.
fn halfedges(
    body: &Body,
    first: Handle<HalfEdge>,
) -> Result<Vec<Handle<HalfEdge>>, Box<dyn Error>> {
    let mut all = vec![first];
    loop {
        let next = body.halfedges().get(all[all.len() - 1])?.next();
        if next == first {
            return Ok(all);
        }
        all.push(next);
    }
}
