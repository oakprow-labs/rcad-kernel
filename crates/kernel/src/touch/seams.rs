//! Seams and edges within the band of a touch. Such a one is within the
//! tolerance of the other surface all along, and stands for the line: there the
//! bend tells which face is outside the other, not the directions.

use super::{Touch, leans_too_far, side, touch};
use crate::edge_contacts::{EdgeContact, Place};
use crate::face_groups::face_of;
use crate::locate::locate_in_face;
use crate::new_vertices::{NewVertex, NewVertexError};
use crate::{Operand, PointInFace};
use geometry::{Line, Point3};
use numeric::Tolerance;
use topology::{Body, Edge, Face, Handle, TopologyError};

/// The distance from `point` to the line of the touch, between its ends.
pub(super) fn off(touch: &Touch, point: Point3) -> f64 {
    let [start, end] = touch.line;
    let along = end - start;
    let square = along.dot(along);
    let part = if square > 0.0 {
        ((point - start).dot(along) / square).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (point - (start + along * part)).length()
}

/// The touch of these faces of the two bodies, if they touch, do not lean too
/// far for it, and `at` is within its band (`<=`). The check of the lean is only
/// defensive: no case is known where an answer needs it.
pub(crate) fn near(
    bodies: [&Body; 2],
    faces: [Handle<Face>; 2],
    at: Point3,
    tolerance: Tolerance,
) -> Option<Touch> {
    let [Some(one), Some(two)] = [0, 1].map(|i| side(bodies[i], faces[i])) else {
        return None;
    };
    let found = touch([one, two], tolerance)?;
    (!leans_too_far([one, two], tolerance) && off(&found, at) <= found.band).then_some(found)
}

/// The faces of a body that a contact at `place` is on.
fn faces_at(body: &Body, place: Place) -> Result<[Handle<Face>; 2], TopologyError> {
    Ok(match place {
        Place::In(face) => [face; 2],
        Place::On(edge) => {
            let halfedge = body.edges().get(edge)?.halfedge();
            let twin = body.halfedges().get(halfedge)?.twin();
            [face_of(body, halfedge)?, face_of(body, twin)?]
        }
    })
}

/// Whether a straight contact is one of these two faces and runs within the
/// band of the line where they touch.
pub(crate) fn over(
    bodies: [&Body; 2],
    faces: [Handle<Face>; 2],
    contact: &EdgeContact,
    vertices: &[NewVertex],
    tolerance: Tolerance,
) -> Result<bool, TopologyError> {
    if contact.range.is_some() {
        return Ok(false);
    }
    for i in 0..2 {
        if !faces_at(bodies[i], contact.of[i])?.contains(&faces[i]) {
            return Ok(false);
        }
    }
    let [a, b] = contact.ends.map(|end| vertices[end].position);
    let middle = a + (b - a) * 0.5;
    Ok(near(bodies, faces, middle, tolerance).is_some())
}

/// The pairs of faces, one of each body, that a straight contact stands for the
/// line of.
pub(crate) fn stood_faces(
    bodies: [&Body; 2],
    contact: &EdgeContact,
    vertices: &[NewVertex],
    tolerance: Tolerance,
) -> Result<Vec<[Handle<Face>; 2]>, TopologyError> {
    let one = faces_at(bodies[0], contact.of[0])?;
    let other = faces_at(bodies[1], contact.of[1])?;
    let mut found = Vec::new();
    for f in one {
        for g in other {
            if !found.contains(&[f, g]) && over(bodies, [f, g], contact, vertices, tolerance)? {
                found.push([f, g]);
            }
        }
    }
    Ok(found)
}

/// The parts of an edge whose middles are looked for on the other face.
const PARTS: u32 = 64;

/// Whether a straight edge of `face` that is longer than the tolerance has both
/// ends within the band of the touch, and so runs along its line there, and is
/// on `other`, a face of the other body, at the middle of one of [`PARTS`] even
/// parts of it. An edge beside a line that is off that face stands for nothing.
/// Asking for both ends, not one, is only defensive: no case is known where an
/// answer needs it.
pub(super) fn runs_along(
    (body, face): (&Body, Handle<Face>),
    (other_body, other): (&Body, Handle<Face>),
    touch: &Touch,
    tolerance: Tolerance,
) -> Result<bool, NewVertexError> {
    for edge in edges_of(body, face)? {
        let curve = body.edges().get(edge)?.curve();
        if !curve.as_any().is::<Line>() {
            continue;
        }
        let domain = curve.domain();
        let [a, b] = [
            curve.evaluate(domain.start())?,
            curve.evaluate(domain.end())?,
        ];
        let [start, end] = touch.line;
        let along = (end - start).normalized().map(|way| (b - a).dot(way).abs());
        if along.is_ok_and(|along| along > tolerance.linear())
            && [a, b]
                .into_iter()
                .all(|at| from_line(touch, at) <= touch.band)
        {
            for part in 0..PARTS {
                let at = a + (b - a) * ((f64::from(part) + 0.5) / f64::from(PARTS));
                if locate_in_face(other_body, other, at, tolerance)? != PointInFace::Outside {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// The distance from `point` to the line of the touch, carried past its ends.
pub(super) fn from_line(touch: &Touch, point: Point3) -> f64 {
    let [start, end] = touch.line;
    let Ok(way) = (end - start).normalized() else {
        return (point - start).length();
    };
    (point - start).cross(way).length()
}

/// Whether `vertex` is on this edge of the operand `side`, inside it or at an
/// end.
pub(super) fn is_on(
    body: &Body,
    side: Operand,
    edge: Handle<Edge>,
    vertex: &NewVertex,
) -> Result<bool, TopologyError> {
    if vertex
        .edges
        .iter()
        .any(|at| at.side == side && at.edge == edge)
    {
        return Ok(true);
    }
    let halfedge = body.edges().get(edge)?.halfedge();
    let start = body.halfedges().get(halfedge)?;
    let ends = [start.origin(), body.halfedges().get(start.twin())?.origin()];
    let mut old = vertex.old.iter();
    Ok(old.any(|&(of, vertex)| of == side && ends.contains(&vertex)))
}

/// The edges of every loop of a face.
pub(super) fn edges_of(
    body: &Body,
    face: Handle<Face>,
) -> Result<Vec<Handle<Edge>>, TopologyError> {
    let mut edges = Vec::new();
    for halfedge in crate::locate::boundary_of(body, face)?.halfedges {
        edges.push(body.halfedges().get(halfedge)?.edge());
    }
    Ok(edges)
}
