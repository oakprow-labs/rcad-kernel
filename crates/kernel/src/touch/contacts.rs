//! The contacts of faces that touch along a line inside both: there the line is
//! no edge of either body, and no arc. Anything else near the line is refused
//! as `TangentContact` (docs/plan.md P5-41).

use super::seams::{edges_of, from_line, is_on, off, runs_along, stood_faces};
use super::{Rules, Touch, beside, leans_too_far, near, side as face_of_side};
use crate::edge_contacts::{EdgeContact, Found, Lie, Place};
use crate::locate::{boundary_of, widened};
use crate::new_vertices::{NewVertex, NewVertexError};
use crate::{BooleanFault, EntityRef, Operand, PointInFace, locate_in_face};
use geometry::{Circle, Curve, Ellipse, Line, Point3};
use numeric::Tolerance;
use std::collections::BTreeMap;
use topology::{Body, Edge, Face, Handle, LoopBoundary, TopologyError};

/// How far from a vertex of the line, in bands, an edge that crosses the line
/// there may still be in the band: one at under about 20 degrees to the line is
/// not.
const CROSSING: f64 = 3.0;

/// An edge of one body that touches a face of the other, where a face beside the
/// edge touches that face.
pub(crate) struct Touched {
    /// The operand of the edge.
    side: usize,
    edge: Handle<Edge>,
    /// The two faces that touch, the first operand's first.
    faces: [Handle<Face>; 2],
    at: Point3,
    found: Found,
    touch: Touch,
    /// Whether a straight edge of one of the faces stands for the line: the
    /// contacts along it are the touch, and this one only names a refusal.
    stood: bool,
}

impl Touched {
    /// Whether the point is no vertex: a straight edge that crosses the line
    /// where a seam or an edge stands for it is cut where it crosses that one.
    pub(crate) fn crosses_stood(
        &self,
        curve: &(dyn Curve + Send + Sync),
    ) -> Result<bool, NewVertexError> {
        if !self.stood || !curve.as_any().is::<Line>() {
            return Ok(false);
        }
        let domain = curve.domain();
        let ends = [
            curve.evaluate(domain.start())?,
            curve.evaluate(domain.end())?,
        ];
        Ok(ends
            .into_iter()
            .any(|at| from_line(&self.touch, at) > self.touch.band))
    }

    /// `TangentContact` of the edge and the face that touch here.
    pub(crate) fn refusal(&self) -> BooleanFault {
        let (side, edge, face) = self.found;
        let mut names = [EntityRef::edge(edge), EntityRef::face(face)];
        if side == 1 {
            names.reverse();
        }
        let [first, second] = names;
        BooleanFault::TangentContact { first, second }
    }
}

/// The touch at a point of an edge that is inside `face` of the other body, if
/// one face beside the edge, and no more, touches it, and neither of the two has
/// a vertex within the band of the line (`<=`), unless a straight edge of one
/// of them runs along the line there. A point that is not `inside` the face is
/// taken only then. No case is known that needs the
/// refusal of a second touching face, or of a vertex that no edge ends at: both
/// are only defensive.
pub(crate) fn inside(
    bodies: [&Body; 2],
    (edge, faces_beside): (Handle<Edge>, &[Handle<Face>]),
    (face, at, place): (Handle<Face>, Point3, PointInFace),
    found: Found,
    rules: Rules,
) -> Result<Option<Touched>, NewVertexError> {
    let tolerance = rules.tolerance;
    let side = found.0;
    let (body, other) = (bodies[side], bodies[1 - side]);
    let mut touching = Vec::new();
    for &near in faces_beside {
        let Some(mut touch) = beside(body, [near], other, face, tolerance) else {
            continue;
        };
        let mut faces = [near, face];
        if side == 1 {
            faces.reverse();
            touch.outside.reverse();
        }
        touching.push((faces, touch));
    }
    let &[(faces, touch)] = touching.as_slice() else {
        return Ok(None);
    };
    let sides = [0, 1].map(|i| face_of_side(bodies[i], faces[i]));
    if let [Some(one), Some(two)] = sides
        && leans_too_far([one, two], tolerance)
    {
        return Ok(None);
    }
    let mut stood = false;
    for side in [0, 1].into_iter().filter(|_| rules.lines) {
        let [own, far] = [side, 1 - side].map(|i| (bodies[i], faces[i]));
        stood |= runs_along(own, far, &touch, tolerance)?;
    }
    if !stood {
        if place != PointInFace::Inside {
            return Ok(None);
        }
        for (body, face) in bodies.into_iter().zip(faces) {
            if corner_in_band(body, face, &touch)? {
                return Ok(None);
            }
        }
    }
    Ok(Some(Touched {
        side,
        edge,
        faces,
        at,
        found,
        touch,
        stood,
    }))
}

fn corner_in_band(body: &Body, face: Handle<Face>, touch: &Touch) -> Result<bool, TopologyError> {
    let boundary = boundary_of(body, face)?;
    let mut corners = boundary.lone;
    for halfedge in boundary.halfedges {
        corners.push(body.halfedges().get(halfedge)?.origin());
    }
    for corner in corners {
        if off(touch, body.vertices().get(corner)?.position()) <= touch.band {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the boundary of `face` comes into the band only near the vertices
/// where the edge that does so crosses the line.
fn crosses_only(
    body: &Body,
    face: Handle<Face>,
    side: Operand,
    (touch, ends): (&Touch, &[&NewVertex]),
    tolerance: Tolerance,
) -> Result<bool, NewVertexError> {
    for bound in std::iter::once(body.faces().get(face)?.outer_loop())
        .chain(body.faces().get(face)?.inner_loops().iter().copied())
    {
        let LoopBoundary::HalfEdges(first) = body.loops().get(bound)?.boundary() else {
            continue;
        };
        let mut halfedge = first;
        loop {
            let handle = body.halfedges().get(halfedge)?.edge();
            let on = |vertex: &&&NewVertex| {
                let mut edges = vertex.edges.iter();
                edges.any(|at| at.side == side && at.edge == handle)
            };
            let cuts: Vec<Point3> = ends.iter().filter(on).map(|v| v.position).collect();
            let curve = body.edges().get(handle)?.curve();
            if !comes_near_only_at(curve, touch, &cuts, tolerance)? {
                return Ok(false);
            }
            halfedge = body.halfedges().get(halfedge)?.next();
            if halfedge == first {
                break;
            }
        }
    }
    Ok(true)
}

/// Whether every point of a line, circle or ellipse that is within the band of
/// the touch is within [`CROSSING`] bands of one of `cuts`. Of any other curve
/// this is not told, and is `false`.
fn comes_near_only_at(
    curve: &(dyn Curve + Send + Sync),
    touch: &Touch,
    cuts: &[Point3],
    tolerance: Tolerance,
) -> Result<bool, NewVertexError> {
    let domain = curve.domain();
    let any = curve.as_any();
    // The fastest that a point runs along the curve, for its parameter.
    let speed = if let Some(circle) = any.downcast_ref::<Circle>() {
        circle.radius()
    } else if let Some(ellipse) = any.downcast_ref::<Ellipse>() {
        ellipse.x_radius().max(ellipse.y_radius())
    } else if any.is::<Line>() {
        curve
            .derivatives(domain.start(), 1)?
            .get(1)
            .map_or(0.0, |d| d.length())
    } else {
        return Ok(false);
    };
    let fine = (touch.band / 16.0).max(tolerance.linear());
    let mut parts = vec![(domain.start(), domain.end())];
    while let Some((from, to)) = parts.pop() {
        let middle = 0.5 * (from + to);
        let point = curve.evaluate(middle)?;
        let reach = speed * (to - from) / 2.0;
        if off(touch, point) - reach > touch.band {
            continue;
        }
        if reach > fine && from < middle && middle < to {
            parts.extend([(from, middle), (middle, to)]);
        } else if !cuts
            .iter()
            .any(|&cut| (point - cut).length() <= CROSSING * touch.band)
        {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Refuses two faces with a contact within the band of their line where another
/// edge of either comes into the band, other than where it crosses the line at
/// an end of such a contact.
fn stood_alone(
    bodies: [&Body; 2],
    vertices: &[NewVertex],
    contacts: &[EdgeContact],
    tolerance: Tolerance,
) -> Result<(), NewVertexError> {
    let mut pairs: BTreeMap<_, (_, Vec<&EdgeContact>)> = BTreeMap::new();
    for contact in contacts {
        for [f, g] in stood_faces(bodies, contact, vertices, tolerance)? {
            let ids = [bodies[0].faces().id(f)?, bodies[1].faces().id(g)?];
            let entry = pairs.entry(ids).or_insert(([f, g], Vec::new()));
            entry.1.push(contact);
        }
    }
    for (faces, over) in pairs.into_values() {
        let ends: Vec<&NewVertex> = (over.iter())
            .flat_map(|contact| contact.ends.map(|end| &vertices[end]))
            .collect();
        let [a, b] = [0, 1].map(|i| vertices[over[0].ends[i]].position);
        let Some(touch) = near(bodies, faces, a + (b - a) * 0.5, tolerance) else {
            continue;
        };
        // The boundaries are looked at from the first end to the last: past
        // them the line is off a face.
        let [start, end] = touch.line;
        let Ok(way) = (end - start).normalized() else {
            continue;
        };
        let stations = ends.iter().map(|v| (v.position - start).dot(way));
        let low = stations.clone().fold(f64::INFINITY, f64::min);
        let high = stations.fold(f64::NEG_INFINITY, f64::max);
        let touch = Touch {
            line: [low, high].map(|station| start + way * station),
            ..touch
        };
        for (i, operand) in [Operand::First, Operand::Second].into_iter().enumerate() {
            let along: Vec<_> = (over.iter())
                .filter_map(|contact| match contact.of[i] {
                    Place::On(edge) => Some(edge),
                    Place::In(_) => None,
                })
                .collect();
            for edge in edges_of(bodies[i], faces[i])? {
                if along.contains(&edge) {
                    continue;
                }
                let mut cuts = Vec::new();
                for &vertex in &ends {
                    if is_on(bodies[i], operand, edge, vertex)? {
                        cuts.push(vertex.position);
                    }
                }
                let curve = bodies[i].edges().get(edge)?.curve();
                if !comes_near_only_at(curve, &touch, &cuts, tolerance)? {
                    let (side, edge, face) = over[0].found;
                    let mut names = [EntityRef::edge(edge), EntityRef::face(face)];
                    if side == 1 {
                        names.reverse();
                    }
                    let [first, second] = names;
                    let fault = BooleanFault::TangentContact { first, second };
                    return Err(NewVertexError::Fault(fault));
                }
            }
        }
    }
    Ok(())
}

/// The contacts of the touches, one for each stretch of a line that is inside
/// both faces. `others` are the contacts along edges.
///
/// Some refusals here are only defensive, with no case known that needs them:
/// of a vertex on both faces that no touch gave, of one that is on two lines or
/// is a vertex of an operand, of a piece that is on the boundary of a face, of a
/// piece inside both faces that lacks a vertex at an end, of a vertex that no
/// stretch ends at, and of one that a contact along an edge also ends at. So is
/// passing over a piece under the tolerance at an end of a line.
pub(crate) fn contacts(
    bodies: [&Body; 2],
    touched: &[Touched],
    vertices: &[NewVertex],
    others: &[EdgeContact],
    rules: Rules,
) -> Result<Vec<EdgeContact>, NewVertexError> {
    let tolerance = rules.tolerance;
    let mut pairs: BTreeMap<_, Vec<&Touched>> = BTreeMap::new();
    for one in touched.iter().filter(|one| !one.stood) {
        let ids = [
            bodies[0].faces().id(one.faces[0])?,
            bodies[1].faces().id(one.faces[1])?,
        ];
        pairs.entry(ids).or_default().push(one);
    }
    if rules.lines {
        stood_alone(bodies, vertices, others, tolerance)?;
    }
    let mut taken = vec![false; vertices.len()];
    let mut made = Vec::new();
    for group in pairs.into_values() {
        let Some(first) = group.first() else {
            continue;
        };
        let (side, edge, face) = first.found;
        let refused = || NewVertexError::Fault(first.refusal());
        let faces = first.faces;
        let touch = &first.touch;
        // The vertex of each touched point: the nearest that is on its edge.
        let mut ends = Vec::new();
        for one in &group {
            let side = [Operand::First, Operand::Second][one.side];
            let on = vertices.iter().enumerate().filter(|(_, vertex)| {
                let mut edges = vertex.edges.iter();
                edges.any(|at| at.side == side && at.edge == one.edge)
            });
            let nearest = on.min_by(|(_, a), (_, b)| {
                let off = |v: &NewVertex| (v.position - one.at).length();
                off(a).total_cmp(&off(b))
            });
            ends.push(nearest.ok_or_else(refused)?.0);
        }
        ends.sort_unstable();
        ends.dedup();
        // No other vertex is on both faces, and none is an end of two lines.
        for (index, vertex) in vertices.iter().enumerate() {
            let on_both = [(Operand::First, faces[0]), (Operand::Second, faces[1])]
                .iter()
                .all(|of| vertex.faces.contains(of));
            let mine = ends.contains(&index);
            if on_both && !mine || mine && (taken[index] || !vertex.old.is_empty()) {
                return Err(refused());
            }
        }
        let [start, end] = touch.line;
        let along = (end - start).normalized().map_err(|_| refused())?;
        let station = |point: Point3| (point - start).dot(along);
        ends.sort_by(|&a, &b| {
            station(vertices[a].position).total_cmp(&station(vertices[b].position))
        });
        // The boundaries are looked at from the first vertex to the last: past
        // them the line is off a face, as is checked below.
        let at: Vec<&NewVertex> = ends.iter().map(|&end| &vertices[end]).collect();
        let (Some(low), Some(high)) = (at.first(), at.last()) else {
            return Err(refused());
        };
        let clipped = Touch {
            line: [low, high].map(|v| start + along * station(v.position)),
            ..*touch
        };
        for (i, operand) in [Operand::First, Operand::Second].into_iter().enumerate() {
            if !crosses_only(bodies[i], faces[i], operand, (&clipped, &at), tolerance)? {
                return Err(refused());
            }
        }
        // The line from its start, through the vertices, to its end.
        let mut stations = vec![(start, None)];
        stations.extend(ends.iter().map(|&end| (vertices[end].position, Some(end))));
        stations.push((end, None));
        let mut on_a_stretch = 0;
        let mut joined = vec![false; vertices.len()];
        for pair in stations.windows(2) {
            let [(from, a), (to, b)] = [pair[0], pair[1]];
            let length = station(to) - station(from);
            if length <= tolerance.linear() && (a.is_none() || b.is_none()) {
                continue;
            }
            let middle = from + (to - from) * 0.5;
            let mut places = [PointInFace::Outside; 2];
            for ((place, body), face) in places.iter_mut().zip(bodies).zip(faces) {
                let stored = a.and_then(|a| vertices[a].tolerance);
                *place = locate_in_face(body, face, middle, widened(tolerance, stored)?)?;
            }
            if places.contains(&PointInFace::Outside) {
                continue;
            }
            let (Some(a), Some(b), [PointInFace::Inside, PointInFace::Inside]) = (a, b, places)
            else {
                return Err(refused());
            };
            for end in [a, b] {
                on_a_stretch += usize::from(!joined[end]);
                joined[end] = true;
                taken[end] = true;
            }
            let lie = |i: usize| {
                if touch.outside[i] {
                    Lie::Outside
                } else {
                    Lie::Inside
                }
            };
            made.push(EdgeContact {
                ends: [a.min(b), a.max(b)],
                of: [Place::In(faces[0]), Place::In(faces[1])],
                crosses: false,
                sides: [[lie(0); 2], [lie(1); 2]],
                on: [None; 4],
                range: None,
                found: (side, edge, face),
            });
        }
        // A vertex of the line that no stretch ends at is a touch at a point,
        // and an edge that a contact runs along may leave one that has.
        let shared = |end: &usize| others.iter().any(|other| other.ends.contains(end));
        if on_a_stretch < ends.len() || ends.iter().any(shared) {
            return Err(refused());
        }
    }
    Ok(made)
}

#[cfg(test)]
mod tests;
