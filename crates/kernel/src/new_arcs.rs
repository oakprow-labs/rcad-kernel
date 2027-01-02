//! The new arcs of a boolean: the pieces of the curves where a face of one body
//! meets a face of the other, cut at the new vertices.

use crate::edge_contacts::{EdgeContact, Found, Lie, Place, on_face};
use crate::face_groups::face_of;
use crate::face_pairs::{FacePairError, faces_that_can_meet};
use crate::locate::{foot_on, parameter_on, widened};
use crate::new_vertices::NewVertex;
use crate::touch::{self, Rules};
use crate::{BooleanFault, EntityRef, LocateError, Operand, PointInFace, locate_in_face};
use geometry::{Curve, GeometryError, Line, Plane, Point3, Vector3};
use intersect::{
    Contact, IntersectError, IntersectionCurve, PointKind, SurfaceIntersection, intersect_surfaces,
};
use numeric::{Tolerance, coincident};
use topology::{Body, Face, Handle, TopologyError};

/// How many chords measure the length of a piece.
const CHORDS: u32 = 8;

/// A piece of the curve of two faces that is inside both. It is one object,
/// shared by both bodies.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub(crate) struct NewArc {
    /// A face of the first body and a face of the second.
    pub(crate) faces: [Handle<Face>; 2],
    /// The whole curve of the two faces, with its p-curve on each.
    pub(crate) curve: IntersectionCurve,
    /// The arc runs from `from` up to `to`. On a closed curve `to` may be past
    /// the end of the domain, by less than its length or just its length.
    pub(crate) from: f64,
    pub(crate) to: f64,
    /// The vertices at `from` and at `to`, as places in the list that was
    /// given; `None` for a whole closed curve with no vertex on it.
    pub(crate) ends: Option<[usize; 2]>,
    /// The tolerance that the edge of this arc must store so that it reaches
    /// its vertices, if it needs one.
    pub(crate) tolerance: Option<f64>,
}

impl NewArc {
    /// The point at `t`, between `from` and `to`.
    #[cfg(test)]
    pub(crate) fn point(&self, t: f64) -> Result<Point3, GeometryError> {
        point_of(&self.curve, t)
    }
}

/// Why the new arcs were not made.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum NewArcError {
    /// What the boolean reports.
    Fault(BooleanFault),
    /// The curves of these two surfaces cannot be had: they are not solved yet,
    /// or not within the tolerance.
    UnsupportedPair {
        first: EntityRef,
        second: EntityRef,
        error: IntersectError,
    },
    /// An internal fault: a piece inside both faces ends where there is no
    /// vertex.
    EndWithoutVertex {
        first: EntityRef,
        second: EntityRef,
        at: Point3,
    },
    /// An internal fault: the middle of a piece is on the boundary of a face,
    /// and not off the other.
    MidpointOnBoundary {
        first: EntityRef,
        second: EntityRef,
        at: Point3,
    },
    /// An internal fault: an odd number of arcs ends at a vertex, so one is
    /// missing, or a label of a contact there is wrong. What a boundary has
    /// inside the other body, and what it has outside, are bounded by closed
    /// curves.
    OddVertex {
        at: Point3,
    },
    Topology(TopologyError),
    Geometry(GeometryError),
    Locate(LocateError),
}

impl From<TopologyError> for NewArcError {
    fn from(e: TopologyError) -> Self {
        Self::Topology(e)
    }
}

impl From<GeometryError> for NewArcError {
    fn from(e: GeometryError) -> Self {
        Self::Geometry(e)
    }
}

impl From<LocateError> for NewArcError {
    fn from(e: LocateError) -> Self {
        Self::Locate(e)
    }
}

impl From<FacePairError> for NewArcError {
    fn from(e: FacePairError) -> Self {
        match e {
            FacePairError::UnsupportedSurface(face) => {
                Self::Fault(BooleanFault::UnsupportedSurface { face })
            }
            FacePairError::Topology(e) => e.into(),
            FacePairError::Geometry(e) => e.into(),
        }
    }
}

/// A face of each body.
struct Pair<'a> {
    bodies: [&'a Body; 2],
    faces: [Handle<Face>; 2],
    names: [EntityRef; 2],
}

/// A vertex on a curve.
struct Cut {
    parameter: f64,
    vertex: usize,
    /// The tolerance that the arc needs to reach the vertex.
    needs: Option<f64>,
}

/// The part of a curve of a pair that is over a contact of its two faces.
struct Stretch {
    from: f64,
    to: f64,
    /// The ends of the contact.
    ends: [Point3; 2],
    found: Found,
}

impl Stretch {
    /// How far `at` is from the line through the contact.
    fn off(&self, at: Point3) -> f64 {
        let [from, to] = self.ends;
        let along = to - from;
        let part = (at - from).dot(along) / along.dot(along);
        (at - (from + along * part)).length()
    }
}

/// The point at `t` of a curve, which on a closed one may be a turn past the
/// end of the domain.
fn point_of(curve: &IntersectionCurve, t: f64) -> Result<Point3, GeometryError> {
    let domain = curve.curve.domain();
    let t = if curve.closed && t > domain.end() {
        t - domain.length()
    } else {
        t
    };
    curve.curve.evaluate(t)
}

fn near(a: Point3, b: Point3, tolerance: Tolerance) -> Result<bool, GeometryError> {
    coincident([a.x, a.y, a.z], [b.x, b.y, b.z], tolerance).ok_or(GeometryError::Overflow)
}

/// Whether a piece is kept, from where its midpoint is in each face; `None` if
/// that cannot be told.
fn judged(first: PointInFace, second: PointInFace) -> Option<bool> {
    match (first, second) {
        (PointInFace::Outside, _) | (_, PointInFace::Outside) => Some(false),
        (PointInFace::Inside, PointInFace::Inside) => Some(true),
        _ => None,
    }
}

/// Whether a point of two surfaces is a fault, from its kind and from whether
/// both faces hold it, as [`judged`] tells.
fn refused_point(kind: PointKind, held: Option<bool>) -> bool {
    kind == PointKind::Crossing && held != Some(false)
}

impl Pair<'_> {
    fn places(&self, at: Point3, tolerance: Tolerance) -> Result<[PointInFace; 2], LocateError> {
        let place =
            |side: usize| locate_in_face(self.bodies[side], self.faces[side], at, tolerance);
        Ok([place(0)?, place(1)?])
    }

    /// Whether any of the places along a piece, its ends among them, is inside
    /// both faces.
    fn gets_inside(
        &self,
        curve: &IntersectionCurve,
        from: f64,
        to: f64,
        tolerance: Tolerance,
    ) -> Result<bool, NewArcError> {
        for i in 0..=CHORDS {
            let [a, b] = self.places(point_of(curve, along(from, to, i))?, tolerance)?;
            if judged(a, b) == Some(true) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The vertices that lie on both faces and on `curve`, along it. A vertex
    /// is on the curve if it is strictly within its tolerance of it, or that of
    /// an edge it is on.
    fn cuts(
        &self,
        curve: &IntersectionCurve,
        vertices: &[NewVertex],
        tolerance: Tolerance,
    ) -> Result<Vec<Cut>, NewArcError> {
        let mut cuts = Vec::new();
        for (index, vertex) in vertices.iter().enumerate() {
            let on = [(Operand::First, 0), (Operand::Second, 1)]
                .iter()
                .all(|&(side, i)| vertex.faces.contains(&(side, self.faces[i])));
            if !on {
                continue;
            }
            let own = widened(tolerance, vertex.tolerance)?;
            let mut reach = own;
            for at in &vertex.edges {
                let body = self.bodies[usize::from(at.side == Operand::Second)];
                reach = widened(reach, body.edges().get(at.edge)?.tolerance())?;
            }
            let parameter = match parameter_on(curve.curve.as_ref(), vertex.position, tolerance) {
                // A vertex of the other curve of the pair can be as near to two
                // places of this one.
                Err(LocateError::Geometry(GeometryError::AmbiguousNearest { .. }))
                    if !near(
                        vertex.position,
                        foot_on(curve.curve.as_ref(), vertex.position, tolerance)?,
                        reach,
                    )? =>
                {
                    continue;
                }
                found => found?,
            };
            let foot = curve.curve.evaluate(parameter)?;
            if !near(vertex.position, foot, reach)? {
                continue;
            }
            let needs = (!near(vertex.position, foot, own)?)
                .then(|| (foot - vertex.position).length().next_up());
            cuts.push(Cut {
                parameter,
                vertex: index,
                needs,
            });
        }
        cuts.sort_by(|a, b| a.parameter.total_cmp(&b.parameter));
        Ok(cuts)
    }

    /// Whether a contact of one operand is on the face of this pair: in it, or
    /// on an edge that bounds it.
    fn holds(&self, side: usize, place: Place) -> Result<bool, TopologyError> {
        let body = self.bodies[side];
        Ok(match place {
            Place::In(face) => face == self.faces[side],
            Place::On(edge) => {
                let halfedge = body.edges().get(edge)?.halfedge();
                let twin = body.halfedges().get(halfedge)?.twin();
                face_of(body, halfedge)? == self.faces[side]
                    || face_of(body, twin)? == self.faces[side]
            }
        })
    }

    /// For each curve of the pair, the parts of it that are over contacts of
    /// the two faces. A contact is over the straight curve nearest to it.
    fn stretches(
        &self,
        curves: &[IntersectionCurve],
        (vertices, contacts): (&[NewVertex], &[EdgeContact]),
        tolerance: Tolerance,
    ) -> Result<Vec<Vec<Stretch>>, NewArcError> {
        let mut stretches: Vec<Vec<Stretch>> = curves.iter().map(|_| Vec::new()).collect();
        for contact in contacts {
            let curved = contact.range.is_some();
            if curved || !(self.holds(0, contact.of[0])? && self.holds(1, contact.of[1])?) {
                continue;
            }
            let ends = contact.ends.map(|end| vertices[end].position);
            let middle = ends[0] + (ends[1] - ends[0]) * 0.5;
            let mut nearest: Option<(f64, usize)> = None;
            for (index, curve) in curves.iter().enumerate() {
                if curve.curve.as_any().is::<Line>() {
                    let foot = foot_on(curve.curve.as_ref(), middle, tolerance)?;
                    let off = (foot - middle).length();
                    if nearest.is_none_or(|(least, _)| off < least) {
                        nearest = Some((off, index));
                    }
                }
            }
            if let Some((_, index)) = nearest {
                let curve = curves[index].curve.as_ref();
                let a = parameter_on(curve, ends[0], tolerance)?;
                let b = parameter_on(curve, ends[1], tolerance)?;
                stretches[index].push(Stretch {
                    from: a.min(b),
                    to: a.max(b),
                    ends,
                    found: contact.found,
                });
            }
        }
        Ok(stretches)
    }

    /// The curved edges that are contacts of the two faces, each with the
    /// parameters that the contact has on it.
    fn rims(&self, contacts: &[EdgeContact]) -> Result<Vec<Rim<'_>>, TopologyError> {
        let mut rims = Vec::new();
        for contact in contacts {
            let Some(range) = contact.range else {
                continue;
            };
            if !(self.holds(0, contact.of[0])? && self.holds(1, contact.of[1])?) {
                continue;
            }
            for (body, place) in self.bodies.into_iter().zip(contact.of) {
                if let Place::On(edge) = place {
                    rims.push((body.edges().get(edge)?.curve(), range));
                }
            }
        }
        Ok(rims)
    }

    /// Whether a piece over a contact is that contact, which is no arc. The
    /// curve may be drawn off the edge where the faces are shallow, but not by
    /// more than the guard band (`>`): then, inside both of two planes, it is
    /// refused.
    fn is_contact(
        &self,
        curve: &IntersectionCurve,
        (from, to): (f64, f64),
        stretch: &Stretch,
        tolerance: Tolerance,
    ) -> Result<bool, NewArcError> {
        let at = point_of(curve, from + 0.5 * (to - from))?;
        if stretch.off(at) <= tolerance.guard_band() {
            return Ok(true);
        }
        let [a, b] = self.places(at, tolerance)?;
        let mut flat = true;
        for (body, face) in self.bodies.into_iter().zip(self.faces) {
            flat &= body.faces().get(face)?.surface().as_any().is::<Plane>();
        }
        if flat && judged(a, b) != Some(false) {
            return Err(NewArcError::Fault(on_face(stretch.found)));
        }
        Ok(false)
    }

    /// The arcs of one curve of the pair. `degrees` counts, for each vertex,
    /// the pieces that end there.
    fn arcs(
        &self,
        (curve, stretches, rims): (&IntersectionCurve, &[Stretch], &[Rim]),
        vertices: &[NewVertex],
        tolerance: Tolerance,
        arcs: &mut Vec<NewArc>,
        degrees: &mut [usize],
    ) -> Result<(), NewArcError> {
        let cuts = self.cuts(curve, vertices, tolerance)?;
        let mut left = pieces(curve, &cuts);
        for stretch in stretches {
            let mut outside = Vec::new();
            for (from, to, ends) in left {
                let (low, high) = (from.max(stretch.from), to.min(stretch.to));
                if low >= high || !self.is_contact(curve, (low, high), stretch, tolerance)? {
                    outside.push((from, to, ends));
                    continue;
                }
                if from < low {
                    outside.push((from, low, [ends[0], None]));
                }
                if high < to {
                    outside.push((high, to, [None, ends[1]]));
                }
            }
            left = outside;
        }
        for (from, to, ends) in left {
            if is_rim(rims, point_of(curve, from + 0.5 * (to - from))?, tolerance)? {
                continue;
            }
            if tolerance.is_zero(length(curve, from, to)?) {
                // Its two vertices are as one, so it joins what ends at them.
                if let [Some(a), Some(b)] = ends {
                    degrees[a.vertex] += 1;
                    degrees[b.vertex] += 1;
                }
                continue;
            }
            let at = point_of(curve, from + 0.5 * (to - from))?;
            let [a, b] = self.places(at, tolerance)?;
            let kept = judged(a, b);
            if kept == Some(false) {
                continue;
            }
            let [first, second] = self.names;
            if curve.contact == Contact::Tangent {
                let fault = BooleanFault::TangentContact { first, second };
                return Err(NewArcError::Fault(fault));
            }
            if kept.is_none() {
                // The patch of a surface may reach past its face, which leaves a
                // stub past the last vertex that stays along the boundary.
                let loose = !curve.closed && ends.iter().any(Option::is_none);
                if loose && !self.gets_inside(curve, from, to, tolerance)? {
                    continue;
                }
                return Err(NewArcError::MidpointOnBoundary { first, second, at });
            }
            let ends = match ends {
                [Some(a), Some(b)] => Some([a, b]),
                [None, None] if curve.closed => None,
                [a, _] => {
                    let loose = if a.is_none() { from } else { to };
                    let at = point_of(curve, loose)?;
                    return Err(NewArcError::EndWithoutVertex { first, second, at });
                }
            };
            for cut in ends.into_iter().flatten() {
                degrees[cut.vertex] += 1;
            }
            arcs.push(NewArc {
                faces: self.faces,
                curve: curve.clone(),
                from,
                to,
                ends: ends.map(|[a, b]| [a.vertex, b.vertex]),
                tolerance: ends
                    .into_iter()
                    .flatten()
                    .filter_map(|cut| cut.needs)
                    .reduce(f64::max),
            });
        }
        Ok(())
    }
}

/// The two faces of a contact along a line where faces only touch, which is
/// inside both.
fn touch_of(contact: &EdgeContact) -> Option<[Handle<Face>; 2]> {
    match contact.of {
        [Place::In(a), Place::In(b)] if !contact.crosses => Some([a, b]),
        _ => None,
    }
}

/// A curved edge and the parameters of a contact on it.
type Rim<'a> = (&'a (dyn Curve + Send + Sync), [f64; 2]);

/// Whether `at`, the middle of a piece, is on one of the contacts `rims`: within
/// the guard band of the edge (`<=`), and between the ends of the contact. The
/// foot of a middle past an end of an arc is clamped to it, so `at` is also less
/// than half the tolerance (`<`) from its foot along the edge: a piece shorter
/// than the tolerance is none.
fn is_rim(rims: &[Rim], at: Point3, tolerance: Tolerance) -> Result<bool, LocateError> {
    for &(curve, [from, to]) in rims {
        let t = parameter_on(curve, at, tolerance)?;
        let foot = curve.derivatives(t, 1)?;
        let off = at - foot.point();
        let tangent = foot.get(1).unwrap_or(Vector3::ZERO);
        let past = off.dot(tangent).abs();
        let beside = past < 0.5 * tolerance.linear() * tangent.length();
        if off.length() <= tolerance.guard_band() && beside && from <= t && t <= to {
            return Ok(true);
        }
    }
    Ok(false)
}

/// A part of a curve between two places where it is cut or ends.
type Piece<'a> = (f64, f64, [Option<&'a Cut>; 2]);

/// The pieces that the cuts make of a curve. On a closed curve the last one
/// runs across the seam to the first cut.
fn pieces<'a>(curve: &IntersectionCurve, cuts: &'a [Cut]) -> Vec<Piece<'a>> {
    let domain = curve.curve.domain();
    let whole = (domain.start(), domain.end(), [None, None]);
    let between = cuts.windows(2).map(|w| {
        let ends = [Some(&w[0]), Some(&w[1])];
        (w[0].parameter, w[1].parameter, ends)
    });
    let (Some(first), Some(last)) = (cuts.first(), cuts.last()) else {
        return vec![whole];
    };
    if curve.closed {
        let to = first.parameter + domain.length();
        let across = (last.parameter, to, [Some(last), Some(first)]);
        between.chain([across]).collect()
    } else {
        let head = (domain.start(), first.parameter, [None, Some(first)]);
        let tail = (last.parameter, domain.end(), [Some(last), None]);
        [head].into_iter().chain(between).chain([tail]).collect()
    }
}

/// The parameter `i` chords along a piece.
fn along(from: f64, to: f64, i: u32) -> f64 {
    if i == CHORDS {
        to
    } else {
        from + (to - from) * f64::from(i) / f64::from(CHORDS)
    }
}

/// The length of a piece, from below, by its chords.
fn length(curve: &IntersectionCurve, from: f64, to: f64) -> Result<f64, GeometryError> {
    let mut sum = 0.0;
    let mut last = point_of(curve, from)?;
    for i in 1..=CHORDS {
        let next = point_of(curve, along(from, to, i))?;
        sum += (next - last).length();
        last = next;
    }
    Ok(sum)
}

/// The arcs of a boolean of `first` and `second`: for each pair of faces that
/// can meet, the pieces of the curves of their surfaces, cut at `vertices`,
/// whose midpoints are inside both faces. A piece shorter than the tolerance
/// (`<`) is none, and nor is one with an end without a vertex that stays on a
/// boundary. They are in the order of the first face's ID, then the
/// second's, then the curve and the parameter on it. What is over a contact of
/// the two faces is that contact and no arc of theirs. Faces that a contact
/// lists as on one another have no arcs.
///
/// For each operand, the arcs and the `Inside` labels of the contacts that end
/// at a vertex are an even number, and so are the arcs and the `Outside`
/// labels: the first alone does not see an overlap that was read as `Outside`.
///
/// `vertices` and `contacts` are what
/// [`touching_contacts`](crate::edge_contacts::touching_contacts) gave for
/// these bodies at `tolerance`.
pub(crate) fn new_arcs(
    first: &Body,
    second: &Body,
    (vertices, contacts): (&[NewVertex], &[EdgeContact]),
    rules: impl Into<Rules>,
) -> Result<Vec<NewArc>, NewArcError> {
    let rules = rules.into();
    let tolerance = rules.tolerance;
    let mut arcs = Vec::new();
    let mut degrees = vec![0; vertices.len()];
    for (a, b) in faces_that_can_meet(first, second, tolerance)? {
        let mut on_one_another = contacts.iter().flat_map(|c| c.on.iter().flatten());
        if on_one_another.any(|&on| on == [a, b]) {
            continue;
        }
        // Two faces that touch have only their line, wherever the intersector
        // draws it: it parts nothing.
        if contacts.iter().filter_map(touch_of).any(|of| of == [a, b]) {
            continue;
        }
        // Nor do two with a seam or an edge that stands for their line, however
        // far from it the intersector draws one.
        let mut stood = false;
        for contact in contacts.iter().filter(|_| rules.lines) {
            stood |= touch::over([first, second], [a, b], contact, vertices, tolerance)?;
        }
        if stood {
            continue;
        }
        let pair = Pair {
            bodies: [first, second],
            faces: [a, b],
            names: [
                EntityRef::face(first.faces().id(a)?),
                EntityRef::face(second.faces().id(b)?),
            ],
        };
        let surfaces = [first.faces().get(a)?, second.faces().get(b)?].map(|f| f.surface());
        let [one, other] = pair.names;
        let found =
            intersect_surfaces(surfaces[0], surfaces[1], tolerance).map_err(
                |error| match error {
                    IntersectError::BudgetExceeded { .. } => {
                        NewArcError::Fault(BooleanFault::BudgetExceeded {})
                    }
                    IntersectError::Geometry(error) => NewArcError::Geometry(error),
                    error => NewArcError::UnsupportedPair {
                        first: one,
                        second: other,
                        error,
                    },
                },
            )?;
        if let SurfaceIntersection::Coincident { .. } = found {
            continue;
        }
        for point in found.points() {
            let [a, b] = pair.places(point.point, tolerance)?;
            if refused_point(point.kind, judged(a, b)) {
                return Err(NewArcError::Fault(BooleanFault::SingularIntersection {
                    first: one,
                    second: other,
                }));
            }
        }
        let stretches = pair.stretches(found.curves(), (vertices, contacts), tolerance)?;
        let rims = pair.rims(contacts)?;
        for (curve, stretches) in found.curves().iter().zip(&stretches) {
            pair.arcs(
                (curve, stretches, &rims),
                vertices,
                tolerance,
                &mut arcs,
                &mut degrees,
            )?;
        }
    }
    // An arc that ends where faces touch leaves the line there, which is not
    // solved yet.
    for contact in contacts {
        let Some([a, b]) = touch_of(contact) else {
            continue;
        };
        if contact.ends.iter().any(|&end| degrees[end] > 0) {
            return Err(NewArcError::Fault(BooleanFault::TangentContact {
                first: EntityRef::face(first.faces().id(a)?),
                second: EntityRef::face(second.faces().id(b)?),
            }));
        }
    }
    // An edge in a face of the other body parts what is inside from what is
    // outside as an arc does, and is counted by its labels.
    for side in 0..2 {
        for label in [Lie::Inside, Lie::Outside] {
            let mut count = degrees.clone();
            for contact in contacts {
                let labelled = contact.sides[side].iter().filter(|&&l| l == label);
                let labelled = labelled.count();
                for end in contact.ends {
                    count[end] += labelled;
                }
            }
            if let Some((vertex, _)) = vertices.iter().zip(count).find(|(_, n)| n % 2 == 1) {
                return Err(NewArcError::OddVertex {
                    at: vertex.position,
                });
            }
        }
    }
    Ok(arcs)
}

#[cfg(test)]
mod tests;
