//! The stretches where an edge of one operand of a boolean runs along a face or
//! an edge of the other, and whether the two bodies cross there or only touch.

use crate::face_groups::choose::{Side, choice};
use crate::face_groups::face_of;
use crate::locate::{boundary_of, foot_on, parameter_on, widened};
use crate::new_vertices::{Near, NewVertex, NewVertexError, circles_apart, new_vertices_along};
use crate::split_faces::{SplitFaces, TouchedStretch};
use crate::touch::{self, Rules};
use crate::{
    BooleanFault, EntityRef, Kind, LocateError, Operand, Operation, PointInFace, locate_in_face,
};
use geometry::{
    Circle, Cylinder, Line, ParameterRange, Plane, Point3, Surface, SurfaceNearest, Vector3,
};
use numeric::Tolerance;
use std::collections::BTreeMap;
use topology::{Body, Edge, Face, Handle, StableId, TopologyError};

mod walls;

pub(crate) use walls::one_wall;

const SIDES: [Operand; 2] = [Operand::First, Operand::Second];

/// Where a contact is on one of the operands.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Place {
    In(Handle<Face>),
    On(Handle<Edge>),
}

/// Where a face at a contact goes, as seen from the other operand.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Lie {
    Inside,
    Outside,
    /// On a face of the other: with both solids on one side of the two if
    /// `same`, and with one on each side if not.
    On {
        same: bool,
    },
}

/// For each operand, its two faces at a contact.
type Sides = [[Lie; 2]; 2];

/// Pairs of faces, one of each operand, that lie on one another. Two faces of
/// each operand make four pairs at most.
type OnPairs = [Option<[Handle<Face>; 2]>; 4];

/// A stretch between two new vertices that is on both bodies.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub(crate) struct EdgeContact {
    /// Indices into the new vertices, ascending.
    pub(crate) ends: [usize; 2],
    /// Where it is on the first operand and on the second.
    pub(crate) of: [Place; 2],
    /// Whether it is an arc: a face of one is on a face of the other there, or
    /// the boundaries cross. If not, they only touch, as they are also taken to
    /// where [`part_nothing`] or [`parts_nothing`] says so.
    pub(crate) crosses: bool,
    /// For each operand, its faces on the left and on the right of the arc's
    /// curve, which is the first operand's edge if it has one, else the
    /// second's.
    pub(crate) sides: Sides,
    /// The pairs of faces that are on one another there.
    pub(crate) on: OnPairs,
    /// The parameters at the ends on a curved edge, `None` for a straight one.
    pub(crate) range: Option<[f64; 2]>,
    /// The edge and the face it was first found on, which a refusal names.
    pub(crate) found: Found,
}

impl EdgeContact {
    /// The point in the middle of the contact: on its curve if it is a curved
    /// edge, and else half way between the `ends`.
    pub(crate) fn middle(
        &self,
        bodies: [&Body; 2],
        [a, b]: [Point3; 2],
    ) -> Result<Point3, LocateError> {
        let (side, ..) = self.found;
        if let (Some([from, to]), Place::On(edge)) = (self.range, self.of[side]) {
            let curve = bodies[side].edges().get(edge)?.curve();
            return Ok(curve.evaluate(0.5 * (from + to))?);
        }
        Ok(a + (b - a) * 0.5)
    }
}

/// An operand, an edge of it and a face of the other, as their places in the
/// order of the operands and of the IDs.
pub(crate) type Found = (usize, StableId, StableId);

/// The names of the edge and the face of [`Found`], as `EdgeOnFace`.
pub(crate) fn on_face((_, edge, face): Found) -> BooleanFault {
    BooleanFault::EdgeOnFace {
        edge: EntityRef::edge(edge),
        face: EntityRef::face(face),
    }
}

/// The new vertices of a boolean of `first` and `second`, and the stretches
/// where the two touch without crossing, or cross along a straight edge of one
/// that is inside a face of the other or on an edge of it, or along a circle or
/// ellipse edge inside a flat face, or along a circle edge of both. Bodies that
/// cross along an edge that leans where a face there is curved (see [`is_arc`]),
/// or along edges that part before the end of the stretch, are `EdgeOnFace`, as
/// are bodies with faces on one another that [`edge_contacts`] refuses, and
/// bodies whose walls leave a shared rim together (see
/// [`walls_leave_together`]) or part from a rim inside a wall (see
/// [`wall_parts`]). A seam inside a wall of the other that parts nothing (see
/// [`parts_nothing`]) is only touched, and one on a seam may lean.
pub(crate) fn touching_contacts(
    first: &Body,
    second: &Body,
    rules: impl Into<Rules>,
) -> Result<(Vec<NewVertex>, Vec<EdgeContact>), NewVertexError> {
    let rules = rules.into();
    let tolerance = rules.tolerance;
    let found = edge_contacts(first, second, rules)?;
    touching_among([first, second], found, tolerance)
}

/// [`touching_contacts`] of the contacts that were `found`.
fn touching_among(
    [first, second]: [&Body; 2],
    (vertices, mut contacts): (Vec<NewVertex>, Vec<EdgeContact>),
    tolerance: Tolerance,
) -> Result<(Vec<NewVertex>, Vec<EdgeContact>), NewVertexError> {
    let mut refused = Vec::new();
    for contact in &mut contacts {
        let seam = parts_nothing([first, second], contact, tolerance)?;
        if seam && contact.of.iter().any(|at| matches!(at, Place::In(_))) {
            contact.crosses = false;
        }
        let uncut = contact.crosses
            && (!has_ends(contact, &vertices)
                || !seam && !is_arc([first, second], contact.of, tolerance)?);
        if uncut
            || wall_parts([first, second], contact)?
            || walls_leave_together([first, second], contact, &vertices, tolerance)?
        {
            refused.push(contact.found);
        }
    }
    if let Some(&found) = refused.iter().min() {
        return Err(NewVertexError::Fault(on_face(found)));
    }
    Ok((vertices, contacts))
}

/// Whether a contact has nothing to part: both faces of each body there are on
/// a face of the other, and it is the same two faces all the way, walls that are
/// one. That is a seam of one body inside a wall of the other, or on its seam.
fn parts_nothing(
    bodies: [&Body; 2],
    contact: &EdgeContact,
    tolerance: Tolerance,
) -> Result<bool, NewVertexError> {
    let mut lies = contact.sides.iter().flatten();
    let all_on = lies.all(|lie| matches!(lie, Lie::On { .. }));
    let mut pairs = contact.on.iter().flatten();
    let Some(&pair) = pairs.next() else {
        return Ok(false);
    };
    Ok(all_on && pairs.all(|&other| other == pair) && one_wall(bodies, pair, tolerance)?)
}

/// Whether a contact is a rim inside a wall that is not on a wall beside the
/// rim. The two part further on, and the labels, taken at the rim, tell nothing
/// about that.
fn wall_parts(bodies: [&Body; 2], contact: &EdgeContact) -> Result<bool, NewVertexError> {
    if contact.range.is_none() || contact.on.iter().any(Option::is_some) {
        return Ok(false);
    }
    for (body, place) in bodies.into_iter().zip(contact.of) {
        if let Place::In(face) = place
            && body.faces().get(face)?.surface().as_any().is::<Cylinder>()
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether a contact is a rim on a rim that a wall of each operand leaves the
/// same way along the axis, without being on one another there. Such walls part
/// further on, and the labels, taken at the rim, tell nothing about that. Walls
/// that are on one another and got past [`lifted`] are one.
fn walls_leave_together(
    bodies: [&Body; 2],
    contact: &EdgeContact,
    vertices: &[NewVertex],
    tolerance: Tolerance,
) -> Result<bool, NewVertexError> {
    let ([Place::On(first), Place::On(_)], Some(_)) = (contact.of, contact.range) else {
        return Ok(false);
    };
    let ends = contact.ends.map(|end| vertices[end].position);
    let middle = contact.middle(bodies, ends)?;
    let curve = bodies[0].edges().get(first)?.curve();
    let along = curve.tangent(parameter_on(curve, middle, tolerance)?, tolerance)?;
    let along = along.normalized()?;
    let mut walls = [[None; 2]; 2];
    for side in 0..2 {
        let faces = ways(bodies[side], contact.of[side], along, middle, tolerance)?;
        for (wall, (face, way)) in walls[side].iter_mut().zip(faces) {
            let surface = bodies[side].faces().get(face)?.surface();
            *wall = surface.as_any().is::<Cylinder>().then_some((face, way));
        }
    }
    let [one, two] = walls;
    let apart = |f, g| !contact.on.contains(&Some([f, g]));
    Ok(one.into_iter().flatten().any(|(f, a)| {
        let mut others = two.into_iter().flatten();
        others.any(|(g, b)| a.dot(b) > 0.0 && apart(f, g))
    }))
}

/// Marks the contacts that part nothing in `operation` as only touched. In a
/// subtraction, those where each body does one thing with both its sides: what
/// only the tool would part, as round the foot of a tool that stands on the
/// target, is no arc, and leaves no mark on the target.
pub(crate) fn part_nothing(operation: Operation, contacts: &mut [EdgeContact]) {
    if operation != Operation::Subtraction {
        return;
    }
    for contact in contacts {
        let mut parted = contact.sides.iter().zip(SIDES);
        contact.crosses &= parted.any(|(&[left, right], operand)| {
            let of = |lie: Lie| choice(operation, operand, Side::from(lie));
            of(left) != of(right)
        });
    }
}

/// Whether each edge that a contact is on has both its vertices, so that it is
/// cut there. A stretch is found along one edge, and another within the
/// tolerance of its middle can part from it before the end.
fn has_ends(contact: &EdgeContact, vertices: &[NewVertex]) -> bool {
    contact.of.iter().zip(SIDES).all(|(place, side)| {
        let Place::On(edge) = *place else {
            return true;
        };
        let cuts = |end: usize| {
            let mut edges = vertices[end].edges.iter();
            edges.any(|at| at.side == side && at.edge == edge)
        };
        contact.ends.into_iter().all(cuts)
    })
}

/// Whether a crossing contact can be an arc: an edge of one operand inside a
/// face of the other, or on an edge of it. A curved edge is found in a flat face,
/// which it runs along, a circle also inside a wall, and along a curved edge only
/// a circle along a circle. All are arcs here, so a circle inside a wall passes.
/// What stops it is [`wall_parts`], or [`edge_contacts`] where the walls are on
/// one another. Where a face at the contact is curved, a straight edge must also
/// run along the face, or two along each other, strictly within the angular
/// tolerance: one that leans by more is left by the lines in which the faces
/// cross, and those are not solved.
fn is_arc(
    bodies: [&Body; 2],
    of: [Place; 2],
    tolerance: Tolerance,
) -> Result<bool, NewVertexError> {
    let mut flat = true;
    let mut runs = [None; 2];
    for (side, place) in of.into_iter().enumerate() {
        let body = bodies[side];
        let faces = match place {
            Place::In(face) => [face; 2],
            Place::On(edge) => {
                let edge = body.edges().get(edge)?;
                let curve = edge.curve();
                if !curve.as_any().is::<Line>() {
                    return Ok(true);
                }
                let domain = curve.domain();
                let run = curve.evaluate(domain.end())? - curve.evaluate(domain.start())?;
                runs[side] = Some(run.normalized()?);
                let twin = body.halfedges().get(edge.halfedge())?.twin();
                [face_of(body, edge.halfedge())?, face_of(body, twin)?]
            }
        };
        for face in faces {
            flat &= body.faces().get(face)?.surface().as_any().is::<Plane>();
        }
    }
    if flat {
        return Ok(true);
    }
    // The sine of the angle between the edge and what it runs along.
    let lean = match (runs, of) {
        ([Some(one), Some(two)], _) => one.cross(two).length(),
        ([Some(along), None], [_, Place::In(face)]) => lean(bodies[1], face, along)?,
        ([None, Some(along)], [Place::In(face), _]) => lean(bodies[0], face, along)?,
        _ => return Ok(false),
    };
    Ok(lean < tolerance.angular())
}

/// The sine of the angle between the unit vector `along` and a plane, or the
/// axis of a cylinder.
fn lean(body: &Body, face: Handle<Face>, along: Vector3) -> Result<f64, NewVertexError> {
    let any = body.faces().get(face)?.surface().as_any();
    if let Some(plane) = any.downcast_ref::<Plane>() {
        Ok(along.dot(plane.frame().z_axis()).abs())
    } else if let Some(cylinder) = any.downcast_ref::<Cylinder>() {
        Ok(along.cross(cylinder.frame().z_axis()).length())
    } else {
        Err(LocateError::UnsupportedSurface.into())
    }
}

/// Tells each split operand the stretches that the other body touches inside
/// its faces, where no arc runs, so that no point that places a group is there,
/// and which of its faces are on which of the other's.
pub(crate) fn keep_off(
    operands: [&Body; 2],
    splits: [&mut SplitFaces; 2],
    contacts: &[EdgeContact],
    vertices: &[NewVertex],
    tolerance: Tolerance,
) -> Result<(), NewVertexError> {
    for (side, split) in splits.into_iter().enumerate() {
        for contact in contacts {
            for (index, pair) in contact.on.iter().enumerate() {
                // The first operand's labels are never turned round, so the
                // face of the pair on its left is the one of index 0.
                let (Some(mut faces), Lie::On { same }) = (*pair, contact.sides[0][index / 2])
                else {
                    continue;
                };
                faces.swap(0, side);
                let other = operands[1 - side].faces().id(faces[1])?;
                let pair = [operands[side].faces().id(faces[0])?, other];
                split.overlaps.insert(pair, same);
            }
        }
        for contact in contacts.iter().filter(|contact| !contact.crosses) {
            let Place::In(face) = contact.of[side] else {
                continue;
            };
            let [a, b] = contact.ends.map(|end| &vertices[end]);
            let curve = match (contact.range, contact.of[1 - side]) {
                (Some([from, to]), Place::On(edge)) => {
                    let whole = operands[1 - side].edges().get(edge)?.curve();
                    Some(whole.restricted(ParameterRange::new(from, to)?, tolerance)?)
                }
                _ => None,
            };
            split.stretches.push(TouchedStretch {
                face: operands[side].faces().id(face)?,
                ends: [a.position, b.position],
                curve,
                tolerance: a.tolerance.into_iter().chain(b.tolerance).reduce(f64::max),
            });
        }
    }
    Ok(())
}

/// The new vertices of a boolean of `first` and `second`, and the contacts
/// between them, in the order of their ends. Straight edges have contacts, and
/// so do circle and ellipse edges that lie in a flat face, and circle edges
/// that lie in a wall or run along a circle edge of the other. Any other curved
/// edge that shares a stretch with a face is `EdgeOnFace`, as is a contact that
/// only a stored tolerance makes. So are faces on one another, where any two of
/// them are neither planes nor walls of one cylinder.
pub(crate) fn edge_contacts(
    first: &Body,
    second: &Body,
    rules: impl Into<Rules>,
) -> Result<(Vec<NewVertex>, Vec<EdgeContact>), NewVertexError> {
    let rules = rules.into();
    let tolerance = rules.tolerance;
    let (vertices, contacts) = contacts_along(first, second, rules, true, |_, _| Ok(()))?;
    let bodies = [first, second];
    for contact in &contacts {
        if !lifted(bodies, contact, tolerance)? {
            // The first contact with faces on one another names the refusal.
            for contact in &contacts {
                refuse_overlap(bodies, contact)?;
            }
        }
    }
    Ok((vertices, contacts))
}

/// Whether the faces that are on one another at a contact, if any, are planes,
/// or walls that are one. Other faces are not solved yet.
fn lifted(
    bodies: [&Body; 2],
    contact: &EdgeContact,
    tolerance: Tolerance,
) -> Result<bool, NewVertexError> {
    for &faces in contact.on.iter().flatten() {
        let mut flat = true;
        for (body, face) in bodies.into_iter().zip(faces) {
            flat &= body.faces().get(face)?.surface().as_any().is::<Plane>();
        }
        if !flat && !one_wall(bodies, faces, tolerance)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Refuses a contact where faces are on one another, naming the edge that it
/// was found along and the face of the other that is on one of its own.
fn refuse_overlap(bodies: [&Body; 2], contact: &EdgeContact) -> Result<(), NewVertexError> {
    let Some([f, g]) = contact.on.iter().flatten().next().copied() else {
        return Ok(());
    };
    let (side, edge, _) = contact.found;
    let face = match side {
        0 => bodies[1].faces().id(g)?,
        _ => bodies[0].faces().id(f)?,
    };
    Err(NewVertexError::Fault(on_face((side, edge, face))))
}

/// [`edge_contacts`] that keeps the contacts where faces are on one another.
/// Each contact is shown to `accept` as it is made, which may refuse it.
#[cfg(test)]
pub(crate) fn labelled_contacts(
    first: &Body,
    second: &Body,
    tolerance: Tolerance,
    accept: impl Fn([&Body; 2], &EdgeContact) -> Result<(), NewVertexError>,
) -> Result<(Vec<NewVertex>, Vec<EdgeContact>), NewVertexError> {
    contacts_along(first, second, tolerance.into(), true, accept)
}

fn contacts_along(
    first: &Body,
    second: &Body,
    rules: Rules,
    curved: bool,
    accept: impl Fn([&Body; 2], &EdgeContact) -> Result<(), NewVertexError>,
) -> Result<(Vec<NewVertex>, Vec<EdgeContact>), NewVertexError> {
    let (vertices, near, touched) = new_vertices_along(first, second, rules, curved)?;
    let tolerance = rules.tolerance;
    let bodies = [first, second];
    let found = all_stretches(bodies, &near, &vertices, tolerance, curved)?;
    let mut contacts = Vec::with_capacity(found.len());
    for ((ends, ..), (of, along, middle, found, range)) in found {
        let (sides, on) = judged(bodies, of, along, middle, rules)?;
        let differ = sides.iter().any(|[left, right]| left != right);
        let contact = EdgeContact {
            ends,
            of,
            crosses: differ || on.iter().any(Option::is_some),
            sides,
            on,
            range,
            found,
        };
        accept(bodies, &contact)?;
        contacts.push(contact);
    }
    for contact in touch::contacts(bodies, &touched, &vertices, &contacts, rules)? {
        accept(bodies, &contact)?;
        contacts.push(contact);
    }
    contacts.sort_by_key(|contact| contact.ends);
    Ok((vertices, contacts))
}

/// The stretches of the edges of both operands along the faces that each is
/// near: of straight edges, and of curved ones only if `curved` is set.
fn all_stretches(
    bodies: [&Body; 2],
    near: &Near,
    vertices: &[NewVertex],
    tolerance: Tolerance,
    curved: bool,
) -> Result<Stretches, NewVertexError> {
    // One for each stretch, however many edges and faces see it.
    let mut found = BTreeMap::new();
    for (side, pairs) in near.iter().enumerate() {
        let mut faces: BTreeMap<StableId, (Handle<Edge>, Vec<NearFace>)> = BTreeMap::new();
        for &(edge, face, lies) in pairs {
            let id = bodies[side].edges().id(edge)?;
            let entry = faces.entry(id).or_insert((edge, Vec::new()));
            entry.1.push((face, lies));
        }
        for (edge, faces) in faces.into_values() {
            let curve = bodies[side].edges().get(edge)?.curve();
            if curved || curve.as_any().is::<Line>() {
                stretches(bodies, side, edge, &faces, vertices, tolerance, &mut found)?;
            }
        }
    }
    Ok(found)
}

/// The edge that a stretch is found along, which it takes its tangent from. The
/// first operand is taken first, so it is its edge wherever that one finds it.
type Along = (usize, Handle<Edge>);

/// The ends of a stretch and what it is on of each operand.
type Key = ([usize; 2], [(Kind, StableId); 2], Option<u64>);

/// The places, the edge for the tangent, a point in the middle, where a stretch
/// was first found and, on a curved edge, the parameters at its ends.
type Stretch = ([Place; 2], Along, Point3, Found, Option<[f64; 2]>);

/// The stretches found. Two of one curved edge can have the same ends, and are
/// told apart by where they start on it.
type Stretches = BTreeMap<Key, Stretch>;

/// A face that an edge can meet, and whether the edge lies in its carrier.
type NearFace = (Handle<Face>, bool);

/// A place where an edge is cut: the parameter there, the point, and the new
/// vertex, if there is one.
type Cut = (f64, Point3, Option<usize>);

/// Where an edge of operand `side` is cut, at the new vertices on it and at its
/// ends, in the order of its curve.
fn cuts_on(
    body: &Body,
    side: usize,
    handle: Handle<Edge>,
    vertices: &[NewVertex],
    reach: Tolerance,
) -> Result<Vec<Cut>, NewVertexError> {
    let edge = body.edges().get(handle)?;
    let curve = edge.curve();
    let mut cuts = Vec::new();
    for (index, vertex) in vertices.iter().enumerate() {
        let on = vertex.edges.iter().filter(|on| on.edge == handle);
        for on in on.filter(|on| on.side == SIDES[side]) {
            let at = curve.evaluate(on.parameter)?;
            cuts.push((on.parameter, at, Some(index)));
        }
    }
    let domain = curve.domain();
    for parameter in [domain.start(), domain.end()] {
        let at = curve.evaluate(parameter)?;
        if !cuts.iter().any(|cut| cut.1.coincides_with(at, reach)) {
            cuts.push((parameter, at, None));
        }
    }
    // A closed edge comes back to the vertex that it starts at.
    let end = curve.evaluate(domain.end())?;
    let first = body.halfedges().get(edge.halfedge())?;
    if first.origin() == body.halfedges().get(first.twin())?.origin()
        && let Some(&(_, at, vertex)) = cuts.iter().find(|cut| cut.1.coincides_with(end, reach))
    {
        cuts.push((domain.end(), at, vertex));
    }
    cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok(cuts)
}

/// The parameter at the start of the piece of a circle edge of operand `side`
/// that is round `middle` and has the two `ends`, if it has one.
fn piece_between(
    body: &Body,
    side: usize,
    handle: Handle<Edge>,
    vertices: &[NewVertex],
    ends: [usize; 2],
    middle: Point3,
    tolerance: Tolerance,
) -> Result<Option<f64>, NewVertexError> {
    let edge = body.edges().get(handle)?;
    let reach = widened(tolerance, edge.tolerance())?;
    let at = parameter_on(edge.curve(), middle, tolerance)?;
    let cuts = cuts_on(body, side, handle, vertices, reach)?;
    Ok(cuts.windows(2).find_map(|piece| {
        let [(from, _, first), (to, _, last)] = [piece[0], piece[1]];
        let found = [first?.min(last?), first?.max(last?)];
        (found == ends && (from..=to).contains(&at)).then_some(from)
    }))
}

/// Adds the stretches of an edge of operand `side` that are in or on one of
/// `faces` of the other. A curved edge has them only in a flat face that it
/// lies in, and a circle also in a wall that it lies in, along no edge of it but
/// a circle. Of a circle along a circle, the stretch that the first
/// operand's edge finds is kept, and the second's must find the same.
fn stretches(
    bodies: [&Body; 2],
    side: usize,
    handle: Handle<Edge>,
    faces: &[NearFace],
    vertices: &[NewVertex],
    tolerance: Tolerance,
    found: &mut Stretches,
) -> Result<(), NewVertexError> {
    let (body, other) = (bodies[side], bodies[1 - side]);
    let edge = body.edges().get(handle)?;
    let curve = edge.curve();
    let straight = curve.as_any().is::<Line>();
    let circle = curve.as_any().downcast_ref::<Circle>();
    let reach = widened(tolerance, edge.tolerance())?;
    let cuts = cuts_on(body, side, handle, vertices, reach)?;
    for piece in cuts.windows(2) {
        let [(from, _, first), (to, _, last)] = [piece[0], piece[1]];
        let middle = curve.evaluate(0.5 * (from + to))?;
        for &(face, lies) in faces {
            let surface = other.faces().get(face)?.surface();
            let wall = circle.is_some() && surface.as_any().is::<Cylinder>();
            if !straight && !(lies && (wall || surface.as_any().is::<Plane>())) {
                continue;
            }
            let place = locate_in_face(other, face, middle, reach)?;
            if place == PointInFace::Outside {
                continue;
            }
            let refused = || -> Result<NewVertexError, TopologyError> {
                Ok(NewVertexError::Fault(BooleanFault::EdgeOnFace {
                    edge: EntityRef::edge(body.edges().id(handle)?),
                    face: EntityRef::face(other.faces().id(face)?),
                }))
            };
            // An end with no vertex, or a corner with none, is not a stretch
            // that can be cut out. An edge that leaves the face's carrier has
            // none there, and is not in the face.
            let (Some(first), Some(last)) = (first, last) else {
                if lies {
                    return Err(refused()?);
                }
                continue;
            };
            let off = off_surface(surface, middle)?;
            let there = match place {
                PointInFace::Inside => Place::In(face),
                PointInFace::OnEdge(on) => {
                    let theirs = other.edges().get(on)?.curve();
                    let foot = foot_on(theirs, middle, tolerance)?;
                    // Near in the middle is not enough for two circles.
                    let along = match (circle, theirs.as_any().downcast_ref::<Circle>()) {
                        (Some(one), Some(two)) => circles_apart(one, two) < tolerance.linear(),
                        _ => straight && theirs.as_any().is::<Line>(),
                    };
                    if !along || !foot.coincides_with(middle, tolerance) {
                        return Err(refused()?);
                    }
                    Place::On(on)
                }
                _ => return Err(refused()?),
            };
            if off >= tolerance.linear() {
                return Err(refused()?);
            }
            let mut of = [Place::On(handle), there];
            if side == 1 {
                of.reverse();
            }
            let ends = [first.min(last), first.max(last)];
            let names = [name(bodies[0], of[0])?, name(bodies[1], of[1])?];
            let first_found = (side, body.edges().id(handle)?, other.faces().id(face)?);
            let range = (!straight).then_some([from, to]);
            if !straight && let Place::On(on) = there {
                let theirs = piece_between(other, 1 - side, on, vertices, ends, middle, tolerance)?;
                let Some(theirs) = theirs else {
                    return Err(refused()?);
                };
                if side == 1 {
                    if !found.contains_key(&(ends, names, Some(theirs.to_bits()))) {
                        return Err(refused()?);
                    }
                    continue;
                }
            }
            let start = range.map(|_| from.to_bits());
            found.entry((ends, names, start)).or_insert((
                of,
                (side, handle),
                middle,
                first_found,
                range,
            ));
        }
    }
    Ok(())
}

fn name(body: &Body, place: Place) -> Result<(Kind, StableId), TopologyError> {
    Ok(match place {
        Place::In(face) => (Kind::Face, body.faces().id(face)?),
        Place::On(edge) => (Kind::Edge, body.edges().id(edge)?),
    })
}

/// The point of a plane or a cylinder nearest to `at`, in `(u, v)`. Contacts
/// are on no other surface: `meet` refuses the pairs.
pub(crate) fn foot(
    surface: &(dyn Surface + Send + Sync),
    at: Point3,
    tolerance: Tolerance,
) -> Result<SurfaceNearest, NewVertexError> {
    let any = surface.as_any();
    if let Some(plane) = any.downcast_ref::<Plane>() {
        Ok(plane.nearest_point(at)?)
    } else if let Some(cylinder) = any.downcast_ref::<Cylinder>() {
        Ok(cylinder.nearest_point(at, tolerance)?)
    } else {
        Err(LocateError::UnsupportedSurface.into())
    }
}

/// How far `at` is from the whole plane or cylinder, on the patch or off it.
fn off_surface(surface: &(dyn Surface + Send + Sync), at: Point3) -> Result<f64, NewVertexError> {
    let any = surface.as_any();
    if let Some(plane) = any.downcast_ref::<Plane>() {
        let frame = plane.frame();
        Ok((at - frame.origin()).dot(frame.z_axis()).abs())
    } else if let Some(cylinder) = any.downcast_ref::<Cylinder>() {
        let frame = cylinder.frame();
        let across = (at - frame.origin()).cross(frame.z_axis()).length();
        Ok((across - cylinder.radius()).abs())
    } else {
        Err(LocateError::UnsupportedSurface.into())
    }
}

/// The normal of a face at `at`, out of its solid.
fn outward(face: &Face, at: Point3, tolerance: Tolerance) -> Result<Vector3, NewVertexError> {
    let near = foot(face.surface(), at, tolerance)?;
    let normal = face.surface().normal(near.u, near.v)?;
    Ok(if face.same_sense() {
        normal
    } else {
        normal * -1.0
    })
}

/// The two faces of an operand at a contact, each with the direction from the
/// edge into it, square to `along`. An edge has its two faces; a place in a
/// face has it on both sides.
fn ways(
    body: &Body,
    place: Place,
    along: Vector3,
    middle: Point3,
    tolerance: Tolerance,
) -> Result<[(Handle<Face>, Vector3); 2], NewVertexError> {
    let into = |face: Handle<Face>, way: Vector3| -> Result<_, NewVertexError> {
        let normal = outward(body.faces().get(face)?, middle, tolerance)?;
        Ok((face, normal.cross(way).normalized()?))
    };
    match place {
        Place::In(face) => Ok([into(face, along)?, into(face, along * -1.0)?]),
        Place::On(edge) => {
            let edge = body.edges().get(edge)?;
            let curve = edge.curve();
            let tangent = curve.tangent(parameter_on(curve, middle, tolerance)?, tolerance)?;
            // The edge's own halfedge runs with its curve, the twin against it,
            // and each has its face on its left.
            let own = if tangent.dot(along) > 0.0 {
                along
            } else {
                along * -1.0
            };
            let halfedge = edge.halfedge();
            let twin = body.halfedges().get(halfedge)?.twin();
            Ok([
                into(face_of(body, halfedge)?, own)?,
                into(face_of(body, twin)?, own * -1.0)?,
            ])
        }
    }
}

/// The labels of the faces of each operand at a contact, and the pairs of them
/// that are on one another.
fn judged(
    bodies: [&Body; 2],
    of: [Place; 2],
    (owner, edge): Along,
    middle: Point3,
    rules: impl Into<Rules>,
) -> Result<(Sides, OnPairs), NewVertexError> {
    let rules = rules.into();
    let tolerance = rules.tolerance;
    let tangent_of = |side: usize, edge: Handle<Edge>| -> Result<Vector3, NewVertexError> {
        let curve = bodies[side].edges().get(edge)?.curve();
        let tangent = curve.tangent(parameter_on(curve, middle, tolerance)?, tolerance)?;
        Ok(tangent.normalized()?)
    };
    // One tangent for all four directions: edges that lean on one another
    // differ by more than the angular tolerance.
    let along = tangent_of(owner, edge)?;
    let one = ways(bodies[0], of[0], along, middle, tolerance)?;
    let two = ways(bodies[1], of[1], along, middle, tolerance)?;
    let mut on = [None; 4];
    let mut lies_on = [[None; 2]; 2];
    // The pairs of directions that the bend tells apart, not the directions:
    // only along a straight edge, which can stand for the line of a touch.
    // Asking for one, and for two that leave the same way, is only defensive:
    // no case is known where an answer needs either.
    let mut bent = [false; 4];
    let curve = bodies[owner].edges().get(edge)?.curve();
    let straight = curve.as_any().is::<Line>();
    for (i, (f, a)) in one.into_iter().enumerate() {
        for (j, (g, b)) in two.into_iter().enumerate() {
            let faces = [(bodies[0], f), (bodies[1], g)];
            if overlapping(faces, [a, b], middle, tolerance)? {
                let first = outward(bodies[0].faces().get(f)?, middle, tolerance)?;
                let second = outward(bodies[1].faces().get(g)?, middle, tolerance)?;
                let same = first.dot(second) > 0.0;
                lies_on[0][i] = Some(Lie::On { same });
                lies_on[1][j] = Some(Lie::On { same });
                on[2 * i + j] = Some([f, g]);
            } else if rules.lines
                && straight
                && a.dot(b) > 0.0
                && let Some(touch) = touch::near(bodies, [f, g], middle, tolerance)
            {
                let [first, second] = touch.outside.map(|outside| match outside {
                    true => Lie::Outside,
                    false => Lie::Inside,
                });
                lies_on[0][i].get_or_insert(first);
                lies_on[1][j].get_or_insert(second);
                bent[2 * i + j] = true;
            }
        }
    }
    let mut ways = [one, two].map(|ways| ways.map(|(_, way)| way));
    let [a, b] = ways;
    // Faces that are on one another leave in one direction, and are labelled as
    // that. Of any other two that do, neither is in or out of the other.
    let clash = if on.iter().all(Option::is_none) && !bent.contains(&true) {
        alternate(a, b, along, tolerance.angular()).err()
    } else {
        let mut same = same_ways(a, b, tolerance.angular());
        same.find(|&[i, j]| on[2 * i + j].is_none() && !bent[2 * i + j])
    };
    // `TangentContact` of the face `i` of the first and `j` of the second.
    let touching = |[i, j]: [usize; 2]| -> Result<_, NewVertexError> {
        Ok(NewVertexError::Fault(BooleanFault::TangentContact {
            first: EntityRef::face(bodies[0].faces().id(one[i].0)?),
            second: EntityRef::face(bodies[1].faces().id(two[j].0)?),
        }))
    };
    if let Some(found) = clash {
        return Err(touching(found)?);
    }
    // The way the arc's curve runs. With no edge of the first operand, the
    // stretch was found along that of the second, and `along` is its way.
    let arc = match of[0] {
        Place::On(first) => tangent_of(0, first)?,
        Place::In(_) => along,
    };
    // `ways` gives first the face on the left of `along`, or for an edge that
    // on the left of the way the edge runs.
    for side in 0..2 {
        let runs = match of[side] {
            Place::In(_) => along,
            Place::On(edge) => tangent_of(side, edge)?,
        };
        if runs.dot(arc) < 0.0 {
            ways[side].reverse();
            lies_on[side].reverse();
        }
    }
    let mut sides = labels(ways, along, arc);
    for (side, on) in sides
        .iter_mut()
        .flatten()
        .zip(lies_on.into_iter().flatten())
    {
        *side = on.unwrap_or(*side);
    }
    // Beside a touch, two that cross there are not solved yet.
    let differ = sides.iter().any(|[left, right]| left != right);
    if let Some(place) = bent.iter().position(|&bent| bent)
        && differ
        && on.iter().all(Option::is_none)
    {
        return Err(touching([place / 2, place % 2])?);
    }
    Ok((sides, on))
}

/// For each operand, whether each of its directions in `ways`, left then right
/// of `arc`, is in the wedge of the other. All are square to `along`, which is
/// `arc` or its reverse, or leans on one of the two by little. Turning about
/// `along` against the way of `arc`, a solid lies from its left face to its
/// right face.
fn labels(ways: [[Vector3; 2]; 2], along: Vector3, arc: Vector3) -> Sides {
    let against = if along.dot(arc) > 0.0 {
        along * -1.0
    } else {
        along
    };
    [0, 1].map(|side| {
        let [left, right] = ways[1 - side];
        ways[side].map(|way| {
            if met_before(left, right, way, against) {
                Lie::Inside
            } else {
                Lie::Outside
            }
        })
    })
}

/// Whether `one` is met before `two`, turning round `axis` from `from`. All are
/// square to `axis`. Only signs are compared.
fn met_before(from: Vector3, two: Vector3, one: Vector3, axis: Vector3) -> bool {
    let past_half = |way: Vector3| {
        let side = from.cross(way).dot(axis);
        side < 0.0 || side == 0.0 && from.dot(way) < 0.0
    };
    match (past_half(one), past_half(two)) {
        (false, true) => true,
        (true, false) => false,
        _ => one.cross(two).dot(axis) > 0.0,
    }
}

/// The places in `a` and `b`, unit vectors, of each two that are one direction,
/// strictly within the angular tolerance.
fn same_ways(a: [Vector3; 2], b: [Vector3; 2], angular: f64) -> impl Iterator<Item = [usize; 2]> {
    let places = [[0, 0], [0, 1], [1, 0], [1, 1]];
    places.into_iter().filter(move |&[i, j]| {
        // For unit vectors the length of the cross product is the sine.
        a[i].dot(b[j]) > 0.0 && a[i].cross(b[j]).length() < angular
    })
}

/// Whether the directions `a` and `b`, all square to `along`, alternate round
/// it: one of `b` is met on the way from the first of `a` to the second and the
/// other is not. The error is the first of `a` and of `b` that are one
/// direction, strictly within the angular tolerance.
fn alternate(
    a: [Vector3; 2],
    b: [Vector3; 2],
    along: Vector3,
    angular: f64,
) -> Result<bool, [usize; 2]> {
    if let Some(found) = same_ways(a, b, angular).next() {
        return Err(found);
    }
    let [from, to] = a;
    let [one, two] = b.map(|way| met_before(from, to, way, along));
    Ok(one != two)
}

/// The edges around a face as straight pieces: one for a line, and more along a
/// curve that turns.
fn rim_of(body: &Body, face: Handle<Face>) -> Result<Vec<[Point3; 2]>, NewVertexError> {
    const PARTS: u32 = 32;
    let mut pieces = Vec::new();
    for halfedge in boundary_of(body, face)?.halfedges {
        let edge = body.halfedges().get(halfedge)?.edge();
        let curve = body.edges().get(edge)?.curve();
        let domain = curve.domain();
        let parts = if curve.as_any().is::<Line>() {
            1
        } else {
            PARTS
        };
        let at = |i: u32| {
            let t = domain.start() + domain.length() * f64::from(i) / f64::from(parts);
            curve.evaluate(t.min(domain.end()))
        };
        for i in 0..parts {
            pieces.push([at(i)?, at(i + 1)?]);
        }
    }
    Ok(pieces)
}

/// `at` moved square onto the whole plane or cylinder, `None` on the axis of a
/// cylinder, which is over no one place of the wall.
fn onto(
    surface: &(dyn Surface + Send + Sync),
    at: Point3,
) -> Result<Option<Point3>, NewVertexError> {
    let any = surface.as_any();
    // Not the nearest point of the patch, which stops at the patch's domain.
    if let Some(plane) = any.downcast_ref::<Plane>() {
        let frame = plane.frame();
        let off = (at - frame.origin()).dot(frame.z_axis());
        Ok(Some(at - frame.z_axis() * off))
    } else if let Some(cylinder) = any.downcast_ref::<Cylinder>() {
        let frame = cylinder.frame();
        let foot = frame.origin() + frame.z_axis() * (at - frame.origin()).dot(frame.z_axis());
        let out = (at - foot).normalized().ok();
        Ok(out.map(|out| foot + out * cylinder.radius()))
    } else {
        Err(LocateError::UnsupportedSurface.into())
    }
}

/// Whether `at`, moved square onto the whole surface of a face, is on the face.
fn over(
    body: &Body,
    face: Handle<Face>,
    at: Point3,
    tolerance: Tolerance,
) -> Result<bool, NewVertexError> {
    let Some(on) = onto(body.faces().get(face)?.surface(), at)? else {
        return Ok(false);
    };
    Ok(locate_in_face(body, face, on, tolerance)? != PointInFace::Outside)
}

/// The point of `one` where `seen` has two straight pieces cross. Pieces
/// strictly within the angular tolerance of one direction do not: their ends
/// tell enough.
fn crossing(
    one: [Point3; 2],
    other: [Point3; 2],
    seen: impl Fn(Point3) -> [f64; 2],
    angular: f64,
) -> Option<Point3> {
    let [a, b] = one.map(&seen);
    let [c, d] = other.map(&seen);
    let cross = |u: [f64; 2], v: [f64; 2]| u[0] * v[1] - u[1] * v[0];
    let from = |u: [f64; 2], v: [f64; 2]| [v[0] - u[0], v[1] - u[1]];
    let (along, across, between) = (from(a, b), from(c, d), from(a, c));
    let turn = cross(along, across);
    let length = |u: [f64; 2]| u[0].hypot(u[1]);
    if turn.abs() < angular * length(along) * length(across) {
        return None;
    }
    let s = cross(between, across) / turn;
    let t = cross(between, along) / turn;
    ((0.0..=1.0).contains(&s) && (0.0..=1.0).contains(&t)).then(|| one[0] + (one[1] - one[0]) * s)
}

/// The cosine of the widest angle, itself left out, between the directions of
/// two faces that can be on one another. At a right angle the cosine is zero but
/// for rounding. Planes at 60 to 90 degrees are within the tolerance of one
/// another only within 1.2 tolerances of the line in which they cross.
const NEAR: f64 = 0.5;

/// Whether two faces that leave a contact at `from`, each in its direction of
/// `ways`, lie on one another: both are planes, or both cylinders, and wherever
/// one is over the other they are strictly less than the tolerance apart. The
/// directions must be near one another: see [`NEAR`].
///
/// Walls are compared only over the angles that both have, and need not be one
/// surface. Whether they are is asked of [`one_wall`] by what draws on them or
/// takes a contact to part nothing.
fn overlapping(
    faces: [(&Body, Handle<Face>); 2],
    ways: [Vector3; 2],
    from: Point3,
    tolerance: Tolerance,
) -> Result<bool, NewVertexError> {
    let [(one, f), (other, g)] = faces;
    let surfaces = [
        one.faces().get(f)?.surface(),
        other.faces().get(g)?.surface(),
    ];
    let flat = surfaces.map(|surface| surface.as_any().is::<Plane>());
    if flat[0] != flat[1] || ways[0].dot(ways[1]) <= NEAR {
        return Ok(false);
    }
    let rims = [rim_of(one, f)?, rim_of(other, g)?];
    // The part that the two share has for corners those of either that are over
    // the other, and the places where their sides cross.
    let mut gaps = Vec::new();
    for (side, rim) in rims.iter().enumerate() {
        let (body, face) = faces[1 - side];
        for &at in rim.iter().flatten() {
            if over(body, face, at, tolerance)? {
                gaps.push(off_surface(surfaces[1 - side], at)?);
            }
        }
    }
    let normal = outward(one.faces().get(f)?, from, tolerance)?;
    let across = normal.cross(ways[0]);
    let seen = |at: Point3| [(at - from).dot(across), (at - from).dot(ways[0])];
    for &a in &rims[0] {
        for &b in &rims[1] {
            // The piece is a chord of the rim, inside a wall that it is on.
            if let Some(at) = crossing(a, b, seen, tolerance.angular())
                && let Some(on) = onto(surfaces[0], at)?
            {
                gaps.push(off_surface(surfaces[1], on)?);
            }
        }
    }
    Ok(!gaps.is_empty() && gaps.iter().all(|&gap| gap < tolerance.linear()))
}

#[cfg(test)]
mod tests;
