//! Bodies put together from the faces that a boolean keeps (docs/plan.md P5-29).
//!
//! Counts, areas and volumes are worked out by hand, or by counting cells for
//! boxes along the axes. Whether a point is in a result is told by the sizes
//! and the placements of the two solids alone.

use super::*;
use crate::Operation;
use crate::arc_edges::{arc_edges, contact_edges};
use crate::edge_contacts::{EdgeContact, keep_off, part_nothing, touching_contacts};
use crate::face_groups::choose::{Choice, choose_groups};
use crate::locate_solid::{self, PointInSolid};
use crate::new_arcs::new_arcs;
use crate::split_edges::split_edges;
use crate::split_faces::split_faces;
use geometry::{Frame, Point3, Vector3};
use std::f64::consts::PI;
use test_bodies::membership::{Membership, Primitive};
use test_bodies::placements::{Placements, Rng};
use test_bodies::{block, cylinder, world};
use topology::{Face, HalfEdge, IdSource, Loop, LoopBoundary, MeasureOptions};

mod box_drum;
mod boxes;
mod chains;
mod checked;
mod cylinders;
mod drums;
mod edge_in_face;
mod edge_on_edge;
mod end_to_end;
mod flush;
mod history;
mod near_miss;
mod refused;
mod same;
mod stacked;
mod touching;
mod touching_edges;
mod unrelated_ids;

mod random;

const T: f64 = 1.0 / 1024.0;

fn tolerance() -> Tolerance {
    Tolerance::new(T, 1e-11).unwrap()
}

fn p([x, y, z]: [f64; 3]) -> Point3 {
    Point3::new(x, y, z)
}

/// A frame given in the axes of `to`.
fn frame(to: &Frame, origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let turned = |[x, y, z]: [f64; 3]| to.x_axis() * x + to.y_axis() * y + to.z_axis() * z;
    let origin = to.origin() + turned(origin);
    Frame::new(origin, turned(z), turned(x), tolerance()).unwrap()
}

const UP: [f64; 3] = [0.0, 0.0, 1.0];
const RIGHT: [f64; 3] = [1.0, 0.0, 0.0];

/// An operand, and what tells whether a point is in it.
struct Solid {
    body: Body,
    shape: Primitive,
}

fn boxed(to: &Frame, low: [f64; 3], high: [f64; 3]) -> Solid {
    let size = [0, 1, 2].map(|k| high[k] - low[k]);
    let place = frame(to, low, UP, RIGHT);
    Solid {
        body: block(size, &place, tolerance()).unwrap().body,
        shape: Primitive::block(size, &place, tolerance()).unwrap(),
    }
}

/// An upright drum on `origin`, with its seam `seam` radians round from x.
fn drum(to: &Frame, origin: [f64; 3], [radius, height]: [f64; 2], seam: f64) -> Solid {
    let (sin, cos) = seam.sin_cos();
    let place = frame(to, origin, UP, [cos, sin, 0.0]);
    Solid {
        body: cylinder(radius, height, &place, tolerance()).unwrap().body,
        shape: Primitive::cylinder(radius, height, &place, tolerance()).unwrap(),
    }
}

/// Turned at random, with its origin up to `reach` from that of the model along
/// each axis.
fn turned(random: &mut Placements, reach: f64) -> Frame {
    let way = random.general();
    let origin = way.origin() - p([0.0; 3]);
    let origin = p([0.0; 3]) + origin * (reach / random.bound());
    Frame::new(origin, way.z_axis(), way.x_axis(), tolerance()).unwrap()
}

/// The world, and places turned at random no further than `8 * scale` along each
/// axis.
fn near(scale: f64) -> Vec<Frame> {
    let mut random = Placements::new(31, 50.0, tolerance()).unwrap();
    let near = (0..2).map(|_| turned(&mut random, 8.0 * scale));
    [world()].into_iter().chain(near).collect()
}

const SIDES: [Operand; 2] = [Operand::First, Operand::Second];

const OPERATIONS: [Operation; 3] = [
    Operation::Union,
    Operation::Intersection,
    Operation::Subtraction,
];

/// `body` with every edge and vertex storing `tolerance`.
fn stored(body: &Body, tolerance: f64) -> Body {
    let mut body = body.duplicate();
    let vertices: Vec<_> = body.vertices().iter().map(|(vertex, _)| vertex).collect();
    for vertex in vertices {
        body.set_vertex_tolerance(vertex, Some(tolerance)).unwrap();
    }
    let edges: Vec<_> = body.edges().iter().map(|(edge, _)| edge).collect();
    for edge in edges {
        body.set_edge_tolerance(edge, Some(tolerance)).unwrap();
    }
    body
}

/// Two operands on one ID source, split.
struct Case {
    bodies: [Body; 2],
    vertices: Vec<NewVertex>,
    contacts: Vec<EdgeContact>,
    arcs: Vec<ArcEdge>,
    splits: [SplitFaces; 2],
}

/// The two bodies on one ID source, the one at `built` first.
fn on_one_source(solids: [&Body; 2], built: usize) -> [Body; 2] {
    let ids = IdSource::new();
    let mut bodies = [0, 1].map(|_| Body::new(ids.clone()));
    for i in [built, 1 - built] {
        bodies[i].copy_from_with_new_ids(solids[i]).unwrap();
    }
    bodies
}

impl Case {
    /// The error is that of the step that refused the two.
    fn build(bodies: [Body; 2], seed: Option<u64>) -> Result<Self, String> {
        Self::build_for(Operation::Union, bodies, seed)
    }

    /// [`Case::build`] with the step that only a subtraction takes, where it is
    /// for one. Its arcs are then for that operation alone.
    fn build_for(
        operation: Operation,
        bodies: [Body; 2],
        seed: Option<u64>,
    ) -> Result<Self, String> {
        fn text(e: impl std::fmt::Debug) -> String {
            format!("{e:?}")
        }
        let [first, second] = &bodies;
        let (vertices, mut contacts) =
            touching_contacts(first, second, tolerance()).map_err(text)?;
        let arcs = new_arcs(first, second, (&vertices, &contacts), tolerance()).map_err(text)?;
        let mut arcs = arc_edges(first, second, &arcs, tolerance()).map_err(text)?;
        let cut = |i: usize| split_edges(&bodies[i], SIDES[i], &vertices, tolerance());
        let cuts = [cut(0).map_err(text)?, cut(1).map_err(text)?];
        let of = [&cuts[0], &cuts[1]];
        part_nothing(operation, &mut contacts);
        let held = contact_edges([first, second], of, &contacts, tolerance());
        arcs.extend(held.map_err(text)?);
        if let Some(seed) = seed {
            let mut rng = Rng::new(seed);
            for i in (1..arcs.len()).rev() {
                arcs.swap(i, rng.below(i as u64 + 1) as usize);
            }
        }
        let split =
            |i: usize| split_faces(&cuts[i], SIDES[i], &arcs, &vertices, tolerance()).map_err(text);
        let [mut a, mut b] = [split(0)?, split(1)?];
        keep_off([first, second], [&mut a, &mut b], &contacts, &vertices).map_err(text)?;
        let splits = [a, b];
        Ok(Self {
            bodies,
            vertices,
            contacts,
            arcs,
            splits,
        })
    }

    fn new(solids: [&Solid; 2]) -> Self {
        Self::build(on_one_source(solids.map(|s| &s.body), 0), None).unwrap()
    }

    fn chosen(&self, operation: Operation) -> [Vec<ChosenGroup>; 2] {
        let [first, second] = &self.bodies;
        let [a, b] = &self.splits;
        choose_groups(operation, [first, second], [a, b], tolerance()).unwrap()
    }

    fn with(&self, chosen: &[Vec<ChosenGroup>; 2]) -> Result<Assembled, AssembleError> {
        let [first, second] = &self.bodies;
        let [a, b] = &self.splits;
        let before = [first, second, &a.body, &b.body].map(record);
        let made = assemble(
            [first, second],
            [a, b],
            [&chosen[0], &chosen[1]],
            &self.arcs,
            (&self.vertices, &self.contacts),
            tolerance(),
        );
        assert!([first, second, &a.body, &b.body].map(record) == before);
        made
    }

    /// What this makes is also put through the check before returning.
    fn make(&self, operation: Operation) -> Result<Assembled, AssembleError> {
        let made = self.with(&self.chosen(operation));
        if let Ok(made) = &made {
            checked::assert_checked(self, made);
        }
        made
    }
}

/// A body as it is saved, but for the last ID that its source gave out, which the
/// source shares with the copies that are worked on.
fn record(body: &Body) -> String {
    let mut record = serde_json::to_value(body.record().unwrap()).unwrap();
    assert!(record.as_object_mut().unwrap().remove("last_id").is_some());
    record.to_string()
}

/// Vertices, edges, faces, loops, shells and genus.
type Counts = [usize; 6];

fn counts(body: &Body) -> Counts {
    let [v, e, f, l, s] = [
        body.vertices().len(),
        body.edges().len(),
        body.faces().len(),
        body.loops().len(),
        body.shells().len(),
    ];
    // V - E + F - (L - F) = 2 (S - G).
    let twice = (2 * s + e + l) - (v + 2 * f);
    assert_eq!(twice % 2, 0);
    [v, e, f, l, s, twice / 2]
}

/// That `made` is sound: closed, passed by both checks, and with each arc and
/// each vertex where it is said to be, and with a full history. A cavity is a
/// shell that is inside out, which the check of the geometry refuses until solids
/// may have one.
fn assert_sound(case: &Case, made: &Assembled, cavity: bool) {
    let body = &made.body;
    body.validate(tolerance()).unwrap();
    if !cavity {
        body.validate_geometry(tolerance()).unwrap();
    }
    assert!(
        body.halfedges()
            .iter()
            .all(|(_, h)| h.parent_loop().is_some())
    );
    assert_eq!(made.arcs.len(), case.arcs.len());
    for (arc, edge) in case.arcs.iter().zip(&made.arcs) {
        let edge = body.edges().get(edge.unwrap()).unwrap();
        let curve = edge.curve();
        assert_eq!(curve.domain(), arc.curve.domain());
        let halfedge = body.halfedges().get(edge.halfedge()).unwrap();
        let end = body.halfedges().get(halfedge.twin()).unwrap();
        if let Some(ends) = arc.ends {
            let at = ends.map(|end| made.vertices[end].unwrap());
            assert_eq!(at, [halfedge.origin(), end.origin()]);
        }
    }
    assert_eq!(made.vertices.len(), case.vertices.len());
    for (place, new) in case.vertices.iter().enumerate() {
        if let Some(vertex) = made.vertices[place] {
            let at = body.vertices().get(vertex).unwrap().position();
            assert!((at - new.position).length() < T);
            // A vertex that an operand had, and that is on an arc, stays that vertex
            // until the history is told.
            let on_arc = |arc: &ArcEdge| arc.ends.is_some_and(|ends| ends.contains(&place));
            if let Some(&(side, old)) = new.old.first()
                && case.arcs.iter().any(on_arc)
            {
                let operand = &case.bodies[usize::from(side == Operand::Second)];
                let id = operand.vertices().id(old).unwrap();
                assert_eq!(body.vertices().id(vertex).unwrap(), id);
            }
        }
    }
    history::assert_history(case, made);
}

/// The volume and the area of a body whose operands together have `size`.
fn measures(body: &Body, size: f64) -> [f64; 2] {
    let options = MeasureOptions::default().with_error(1e-8 * size);
    [
        body.volume(&options).unwrap().value(),
        body.area(&options).unwrap().value(),
    ]
}

/// What is known of two solids and the three bodies made of them.
struct Known {
    solids: [Solid; 2],
    /// Of each solid, and of what is in both.
    volumes: [f64; 2],
    common: f64,
    /// The area of each solid in the other, and out of it.
    areas: [[f64; 2]; 2],
    /// Of the union, the intersection, the first less the second, and the
    /// second less the first.
    counts: [Counts; 4],
    /// Whether the last or the one before it has a cavity.
    cavity: [bool; 2],
    /// How far off a measure may be, in parts of it.
    off: f64,
}

const NOTHING: Counts = [0; 6];
const BOX: Counts = [8, 12, 6, 6, 1, 0];
const DRUM: Counts = [2, 3, 3, 3, 1, 0];

/// Of two bodies side by side.
fn both(a: Counts, b: Counts) -> Counts {
    [0, 1, 2, 3, 4, 5].map(|i| a[i] + b[i])
}

fn assert_known(known: &Known) {
    let [[in_first, out_first], [in_second, out_second]] = known.areas;
    let [first, second] = known.volumes;
    let size = first + second;
    let all = in_first + out_first + in_second + out_second;
    let [a, b] = &known.solids;
    for (order, solids) in [[a, b], [b, a]].into_iter().enumerate() {
        let case = Case::new(solids);
        for operation in OPERATIONS {
            let (volume, area, want, cavity) = match (operation, order) {
                (Operation::Union, _) => {
                    let area = out_first + out_second;
                    (size - known.common, area, known.counts[0], false)
                }
                (Operation::Intersection, _) => {
                    let area = in_first + in_second;
                    (known.common, area, known.counts[1], false)
                }
                (_, 0) => {
                    let area = out_first + in_second;
                    let volume = first - known.common;
                    (volume, area, known.counts[2], known.cavity[0])
                }
                (_, _) => {
                    let area = out_second + in_first;
                    let volume = second - known.common;
                    (volume, area, known.counts[3], known.cavity[1])
                }
            };
            let made = case.make(operation).unwrap();
            let what = format!("{operation:?} {order}");
            assert_sound(&case, &made, cavity);
            assert_eq!(counts(&made.body), want, "{what}");
            let found = measures(&made.body, size);
            let off = known.off;
            assert!(
                (found[0] - volume).abs() <= off * size,
                "{what}: volume {} not {volume}",
                found[0]
            );
            assert!(
                (found[1] - area).abs() <= off * all,
                "{what}: area {} not {area}",
                found[1]
            );
        }
    }
}

fn result(operation: Operation, first: Membership, second: Membership) -> Membership {
    match operation {
        Operation::Union => first.union(second),
        Operation::Intersection => first.intersection(second),
        Operation::Subtraction => first.difference(second),
    }
}

/// Compares a result with the two solids at `count` points at random that are
/// clear of its boundary, in the cube of half width `reach` about `about`.
fn assert_membership(
    body: &Body,
    operation: Operation,
    shapes: [&Primitive; 2],
    (about, reach): (Point3, f64),
    (rng, count): (&mut Rng, usize),
) {
    let solid = locate_solid::Solid::new(body, tolerance()).unwrap();
    let mut asked = 0;
    while asked < count {
        let mut off = || (2.0 * rng.unit() - 1.0) * reach;
        let at = about + Vector3::new(off(), off(), off());
        asked += usize::from(assert_point(solid.as_ref(), operation, shapes, at));
    }
}

/// Compares a result, `None` if it is empty, with the two solids at `at`. False
/// if the point is too near their boundaries to say.
fn assert_point(
    solid: Option<&locate_solid::Solid<'_>>,
    operation: Operation,
    shapes: [&Primitive; 2],
    at: Point3,
) -> bool {
    let [a, b] = shapes.map(|shape| shape.classify(at, 4.0 * T).unwrap());
    let want = match result(operation, a, b) {
        Membership::InBand => return false,
        Membership::Inside => PointInSolid::Inside,
        Membership::Outside => PointInSolid::Outside,
    };
    let found = match solid {
        Some(solid) => solid.locate(at).unwrap(),
        None => PointInSolid::Outside,
    };
    assert_eq!(found, want, "{operation:?} at {at:?}");
    true
}

/// The halfedges of a loop, in order.
fn around(body: &Body, bound: Handle<Loop>) -> Vec<Handle<HalfEdge>> {
    let LoopBoundary::HalfEdges(first) = body.loops().get(bound).unwrap().boundary() else {
        panic!("a loop with no edges");
    };
    let mut around = vec![first];
    loop {
        let last = around[around.len() - 1];
        let next = body.halfedges().get(last).unwrap().next();
        if next == first {
            return around;
        }
        around.push(next);
    }
}
