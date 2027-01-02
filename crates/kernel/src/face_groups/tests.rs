//! Groups of faces and the points inside them (docs/plan.md P5-28).
//!
//! The areas are worked out by hand. Sample points of every face are told apart
//! by winding numbers taken here, and placed against the other solid from the
//! sizes and the placement of that solid alone.

use super::*;
use crate::Operand;
use crate::arc_edges::{ArcEdge, arc_edges};
use crate::edge_contacts::Lie;
use crate::new_arcs::new_arcs;
use crate::new_vertices::{NewVertex, new_vertices};
use crate::split_edges::{SplitEdges, split_edges};
use crate::split_faces::{Touch, split_faces};
use construct::{Profile, ProfileCurve};
use geometry::{Frame, Line, ParameterRange, Point2, Sphere, Vector3};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;
use test_bodies::membership::{Membership, Primitive};
use test_bodies::placements::{Placements, Rng};
use test_bodies::{block, cylinder};
use topology::{Body, HalfEdge, IdSource, LoopBoundary, MeasureOptions};

mod choose;
mod overlaps;
mod search;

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

fn world() -> Frame {
    test_bodies::world()
}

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

const SIDES: [Operand; 2] = [Operand::First, Operand::Second];

/// Two operands on one ID source, taken as far as the arcs.
struct Case {
    bodies: [Body; 2],
    vertices: Vec<NewVertex>,
    cut: [SplitEdges; 2],
    edges: Vec<ArcEdge>,
}

impl Case {
    fn new(solids: [&Solid; 2]) -> Self {
        let ids = IdSource::new();
        let bodies = solids.map(|solid| {
            let mut body = Body::new(ids.clone());
            body.copy_from_with_new_ids(&solid.body).unwrap();
            body
        });
        let [first, second] = &bodies;
        let vertices = new_vertices(first, second, tolerance()).unwrap();
        let arcs = new_arcs(first, second, (&vertices, &[]), tolerance()).unwrap();
        let edges = arc_edges(first, second, &arcs, tolerance()).unwrap();
        let cut =
            [0, 1].map(|i| split_edges(&bodies[i], SIDES[i], &vertices, tolerance()).unwrap());
        Self {
            bodies,
            vertices,
            cut,
            edges,
        }
    }

    fn split(&self, side: usize) -> SplitFaces {
        let (cut, vertices) = (&self.cut[side], &self.vertices);
        split_faces(cut, SIDES[side], &self.edges, vertices, tolerance()).unwrap()
    }
}

/// The halfedges of each loop of a face, in order.
fn loops(body: &Body, face: Handle<Face>) -> Vec<Vec<Handle<HalfEdge>>> {
    let face = body.faces().get(face).unwrap();
    let mut found = Vec::new();
    for bound in [&[face.outer_loop()], face.inner_loops()].concat() {
        let LoopBoundary::HalfEdges(first) = body.loops().get(bound).unwrap().boundary() else {
            panic!("a loop with no edges");
        };
        let mut around = vec![first];
        loop {
            let last = around[around.len() - 1];
            let next = body.halfedges().get(last).unwrap().next();
            if next == first {
                break;
            }
            around.push(next);
        }
        found.push(around);
    }
    found
}

/// How many pieces an edge is cut into, to measure from points on it.
const CUTS: u32 = 96;

/// The loops of a face as fine polygons in (u, v).
fn polygons(body: &Body, face: Handle<Face>) -> Vec<Vec<Point2>> {
    let polygon = |around: Vec<Handle<HalfEdge>>| {
        let mut points = Vec::new();
        for handle in around {
            let halfedge = body.halfedges().get(handle).unwrap();
            let along = body.edges().get(halfedge.edge()).unwrap().halfedge() == handle;
            let pcurve = halfedge.pcurve().unwrap();
            let domain = pcurve.domain();
            points.extend((0..CUTS).map(|i| {
                let share = f64::from(i) / f64::from(CUTS);
                let share = if along { share } else { 1.0 - share };
                let at = domain.start() + share * domain.length();
                pcurve.evaluate(at.min(domain.end())).unwrap()
            }));
        }
        points
    };
    loops(body, face).into_iter().map(polygon).collect()
}

/// Whether the loops go round `at`, by adding up the angles seen from there.
fn is_round(polygons: &[Vec<Point2>], at: Point2) -> bool {
    let mut angle = 0.0;
    for polygon in polygons {
        for (i, a) in polygon.iter().enumerate() {
            let b = polygon[(i + 1) % polygon.len()];
            let (a, b) = ([a.u - at.u, a.v - at.v], [b.u - at.u, b.v - at.v]);
            let (cross, dot) = (a[0] * b[1] - a[1] * b[0], a[0] * b[0] + a[1] * b[1]);
            angle += cross.atan2(dot);
        }
    }
    angle.abs() > PI
}

/// Points of a face from a grid over the box around its loops.
fn samples(body: &Body, face: Handle<Face>, across: u32) -> Vec<Point3> {
    let polygons = polygons(body, face);
    let all = || polygons.iter().flatten();
    let least = |of: fn(&Point2) -> f64| all().map(of).fold(f64::INFINITY, f64::min);
    let most = |of: fn(&Point2) -> f64| all().map(of).fold(f64::NEG_INFINITY, f64::max);
    let (low, high) = (
        [least(|a| a.u), least(|a| a.v)],
        [most(|a| a.u), most(|a| a.v)],
    );
    let surface = body.faces().get(face).unwrap().surface();
    let mut found = Vec::new();
    for i in 0..across {
        for j in 0..across {
            let share = |i: u32| (f64::from(i) + 0.5) / f64::from(across);
            let at = Point2::new(
                low[0] + share(i) * (high[0] - low[0]),
                low[1] + share(j) * (high[1] - low[1]),
            );
            if is_round(&polygons, at) {
                found.push(surface.evaluate(at.u, at.v).unwrap());
            }
        }
    }
    found
}

/// The least distance from `at` to the edges of a face, over many places of
/// them. It is a little more than the true one.
fn to_boundary(body: &Body, face: Handle<Face>, at: Point3) -> f64 {
    let mut least = f64::INFINITY;
    for handle in loops(body, face).concat() {
        let edge = body.halfedges().get(handle).unwrap().edge();
        let curve = body.edges().get(edge).unwrap().curve();
        let domain = curve.domain();
        for i in 0..=2 * CUTS {
            let along = domain.start() + domain.length() * f64::from(i) / f64::from(2 * CUTS);
            let on = curve.evaluate(along.min(domain.end())).unwrap();
            least = least.min((on - at).length());
        }
    }
    least
}

/// Whether `at` is a point of the face, by the winding number there.
fn is_on(body: &Body, face: Handle<Face>, at: Point3) -> bool {
    let place = body.faces().get(face).unwrap().surface();
    let (u, v) = search::place_of(place, at);
    let Ok(near) = place.evaluate(u, v) else {
        return false;
    };
    (near - at).length() < 1e-9 * (1.0 + at.x.abs() + at.y.abs() + at.z.abs())
        && is_round(&polygons(body, face), Point2::new(u, v))
}

fn area(body: &Body, faces: &[Handle<Face>]) -> f64 {
    let options = MeasureOptions::default();
    let areas = faces.iter().map(|&f| body.face_area(f, &options).unwrap());
    areas.map(|area| area.value()).sum()
}

/// The groups of one operand with the area of each, those in the other solid
/// first and then by area. Checks what holds for all: each face is in one group;
/// samples all over a group are on one side of the other solid, its two points on
/// the same, and what is across an arc on the opposite one; the two points
/// are well inside their faces, which are two if the group has as many.
fn groups_of(split: &SplitFaces, other: &Primitive) -> [Vec<f64>; 2] {
    let body = &split.body;
    let groups = face_groups(split, tolerance()).unwrap();
    let ids = |group: &FaceGroup| -> Vec<_> {
        let ids = group.faces.iter().map(|&f| body.faces().id(f).unwrap());
        ids.collect()
    };
    let mut all: Vec<_> = groups.iter().flat_map(ids).collect();
    assert!(groups.iter().all(|group| ids(group).is_sorted()));
    all.sort_unstable();
    all.dedup();
    assert_eq!(all.len(), body.faces().len());
    let faces: usize = groups.iter().map(|group| group.faces.len()).sum();
    assert_eq!(faces, all.len());

    let mut found = [Vec::new(), Vec::new()];
    let mut sides = Vec::new();
    for group in &groups {
        let mut seen = Vec::new();
        for &face in &group.faces {
            for at in samples(body, face, 14) {
                // The fit of an arc may put a sample on the wrong side of it.
                seen.extend(match other.classify(at, 4.0 * T).unwrap() {
                    Membership::InBand => None,
                    side => Some(side),
                });
            }
        }
        assert!(seen.len() > 20, "{}", seen.len());
        assert!(seen.iter().all(|&side| side == seen[0]));
        for InsidePoint { face, at } in group.inside {
            assert!(group.faces.contains(&face));
            assert!(is_on(body, face, at));
            assert!(to_boundary(body, face, at) >= 16.0 * T * (1.0 - 1e-9));
            assert_eq!(other.classify(at, T).unwrap(), seen[0]);
        }
        let [one, two] = group.inside;
        assert_eq!(one.face == two.face, group.faces.len() == 1);
        assert!((one.at - two.at).length() >= 16.0 * T * (1.0 - 1e-9));
        found[usize::from(seen[0] == Membership::Outside)].push(area(body, &group.faces));
        sides.push(seen[0]);
    }
    let side_of = |halfedge| {
        let bound = body.halfedges().get(halfedge).unwrap().parent_loop();
        let face = body.loops().get(bound.unwrap()).unwrap().face();
        let place = groups.iter().position(|group| group.faces.contains(&face));
        sides[place.unwrap()]
    };
    for &arc in &split.arcs {
        let twin = body.halfedges().get(arc).unwrap().twin();
        assert_ne!(side_of(arc), side_of(twin));
    }
    for areas in &mut found {
        areas.sort_by(f64::total_cmp);
    }
    found
}

/// The areas of the groups of both operands in the other one, and out of it.
type Want<'a> = [[&'a [f64]; 2]; 2];

/// Compares the groups of both operands with `want`, also turned inside out.
fn assert_groups(solids: [&Solid; 2], want: Want, off: f64) {
    let mut case = Case::new(solids);
    for _ in 0..2 {
        for side in [0, 1] {
            let found = groups_of(&case.split(side), &solids[1 - side].shape);
            for (found, want) in found.iter().zip(want[side]) {
                let near = |(a, b): (&f64, &f64)| (a - b).abs() < off * (1.0 + b);
                let same = found.len() == want.len() && found.iter().zip(want).all(near);
                assert!(same, "{side}: {found:?} {want:?}");
            }
        }
        for cut in &mut case.cut {
            cut.body.invert().unwrap();
        }
    }
}

/// The world, and places turned and moved at random.
fn places() -> Vec<Frame> {
    let mut places = Placements::new(31, 50.0, tolerance()).unwrap();
    let turned = (0..2).map(|_| places.general());
    [world()].into_iter().chain(turned).collect()
}

#[test]
fn two_boxes_that_cross_at_a_corner_have_two_groups_each() {
    for to in places() {
        let first = boxed(&to, [0.0; 3], [8.0; 3]);
        let second = boxed(&to, [5.0, 4.0, 6.0], [13.0; 3]);
        let want: Want = [[&[26.0], &[358.0]], [&[26.0], &[356.0]]];
        assert_groups([&first, &second], want, 1e-9);
    }
}

#[test]
fn a_slab_across_a_box_leaves_two_ends_and_a_ring_round_the_slab() {
    for to in places() {
        let first = boxed(&to, [0.0; 3], [8.0; 3]);
        let second = boxed(&to, [-1.0, 3.0, -1.0], [9.0, 5.0, 9.0]);
        // The slab's two sides are in the box, each a group of one face.
        let want: Want = [[&[64.0], &[160.0, 160.0]], [&[64.0, 64.0], &[152.0]]];
        assert_groups([&first, &second], want, 1e-9);
    }
}

#[test]
fn a_drum_through_a_box_has_its_wall_inside_and_two_ends_outside() {
    for (to, seam) in places().iter().zip([0.0, 1.0, 4.0]) {
        let first = boxed(to, [0.0; 3], [8.0; 3]);
        let second = drum(to, [4.0, 4.0, -1.0], [2.0, 10.0], seam);
        let want: Want = [
            [&[4.0 * PI, 4.0 * PI], &[384.0 - 8.0 * PI]],
            [&[32.0 * PI], &[8.0 * PI, 8.0 * PI]],
        ];
        assert_groups([&first, &second], want, 1e-9);
    }
}

// Two drums of radius 2 side by side, their axes 2 apart: each holds a third of
// a turn of the other's wall.
#[test]
fn two_drums_side_by_side_hold_a_third_of_each_others_walls() {
    let lens = 2.0 * (4.0 * PI / 3.0 - 3.0_f64.sqrt());
    let held = 20.0 * PI / 3.0 + lens;
    for (to, seams) in places().iter().zip([[0.5, 0.5], [2.0, 3.0], [4.0, 0.0]]) {
        let first = drum(to, [0.0; 3], [2.0, 8.0], seams[0]);
        let second = drum(to, [2.0, 0.0, 3.0], [2.0, 8.0], seams[1]);
        let rest = 40.0 * PI - held;
        let want: Want = [[&[held], &[rest]], [&[held], &[rest]]];
        assert_groups([&first, &second], want, 1e-9);
    }
}

// The plane leans by an angle whose cosine is 0.96, so it cuts the wall in an
// ellipse of radii 2 and 2 / 0.96, about (0, 0, 3).
#[test]
fn a_drum_cut_across_at_a_lean_is_in_two_groups() {
    for (to, seam) in places().iter().zip([1.0, 0.0, 4.0]) {
        let place = frame(to, [0.0, 0.0, 3.0], [0.28, 0.0, 0.96], [0.96, 0.0, -0.28]);
        let first = drum(to, [0.0; 3], [2.0, 8.0], seam);
        let second = boxed(&place, [-9.0, -9.0, 0.0], [9.0, 9.0, 12.0]);
        let round = 4.0 * PI / 0.96;
        let want: Want = [
            [&[24.0 * PI], &[16.0 * PI]],
            [&[round], &[2.0 * 324.0 + 4.0 * 216.0 - round]],
        ];
        // The fit may be off by the tolerance all the way round.
        assert_groups([&first, &second], want, T);
    }
}

#[test]
fn bodies_that_do_not_meet_are_one_group_each() {
    for to in places() {
        let first = boxed(&to, [0.0; 3], [8.0; 3]);
        let apart = drum(&to, [12.0, 0.0, 0.0], [2.0, 8.0], 1.0);
        let want: Want = [[&[], &[384.0]], [&[], &[40.0 * PI]]];
        assert_groups([&first, &apart], want, 1e-9);
        let within = drum(&to, [4.0, 4.0, 1.0], [2.0, 6.0], 1.0);
        let want: Want = [[&[], &[384.0]], [&[32.0 * PI], &[]]];
        assert_groups([&first, &within], want, 1e-9);
        assert_groups([&within, &first], [want[1], want[0]], 1e-9);
    }
}

#[test]
fn groups_of_any_size_are_found() {
    // The least length is 128 tolerances in the first, and 2 m in the last.
    for scale in [1.0 / 16.0, 1.0, 1000.0] {
        let s = |at: [f64; 3]| at.map(|x| x * scale);
        let a = scale * scale;
        for to in places() {
            let first = boxed(&to, s([0.0; 3]), s([8.0; 3]));
            let second = boxed(&to, s([5.0, 4.0, 6.0]), s([13.0; 3]));
            let want: Want = [[&[26.0 * a], &[358.0 * a]], [&[26.0 * a], &[356.0 * a]]];
            assert_groups([&first, &second], want, 1e-9);
            let second = drum(&to, s([4.0, 4.0, -2.0]), [2.0 * scale, 12.0 * scale], 1.0);
            let disc = 4.0 * PI * a;
            let want: Want = [
                [&[disc, disc], &[384.0 * a - 2.0 * disc]],
                [&[8.0 * disc], &[3.0 * disc, 3.0 * disc]],
            ];
            assert_groups([&first, &second], want, 1e-9);
        }
    }
}

#[test]
fn the_groups_do_not_depend_on_the_order_of_the_arcs() {
    let first = boxed(&world(), [0.0; 3], [8.0; 3]);
    let second = drum(&world(), [8.0, 4.0, -2.0], [2.0, 12.0], 1.0);
    let mut case = Case::new([&first, &second]);
    let mut rng = Rng::new(7);
    let mut seen = Vec::new();
    for _ in 0..12 {
        for i in (1..case.edges.len()).rev() {
            case.edges.swap(i, rng.below(i as u64 + 1) as usize);
        }
        let others = [&second.shape, &first.shape];
        seen.push([0, 1].map(|side| groups_of(&case.split(side), others[side])));
    }
    for found in &seen {
        for (found, want) in found.iter().flatten().zip(seen[0].iter().flatten()) {
            assert_eq!(found.len(), want.len());
            assert!(found.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-9));
        }
    }
    // Both ends of the box are cut, and are in one group with the side between.
    assert_eq!(seen[0][0].each_ref().map(Vec::len), [1, 1]);
    assert_eq!(seen[0][1].each_ref().map(Vec::len), [1, 1]);
}

fn record(body: &Body) -> String {
    serde_json::to_string(&body.record().unwrap()).unwrap()
}

/// The error for this side, which leaves the body as it was.
fn refused(split: &SplitFaces) -> FaceGroupError {
    let before = record(&split.body);
    let found = face_groups(split, tolerance()).unwrap_err();
    assert_eq!(record(&split.body), before);
    found
}

#[test]
fn an_arc_with_one_group_on_both_sides_is_an_error() {
    let first = boxed(&world(), [0.0; 3], [8.0; 3]);
    let second = boxed(&world(), [5.0, 4.0, 6.0], [13.0; 3]);
    let case = Case::new([&first, &second]);
    for side in [0, 1] {
        for lost in 0..case.edges.len() {
            // The two groups are joined where this arc was.
            let mut split = case.split(side);
            split.arcs.remove(lost);
            let found = refused(&split);
            let FaceGroupError::OneSided { face } = found else {
                panic!("{found:?}");
            };
            let left = case.edges.iter().enumerate().filter(|&(i, _)| i != lost);
            let names: Vec<_> = left.map(|(_, edge)| edge.names[side]).collect();
            assert!(names.contains(&face));
        }
        let mut split = case.split(side);
        split.arcs.clear();
        assert_eq!(face_groups(&split, tolerance()).unwrap().len(), 1);
    }
}

/// A body with no arcs.
fn whole(body: &Body) -> SplitFaces {
    let faces = body.faces().iter();
    SplitFaces {
        faces: faces
            .map(|(face, _)| body.faces().id(face).unwrap())
            .collect(),
        body: body.duplicate(),
        vertices: Vec::new(),
        arcs: Vec::new(),
        touches: Vec::new(),
        stretches: Vec::new(),
        labels: Vec::new(),
        overlaps: Default::default(),
    }
}

// Each face of a cube of 32 tolerances is well inside in its middle only.
#[test]
fn faces_that_are_touched_in_their_only_places_give_no_point() {
    let half = 16.0 * T;
    let cube = boxed(&world(), [0.0; 3], [2.0 * half; 3]).body;
    let mut split = whole(&cube);
    assert_eq!(face_groups(&split, tolerance()).unwrap().len(), 1);
    for (face, _) in cube.faces().iter() {
        let outline = loops(&cube, face)[0].clone();
        let ends = outline.iter().map(|&h| {
            let vertex = cube.halfedges().get(h).unwrap().origin();
            cube.vertices().get(vertex).unwrap().position() - p([0.0; 3])
        });
        let sum = ends.fold(Vector3::new(0.0, 0.0, 0.0), |a, b| a + b);
        split.touches.push(Touch {
            face: cube.faces().id(face).unwrap(),
            at: p([0.0; 3]) + sum * 0.25,
            tolerance: None,
        });
    }
    let found = face_groups(&split, tolerance()).unwrap_err();
    let FaceGroupError::NoInsidePoint { faces, found } = found else {
        panic!("{found:?}");
    };
    assert_eq!((faces.len(), found), (6, 0));
}

// A square of 64 tolerances touched in its middle has places 18 from the touch
// and its sides, and none 16 of a vertex's two from the touch.
#[test]
fn a_touch_is_kept_away_from_by_what_its_vertex_stores() {
    let half = 32.0 * T;
    let cube = boxed(&world(), [0.0; 3], [2.0 * half; 3]).body;
    for (stored, held) in [(None, true), (Some(2.0 * T), false)] {
        let mut split = whole(&cube);
        for (face, _) in cube.faces().iter() {
            let outline = loops(&cube, face)[0].clone();
            let ends = outline.iter().map(|&h| {
                let vertex = cube.halfedges().get(h).unwrap().origin();
                cube.vertices().get(vertex).unwrap().position() - p([0.0; 3])
            });
            let sum = ends.fold(Vector3::new(0.0, 0.0, 0.0), |a, b| a + b);
            split.touches.push(Touch {
                face: cube.faces().id(face).unwrap(),
                at: p([0.0; 3]) + sum * 0.25,
                tolerance: stored,
            });
        }
        let found = face_groups(&split, tolerance());
        assert_eq!(found.is_ok(), held, "{stored:?}: {found:?}");
        if !held {
            assert!(matches!(
                found,
                Err(FaceGroupError::NoInsidePoint { found: 0, .. })
            ));
        }
    }
}

#[test]
fn a_group_of_small_faces_needs_one_that_reaches_well_inside() {
    // The middle of a square of 32 tolerances is 16 from its sides.
    let edge = 32.0 * T;
    for (size, held) in [
        (edge, true),
        (edge.next_up(), true),
        (edge.next_down(), false),
        (10.0 * T, false),
    ] {
        let split = whole(&boxed(&world(), [0.0; 3], [size; 3]).body);
        if held {
            let groups = face_groups(&split, tolerance()).unwrap();
            assert_eq!((groups.len(), groups[0].faces.len()), (1, 6));
            let [one, two] = groups[0].inside;
            assert_ne!(one.face, two.face);
            continue;
        }
        let found = refused(&split);
        let FaceGroupError::NoInsidePoint { faces, found } = found else {
            panic!("{found:?}");
        };
        assert_eq!((faces.len(), found), (6, 0), "{size}");
        assert!(
            faces
                .iter()
                .all(|f| split.body.faces().handle(f.id).is_ok())
        );
    }
}

/// A drum with this radius stands in the top of a box, and its end is the one
/// face that is inside.
fn pin(radius: f64) -> Case {
    let first = boxed(&world(), [0.0; 3], [8.0; 3]);
    let second = drum(&world(), [4.0, 4.0, 4.0], [radius, 8.0], 1.0);
    Case::new([&first, &second])
}

// A box that an earlier operation cut from another has parents too.
#[test]
fn a_face_with_no_arc_is_named_by_its_own_id() {
    let mut body = boxed(&world(), [0.0; 3], [10.0 * T; 3]).body;
    let faces: Vec<_> = body.faces().iter().map(|(face, _)| face).collect();
    let ids: Vec<_> = faces.iter().map(|&f| body.faces().id(f).unwrap()).collect();
    for &face in &faces {
        body.set_parents(Entity::Face(face), &ids[..1]).unwrap();
    }
    let found = refused(&whole(&body));
    let FaceGroupError::NoInsidePoint { faces, .. } = found else {
        panic!("{found:?}");
    };
    let mut want: Vec<_> = ids.into_iter().map(EntityRef::face).collect();
    want.sort_unstable();
    assert_eq!(faces, want);
}

#[test]
fn the_points_are_on_the_two_largest_faces() {
    for size in [[2.0, 8.0, 9.0], [8.0, 2.0, 9.0], [8.0, 9.0, 2.0]] {
        let split = whole(&boxed(&world(), [0.0; 3], size).body);
        let groups = face_groups(&split, tolerance()).unwrap();
        for InsidePoint { face, .. } in groups[0].inside {
            assert!((area(&split.body, &[face]) - 72.0).abs() < 1e-9);
        }
    }
    // A wall 63 round, and one of two ends 20 across.
    let split = whole(&drum(&world(), [0.0; 3], [10.0, 1.0], 1.0).body);
    let [one, _] = face_groups(&split, tolerance()).unwrap()[0].inside;
    assert!((area(&split.body, &[one.face]) - 20.0 * PI).abs() < 1e-9);
}

#[test]
fn each_shell_that_no_arc_is_on_is_a_group() {
    let mut body = boxed(&world(), [0.0; 3], [8.0; 3]).body;
    let other = drum(&world(), [20.0, 0.0, 0.0], [2.0, 8.0], 1.0).body;
    body.copy_from_with_new_ids(&other).unwrap();
    let groups = face_groups(&whole(&body), tolerance()).unwrap();
    let sizes: Vec<_> = groups.iter().map(|group| group.faces.len()).collect();
    assert_eq!(sizes, [6, 3]);
}

#[test]
fn a_group_of_one_face_needs_room_for_two_points() {
    // The disc on the box is a group of its own.
    assert_eq!(
        face_groups(&pin(48.0 * T).split(0), tolerance())
            .unwrap()
            .len(),
        2
    );
    for (radius, held) in [(12.0 * T, 0), (20.0 * T, 1)] {
        let case = pin(radius);
        let found = refused(&case.split(0));
        let FaceGroupError::NoInsidePoint { faces, found } = found else {
            panic!("{found:?}");
        };
        assert_eq!((faces.len(), found), (1, held));
        // The face that was split, not the piece.
        assert!(case.bodies[0].faces().handle(faces[0].id).is_ok());
    }
}

#[test]
fn a_face_on_another_surface_is_an_error_that_names_it() {
    let mut body = boxed(&world(), [0.0; 3], [8.0; 3]).body;
    let up = ParameterRange::new(-FRAC_PI_2, FRAC_PI_2).unwrap();
    let ball = Sphere::new(world(), 1.0, ParameterRange::FULL_TURN, up, tolerance()).unwrap();
    let bound = body.make_vertex_face_shell(p([1.0, 0.0, 0.0]), Arc::new(ball));
    let face = body.loops().get(bound.unwrap()).unwrap().face();
    let face = EntityRef::face(body.faces().id(face).unwrap());
    let want = BooleanFault::UnsupportedSurface { face };
    let found = face_groups(&whole(&body), tolerance());
    assert_eq!(found, Err(FaceGroupError::Fault(want)));
}

// With one arc lost, every other arc has one group on both sides.
#[test]
fn one_group_on_both_sides_of_an_arc_is_taken_only_if_both_are_on_one_face() {
    let first = boxed(&world(), [0.0; 3], [8.0; 3]);
    let second = boxed(&world(), [5.0, 4.0, 6.0], [13.0; 3]);
    let case = Case::new([&first, &second]);
    let (same, opposite) = (Lie::On { same: true }, Lie::On { same: false });
    for (labels, taken) in [
        ([same, same], true),
        ([opposite, opposite], true),
        ([same, opposite], false),
        ([opposite, same], false),
        ([same, Lie::Inside], false),
        ([Lie::Inside, Lie::Inside], false),
        ([Lie::Outside, Lie::Outside], false),
        ([Lie::Inside, Lie::Outside], false),
    ] {
        let mut split = case.split(0);
        split.arcs.remove(0);
        split.labels = split.arcs.iter().map(|&arc| (arc, labels)).collect();
        let found = face_groups(&split, tolerance());
        match found {
            Ok(groups) => assert!(taken && groups.len() == 1, "{labels:?}"),
            Err(FaceGroupError::OneSided { .. }) => assert!(!taken, "{labels:?}"),
            Err(other) => panic!("{labels:?}: {other:?}"),
        }
    }
}

#[test]
fn the_labels_of_one_arc_do_not_excuse_another() {
    let first = boxed(&world(), [0.0; 3], [8.0; 3]);
    let second = boxed(&world(), [5.0, 4.0, 6.0], [13.0; 3]);
    let case = Case::new([&first, &second]);
    let same = [Lie::On { same: true }; 2];
    let mut split = case.split(0);
    split.arcs.remove(0);
    assert!(split.arcs.len() > 1);
    for others in [None, Some([Lie::Inside, Lie::Outside])] {
        for &excused in &split.arcs.clone() {
            let label = |&arc: &Handle<HalfEdge>| {
                let labels = if arc == excused { Some(same) } else { others };
                labels.map(|labels| (arc, labels))
            };
            split.labels = split.arcs.iter().filter_map(label).collect();
            let found = refused(&split);
            assert!(
                matches!(found, FaceGroupError::OneSided { .. }),
                "{found:?}"
            );
        }
    }
}
