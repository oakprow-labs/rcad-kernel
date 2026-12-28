//! `Body::remove_face`: thresholds, the order of its checks, and refusals, each
//! with the body left as it was. Written before the code, through the public
//! API only.
//!
//! Counts are (V, E, F, L, S, B, Hl, Hf): vertices, edges, faces, loops,
//! shells, free cycles, halfedges on loops, free halfedges. Each is worked out
//! by hand from the definition (docs/plan.md B3, and the doc comment of
//! `remove_face`); none is read back from the body under test. `counts` also
//! asserts `V - E + F + B - (L - F) - 2S = 0` and `Hl + Hf = 2E` on every
//! body it sees.
//!
//! The bodies are `test_bodies` bodies and small ones built with the Euler
//! operators on placeholder geometry (the operators and `validate_structure`
//! do not look at it). The helpers are this file's own.

use geometry::{
    Curve, Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Surface, Vector2, Vector3,
};
use numeric::Tolerance;
use rcad_topology::{
    Body, BodyRecord, Corner, EdgeGeometry, Face, HalfEdge, Handle, IdSource, Loop, LoopBoundary,
    StableId, TopologyError, Vertex,
};
use std::collections::HashSet;
use std::sync::Arc;
use test_bodies::{BlindHole, TestBody, block, block_with_blind_hole, cylinder, world};

fn tol() -> Tolerance {
    Tolerance::default()
}

// ---------------------------------------------------------------- bodies

const A: Point3 = Point3::new(0.0, 0.0, 0.0);
const B: Point3 = Point3::new(1.0, 0.0, 0.0);
const C: Point3 = Point3::new(1.0, 1.0, 0.0);
const D: Point3 = Point3::new(0.0, 1.0, 0.0);
const APEX: Point3 = Point3::new(0.5, 0.5, 0.0);

fn plane() -> Arc<dyn Surface + Send + Sync> {
    let frame = Frame::new(
        A,
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tol(),
    )
    .unwrap();
    let side = ParameterRange::new(-100.0, 100.0).unwrap();
    Arc::new(Plane::new(frame, side, side, tol()).unwrap())
}

/// A straight edge with a placeholder p-curve, the same on both sides.
fn edge_between(from: Point3, to: Point3) -> EdgeGeometry {
    let line = Line::between(from, to, tol()).unwrap();
    let pcurve = Line2::new(
        Point2::new(from.x, from.y),
        Vector2::new(1.0, 0.0),
        line.domain(),
    );
    let pcurve = Arc::new(pcurve.unwrap());
    EdgeGeometry {
        curve: Arc::new(line),
        along: pcurve.clone(),
        against: pcurve,
    }
}

fn mev(body: &mut Body, at: Corner, from: Point3, to: Point3) -> Handle<HalfEdge> {
    body.make_edge_vertex(at, to, edge_between(from, to))
        .unwrap()
}

fn mef(body: &mut Body, from: Corner, to: Corner, a: Point3, b: Point3) -> Handle<HalfEdge> {
    body.make_edge_face(from, to, edge_between(a, b), None)
        .unwrap()
}

/// MEV continuing from the end of the edge `halfedge` runs along: the corner
/// before its twin.
fn mev_after(
    body: &mut Body,
    halfedge: Handle<HalfEdge>,
    from: Point3,
    to: Point3,
) -> Handle<HalfEdge> {
    let at = Corner::Before(twin(body, halfedge));
    mev(body, at, from, to)
}

fn twin(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<HalfEdge> {
    body.halfedges().get(halfedge).unwrap().twin()
}

fn next(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<HalfEdge> {
    body.halfedges().get(halfedge).unwrap().next()
}

fn origin(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<Vertex> {
    body.halfedges().get(halfedge).unwrap().origin()
}

fn position(body: &Body, vertex: Handle<Vertex>) -> Point3 {
    body.vertices().get(vertex).unwrap().position()
}

fn is_free(body: &Body, halfedge: Handle<HalfEdge>) -> bool {
    body.halfedges()
        .get(halfedge)
        .unwrap()
        .parent_loop()
        .is_none()
}

/// The face a halfedge is on. Panics for a free one.
fn face_of(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<Face> {
    let bound = body.halfedges().get(halfedge).unwrap().parent_loop();
    body.loops().get(bound.unwrap()).unwrap().face()
}

/// The halfedges from `first` round, following `next`.
fn cycle(body: &Body, first: Handle<HalfEdge>) -> Vec<Handle<HalfEdge>> {
    let mut all = vec![first];
    loop {
        let after = next(body, all[all.len() - 1]);
        if after == first {
            return all;
        }
        assert!(all.len() <= body.halfedges().len(), "cycle does not close");
        all.push(after);
    }
}

/// The outer loop of `face` from the halfedge it names; empty for a lone vertex.
fn outer_cycle(body: &Body, face: Handle<Face>) -> Vec<Handle<HalfEdge>> {
    let outer = body.faces().get(face).unwrap().outer_loop();
    match body.loops().get(outer).unwrap().boundary() {
        LoopBoundary::HalfEdges(first) => cycle(body, first),
        LoopBoundary::Vertex(_) => Vec::new(),
    }
}

fn outer_points(body: &Body, face: Handle<Face>) -> Vec<Point3> {
    let all = outer_cycle(body, face);
    all.iter()
        .map(|&h| position(body, origin(body, h)))
        .collect()
}

/// How many free halfedges start at `vertex`, counted by scanning every
/// halfedge (a test may be slow where the library may not).
fn free_starts_at(body: &Body, vertex: Handle<Vertex>) -> usize {
    body.halfedges()
        .iter()
        .filter(|&(h, e)| e.origin() == vertex && is_free(body, h))
        .count()
}

/// Every cycle of free halfedges, each in `next` order, starting at its first
/// halfedge in storage order.
fn free_cycles(body: &Body) -> Vec<Vec<Handle<HalfEdge>>> {
    let mut seen = HashSet::new();
    let mut cycles = Vec::new();
    for (handle, _) in body.halfedges().iter() {
        if !is_free(body, handle) || seen.contains(&handle) {
            continue;
        }
        let one = cycle(body, handle);
        for &h in &one {
            assert!(is_free(body, h), "a free cycle runs onto a face");
            assert!(seen.insert(h));
            assert!(
                !is_free(body, twin(body, h)),
                "free halfedge beside a free one"
            );
        }
        cycles.push(one);
    }
    cycles
}

/// (V, E, F, L, S, B, Hl, Hf), with B and Hf counted by walking. Also checks
/// the structure and the Euler-Poincare formula with B.
fn counts(body: &Body) -> [usize; 8] {
    assert_eq!(body.validate_structure(tol()), Ok(()));
    let free: usize = free_cycles(body).iter().map(Vec::len).sum();
    let c = [
        body.vertices().len(),
        body.edges().len(),
        body.faces().len(),
        body.loops().len(),
        body.shells().len(),
        free_cycles(body).len(),
        body.halfedges().len() - free,
        free,
    ];
    let n = |i: usize| i64::try_from(c[i]).unwrap();
    let sum = n(0) - n(1) + n(2) + n(5) - (n(3) - n(2)) - 2 * n(4);
    assert_eq!(sum, 0, "Euler-Poincare fails for {c:?}");
    assert_eq!(c[6] + c[7], 2 * c[1]);
    c
}

/// Everything about a body that an operator must leave alone when it refuses,
/// handles included.
fn snapshot(body: &Body) -> Vec<String> {
    let mut all = Vec::new();
    for (h, v) in body.vertices().iter() {
        let id = body.vertices().id(h);
        all.push(format!(
            "{h:?} {id:?} {:?} {:?}",
            v.position(),
            v.outgoing()
        ));
    }
    for (h, e) in body.halfedges().iter() {
        let links = (e.origin(), e.twin(), e.next(), e.prev(), e.edge());
        let id = body.halfedges().id(h);
        all.push(format!("{h:?} {id:?} {links:?} {:?}", e.parent_loop()));
    }
    for (h, e) in body.edges().iter() {
        all.push(format!("{h:?} {:?} {:?}", body.edges().id(h), e.halfedge()));
    }
    for (h, l) in body.loops().iter() {
        let id = body.loops().id(h);
        all.push(format!("{h:?} {id:?} {:?} {:?}", l.face(), l.boundary()));
    }
    for (h, f) in body.faces().iter() {
        let links = (f.shell(), f.outer_loop(), f.inner_loops(), f.same_sense());
        all.push(format!("{h:?} {:?} {links:?}", body.faces().id(h)));
    }
    for (h, s) in body.shells().iter() {
        all.push(format!("{h:?} {:?} {:?}", body.shells().id(h), s.faces()));
    }
    all
}

type State = (Vec<String>, BodyRecord);

fn state(body: &Body) -> State {
    (snapshot(body), body.record().unwrap())
}

/// Expects `result` to be `error`, and the body to be as it was, with the same
/// record (`last_id` included: a refusal here uses no ID).
fn assert_refused<T: std::fmt::Debug>(
    body: &Body,
    before: &State,
    result: Result<T, TopologyError>,
    error: TopologyError,
) {
    assert_eq!(result.map(|_| ()), Err(error));
    assert_eq!(&state(body), before);
}

/// `body` loaded again from its record with exactly `left` IDs still to give
/// out. `last_id = u64::MAX - left` and `from_record` skips past it, so the
/// source has `left` IDs above it. Handles may differ from `body`'s: find
/// entities again afterwards.
fn with_ids_left(body: &Body, left: u64) -> Body {
    let mut record = body.record().unwrap();
    record.last_id = StableId::new(u64::MAX - left);
    Body::from_record(&record, IdSource::new(), tol()).unwrap()
}

// ---------------------------------------------------------------- finding faces

#[derive(Clone, Copy, Debug)]
enum Side {
    Top,
    Bottom,
    Front,
    Back,
    Left,
    Right,
}

const SIDES: [Side; 6] = [
    Side::Top,
    Side::Bottom,
    Side::Front,
    Side::Back,
    Side::Left,
    Side::Right,
];

/// A face of a block by where it is: every point of its outer loop on the
/// bounding box's side. Exact, because the points come from the same sizes.
fn block_face(body: &Body, side: Side) -> Handle<Face> {
    let all: Vec<_> = body.vertices().iter().map(|(_, v)| v.position()).collect();
    let low = |f: fn(&Point3) -> f64| all.iter().map(f).fold(f64::INFINITY, f64::min);
    let high = |f: fn(&Point3) -> f64| all.iter().map(f).fold(f64::NEG_INFINITY, f64::max);
    let found: Vec<_> = body
        .faces()
        .iter()
        .map(|(h, _)| h)
        .filter(|&face| {
            let points = outer_points(body, face);
            let on = |f: fn(&Point3) -> f64, at: f64| points.iter().all(|p| f(p) == at);
            match side {
                Side::Top => on(|p| p.z, high(|p| p.z)),
                Side::Bottom => on(|p| p.z, low(|p| p.z)),
                Side::Front => on(|p| p.y, low(|p| p.y)),
                Side::Back => on(|p| p.y, high(|p| p.y)),
                Side::Left => on(|p| p.x, low(|p| p.x)),
                Side::Right => on(|p| p.x, high(|p| p.x)),
            }
        })
        .collect();
    assert_eq!(found.len(), 1, "{side:?}");
    found[0]
}

fn has_seam(body: &Body, face: Handle<Face>) -> bool {
    let all = outer_cycle(body, face);
    all.iter().any(|&h| all.contains(&twin(body, h)))
}

/// The faces of a cylinder: (side, top cap, bottom cap).
fn cylinder_faces(body: &Body) -> (Handle<Face>, Handle<Face>, Handle<Face>) {
    let top_z = body
        .vertices()
        .iter()
        .map(|(_, v)| v.position().z)
        .fold(f64::NEG_INFINITY, f64::max);
    let mut side = None;
    let (mut top, mut bottom) = (None, None);
    for (face, _) in body.faces().iter() {
        let n = outer_cycle(body, face).len();
        if n == 4 {
            side = Some(face);
        } else {
            assert_eq!(n, 1);
            let z = outer_points(body, face)[0].z;
            if z == top_z {
                top = Some(face);
            } else {
                bottom = Some(face);
            }
        }
    }
    (side.unwrap(), top.unwrap(), bottom.unwrap())
}

/// The body of a test body, after checking that its starting counts are the
/// facts the test body states, and that it is one closed shell.
fn checked(made: TestBody) -> Body {
    let f = made.facts;
    let c = counts(&made.body);
    assert_eq!(c[..4], [f.vertices, f.edges, f.faces, f.loops], "facts");
    assert_eq!(
        (c[4], c[5], c[7]),
        (1, 0, 0),
        "a test body is one closed shell"
    );
    assert_eq!(c[6], 2 * f.edges);
    made.body
}

fn small_block() -> Body {
    checked(block([2.0, 3.0, 5.0], &world(), tol()).unwrap())
}

fn small_cylinder() -> Body {
    checked(cylinder(1.0, 2.0, &world(), tol()).unwrap())
}

/// 10 mm block with a round hole, 4 mm deep, from the top: (body, top, wall,
/// floor). 10 15 8 9 1.
fn blind_hole() -> (Body, Handle<Face>, Handle<Face>, Handle<Face>) {
    let hole = BlindHole {
        centre: [5.0, 5.0],
        radius: 2.0,
        depth: 4.0,
    };
    let body = checked(block_with_blind_hole([10.0; 3], hole, &world(), tol()).unwrap());
    let top = block_face(&body, Side::Top);
    let mut wall = None;
    let mut floor = None;
    for (face, _) in body.faces().iter() {
        let n = outer_cycle(&body, face).len();
        if n == 1 {
            floor = Some(face);
        } else if has_seam(&body, face) {
            wall = Some(face);
        }
    }
    (body, top, wall.unwrap(), floor.unwrap())
}

/// The seed: one face on a plane, bounded by a lone vertex at A.
fn seed() -> (Body, Handle<Loop>) {
    let mut body = Body::new(IdSource::new());
    let outer = body.make_vertex_face_shell(A, plane()).unwrap();
    (body, outer)
}

struct Pillow {
    body: Body,
    /// The face on the new side of the closing edge, and the other one.
    new: Handle<Face>,
    old: Handle<Face>,
    ab: Handle<HalfEdge>,
    bc: Handle<HalfEdge>,
}

/// Two square faces sharing four edges: 4 4 2 2 1.
fn pillow() -> Pillow {
    let (mut body, outer) = seed();
    let ab = mev(&mut body, Corner::LoneVertex(outer), A, B);
    let bc = mev_after(&mut body, ab, B, C);
    let cd = mev_after(&mut body, bc, C, D);
    let closing = Corner::Before(twin(&body, cd));
    let da = mef(&mut body, closing, Corner::Before(ab), D, A);
    let (new, old) = (face_of(&body, da), face_of(&body, twin(&body, da)));
    assert_eq!(counts(&body), [4, 4, 2, 2, 1, 0, 8, 0]);
    assert_eq!(face_of(&body, ab), new, "ab, bc, cd and da share a loop");
    Pillow {
        body,
        new,
        old,
        ab,
        bc,
    }
}

struct Pyramid {
    body: Body,
    base: Handle<Face>,
    /// The triangles, named by the base edge each stands on. `ab` and `cd` are
    /// opposite (they share only the apex), and so are `bc` and `da`.
    ab: Handle<Face>,
    bc: Handle<Face>,
    cd: Handle<Face>,
    da: Handle<Face>,
}

/// A square pyramid, 5 8 5 5 1, apex of degree 4. The old face of the pillow
/// becomes the triangle da.
fn pyramid() -> Pyramid {
    let p = pillow();
    let mut body = p.body;
    let base_edges = {
        let ab = p.ab;
        let bc = p.bc;
        let cd = next(&body, bc);
        let da = next(&body, cd);
        [ab, bc, cd, da]
    };
    let [ba, cb, dc, ad] = base_edges.map(|h| twin(&body, h));
    let ap = mev(&mut body, Corner::Before(ad), A, APEX);
    let pa = twin(&body, ap);
    // Each closes a triangle from the apex, taking the run from the base
    // corner round to the apex.
    let pb = mef(&mut body, Corner::Before(pa), Corner::Before(ba), APEX, B);
    let pc = mef(&mut body, Corner::Before(pa), Corner::Before(cb), APEX, C);
    let pd = mef(&mut body, Corner::Before(pa), Corner::Before(dc), APEX, D);
    let faces = [pb, pc, pd, ad].map(|h| face_of(&body, h));
    let [ab, bc, cd, da] = faces;
    // The names are the ones on each base edge: the face on the far side of
    // that base halfedge is the triangle.
    let far = base_edges.map(|h| face_of(&body, twin(&body, h)));
    assert_eq!(far, [ab, bc, cd, da], "triangles stand on their base edges");
    assert_eq!(counts(&body), [5, 8, 5, 5, 1, 0, 16, 0]);
    Pyramid {
        base: p.new,
        body,
        ab,
        bc,
        cd,
        da,
    }
}

/// Two triangles sharing the vertex A, and the outer face, which passes A
/// twice and has no wire edge: 5 6 3 3 1. Returns (body, outer face, the two
/// triangles).
fn bowtie() -> (Body, Handle<Face>, [Handle<Face>; 2]) {
    let (e, f) = (Point3::new(-1.0, 1.0, 0.0), Point3::new(-1.0, 0.0, 0.0));
    let (mut body, outer) = seed();
    let ab = mev(&mut body, Corner::LoneVertex(outer), A, B);
    let bc = mev_after(&mut body, ab, B, C);
    let cb = twin(&body, bc);
    let ca = mef(&mut body, Corner::Before(cb), Corner::Before(ab), C, A);
    let ac = twin(&body, ca);
    let af = mev(&mut body, Corner::Before(ac), A, f);
    let fa = twin(&body, af);
    let fe = mev(&mut body, Corner::Before(fa), f, e);
    let ef = twin(&body, fe);
    let ea = mef(&mut body, Corner::Before(ef), Corner::Before(af), e, A);
    let triangles = [face_of(&body, ab), face_of(&body, ea)];
    let outside = face_of(&body, twin(&body, ea));
    assert_eq!(counts(&body), [5, 6, 3, 3, 1, 0, 12, 0]);
    assert_eq!(outer_cycle(&body, outside).len(), 6, "the outer face");
    assert!(triangles.iter().all(|&t| outer_cycle(&body, t).len() == 3));
    assert!(!triangles.contains(&outside));
    (body, outside, triangles)
}

/// A lone vertex as a hole of the face the corner is in: a spur, then KEMH.
fn add_point_hole(body: &mut Body, at: Corner, from: Point3, to: Point3) -> Handle<Loop> {
    let spur = mev(body, at, from, to);
    body.kill_edge_make_hole(spur).unwrap()
}

/// A spur (an edge with both halfedges in the loop) at the corner before
/// `first`, on whichever face `first` is on.
fn add_spur(body: &mut Body, first: Handle<HalfEdge>) {
    let from = position(body, origin(body, first));
    let to = Point3::new(from.x + 0.1, from.y + 0.1, from.z);
    mev(body, Corner::Before(first), from, to);
}

/// A box (2 x 3 x 5) whose top has a lone vertex as a hole: 9 12 6 7 1.
fn box_with_point_hole() -> (Body, Handle<Face>) {
    let mut body = small_block();
    let top = block_face(&body, Side::Top);
    let first = outer_cycle(&body, top)[0];
    let from = position(&body, origin(&body, first));
    let to = Point3::new(from.x + 0.1, from.y + 0.1, from.z);
    add_point_hole(&mut body, Corner::Before(first), from, to);
    assert_eq!(counts(&body)[..5], [9, 12, 6, 7, 1]);
    (body, top)
}

/// A polygon of `n` corners on a circle, as two faces: n n 2 2 1.
fn polygon(n: usize) -> (Body, Handle<Face>, Handle<Face>) {
    let at = |i: usize| {
        let turn = std::f64::consts::TAU * i as f64 / n as f64;
        Point3::new(100.0 * turn.cos(), 100.0 * turn.sin(), 0.0)
    };
    let mut body = Body::new(IdSource::new());
    let outer = body.make_vertex_face_shell(at(0), plane()).unwrap();
    let mut last = mev(&mut body, Corner::LoneVertex(outer), at(0), at(1));
    let first = last;
    for i in 1..n - 1 {
        let before = Corner::Before(twin(&body, last));
        last = mev(&mut body, before, at(i), at(i + 1));
    }
    let closing = Corner::Before(twin(&body, last));
    let closed = mef(&mut body, closing, Corner::Before(first), at(n - 1), at(0));
    let (new, old) = (face_of(&body, closed), face_of(&body, twin(&body, closed)));
    (body, new, old)
}

/// The number of faces in the shell of `face`.
fn shell_len(body: &Body, face: Handle<Face>) -> usize {
    let shell = body.faces().get(face).unwrap().shell();
    body.shells().get(shell).unwrap().faces().len()
}

// ================================================================ thresholds

// Threshold: faces in the shell. Refuse when len <= 1. Pillow: 2 accepted,
// then 1 refused. Counts: pillow 4 4 2 2 1, after A: 4 4 1 1 1, B1, Hl4, Hf4.
#[test]
fn a_shell_of_two_faces_may_lose_one_and_a_shell_of_one_may_not() {
    let mut p = pillow();
    assert_eq!(shell_len(&p.body, p.new), 2);
    p.body.remove_face(p.new).unwrap();
    assert_eq!(counts(&p.body), [4, 4, 1, 1, 1, 1, 4, 4]);
    assert_eq!(shell_len(&p.body, p.old), 1);
    let before = state(&p.body);
    let result = p.body.remove_face(p.old);
    assert_refused(&p.body, &before, result, TopologyError::OnlyFaceOfShell);
}

// Threshold: faces in the shell, 3 accepted (one more than the 2 above), and
// the same cylinder driven down to 1, where it is refused. Counts: cylinder
// 2 3 3 3 1 Hl6; after one cap 2 3 2 2 1 B1 Hl5 Hf1; after both 2 3 1 1 1 B2
// Hl4 Hf2.
#[test]
fn a_shell_of_three_faces_is_accepted_and_the_cylinder_side_alone_is_refused() {
    let mut body = small_cylinder();
    let (side, top, bottom) = cylinder_faces(&body);
    assert_eq!(counts(&body), [2, 3, 3, 3, 1, 0, 6, 0]);
    assert_eq!(shell_len(&body, top), 3);
    body.remove_face(top).unwrap();
    assert_eq!(counts(&body), [2, 3, 2, 2, 1, 1, 5, 1]);
    assert_eq!(shell_len(&body, bottom), 2);
    body.remove_face(bottom).unwrap();
    assert_eq!(counts(&body), [2, 3, 1, 1, 1, 2, 4, 2]);
    assert_eq!(shell_len(&body, side), 1);
    let before = state(&body);
    let result = body.remove_face(side);
    assert_refused(&body, &before, result, TopologyError::OnlyFaceOfShell);
}

// Threshold: inner loops. 0 accepted (every face of a box), 1 refused (a hole
// with edges; a lone vertex), 2 refused (two lone vertices). Refuse when
// len >= 1. Blind hole 10 15 8 9 1; point hole box 9 12 6 7 1.
#[test]
fn a_face_with_no_hole_is_accepted_and_one_or_two_holes_are_refused() {
    let body = small_block();
    for side in SIDES {
        let face = block_face(&body, side);
        assert_eq!(body.faces().get(face).unwrap().inner_loops().len(), 0);
    }
    let mut body = small_block();
    let top = block_face(&body, Side::Top);
    body.remove_face(top).unwrap();

    // One inner loop with edges: the rim of the blind hole.
    let (mut body, top, _, _) = blind_hole();
    assert_eq!(body.faces().get(top).unwrap().inner_loops().len(), 1);
    let before = state(&body);
    let result = body.remove_face(top);
    assert_refused(&body, &before, result, TopologyError::FaceHasOtherLoops);

    // One inner loop that is a lone vertex.
    let (mut body, top) = box_with_point_hole();
    assert_eq!(body.faces().get(top).unwrap().inner_loops().len(), 1);
    let before = state(&body);
    let result = body.remove_face(top);
    assert_refused(&body, &before, result, TopologyError::FaceHasOtherLoops);

    // Two inner loops, both lone vertices.
    let mut p = pillow();
    let (ab, bc) = (p.ab, p.bc);
    add_point_hole(
        &mut p.body,
        Corner::Before(ab),
        A,
        Point3::new(0.3, 0.3, 0.0),
    );
    add_point_hole(
        &mut p.body,
        Corner::Before(bc),
        B,
        Point3::new(0.6, 0.3, 0.0),
    );
    let holed = face_of(&p.body, ab);
    assert_eq!(p.body.faces().get(holed).unwrap().inner_loops().len(), 2);
    // pillow 4 4 2 2 1 plus two spurs removed into holes: V 6, E 4, L 4.
    assert_eq!(counts(&p.body), [6, 4, 2, 4, 1, 0, 8, 0]);
    let before = state(&p.body);
    let result = p.body.remove_face(holed);
    assert_refused(&p.body, &before, result, TopologyError::FaceHasOtherLoops);
    // The other face has 0 holes, 2 faces in its shell, and goes.
    let other = if holed == p.new { p.old } else { p.new };
    assert!(p.body.remove_face(other).is_ok());
}

// Threshold: free halfedges already starting at a loop vertex. 0 accepted
// (fresh pyramid, the face opposite), 1 refused (the opposite face once N is
// gone). Fresh pyramid 5 8 5 5 1; after N 5 8 4 4 1 B1 Hl13 Hf3 (N has 3
// halfedges); the apex starts one free halfedge and no other loop vertex of
// S does.
#[test]
fn a_vertex_that_already_starts_a_free_halfedge_is_refused() {
    // 0: fresh, S (cd) alone is accepted, and so is N (ab).
    let picks: [fn(&Pyramid) -> Handle<Face>; 2] = [|p| p.cd, |p| p.ab];
    for pick in picks {
        let mut fresh = pyramid();
        let face = pick(&fresh);
        for h in outer_cycle(&fresh.body, face) {
            assert_eq!(free_starts_at(&fresh.body, origin(&fresh.body, h)), 0);
        }
        fresh.body.remove_face(face).unwrap();
        assert_eq!(counts(&fresh.body), [5, 8, 4, 4, 1, 1, 13, 3]);
    }

    // 1: after N, the apex starts one free halfedge.
    let mut p = pyramid();
    p.body.remove_face(p.ab).unwrap();
    assert_eq!(counts(&p.body), [5, 8, 4, 4, 1, 1, 13, 3]);
    let apex = outer_cycle(&p.body, p.cd)
        .into_iter()
        .map(|h| origin(&p.body, h))
        .filter(|&v| free_starts_at(&p.body, v) > 0)
        .collect::<Vec<_>>();
    assert_eq!(apex.len(), 1, "only the apex of S starts a free halfedge");
    assert_eq!(free_starts_at(&p.body, apex[0]), 1);
    assert_eq!(position(&p.body, apex[0]), APEX);
    let before = state(&p.body);
    let result = p.body.remove_face(p.cd);
    assert_refused(&p.body, &before, result, TopologyError::PinchedBoundary);
}

// The same threshold on the bowtie: T1 alone (every vertex of T2 starts 0)
// accepted; T2 once T1 is gone (the shared vertex starts 1) refused. Bowtie
// 5 6 3 3 1; after T1 5 6 2 2 1 B1 Hl9 Hf3.
#[test]
fn the_second_triangle_of_a_bowtie_is_refused_after_the_first() {
    for first in 0..2 {
        let (mut body, _, triangles) = bowtie();
        let (one, other) = (triangles[first], triangles[1 - first]);
        body.remove_face(one).unwrap();
        assert_eq!(counts(&body), [5, 6, 2, 2, 1, 1, 9, 3], "triangle {first}");
        let shared: Vec<_> = outer_cycle(&body, other)
            .into_iter()
            .map(|h| origin(&body, h))
            .filter(|&v| free_starts_at(&body, v) == 1)
            .collect();
        assert_eq!(shared.len(), 1, "one vertex shared");
        assert_eq!(position(&body, shared[0]), A);
        let before = state(&body);
        let result = body.remove_face(other);
        assert_refused(&body, &before, result, TopologyError::PinchedBoundary);
    }
}

// Threshold: times a vertex is an origin in the loop. 1 accepted (each
// triangle of the bowtie, on a fresh body, and every box face), 2 refused (the
// outer face, which has no free halfedge to cause the refusal by the other
// rule: the first rule's count is 0 everywhere).
#[test]
fn a_loop_that_touches_itself_at_a_vertex_is_refused() {
    let (mut body, outer, _) = bowtie();
    assert!(free_cycles(&body).is_empty());
    let all = outer_cycle(&body, outer);
    assert_eq!(all.len(), 6);
    let at_a = all
        .iter()
        .filter(|&&h| position(&body, origin(&body, h)) == A)
        .count();
    assert_eq!(at_a, 2);
    let others: HashSet<_> = all
        .iter()
        .map(|&h| origin(&body, h))
        .filter(|&v| position(&body, v) != A)
        .collect();
    assert_eq!(others.len(), 4, "every other vertex is an origin once");
    let before = state(&body);
    let result = body.remove_face(outer);
    assert_refused(&body, &before, result, TopologyError::PinchedBoundary);

    // Once: each triangle's loop has three distinct origins, and is accepted.
    for which in 0..2 {
        let (mut fresh, _, fresh_triangles) = bowtie();
        let face = fresh_triangles[which];
        let origins: HashSet<_> = outer_cycle(&fresh, face)
            .into_iter()
            .map(|h| origin(&fresh, h))
            .collect();
        assert_eq!(origins.len(), 3);
        fresh.remove_face(face).unwrap();
        assert_eq!(counts(&fresh), [5, 6, 2, 2, 1, 1, 9, 3]);
    }
}

// Threshold: IDs needed = 0. With no ID left the removal still succeeds, and
// uses none: last_id is the same afterwards.
#[test]
fn remove_face_needs_no_ids() {
    let mut body = with_ids_left(&small_block(), 0);
    let before = body.record().unwrap().last_id;
    assert_eq!(before, StableId::new(u64::MAX));
    let top = block_face(&body, Side::Top);
    assert_eq!(body.remove_face(top).map(|_| ()), Ok(()));
    assert_eq!(counts(&body), [8, 12, 5, 5, 1, 1, 20, 4]);
    assert_eq!(body.record().unwrap().last_id, before);
}

// The helper every ID threshold relies on: with_ids_left(body, k) leaves k
// IDs. k allocations succeed and the next fails, for k in 0, 1, 2, 3, 5.
#[test]
fn with_ids_left_leaves_exactly_k_ids() {
    let body = small_block();
    for k in [0_u64, 1, 2, 3, 5] {
        let mut record = body.record().unwrap();
        record.last_id = StableId::new(u64::MAX - k);
        let source = IdSource::new();
        Body::from_record(&record, source.clone(), tol()).unwrap();
        assert_eq!(source.last(), StableId::new(u64::MAX - k), "{k}");
        for i in 0..k {
            assert!(source.next_id().is_ok(), "{k} left, allocation {i}");
        }
        assert_eq!(source.next_id(), Err(TopologyError::IdsExhausted), "{k}");
        let loaded = with_ids_left(&body, k);
        assert_eq!(
            loaded.record().unwrap().last_id,
            StableId::new(u64::MAX - k)
        );
    }
}

// ================================================================ causes of EdgeWouldBeWire

// Cause 1: the other side of an edge is already free. After the top of a box
// is removed, a side face has a free twin on one edge. (Box 8 12 5 5 1 B1 Hl20
// Hf4 after the top.) The front face also touches the open boundary's
// vertices, so the pinch rule would refuse it too: the wire edge wins.
#[test]
fn an_edge_whose_twin_is_free_would_become_a_wire() {
    let mut body = small_block();
    let (top, front) = (block_face(&body, Side::Top), block_face(&body, Side::Front));
    body.remove_face(top).unwrap();
    assert_eq!(counts(&body), [8, 12, 5, 5, 1, 1, 20, 4]);
    assert!(
        outer_cycle(&body, front)
            .iter()
            .any(|&h| is_free(&body, twin(&body, h))),
        "the front has an edge with a free twin"
    );
    let before = state(&body);
    let result = body.remove_face(front);
    assert_refused(&body, &before, result, TopologyError::EdgeWouldBeWire);
}

// Cause 2: a seam, both halfedges on the face. Cylinder 2 3 3 3 1: the side's
// loop has four halfedges, two of them the seam's.
#[test]
fn a_seam_would_become_a_wire() {
    let mut body = small_cylinder();
    let (side, _, _) = cylinder_faces(&body);
    assert!(has_seam(&body, side));
    assert_eq!(shell_len(&body, side), 3, "not the last face of its shell");
    let before = state(&body);
    let result = body.remove_face(side);
    assert_refused(&body, &before, result, TopologyError::EdgeWouldBeWire);
}

// Cause 3: a spur, also both halfedges on the face. The spur adds a vertex and
// an edge to one face of the pillow: 5 5 2 2 1. That face is refused, and the
// other, which has no spur and four edges, can go: 5 5 1 1 1 B1, Hl6 (the
// spur's two and the four of the face that stays), Hf4.
#[test]
fn a_spur_would_become_a_wire() {
    let mut p = pillow();
    let first = outer_cycle(&p.body, p.new)[0];
    add_spur(&mut p.body, first);
    assert_eq!(counts(&p.body), [5, 5, 2, 2, 1, 0, 10, 0]);
    let before = state(&p.body);
    let result = p.body.remove_face(p.new);
    assert_refused(&p.body, &before, result, TopologyError::EdgeWouldBeWire);
    assert!(p.body.remove_face(p.old).is_ok());
    assert_eq!(counts(&p.body), [5, 5, 1, 1, 1, 1, 6, 4]);
}

// The check is made before anything changes, wherever in the loop the wire is:
// a polygon of 1000 corners with a spur at its last corner is refused with
// nothing touched, while 1000 without it is accepted. 1000 1000 2 2 1; with
// the spur 1001 1001 2 2 1; after removing the plain polygon, Hl 1000 Hf 1000.
#[test]
fn a_wire_at_the_end_of_a_long_loop_is_found_before_anything_changes() {
    let (mut body, new, _) = polygon(1000);
    assert_eq!(counts(&body), [1000, 1000, 2, 2, 1, 0, 2000, 0]);
    let last = *outer_cycle(&body, new).last().unwrap();
    add_spur(&mut body, last);
    assert_eq!(counts(&body), [1001, 1001, 2, 2, 1, 0, 2002, 0]);
    let before = state(&body);
    let result = body.remove_face(new);
    assert_refused(&body, &before, result, TopologyError::EdgeWouldBeWire);

    let (mut body, new, _) = polygon(1000);
    body.remove_face(new).unwrap();
    assert_eq!(counts(&body), [1000, 1000, 1, 1, 1, 1, 1000, 1000]);
}

// ================================================================ order of checks

// Check 1 against the rest: a handle that was live and is not now. Removed by
// remove_face itself, and by KEF (which kills the face on one side of an
// edge): both are stale for any later call. A stale handle names no data, so
// it cannot also have a hole or a wire; the pairs "stale and holes" is in
// remove_faces_boundaries.rs, where a face with a hole can be removed.
#[test]
fn a_stale_handle_is_refused() {
    let mut body = small_block();
    let top = block_face(&body, Side::Top);
    body.remove_face(top).unwrap();
    let before = state(&body);
    let result = body.remove_face(top);
    assert_refused(&body, &before, result, TopologyError::StaleHandle);

    let mut p = pillow();
    let (new, old) = (p.new, p.old);
    let edge = outer_cycle(&p.body, new)[0];
    p.body.kill_edge_face(edge, None).unwrap();
    let dead = if p.body.faces().get(new).is_err() {
        new
    } else {
        old
    };
    assert!(p.body.faces().get(dead).is_err());
    let before = state(&p.body);
    let result = p.body.remove_face(dead);
    assert_refused(&p.body, &before, result, TopologyError::StaleHandle);
}

// Check 1 before check 4: a stale handle in a body where every live shell has
// one face. (The same stale handle on the shell it left is not an "only face".)
#[test]
fn a_stale_handle_is_reported_even_when_the_live_shell_has_one_face() {
    let mut p = pillow();
    p.body.remove_face(p.new).unwrap();
    assert_eq!(shell_len(&p.body, p.old), 1);
    let before = state(&p.body);
    let result = p.body.remove_face(p.new);
    assert_refused(&p.body, &before, result, TopologyError::StaleHandle);
}

// Checks 2 before 3 before 4, in the one body that has all three: the seed,
// whose face is bounded by a lone vertex and is the shell's only face, with a
// lone-vertex hole added. Holes win. (Both of the others are present in every
// face with a lone-vertex outer loop: such a face is alone in its shell.)
#[test]
fn holes_are_reported_before_a_lone_vertex_and_before_a_last_face() {
    let (mut body, outer) = seed();
    let spur = mev(&mut body, Corner::LoneVertex(outer), A, B);
    body.kill_edge_make_hole(spur).unwrap();
    let face = body.loops().get(outer).unwrap().face();
    assert_eq!(body.faces().get(face).unwrap().inner_loops().len(), 1);
    assert_eq!(
        outer_cycle(&body, face).len(),
        0,
        "the outer loop is a vertex"
    );
    assert_eq!(body.shells().len(), 1);
    assert_eq!(shell_len(&body, face), 1);
    // 2 vertices, no edge, 1 face, 2 loops, 1 shell.
    assert_eq!(counts(&body), [2, 0, 1, 2, 1, 0, 0, 0]);
    let before = state(&body);
    let result = body.remove_face(face);
    assert_refused(&body, &before, result, TopologyError::FaceHasOtherLoops);
}

// Check 2 before checks 4 and 5 with an outer loop that has edges: a single
// face with a spur (edge A-B, both halfedges in the outer loop) and a
// lone-vertex hole at B. The shell's only face, with a wire edge, and with a
// hole: the hole is reported. 3 vertices 1 edge 1 face 2 loops 1 shell.
#[test]
fn holes_are_reported_before_a_last_face_and_before_a_wire() {
    let (mut body, outer) = seed();
    let ab = mev(&mut body, Corner::LoneVertex(outer), A, B);
    let bc = mev_after(&mut body, ab, B, C);
    body.kill_edge_make_hole(bc).unwrap();
    let face = body.loops().get(outer).unwrap().face();
    assert_eq!(outer_cycle(&body, face).len(), 2, "a spur: ab and its twin");
    assert_eq!(body.faces().get(face).unwrap().inner_loops().len(), 1);
    assert_eq!(shell_len(&body, face), 1);
    assert_eq!(counts(&body), [3, 1, 1, 2, 1, 0, 2, 0]);
    let before = state(&body);
    let result = body.remove_face(face);
    assert_refused(&body, &before, result, TopologyError::FaceHasOtherLoops);
}

// Check 3 before check 4: the first face of a body is bounded by a lone
// vertex, and is also its shell's only face. 1 0 1 1 1.
#[test]
fn a_lone_vertex_is_reported_before_a_last_face() {
    let (mut body, outer) = seed();
    let face = body.loops().get(outer).unwrap().face();
    assert_eq!(shell_len(&body, face), 1);
    assert_eq!(counts(&body), [1, 0, 1, 1, 1, 0, 0, 0]);
    let before = state(&body);
    let result = body.remove_face(face);
    assert_refused(&body, &before, result, TopologyError::LoopHasNoEdges);
}

// Check 4 before check 5: the side of a cylinder with both caps gone is the
// shell's only face, and its seam would be a wire. Cylinder after both caps:
// 2 3 1 1 1 B2 Hl4 Hf2.
#[test]
fn a_last_face_is_reported_before_a_wire() {
    let mut body = small_cylinder();
    let (side, top, bottom) = cylinder_faces(&body);
    body.remove_face(top).unwrap();
    body.remove_face(bottom).unwrap();
    assert_eq!(counts(&body), [2, 3, 1, 1, 1, 2, 4, 2]);
    assert!(has_seam(&body, side));
    let before = state(&body);
    let result = body.remove_face(side);
    assert_refused(&body, &before, result, TopologyError::OnlyFaceOfShell);
}

// Check 5 before check 6 (a), in a loop with both: the front of a box with its
// top gone has an edge with a free twin, and its vertices on that edge already
// start a free halfedge.
#[test]
fn a_wire_is_reported_before_a_free_halfedge_at_a_vertex() {
    let mut body = small_block();
    let (top, front) = (block_face(&body, Side::Top), block_face(&body, Side::Front));
    body.remove_face(top).unwrap();
    let starts = outer_cycle(&body, front)
        .into_iter()
        .filter(|&h| free_starts_at(&body, origin(&body, h)) > 0)
        .count();
    assert!(starts > 0, "the pinch rule (a) would fire as well");
    let before = state(&body);
    let result = body.remove_face(front);
    assert_refused(&body, &before, result, TopologyError::EdgeWouldBeWire);
}

// Check 5 before check 6 (b), in a loop with both: the cylinder side visits
// each of its two vertices twice and has a seam.
#[test]
fn a_wire_is_reported_before_a_loop_that_touches_itself() {
    let mut body = small_cylinder();
    let (side, _, _) = cylinder_faces(&body);
    let all = outer_cycle(&body, side);
    let vertices: HashSet<_> = all.iter().map(|&h| origin(&body, h)).collect();
    assert_eq!(all.len(), 4);
    assert_eq!(vertices.len(), 2, "each vertex is an origin twice");
    let before = state(&body);
    let result = body.remove_face(side);
    assert_refused(&body, &before, result, TopologyError::EdgeWouldBeWire);
}

// The same on the bowtie's outer face with a spur added: A twice (the pinch)
// and a wire edge. Bowtie 5 6 3 3 1; the spur makes 6 7 3 3 1.
#[test]
fn a_wire_in_a_loop_that_also_touches_itself_is_reported_as_a_wire() {
    let (mut body, outer, _) = bowtie();
    let first = outer_cycle(&body, outer)[0];
    add_spur(&mut body, first);
    assert_eq!(counts(&body), [6, 7, 3, 3, 1, 0, 14, 0]);
    let before = state(&body);
    let result = body.remove_face(outer);
    assert_refused(&body, &before, result, TopologyError::EdgeWouldBeWire);
}

// Check 6: no ID is needed or used by a refusal, so the order against IDs is
// moot; what is checked is that a refusal with no IDs left reports the
// structural fault and not an exhausted source.
#[test]
fn a_refusal_with_no_ids_left_is_still_the_structural_one() {
    let mut body = with_ids_left(&small_cylinder(), 0);
    let (side, _, _) = cylinder_faces(&body);
    let before = state(&body);
    let result = body.remove_face(side);
    assert_refused(&body, &before, result, TopologyError::EdgeWouldBeWire);
}

// ================================================================ the result

// The halfedge returned is the one the removed loop named, for every face of a
// box and of the pillow, and it is free with the old cycle from it.
#[test]
fn remove_face_returns_the_halfedge_the_loop_named() {
    for side in SIDES {
        let mut body = small_block();
        let face = block_face(&body, side);
        let named = outer_cycle(&body, face)[0];
        let old_cycle = outer_cycle(&body, face);
        let returned = body.remove_face(face).unwrap();
        assert_eq!(returned, named, "{side:?}");
        assert!(is_free(&body, returned));
        assert_eq!(cycle(&body, returned), old_cycle, "{side:?}");
    }
    for which in 0..2 {
        let mut p = pillow();
        let face = [p.new, p.old][which];
        let named = outer_cycle(&p.body, face)[0];
        assert_eq!(p.body.remove_face(face), Ok(named));
    }
}

// Nothing is made, moved or renumbered: every vertex, edge and halfedge keeps
// its handle, ID and links, and so do Vertex::outgoing and Edge::halfedge. No
// ID is used. Only the face, its loop and the shell's list change.
#[test]
fn remove_face_keeps_handles_ids_and_links_and_allocates_nothing() {
    let mut body = small_block();
    let top = block_face(&body, Side::Top);
    let before = body.record().unwrap();
    let outgoing = |body: &Body| -> Vec<_> {
        body.vertices()
            .iter()
            .map(|(h, v)| (h, v.outgoing()))
            .collect()
    };
    let named = |body: &Body| -> Vec<_> {
        body.edges()
            .iter()
            .map(|(h, e)| (h, e.halfedge()))
            .collect()
    };
    let links = |body: &Body| -> Vec<_> {
        body.halfedges()
            .iter()
            .map(|(h, e)| (h, e.origin(), e.twin(), e.next(), e.prev(), e.edge()))
            .collect()
    };
    let (o, n, l) = (outgoing(&body), named(&body), links(&body));
    let shell = body.faces().get(top).unwrap().shell();
    let others: Vec<_> = body.shells().get(shell).unwrap().faces().to_vec();
    body.remove_face(top).unwrap();
    assert_eq!((outgoing(&body), named(&body), links(&body)), (o, n, l));
    let after = body.record().unwrap();
    assert_eq!(after.last_id, before.last_id);
    assert_eq!(after.vertices, before.vertices);
    assert_eq!(after.edges, before.edges);
    // The shell keeps the order of the rest.
    let rest: Vec<_> = others.into_iter().filter(|&f| f != top).collect();
    assert_eq!(body.shells().get(shell).unwrap().faces(), rest);
}

// remove_face never splits a shell and never makes one: over every face it
// accepts, one shell stays one shell. Also counts the successes, so that a
// remove_face that refused everything would fail here: box 6, pillow 2,
// cylinder caps 2, blind-hole floor 1, bottom and four sides (6 of 8 on a
// blind hole: floor, bottom, four sides; the top has a hole, the wall a
// seam).
#[test]
fn removing_one_face_never_splits_a_shell() {
    let mut accepted = 0;
    for side in SIDES {
        let mut body = small_block();
        let face = block_face(&body, side);
        body.remove_face(face).unwrap();
        assert_eq!(counts(&body)[4], 1, "box {side:?}");
        accepted += 1;
    }
    for face in 0..2 {
        let mut p = pillow();
        p.body.remove_face([p.new, p.old][face]).unwrap();
        assert_eq!(counts(&p.body)[4], 1);
        accepted += 1;
    }
    for which in 1..3 {
        let mut body = small_cylinder();
        let all = cylinder_faces(&body);
        body.remove_face([all.0, all.1, all.2][which]).unwrap();
        assert_eq!(counts(&body)[4], 1);
        accepted += 1;
    }
    assert_eq!(accepted, 6 + 2 + 2);

    // Blind hole: 6 of its 8 faces are accepted, 2 refused.
    let (fresh, _, _, _) = blind_hole();
    let faces: Vec<_> = fresh.faces().iter().map(|(h, _)| h).collect();
    assert_eq!(faces.len(), 8);
    let mut ok = 0;
    for k in 0..faces.len() {
        let (mut body, _, _, _) = blind_hole();
        let face = body.faces().iter().map(|(h, _)| h).nth(k).unwrap();
        match body.remove_face(face) {
            Ok(_) => {
                assert_eq!(counts(&body)[4], 1);
                ok += 1;
            }
            Err(e) => assert!(
                matches!(
                    e,
                    TopologyError::FaceHasOtherLoops | TopologyError::EdgeWouldBeWire
                ),
                "{e:?}"
            ),
        }
    }
    assert_eq!(ok, 6);

    // Pyramid: all five accepted on a fresh body.
    for k in 0..5 {
        let mut p = pyramid();
        let face = [p.base, p.ab, p.bc, p.cd, p.da][k];
        p.body.remove_face(face).unwrap();
        assert_eq!(counts(&p.body)[4], 1, "pyramid face {k}");
    }
}

// ================================================================ errors

// The four variants this part adds have a message each, non-empty and
// different from one another and from the messages of the variants it is the
// inverse of.
#[test]
fn the_new_errors_have_distinct_messages() {
    let all = [
        TopologyError::LoopHasNoEdges,
        TopologyError::OnlyFaceOfShell,
        TopologyError::EdgeWouldBeWire,
        TopologyError::PinchedBoundary,
    ];
    let texts: Vec<String> = all.iter().map(ToString::to_string).collect();
    assert!(texts.iter().all(|t| !t.is_empty()));
    let mut unique = texts.clone();
    unique.sort();
    unique.dedup();
    assert_eq!(unique.len(), texts.len(), "{texts:?}");
    for old in [TopologyError::LoopHasEdges, TopologyError::FreeHalfEdge] {
        assert!(!texts.contains(&old.to_string()));
    }
}
