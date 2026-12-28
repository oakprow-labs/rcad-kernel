//! Behaviour of `Body::remove_face` (B3 part 1), through the public API only.
//! Written before the code.
//!
//! Every count below is worked out by hand from the definition of what
//! survives a removal, never read from the body under test. Counts are
//! (V, E, F, L, S, B, Hl, Hf): vertices, edges, faces, loops, shells, free cycles, halfedges on
//! loops, free halfedges. G is 0 for every body here, so
//! V - E + F + B - (L - F) - 2S = 0 must hold in each row, and `counts` checks
//! it with B found by walking free `next` cycles, never taken from the body.
//! A body from `test_bodies` is first checked against its `Facts`, with S = 1,
//! B = 0 and Hl = 2E (`checked`).
//!
//! The refusals pinned here are the oracle ones (a seam, a spur, a hole, the
//! last face, a pinch). The thresholds, the order of the checks and the ID
//! limits are in `remove_face_boundaries.rs`. Helpers are this file's own.

use geometry::{
    Curve, Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Surface, Vector2, Vector3,
};
use numeric::Tolerance;
use rcad_topology::{
    Body, BodyKind, BodyRecord, Corner, EdgeGeometry, Entity, Face, Fault, HalfEdge, Handle,
    IdSource, Loop, LoopBoundary, TopologyError, Vertex,
};
use std::collections::HashSet;
use std::sync::Arc;
use test_bodies::{BlindHole, MAX_MM, TestBody, block, block_with_blind_hole, cylinder, world};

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

/// Everything about a body that an operator and its inverse must restore,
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
/// record.
fn assert_refused<T: std::fmt::Debug>(
    body: &Body,
    before: &State,
    result: Result<T, TopologyError>,
    error: TopologyError,
) {
    assert_eq!(result.map(|_| ()), Err(error));
    assert_eq!(&state(body), before);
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
/// facts the test body states (before removing anything).
/// `Facts` has no shells, free cycles or halfedge split; those are the hand
/// numbers each test asserts next.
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

/// An open body made by `remove_face`, which starts as a solid. As a solid,
/// `validate` reports the edge of a free halfedge; as a sheet, it passes.
fn assert_open_body_is_valid_only_as_a_sheet(body: &mut Body, note: &str) {
    let free_edges: Vec<_> = free_cycles(body)
        .into_iter()
        .flatten()
        .map(|h| body.halfedges().get(h).unwrap().edge())
        .collect();
    assert_eq!(body.kind(), BodyKind::Solid, "{note}");
    let error = body.validate(tol()).unwrap_err();
    assert_eq!(error.fault, Fault::FreeEdgeOnSolid, "{note}");
    let Entity::Edge(named) = error.entity else {
        panic!("{note}: the fault names {:?}, not an edge", error.entity);
    };
    assert!(free_edges.contains(&named), "{note}");
    body.set_kind(BodyKind::Sheet);
    assert_eq!(body.validate(tol()), Ok(()), "{note}");
}

fn small_block() -> Body {
    checked(block([2.0, 3.0, 5.0], &world(), tol()).unwrap())
}

fn small_cylinder() -> Body {
    checked(cylinder(1.0, 2.0, &world(), tol()).unwrap())
}

/// 10 mm block with a round hole, 4 mm deep, from the top: (body, top, wall,
/// floor).
fn blind_hole() -> (Body, Handle<Face>, Handle<Face>, Handle<Face>) {
    let hole = BlindHole {
        centre: [5.0, 5.0],
        radius: 2.0,
        depth: 4.0,
    };
    // Checked against facts first: 10 15 8 9.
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
    cd: Handle<HalfEdge>,
    /// D to A, on `new`.
    da: Handle<HalfEdge>,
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
    Pillow {
        body,
        new,
        old,
        ab,
        bc,
        cd,
        da,
    }
}

struct Pyramid {
    body: Body,
    base: Handle<Face>,
    /// The triangles, named by the base edge each stands on.
    ab: Handle<Face>,
    bc: Handle<Face>,
    cd: Handle<Face>,
    da: Handle<Face>,
}

/// A square pyramid, 5 8 5 5 1, apex of degree 4. Opposite triangles are
/// ab-cd and bc-da. The old face of the pillow becomes the triangle da.
fn pyramid() -> Pyramid {
    let p = pillow();
    let mut body = p.body;
    let [ba, cb, dc, ad] = [p.ab, p.bc, p.cd, p.da].map(|h| twin(&body, h));
    let ap = mev(&mut body, Corner::Before(ad), A, APEX);
    let pa = twin(&body, ap);
    // Each closes a triangle from the apex, taking the run from the base
    // corner round to the apex.
    let pb = mef(&mut body, Corner::Before(pa), Corner::Before(ba), APEX, B);
    let pc = mef(&mut body, Corner::Before(pa), Corner::Before(cb), APEX, C);
    let pd = mef(&mut body, Corner::Before(pa), Corner::Before(dc), APEX, D);
    let faces = [pb, pc, pd, ad].map(|h| face_of(&body, h));
    let [ab, bc, cd, da] = faces;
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
/// twice and has no wire edge: 5 6 3 3 1. Returns (body, outer face).
fn bowtie() -> (Body, Handle<Face>) {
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
    let outer_face = face_of(&body, twin(&body, ea));
    (body, outer_face)
}

/// A lone vertex as a hole of the face the corner is in: a spur, then KEMH.
fn add_point_hole(body: &mut Body, at: Corner, from: Point3, to: Point3) -> Handle<Loop> {
    let spur = mev(body, at, from, to);
    body.kill_edge_make_hole(spur).unwrap()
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

// ================================================================ part 1: remove_face

// Box oracle 1.
#[test]
fn removing_the_top_of_a_box_leaves_one_open_boundary() {
    let mut body = small_block();
    // The facts the oracle starts from (test_bodies facts: 8 12 6 6 1).
    assert_eq!(counts(&body), [8, 12, 6, 6, 1, 0, 24, 0]);
    let top = block_face(&body, Side::Top);
    let corners = outer_points(&body, top);
    let old_loop = outer_cycle(&body, top);
    let named = old_loop[0];

    let returned = body.remove_face(top).unwrap();
    assert_eq!(counts(&body), [8, 12, 5, 5, 1, 1, 20, 4]);
    assert_eq!(returned, named);
    // The cycle is the old loop, in the same order. `free_cycles` starts a
    // cycle at its first halfedge in storage order, so turn it to start at
    // the halfedge returned before comparing.
    let free = free_cycles(&body);
    assert_eq!(free.len(), 1);
    let mut walked = free[0].clone();
    let start = walked.iter().position(|&h| h == returned).unwrap();
    walked.rotate_left(start);
    assert_eq!(walked, cycle(&body, returned));
    assert_eq!(walked, old_loop);
    let now: Vec<_> = walked
        .iter()
        .map(|&h| position(&body, origin(&body, h)))
        .collect();
    assert_eq!(now, corners);
    // The face and its loop are gone, and the shell lost it.
    assert_eq!(
        body.faces().get(top).map(|_| ()),
        Err(TopologyError::StaleHandle)
    );
    let (_, shell) = body.shells().iter().next().unwrap();
    assert_eq!(shell.faces().len(), 5);
    assert!(!shell.faces().contains(&top));
}

// Box oracle 1 for each face: by symmetry all six give the same counts.
#[test]
fn every_face_of_a_box_can_be_removed_alone() {
    for side in SIDES {
        let mut body = small_block();
        let face = block_face(&body, side);
        body.remove_face(face).unwrap();
        assert_eq!(counts(&body), [8, 12, 5, 5, 1, 1, 20, 4], "{side:?}");
    }
}

// "remove_face never needs to make a shell": on every face that
// remove_face accepts, on the box, the pillow, the cylinder caps, the floor of
// a blind hole and the pyramid, one shell stays one shell and the structure
// stays valid (`counts` runs validate_structure). Also counts the successes,
// so that a remove_face that refused everything would fail here.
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
    for which in 0..2 {
        let mut p = pillow();
        p.body.remove_face([p.new, p.old][which]).unwrap();
        assert_eq!(counts(&p.body), [4, 4, 1, 1, 1, 1, 4, 4]);
        accepted += 1;
    }
    for which in 1..3 {
        let mut body = small_cylinder();
        let all = cylinder_faces(&body);
        body.remove_face([all.0, all.1, all.2][which]).unwrap();
        assert_eq!(counts(&body), [2, 3, 2, 2, 1, 1, 5, 1]);
        accepted += 1;
    }
    let (mut body, _, _, floor) = blind_hole();
    body.remove_face(floor).unwrap();
    assert_eq!(counts(&body), [10, 15, 7, 8, 1, 1, 29, 1]);
    accepted += 1;
    assert_eq!(accepted, 6 + 2 + 2 + 1);

    let pyramid_faces = |p: &Pyramid| [p.base, p.ab, p.bc, p.cd, p.da];
    for k in 0..5 {
        let mut p = pyramid();
        let face = pyramid_faces(&p)[k];
        p.body.remove_face(face).unwrap();
        // 5 8 4 4 1, with 12 halfedges left on loops if the base went (it has
        // 4) and 13 if a triangle did (3).
        let hl = if k == 0 { 12 } else { 13 };
        assert_eq!(counts(&p.body), [5, 8, 4, 4, 1, 1, hl, 16 - hl], "face {k}");
    }
}

// Box oracle 2 and 3.
#[test]
fn a_second_face_makes_a_tube_and_a_neighbour_of_the_open_edge_is_refused() {
    let mut body = small_block();
    let (top, bottom, front) = (
        block_face(&body, Side::Top),
        block_face(&body, Side::Bottom),
        block_face(&body, Side::Front),
    );
    body.remove_face(top).unwrap();
    // After step 1 alone, a side face would be left with no face beside one of
    // its edges.
    let before = state(&body);
    let result = body.remove_face(front);
    assert_refused(&body, &before, result, TopologyError::EdgeWouldBeWire);

    body.remove_face(bottom).unwrap();
    assert_eq!(counts(&body), [8, 12, 4, 4, 1, 2, 16, 8]);
    let before = state(&body);
    let result = body.remove_face(front);
    assert_refused(&body, &before, result, TopologyError::EdgeWouldBeWire);
}

// Symmetry: removing top and bottom in either order gives the same body.
#[test]
fn removing_two_faces_gives_the_same_body_in_either_order() {
    let run = |top_first: bool| {
        let mut body = small_block();
        let (top, bottom) = (
            block_face(&body, Side::Top),
            block_face(&body, Side::Bottom),
        );
        let order = if top_first {
            [top, bottom]
        } else {
            [bottom, top]
        };
        for face in order {
            body.remove_face(face).unwrap();
        }
        state(&body)
    };
    assert_eq!(run(true), run(false));
}

// Nothing is made, moved or renumbered: every vertex, edge and halfedge keeps
// its handle and ID, and so do the links of the halfedges that become free.
#[test]
fn remove_face_keeps_handles_ids_and_links_and_allocates_nothing() {
    let mut body = small_block();
    let top = block_face(&body, Side::Top);
    let before = body.record().unwrap();
    let links = |body: &Body| -> Vec<_> {
        body.halfedges()
            .iter()
            .map(|(h, e)| (h, e.origin(), e.twin(), e.next(), e.prev(), e.edge()))
            .collect()
    };
    let (handles, vertices) = (
        links(&body),
        body.vertices()
            .iter()
            .map(|(h, v)| (h, v.outgoing()))
            .collect::<Vec<_>>(),
    );
    body.remove_face(top).unwrap();
    assert_eq!(links(&body), handles);
    let outgoing: Vec<_> = body
        .vertices()
        .iter()
        .map(|(h, v)| (h, v.outgoing()))
        .collect();
    assert_eq!(outgoing, vertices);
    let after = body.record().unwrap();
    assert_eq!(after.last_id, before.last_id);
    assert_eq!(after.vertices, before.vertices);
    assert_eq!(after.edges, before.edges);
    assert_eq!(after.halfedges.len(), before.halfedges.len());
    for (a, b) in after.halfedges.iter().zip(&before.halfedges) {
        assert_eq!(
            (a.id, a.origin, a.twin, a.next, a.prev, a.edge),
            (b.id, b.origin, b.twin, b.next, b.prev, b.edge)
        );
    }
}

// Check 5. Cylinder oracle 1: the seam is on the side face twice.
#[test]
fn a_seam_would_leave_a_wire_edge() {
    let mut body = small_cylinder();
    let (side, _, _) = cylinder_faces(&body);
    let before = state(&body);
    let result = body.remove_face(side);
    assert_refused(&body, &before, result, TopologyError::EdgeWouldBeWire);
}

// Check 5, the other half: a spur has both halfedges on the face.
#[test]
fn a_spur_would_leave_a_wire_edge() {
    let mut p = pillow();
    let from = D;
    let first = outer_cycle(&p.body, p.new)[0];
    assert_eq!(position(&p.body, origin(&p.body, first)), D);
    mev(
        &mut p.body,
        Corner::Before(first),
        from,
        Point3::new(0.2, 0.8, 0.0),
    );
    let before = state(&p.body);
    let result = p.body.remove_face(p.new);
    assert_refused(&p.body, &before, result, TopologyError::EdgeWouldBeWire);
    // The other face has no spur and a loop of four: it can go.
    assert_eq!(p.body.remove_face(p.old).map(|_| ()), Ok(()));
}

// Cylinder oracle 3: both caps can go, and then the side is the shell's only
// face. Check 4 comes before check 5, so this is OnlyFaceOfShell and not the
// wire that the seam would be.
#[test]
fn the_caps_of_a_cylinder_go_and_then_the_side_is_the_only_face() {
    let mut body = small_cylinder();
    let (side, top, bottom) = cylinder_faces(&body);
    assert_eq!(counts(&body), [2, 3, 3, 3, 1, 0, 6, 0]);
    body.remove_face(top).unwrap();
    assert_eq!(counts(&body), [2, 3, 2, 2, 1, 1, 5, 1]);
    body.remove_face(bottom).unwrap();
    assert_eq!(counts(&body), [2, 3, 1, 1, 1, 2, 4, 2]);
    let before = state(&body);
    let result = body.remove_face(side);
    assert_refused(&body, &before, result, TopologyError::OnlyFaceOfShell);
}

// Pillow oracle, threshold: faces in the shell. 2 is accepted, 1 refused.
#[test]
fn a_shell_of_two_faces_may_lose_one_and_a_shell_of_one_may_not() {
    let mut p = pillow();
    assert_eq!(counts(&p.body), [4, 4, 2, 2, 1, 0, 8, 0]);
    p.body.remove_face(p.new).unwrap();
    assert_eq!(counts(&p.body), [4, 4, 1, 1, 1, 1, 4, 4]);
    let before = state(&p.body);
    let result = p.body.remove_face(p.old);
    assert_refused(&p.body, &before, result, TopologyError::OnlyFaceOfShell);
    // 3 faces in the shell is accepted too (the box above had 6).
    let mut cap = small_cylinder();
    let (_, top, _) = cylinder_faces(&cap);
    assert_eq!(cap.remove_face(top).map(|_| ()), Ok(()));
}

// Check 3, and its place before check 4: the first face of a body is also its
// shell's only face.
#[test]
fn a_face_bounded_by_a_lone_vertex_has_no_edges_to_free() {
    let (mut body, outer) = seed();
    let face = body.loops().get(outer).unwrap().face();
    let before = state(&body);
    let result = body.remove_face(face);
    assert_refused(&body, &before, result, TopologyError::LoopHasNoEdges);
}

// Check 2, thresholds on the inner loops: 0 accepted (box top), 1 refused
// (a hole with edges, and a lone vertex), 2 refused.
#[test]
fn a_face_with_any_hole_is_refused_and_one_without_is_not() {
    let (mut body, top, _, _) = blind_hole();
    assert_eq!(body.faces().get(top).unwrap().inner_loops().len(), 1);
    let before = state(&body);
    let result = body.remove_face(top);
    assert_refused(&body, &before, result, TopologyError::FaceHasOtherLoops);

    let (mut body, top) = box_with_point_hole();
    assert_eq!(body.faces().get(top).unwrap().inner_loops().len(), 1);
    let before = state(&body);
    let result = body.remove_face(top);
    assert_refused(&body, &before, result, TopologyError::FaceHasOtherLoops);

    let mut p = pillow();
    // The corners at A and at B of the new face.
    add_point_hole(
        &mut p.body,
        Corner::Before(p.ab),
        A,
        Point3::new(0.3, 0.3, 0.0),
    );
    add_point_hole(
        &mut p.body,
        Corner::Before(p.bc),
        B,
        Point3::new(0.6, 0.3, 0.0),
    );
    assert_eq!(p.body.faces().get(p.new).unwrap().inner_loops().len(), 2);
    let before = state(&p.body);
    let result = p.body.remove_face(p.new);
    assert_refused(&p.body, &before, result, TopologyError::FaceHasOtherLoops);
    // The other face of the pillow has 0 holes and goes.
    assert_eq!(p.body.remove_face(p.old).map(|_| ()), Ok(()));
}

// Check 6, a free halfedge already there. Threshold: free halfedges already
// starting at a loop vertex. 0 accepted, 1 refused (the apex starts one once a triangle is gone).
#[test]
fn a_vertex_that_already_starts_a_free_halfedge_is_refused() {
    let p = pyramid();
    assert_eq!(counts(&p.body), [5, 8, 5, 5, 1, 0, 16, 0]);
    // Fresh, the opposite triangle alone is fine.
    let mut fresh = pyramid();
    fresh.body.remove_face(fresh.cd).unwrap();
    assert_eq!(counts(&fresh.body), [5, 8, 4, 4, 1, 1, 13, 3]);

    let mut p = pyramid();
    p.body.remove_face(p.ab).unwrap();
    assert_eq!(counts(&p.body), [5, 8, 4, 4, 1, 1, 13, 3]);
    let before = state(&p.body);
    let result = p.body.remove_face(p.cd);
    assert_refused(&p.body, &before, result, TopologyError::PinchedBoundary);
    // An adjacent triangle shares an edge with the boundary: a wire edge.
    let result = p.body.remove_face(p.bc);
    assert_refused(&p.body, &before, result, TopologyError::EdgeWouldBeWire);
    // So does the base.
    let result = p.body.remove_face(p.base);
    assert_refused(&p.body, &before, result, TopologyError::EdgeWouldBeWire);
}

// Check 6, a vertex twice in the loop. Threshold: times a vertex is an origin
// in the loop. 1 accepted (every box face), 2 refused (the outer face of two triangles at A).
#[test]
fn a_loop_that_touches_itself_at_a_vertex_is_refused() {
    let (mut body, outer) = bowtie();
    assert_eq!(counts(&body), [5, 6, 3, 3, 1, 0, 12, 0]);
    let all = outer_cycle(&body, outer);
    assert_eq!(all.len(), 6);
    let at_a = all
        .iter()
        .filter(|&&h| position(&body, origin(&body, h)) == A)
        .count();
    assert_eq!(at_a, 2);
    let before = state(&body);
    let result = body.remove_face(outer);
    assert_refused(&body, &before, result, TopologyError::PinchedBoundary);
}

// The bowtie's triangles have simple loops: removing one is accepted, and the
// shared vertex A then starts one free halfedge.
// After that, the other triangle is refused at A (check 6, a free halfedge already there).
#[test]
fn a_triangle_of_the_bowtie_can_go() {
    let (mut body, outer) = bowtie();
    let triangles: Vec<_> = body
        .faces()
        .iter()
        .map(|(h, _)| h)
        .filter(|&f| f != outer)
        .collect();
    assert_eq!(triangles.len(), 2);
    body.remove_face(triangles[0]).unwrap();
    assert_eq!(counts(&body), [5, 6, 2, 2, 1, 1, 9, 3]);
    let before = state(&body);
    let result = body.remove_face(triangles[1]);
    assert_refused(&body, &before, result, TopologyError::PinchedBoundary);
}

// The smallest polygon of the long-loop family.
#[test]
fn a_square_polygon_loses_one_face() {
    let (mut body, new, _) = polygon(4);
    assert_eq!(counts(&body), [4, 4, 2, 2, 1, 0, 8, 0]);
    body.remove_face(new).unwrap();
    assert_eq!(counts(&body), [4, 4, 1, 1, 1, 1, 4, 4]);
}

// Symmetry on the cylinder: the caps go in either order, with the same body.
#[test]
fn the_caps_of_a_cylinder_go_in_either_order() {
    let run = |top_first: bool| {
        let mut body = small_cylinder();
        let (_, top, bottom) = cylinder_faces(&body);
        let order = if top_first {
            [top, bottom]
        } else {
            [bottom, top]
        };
        body.remove_face(order[0]).unwrap();
        assert_eq!(counts(&body), [2, 3, 2, 2, 1, 1, 5, 1]);
        body.remove_face(order[1]).unwrap();
        assert_eq!(counts(&body), [2, 3, 1, 1, 1, 2, 4, 2]);
        state(&body)
    };
    assert_eq!(run(true), run(false));
}

// The decision that boundary corners need no names of their own (B1 Revisit,
// and the enhancement "kill_edge_vertex on the face side"): the existing
// operators refuse what they cannot do at an open edge with the errors they
// have, and still work on the faces beside it.
#[test]
fn existing_operators_at_an_open_boundary() {
    let mut body = small_block();
    let (top, front) = (block_face(&body, Side::Top), block_face(&body, Side::Front));
    body.remove_face(top).unwrap();
    let free = free_cycles(&body).remove(0)[0];
    let beside = twin(&body, free);
    assert!(!is_free(&body, beside));
    let before = state(&body);

    let result = body.kill_edge_vertex(beside);
    assert_refused(&body, &before, result, TopologyError::VertexHasOtherEdges);
    let result = body.kill_edge_vertex(free);
    assert_refused(&body, &before, result, TopologyError::FreeHalfEdge);
    for halfedge in [beside, free] {
        let result = body.kill_edge_face(halfedge, None);
        assert_refused(&body, &before, result, TopologyError::FreeHalfEdge);
        let result = body.kill_edge_make_hole(halfedge);
        assert_refused(&body, &before, result, TopologyError::FreeHalfEdge);
    }
    let result = body.make_edge_vertex(Corner::Before(free), B, edge_between(A, B));
    assert_refused(&body, &before, result, TopologyError::FreeHalfEdge);

    // A diagonal across the front face splits it, with the open boundary
    // untouched.
    let loop_front = outer_cycle(&body, front);
    let (from, to) = (loop_front[0], loop_front[2]);
    let (a, b) = (
        position(&body, origin(&body, from)),
        position(&body, origin(&body, to)),
    );
    body.make_edge_face(
        Corner::Before(from),
        Corner::Before(to),
        edge_between(a, b),
        None,
    )
    .unwrap();
    assert_eq!(counts(&body), [8, 13, 6, 6, 1, 1, 22, 4]);
}

// Dynamic range: the operators relink and nothing else, so the size of the
// geometry does not matter. Worked out by hand: the top corners keep z = size
// exactly. The long loop (n = 1000) has no step bound to hit.
#[test]
fn size_does_not_matter_and_neither_does_the_length_of_a_loop() {
    let t = tol().linear();
    let far = Frame::new(
        Point3::new(MAX_MM, MAX_MM, MAX_MM),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tol(),
    )
    .unwrap();
    // test_bodies refuses an edge that rounding puts under the tolerance (its
    // crate docs). At world() the sizes are exact, so the tolerance itself is
    // the smallest size. Far away a corner is rounded to a step of one ulp of
    // MAX_MM, so the smallest size kept at or above the tolerance there is
    // one step more.
    let step = MAX_MM.next_up() - MAX_MM;
    let cases = [
        (t, world(), true),
        (t + step, far, false),
        (1.0, world(), true),
        (1.0, far, false),
        (MAX_MM, world(), true),
        (MAX_MM, far, false),
    ];
    for (size, placement, at_world) in cases {
        let mut body = checked(block([size; 3], &placement, tol()).unwrap());
        let top = block_face(&body, Side::Top);
        let before: Vec<_> = body.vertices().iter().map(|(_, v)| v.position()).collect();
        body.remove_face(top).unwrap();
        assert_eq!(counts(&body), [8, 12, 5, 5, 1, 1, 20, 4], "size {size}");
        assert_open_body_is_valid_only_as_a_sheet(&mut body, &format!("size {size}"));
        let after: Vec<_> = body.vertices().iter().map(|(_, v)| v.position()).collect();
        assert_eq!(after, before);
        let cycles = free_cycles(&body);
        let corners: Vec<_> = cycles[0]
            .iter()
            .map(|&h| position(&body, origin(&body, h)))
            .collect();
        assert_eq!(corners.len(), 4);
        if at_world {
            // Worked out by hand: at world() the block runs from 0 to size,
            // so the four corners of the open boundary have z == size
            // exactly. A number from the sizes, not from the body.
            assert!(corners.iter().all(|p| p.z == size), "size {size}");
        } else {
            // Far away the coordinates are rounded once by the placement,
            // so compare with the body's own top: still all four corners
            // on one height, and every other vertex below it.
            let top_z = corners[0].z;
            assert!(corners.iter().all(|p| p.z == top_z), "size {size}");
            assert_eq!(after.iter().filter(|p| p.z == top_z).count(), 4);
        }
    }
    let (mut body, new, _) = polygon(1000);
    assert_eq!(counts(&body), [1000, 1000, 2, 2, 1, 0, 2000, 0]);
    body.remove_face(new).unwrap();
    assert_eq!(counts(&body), [1000, 1000, 1, 1, 1, 1, 1000, 1000]);
}

// ================================================================ more checks on remove_face

/// Every vertex, edge and halfedge with its handle and ID, and the links that
/// `remove_face` is promised not to touch: `Vertex::outgoing`, `Edge::halfedge`
/// and the origin, twin, next, prev and edge of each halfedge.
fn entities(body: &Body) -> Vec<String> {
    let mut all = Vec::new();
    for (h, v) in body.vertices().iter() {
        all.push(format!(
            "V {h:?} {:?} {:?}",
            body.vertices().id(h),
            v.outgoing()
        ));
    }
    for (h, e) in body.edges().iter() {
        all.push(format!(
            "E {h:?} {:?} {:?}",
            body.edges().id(h),
            e.halfedge()
        ));
    }
    for (h, e) in body.halfedges().iter() {
        let links = (e.origin(), e.twin(), e.next(), e.prev(), e.edge());
        all.push(format!("H {h:?} {:?} {links:?}", body.halfedges().id(h)));
    }
    all
}

/// Everything that `remove_face` accepts, on every body of the oracles, as
/// (name, builder of (body, face)). Builders are run again for each face so
/// that handles are the same in two runs.
type Build = fn() -> (Body, Vec<(String, Handle<Face>)>);

fn every_face_box() -> (Body, Vec<(String, Handle<Face>)>) {
    let body = small_block();
    let faces = SIDES
        .iter()
        .map(|&s| (format!("box {s:?}"), block_face(&body, s)))
        .collect();
    (body, faces)
}

fn every_face_cylinder() -> (Body, Vec<(String, Handle<Face>)>) {
    let body = small_cylinder();
    let (side, top, bottom) = cylinder_faces(&body);
    let faces = vec![
        ("cylinder side".to_string(), side),
        ("cylinder top".to_string(), top),
        ("cylinder bottom".to_string(), bottom),
    ];
    (body, faces)
}

fn every_face_pillow() -> (Body, Vec<(String, Handle<Face>)>) {
    let p = pillow();
    let faces = vec![
        ("pillow new".to_string(), p.new),
        ("pillow old".to_string(), p.old),
    ];
    (p.body, faces)
}

fn every_face_pyramid() -> (Body, Vec<(String, Handle<Face>)>) {
    let p = pyramid();
    let faces = vec![
        ("pyramid base".to_string(), p.base),
        ("pyramid ab".to_string(), p.ab),
        ("pyramid bc".to_string(), p.bc),
        ("pyramid cd".to_string(), p.cd),
        ("pyramid da".to_string(), p.da),
    ];
    (p.body, faces)
}

fn every_face_bowtie() -> (Body, Vec<(String, Handle<Face>)>) {
    let (body, outer) = bowtie();
    let mut faces = vec![("bowtie outer".to_string(), outer)];
    for (h, _) in body.faces().iter() {
        if h != outer {
            faces.push((format!("bowtie triangle {}", faces.len()), h));
        }
    }
    (body, faces)
}

fn every_face_blind_hole() -> (Body, Vec<(String, Handle<Face>)>) {
    let (body, top, wall, floor) = blind_hole();
    let mut faces = vec![
        ("blind top".to_string(), top),
        ("blind wall".to_string(), wall),
        ("blind floor".to_string(), floor),
    ];
    for side in [
        Side::Bottom,
        Side::Front,
        Side::Back,
        Side::Left,
        Side::Right,
    ] {
        faces.push((format!("blind {side:?}"), block_face(&body, side)));
    }
    (body, faces)
}

fn every_face_long_loop() -> (Body, Vec<(String, Handle<Face>)>) {
    let (body, new, _) = polygon(1000);
    (body, vec![("long loop".to_string(), new)])
}

/// How many faces `remove_face` accepts on each body, which is the number a
/// remove_face that refused everything would fail: the spec's accept counts.
/// (box 6, cylinder 2: the side has a seam, pillow 2, pyramid 5, bowtie 2: the
/// outer face passes a vertex twice, blind hole 6 of 8: the top has a hole and
/// the wall a seam, long loop 1.) Derived by hand from the
/// checks of `remove_face`.
#[test]
fn remove_face_accepts_exactly_the_faces_the_rules_allow() {
    let cases: [(&str, Build, usize, usize); 7] = [
        ("box", every_face_box, 6, 6),
        ("cylinder", every_face_cylinder, 3, 2),
        ("pillow", every_face_pillow, 2, 2),
        ("pyramid", every_face_pyramid, 5, 5),
        ("bowtie", every_face_bowtie, 3, 2),
        ("blind hole", every_face_blind_hole, 8, 6),
        ("long loop", every_face_long_loop, 1, 1),
    ];
    for (name, build, faces, accepted) in cases {
        let mut got = 0;
        let mut seen = 0;
        let (probe, list) = build();
        drop(probe);
        for (which, (what, _)) in list.iter().enumerate() {
            let (mut body, list) = build();
            let face = list[which].1;
            seen += 1;
            let before = entities(&body);
            let result = body.remove_face(face);
            if result.is_ok() {
                got += 1;
                // Never splits: one shell stays one shell.
                assert_eq!(body.shells().len(), 1, "{what}");
                // No vertex, edge or halfedge changes handle, ID or link.
                assert_eq!(entities(&body), before, "{what}");
                counts(&body);
            } else {
                assert!(body.faces().get(face).is_ok(), "{what}: refused but gone");
            }
        }
        assert_eq!(seen, faces, "{name}: faces tried");
        assert_eq!(got, accepted, "{name}: accepted");
    }
}

// The shell keeps its handle and ID, and loses only the face, with the
// others in the order they had.
#[test]
fn the_shell_keeps_its_name_and_its_other_faces_in_order() {
    for side in SIDES {
        let mut body = small_block();
        let face = block_face(&body, side);
        let (shell, listed) = {
            let (h, s) = body.shells().iter().next().unwrap();
            (h, s.faces().to_vec())
        };
        let id = body.shells().id(shell).unwrap();
        body.remove_face(face).unwrap();
        assert_eq!(body.shells().len(), 1);
        let (now, s) = body.shells().iter().next().unwrap();
        assert_eq!(now, shell, "{side:?}");
        assert_eq!(body.shells().id(now).unwrap(), id, "{side:?}");
        let want: Vec<_> = listed.iter().copied().filter(|&f| f != face).collect();
        assert_eq!(s.faces(), want.as_slice(), "{side:?}");
        for &f in s.faces() {
            assert_eq!(body.faces().get(f).unwrap().shell(), shell);
        }
    }
}

// Box oracle 1 on a body that must be valid as well as well formed: an open
// box and an open cylinder have real geometry and free halfedges are on no
// loop. As a solid validate reports a free edge; as a sheet it passes.
#[test]
fn an_open_box_and_an_open_cylinder_still_validate() {
    let mut body = small_block();
    let top = block_face(&body, Side::Top);
    body.remove_face(top).unwrap();
    assert_open_body_is_valid_only_as_a_sheet(&mut body, "open box");

    for which in [1, 2] {
        let mut body = small_cylinder();
        let all = cylinder_faces(&body);
        body.remove_face([all.0, all.1, all.2][which]).unwrap();
        assert_eq!(counts(&body), [2, 3, 2, 2, 1, 1, 5, 1]);
        assert_open_body_is_valid_only_as_a_sheet(&mut body, "open cylinder");
    }
}

// Blind hole oracle 3: the floor goes alone, the shell stays one.
#[test]
fn the_floor_of_a_blind_hole_goes_alone() {
    let (mut body, _, _, floor) = blind_hole();
    assert_eq!(counts(&body), [10, 15, 8, 9, 1, 0, 30, 0]);
    let named = outer_cycle(&body, floor)[0];
    assert_eq!(body.remove_face(floor), Ok(named));
    assert_eq!(counts(&body), [10, 15, 7, 8, 1, 1, 29, 1]);
    assert_eq!(free_cycles(&body)[0], vec![named]);
}

// Pyramid oracle 1 and the first half of 2: a triangle goes, and the opposite
// one is accepted on a fresh body (count 0 at the apex).
#[test]
fn a_triangle_of_a_pyramid_goes() {
    let mut p = pyramid();
    assert_eq!(counts(&p.body), [5, 8, 5, 5, 1, 0, 16, 0]);
    p.body.remove_face(p.ab).unwrap();
    assert_eq!(counts(&p.body), [5, 8, 4, 4, 1, 1, 13, 3]);
    let mut fresh = pyramid();
    fresh.body.remove_face(fresh.cd).unwrap();
    assert_eq!(counts(&fresh.body), [5, 8, 4, 4, 1, 1, 13, 3]);
    // The base is a square: 12 halfedges stay on faces, 4 are free.
    let mut base = pyramid();
    base.body.remove_face(base.base).unwrap();
    assert_eq!(counts(&base.body), [5, 8, 4, 4, 1, 1, 12, 4]);
}

// Point hole oracle 3: a side face of the box whose top has a lone vertex as a
// hole. 9 12 5 6 1, B1, Hl 20, Hf 4; the lone vertex keeps handle, ID,
// position and loop.
#[test]
fn a_lone_vertex_hole_on_another_face_is_left_alone() {
    let (mut body, top) = box_with_point_hole();
    let hole = body.faces().get(top).unwrap().inner_loops()[0];
    let LoopBoundary::Vertex(lone) = body.loops().get(hole).unwrap().boundary() else {
        panic!("the hole is a lone vertex");
    };
    let before = (
        body.vertices().id(lone).unwrap(),
        position(&body, lone),
        body.loops().id(hole).unwrap(),
    );
    let front = block_face(&body, Side::Front);
    body.remove_face(front).unwrap();
    assert_eq!(counts(&body), [9, 12, 5, 6, 1, 1, 20, 4]);
    let after = (
        body.vertices().id(lone).unwrap(),
        position(&body, lone),
        body.loops().id(hole).unwrap(),
    );
    assert_eq!(after, before);
    assert_eq!(body.faces().get(top).unwrap().inner_loops(), [hole]);
    assert_eq!(
        body.loops().get(hole).unwrap().boundary(),
        LoopBoundary::Vertex(lone)
    );
}

// Cylinder oracle 4 in both orders, and box top/bottom, with the record and
// not only the snapshot compared (symmetry).
#[test]
fn removing_two_faces_in_either_order_gives_the_same_record() {
    let box_run = |top_first: bool| {
        let mut body = small_block();
        let (top, bottom) = (
            block_face(&body, Side::Top),
            block_face(&body, Side::Bottom),
        );
        let order = if top_first {
            [top, bottom]
        } else {
            [bottom, top]
        };
        for face in order {
            body.remove_face(face).unwrap();
        }
        assert_eq!(counts(&body), [8, 12, 4, 4, 1, 2, 16, 8]);
        state(&body)
    };
    assert_eq!(box_run(true), box_run(false));
    let cylinder_run = |top_first: bool| {
        let mut body = small_cylinder();
        let (_, top, bottom) = cylinder_faces(&body);
        let order = if top_first {
            [top, bottom]
        } else {
            [bottom, top]
        };
        for face in order {
            body.remove_face(face).unwrap();
        }
        state(&body)
    };
    assert_eq!(cylinder_run(true), cylinder_run(false));
}
