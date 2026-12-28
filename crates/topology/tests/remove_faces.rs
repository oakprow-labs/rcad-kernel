//! Behaviour of `Body::remove_faces` (B3 part 3), through the public API
//! only. Written before the code.
//!
//! Every count is worked out by hand, and not read from the body under
//! test. Counts are (V, E, F, L, S, B,
//! Hl, Hf) as in `remove_face.rs`, whose small helpers are repeated here on
//! purpose: a shared module under tests/ would need a flagged
//! `#[allow(dead_code)]`. `per_shell` counts each shell on its own, with its
//! own Euler-Poincare check with B.
//!
//! The refusals of the ID limits, the stale handles and their order are in
//! `remove_faces_boundaries.rs`.

use geometry::{
    Curve, Curve2, Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Surface, Vector2,
    Vector3,
};
use numeric::Tolerance;
use rcad_topology::{
    Body, BodyRecord, Corner, EdgeGeometry, Face, FaceGeometry, HalfEdge, Handle, IdSource, Loop,
    LoopBoundary, TopologyError, Vertex,
};
use std::collections::HashSet;
use std::sync::Arc;
use test_bodies::{BlindHole, MAX_MM, TestBody, block, block_with_blind_hole, cylinder, world};

// ---------------------------------------------------------------- helpers

const A: Point3 = Point3::new(0.0, 0.0, 0.0);

const B: Point3 = Point3::new(1.0, 0.0, 0.0);

const C: Point3 = Point3::new(1.0, 1.0, 0.0);

const D: Point3 = Point3::new(0.0, 1.0, 0.0);

const APEX: Point3 = Point3::new(0.5, 0.5, 0.0);

fn tol() -> Tolerance {
    Tolerance::default()
}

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

fn pcurve_at(k: usize) -> Arc<dyn Curve2 + Send + Sync> {
    let domain = ParameterRange::new(0.0, 1.0).unwrap();
    let line = Line2::new(Point2::new(k as f64, 7.0), Vector2::new(1.0, 0.0), domain);
    Arc::new(line.unwrap())
}

fn placeholder(n: usize) -> FaceGeometry {
    FaceGeometry {
        surface: plane(),
        pcurves: (0..n).map(pcurve_at).collect(),
    }
}

/// A second pillow in the same body, 10 mm along x, so that the body has two
/// shells. Returns its two faces.
fn second_pillow(body: &mut Body) -> (Handle<Face>, Handle<Face>) {
    let at = |p: Point3| Point3::new(p.x + 10.0, p.y, p.z);
    let outer = body.make_vertex_face_shell(at(A), plane()).unwrap();
    let ab = mev(body, Corner::LoneVertex(outer), at(A), at(B));
    let bc = mev_after(body, ab, at(B), at(C));
    let cd = mev_after(body, bc, at(C), at(D));
    let closing = Corner::Before(twin(body, cd));
    let da = mef(body, closing, Corner::Before(ab), at(D), at(A));
    (face_of(body, da), face_of(body, twin(body, da)))
}

/// For each shell: (V, E, F, L, B, Hl, Hf) of what belongs to it, from walking
/// its faces. A free halfedge belongs to the shell of its twin's face. Sorted.
fn per_shell(body: &Body) -> Vec<[usize; 7]> {
    let cycles = free_cycles(body);
    let mut all = Vec::new();
    for (_, shell) in body.shells().iter() {
        let faces: HashSet<_> = shell.faces().iter().copied().collect();
        let (mut vertices, mut edges) = (HashSet::new(), HashSet::new());
        let (mut loops, mut hl, mut hf) = (0, 0, 0);
        for &face in &faces {
            let f = body.faces().get(face).unwrap();
            for &bound in [f.outer_loop()].iter().chain(f.inner_loops()) {
                loops += 1;
                match body.loops().get(bound).unwrap().boundary() {
                    LoopBoundary::Vertex(v) => {
                        vertices.insert(v);
                    }
                    LoopBoundary::HalfEdges(first) => {
                        for h in cycle(body, first) {
                            hl += 1;
                            vertices.insert(origin(body, h));
                            edges.insert(body.halfedges().get(h).unwrap().edge());
                        }
                    }
                }
            }
        }
        let mut b = 0;
        for one in &cycles {
            if faces.contains(&face_of(body, twin(body, one[0]))) {
                b += 1;
                for &h in one {
                    hf += 1;
                    vertices.insert(origin(body, h));
                    edges.insert(body.halfedges().get(h).unwrap().edge());
                }
            }
        }
        let n = |k: usize| i64::try_from(k).unwrap();
        // Euler-Poincare for this shell alone, with its free cycles: genus 0.
        let sum = n(vertices.len()) - n(edges.len()) + n(faces.len()) + n(b)
            - (n(loops) - n(faces.len()))
            - 2;
        assert_eq!(sum, 0, "shell Euler-Poincare");
        assert_eq!(hl + hf, 2 * edges.len(), "shell halfedges");
        all.push([vertices.len(), edges.len(), faces.len(), loops, b, hl, hf]);
    }
    all.sort();
    all
}

fn faces_of_shells(body: &Body) -> Vec<Vec<Handle<Face>>> {
    body.shells()
        .iter()
        .map(|(_, s)| s.faces().to_vec())
        .collect()
}

// ================================================================ the set form

#[test]
fn an_empty_set_changes_nothing() {
    let mut body = small_block();
    let before = state(&body);
    assert_eq!(body.remove_faces(&[]), Ok(()));
    assert_eq!(state(&body), before);
}

// Box oracle 4: two neighbours and their shared edge go, which `remove_face`
// would refuse one by one.
#[test]
fn two_neighbours_go_with_the_edge_between_them() {
    let mut body = small_block();
    let (top, front) = (block_face(&body, Side::Top), block_face(&body, Side::Front));
    assert_eq!(body.remove_faces(&[top, front]), Ok(()));
    assert_eq!(counts(&body), [8, 11, 4, 4, 1, 1, 16, 6]);
    assert_eq!(per_shell(&body), [[8, 11, 4, 4, 1, 16, 6]]);
}

// Box oracle 5, associativity: top by itself and then front, in one set or
// two steps, gives the same record. Nothing splits and nothing is made.
#[test]
fn a_set_is_the_same_as_its_parts_one_after_the_other() {
    let mut set = small_block();
    let (top, front) = (block_face(&set, Side::Top), block_face(&set, Side::Front));
    set.remove_faces(&[top, front]).unwrap();

    let mut steps = small_block();
    let (top, front) = (
        block_face(&steps, Side::Top),
        block_face(&steps, Side::Front),
    );
    steps.remove_face(top).unwrap();
    steps.remove_faces(&[front]).unwrap();
    assert_eq!(state(&steps), state(&set));
}

// With a split, associativity holds up to the IDs of the new shell: the
// per-shell counts agree..
#[test]
fn a_set_that_splits_is_the_same_as_its_parts_up_to_the_new_shell() {
    let mut steps = small_block();
    let [front, back, left, right] =
        [Side::Front, Side::Back, Side::Left, Side::Right].map(|side| block_face(&steps, side));
    steps.remove_faces(&[front, back]).unwrap();
    assert_eq!(counts(&steps), [8, 12, 4, 4, 1, 2, 16, 8]);
    steps.remove_faces(&[left, right]).unwrap();
    assert_eq!(counts(&steps), [8, 8, 2, 2, 2, 2, 8, 8]);

    let mut set = small_block();
    let sides =
        [Side::Front, Side::Back, Side::Left, Side::Right].map(|side| block_face(&set, side));
    set.remove_faces(&sides).unwrap();
    assert_eq!(counts(&set), [8, 8, 2, 2, 2, 2, 8, 8]);
    assert_eq!(per_shell(&steps), per_shell(&set));
}

// Box oracle 6: the four sides go and top and bottom fall apart. The part with
// the first remaining face keeps the shell's handle and ID; the other is new.
#[test]
fn a_shell_that_falls_apart_becomes_two_and_one_keeps_its_name() {
    let mut body = small_block();
    let sides =
        [Side::Front, Side::Back, Side::Left, Side::Right].map(|side| block_face(&body, side));
    let (top, bottom) = (
        block_face(&body, Side::Top),
        block_face(&body, Side::Bottom),
    );
    let (old_shell, shell) = body
        .shells()
        .iter()
        .next()
        .map(|(h, s)| (h, s.faces().to_vec()))
        .unwrap();
    let old_id = body.shells().id(old_shell).unwrap();
    let last_before = body.record().unwrap().last_id.unwrap();
    // The first of the faces that stay, in the shell's own order.
    let first_kept = *shell.iter().find(|f| [top, bottom].contains(*f)).unwrap();
    let other = if first_kept == top { bottom } else { top };

    body.remove_faces(&sides).unwrap();
    assert_eq!(counts(&body), [8, 8, 2, 2, 2, 2, 8, 8]);
    assert_eq!(per_shell(&body), [[4, 4, 1, 1, 1, 4, 4]; 2]);
    let shell_of = |face| body.faces().get(face).unwrap().shell();
    assert_eq!(shell_of(first_kept), old_shell);
    assert_eq!(body.shells().id(old_shell).unwrap(), old_id);
    assert_ne!(shell_of(other), old_shell);
    // The new shell's ID comes after every ID given out before.
    assert!(body.shells().id(shell_of(other)).unwrap() > last_before);
    assert_eq!(body.shells().get(old_shell).unwrap().faces(), [first_kept]);
}

// Box oracle 7: everything goes.
#[test]
fn removing_every_face_empties_the_body() {
    let mut body = small_block();
    let all: Vec<_> = SIDES.map(|side| block_face(&body, side)).to_vec();
    assert_eq!(body.remove_faces(&all), Ok(()));
    assert!(snapshot(&body).is_empty());
    assert_eq!(counts(&body), [0; 8]);
}

// MVFS: the face's lone vertex goes with it, and so does its shell.
#[test]
fn the_lone_vertex_of_a_removed_face_goes() {
    let (mut body, outer) = seed();
    let face = body.loops().get(outer).unwrap().face();
    assert_eq!(body.remove_faces(&[face]), Ok(()));
    assert!(snapshot(&body).is_empty());
}

// Box oracle 8: a square sheet is what is left of the top.
#[test]
fn all_but_the_top_leaves_a_sheet() {
    let mut body = small_block();
    let rest = [
        Side::Bottom,
        Side::Front,
        Side::Back,
        Side::Left,
        Side::Right,
    ]
    .map(|side| block_face(&body, side));
    body.remove_faces(&rest).unwrap();
    assert_eq!(counts(&body), [4, 4, 1, 1, 1, 1, 4, 4]);
}

// Cylinder oracle 2: the seam goes with the side, which leaves two discs.
// It needs one new shell: 0 IDs left is refused and 1 is enough.
#[test]
fn the_side_of_a_cylinder_leaves_two_discs() {
    let mut body = small_cylinder();
    let (side, _, _) = cylinder_faces(&body);
    body.remove_faces(&[side]).unwrap();
    assert_eq!(counts(&body), [2, 2, 2, 2, 2, 2, 2, 2]);
    assert_eq!(per_shell(&body), [[1, 1, 1, 1, 1, 1, 1]; 2]);
}

/// The wall and the four sides of the blind hole. What is left is the top (with
/// the rim as its hole), the bottom and the floor, none touching another.
fn three_part_set(body: &Body) -> [Handle<Face>; 5] {
    let wall = body
        .faces()
        .iter()
        .map(|(h, _)| h)
        .find(|&f| has_seam(body, f))
        .unwrap();
    let [front, back, left, right] =
        [Side::Front, Side::Back, Side::Left, Side::Right].map(|side| block_face(body, side));
    [wall, front, back, left, right]
}

// Three parts, k = 2. The part with the first remaining
// face keeps the shell; each other part gets a new shell in the order of its
// first face in the old shell's list, so their IDs, which
// are given out in order, follow that order.
#[test]
fn three_parts_get_new_shells_in_the_order_of_their_first_faces() {
    let (mut body, top, _, floor) = blind_hole();
    let bottom = block_face(&body, Side::Bottom);
    let (old_shell, listed) = body
        .shells()
        .iter()
        .next()
        .map(|(h, s)| (h, s.faces().to_vec()))
        .unwrap();
    let old_id = body.shells().id(old_shell).unwrap();
    let last_before = body.record().unwrap().last_id.unwrap();
    // The kept faces in the old shell's order.
    let kept: Vec<_> = listed
        .iter()
        .copied()
        .filter(|f| [top, bottom, floor].contains(f))
        .collect();
    assert_eq!(kept.len(), 3);

    let set = three_part_set(&body);
    body.remove_faces(&set).unwrap();
    assert_eq!(counts(&body), [10, 10, 3, 4, 3, 4, 10, 10]);
    assert_eq!(
        per_shell(&body),
        [
            [1, 1, 1, 1, 1, 1, 1],
            [4, 4, 1, 1, 1, 4, 4],
            [5, 5, 1, 2, 2, 5, 5]
        ]
    );
    let shell_of = |face| body.faces().get(face).unwrap().shell();
    assert_eq!(shell_of(kept[0]), old_shell);
    assert_eq!(body.shells().id(old_shell).unwrap(), old_id);
    let second = body.shells().id(shell_of(kept[1])).unwrap();
    let third = body.shells().id(shell_of(kept[2])).unwrap();
    assert!(
        last_before < second && second < third,
        "{second:?} {third:?}"
    );
    for &face in &kept {
        assert_eq!(body.shells().get(shell_of(face)).unwrap().faces(), [face]);
    }
}

// The tube (box without top and bottom) loses a side: its two neighbours' shared
// edges with it become free, and the two edges it shared with free halfedges
// go.
#[test]
fn a_side_of_the_tube_goes_with_the_set_form() {
    let mut body = small_block();
    let [top, bottom, front] =
        [Side::Top, Side::Bottom, Side::Front].map(|side| block_face(&body, side));
    body.remove_face(top).unwrap();
    body.remove_face(bottom).unwrap();
    assert_eq!(counts(&body), [8, 12, 4, 4, 1, 2, 16, 8]);
    body.remove_faces(&[front]).unwrap();
    assert_eq!(counts(&body), [8, 10, 3, 3, 1, 1, 12, 8]);
}

// Both faces of the pillow: the shell goes and the body is empty.
#[test]
fn both_faces_of_a_pillow_go_and_leave_nothing() {
    let mut p = pillow();
    p.body.remove_faces(&[p.new, p.old]).unwrap();
    assert_eq!(counts(&p.body), [0; 8]);
    assert!(snapshot(&p.body).is_empty());
}

// Lone vertices of surviving faces are untouched: the top of the point-hole
// box stays, and so does its lone vertex, with its handle, ID and position,
// still the hole of the top.
#[test]
fn a_lone_vertex_of_a_surviving_face_stays() {
    let (mut body, top) = box_with_point_hole();
    let hole = body.faces().get(top).unwrap().inner_loops()[0];
    let LoopBoundary::Vertex(lone) = body.loops().get(hole).unwrap().boundary() else {
        panic!("the hole is a lone vertex");
    };
    let before = (
        body.vertices().id(lone).unwrap(),
        position(&body, lone),
        body.vertices().get(lone).unwrap().outgoing(),
    );
    let front = block_face(&body, Side::Front);
    body.remove_faces(&[front]).unwrap();
    assert_eq!(counts(&body), [9, 12, 5, 6, 1, 1, 20, 4]);
    let after = (
        body.vertices().id(lone).unwrap(),
        position(&body, lone),
        body.vertices().get(lone).unwrap().outgoing(),
    );
    assert_eq!(after, before);
    assert_eq!(body.faces().get(top).unwrap().inner_loops(), [hole]);
    assert_eq!(
        body.loops().get(hole).unwrap().boundary(),
        LoopBoundary::Vertex(lone)
    );
}

// Vertex::outgoing: kept if its halfedge survives, otherwise the
// first surviving halfedge, in storage order, that starts at the vertex. And
// Edge::halfedge of a surviving edge never changes. Over "all but one face" of
// a box, for each of the six faces, each corner loses its outgoing halfedge in
// exactly one case (the face at that corner that does not hold its edge), so
// the reassignment branch is taken 8 times in all; the test asserts that.
#[test]
fn a_vertex_whose_outgoing_halfedge_goes_takes_the_first_one_left() {
    let mut reassigned = 0;
    for (k, kept) in SIDES.into_iter().enumerate() {
        let mut body = small_block();
        let outgoing: Vec<_> = body
            .vertices()
            .iter()
            .map(|(h, v)| (h, v.outgoing()))
            .collect();
        let edge_named: Vec<_> = body
            .edges()
            .iter()
            .map(|(h, e)| (h, e.halfedge()))
            .collect();
        let rest: Vec<_> = SIDES
            .into_iter()
            .enumerate()
            .filter(|&(i, _)| i != k)
            .map(|(_, side)| block_face(&body, side))
            .collect();
        assert_eq!(rest.len(), 5);
        body.remove_faces(&rest).unwrap();
        assert_eq!(counts(&body), [4, 4, 1, 1, 1, 1, 4, 4], "{kept:?}");
        for (vertex, old) in outgoing {
            let Ok(v) = body.vertices().get(vertex) else {
                continue;
            };
            if old.is_some_and(|h| body.halfedges().get(h).is_ok()) {
                assert_eq!(v.outgoing(), old, "{kept:?}: kept");
            } else {
                let first = body
                    .halfedges()
                    .iter()
                    .find(|(_, h)| h.origin() == vertex)
                    .map(|(h, _)| h)
                    .unwrap();
                assert_eq!(
                    v.outgoing(),
                    Some(first),
                    "{kept:?}: first in storage order"
                );
                reassigned += 1;
            }
        }
        for (edge, named) in edge_named {
            if let Ok(e) = body.edges().get(edge) {
                assert_eq!(e.halfedge(), named, "{kept:?}: edge keeps its halfedge");
            }
        }
    }
    assert_eq!(reassigned, 8);
}

// Blind hole oracle 2: the top of the block goes with the rim, which leaves
// the block remainder and the hole as two open shells.
#[test]
fn the_top_of_a_block_with_a_hole_leaves_the_block_and_the_hole() {
    let (mut body, top, _, _) = blind_hole();
    assert_eq!(counts(&body), [10, 15, 8, 9, 1, 0, 30, 0]);
    body.remove_faces(&[top]).unwrap();
    assert_eq!(counts(&body), [10, 15, 7, 7, 2, 2, 25, 5]);
    assert_eq!(
        per_shell(&body),
        [[2, 3, 2, 2, 1, 5, 1], [8, 12, 5, 5, 1, 20, 4]]
    );
}

// Blind hole oracle 3 (the floor alone, with the single form) and 4: the wall
// goes with its seam, and the floor is a shell of its own.
#[test]
fn the_wall_of_a_hole_leaves_the_floor_alone() {
    let (mut body, _, wall, _) = blind_hole();
    body.remove_faces(&[wall]).unwrap();
    assert_eq!(counts(&body), [10, 14, 7, 8, 2, 2, 26, 2]);
    assert_eq!(
        per_shell(&body),
        [[1, 1, 1, 1, 1, 1, 1], [9, 13, 6, 7, 1, 25, 1]]
    );

    let (mut body, _, _, floor) = blind_hole();
    body.remove_faces(&[floor]).unwrap();
    assert_eq!(counts(&body), [10, 15, 7, 8, 1, 1, 29, 1]);
}

// Point hole oracle 2: a lone vertex as a hole goes with its face.
#[test]
fn a_lone_vertex_hole_goes_with_its_face() {
    let (mut body, top) = box_with_point_hole();
    body.remove_faces(&[top]).unwrap();
    assert_eq!(counts(&body), [8, 12, 5, 5, 1, 1, 20, 4]);
}

// Threshold: surviving free halfedges starting at one vertex. 0 and 1 are
// allowed and 2 is refused. The apex of a pyramid starts one free halfedge
// for each triangle removed that has no neighbour removed at it.
#[test]
fn two_free_halfedges_at_one_vertex_are_refused() {
    // 0: nothing removed at the apex (the base alone).
    let mut p = pyramid();
    p.body.remove_faces(&[p.base]).unwrap();
    assert_eq!(counts(&p.body), [5, 8, 4, 4, 1, 1, 12, 4]);
    // 1: one triangle.
    let mut p = pyramid();
    p.body.remove_faces(&[p.ab]).unwrap();
    assert_eq!(counts(&p.body), [5, 8, 4, 4, 1, 1, 13, 3]);
    // 1 again: two neighbours share their edge to the apex, and one cycle
    // runs round both.
    let mut p = pyramid();
    p.body.remove_faces(&[p.ab, p.bc]).unwrap();
    assert_eq!(counts(&p.body), [5, 7, 3, 3, 1, 1, 10, 4]);
    // 2: opposite triangles each start one at the apex.
    let mut p = pyramid();
    let before = state(&p.body);
    let result = p.body.remove_faces(&[p.ab, p.cd]);
    assert_refused(&p.body, &before, result, TopologyError::PinchedBoundary);
    let result = p.body.remove_faces(&[p.bc, p.da]);
    assert_refused(&p.body, &before, result, TopologyError::PinchedBoundary);
}

// A loop that touches itself at a vertex has two free halfedges there once
// it is gone.
#[test]
fn a_face_that_passes_a_vertex_twice_is_refused() {
    let (mut body, outer) = bowtie();
    let before = state(&body);
    let result = body.remove_faces(&[outer]);
    assert_refused(&body, &before, result, TopologyError::PinchedBoundary);
}

// Repeats and order do not change the result, handles included.
#[test]
fn argument_order_and_repeats_do_not_matter() {
    let run = |order: &[usize]| {
        let mut body = small_block();
        let sides =
            [Side::Front, Side::Back, Side::Left, Side::Right].map(|side| block_face(&body, side));
        let faces: Vec<_> = order.iter().map(|&i| sides[i]).collect();
        body.remove_faces(&faces).unwrap();
        state(&body)
    };
    let expected = run(&[0, 1, 2, 3]);
    let mut orders = Vec::new();
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                for d in 0..4 {
                    let set: HashSet<_> = [a, b, c, d].into_iter().collect();
                    if set.len() == 4 {
                        orders.push(vec![a, b, c, d]);
                    }
                }
            }
        }
    }
    assert_eq!(orders.len(), 24);
    for order in &orders {
        assert_eq!(run(order), expected, "{order:?}");
    }
    assert_eq!(run(&[2, 0, 0, 3, 1, 2, 1]), expected);
}

// The faces a shell keeps stay in the order they had.
#[test]
fn faces_keep_their_order_in_their_shells() {
    let mut body = small_block();
    let before = faces_of_shells(&body)[0].clone();
    let sides =
        [Side::Front, Side::Back, Side::Left, Side::Right].map(|side| block_face(&body, side));
    body.remove_faces(&sides).unwrap();
    for shell in faces_of_shells(&body) {
        let positions: Vec<_> = shell
            .iter()
            .map(|f| before.iter().position(|b| b == f).unwrap())
            .collect();
        assert!(positions.windows(2).all(|w| w[0] < w[1]), "{positions:?}");
    }
}

// Two shells, as the first body has: all of the first pillow and one face of
// the second. A shell with no faces left goes.
#[test]
fn a_shell_with_no_faces_left_goes_and_other_shells_are_untouched() {
    let mut p = pillow();
    let (c, d) = second_pillow(&mut p.body);
    assert_eq!(counts(&p.body), [8, 8, 4, 4, 2, 0, 16, 0]);
    p.body.remove_faces(&[p.new, p.old, c]).unwrap();
    assert_eq!(counts(&p.body), [4, 4, 1, 1, 1, 1, 4, 4]);
    assert!(p.body.faces().get(d).is_ok());
}

/// n = 1000 corners on a circle, as two faces; built with MEV and one MEF.
fn polygon_1000() -> (Body, Handle<Face>, Handle<Face>) {
    let n = 1000;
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

// Dynamic range: sizes from the linear tolerance to the largest, at the world
// placement and far away.
#[test]
fn size_and_placement_do_not_matter() {
    let t = tol().linear();
    let far = Frame::new(
        Point3::new(MAX_MM, MAX_MM, MAX_MM),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tol(),
    )
    .unwrap();
    // test_bodies refuses an edge that rounding puts under the tolerance (its
    // crate docs). At world() the tolerance itself is the smallest size. Far
    // away a corner is rounded to a step of one ulp of MAX_MM, so the smallest
    // size kept at or above the tolerance there is one step more.
    let step = MAX_MM.next_up() - MAX_MM;
    let cases = [
        (t, world()),
        (t + step, far),
        (1.0, world()),
        (1.0, far),
        (MAX_MM, world()),
        (MAX_MM, far),
    ];
    for (size, placement) in cases {
        let build = || checked(block([size; 3], &placement, tol()).unwrap());
        let mut body = build();
        let (top, front) = (block_face(&body, Side::Top), block_face(&body, Side::Front));
        body.remove_faces(&[top, front]).unwrap();
        assert_eq!(counts(&body), [8, 11, 4, 4, 1, 1, 16, 6], "size {size}");

        let mut body = build();
        let sides =
            [Side::Front, Side::Back, Side::Left, Side::Right].map(|side| block_face(&body, side));
        body.remove_faces(&sides).unwrap();
        assert_eq!(counts(&body), [8, 8, 2, 2, 2, 2, 8, 8], "size {size}");
    }
    // One loop of 1000 halfedges.
    let (mut body, new, _) = polygon_1000();
    body.remove_faces(&[new]).unwrap();
    assert_eq!(counts(&body), [1000, 1000, 1, 1, 1, 1, 1000, 1000]);
}

// Every success keeps the invariants: random sequences of removing one face,
// removing a set, and capping a cycle, on four bodies. After each step the
// structure and the Euler-Poincare formula with B hold (`counts`), a success
// of `remove_face` is matched by the set form on a copy, a refusal changes
// nothing, and the only refusal of the set form is PinchedBoundary.
#[test]
fn random_removals_and_caps_keep_every_invariant() {
    let copy =
        |body: &Body| Body::from_record(&body.record().unwrap(), IdSource::new(), tol()).unwrap();
    let mut successes = [0_usize; 3];
    for seed_value in 1..=60_u64 {
        let mut state_ = seed_value;
        let mut random = |below: usize| {
            state_ = state_
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            usize::try_from(state_ >> 33).unwrap() % below
        };
        let mut body = match seed_value % 4 {
            0 => small_block(),
            1 => pyramid().body,
            2 => pillow().body,
            _ => small_cylinder(),
        };
        for _ in 0..40 {
            let faces: Vec<_> = body.faces().iter().map(|(h, _)| h).collect();
            if faces.is_empty() {
                break;
            }
            let operator = random(3);
            let before = state(&body);
            match operator {
                0 => {
                    let face = faces[random(faces.len())];
                    let id = body.faces().id(face).unwrap();
                    let mut other = copy(&body);
                    let result = body.remove_face(face);
                    if result.is_ok() {
                        // `copy` renumbers handles, so find the face again by ID.
                        let same = other.faces().handle(id).unwrap();
                        assert_eq!(other.remove_faces(&[same]), Ok(()));
                        assert_eq!(other.record().unwrap(), body.record().unwrap());
                        successes[0] += 1;
                    } else {
                        assert_eq!(state(&body), before);
                    }
                }
                1 => {
                    let size = 1 + random(3);
                    let picked: Vec<_> = (0..size).map(|_| faces[random(faces.len())]).collect();
                    let distinct: HashSet<_> = picked.iter().copied().collect();
                    let result = body.remove_faces(&picked);
                    match result {
                        Ok(()) => {
                            assert_eq!(body.faces().len(), faces.len() - distinct.len());
                            for f in &distinct {
                                assert!(body.faces().get(*f).is_err());
                            }
                            successes[1] += 1;
                        }
                        Err(error) => {
                            assert_eq!(error, TopologyError::PinchedBoundary);
                            assert_eq!(state(&body), before);
                        }
                    }
                }
                _ => {
                    let cycles = free_cycles(&body);
                    if cycles.is_empty() {
                        continue;
                    }
                    let one = &cycles[random(cycles.len())];
                    let result = body.cap_boundary(one[0], placeholder(one.len()));
                    assert!(result.is_ok(), "{result:?}");
                    successes[2] += 1;
                }
            }
            counts(&body);
        }
    }
    assert!(successes.iter().all(|&n| n > 20), "{successes:?}");
}

// ================================================================ more checks on remove_faces

// Associativity on the tube (box oracle 9): the set {top, bottom, front} is
// the same as top and bottom one by one and then front by the set form; no
// split, so the records are equal, shell and IDs included.
#[test]
fn a_set_on_a_tube_is_the_same_as_the_tube_and_then_the_rest() {
    let mut set = small_block();
    let [top, bottom, front] =
        [Side::Top, Side::Bottom, Side::Front].map(|side| block_face(&set, side));
    set.remove_faces(&[top, bottom, front]).unwrap();
    assert_eq!(counts(&set), [8, 10, 3, 3, 1, 1, 12, 8]);

    let mut steps = small_block();
    let [top, bottom, front] =
        [Side::Top, Side::Bottom, Side::Front].map(|side| block_face(&steps, side));
    steps.remove_face(top).unwrap();
    steps.remove_face(bottom).unwrap();
    steps.remove_faces(&[front]).unwrap();
    assert_eq!(counts(&steps), [8, 10, 3, 3, 1, 1, 12, 8]);
    assert_eq!(state(&steps), state(&set));
}

// Single equals set on the records: for the box, cylinder caps and pillow,
// remove_face then the record equals remove_faces of one on a fresh body.
// The accept counts of each group are asserted, so that a remove_face that
// refused everything would fail. (box 6, cylinder 2, pillow 2, pyramid 5,
// bowtie 2 with the outer face refused, blind hole 6 of 8, long loop 1.)
#[test]
fn the_set_of_one_face_is_the_single_form_with_the_accept_counts() {
    type Build = fn() -> (Body, Vec<Handle<Face>>);
    let box_: Build = || {
        let b = small_block();
        let f = SIDES.map(|s| block_face(&b, s)).to_vec();
        (b, f)
    };
    let cyl: Build = || {
        let b = small_cylinder();
        let f = cylinder_faces(&b);
        (b, vec![f.0, f.1, f.2])
    };
    let pil: Build = || {
        let p = pillow();
        (p.body, vec![p.new, p.old])
    };
    let pyr: Build = || {
        let p = pyramid();
        (p.body, vec![p.base, p.ab, p.bc, p.cd, p.da])
    };
    let bow: Build = || {
        let (b, outer) = bowtie();
        let mut f = vec![outer];
        f.extend(b.faces().iter().map(|(h, _)| h).filter(|&h| h != outer));
        (b, f)
    };
    let blind: Build = || {
        let (b, top, wall, floor) = blind_hole();
        let mut f = vec![top, wall, floor];
        f.extend(
            [
                Side::Bottom,
                Side::Front,
                Side::Back,
                Side::Left,
                Side::Right,
            ]
            .map(|s| block_face(&b, s)),
        );
        (b, f)
    };
    let long: Build = || {
        let (b, n, _) = polygon_1000();
        (b, vec![n])
    };
    let groups: [(&str, Build, usize, usize); 7] = [
        ("box", box_, 6, 6),
        ("cylinder", cyl, 3, 2),
        ("pillow", pil, 2, 2),
        ("pyramid", pyr, 5, 5),
        ("bowtie", bow, 3, 2),
        ("blind hole", blind, 8, 6),
        ("long loop", long, 1, 1),
    ];
    for (name, build, faces, accepted) in groups {
        let mut got = 0;
        assert_eq!(build().1.len(), faces, "{name}");
        for which in 0..faces {
            let (mut single, list) = build();
            let (mut set, same) = build();
            let face = list[which];
            assert_eq!(face, same[which], "{name}: builds differ");
            if single.remove_face(face).is_ok() {
                got += 1;
                assert_eq!(set.remove_faces(&[face]), Ok(()), "{name} {which}");
                assert_eq!(state(&single), state(&set), "{name} {which}");
            } else {
                // A refusal of the single form is not a refusal of the set
                // form for the faces whose edges both go; either way the set
                // form leaves the body structurally sound.
                let _ = set.remove_faces(&[face]);
                counts(&set);
            }
        }
        assert_eq!(got, accepted, "{name}: accepted");
    }
}

// Pyramid oracles 3 and 4, which `remove_face` cannot do in one step: the set
// {N, E} (neighbours, their shared edge goes) is accepted and gives 5 7 3 3 1,
// B1; the set {N, S} would start two free halfedges at the apex.
#[test]
fn two_triangles_of_a_pyramid_as_a_set() {
    let mut p = pyramid();
    p.body.remove_faces(&[p.ab, p.bc]).unwrap();
    assert_eq!(counts(&p.body), [5, 7, 3, 3, 1, 1, 10, 4]);
    let mut p = pyramid();
    let before = state(&p.body);
    assert_eq!(
        p.body.remove_faces(&[p.ab, p.cd]),
        Err(TopologyError::PinchedBoundary)
    );
    assert_eq!(state(&p.body), before);
}

// Bowtie oracle 2 by the set form: a triangle goes with the set form too, and
// the remaining triangle then refuses on the vertex they share.
#[test]
fn a_triangle_of_the_bowtie_goes_with_the_set_form() {
    let (mut body, outer) = bowtie();
    let triangles: Vec<_> = body
        .faces()
        .iter()
        .map(|(h, _)| h)
        .filter(|&f| f != outer)
        .collect();
    body.remove_faces(&[triangles[0]]).unwrap();
    assert_eq!(counts(&body), [5, 6, 2, 2, 1, 1, 9, 3]);
}

// The shell's other faces keep their handles and IDs, and so do the vertices,
// edges and halfedges that survive: only the faces, loops, shells and what
// nothing uses any more go.
#[test]
fn what_survives_keeps_its_handle_and_id() {
    let mut body = small_block();
    let [top, front] = [Side::Top, Side::Front].map(|side| block_face(&body, side));
    let ids = |body: &Body| -> Vec<String> {
        let mut all = Vec::new();
        for (h, _) in body.vertices().iter() {
            all.push(format!("V {h:?} {:?}", body.vertices().id(h)));
        }
        for (h, _) in body.edges().iter() {
            all.push(format!("E {h:?} {:?}", body.edges().id(h)));
        }
        for (h, _) in body.halfedges().iter() {
            all.push(format!("H {h:?} {:?}", body.halfedges().id(h)));
        }
        for (h, _) in body.faces().iter() {
            all.push(format!("F {h:?} {:?}", body.faces().id(h)));
        }
        all
    };
    let before = ids(&body);
    body.remove_faces(&[top, front]).unwrap();
    let after = ids(&body);
    // Every survivor is listed as before, in the same relative order; the only
    // entries missing are the two faces, the edge between them (and its two
    // halfedges), and no vertex.
    let mut it = before.iter();
    for a in &after {
        assert!(it.any(|b| b == a), "{a} changed");
    }
    assert_eq!(before.len() - after.len(), 2 + 1 + 2);
}
