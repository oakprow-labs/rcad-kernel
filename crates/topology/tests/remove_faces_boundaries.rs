//! `Body::remove_faces`: thresholds, the order of its checks, refusals, and
//! how a shell that falls apart is shared out, each refusal with the body left
//! as it was. Written before the code, through the public API only.
//!
//! Counts are (V, E, F, L, S, B, Hl, Hf): vertices, edges, faces, loops,
//! shells, free cycles, halfedges on loops, free halfedges. Each is worked out
//! by hand from the definition (docs/plan.md B3, and the doc comment of
//! `remove_faces`); none is read back from the body under test. `counts` also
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
/// out, and the `IdSource` it draws from (a clone, so `last()` shows how far
/// the body has used it). `last_id = u64::MAX - left` and `from_record` skips
/// past it. Handles may differ from `body`'s: find entities again afterwards,
/// by ID (`reload`) or by where they are.
fn with_ids_left(body: &Body, left: u64) -> (Body, IdSource) {
    let mut record = body.record().unwrap();
    record.last_id = StableId::new(u64::MAX - left);
    let source = IdSource::new();
    let loaded = Body::from_record(&record, source.clone(), tol()).unwrap();
    assert_eq!(source.last(), StableId::new(u64::MAX - left));
    (loaded, source)
}

/// `with_ids_left`, and the faces given found again by their IDs.
fn reload(body: &Body, left: u64, faces: &[Handle<Face>]) -> (Body, IdSource, Vec<Handle<Face>>) {
    let ids: Vec<_> = faces.iter().map(|&f| body.faces().id(f).unwrap()).collect();
    let (loaded, source) = with_ids_left(body, left);
    let found = ids
        .iter()
        .map(|&id| loaded.faces().handle(id).unwrap())
        .collect();
    (loaded, source, found)
}

/// The number the source has reached, as a number.
fn last(source: &IdSource) -> u64 {
    source.last().map_or(0, StableId::get)
}

/// A refusal after IDs were used: a used ID is not given back, so only
/// `last_id` of the record may differ, and by exactly `advance`. `start` is
/// the source's number before the call.
fn assert_refused_ids_used<T: std::fmt::Debug>(
    body: &Body,
    before: &State,
    source: &IdSource,
    start: u64,
    result: Result<T, TopologyError>,
    error: TopologyError,
    advance: u64,
) {
    assert_eq!(result.map(|_| ()), Err(error));
    assert_eq!(last(source), start + advance, "IDs used");
    let mut record = body.record().unwrap();
    assert_eq!(
        record.last_id.map(StableId::get),
        Some(start + advance),
        "record's last_id"
    );
    record.last_id = before.1.last_id;
    assert_eq!(snapshot(body), before.0);
    assert_eq!(record, before.1);
}

// ---------------------------------------------------------------- finding faces

#[derive(Clone, Copy, Debug)]
enum Side {
    Top,
    Front,
    Back,
    Left,
    Right,
}

/// Things built far along x (a second shell at 100 mm) are not the block: the
/// block's faces are the ones left of this.
const NEAR: f64 = 50.0;

/// A face of a block by where it is: every point of its outer loop on the
/// bounding box's side. Exact, because the points come from the same sizes.
fn block_face(body: &Body, side: Side) -> Handle<Face> {
    let all: Vec<_> = body
        .vertices()
        .iter()
        .map(|(_, v)| v.position())
        .filter(|p| p.x < NEAR)
        .collect();
    let low = |f: fn(&Point3) -> f64| all.iter().map(f).fold(f64::INFINITY, f64::min);
    let high = |f: fn(&Point3) -> f64| all.iter().map(f).fold(f64::NEG_INFINITY, f64::max);
    let found: Vec<_> = body
        .faces()
        .iter()
        .map(|(h, _)| h)
        .filter(|&face| {
            let points = outer_points(body, face);
            points.iter().all(|p| p.x < NEAR)
        })
        .filter(|&face| {
            let points = outer_points(body, face);
            let on = |f: fn(&Point3) -> f64, at: f64| points.iter().all(|p| f(p) == at);
            match side {
                Side::Top => on(|p| p.z, high(|p| p.z)),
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

/// The faces of a pyramid built by `pyramid_at`.
struct Pyramid {
    base: Handle<Face>,
    /// The triangles, named by the base edge each stands on. `ab` and `cd` are
    /// opposite (they share only the apex), and so are `bc` and `da`. In the
    /// text of the tests: N = ab, E = bc, S = cd, W = da.
    ab: Handle<Face>,
    bc: Handle<Face>,
    cd: Handle<Face>,
    da: Handle<Face>,
}

/// A square pyramid, 5 8 5 5 1, apex of degree 4, built as a new shell of
/// `body`, `dx` along x: a pillow (two squares, 4 4 2 2 1) whose old face is
/// cut into four triangles by the apex.
fn pyramid_at(body: &mut Body, dx: f64) -> Pyramid {
    let at = |p: Point3| Point3::new(p.x + dx, p.y, p.z);
    let (a, b, c, d, apex) = (at(A), at(B), at(C), at(D), at(APEX));
    let outer = body.make_vertex_face_shell(a, plane()).unwrap();
    let ab = mev(body, Corner::LoneVertex(outer), a, b);
    let bc = mev_after(body, ab, b, c);
    let cd = mev_after(body, bc, c, d);
    let closing = Corner::Before(twin(body, cd));
    let da = mef(body, closing, Corner::Before(ab), d, a);
    let base = face_of(body, ab);
    let base_edges = [ab, bc, cd, da];
    let [ba, cb, dc, ad] = base_edges.map(|h| twin(body, h));
    let ap = mev(body, Corner::Before(ad), a, apex);
    let pa = twin(body, ap);
    // Each closes a triangle from the apex, taking the run from the base
    // corner round to the apex.
    let pb = mef(body, Corner::Before(pa), Corner::Before(ba), apex, b);
    let pc = mef(body, Corner::Before(pa), Corner::Before(cb), apex, c);
    let pd = mef(body, Corner::Before(pa), Corner::Before(dc), apex, d);
    let triangles = [pb, pc, pd, ad].map(|h| face_of(body, h));
    // The triangles stand on their base edges: the face on the far side of
    // each base halfedge.
    let far = base_edges.map(|h| face_of(body, twin(body, h)));
    assert_eq!(far, triangles, "triangles stand on their base edges");
    let [ab, bc, cd, da] = triangles;
    Pyramid {
        base,
        ab,
        bc,
        cd,
        da,
    }
}

/// A pyramid alone: 5 8 5 5 1.
fn pyramid() -> (Body, Pyramid) {
    let mut body = Body::new(IdSource::new());
    let p = pyramid_at(&mut body, 0.0);
    assert_eq!(counts(&body), [5, 8, 5, 5, 1, 0, 16, 0]);
    (body, p)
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

// ---------------------------------------------------------------- helpers for this file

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
        all.push([vertices.len(), edges.len(), faces.len(), loops, b, hl, hf]);
    }
    all.sort();
    all
}

/// The most free halfedges starting at any one vertex.
fn most_free_starts(body: &Body) -> usize {
    body.vertices()
        .iter()
        .map(|(v, _)| free_starts_at(body, v))
        .max()
        .unwrap_or(0)
}

/// The faces of the blind hole that matter: (top, wall, floor).
fn blind_faces(body: &Body) -> (Handle<Face>, Handle<Face>, Handle<Face>) {
    let top = block_face(body, Side::Top);
    let (mut wall, mut floor) = (None, None);
    for (face, _) in body.faces().iter() {
        if outer_cycle(body, face).len() == 1 {
            floor = Some(face);
        } else if has_seam(body, face) {
            wall = Some(face);
        }
    }
    (top, wall.unwrap(), floor.unwrap())
}

/// The wall and the four sides of the blind hole: what is left is the top
/// (with the rim as its hole), the bottom and the floor, none touching another.
fn wall_and_sides(body: &Body) -> Vec<Handle<Face>> {
    let (_, wall, _) = blind_faces(body);
    let mut set = vec![wall];
    set.extend([Side::Front, Side::Back, Side::Left, Side::Right].map(|s| block_face(body, s)));
    set
}

fn four_sides(body: &Body) -> Vec<Handle<Face>> {
    [Side::Front, Side::Back, Side::Left, Side::Right]
        .map(|side| block_face(body, side))
        .to_vec()
}

/// Removes `set` from a body of one shell, and checks how the shell was shared
/// out: the part with the first remaining face (in the old
/// shell's order) keeps the shell, handle and ID; every other part, in the
/// order of its first face, has a new shell whose ID is the next one the source
/// gives; each shell lists its faces in their old relative order, and the
/// shells hold every remaining face once. Returns the number of shells made.
fn remove_and_check_split(body: &mut Body, set: &[Handle<Face>]) -> usize {
    assert_eq!(body.shells().len(), 1);
    let (shell, listed) = body
        .shells()
        .iter()
        .next()
        .map(|(h, s)| (h, s.faces().to_vec()))
        .unwrap();
    let old_id = body.shells().id(shell).unwrap();
    let last_before = body.record().unwrap().last_id.unwrap().get();
    let remaining: Vec<_> = listed
        .iter()
        .copied()
        .filter(|f| !set.contains(f))
        .collect();
    body.remove_faces(set).unwrap();
    counts(body);

    // Parts in the order of their first face.
    let mut parts: Vec<(Handle<_>, Vec<Handle<Face>>)> = Vec::new();
    for &face in &remaining {
        let of = body.faces().get(face).unwrap().shell();
        match parts.iter_mut().find(|(s, _)| *s == of) {
            Some((_, faces)) => faces.push(face),
            None => parts.push((of, vec![face])),
        }
    }
    assert_eq!(parts.len(), body.shells().len());
    assert_eq!(
        parts[0].0, shell,
        "the first remaining face keeps the shell"
    );
    assert_eq!(body.shells().id(shell).unwrap(), old_id);
    for (j, (of, faces)) in parts.iter().enumerate() {
        assert_eq!(body.shells().get(*of).unwrap().faces(), faces, "part {j}");
        if j > 0 {
            let id = body.shells().id(*of).unwrap().get();
            let j = u64::try_from(j).unwrap();
            assert_eq!(id, last_before + j, "ID of the new shell {j}");
        }
    }
    parts.len() - 1
}

/// A body of two shells: a block and, 100 mm along x, a pyramid. Returns the
/// body and the pyramid's faces.
fn block_and_pyramid() -> (Body, Pyramid) {
    let mut body = small_block();
    let p = pyramid_at(&mut body, 100.0);
    assert_eq!(counts(&body), [13, 20, 11, 11, 2, 0, 40, 0]);
    (body, p)
}

// ================================================================ thresholds: survivors at a vertex

// Threshold: surviving free halfedges starting at one vertex, for the apex of
// a pyramid, whose four triangles are N (ab), E (bc), S (cd) and W (da).
//   0: all four removed: no halfedge survives at the apex, so it goes. The
//      base is left alone: 4 4 1 1 1 B1 Hl4 Hf4.
//   1: N alone 5 8 4 4 1 B1 Hl13 Hf3; N, E (they share the edge to the apex)
//      5 7 3 3 1 B1 Hl10 Hf4; N, E, S (a chain) 5 6 2 2 1 B1 Hl7 Hf5.
//   2: N, S and E, W (opposite, sharing only the apex) are refused.
// Every number is from build/B3/counts_b3.py.
#[test]
fn zero_or_one_survivor_at_a_vertex_is_accepted_and_two_are_refused() {
    // 0 at the apex.
    let (mut body, p) = pyramid();
    let apex = outer_cycle(&body, p.ab)
        .into_iter()
        .map(|h| origin(&body, h))
        .find(|&v| position(&body, v) == APEX)
        .unwrap();
    body.remove_faces(&[p.ab, p.bc, p.cd, p.da]).unwrap();
    assert_eq!(counts(&body), [4, 4, 1, 1, 1, 1, 4, 4]);
    assert_eq!(
        body.vertices().get(apex).map(|_| ()),
        Err(TopologyError::StaleHandle),
        "a vertex with no survivor goes"
    );
    assert_eq!(most_free_starts(&body), 1);

    // 1 at the apex.
    let cases: [(&[usize], [usize; 8]); 3] = [
        (&[0], [5, 8, 4, 4, 1, 1, 13, 3]),
        (&[0, 1], [5, 7, 3, 3, 1, 1, 10, 4]),
        (&[0, 1, 2], [5, 6, 2, 2, 1, 1, 7, 5]),
    ];
    for (which, want) in cases {
        let (mut body, p) = pyramid();
        let triangles = [p.ab, p.bc, p.cd, p.da];
        let set: Vec<_> = which.iter().map(|&i| triangles[i]).collect();
        body.remove_faces(&set).unwrap();
        assert_eq!(counts(&body), want, "{which:?}");
        assert_eq!(most_free_starts(&body), 1, "{which:?}");
    }

    // 2 at the apex.
    for pair in [[0, 2], [1, 3]] {
        let (mut body, p) = pyramid();
        let triangles = [p.ab, p.bc, p.cd, p.da];
        let set = pair.map(|i| triangles[i]);
        let before = state(&body);
        let result = body.remove_faces(&set);
        assert_refused(&body, &before, result, TopologyError::PinchedBoundary);
    }
}

// The same threshold when one of the survivors is already free: after N is
// removed, the apex starts one free halfedge. Removing S would make a second
// (refused); removing W, which is next to N, takes N's with it (the edge
// between them goes) and leaves one: 5 7 3 3 1 B1 Hl10 Hf4.
#[test]
fn a_free_halfedge_already_there_counts_as_one_of_the_survivors() {
    let (mut body, p) = pyramid();
    body.remove_face(p.ab).unwrap();
    assert_eq!(counts(&body), [5, 8, 4, 4, 1, 1, 13, 3]);
    let before = state(&body);
    let result = body.remove_faces(&[p.cd]);
    assert_refused(&body, &before, result, TopologyError::PinchedBoundary);
    body.remove_faces(&[p.da]).unwrap();
    assert_eq!(counts(&body), [5, 7, 3, 3, 1, 1, 10, 4]);
    assert_eq!(most_free_starts(&body), 1);
}

// Threshold on the bowtie, whose outer face O passes the shared vertex A
// twice. O alone: two of its halfedges start at A and both survive (T1 and T2
// are kept): 2, refused. T1 and T2 together: each has a halfedge at A whose
// twin is on O, 2, refused. O with one triangle: the halfedge of O that is
// beside the removed triangle goes with its edge, so 1 survives at A: 3 3 1 1
// 1 B1 Hl3 Hf3. All three: nothing left. T1 alone: 5 6 2 2 1 B1 Hl9 Hf3.
#[test]
fn the_bowtie_has_one_or_two_survivors_at_its_shared_vertex() {
    let (mut body, outer, triangles) = bowtie();
    let before = state(&body);
    let result = body.remove_faces(&[outer]);
    assert_refused(&body, &before, result, TopologyError::PinchedBoundary);
    let result = body.remove_faces(&triangles);
    assert_refused(&body, &before, result, TopologyError::PinchedBoundary);

    for which in 0..2 {
        let (mut body, outer, triangles) = bowtie();
        body.remove_faces(&[outer, triangles[which]]).unwrap();
        assert_eq!(counts(&body), [3, 3, 1, 1, 1, 1, 3, 3], "O and T{which}");
        assert_eq!(most_free_starts(&body), 1);
        let (mut alone, _, triangles) = bowtie();
        alone.remove_faces(&[triangles[which]]).unwrap();
        assert_eq!(counts(&alone), [5, 6, 2, 2, 1, 1, 9, 3], "T{which}");
    }

    let (mut body, outer, triangles) = bowtie();
    body.remove_faces(&[outer, triangles[0], triangles[1]])
        .unwrap();
    assert_eq!(counts(&body), [0; 8]);
    assert!(snapshot(&body).is_empty());
}

// ================================================================ thresholds: IDs

/// For a set that needs `k` new shells: with k - 1 IDs left, and with fewer,
/// refused as IdsExhausted with the body as it was and `left` IDs used (each
/// shell inserted before the one that failed took one, and is not given back);
/// with k and with k + 1 left accepted, k IDs used, and the counts `want`.
fn ids_threshold(source: &Body, pick: fn(&Body) -> Vec<Handle<Face>>, k: u64, want: [usize; 8]) {
    for left in (0..=k + 1).filter(|&left| left + 1 >= k) {
        let (mut body, source) = with_ids_left(source, left);
        let set = pick(&body);
        let (start, before) = (last(&source), state(&body));
        let result = body.remove_faces(&set);
        if left < k {
            let error = TopologyError::IdsExhausted;
            assert_refused_ids_used(&body, &before, &source, start, result, error, left);
        } else {
            assert_eq!(result, Ok(()), "{k} needed, {left} left");
            assert_eq!(last(&source), start + k, "{k} needed, {left} left");
            assert_eq!(counts(&body), want);
        }
    }
}

// k = 1: the side of a cylinder. 2 3 3 3 1 -> 2 2 2 2 2 B2 Hl2 Hf2; two
// shells. 0 left refused, 1 and 2 left accepted.
#[test]
fn the_side_of_a_cylinder_needs_one_id() {
    ids_threshold(
        &small_cylinder(),
        |b| vec![cylinder_faces(b).0],
        1,
        [2, 2, 2, 2, 2, 2, 2, 2],
    );
}

// k = 1: the top of the blind-hole block, which leaves the block and the
// hole: 10 15 7 7 2 B2 Hl25 Hf5.
#[test]
fn the_top_of_a_block_with_a_hole_needs_one_id() {
    ids_threshold(
        &blind_hole().0,
        |b| vec![blind_faces(b).0],
        1,
        [10, 15, 7, 7, 2, 2, 25, 5],
    );
}

// k = 2: the wall and four sides of the blind hole, three parts. 10 10 3 4 3
// B4 Hl10 Hf10. 0 and 1 left refused (with 1 left, one shell was made and its
// ID is gone), 2 and 3 left accepted.
#[test]
fn three_parts_need_two_ids() {
    ids_threshold(
        &blind_hole().0,
        wall_and_sides,
        2,
        [10, 10, 3, 4, 3, 4, 10, 10],
    );
}

// k = 0: two neighbours that leave one shell (box 8 11 4 4 1 B1 Hl16 Hf6)
// need no ID at all, and use none, with none left.
#[test]
fn a_set_that_makes_no_shell_needs_no_id() {
    let (mut body, _) = with_ids_left(&small_block(), 0);
    let (top, front) = (block_face(&body, Side::Top), block_face(&body, Side::Front));
    body.remove_faces(&[top, front]).unwrap();
    assert_eq!(counts(&body), [8, 11, 4, 4, 1, 1, 16, 6]);
    assert_eq!(body.record().unwrap().last_id, StableId::new(u64::MAX));
}

// ================================================================ how a shell is shared out

// The four sides of a box leave the top and the bottom: one new shell.
// The wall of a hole leaves the block-with-top and the floor; the top of the
// block leaves the block and the hole; the side of a cylinder leaves two caps;
// the wall and sides of a hole leave three parts. In each, the part that holds
// the first remaining face keeps the shell and its ID, and new shells follow
// in the order of their first faces and take the next IDs in that order.
#[test]
fn the_part_with_the_first_remaining_face_keeps_the_shell() {
    let mut body = small_block();
    let set = four_sides(&body);
    assert_eq!(remove_and_check_split(&mut body, &set), 1);
    assert_eq!(counts(&body), [8, 8, 2, 2, 2, 2, 8, 8]);
    assert_eq!(per_shell(&body), [[4, 4, 1, 1, 1, 4, 4]; 2]);

    let mut body = small_cylinder();
    let side = cylinder_faces(&body).0;
    assert_eq!(remove_and_check_split(&mut body, &[side]), 1);
    assert_eq!(counts(&body), [2, 2, 2, 2, 2, 2, 2, 2]);
    assert_eq!(per_shell(&body), [[1, 1, 1, 1, 1, 1, 1]; 2]);

    let (mut body, top, _, _) = blind_hole();
    assert_eq!(remove_and_check_split(&mut body, &[top]), 1);
    assert_eq!(counts(&body), [10, 15, 7, 7, 2, 2, 25, 5]);
    assert_eq!(
        per_shell(&body),
        [[2, 3, 2, 2, 1, 5, 1], [8, 12, 5, 5, 1, 20, 4]]
    );

    let (mut body, _, wall, _) = blind_hole();
    assert_eq!(remove_and_check_split(&mut body, &[wall]), 1);
    assert_eq!(counts(&body), [10, 14, 7, 8, 2, 2, 26, 2]);
    assert_eq!(
        per_shell(&body),
        [[1, 1, 1, 1, 1, 1, 1], [9, 13, 6, 7, 1, 25, 1]]
    );

    let (mut body, _, _, _) = blind_hole();
    let set = wall_and_sides(&body);
    assert_eq!(remove_and_check_split(&mut body, &set), 2);
    assert_eq!(counts(&body), [10, 10, 3, 4, 3, 4, 10, 10]);
    assert_eq!(
        per_shell(&body),
        [
            [1, 1, 1, 1, 1, 1, 1],
            [4, 4, 1, 1, 1, 4, 4],
            [5, 5, 1, 2, 2, 5, 5]
        ]
    );
}

// ================================================================ order of the checks

// Check 1 before check 3: a stale handle anywhere in the slice, first, last or
// after a valid one, is refused with nothing removed, even though the rest of
// the slice (N and S) is a pinch. The stale handle is the base, removed
// before; N, S still make two survivors at the apex (5 8 4 4 1 B1 Hl12 Hf4
// after the base).
#[test]
fn a_stale_handle_is_refused_before_a_pinch_wherever_it_is_in_the_slice() {
    let (mut body, p) = pyramid();
    body.remove_face(p.base).unwrap();
    assert_eq!(counts(&body), [5, 8, 4, 4, 1, 1, 12, 4]);
    let before = state(&body);
    let result = body.remove_faces(&[p.ab, p.cd]);
    assert_refused(&body, &before, result, TopologyError::PinchedBoundary);
    for set in [
        [p.base, p.ab, p.cd],
        [p.ab, p.base, p.cd],
        [p.ab, p.cd, p.base],
    ] {
        let result = body.remove_faces(&set);
        assert_refused(&body, &before, result, TopologyError::StaleHandle);
    }
    // A stale handle after a valid one: the valid one is not removed.
    let result = body.remove_faces(&[p.ab, p.base]);
    assert_refused(&body, &before, result, TopologyError::StaleHandle);
    assert!(body.faces().get(p.ab).is_ok());
}

// A stale handle in a set that would split a shell: the cylinder's top, removed
// before, is named again together with the side. Refused as stale, nothing
// removed (the side is still there).
#[test]
fn a_stale_handle_is_refused_in_a_set_that_would_split() {
    let mut body = small_cylinder();
    let (side, top, _) = cylinder_faces(&body);
    body.remove_faces(&[top]).unwrap();
    assert!(body.faces().get(top).is_err());
    let before = state(&body);
    let result = body.remove_faces(&[side, top]);
    assert_refused(&body, &before, result, TopologyError::StaleHandle);
    assert!(body.faces().get(side).is_ok());
}

// A face that had a hole, removed with remove_faces (which accepts it), is
// stale for remove_face: the stale check is the first of its checks, before
// the one for holes (which a stale handle cannot reach).
#[test]
fn a_removed_face_that_had_a_hole_is_stale_for_remove_face() {
    let (mut body, top, _, _) = blind_hole();
    body.remove_faces(&[top]).unwrap();
    let before = state(&body);
    let result = body.remove_face(top);
    assert_refused(&body, &before, result, TopologyError::StaleHandle);
    let result = body.remove_faces(&[top]);
    assert_refused(&body, &before, result, TopologyError::StaleHandle);
}

// Check 3 before check 5: a set that is a pinch in one shell and would need a
// new shell in another, with no IDs left. The pinch is reported and no ID is
// used. Without the pinch faces the same set is IdsExhausted, which shows that
// the order is what decides. Body: a block and, 100 mm along x, a pyramid;
// 13 20 11 11 2. The four sides of the block split it (k = 1); N and S of the
// pyramid pinch at its apex.
#[test]
fn a_pinch_is_reported_before_no_ids() {
    let (source, p) = block_and_pyramid();
    let sides = four_sides(&source);
    let mut pinch = sides.clone();
    pinch.extend([p.ab, p.cd]);

    for left in [0_u64, 1, 5] {
        let (mut body, ids, found) = reload(&source, left, &pinch);
        let (start, before) = (last(&ids), state(&body));
        let result = body.remove_faces(&found);
        assert_refused(&body, &before, result, TopologyError::PinchedBoundary);
        assert_eq!(last(&ids), start, "{left} left: no ID used");
    }

    // The sides alone, with none left: refused for the IDs, nothing used.
    let (mut body, ids, found) = reload(&source, 0, &sides);
    let (start, before) = (last(&ids), state(&body));
    let result = body.remove_faces(&found);
    let error = TopologyError::IdsExhausted;
    assert_refused_ids_used(&body, &before, &ids, start, result, error, 0);
}

// ================================================================ trivial sets, repeats

// An empty slice is Ok and changes nothing: not the snapshot, not the record
// (last_id included), whatever the body, even an empty one or one with no IDs
// left.
#[test]
fn an_empty_slice_changes_nothing() {
    let mut empty = Body::new(IdSource::new());
    let before = state(&empty);
    assert_eq!(empty.remove_faces(&[]), Ok(()));
    assert_eq!(state(&empty), before);

    let mut body = small_block();
    let before = state(&body);
    assert_eq!(body.remove_faces(&[]), Ok(()));
    assert_eq!(state(&body), before);

    let (mut body, _) = with_ids_left(&small_block(), 0);
    let before = state(&body);
    assert_eq!(body.remove_faces(&[]), Ok(()));
    assert_eq!(state(&body), before);

    let mut open = small_block();
    let top = block_face(&open, Side::Top);
    open.remove_face(top).unwrap();
    let before = state(&open);
    assert_eq!(open.remove_faces(&[]), Ok(()));
    assert_eq!(state(&open), before);
}

// The same face more than once is the same as once: the result is identical,
// handles and record included. Top and front of a box (8 11 4 4 1 B1 Hl16 Hf6),
// and a set that splits (the cylinder side, twice).
#[test]
fn a_face_named_twice_goes_once() {
    let run = |names: fn(Handle<Face>, Handle<Face>) -> Vec<Handle<Face>>| {
        let mut body = small_block();
        let (top, front) = (block_face(&body, Side::Top), block_face(&body, Side::Front));
        body.remove_faces(&names(top, front)).unwrap();
        assert_eq!(counts(&body), [8, 11, 4, 4, 1, 1, 16, 6]);
        state(&body)
    };
    let once = run(|a, b| vec![a, b]);
    assert_eq!(run(|a, b| vec![a, a, b]), once);
    assert_eq!(run(|a, b| vec![a, b, a, b]), once);
    assert_eq!(run(|a, b| vec![b, a, b]), once);

    let mut body = small_cylinder();
    let side = cylinder_faces(&body).0;
    body.remove_faces(&[side, side]).unwrap();
    assert_eq!(counts(&body), [2, 2, 2, 2, 2, 2, 2, 2]);
}

// ================================================================ lone vertices

// A face bounded by a lone vertex (the seed): remove_face refuses it, as it
// has no edges to free; remove_faces removes it with its vertex, shell, loop
// and everything, leaving an empty body.
#[test]
fn a_face_bounded_by_a_lone_vertex_cannot_be_removed_alone_but_goes_in_a_set() {
    let (mut body, outer) = seed();
    let face = body.loops().get(outer).unwrap().face();
    let before = state(&body);
    let result = body.remove_face(face);
    assert_refused(&body, &before, result, TopologyError::LoopHasNoEdges);
    assert_eq!(body.remove_faces(&[face]), Ok(()));
    assert_eq!(counts(&body), [0; 8]);
    assert!(snapshot(&body).is_empty());
    assert_eq!(
        body.faces().get(face).map(|_| ()),
        Err(TopologyError::StaleHandle)
    );
}

// In a body with another shell, the seed face goes and the other shell is
// untouched, handles and IDs included: the snapshot is the block's again.
#[test]
fn a_lone_vertex_shell_goes_and_another_shell_stays() {
    let mut body = small_block();
    let before = snapshot(&body);
    let outer = body
        .make_vertex_face_shell(Point3::new(100.0, 0.0, 0.0), plane())
        .unwrap();
    let face = body.loops().get(outer).unwrap().face();
    assert_eq!(counts(&body), [9, 12, 7, 7, 2, 0, 24, 0]);
    body.remove_faces(&[face]).unwrap();
    assert_eq!(counts(&body), [8, 12, 6, 6, 1, 0, 24, 0]);
    assert_eq!(snapshot(&body), before);
}

// A lone vertex that is a hole goes with its face (box 9 12 6 7 1 -> 8 12 5 5 1
// B1 Hl20 Hf4) and stays with a face that stays (front removed: 9 12 5 6 1 B1
// Hl20 Hf4, with the lone vertex's handle, ID, position and loop as they
// were).
#[test]
fn a_lone_vertex_hole_goes_with_its_face_and_stays_with_a_kept_one() {
    let (mut body, top) = box_with_point_hole();
    body.remove_faces(&[top]).unwrap();
    assert_eq!(counts(&body), [8, 12, 5, 5, 1, 1, 20, 4]);

    let (mut body, top) = box_with_point_hole();
    let hole = body.faces().get(top).unwrap().inner_loops()[0];
    let LoopBoundary::Vertex(lone) = body.loops().get(hole).unwrap().boundary() else {
        panic!("the hole is a lone vertex");
    };
    let before = (
        body.vertices().id(lone).unwrap(),
        position(&body, lone),
        body.vertices().get(lone).unwrap().outgoing(),
        body.loops().id(hole).unwrap(),
    );
    let front = block_face(&body, Side::Front);
    body.remove_faces(&[front]).unwrap();
    assert_eq!(counts(&body), [9, 12, 5, 6, 1, 1, 20, 4]);
    let after = (
        body.vertices().id(lone).unwrap(),
        position(&body, lone),
        body.vertices().get(lone).unwrap().outgoing(),
        body.loops().id(hole).unwrap(),
    );
    assert_eq!(after, before);
    assert_eq!(body.faces().get(top).unwrap().inner_loops(), [hole]);
}

// ================================================================ shells that go

// A shell whose every face is in the set goes, and the other is untouched: a
// block and a pillow, the pillow's two faces removed: the snapshot is the
// block's again. The same with one of the pillow's faces only: the shell
// stays, with the other face.
#[test]
fn a_shell_with_no_faces_left_goes_and_the_other_is_untouched() {
    let mut body = small_block();
    let before = snapshot(&body);
    let (a, b) = second_pillow(&mut body);
    assert_eq!(counts(&body), [12, 16, 8, 8, 2, 0, 32, 0]);
    body.remove_faces(&[a, b]).unwrap();
    assert_eq!(counts(&body), [8, 12, 6, 6, 1, 0, 24, 0]);
    assert_eq!(snapshot(&body), before);

    let mut body = small_block();
    let (a, b) = second_pillow(&mut body);
    body.remove_faces(&[a]).unwrap();
    assert_eq!(counts(&body), [12, 16, 7, 7, 2, 1, 28, 4]);
    assert!(body.faces().get(a).is_err());
    let shell = body.faces().get(b).unwrap().shell();
    assert_eq!(body.shells().get(shell).unwrap().faces(), [b]);
}

/// A second pillow in the same body, 100 mm along x, so that the body has two
/// shells. Returns its two faces.
fn second_pillow(body: &mut Body) -> (Handle<Face>, Handle<Face>) {
    let at = |p: Point3| Point3::new(p.x + 100.0, p.y, p.z);
    let outer = body.make_vertex_face_shell(at(A), plane()).unwrap();
    let ab = mev(body, Corner::LoneVertex(outer), at(A), at(B));
    let bc = mev_after(body, ab, at(B), at(C));
    let cd = mev_after(body, bc, at(C), at(D));
    let closing = Corner::Before(twin(body, cd));
    let da = mef(body, closing, Corner::Before(ab), at(D), at(A));
    (face_of(body, da), face_of(body, twin(body, da)))
}

// ================================================================ what remove_face refuses, remove_faces does

// The three edges that remove_face refuses as wires go with the set form:
// the twin already free (box top and front: 8 11 4 4 1 B1 Hl16 Hf6), a seam
// (the cylinder side: 2 2 2 2 2 B2 Hl2 Hf2), and a spur (a pillow with a spur
// on one face: 5 5 2 2 1; that face removed leaves the other face's four
// edges as one boundary, and the spur goes with its vertex: 4 4 1 1 1 B1 Hl4
// Hf4).
#[test]
fn what_remove_face_refuses_as_a_wire_the_set_form_removes_with_the_edge() {
    let mut body = small_block();
    let (top, front) = (block_face(&body, Side::Top), block_face(&body, Side::Front));
    body.remove_face(top).unwrap();
    let before = state(&body);
    let result = body.remove_face(front);
    assert_refused(&body, &before, result, TopologyError::EdgeWouldBeWire);
    body.remove_faces(&[front]).unwrap();
    assert_eq!(counts(&body), [8, 11, 4, 4, 1, 1, 16, 6]);

    let mut body = small_cylinder();
    let side = cylinder_faces(&body).0;
    let before = state(&body);
    let result = body.remove_face(side);
    assert_refused(&body, &before, result, TopologyError::EdgeWouldBeWire);
    body.remove_faces(&[side]).unwrap();
    assert_eq!(counts(&body), [2, 2, 2, 2, 2, 2, 2, 2]);

    let (mut body, outer) = seed();
    let ab = mev(&mut body, Corner::LoneVertex(outer), A, B);
    let bc = mev_after(&mut body, ab, B, C);
    let cd = mev_after(&mut body, bc, C, D);
    let closing = Corner::Before(twin(&body, cd));
    let da = mef(&mut body, closing, Corner::Before(ab), D, A);
    let (new, old) = (face_of(&body, da), face_of(&body, twin(&body, da)));
    add_spur(&mut body, ab);
    assert_eq!(face_of(&body, ab), new);
    assert_eq!(counts(&body), [5, 5, 2, 2, 1, 0, 10, 0]);
    let before = state(&body);
    let result = body.remove_face(new);
    assert_refused(&body, &before, result, TopologyError::EdgeWouldBeWire);
    body.remove_faces(&[new]).unwrap();
    assert_eq!(counts(&body), [4, 4, 1, 1, 1, 1, 4, 4]);
    assert!(body.faces().get(old).is_ok());
}
