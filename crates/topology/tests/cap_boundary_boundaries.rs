//! `Body::cap_boundary`: thresholds, the order of its checks, refusals, where
//! the p-curves and the new face go, and the messages of the new errors.
//! Written before the code, through the public API only.
//!
//! Counts are (V, E, F, L, S, B, Hl, Hf): vertices, edges, faces, loops,
//! shells, free cycles, halfedges on loops, free halfedges. Each is worked out
//! by hand from the definition (docs/plan.md B3, and the doc comment of
//! `cap_boundary`); none is read back from the body under test. `counts` also
//! asserts `V - E + F + B - (L - F) - 2S = 0` and `Hl + Hf = 2E` on every
//! body it sees.
//!
//! The bodies are `test_bodies` bodies and small ones built with the Euler
//! operators on placeholder geometry (the operators and `validate_structure`
//! do not look at it). The helpers are this file's own.

use geometry::{
    Curve, Curve2, Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Surface, Vector2,
    Vector3,
};
use numeric::Tolerance;
use rcad_topology::{
    Body, BodyRecord, Corner, EdgeGeometry, Face, FaceGeometry, HalfEdge, Handle, IdSource, Loop,
    LoopBoundary, StableId, TopologyError, Vertex,
};
use std::collections::HashSet;
use std::sync::Arc;
use test_bodies::{TestBody, block, cylinder, world};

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
/// past it. Handles may differ from `body`'s: find entities again afterwards.
fn with_ids_left(body: &Body, left: u64) -> (Body, IdSource) {
    let mut record = body.record().unwrap();
    record.last_id = StableId::new(u64::MAX - left);
    let source = IdSource::new();
    let loaded = Body::from_record(&record, source.clone(), tol()).unwrap();
    assert_eq!(source.last(), StableId::new(u64::MAX - left));
    (loaded, source)
}

/// The number the source has reached, as a number.
fn last(source: &IdSource) -> u64 {
    source.last().map_or(0, StableId::get)
}

// ---------------------------------------------------------------- finding faces

#[derive(Clone, Copy, Debug)]
enum Side {
    Top,
    Bottom,
}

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
            }
        })
        .collect();
    assert_eq!(found.len(), 1, "{side:?}");
    found[0]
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

/// The seed: one face on a plane, bounded by a lone vertex at A.
fn seed() -> (Body, Handle<Loop>) {
    let mut body = Body::new(IdSource::new());
    let outer = body.make_vertex_face_shell(A, plane()).unwrap();
    (body, outer)
}

struct Pyramid {
    body: Body,
    /// A triangle, standing on the base edge A to B.
    ab: Handle<Face>,
}

/// A square pyramid, 5 8 5 5 1, apex of degree 4, built from a pillow (two
/// squares, 4 4 2 2 1) whose old face is cut into four triangles by the apex.
fn pyramid() -> Pyramid {
    let (mut body, outer) = seed();
    let ab = mev(&mut body, Corner::LoneVertex(outer), A, B);
    let bc = mev_after(&mut body, ab, B, C);
    let cd = mev_after(&mut body, bc, C, D);
    let closing = Corner::Before(twin(&body, cd));
    let da = mef(&mut body, closing, Corner::Before(ab), D, A);
    assert_eq!(counts(&body), [4, 4, 2, 2, 1, 0, 8, 0]);
    let base_edges = [ab, bc, cd, da];
    let [ba, cb, dc, ad] = base_edges.map(|h| twin(&body, h));
    let ap = mev(&mut body, Corner::Before(ad), A, APEX);
    let pa = twin(&body, ap);
    // Each closes a triangle from the apex, taking the run from the base
    // corner round to the apex.
    let pb = mef(&mut body, Corner::Before(pa), Corner::Before(ba), APEX, B);
    let pc = mef(&mut body, Corner::Before(pa), Corner::Before(cb), APEX, C);
    let pd = mef(&mut body, Corner::Before(pa), Corner::Before(dc), APEX, D);
    let triangles = [pb, pc, pd, ad].map(|h| face_of(&body, h));
    // The triangles stand on their base edges: the face on the far side of
    // each base halfedge.
    let far = base_edges.map(|h| face_of(&body, twin(&body, h)));
    assert_eq!(far, triangles, "triangles stand on their base edges");
    assert_eq!(counts(&body), [5, 8, 5, 5, 1, 0, 16, 0]);
    Pyramid {
        body,
        ab: triangles[0],
    }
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

// ---------------------------------------------------------------- bodies with an open boundary

fn pcurve_at(k: usize) -> Arc<dyn Curve2 + Send + Sync> {
    let domain = ParameterRange::new(0.0, 1.0).unwrap();
    let line = Line2::new(Point2::new(k as f64, 7.0), Vector2::new(1.0, 0.0), domain);
    Arc::new(line.unwrap())
}

/// A plane and `n` different p-curves, the k-th starting at (k, 7).
fn placeholder(n: usize) -> FaceGeometry {
    FaceGeometry {
        surface: plane(),
        pcurves: (0..n).map(pcurve_at).collect(),
    }
}

/// Where an `Arc` points, for comparing identity across trait objects.
fn address<T: ?Sized>(arc: &Arc<T>) -> *const () {
    Arc::as_ptr(arc).cast()
}

/// A block (2 x 3 x 5) with its top removed: 8 12 5 5 1, B1 Hl20 Hf4. Returns
/// the body and a free halfedge of the open boundary.
fn open_box() -> (Body, Handle<HalfEdge>) {
    let mut body = small_block();
    let top = block_face(&body, Side::Top);
    let boundary = body.remove_face(top).unwrap();
    assert_eq!(counts(&body), [8, 12, 5, 5, 1, 1, 20, 4]);
    assert!(is_free(&body, boundary));
    (body, boundary)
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

// ================================================================ NotFreeHalfEdge

// A halfedge on a face is not a boundary: refused whatever the count of
// p-curves (0, one too few, right, one too many), with the body as it was.
// The open box's boundary has four halfedges; the face side of one of its
// edges is the twin.
#[test]
fn a_halfedge_on_a_face_is_not_a_boundary() {
    let (mut body, boundary) = open_box();
    let on_face = twin(&body, boundary);
    assert!(!is_free(&body, on_face));
    let before = state(&body);
    for n in [0, 3, 4, 5] {
        let result = body.cap_boundary(on_face, placeholder(n));
        assert_refused(&body, &before, result, TopologyError::NotFreeHalfEdge);
    }
    // Every face-side halfedge of a body that has no free one at all.
    let mut closed = small_block();
    let before = state(&closed);
    let all: Vec<_> = closed.halfedges().iter().map(|(h, _)| h).collect();
    for h in all {
        let result = closed.cap_boundary(h, placeholder(4));
        assert_refused(&closed, &before, result, TopologyError::NotFreeHalfEdge);
    }
}

// ================================================================ WrongPcurveCount

/// For a boundary of `n` halfedges: n - 1, n + 1 and 0 are refused (for n = 1
/// the first and the last are one case), each leaving the body and the record
/// as they were with no ID used, and n is accepted. Returns the capped body.
fn threshold_on_count(mut body: Body, boundary: Handle<HalfEdge>, n: usize) -> Body {
    assert_eq!(cycle(&body, boundary).len(), n);
    let before = state(&body);
    let mut wrong = vec![n + 1, 0];
    if n > 1 {
        wrong.push(n - 1);
    }
    for count in wrong {
        let result = body.cap_boundary(boundary, placeholder(count));
        assert_refused(&body, &before, result, TopologyError::WrongPcurveCount);
    }
    let cap = body.cap_boundary(boundary, placeholder(n)).unwrap();
    assert!(body.faces().get(cap).is_ok());
    body
}

// Threshold at n = 4 (box). 8 12 5 5 1 B1 Hl20 Hf4 before; the cap makes it
// the closed box again: 8 12 6 6 1 B0 Hl24 Hf0.
#[test]
fn the_number_of_pcurves_must_be_the_length_of_a_boundary_of_four() {
    let (body, boundary) = open_box();
    let body = threshold_on_count(body, boundary, 4);
    assert_eq!(counts(&body), [8, 12, 6, 6, 1, 0, 24, 0]);
}

// Threshold at n = 1 (a cylinder cap's circle). Cylinder 2 3 3 3 1; without
// the top 2 3 2 2 1 B1 Hl5 Hf1; with a new top 2 3 3 3 1 B0 Hl6 Hf0.
#[test]
fn the_number_of_pcurves_must_be_the_length_of_a_boundary_of_one() {
    let mut body = small_cylinder();
    let (_, top, _) = cylinder_faces(&body);
    let boundary = body.remove_face(top).unwrap();
    assert_eq!(counts(&body), [2, 3, 2, 2, 1, 1, 5, 1]);
    let body = threshold_on_count(body, boundary, 1);
    assert_eq!(counts(&body), [2, 3, 3, 3, 1, 0, 6, 0]);
}

// Threshold at n = 1000, the long loop: 1000 1000 2 2 1; without one face
// 1000 1000 1 1 1 B1 Hl1000 Hf1000; capped, 2 faces again.
#[test]
fn the_number_of_pcurves_must_be_the_length_of_a_boundary_of_a_thousand() {
    let (mut body, new, _) = polygon(1000);
    let boundary = body.remove_face(new).unwrap();
    assert_eq!(counts(&body), [1000, 1000, 1, 1, 1, 1, 1000, 1000]);
    let body = threshold_on_count(body, boundary, 1000);
    assert_eq!(counts(&body), [1000, 1000, 2, 2, 1, 0, 2000, 0]);
}

// And at n = 3 where the boundary is the one a triangle left (pyramid 5 8 5 5
// 1; without a triangle 5 8 4 4 1 B1 Hl13 Hf3), so that n is not always the
// loop of the face that was removed.
#[test]
fn the_number_of_pcurves_must_be_the_length_of_a_boundary_of_three() {
    let mut p = pyramid();
    let boundary = p.body.remove_face(p.ab).unwrap();
    assert_eq!(counts(&p.body), [5, 8, 4, 4, 1, 1, 13, 3]);
    let body = threshold_on_count(p.body, boundary, 3);
    assert_eq!(counts(&body), [5, 8, 5, 5, 1, 0, 16, 0]);
}

// The count is of the cycle from the halfedge given, wherever in the cycle
// that is, and with two boundaries (the tube) each is counted on its own: a
// count of 8, the free halfedges of both, is refused for either. Tube: box
// 8 12 4 4 1 B2 Hl16 Hf8.
#[test]
fn the_count_is_that_of_the_cycle_not_of_all_free_halfedges() {
    let mut body = small_block();
    let (top, bottom) = (
        block_face(&body, Side::Top),
        block_face(&body, Side::Bottom),
    );
    body.remove_face(top).unwrap();
    body.remove_face(bottom).unwrap();
    assert_eq!(counts(&body), [8, 12, 4, 4, 1, 2, 16, 8]);
    let before = state(&body);
    let cycles = free_cycles(&body);
    assert_eq!(cycles.len(), 2);
    for one in &cycles {
        assert_eq!(one.len(), 4);
        for &start in one {
            let result = body.cap_boundary(start, placeholder(8));
            assert_refused(&body, &before, result, TopologyError::WrongPcurveCount);
        }
    }
}

// ================================================================ IDs

// Threshold: IDs left. A cap needs two (a loop and a face). 0 left: refused,
// nothing used (the first insert fails). 1 left: refused after the loop used
// the last one, which is not given back: last() has advanced by 1 and the
// body is otherwise as it was. 2 left: Ok, 2 used. 3 left: Ok, 2 used. Open
// box 8 12 5 5 1 B1 Hl20 Hf4; capped 8 12 6 6 1 B0 Hl24 Hf0.
#[test]
fn a_cap_needs_two_ids() {
    let (open, _) = open_box();
    for (left, advance) in [(0_u64, 0_u64), (1, 1), (2, 2), (3, 2)] {
        let (mut body, source) = with_ids_left(&open, left);
        let boundary = free_cycles(&body)[0][0];
        let start = last(&source);
        let before = state(&body);
        let result = body.cap_boundary(boundary, placeholder(4));
        if left < 2 {
            assert_refused_ids_used(
                &body,
                &before,
                &source,
                start,
                result,
                TopologyError::IdsExhausted,
                advance,
            );
        } else {
            let cap = result.unwrap();
            assert_eq!(last(&source), start + advance, "{left} left");
            assert!(body.faces().get(cap).is_ok());
            assert_eq!(counts(&body), [8, 12, 6, 6, 1, 0, 24, 0], "{left} left");
        }
    }
}

// The same threshold on a boundary of one halfedge, so that the IDs do not
// depend on the length.
#[test]
fn a_cap_of_one_halfedge_needs_two_ids_too() {
    let mut cylinder = small_cylinder();
    let (_, top, _) = cylinder_faces(&cylinder);
    cylinder.remove_face(top).unwrap();
    for (left, advance) in [(0_u64, 0_u64), (1, 1), (2, 2)] {
        let (mut body, source) = with_ids_left(&cylinder, left);
        let boundary = free_cycles(&body)[0][0];
        let (start, before) = (last(&source), state(&body));
        let result = body.cap_boundary(boundary, placeholder(1));
        if left < 2 {
            let error = TopologyError::IdsExhausted;
            assert_refused_ids_used(&body, &before, &source, start, result, error, advance);
        } else {
            assert!(result.is_ok());
            assert_eq!(last(&source), start + 2);
            assert_eq!(counts(&body), [2, 3, 3, 3, 1, 0, 6, 0]);
        }
    }
}

// ================================================================ order of the checks

// A stale halfedge: removed by KEV (a spur's far end), then used. Refused
// first, whatever else is wrong with the call: a wrong count, or no IDs. (A
// stale handle names no data, so it cannot also be a face-side halfedge:
// "stale before not free" has no body that is both.)
#[test]
fn a_stale_halfedge_is_refused_before_a_wrong_count_and_before_no_ids() {
    let (mut body, outer) = seed();
    let ab = mev(&mut body, Corner::LoneVertex(outer), A, B);
    body.kill_edge_vertex(ab).unwrap();
    let before = state(&body);
    for n in [0, 1, 2] {
        let result = body.cap_boundary(ab, placeholder(n));
        assert_refused(&body, &before, result, TopologyError::StaleHandle);
    }

    // The same with every ID used: find how many the MEV takes by trying, so
    // that the source is at its end when the spur is made.
    let mut found = false;
    for left in 1..=8_u64 {
        let (mut body, source) = with_ids_left(&seed().0, left);
        let outer = body
            .faces()
            .iter()
            .next()
            .map(|(_, f)| f.outer_loop())
            .unwrap();
        let from = position(
            &body,
            match body.loops().get(outer).unwrap().boundary() {
                LoopBoundary::Vertex(v) => v,
                LoopBoundary::HalfEdges(_) => unreachable!("the seed is a lone vertex"),
            },
        );
        let made = body.make_edge_vertex(Corner::LoneVertex(outer), B, edge_between(from, B));
        let Ok(ab) = made else { continue };
        if last(&source) != u64::MAX {
            continue;
        }
        found = true;
        body.kill_edge_vertex(ab).unwrap();
        let before = state(&body);
        let result = body.cap_boundary(ab, placeholder(1));
        assert_refused(&body, &before, result, TopologyError::StaleHandle);
        assert_eq!(last(&source), u64::MAX, "no ID used");
        break;
    }
    assert!(found, "some count of IDs left leaves none after one MEV");
}

// Check 2 before check 5: a face-side halfedge with no IDs left is reported as
// that, and uses none. (Check 2 before check 4 is the loop over counts above.)
#[test]
fn not_a_boundary_is_reported_before_no_ids() {
    let (open, _) = open_box();
    let (mut body, source) = with_ids_left(&open, 0);
    let free = free_cycles(&body)[0][0];
    let on_face = twin(&body, free);
    let (start, before) = (last(&source), state(&body));
    let result = body.cap_boundary(on_face, placeholder(4));
    assert_refused(&body, &before, result, TopologyError::NotFreeHalfEdge);
    assert_eq!(last(&source), start);
}

// Check 4 before check 5: a wrong count with 0 left, and with 1 left, is a
// WrongPcurveCount, not IdsExhausted, and no ID is used (the count is checked
// before anything is allocated, so even the single ID left stays).
#[test]
fn a_wrong_count_is_reported_before_no_ids() {
    let (open, _) = open_box();
    for left in [0_u64, 1] {
        for n in [0, 3, 5] {
            let (mut body, source) = with_ids_left(&open, left);
            let boundary = free_cycles(&body)[0][0];
            let (start, before) = (last(&source), state(&body));
            let result = body.cap_boundary(boundary, placeholder(n));
            assert_refused(&body, &before, result, TopologyError::WrongPcurveCount);
            assert_eq!(last(&source), start, "{left} left, {n} p-curves");
        }
    }
}

// ================================================================ where things go

// Halfedge k, counting from the one given along `next`, gets p-curve k, and
// it is the same object (the same Arc, by address). The new loop names the
// halfedge given. next and prev are as they were, and the halfedges outside
// the cycle are untouched. For each of the four starts on a box, the one
// halfedge of a cylinder cap, and three starts on a long loop.
#[test]
fn the_kth_pcurve_goes_on_the_kth_halfedge_from_the_one_given() {
    let mut cases: Vec<(Body, usize, usize)> = Vec::new();
    for start in 0..4 {
        cases.push((open_box().0, 4, start));
    }
    let mut cylinder = small_cylinder();
    let (_, top, _) = cylinder_faces(&cylinder);
    cylinder.remove_face(top).unwrap();
    cases.push((cylinder, 1, 0));
    for start in [0, 1, 500, 999] {
        let (mut body, new, _) = polygon(1000);
        body.remove_face(new).unwrap();
        cases.push((body, 1000, start));
    }
    for (mut body, n, start) in cases {
        let boundary = free_cycles(&body)[0][start];
        let order = cycle(&body, boundary);
        assert_eq!(order.len(), n);
        let before = body.record().unwrap();
        let geometry = placeholder(n);
        let given = geometry.pcurves.clone();
        let cap = body.cap_boundary(boundary, geometry).unwrap();
        let outer = body.faces().get(cap).unwrap().outer_loop();
        assert_eq!(
            body.loops().get(outer).unwrap().boundary(),
            LoopBoundary::HalfEdges(boundary)
        );
        for (k, &h) in order.iter().enumerate() {
            let halfedge = body.halfedges().get(h).unwrap();
            assert_eq!(halfedge.parent_loop(), Some(outer), "start {start} k {k}");
            let on = halfedge.pcurve().unwrap();
            let on: *const () = (on as *const (dyn Curve2 + Send + Sync)).cast();
            assert_eq!(on, address(&given[k]), "start {start} k {k}");
            assert_eq!(halfedge.next(), order[(k + 1) % n]);
            assert_eq!(halfedge.prev(), order[(k + n - 1) % n]);
        }
        // Everything outside the cycle is as it was.
        let inside: HashSet<_> = order
            .iter()
            .map(|&h| body.halfedges().id(h).unwrap())
            .collect();
        let after = body.record().unwrap();
        let same = |r: &BodyRecord| {
            r.halfedges
                .iter()
                .filter(|h| !inside.contains(&h.id))
                .cloned()
                .collect::<Vec<_>>()
        };
        assert_eq!(same(&after), same(&before));
        assert_eq!(after.vertices, before.vertices);
        assert_eq!(after.edges, before.edges);
    }
}

// The cap: on the surface given, without holes, with sense true, pushed last
// in the shell of the face beside the boundary, and the faces already there
// keep their order. Open box: 5 faces in the shell, 6 after.
#[test]
fn the_cap_is_last_in_the_shell_of_the_face_beside_the_boundary() {
    let (mut body, boundary) = open_box();
    let beside = face_of(&body, twin(&body, boundary));
    let shell = body.faces().get(beside).unwrap().shell();
    let old: Vec<_> = body.shells().get(shell).unwrap().faces().to_vec();
    assert_eq!(old.len(), 5);
    let geometry = placeholder(4);
    let surface = address(&geometry.surface);
    let cap = body.cap_boundary(boundary, geometry).unwrap();
    let face = body.faces().get(cap).unwrap();
    assert!(face.inner_loops().is_empty());
    assert!(face.same_sense());
    assert_eq!(face.shell(), shell);
    let wanted: *const () = (face.surface() as *const (dyn Surface + Send + Sync)).cast();
    assert_eq!(wanted, surface);
    let mut expected = old;
    expected.push(cap);
    assert_eq!(body.shells().get(shell).unwrap().faces(), expected);
    assert_eq!(counts(&body), [8, 12, 6, 6, 1, 0, 24, 0]);
}

// With two shells, the cap joins the one the face beside the boundary is in,
// whichever shell that is, and the other is untouched. A box and, 10 mm along
// x, a pillow: 12 16 8 8 2 in all; the pillow loses a face, and a cap puts
// it back.
#[test]
fn the_cap_joins_the_shell_of_the_face_beside_it_and_not_another() {
    for which in 0..2 {
        let mut body = small_block();
        let box_shell = body.faces().iter().next().map(|(_, f)| f.shell()).unwrap();
        let box_faces: Vec<_> = body.shells().get(box_shell).unwrap().faces().to_vec();
        let (new, old) = second_pillow(&mut body);
        assert_eq!(counts(&body), [12, 16, 8, 8, 2, 0, 32, 0]);
        let pillow_shell = body.faces().get(new).unwrap().shell();
        assert_ne!(pillow_shell, box_shell);
        let boundary = body.remove_face([new, old][which]).unwrap();
        assert_eq!(counts(&body), [12, 16, 7, 7, 2, 1, 28, 4]);
        let cap = body.cap_boundary(boundary, placeholder(4)).unwrap();
        assert_eq!(body.faces().get(cap).unwrap().shell(), pillow_shell);
        assert_eq!(
            body.shells().get(pillow_shell).unwrap().faces().last(),
            Some(&cap)
        );
        assert_eq!(body.shells().get(pillow_shell).unwrap().faces().len(), 2);
        assert_eq!(body.shells().get(box_shell).unwrap().faces(), box_faces);
        assert_eq!(counts(&body), [12, 16, 8, 8, 2, 0, 32, 0]);
    }
}

// ================================================================ errors

// The five variants this part and the one before it add have a message each,
// non-empty and different from one another, and from FreeHalfEdge, the one
// NotFreeHalfEdge is the inverse of.
#[test]
fn the_new_errors_have_distinct_messages() {
    let all = [
        TopologyError::LoopHasNoEdges,
        TopologyError::OnlyFaceOfShell,
        TopologyError::EdgeWouldBeWire,
        TopologyError::PinchedBoundary,
        TopologyError::NotFreeHalfEdge,
    ];
    let texts: Vec<String> = all.iter().map(ToString::to_string).collect();
    assert!(texts.iter().all(|t| !t.is_empty()));
    let mut unique = texts.clone();
    unique.sort();
    unique.dedup();
    assert_eq!(unique.len(), 5, "{texts:?}");
    for old in [TopologyError::LoopHasEdges, TopologyError::FreeHalfEdge] {
        assert!(!texts.contains(&old.to_string()));
    }
}
