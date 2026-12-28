//! `Body::kill_face_make_handle` (KFMRH) and `Body::make_face_kill_handle`
//! (MFKRH): the order of their checks, the thresholds, the edge of the
//! connectivity rule, the genus walk and the IDs. Written before the code,
//! through the public API only.
//!
//! Counts are (V, E, F, L, S, B, Hl, Hf): vertices, edges, faces, loops,
//! shells, free cycles, halfedges on loops, free halfedges. Each expected
//! value is worked out by hand from the rules in docs/plan.md P4-20, and the
//! genus G comes from `V - E + F + B - (L - F) - 2(S - G) = 0`, solved for G
//! in `genus`, not read from `validate_structure`. The tables were checked
//! with Python `fractions` (build/P4-20/oracle_b.py):
//!
//! ```text
//! ring k, before / after KFMRH: (k, k, 2, 2) G0 -> (k, k, 1, 2) G1, k = 1, 2, 4
//! walk (V1 E2): F3 L3 G0 -> F2 L3 G1 -> F1 L3 G2 -> F2 L3 G1 -> F3 L3 G0
//! disc inside a hole: V2 E2 F3 L4 S1 G0
//! sheet (block, top into bottom, sides removed): V8 E8 F1 L2 S1 B2 G0
//! ```
//!
//! "ring k" is a body of one shell with two faces joined by a loop of `k`
//! edges (k = 1 is a closed edge). The face the returned halfedge of the
//! making MEF is on is the new face; KFMRH of that halfedge into the old
//! face makes a handle.
//!
//! The geometry is placeholder (the operators and `validate_structure` do not
//! look at it). The helpers are this file's own.

use geometry::{
    Circle, Circle2, Curve, Curve2, Frame, Line, Line2, ParameterRange, Plane, Point2, Point3,
    Surface, Vector2, Vector3, Winding,
};
use numeric::Tolerance;
use rcad_topology::{
    Body, BodyRecord, Corner, EdgeGeometry, Face, FaceGeometry, HalfEdge, Handle, IdSource, Loop,
    LoopBoundary, StableId, TopologyError, Vertex,
};
use std::collections::HashSet;
use std::sync::Arc;
use test_bodies::{block, world};

fn tol() -> Tolerance {
    Tolerance::default()
}

// ---------------------------------------------------------------- geometry

fn plane() -> Arc<dyn Surface + Send + Sync> {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tol(),
    )
    .unwrap();
    let side = ParameterRange::new(-1000.0, 1000.0).unwrap();
    Arc::new(Plane::new(frame, side, side, tol()).unwrap())
}

/// A straight edge in the plane, the same p-curve on both sides.
fn segment(from: Point3, to: Point3) -> EdgeGeometry {
    let line = Line::between(from, to, tol()).unwrap();
    let direction = (to - from).normalized().unwrap();
    let pcurve = Line2::new(
        Point2::new(from.x, from.y),
        Vector2::new(direction.x, direction.y),
        line.domain(),
    );
    let pcurve = Arc::new(pcurve.unwrap());
    EdgeGeometry {
        curve: Arc::new(line),
        along: pcurve.clone(),
        against: pcurve,
    }
}

/// A closed edge that starts and ends at `point`.
fn circle(point: Point3) -> EdgeGeometry {
    let (z, x) = (Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0));
    let frame = Frame::new(point - x, z, x, tol()).unwrap();
    let turn = ParameterRange::FULL_TURN;
    let centre = Point2::new(point.x - 1.0, point.y);
    let start = Vector2::new(1.0, 0.0);
    let pcurve = Arc::new(Circle2::new(centre, start, Winding::CounterClockwise, turn).unwrap());
    EdgeGeometry {
        curve: Arc::new(Circle::new(frame, 1.0, turn, tol()).unwrap()),
        along: pcurve.clone(),
        against: pcurve,
    }
}

fn pcurve_at(k: usize) -> Arc<dyn Curve2 + Send + Sync> {
    let domain = ParameterRange::new(0.0, 1.0).unwrap();
    let line = Line2::new(Point2::new(k as f64, 7.0), Vector2::new(1.0, 0.0), domain);
    Arc::new(line.unwrap())
}

fn pcurves(n: usize) -> Vec<Arc<dyn Curve2 + Send + Sync>> {
    (0..n).map(pcurve_at).collect()
}

fn placeholder(n: usize) -> FaceGeometry {
    FaceGeometry {
        surface: plane(),
        pcurves: pcurves(n),
    }
}

// ---------------------------------------------------------------- reading a body

fn twin(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<HalfEdge> {
    body.halfedges().get(halfedge).unwrap().twin()
}

fn next(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<HalfEdge> {
    body.halfedges().get(halfedge).unwrap().next()
}

fn origin(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<Vertex> {
    body.halfedges().get(halfedge).unwrap().origin()
}

fn position(body: &Body, halfedge: Handle<HalfEdge>) -> Point3 {
    let vertex = origin(body, halfedge);
    body.vertices().get(vertex).unwrap().position()
}

fn is_free(body: &Body, halfedge: Handle<HalfEdge>) -> bool {
    body.halfedges()
        .get(halfedge)
        .unwrap()
        .parent_loop()
        .is_none()
}

fn loop_of(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<Loop> {
    let parent = body.halfedges().get(halfedge).unwrap().parent_loop();
    parent.expect("halfedge is free")
}

fn face_of(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<Face> {
    body.loops().get(loop_of(body, halfedge)).unwrap().face()
}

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

/// The halfedge a loop names.
fn named(body: &Body, bound: Handle<Loop>) -> Handle<HalfEdge> {
    match body.loops().get(bound).unwrap().boundary() {
        LoopBoundary::HalfEdges(first) => first,
        LoopBoundary::Vertex(_) => panic!("lone vertex"),
    }
}

fn inner(body: &Body, face: Handle<Face>) -> Vec<Handle<Loop>> {
    body.faces().get(face).unwrap().inner_loops().to_vec()
}

fn faces_of_shell(body: &Body, face: Handle<Face>) -> Vec<Handle<Face>> {
    let shell = body.faces().get(face).unwrap().shell();
    body.shells().get(shell).unwrap().faces().to_vec()
}

/// Every cycle of free halfedges, each in `next` order.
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
        }
        cycles.push(one);
    }
    cycles
}

/// (V, E, F, L, S, B, Hl, Hf), with B and Hf counted by walking. Also checks
/// the structure.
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
    assert_eq!(c[6] + c[7], 2 * c[1]);
    c
}

/// The total genus, from `V - E + F + B - (L - F) = 2(S - G)`. Never read
/// from the body's own check.
fn genus(c: [usize; 8]) -> i64 {
    let n = |i: usize| i64::try_from(c[i]).unwrap();
    let twice = n(0) - n(1) + n(2) + n(5) - (n(3) - n(2));
    assert_eq!(twice % 2, 0, "odd Euler sum for {c:?}");
    n(4) - twice / 2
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

/// Expects `result` to be `error`, and the body to be exactly as it was, with
/// the same record (`last_id` included: a refusal uses no ID).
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
/// the body has used it). Handles may differ from `body`'s: find entities
/// again by their stable IDs.
fn with_ids_left(body: &Body, left: u64) -> (Body, IdSource) {
    let mut record = body.record().unwrap();
    record.last_id = StableId::new(u64::MAX - left);
    let source = IdSource::new();
    let loaded = Body::from_record(&record, source.clone(), tol()).unwrap();
    assert_eq!(source.last(), StableId::new(u64::MAX - left));
    (loaded, source)
}

fn last(source: &IdSource) -> u64 {
    source.last().map_or(0, StableId::get)
}

/// The halfedge of `loaded` with the stable ID `halfedge` has in `body`.
fn find_halfedge(body: &Body, loaded: &Body, halfedge: Handle<HalfEdge>) -> Handle<HalfEdge> {
    let id = body.halfedges().id(halfedge).unwrap();
    let found: Vec<_> = loaded
        .halfedges()
        .iter()
        .map(|(h, _)| h)
        .filter(|&h| loaded.halfedges().id(h).unwrap() == id)
        .collect();
    assert_eq!(found.len(), 1);
    found[0]
}

fn find_face(body: &Body, loaded: &Body, face: Handle<Face>) -> Handle<Face> {
    let id = body.faces().id(face).unwrap();
    let found: Vec<_> = loaded
        .faces()
        .iter()
        .map(|(h, _)| h)
        .filter(|&h| loaded.faces().id(h).unwrap() == id)
        .collect();
    assert_eq!(found.len(), 1);
    found[0]
}

// ---------------------------------------------------------------- building

fn mev(body: &mut Body, at: Corner, from: Point3, to: Point3) -> Handle<HalfEdge> {
    body.make_edge_vertex(at, to, segment(from, to)).unwrap()
}

/// MEV continuing from the end of the edge `halfedge` runs along.
fn mev_after(
    body: &mut Body,
    halfedge: Handle<HalfEdge>,
    from: Point3,
    to: Point3,
) -> Handle<HalfEdge> {
    let at = Corner::Before(twin(body, halfedge));
    mev(body, at, from, to)
}

/// A closed edge at the vertex of `corner`, which is at `point`. Returns the
/// halfedge on the new face.
fn closed(body: &mut Body, corner: Corner, point: Point3) -> Handle<HalfEdge> {
    body.make_edge_face(corner, corner, circle(point), None)
        .unwrap()
}

/// One shell of two faces joined by a loop of `k` edges, from `at`.
#[derive(Clone, Copy, Debug)]
struct Ring {
    /// On the new face.
    out: Handle<HalfEdge>,
    old: Handle<Face>,
    new: Handle<Face>,
}

fn ring(body: &mut Body, at: Point3, k: usize) -> Ring {
    let outer = body.make_vertex_face_shell(at, plane()).unwrap();
    let lone = Corner::LoneVertex(outer);
    let out = if k == 1 {
        closed(body, lone, at)
    } else {
        let point = |i: usize| Point3::new(at.x + i as f64, at.y + (i * i) as f64, 0.0);
        let first = mev(body, lone, point(0), point(1));
        let mut last = first;
        for i in 2..k {
            last = mev_after(body, last, point(i - 1), point(i));
        }
        let (from, to) = (Corner::Before(twin(body, last)), Corner::Before(first));
        body.make_edge_face(from, to, segment(point(k - 1), point(0)), None)
            .unwrap()
    };
    let (new, old) = (face_of(body, out), face_of(body, twin(body, out)));
    assert_ne!(new, old);
    assert_eq!(cycle(body, out).len(), k);
    Ring { out, old, new }
}

fn seed(at: Point3) -> (Body, Ring) {
    let mut body = Body::new(IdSource::new());
    let made = ring(&mut body, at, 1);
    (body, made)
}

const A: Point3 = Point3::new(0.0, 0.0, 0.0);

/// A face with a hole through it: the ring of one edge, killed into the old
/// face. Returns the old face (with the hole), the hole's halfedge and the
/// outer halfedge.
#[derive(Clone, Copy, Debug)]
struct Torus {
    face: Handle<Face>,
    hole: Handle<HalfEdge>,
    back: Handle<HalfEdge>,
}

fn torus(body: &mut Body, at: Point3) -> Torus {
    let made = ring(body, at, 1);
    body.kill_face_make_handle(made.out, made.old, None)
        .unwrap();
    Torus {
        face: made.old,
        hole: made.out,
        back: twin(body, made.out),
    }
}

/// A lone-vertex hole in the face whose outer loop has `outer`: a spur from
/// the corner at `outer`, then KEMH. Returns the hole.
fn lone_hole(body: &mut Body, outer: Handle<HalfEdge>, n: usize) -> Handle<Loop> {
    let from = position(body, outer);
    let to = Point3::new(from.x + 0.5 * (n + 1) as f64, from.y + 0.25, 0.0);
    let spur = mev(body, Corner::Before(outer), from, to);
    let hole = body.kill_edge_make_hole(spur).unwrap();
    assert!(matches!(
        body.loops().get(hole).unwrap().boundary(),
        LoopBoundary::Vertex(_)
    ));
    hole
}

/// A hole of two spur edges in the face whose outer loop has `outer`: a path
/// of two edges from the corner at `outer`, then KEMH on the first. Returns a
/// halfedge of the hole.
fn edge_hole(body: &mut Body, outer: Handle<HalfEdge>) -> Handle<HalfEdge> {
    let from = position(body, outer);
    let (b, c) = (
        Point3::new(from.x + 0.5, from.y + 0.25, 0.0),
        Point3::new(from.x + 0.75, from.y + 0.5, 0.0),
    );
    let first = mev(body, Corner::Before(outer), from, b);
    let second = mev_after(body, first, b, c);
    let hole = body.kill_edge_make_hole(first).unwrap();
    let h = named(body, hole);
    assert_eq!(cycle(body, h).len(), 2);
    assert!([second, twin(body, second)].contains(&h));
    h
}

/// A disc inside a hole (genus 0, V2 E2 F3 L4 S1): MVFS at v; a closed edge
/// at v; an edge v to w; a closed edge c at w; KEMH on v to w, which leaves
/// the twin of c as a hole of the old face. Returns the hole's halfedge, the
/// twin of c.
fn disc_in_hole(body: &mut Body, at: Point3) -> Handle<HalfEdge> {
    let outer = body.make_vertex_face_shell(at, plane()).unwrap();
    let rim = closed(body, Corner::LoneVertex(outer), at);
    let back = twin(body, rim);
    let w = Point3::new(at.x + 3.0, at.y, 0.0);
    let spur = mev(body, Corner::Before(back), at, w);
    let c = closed(body, Corner::Before(twin(body, spur)), w);
    let hole = body.kill_edge_make_hole(spur).unwrap();
    assert_eq!(named(body, hole), twin(body, c));
    twin(body, c)
}

/// A second shell far away, so that the body has two: a ring of one edge.
fn extra_shell(body: &mut Body, x: f64) -> Ring {
    ring(body, Point3::new(x, 0.0, 0.0), 1)
}

/// A handle and a halfedge that are stale: a closed edge made at the corner
/// before `at` and killed again.
fn stale_pair(body: &mut Body, at: Handle<HalfEdge>) -> (Handle<Face>, Handle<HalfEdge>) {
    let point = position(body, at);
    let made = closed(body, Corner::Before(at), point);
    let face = face_of(body, made);
    body.kill_edge_face(made, None).unwrap();
    assert!(body.faces().get(face).is_err());
    assert!(body.halfedges().get(made).is_err());
    (face, made)
}

// ---------------------------------------------------------------- the operations

#[derive(Clone, Copy, Debug)]
enum Op {
    Kill {
        halfedge: Handle<HalfEdge>,
        into: Handle<Face>,
        count: Option<usize>,
    },
    Make {
        halfedge: Handle<HalfEdge>,
        count: Option<usize>,
    },
}

#[derive(Debug, PartialEq)]
enum Made {
    Hole(Handle<Loop>),
    Face(Handle<Face>),
}

fn run(body: &mut Body, op: Op) -> Result<Made, TopologyError> {
    match op {
        Op::Kill {
            halfedge,
            into,
            count,
        } => body
            .kill_face_make_handle(halfedge, into, count.map(pcurves))
            .map(Made::Hole),
        Op::Make { halfedge, count } => body
            .make_face_kill_handle(halfedge, count.map(placeholder))
            .map(Made::Face),
    }
}

fn kill(halfedge: Handle<HalfEdge>, into: Handle<Face>, count: Option<usize>) -> Op {
    Op::Kill {
        halfedge,
        into,
        count,
    }
}

fn make(halfedge: Handle<HalfEdge>, count: Option<usize>) -> Op {
    Op::Make { halfedge, count }
}

// ---------------------------------------------------------------- the world of refusals

/// One body of many shells, each the scene of some refusals. The positions
/// are far apart; the geometry does not matter.
struct World {
    body: Body,
    /// A ring of two edges, no holes.
    plain: Ring,
    /// A face with a hole through it.
    torus: Torus,
    /// A ring of one edge whose new face has a lone-vertex hole.
    holey: Ring,
    /// A ring of one edge whose new face has a hole of two spur edges: a
    /// halfedge of the hole.
    edge_hole: (Ring, Handle<HalfEdge>),
    /// A hole that would leave a disc alone: its halfedge, and the face it
    /// is a hole of.
    disc: (Handle<HalfEdge>, Handle<Face>),
    /// A face of a ring of two edges whose other face was removed: a free
    /// halfedge, and the face left.
    free: (Handle<HalfEdge>, Handle<Face>),
    /// A torus with a spur hole: the spur's halfedge.
    spur: (Torus, Handle<HalfEdge>),
    stale: (Handle<Face>, Handle<HalfEdge>),
}

impl World {
    fn new() -> Self {
        let at = |i: usize| Point3::new(100.0 * i as f64, 0.0, 0.0);
        let mut body = Body::new(IdSource::new());
        let plain = ring(&mut body, at(0), 2);
        let tor = torus(&mut body, at(1));

        let holey = ring(&mut body, at(2), 1);
        lone_hole(&mut body, holey.out, 0);

        let eh_ring = ring(&mut body, at(3), 1);
        let eh = edge_hole(&mut body, eh_ring.out);

        let disc = disc_in_hole(&mut body, at(4));
        let disc_face = face_of(&body, disc);

        let sheet = ring(&mut body, at(5), 2);
        let free = body.remove_face(sheet.old).unwrap();
        assert!(is_free(&body, free));

        let spur_torus = torus(&mut body, at(6));
        let spur = edge_hole(&mut body, spur_torus.back);

        let stale = stale_pair(&mut body, plain.out);
        body.validate_structure(tol()).unwrap();
        World {
            body,
            plain,
            torus: tor,
            holey,
            edge_hole: (eh_ring, eh),
            disc: (disc, disc_face),
            free: (free, sheet.new),
            spur: (spur_torus, spur),
            stale,
        }
    }

    /// A valid call: KFMRH of the plain ring.
    fn good_kill(&self) -> Op {
        kill(self.plain.out, self.plain.old, None)
    }

    /// A valid call: MFKRH of the torus hole.
    fn good_make(&self) -> Op {
        make(self.torus.hole, None)
    }
}

struct Case {
    name: &'static str,
    bad: Op,
    error: TopologyError,
    good: Op,
}

fn case(name: &'static str, bad: Op, error: TopologyError, good: Op) -> Case {
    Case {
        name,
        bad,
        error,
        good,
    }
}

const BAD: Option<usize> = Some(9);

/// Each refusal of KFMRH, with inputs that break two rules at once where one
/// is checked before the other.
fn kill_cases(w: &World) -> Vec<Case> {
    use TopologyError::{
        DifferentShells, FaceHasOtherLoops, FreeHalfEdge, SameFace, StaleHandle, WrongPcurveCount,
    };
    let good = w.good_kill();
    let (stale_face, stale_h) = w.stale;
    let (free_h, free_face) = w.free;
    let (edge_ring, edge_h) = w.edge_hole;
    let other_shell = w.torus.face;
    vec![
        // 1. the halfedge is stale, whatever else is wrong
        case(
            "stale halfedge, live into, bad count",
            kill(stale_h, w.plain.old, BAD),
            StaleHandle,
            good,
        ),
        case(
            "stale halfedge, stale into, bad count",
            kill(stale_h, stale_face, BAD),
            StaleHandle,
            good,
        ),
        // 2. into is stale, before everything that follows
        case(
            "stale into, free halfedge",
            kill(free_h, stale_face, None),
            StaleHandle,
            good,
        ),
        case(
            "stale into, face with a hole",
            kill(w.holey.out, stale_face, None),
            StaleHandle,
            good,
        ),
        case(
            "stale into, halfedge on an inner loop",
            kill(edge_h, stale_face, None),
            StaleHandle,
            good,
        ),
        case(
            "stale into, same face as the halfedge's would be not live",
            kill(w.plain.out, stale_face, Some(1)),
            StaleHandle,
            good,
        ),
        case(
            "stale into, other shell's halfedge, bad count",
            kill(w.torus.back, stale_face, BAD),
            StaleHandle,
            good,
        ),
        // 3. free halfedge, before the rest
        case(
            "free halfedge, bad count",
            kill(free_h, w.plain.old, BAD),
            FreeHalfEdge,
            good,
        ),
        case(
            "free halfedge, into in another shell",
            kill(free_h, other_shell, None),
            FreeHalfEdge,
            good,
        ),
        case(
            "free halfedge, into beside it in its own shell",
            kill(free_h, free_face, None),
            FreeHalfEdge,
            good,
        ),
        case(
            "free halfedge, bad count, other shell",
            kill(free_h, w.holey.old, BAD),
            FreeHalfEdge,
            good,
        ),
        // 4. the face to kill has other loops, before the rest
        case(
            "lone-vertex hole on the face",
            kill(w.holey.out, w.holey.old, None),
            FaceHasOtherLoops,
            good,
        ),
        case(
            "lone-vertex hole, into the face itself",
            kill(w.holey.out, w.holey.new, None),
            FaceHasOtherLoops,
            good,
        ),
        case(
            "lone-vertex hole, into another shell",
            kill(w.holey.out, other_shell, None),
            FaceHasOtherLoops,
            good,
        ),
        case(
            "lone-vertex hole, bad count",
            kill(w.holey.out, w.holey.old, BAD),
            FaceHasOtherLoops,
            good,
        ),
        case(
            "halfedge on an inner loop",
            kill(edge_h, edge_ring.old, None),
            FaceHasOtherLoops,
            good,
        ),
        case(
            "halfedge on an inner loop, into the face itself",
            kill(edge_h, edge_ring.new, None),
            FaceHasOtherLoops,
            good,
        ),
        case(
            "halfedge on an inner loop, bad count",
            kill(edge_h, edge_ring.old, BAD),
            FaceHasOtherLoops,
            good,
        ),
        case(
            "the outer halfedge of a face with a hole",
            kill(w.holey.out, w.holey.old, Some(1)),
            FaceHasOtherLoops,
            good,
        ),
        // 5. into is the face, before the count
        case(
            "same face, no p-curves",
            kill(w.plain.out, w.plain.new, None),
            SameFace,
            good,
        ),
        case(
            "same face, right count",
            kill(w.plain.out, w.plain.new, Some(2)),
            SameFace,
            good,
        ),
        case(
            "same face, bad count",
            kill(w.plain.out, w.plain.new, BAD),
            SameFace,
            good,
        ),
        // 6. another shell, before the count
        case(
            "different shells, no p-curves",
            kill(w.plain.out, other_shell, None),
            DifferentShells,
            good,
        ),
        case(
            "different shells, right count",
            kill(w.plain.out, other_shell, Some(2)),
            DifferentShells,
            good,
        ),
        case(
            "different shells, bad count",
            kill(w.plain.out, other_shell, BAD),
            DifferentShells,
            good,
        ),
        // 7. the count, last
        case(
            "count one short",
            kill(w.plain.out, w.plain.old, Some(1)),
            WrongPcurveCount,
            good,
        ),
        case(
            "count one over",
            kill(w.plain.out, w.plain.old, Some(3)),
            WrongPcurveCount,
            good,
        ),
        case(
            "empty count",
            kill(w.plain.out, w.plain.old, Some(0)),
            WrongPcurveCount,
            good,
        ),
    ]
}

/// Each refusal of MFKRH, in the order the checks run.
fn make_cases(w: &World) -> Vec<Case> {
    use TopologyError::{
        FreeHalfEdge, NotInnerLoop, ShellWouldSplit, StaleHandle, WrongPcurveCount,
    };
    let good = w.good_make();
    let (disc_h, _) = w.disc;
    let (_, spur_h) = w.spur;
    vec![
        // 1. stale, whatever else is wrong
        case(
            "stale halfedge, bad count",
            make(w.stale.1, BAD),
            StaleHandle,
            good,
        ),
        case("stale halfedge", make(w.stale.1, None), StaleHandle, good),
        // 2. free
        case(
            "free halfedge, bad count",
            make(w.free.0, BAD),
            FreeHalfEdge,
            good,
        ),
        case("free halfedge", make(w.free.0, None), FreeHalfEdge, good),
        // 3. an outer loop, before the count
        case(
            "outer loop of a face with a hole",
            make(w.torus.back, None),
            NotInnerLoop,
            good,
        ),
        case(
            "outer loop of a face with a hole, bad count",
            make(w.torus.back, BAD),
            NotInnerLoop,
            good,
        ),
        case(
            "outer loop of a face with a hole, right count",
            make(w.torus.back, Some(1)),
            NotInnerLoop,
            good,
        ),
        case(
            "outer loop of a face without holes",
            make(w.plain.out, None),
            NotInnerLoop,
            good,
        ),
        case(
            "outer loop of a face without holes, bad count",
            make(w.plain.out, BAD),
            NotInnerLoop,
            good,
        ),
        case(
            "other outer loop of a face without holes",
            make(twin(&w.body, w.plain.out), Some(2)),
            NotInnerLoop,
            good,
        ),
        // 4. the count, before the walk
        case(
            "bad count on a hole that would split the shell",
            make(disc_h, BAD),
            WrongPcurveCount,
            good,
        ),
        case(
            "count one over on a spur hole",
            make(spur_h, Some(3)),
            WrongPcurveCount,
            good,
        ),
        case(
            "empty count on the torus hole",
            make(w.torus.hole, Some(0)),
            WrongPcurveCount,
            good,
        ),
        // 5. the walk
        case(
            "a disc inside a hole",
            make(disc_h, None),
            ShellWouldSplit,
            good,
        ),
        case(
            "a disc inside a hole, right count",
            make(disc_h, Some(1)),
            ShellWouldSplit,
            good,
        ),
        case(
            "a spur hole on a shell of genus 1",
            make(spur_h, None),
            ShellWouldSplit,
            good,
        ),
        case(
            "the other halfedge of the spur hole",
            make(twin(&w.body, spur_h), None),
            ShellWouldSplit,
            good,
        ),
    ]
}

fn check_refusals(cases: fn(&World) -> Vec<Case>) {
    let n = cases(&World::new()).len();
    assert!(n > 10);
    for i in 0..n {
        let mut w = World::new();
        let Case {
            name,
            bad,
            error,
            good,
        } = cases(&w).swap_remove(i);
        let before = state(&w.body);
        let result = run(&mut w.body, bad);
        assert_eq!(result, Err(error), "{name}");
        assert_eq!(state(&w.body), before, "{name}: body changed");

        // The no-op guarantee: a correct call still gives what it gives on a
        // body that was never refused.
        let after = run(&mut w.body, good).unwrap();
        let mut fresh = World::new();
        let fresh_good = cases(&fresh).swap_remove(i).good;
        let expected = run(&mut fresh.body, fresh_good).unwrap();
        assert_eq!(after, expected, "{name}: result after a refusal");
        assert_eq!(state(&w.body), state(&fresh.body), "{name}: state");
        assert_eq!(counts(&w.body), counts(&fresh.body), "{name}: counts");
    }
}

#[test]
fn every_refusal_of_kill_face_make_handle_names_the_first_rule_broken() {
    check_refusals(kill_cases);
}

#[test]
fn every_refusal_of_make_face_kill_handle_names_the_first_rule_broken() {
    check_refusals(make_cases);
}

// The world's own bodies are as stated, so that the cases above test what they
// say they test.
#[test]
fn the_refusal_world_is_one_valid_body_of_many_shells() {
    let w = World::new();
    let c = counts(&w.body);
    assert_eq!(c[4], 7, "seven shells");
    assert_eq!(c[5], 1, "one free cycle, from the sheet");
    assert!(w.body.faces().get(w.stale.0).is_err());
    assert_eq!(cycle(&w.body, w.plain.out).len(), 2);
    assert_eq!(inner(&w.body, w.holey.new).len(), 1);
    assert_eq!(
        inner(&w.body, w.torus.face),
        [loop_of(&w.body, w.torus.hole)]
    );
    let (h, face) = w.disc;
    assert_eq!(face_of(&w.body, h), face);
    assert!(inner(&w.body, face).contains(&loop_of(&w.body, h)));
}

// ================================================================ thresholds

const LENGTHS: [usize; 3] = [1, 2, 4];

/// P-curve counts n-1, n, n+1, none, and the empty vec, for loops of 1, 2 and
/// 4 halfedges: exactly n is accepted, and so is none.
#[test]
fn kill_face_make_handle_takes_one_pcurve_per_halfedge_or_none() {
    for k in LENGTHS {
        for count in [Some(0), Some(k - 1), Some(k), Some(k + 1), None] {
            let (mut body, _) = seed(A);
            let made = ring(&mut body, Point3::new(50.0, 0.0, 0.0), k);
            let before = state(&body);
            let result = body.kill_face_make_handle(made.out, made.old, count.map(pcurves));
            if count.is_none() || count == Some(k) {
                let hole = result.unwrap_or_else(|e| panic!("k {k} {count:?}: {e:?}"));
                assert_eq!(hole, loop_of(&body, made.out));
                assert_eq!(counts(&body)[2], 3, "k {k} {count:?}: F");
            } else {
                assert_refused(&body, &before, result, TopologyError::WrongPcurveCount);
            }
        }
    }
}

#[test]
fn make_face_kill_handle_takes_one_pcurve_per_halfedge_or_none() {
    for k in LENGTHS {
        for count in [Some(0), Some(k - 1), Some(k), Some(k + 1), None] {
            let mut body = Body::new(IdSource::new());
            let made = ring(&mut body, A, k);
            body.kill_face_make_handle(made.out, made.old, None)
                .unwrap();
            assert_eq!(counts(&body)[2], 1);
            let before = state(&body);
            let result = body.make_face_kill_handle(made.out, count.map(placeholder));
            if count.is_none() || count == Some(k) {
                let face = result.unwrap_or_else(|e| panic!("k {k} {count:?}: {e:?}"));
                assert_eq!(face_of(&body, made.out), face);
                assert_eq!(counts(&body)[2], 2, "k {k} {count:?}: F");
            } else {
                assert_refused(&body, &before, result, TopologyError::WrongPcurveCount);
            }
        }
    }
}

/// Counts per length, by the table in the header: ring k is (k, k, 2, 2) at
/// genus 0, and (k, k, 1, 2) at genus 1 after KFMRH; MFKRH returns it.
#[test]
fn a_handle_of_each_length_changes_only_the_face_count_and_the_genus() {
    for k in LENGTHS {
        let mut body = Body::new(IdSource::new());
        let made = ring(&mut body, A, k);
        let before = counts(&body);
        assert_eq!(before[..5], [k, k, 2, 2, 1]);
        assert_eq!(genus(before), 0);
        body.kill_face_make_handle(made.out, made.old, None)
            .unwrap();
        let after = counts(&body);
        assert_eq!(after[..5], [k, k, 1, 2, 1], "k {k}");
        assert_eq!(after[5..], before[5..], "B and halfedges unchanged");
        assert_eq!(genus(after), 1);
        body.make_face_kill_handle(made.out, None).unwrap();
        assert_eq!(counts(&body), before, "k {k}");
        assert_eq!(genus(counts(&body)), 0);
    }
}

// ================================================================ holes

/// Holes on the face to kill: 0 is accepted, 1 is not, whether it is a
/// lone vertex or has edges, and whichever halfedge of the face names it.
#[test]
fn a_face_to_kill_with_no_hole_is_accepted_and_with_one_is_not() {
    let w = World::new();
    assert!(inner(&w.body, w.plain.new).is_empty());
    let mut body = w.body;
    assert!(
        body.kill_face_make_handle(w.plain.out, w.plain.old, None)
            .is_ok()
    );

    // One hole, then more.
    for holes in 1..=2 {
        let (mut body, made) = seed(A);
        for n in 0..holes {
            lone_hole(&mut body, made.out, n);
        }
        assert_eq!(inner(&body, made.new).len(), holes);
        let before = state(&body);
        let result = body.kill_face_make_handle(made.out, made.old, None);
        assert_refused(&body, &before, result, TopologyError::FaceHasOtherLoops);
    }
}

/// The new hole goes last on `into`, whatever holes it already has.
#[test]
fn the_new_hole_goes_after_the_holes_the_face_already_has() {
    for already in 0..=2 {
        let mut body = Body::new(IdSource::new());
        let made = ring(&mut body, A, 2);
        let back = twin(&body, made.out);
        let mut holes: Vec<_> = (0..already)
            .map(|n| lone_hole(&mut body, back, n))
            .collect();
        assert_eq!(inner(&body, made.old), holes);
        let outer = body.faces().get(made.old).unwrap().outer_loop();
        let before = counts(&body);
        let hole = body
            .kill_face_make_handle(made.out, made.old, None)
            .unwrap();
        holes.push(hole);
        assert_eq!(inner(&body, made.old), holes, "{already} before");
        assert_eq!(body.faces().get(made.old).unwrap().outer_loop(), outer);
        assert_eq!(loop_of(&body, made.out), hole);
        assert_eq!(body.loops().get(hole).unwrap().face(), made.old);
        assert!(body.faces().get(made.new).is_err());
        assert!(!faces_of_shell(&body, made.old).contains(&made.new));
        let after = counts(&body);
        assert_eq!(after[2], before[2] - 1);
        assert_eq!(genus(after), genus(before) + 1);
    }
}

/// Holes on `into` that have edges, mixed with lone ones.
#[test]
fn a_hole_with_edges_already_on_into_stays_in_front() {
    let mut body = Body::new(IdSource::new());
    let made = ring(&mut body, A, 2);
    let back = twin(&body, made.out);
    let lone = lone_hole(&mut body, back, 0);
    let long_hole = edge_hole(&mut body, back);
    let long = loop_of(&body, long_hole);
    let hole = body
        .kill_face_make_handle(made.out, made.old, None)
        .unwrap();
    assert_eq!(inner(&body, made.old), [lone, long, hole]);
    assert_eq!(genus(counts(&body)), 1);
}

// ================================================================ shells

#[test]
fn two_shells_of_one_body_do_not_join() {
    let mut body = Body::new(IdSource::new());
    let a = ring(&mut body, A, 1);
    let b = extra_shell(&mut body, 50.0);
    assert_eq!(counts(&body)[4], 2);
    for (halfedge, into) in [
        (a.out, b.old),
        (a.out, b.new),
        (b.out, a.old),
        (b.out, a.new),
    ] {
        let before = state(&body);
        let result = body.kill_face_make_handle(halfedge, into, None);
        assert_refused(&body, &before, result, TopologyError::DifferentShells);
    }
}

#[test]
fn into_the_killed_face_is_refused_with_the_body_as_it_was() {
    let (mut body, made) = seed(A);
    let before = state(&body);
    let result = body.kill_face_make_handle(made.out, made.new, None);
    assert_refused(&body, &before, result, TopologyError::SameFace);
    // Its other face is fine.
    assert!(body.kill_face_make_handle(made.out, made.old, None).is_ok());
}

// ================================================================ the connectivity rule at its edge

/// (a) The torus hole: its twin is on the old face.
#[test]
fn the_hole_of_a_torus_goes_back_to_a_face() {
    let mut body = Body::new(IdSource::new());
    let t = torus(&mut body, A);
    assert_eq!(counts(&body)[..5], [1, 1, 1, 2, 1]);
    assert_eq!(genus(counts(&body)), 1);
    let face = body.make_face_kill_handle(t.hole, None).unwrap();
    assert_eq!(face_of(&body, t.hole), face);
    assert_ne!(face, t.face);
    assert!(inner(&body, t.face).is_empty());
    assert_eq!(counts(&body)[..5], [1, 1, 2, 2, 1]);
    assert_eq!(genus(counts(&body)), 0);
}

/// (b) A disc inside a hole at genus 0: the new face and the disc touch only
/// each other, and the old face touches only the other disc.
#[test]
fn a_disc_inside_a_hole_would_split_the_shell_at_genus_zero() {
    let mut body = Body::new(IdSource::new());
    let hole = disc_in_hole(&mut body, A);
    let c = counts(&body);
    assert_eq!(c[..5], [2, 2, 3, 4, 1]);
    assert_eq!(genus(c), 0);
    let before = state(&body);
    let result = body.make_face_kill_handle(hole, None);
    assert_refused(&body, &before, result, TopologyError::ShellWouldSplit);
    assert_eq!(genus(counts(&body)), 0);
    // Nothing else is wrong with the call: the same one, in the same order of
    // checks, fails the same way with p-curves of the right count.
    let result = body.make_face_kill_handle(hole, Some(placeholder(1)));
    assert_refused(&body, &before, result, TopologyError::ShellWouldSplit);
}

/// (c) A spur-tree hole on a shell of genus 1. A rule by genus count would
/// accept it (the genus after is 0), and it is not allowed: both twins of
/// each edge are in the hole.
#[test]
fn a_spur_hole_on_a_shell_of_genus_one_is_refused_though_the_genus_allows_it() {
    let mut body = Body::new(IdSource::new());
    let t = torus(&mut body, A);
    let spur = edge_hole(&mut body, t.back);
    let c = counts(&body);
    assert_eq!(genus(c), 1, "the genus would allow one face more");
    // Torus V1 E1 F1 L2; two MEVs add V2 E2; KEMH takes E1 and adds L1.
    assert_eq!(c[..5], [3, 2, 1, 3, 1]);
    let before = state(&body);
    let result = body.make_face_kill_handle(spur, None);
    assert_refused(&body, &before, result, TopologyError::ShellWouldSplit);
    // The torus hole beside it is still fine.
    body.make_face_kill_handle(t.hole, None).unwrap();
    assert_eq!(genus(counts(&body)), 0);
}

/// (d) A hole of one edge whose twin is on another face, which joins the old
/// face by another edge: accepted, because the walk reaches the old face.
#[test]
fn a_hole_with_one_twin_on_another_face_is_accepted_if_that_face_reaches_the_old_one() {
    let (mut body, first) = seed(A);
    // A second closed edge, on the new face: a disc inside that face.
    let second = closed(&mut body, Corner::Before(first.out), A);
    let (disc, middle) = (face_of(&body, second), first.new);
    assert_ne!(face_of(&body, twin(&body, second)), first.old);
    assert_eq!(face_of(&body, twin(&body, second)), middle);
    assert_eq!(counts(&body)[..5], [1, 2, 3, 3, 1]);
    body.kill_face_make_handle(second, first.old, None).unwrap();
    assert!(body.faces().get(disc).is_err());
    assert_eq!(genus(counts(&body)), 1);
    // The hole's one edge has its twin on the middle face, which meets the
    // old face along the first closed edge.
    assert_eq!(face_of(&body, twin(&body, second)), middle);
    let made = body.make_face_kill_handle(second, None).unwrap();
    assert_eq!(face_of(&body, second), made);
    assert_eq!(counts(&body)[..5], [1, 2, 3, 3, 1]);
    assert_eq!(genus(counts(&body)), 0);
}

/// (e) A hole whose twins are all free: a sheet. A block with its top made a
/// hole of its bottom, and then its four sides removed. Nothing joins the
/// hole to the face, though the genus is 0.
#[test]
fn a_hole_whose_twins_are_all_free_is_refused() {
    let mut body = block([2.0, 3.0, 5.0], &world(), tol()).unwrap().body;
    let all: Vec<_> = body.faces().iter().map(|(h, _)| h).collect();
    let high = |f: Handle<Face>| {
        let h = named(&body, body.faces().get(f).unwrap().outer_loop());
        cycle(&body, h)
            .iter()
            .map(|&x| position(&body, x).z)
            .fold(f64::NEG_INFINITY, f64::max)
    };
    let low = |f: Handle<Face>| {
        let h = named(&body, body.faces().get(f).unwrap().outer_loop());
        cycle(&body, h)
            .iter()
            .map(|&x| position(&body, x).z)
            .fold(f64::INFINITY, f64::min)
    };
    let top: Vec<_> = all.iter().copied().filter(|&f| low(f) == 5.0).collect();
    let bottom: Vec<_> = all.iter().copied().filter(|&f| high(f) == 0.0).collect();
    assert_eq!((top.len(), bottom.len()), (1, 1));
    let (top, bottom) = (top[0], bottom[0]);
    let sides: Vec<_> = all
        .iter()
        .copied()
        .filter(|&f| f != top && f != bottom)
        .collect();
    assert_eq!(sides.len(), 4);
    let top_h = named(&body, body.faces().get(top).unwrap().outer_loop());
    body.kill_face_make_handle(top_h, bottom, None).unwrap();
    assert_eq!(genus(counts(&body)), 1);
    body.remove_faces(&sides).unwrap();
    let c = counts(&body);
    assert_eq!(c, [8, 8, 1, 2, 1, 2, 8, 8], "two squares, one face");
    assert_eq!(genus(c), 0);
    assert!(free_cycles(&body).iter().all(|c| c.len() == 4));
    assert!(is_free(&body, twin(&body, top_h)));
    let before = state(&body);
    let result = body.make_face_kill_handle(top_h, None);
    assert_refused(&body, &before, result, TopologyError::ShellWouldSplit);
}

/// The torus again, on a solid: the top of a block as a hole of its bottom
/// has twins on the four sides, which meet the bottom. Accepted.
#[test]
fn the_top_of_a_block_goes_back_to_a_face_from_a_hole_of_its_bottom() {
    let mut body = block([2.0, 3.0, 5.0], &world(), tol()).unwrap().body;
    let before = counts(&body);
    let faces: Vec<_> = body.faces().iter().map(|(h, _)| h).collect();
    let first = |f: Handle<Face>| named(&body, body.faces().get(f).unwrap().outer_loop());
    let (kill_h, into) = (first(faces[0]), faces[1]);
    body.kill_face_make_handle(kill_h, into, None).unwrap();
    let handle = counts(&body);
    assert_eq!(handle[2], before[2] - 1);
    assert_eq!(genus(handle), genus(before) + 1);
    body.make_face_kill_handle(kill_h, None).unwrap();
    assert_eq!(counts(&body), before);
}

// ================================================================ the genus walk

/// Genus 0 -> 1 -> 2 -> 1 -> 0 by two KFMRH then two MFKRH, one face of
/// three each time. V1 E2: F3 L3 G0, F2 L3 G1, F1 L3 G2, F2 L3 G1, F3 L3 G0.
#[test]
fn the_genus_goes_up_to_two_and_back_to_zero_without_going_below() {
    let (mut body, first) = seed(A);
    let before = twin(&body, first.out);
    let second = closed(&mut body, Corner::Before(before), A);
    let (rim1, rim2, old) = (first.out, second, first.old);
    let step = |body: &Body, faces: usize, g: i64| {
        let c = counts(body);
        assert_eq!(c[..5], [1, 2, faces, 3, 1], "genus {g}");
        assert_eq!(genus(c), g);
        assert!(g >= 0);
    };
    step(&body, 3, 0);
    body.kill_face_make_handle(rim1, old, None).unwrap();
    step(&body, 2, 1);
    body.kill_face_make_handle(rim2, old, None).unwrap();
    step(&body, 1, 2);
    assert_eq!(inner(&body, old).len(), 2);
    body.make_face_kill_handle(rim2, None).unwrap();
    step(&body, 2, 1);
    body.make_face_kill_handle(rim1, None).unwrap();
    step(&body, 3, 0);
    assert!(inner(&body, old).is_empty());
}

/// Down to genus 0, no further: the shell is one part, and a hole left on a
/// genus-0 shell is never one a face can come from.
#[test]
fn no_face_is_made_from_a_hole_of_a_shell_of_genus_zero() {
    let mut body = Body::new(IdSource::new());
    let hole = disc_in_hole(&mut body, A);
    for count in [None, Some(1)] {
        let before = state(&body);
        let result = body.make_face_kill_handle(hole, count.map(placeholder));
        assert_refused(&body, &before, result, TopologyError::ShellWouldSplit);
        assert_eq!(genus(counts(&body)), 0);
    }
}

// ================================================================ IDs

/// MFKRH makes one face and so needs one ID; KFMRH makes nothing.
#[test]
fn make_face_kill_handle_needs_one_id_and_kill_face_make_handle_none() {
    let mut body = Body::new(IdSource::new());
    let t = torus(&mut body, A);
    for (left, expected_used) in [(0_u64, None), (1, Some(1_u64)), (2, Some(1))] {
        let (mut loaded, source) = with_ids_left(&body, left);
        let hole = find_halfedge(&body, &loaded, t.hole);
        let start = last(&source);
        let before = state(&loaded);
        let result = loaded.make_face_kill_handle(hole, None);
        match expected_used {
            None => {
                assert_refused(&loaded, &before, result, TopologyError::IdsExhausted);
                assert_eq!(last(&source), start, "{left} left: no ID used");
            }
            Some(used) => {
                let face = result.unwrap();
                assert_eq!(last(&source), start + used, "{left} left");
                assert_eq!(face_of(&loaded, hole), face);
                assert_eq!(counts(&loaded)[..5], [1, 1, 2, 2, 1]);
            }
        }
    }

    let mut body = Body::new(IdSource::new());
    let made = ring(&mut body, A, 2);
    for left in [0_u64, 1] {
        let (mut loaded, source) = with_ids_left(&body, left);
        let out = find_halfedge(&body, &loaded, made.out);
        let old = find_face(&body, &loaded, made.old);
        let start = last(&source);
        assert!(loaded.kill_face_make_handle(out, old, None).is_ok());
        assert_eq!(last(&source), start, "{left} left: KFMRH uses none");
        assert_eq!(counts(&loaded)[..5], [2, 2, 1, 2, 1]);
    }
}

/// The other refusals come before the IDs are needed: with none left, a call
/// that fails for another reason fails for that reason.
#[test]
fn the_other_refusals_of_make_face_kill_handle_come_before_the_ids() {
    let w = World::new();
    let cases = [
        (make(w.stale.1, None), TopologyError::StaleHandle),
        (make(w.free.0, None), TopologyError::FreeHalfEdge),
        (make(w.torus.back, None), TopologyError::NotInnerLoop),
        (make(w.disc.0, BAD), TopologyError::WrongPcurveCount),
        (make(w.disc.0, None), TopologyError::ShellWouldSplit),
        (make(w.spur.1, None), TopologyError::ShellWouldSplit),
    ];
    for (op, error) in cases {
        let (mut loaded, source) = with_ids_left(&w.body, 0);
        let Op::Make { halfedge, count } = op else {
            unreachable!()
        };
        // A stale handle stays stale in the loaded body; the others are
        // found again by their IDs.
        let halfedge = if w.body.halfedges().get(halfedge).is_ok() {
            find_halfedge(&w.body, &loaded, halfedge)
        } else {
            halfedge
        };
        let (start, before) = (last(&source), state(&loaded));
        let result = loaded.make_face_kill_handle(halfedge, count.map(placeholder));
        assert_refused(&loaded, &before, result, error);
        assert_eq!(last(&source), start);
    }
}

// ================================================================ a refusal leaves no trace

/// After a refusal, the correct call on the same body gives the same body as
/// on a copy that was never refused, for both operators and every thickness of
/// loop.
#[test]
fn a_refusal_of_either_operator_leaves_the_next_call_unchanged() {
    for k in LENGTHS {
        let build = || {
            let mut body = Body::new(IdSource::new());
            let made = ring(&mut body, A, k);
            (body, made)
        };
        let (mut refused, made) = build();
        let before = state(&refused);
        let result = refused.kill_face_make_handle(made.out, made.old, Some(pcurves(k + 1)));
        assert_refused(&refused, &before, result, TopologyError::WrongPcurveCount);
        let got = refused
            .kill_face_make_handle(made.out, made.old, Some(pcurves(k)))
            .unwrap();
        let (mut fresh, made) = build();
        let expected = fresh
            .kill_face_make_handle(made.out, made.old, Some(pcurves(k)))
            .unwrap();
        assert_eq!(got, expected);
        assert_eq!(state(&refused), state(&fresh));

        // And MFKRH, now that the body has a hole.
        let before = state(&refused);
        let result = refused.make_face_kill_handle(made.out, Some(placeholder(k + 1)));
        assert_refused(&refused, &before, result, TopologyError::WrongPcurveCount);
        let got = refused
            .make_face_kill_handle(made.out, Some(placeholder(k)))
            .unwrap();
        let expected = fresh
            .make_face_kill_handle(made.out, Some(placeholder(k)))
            .unwrap();
        assert_eq!(got, expected);
        assert_eq!(state(&refused), state(&fresh));
    }
}

#[test]
fn not_inner_loop_says_inner_in_its_message() {
    let text = TopologyError::NotInnerLoop.to_string();
    assert!(text.contains("inner"), "{text}");
    assert!(!text.contains("hole"), "{text}");
}
