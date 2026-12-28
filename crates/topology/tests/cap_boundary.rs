//! Behaviour of `Body::cap_boundary` (B3 part 2), through the public API only.
//! Written before the code. It uses `remove_face` (part 1) to make boundaries.
//!
//! Counts are (V, E, F, L, S, B, Hl, Hf) as in `remove_face.rs`; every number
//! is worked out by hand, not read from the body. The properties:
//! cap after remove gives back the original record up to the new face and loop
//! IDs (face lists compared as sets), and remove after cap gives back the open
//! body, identical but for `last_id`, which is two further on.
//!
//! The refusals (a halfedge on a face, the count of p-curves, the IDs, a stale
//! handle) are in `cap_boundary_boundaries.rs`. Helpers are this file's own.

use geometry::{
    Curve, Curve2, Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Surface, Vector2,
    Vector3,
};
use numeric::Tolerance;
use rcad_topology::{
    Body, BodyRecord, Corner, EdgeGeometry, Face, FaceGeometry, HalfEdge, Handle, IdSource, Loop,
    LoopBoundary, StableId, Vertex,
};
use records::{Curve2Record, SurfaceRecord};
use std::collections::HashSet;
use std::sync::Arc;
use test_bodies::{MAX_MM, TestBody, block, cylinder, world};

fn tol() -> Tolerance {
    Tolerance::default()
}

// ---------------------------------------------------------------- bodies

const A: Point3 = Point3::new(0.0, 0.0, 0.0);

const B: Point3 = Point3::new(1.0, 0.0, 0.0);

const C: Point3 = Point3::new(1.0, 1.0, 0.0);

const D: Point3 = Point3::new(0.0, 1.0, 0.0);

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

struct Pillow {
    body: Body,
    /// The face on the new side of the closing edge, and the other one.
    new: Handle<Face>,
    old: Handle<Face>,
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
    Pillow { body, new, old }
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

// ---------------------------------------------------------------- geometry kept for a cap

/// A face's surface, sense and the p-curves of its outer loop from the
/// halfedge the loop names, as records: what to give `cap_boundary` to put the
/// same face back.
struct Capture {
    surface: SurfaceRecord,
    pcurves: Vec<Curve2Record>,
    sense: bool,
}

impl Capture {
    fn of(body: &Body, face: Handle<Face>) -> Self {
        let f = body.faces().get(face).unwrap();
        let pcurves = outer_cycle(body, face)
            .iter()
            .map(|&h| {
                let pcurve = body.halfedges().get(h).unwrap().pcurve().unwrap();
                Curve2Record::of(pcurve).unwrap()
            })
            .collect();
        Capture {
            surface: SurfaceRecord::of(f.surface()).unwrap(),
            pcurves,
            sense: f.same_sense(),
        }
    }

    fn geometry(&self) -> FaceGeometry {
        FaceGeometry {
            surface: self.surface.build(tol()).unwrap(),
            pcurves: self
                .pcurves
                .iter()
                .map(|r| r.build(tol()).unwrap())
                .collect(),
        }
    }
}

/// `after` with the new face and loop given the IDs of the old ones, and
/// every list in order of ID, with each shell's faces as a set. Two records
/// that differ only in which IDs a cap was given are equal after this.
fn restore_ids(
    mut after: BodyRecord,
    new: (StableId, StableId),
    old: (StableId, StableId),
) -> BodyRecord {
    let ((new_face, new_loop), (old_face, old_loop)) = (new, old);
    for h in &mut after.halfedges {
        if h.parent_loop == Some(new_loop) {
            h.parent_loop = Some(old_loop);
        }
    }
    for l in &mut after.loops {
        if l.id == new_loop {
            l.id = old_loop;
        }
        if l.face == new_face {
            l.face = old_face;
        }
    }
    for f in &mut after.faces {
        if f.id == new_face {
            f.id = old_face;
        }
        if f.outer == new_loop {
            f.outer = old_loop;
        }
    }
    for s in &mut after.shells {
        for f in &mut s.faces {
            if *f == new_face {
                *f = old_face;
            }
        }
    }
    sorted(after)
}

fn sorted(mut record: BodyRecord) -> BodyRecord {
    record.loops.sort_by_key(|l| l.id);
    record.faces.sort_by_key(|f| f.id);
    for shell in &mut record.shells {
        shell.faces.sort();
    }
    record
}

fn ids_of(body: &Body, face: Handle<Face>) -> (StableId, StableId) {
    let outer = body.faces().get(face).unwrap().outer_loop();
    (
        body.faces().id(face).unwrap(),
        body.loops().id(outer).unwrap(),
    )
}

/// Removes `face`, caps its boundary with the geometry it had, sets the sense
/// it had, and checks the record is the one it started with, once the new
/// face and loop are given the IDs of the old ones and each shell's faces are
/// taken as a set. Returns the new face.
fn remove_and_cap(body: &mut Body, face: Handle<Face>) -> Handle<Face> {
    let capture = Capture::of(body, face);
    let before = body.record().unwrap();
    let old = ids_of(body, face);
    let boundary = body.remove_face(face).unwrap();
    let new_face = body.cap_boundary(boundary, capture.geometry()).unwrap();
    body.set_face_sense(new_face, capture.sense).unwrap();
    let mut after = body.record().unwrap();
    // Two IDs were used: the loop's and the face's.
    let used = |r: &BodyRecord| r.last_id.map(StableId::get);
    assert_eq!(used(&after), used(&before).map(|n| n + 2));
    after.last_id = before.last_id;
    let new = ids_of(body, new_face);
    assert_eq!(restore_ids(after, new, old), sorted(before));
    new_face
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

// Inverse, cap after remove, on every face of a box that remove_face accepts.
#[test]
fn capping_puts_back_every_face_a_box_loses() {
    for side in SIDES {
        let mut body = small_block();
        let face = block_face(&body, side);
        let new_face = remove_and_cap(&mut body, face);
        assert_eq!(counts(&body), [8, 12, 6, 6, 1, 0, 24, 0], "{side:?}");
        assert_eq!(body.validate(tol()), Ok(()), "{side:?}");
        assert!(body.faces().get(new_face).is_ok());
    }
}

#[test]
fn capping_puts_back_the_cap_of_a_cylinder_and_the_face_of_a_pillow() {
    for which in 0..2 {
        let mut body = small_cylinder();
        let (_, top, bottom) = cylinder_faces(&body);
        remove_and_cap(&mut body, [top, bottom][which]);
        assert_eq!(counts(&body), [2, 3, 3, 3, 1, 0, 6, 0]);
        assert_eq!(body.validate(tol()), Ok(()));
    }
    for which in 0..2 {
        let mut p = pillow();
        remove_and_cap(&mut p.body, [p.new, p.old][which]);
        assert_eq!(counts(&p.body), [4, 4, 2, 2, 1, 0, 8, 0]);
    }
}

// The cap's sense is true, as for a new face from MVFS, whatever the removed
// face had; the caller sets it.
#[test]
fn a_cap_starts_with_sense_true_and_the_caller_sets_it() {
    let mut body = small_block();
    let top = block_face(&body, Side::Top);
    body.set_face_sense(top, false).unwrap();
    let capture = Capture::of(&body, top);
    assert!(!capture.sense);
    let boundary = body.remove_face(top).unwrap();
    let cap = body.cap_boundary(boundary, capture.geometry()).unwrap();
    assert!(body.faces().get(cap).unwrap().same_sense());
    body.set_face_sense(cap, false).unwrap();
    assert!(!body.faces().get(cap).unwrap().same_sense());
}

// Inverse, remove after cap: the open body comes back with the same record,
// but two IDs further on. Run on the tube too, where there are two cycles.
#[test]
fn removing_a_cap_again_gives_back_the_open_body() {
    let mut body = small_block();
    let (top, bottom) = (
        block_face(&body, Side::Top),
        block_face(&body, Side::Bottom),
    );
    body.remove_face(top).unwrap();
    let boundary = free_cycles(&body)[0][0];
    let open = body.record().unwrap();
    let open_snapshot = snapshot(&body);
    let cap = body.cap_boundary(boundary, placeholder(4)).unwrap();
    assert_eq!(counts(&body), [8, 12, 6, 6, 1, 0, 24, 0]);
    body.remove_face(cap).unwrap();
    // The snapshot lists live entities only, so the slots the cap used and
    // gave back do not show: it is identical, handles included.
    assert_eq!(snapshot(&body), open_snapshot);
    let mut again = body.record().unwrap();
    let used = |r: &BodyRecord| r.last_id.map(StableId::get);
    assert_eq!(used(&again), used(&open).map(|n| n + 2));
    again.last_id = open.last_id;
    assert_eq!(again, open);

    // The tube: cap one end, then the other.
    body.remove_face(bottom).unwrap();
    assert_eq!(counts(&body), [8, 12, 4, 4, 1, 2, 16, 8]);
    let cycles = free_cycles(&body);
    body.cap_boundary(cycles[0][0], placeholder(4)).unwrap();
    assert_eq!(counts(&body), [8, 12, 5, 5, 1, 1, 20, 4]);
    let cycles = free_cycles(&body);
    body.cap_boundary(cycles[0][0], placeholder(4)).unwrap();
    assert_eq!(counts(&body), [8, 12, 6, 6, 1, 0, 24, 0]);
}

// halfedge k gets pcurves[k], counting from `boundary` along `next`, and the
// new loop names `boundary`. Any halfedge of the cycle can be the start.
#[test]
fn the_kth_pcurve_goes_on_the_kth_halfedge_from_the_one_named() {
    for start in 0..4 {
        let mut body = small_block();
        let top = block_face(&body, Side::Top);
        body.remove_face(top).unwrap();
        let boundary = free_cycles(&body)[0][start];
        let order = cycle(&body, boundary);
        let cap = body.cap_boundary(boundary, placeholder(4)).unwrap();
        let face = body.faces().get(cap).unwrap();
        let bound = body.loops().get(face.outer_loop()).unwrap();
        assert_eq!(bound.boundary(), LoopBoundary::HalfEdges(boundary));
        for (k, &h) in order.iter().enumerate() {
            let halfedge = body.halfedges().get(h).unwrap();
            assert_eq!(halfedge.parent_loop(), Some(face.outer_loop()));
            let got = Curve2Record::of(halfedge.pcurve().unwrap());
            assert_eq!(got, Curve2Record::of(&*pcurve_at(k)), "start {start} k {k}");
            // next and prev are as they were.
            assert_eq!(order[(k + 1) % 4], halfedge.next());
        }
    }
}

// The new face: on the surface given, no holes, in the shell of the face
// beside the boundary, last in that shell.
#[test]
fn the_cap_is_a_face_without_holes_at_the_end_of_the_shell_beside_it() {
    let mut body = small_block();
    let top = block_face(&body, Side::Top);
    body.remove_face(top).unwrap();
    let boundary = free_cycles(&body)[0][0];
    let beside = face_of(&body, twin(&body, boundary));
    let shell = body.faces().get(beside).unwrap().shell();
    let geometry = placeholder(4);
    let wanted = SurfaceRecord::of(&*geometry.surface);
    let cap = body.cap_boundary(boundary, geometry).unwrap();
    let face = body.faces().get(cap).unwrap();
    assert!(face.inner_loops().is_empty());
    assert!(face.same_sense());
    assert_eq!(face.shell(), shell);
    assert_eq!(SurfaceRecord::of(face.surface()), wanted);
    assert_eq!(body.shells().get(shell).unwrap().faces().last(), Some(&cap));
    assert_eq!(body.shells().get(shell).unwrap().faces().len(), 6);
    assert_eq!(counts(&body), [8, 12, 6, 6, 1, 0, 24, 0]);
}

// Dynamic range: from the linear tolerance to the largest size, at the world
// placement and far away, the round trip is exact and validate() passes.
#[test]
fn removing_and_capping_is_exact_at_every_size_and_placement() {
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
        let mut body = block([size; 3], &placement, tol()).unwrap().body;
        let top = block_face(&body, Side::Top);
        remove_and_cap(&mut body, top);
        assert_eq!(counts(&body), [8, 12, 6, 6, 1, 0, 24, 0], "size {size}");
        assert_eq!(body.validate(tol()), Ok(()), "size {size}");
    }
}

// A face with a long loop: n = 1000 halfedges, built with MEV and one MEF.
#[test]
fn a_long_loop_can_be_removed_and_capped() {
    let (mut body, new, _) = polygon(1000);
    remove_and_cap(&mut body, new);
    assert_eq!(counts(&body), [1000, 1000, 2, 2, 1, 0, 2000, 0]);
}

// ================================================================ more checks on cap_boundary

/// Opens `body` by removing `face`, then caps the boundary with placeholder
/// geometry and removes the cap again: the record is what it was except for
/// `last_id`, which is two further on (a loop and a face), and the snapshot,
/// handles included, is the same.
fn cap_then_remove(body: &mut Body, face: Handle<Face>) {
    let boundary = body.remove_face(face).unwrap();
    let n = cycle(body, boundary).len();
    let open = body.record().unwrap();
    let open_snapshot = snapshot(body);
    let cap = body.cap_boundary(boundary, placeholder(n)).unwrap();
    body.remove_face(cap).unwrap();
    assert_eq!(snapshot(body), open_snapshot);
    let mut again = body.record().unwrap();
    let used = |r: &BodyRecord| r.last_id.map(StableId::get);
    assert_eq!(used(&again), used(&open).map(|k| k + 2));
    again.last_id = open.last_id;
    assert_eq!(again, open);
}

// Inverse, remove after cap, on every face a box, a cylinder and a pillow
// accept, and on the first face of the long loop.
#[test]
fn remove_after_cap_gives_back_the_open_body_on_every_accepted_face() {
    let mut done = 0;
    for side in SIDES {
        let mut body = small_block();
        let face = block_face(&body, side);
        cap_then_remove(&mut body, face);
        done += 1;
    }
    for which in [1, 2] {
        let mut body = small_cylinder();
        let all = cylinder_faces(&body);
        cap_then_remove(&mut body, [all.0, all.1, all.2][which]);
        done += 1;
    }
    for which in 0..2 {
        let mut p = pillow();
        cap_then_remove(&mut p.body, [p.new, p.old][which]);
        done += 1;
    }
    let (mut body, new, _) = polygon(1000);
    cap_then_remove(&mut body, new);
    done += 1;
    assert_eq!(done, 6 + 2 + 2 + 1);
}

// The cap on a tube and the cap of a body with two cycles: each cycle is capped
// from any of its halfedges, and the other cycle is untouched. Box oracle 2
// then the inverse in the other order.
#[test]
fn either_end_of_a_tube_can_be_capped_first() {
    for top_first in [true, false] {
        let mut body = small_block();
        let (top, bottom) = (
            block_face(&body, Side::Top),
            block_face(&body, Side::Bottom),
        );
        body.remove_face(top).unwrap();
        body.remove_face(bottom).unwrap();
        assert_eq!(counts(&body), [8, 12, 4, 4, 1, 2, 16, 8]);
        let cycles = free_cycles(&body);
        assert_eq!(cycles.len(), 2);
        let which = usize::from(!top_first);
        let other = cycles[1 - which].clone();
        body.cap_boundary(cycles[which][2], placeholder(4)).unwrap();
        assert_eq!(counts(&body), [8, 12, 5, 5, 1, 1, 20, 4]);
        assert_eq!(free_cycles(&body), vec![other.clone()]);
        body.cap_boundary(other[0], placeholder(4)).unwrap();
        assert_eq!(counts(&body), [8, 12, 6, 6, 1, 0, 24, 0]);
    }
}

// Dynamic range at world(): the boundary corners' z is the size exactly (the
// block runs from 0 to size), before and after the cap, and
// the cap round trip leaves validate() Ok at every size and placement.
#[test]
fn the_corners_of_the_boundary_are_at_the_size_exactly() {
    let t = tol().linear();
    for size in [t, 1.0, MAX_MM] {
        let mut body = checked(block([size; 3], &world(), tol()).unwrap());
        let top = block_face(&body, Side::Top);
        let capture = Capture::of(&body, top);
        let boundary = body.remove_face(top).unwrap();
        let corners: Vec<_> = cycle(&body, boundary)
            .iter()
            .map(|&h| position(&body, origin(&body, h)))
            .collect();
        assert_eq!(corners.len(), 4);
        assert!(corners.iter().all(|p| p.z == size), "size {size}");
        let cap = body.cap_boundary(boundary, capture.geometry()).unwrap();
        body.set_face_sense(cap, capture.sense).unwrap();
        assert_eq!(counts(&body), [8, 12, 6, 6, 1, 0, 24, 0], "size {size}");
        assert_eq!(body.validate(tol()), Ok(()), "size {size}");
    }
}
