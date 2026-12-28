//! Behavioural tests for the Euler operators. Every operation is followed by
//! `check`, which counts the Euler-Poincaré formula and walks every link. A
//! chain that makes handles uses `check_genus`, which takes the genus built.
//!
//! `check` also counts the cycles of free halfedges, found by walking them,
//! and the random chains include `remove_face` and `cap_boundary`.

use geometry::{
    Circle, Circle2, Curve, Curve2, Cylinder, Frame, Line, Line2, ParameterRange, Plane, Point2,
    Point3, Surface, Vector2, Vector3, Winding,
};
use numeric::Tolerance;
use rcad_topology::{
    Body, Corner, EdgeGeometry, Face, FaceGeometry, HalfEdge, Handle, IdSource, Loop, LoopBoundary,
    TopologyError, Vertex,
};
use std::collections::HashSet;
use std::f64::consts::TAU;
use std::sync::Arc;

const A: Point3 = Point3::new(0.0, 0.0, 0.0);
const B: Point3 = Point3::new(1.0, 0.0, 0.0);
const C: Point3 = Point3::new(1.0, 1.0, 0.0);
const D: Point3 = Point3::new(2.0, 0.0, 0.0);

fn frame() -> Frame {
    let (z, x) = (Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0));
    Frame::new(A, z, x, Tolerance::default()).unwrap()
}

fn plane() -> Arc<dyn Surface + Send + Sync> {
    let side = ParameterRange::new(-100.0, 100.0).unwrap();
    Arc::new(Plane::new(frame(), side, side, Tolerance::default()).unwrap())
}

/// A straight edge in the plane `z = 0`, with the same p-curve on both sides.
fn segment(from: Point3, to: Point3) -> EdgeGeometry {
    let line = Line::between(from, to, Tolerance::default()).unwrap();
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

/// A body with one face, bounded by a lone vertex at `A`.
fn seed() -> (Body, Handle<Loop>) {
    let mut body = Body::new(IdSource::new());
    let outer = body.make_vertex_face_shell(A, plane()).unwrap();
    check(&body);
    (body, outer)
}

fn add(body: &mut Body, corner: Corner, from: Point3, to: Point3) -> Handle<HalfEdge> {
    add_genus(body, corner, from, to, 0)
}

/// `add` in a body of genus `genus`.
fn add_genus(
    body: &mut Body,
    corner: Corner,
    from: Point3,
    to: Point3,
    genus: i64,
) -> Handle<HalfEdge> {
    let made = body
        .make_edge_vertex(corner, to, segment(from, to))
        .unwrap();
    check_genus(body, genus);
    made
}

fn twin(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<HalfEdge> {
    body.halfedges().get(halfedge).unwrap().twin()
}

fn origin(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<Vertex> {
    body.halfedges().get(halfedge).unwrap().origin()
}

/// The halfedges from `first` round its loop, following `next`.
fn cycle(body: &Body, first: Handle<HalfEdge>) -> Vec<Handle<HalfEdge>> {
    let mut cycle = vec![first];
    loop {
        let next = body.halfedges().get(cycle[cycle.len() - 1]).unwrap().next();
        if next == first {
            return cycle;
        }
        assert!(cycle.len() < body.halfedges().len(), "loop does not close");
        cycle.push(next);
    }
}

/// Every cycle of free halfedges, each walked along `next` from its first
/// halfedge in storage order. Checks as it goes that every halfedge of a
/// cycle is free, that its twin is on a face, and that no two free halfedges
/// start at one vertex.
fn free_cycles(body: &Body) -> Vec<Vec<Handle<HalfEdge>>> {
    let free = |h: Handle<HalfEdge>| body.halfedges().get(h).unwrap().parent_loop().is_none();
    let mut seen = HashSet::new();
    let mut starts = HashSet::new();
    let mut cycles = Vec::new();
    for (handle, _) in body.halfedges().iter() {
        if !free(handle) || seen.contains(&handle) {
            continue;
        }
        let one = cycle(body, handle);
        for &h in &one {
            assert!(free(h), "a free cycle runs onto a face");
            assert!(!free(twin(body, h)), "the twin of a free halfedge is free");
            assert!(seen.insert(h));
            assert!(
                starts.insert(origin(body, h)),
                "two free halfedges at a vertex"
            );
        }
        cycles.push(one);
    }
    cycles
}

/// `check_genus` for a body with no handle: G = 0.
fn check(body: &Body) {
    check_genus(body, 0);
}

/// V - E + F + B - (L - F) - 2(S - G) = 0, where G is `genus`, the number of
/// handles the sequence has made and not taken back, summed over the shells,
/// and B is the number of free cycles, counted by walking them, and every link
/// agreeing with the one that should point back.
fn check_genus(body: &Body, genus: i64) {
    assert_eq!(body.validate_structure(Tolerance::default()), Ok(()));
    let count = |n: usize| i64::try_from(n).unwrap();
    let (v, e) = (count(body.vertices().len()), count(body.edges().len()));
    let (l, f) = (count(body.loops().len()), count(body.faces().len()));
    let s = count(body.shells().len());
    let cycles = free_cycles(body);
    let b = count(cycles.len());
    assert_eq!(
        v - e + f + b - (l - f) - 2 * (s - genus),
        0,
        "V{v} E{e} F{f} B{b} L{l} S{s} G{genus}"
    );
    assert_eq!(body.halfedges().len(), 2 * body.edges().len());

    for (handle, shell) in body.shells().iter() {
        for &face in shell.faces() {
            assert_eq!(body.faces().get(face).unwrap().shell(), handle);
        }
    }
    let mut reached = HashSet::new();
    for (handle, face) in body.faces().iter() {
        let shell = body.shells().get(face.shell()).unwrap();
        assert!(shell.faces().contains(&handle));
        for &bound in face.inner_loops().iter().chain([&face.outer_loop()]) {
            let bound_loop = body.loops().get(bound).unwrap();
            assert_eq!(bound_loop.face(), handle);
            match bound_loop.boundary() {
                LoopBoundary::Vertex(vertex) => {
                    assert_eq!(body.vertices().get(vertex).unwrap().outgoing(), None);
                }
                LoopBoundary::HalfEdges(first) => {
                    for halfedge in cycle(body, first) {
                        let parent = body.halfedges().get(halfedge).unwrap().parent_loop();
                        assert_eq!(parent, Some(bound));
                        assert!(reached.insert(halfedge), "in two loops");
                    }
                }
            }
        }
    }
    let free: usize = cycles.iter().map(Vec::len).sum();
    assert_eq!(
        reached.len() + free,
        body.halfedges().len(),
        "unreachable halfedge"
    );

    for (handle, halfedge) in body.halfedges().iter() {
        let get = |h| body.halfedges().get(h).unwrap();
        assert_ne!(halfedge.twin(), handle);
        assert_eq!(get(halfedge.twin()).twin(), handle);
        assert_eq!(get(halfedge.twin()).edge(), halfedge.edge());
        assert_eq!(get(halfedge.next()).prev(), handle);
        assert_eq!(get(halfedge.prev()).next(), handle);
        // This one ends where the next one starts.
        assert_eq!(get(halfedge.next()).origin(), get(halfedge.twin()).origin());
        assert!(
            body.vertices()
                .get(halfedge.origin())
                .unwrap()
                .outgoing()
                .is_some()
        );
    }
    for (handle, edge) in body.edges().iter() {
        let along = body.halfedges().get(edge.halfedge()).unwrap();
        assert_eq!(along.edge(), handle);
        let start = body.vertices().get(along.origin()).unwrap().position();
        let end = body
            .vertices()
            .get(origin(body, along.twin()))
            .unwrap()
            .position();
        let curve = edge.curve();
        let gap = |u, p: Point3| (curve.evaluate(u).unwrap() - p).length();
        assert!(gap(curve.domain().start(), start) < 1e-9, "curve start");
        assert!(gap(curve.domain().end(), end) < 1e-9, "curve end");
    }
    for (handle, vertex) in body.vertices().iter() {
        if let Some(outgoing) = vertex.outgoing() {
            assert_eq!(origin(body, outgoing), handle);
        }
    }
}

/// Everything about a body that an operator and its inverse must restore.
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
        let links = (f.shell(), f.outer_loop(), f.inner_loops());
        all.push(format!("{h:?} {:?} {links:?}", body.faces().id(h)));
    }
    for (h, s) in body.shells().iter() {
        all.push(format!("{h:?} {:?} {:?}", body.shells().id(h), s.faces()));
    }
    all
}

#[test]
fn first_operator_makes_one_face_around_a_lone_vertex() {
    let (body, outer) = seed();
    let LoopBoundary::Vertex(vertex) = body.loops().get(outer).unwrap().boundary() else {
        panic!("loop has edges");
    };
    assert_eq!(body.vertices().get(vertex).unwrap().position(), A);
    let face = body.loops().get(outer).unwrap().face();
    let face = body.faces().get(face).unwrap();
    assert_eq!(face.outer_loop(), outer);
    assert!(face.inner_loops().is_empty());
    assert_eq!(face.surface().evaluate(0.0, 0.0), Ok(A));
    assert_eq!(body.shells().get(face.shell()).unwrap().faces().len(), 1);
}

#[test]
fn a_body_can_hold_several_shells() {
    let (mut body, first) = seed();
    let second = body.make_vertex_face_shell(D, plane()).unwrap();
    check(&body);
    assert_ne!(first, second);
    assert_eq!(body.shells().len(), 2);
    body.kill_vertex_face_shell(first).unwrap();
    check(&body);
    assert!(body.loops().get(second).is_ok());
}

#[test]
fn first_edge_replaces_the_lone_vertex() {
    let (mut body, outer) = seed();
    let ab = add(&mut body, Corner::LoneVertex(outer), A, B);
    let ba = twin(&body, ab);
    assert_eq!(cycle(&body, ab), [ab, ba]);
    let boundary = body.loops().get(outer).unwrap().boundary();
    assert_eq!(boundary, LoopBoundary::HalfEdges(ab));
    let end = body.vertices().get(origin(&body, ba)).unwrap();
    assert_eq!(end.position(), B);
    // The returned halfedge is the one the curve runs along.
    let edge = body.halfedges().get(ab).unwrap().edge();
    assert_eq!(body.edges().get(edge).unwrap().halfedge(), ab);
}

// B has two corners once it has two edges. Which one an edge goes into decides
// the order of the loop, and later which side of it a face is split on.
#[test]
fn edge_goes_into_the_corner_before_the_given_halfedge() {
    for into_first_corner in [true, false] {
        let (mut body, outer) = seed();
        let ab = add(&mut body, Corner::LoneVertex(outer), A, B);
        let ba = twin(&body, ab);
        let bd = add(&mut body, Corner::Before(ba), B, D);
        let db = twin(&body, bd);
        assert_eq!(cycle(&body, ab), [ab, bd, db, ba]);

        let before = if into_first_corner { bd } else { ba };
        let bc = add(&mut body, Corner::Before(before), B, C);
        let cb = twin(&body, bc);
        let expected = if into_first_corner {
            [ab, bc, cb, bd, db, ba]
        } else {
            [ab, bd, db, bc, cb, ba]
        };
        assert_eq!(cycle(&body, ab), expected);
    }
}

// Both sides lie on one face, a turn apart in its parameter space.
#[test]
fn each_side_of_an_edge_keeps_its_own_pcurve() {
    let t = Tolerance::default();
    let height = ParameterRange::new(0.0, 3.0).unwrap();
    let cylinder = Cylinder::new(frame(), 1.0, ParameterRange::FULL_TURN, height, t).unwrap();
    let (bottom, top) = (Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 3.0));
    let side = |u| {
        let up = Vector2::new(0.0, 1.0);
        Arc::new(Line2::new(Point2::new(u, 0.0), up, height).unwrap())
    };
    let mut body = Body::new(IdSource::new());
    let outer = body
        .make_vertex_face_shell(bottom, Arc::new(cylinder))
        .unwrap();
    let seam = EdgeGeometry {
        curve: Arc::new(Line::between(bottom, top, t).unwrap()),
        along: side(TAU),
        against: side(0.0),
    };
    let up = body
        .make_edge_vertex(Corner::LoneVertex(outer), top, seam)
        .unwrap();
    check(&body);
    for (halfedge, u) in [(up, TAU), (twin(&body, up), 0.0)] {
        let pcurve = body.halfedges().get(halfedge).unwrap().pcurve().unwrap();
        assert_eq!(pcurve.evaluate(1.0), Ok(Point2::new(u, 1.0)));
    }
}

#[test]
fn killing_undoes_making_exactly() {
    let (mut body, outer) = seed();
    let lone = snapshot(&body);
    let ab = add(&mut body, Corner::LoneVertex(outer), A, B);
    body.kill_edge_vertex(ab).unwrap();
    check(&body);
    assert_eq!(snapshot(&body), lone);

    let ab = add(&mut body, Corner::LoneVertex(outer), A, B);
    let ba = twin(&body, ab);
    let bd = add(&mut body, Corner::Before(ba), B, D);
    let path = snapshot(&body);
    for corner in [ab, ba, bd, twin(&body, bd)] {
        let from = body
            .vertices()
            .get(origin(&body, corner))
            .unwrap()
            .position();
        let made = add(&mut body, Corner::Before(corner), from, C + (C - D));
        body.kill_edge_vertex(made).unwrap();
        check(&body);
        assert_eq!(snapshot(&body), path, "{corner:?}");
    }
}

#[test]
fn the_vertex_killed_is_the_one_the_halfedge_points_to() {
    for kill_b in [true, false] {
        let (mut body, outer) = seed();
        let ab = add(&mut body, Corner::LoneVertex(outer), A, B);
        let ba = twin(&body, ab);
        let (a, b) = (origin(&body, ab), origin(&body, ba));
        let (halfedge, kept, gone) = if kill_b { (ab, a, b) } else { (ba, b, a) };
        body.kill_edge_vertex(halfedge).unwrap();
        check(&body);
        let boundary = body.loops().get(outer).unwrap().boundary();
        assert_eq!(boundary, LoopBoundary::Vertex(kept));
        let stale = body.vertices().get(gone).map(|_| ());
        assert_eq!(stale, Err(TopologyError::StaleHandle));
    }
}

// The loop and the kept vertex both refer to the halfedge being removed.
#[test]
fn links_to_a_killed_halfedge_move_to_a_live_one() {
    let (mut body, outer) = seed();
    let ab = add(&mut body, Corner::LoneVertex(outer), A, B);
    let ba = twin(&body, ab);
    let bd = add(&mut body, Corner::Before(ba), B, D);
    let boundary = body.loops().get(outer).unwrap().boundary();
    assert_eq!(boundary, LoopBoundary::HalfEdges(ab));
    let b = origin(&body, ba);
    assert_eq!(body.vertices().get(b).unwrap().outgoing(), Some(ba));
    // Takes away A, and with it both halfedges above.
    body.kill_edge_vertex(ba).unwrap();
    check(&body);
    assert_eq!(cycle(&body, bd), [bd, twin(&body, bd)]);
    assert_eq!(body.vertices().get(b).unwrap().outgoing(), Some(bd));
}

/// Expects `result` to be `error` and the body to be as it was.
fn assert_refused<T: std::fmt::Debug>(
    body: &Body,
    before: &[String],
    result: Result<T, TopologyError>,
    error: TopologyError,
) {
    assert_eq!(result.map(|_| ()), Err(error));
    assert_eq!(snapshot(body), before);
}

#[test]
fn operators_refuse_what_they_cannot_do_and_change_nothing() {
    let (mut body, outer) = seed();
    let ab = add(&mut body, Corner::LoneVertex(outer), A, B);
    let ba = twin(&body, ab);
    let bd = add(&mut body, Corner::Before(ba), B, D);
    let db = twin(&body, bd);
    let before = snapshot(&body);

    let again = body.make_edge_vertex(Corner::LoneVertex(outer), C, segment(A, C));
    assert_refused(&body, &before, again, TopologyError::LoopHasEdges);
    // Both of these point to B, which has another edge.
    for halfedge in [ab, db] {
        let killed = body.kill_edge_vertex(halfedge);
        assert_refused(&body, &before, killed, TopologyError::VertexHasOtherEdges);
    }
    let killed = body.kill_vertex_face_shell(outer);
    assert_refused(&body, &before, killed, TopologyError::LoopHasEdges);
}

#[test]
fn stale_handles_are_refused() {
    let (mut body, outer) = seed();
    let ab = add(&mut body, Corner::LoneVertex(outer), A, B);
    body.kill_edge_vertex(ab).unwrap();
    let before = snapshot(&body);
    let stale = TopologyError::StaleHandle;
    let killed = body.kill_edge_vertex(ab);
    assert_refused(&body, &before, killed, stale);
    let made = body.make_edge_vertex(Corner::Before(ab), C, segment(A, C));
    assert_refused(&body, &before, made, stale);

    body.kill_vertex_face_shell(outer).unwrap();
    check(&body);
    assert!(snapshot(&body).is_empty());
    let killed = body.kill_vertex_face_shell(outer);
    assert_refused(&body, &[], killed, stale);
    let made = body.make_edge_vertex(Corner::LoneVertex(outer), C, segment(A, C));
    assert_refused(&body, &[], made, stale);
}

// Random trees, grown and pruned, then taken back to nothing. Fixed seeds, so
// that a failure repeats.
#[test]
fn random_sequences_keep_every_invariant() {
    for seed_value in 1..=20_u64 {
        let mut state = seed_value;
        // Linear congruential generator; its high bits are the usable ones.
        let mut random = |below: usize| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            usize::try_from(state >> 33).unwrap() % below
        };
        let (mut body, outer) = seed();
        let mut made = 0.0;
        for _ in 0..60 {
            let halfedges: Vec<_> = body.halfedges().iter().map(|(h, _)| h).collect();
            if halfedges.is_empty() {
                made += 1.0;
                let LoopBoundary::Vertex(v) = body.loops().get(outer).unwrap().boundary() else {
                    panic!("no halfedges, but the loop has some");
                };
                let from = body.vertices().get(v).unwrap().position();
                add(
                    &mut body,
                    Corner::LoneVertex(outer),
                    from,
                    Point3::new(made, 50.0, 0.0),
                );
                continue;
            }
            let halfedge = halfedges[random(halfedges.len())];
            if random(3) > 0 {
                made += 1.0;
                let from = body
                    .vertices()
                    .get(origin(&body, halfedge))
                    .unwrap()
                    .position();
                let to = Point3::new(made, 50.0, 0.0);
                add(&mut body, Corner::Before(halfedge), from, to);
            } else {
                let end = body.halfedges().get(halfedge).unwrap().next();
                let dangling = end == twin(&body, halfedge);
                assert_eq!(body.kill_edge_vertex(halfedge).is_ok(), dangling);
                check(&body);
            }
        }
        let leaf = |body: &Body| {
            let mut all = body.halfedges().iter();
            all.find(|(_, h)| h.next() == h.twin()).map(|(h, _)| h)
        };
        while let Some(halfedge) = leaf(&body) {
            body.kill_edge_vertex(halfedge).unwrap();
            check(&body);
        }
        body.kill_vertex_face_shell(outer).unwrap();
        assert!(snapshot(&body).is_empty());
    }
}

// Operators that split and join loops and faces.

/// `check_fans_genus` for a body with no handle.
fn check_fans(body: &Body) {
    check_fans_genus(body, 0);
}

/// `check_genus`, and that the edges round each vertex form a single fan.
fn check_fans_genus(body: &Body, genus: i64) {
    check_genus(body, genus);
    for (handle, vertex) in body.vertices().iter() {
        let Some(first) = vertex.outgoing() else {
            continue;
        };
        let mut fan = HashSet::new();
        let mut at = first;
        while fan.insert(at) {
            at = body.halfedges().get(twin(body, at)).unwrap().next();
        }
        assert_eq!(at, first);
        let outgoing = body
            .halfedges()
            .iter()
            .filter(|(_, h)| h.origin() == handle);
        assert_eq!(fan.len(), outgoing.count(), "edges in separate fans");
    }
}

/// A snapshot that ignores which of its halfedges a loop or vertex names, and
/// includes where each p-curve starts.
fn shape(body: &Body) -> Vec<String> {
    let mut all = Vec::new();
    for (h, v) in body.vertices().iter() {
        let (id, lone) = (body.vertices().id(h), v.outgoing().is_none());
        all.push(format!("{h:?} {id:?} {:?} {lone}", v.position()));
    }
    for (h, e) in body.halfedges().iter() {
        let links = (e.origin(), e.twin(), e.next(), e.prev(), e.edge());
        let start = pcurve_start(body, h);
        let id = body.halfedges().id(h);
        all.push(format!(
            "{h:?} {id:?} {links:?} {:?} {start:?}",
            e.parent_loop()
        ));
    }
    for (h, e) in body.edges().iter() {
        all.push(format!("{h:?} {:?} {:?}", body.edges().id(h), e.halfedge()));
    }
    for (h, l) in body.loops().iter() {
        let lone = match l.boundary() {
            LoopBoundary::Vertex(vertex) => Some(vertex),
            LoopBoundary::HalfEdges(_) => None,
        };
        all.push(format!(
            "{h:?} {:?} {:?} {lone:?}",
            body.loops().id(h),
            l.face()
        ));
    }
    for (h, f) in body.faces().iter() {
        let links = (f.shell(), f.outer_loop(), f.inner_loops());
        all.push(format!("{h:?} {:?} {links:?}", body.faces().id(h)));
    }
    for (h, s) in body.shells().iter() {
        all.push(format!("{h:?} {:?} {:?}", body.shells().id(h), s.faces()));
    }
    all
}

fn pcurve_start(body: &Body, halfedge: Handle<HalfEdge>) -> Point2 {
    let pcurve = body.halfedges().get(halfedge).unwrap().pcurve().unwrap();
    pcurve.evaluate(pcurve.domain().start()).unwrap()
}

/// A circle of radius 1 in the plane `z = 0`, starting and ending at `point`.
fn circle(point: Point3) -> EdgeGeometry {
    let t = Tolerance::default();
    let (z, x) = (Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0));
    let frame = Frame::new(point - x, z, x, t).unwrap();
    let turn = ParameterRange::FULL_TURN;
    let centre = Point2::new(point.x - 1.0, point.y);
    let start = Vector2::new(1.0, 0.0);
    let pcurve = Arc::new(Circle2::new(centre, start, Winding::CounterClockwise, turn).unwrap());
    EdgeGeometry {
        curve: Arc::new(Circle::new(frame, 1.0, turn, t).unwrap()),
        along: pcurve.clone(),
        against: pcurve,
    }
}

fn corner_vertex(body: &Body, corner: Corner) -> Handle<Vertex> {
    match corner {
        Corner::Before(halfedge) => origin(body, halfedge),
        Corner::LoneVertex(bound) => match body.loops().get(bound).unwrap().boundary() {
            LoopBoundary::Vertex(vertex) => vertex,
            LoopBoundary::HalfEdges(_) => panic!("loop has edges"),
        },
    }
}

/// Geometry for an edge between two corners: a circle if they are at one
/// vertex, otherwise straight.
fn between(body: &Body, from: Corner, to: Corner) -> EdgeGeometry {
    let [from, to] = [from, to].map(|corner| corner_vertex(body, corner));
    let position = |v| body.vertices().get(v).unwrap().position();
    if from == to {
        circle(position(from))
    } else {
        segment(position(from), position(to))
    }
}

/// Splits a face in two on the same surface.
fn split(body: &mut Body, from: Corner, to: Corner) -> Handle<HalfEdge> {
    let geometry = between(body, from, to);
    let made = body.make_edge_face(from, to, geometry, None).unwrap();
    check_fans(body);
    made
}

fn loop_of(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<Loop> {
    body.halfedges()
        .get(halfedge)
        .unwrap()
        .parent_loop()
        .unwrap()
}

fn face_of(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<Face> {
    body.loops().get(loop_of(body, halfedge)).unwrap().face()
}

/// The path A, B, C in one face: its loop, and the halfedges AB and BC.
fn path() -> (Body, Handle<Loop>, Handle<HalfEdge>, Handle<HalfEdge>) {
    let (mut body, outer) = seed();
    let ab = add(&mut body, Corner::LoneVertex(outer), A, B);
    let before = Corner::Before(twin(&body, ab));
    let bc = add(&mut body, before, B, C);
    (body, outer, ab, bc)
}

// The returned halfedge is always on the new face, so the order of the corners
// decides which side of the edge that is.
#[test]
fn splitting_a_face_puts_the_returned_halfedge_on_the_new_one() {
    for from_a in [true, false] {
        let (mut body, outer, ab, bc) = path();
        let (ba, cb) = (twin(&body, ab), twin(&body, bc));
        let old = face_of(&body, ab);
        let (at_a, at_c) = (Corner::Before(ab), Corner::Before(cb));
        let (from, to) = if from_a { (at_a, at_c) } else { (at_c, at_a) };
        let made = split(&mut body, from, to);
        let back = twin(&body, made);

        let (new_side, old_side) = if from_a {
            ([made, cb, ba], [back, ab, bc])
        } else {
            ([made, ab, bc], [back, cb, ba])
        };
        assert_eq!(cycle(&body, made), new_side);
        assert_eq!(cycle(&body, back), old_side);
        assert_eq!(loop_of(&body, back), outer);
        assert_eq!(face_of(&body, back), old);
        let new = body.faces().get(face_of(&body, made)).unwrap();
        assert_eq!(new.outer_loop(), loop_of(&body, made));
        assert!(new.inner_loops().is_empty());
        assert_eq!(new.surface().evaluate(0.0, 0.0), Ok(A));
        assert_eq!(body.shells().len(), 1);
        let edge = body.halfedges().get(made).unwrap().edge();
        assert_eq!(body.edges().get(edge).unwrap().halfedge(), made);
    }
}

// As for the rim of a cylinder.
#[test]
fn closed_edge_on_a_lone_vertex_splits_its_face() {
    let (mut body, outer) = seed();
    let lone = snapshot(&body);
    let corner = Corner::LoneVertex(outer);
    let rim = split(&mut body, corner, corner);
    let back = twin(&body, rim);
    assert_eq!(cycle(&body, rim), [rim]);
    assert_eq!(cycle(&body, back), [back]);
    assert_eq!(loop_of(&body, back), outer);
    assert_ne!(face_of(&body, rim), face_of(&body, back));
    body.kill_edge_face(rim, None).unwrap();
    check_fans(&body);
    assert_eq!(snapshot(&body), lone);
}

#[test]
fn closed_edge_at_a_corner_bounds_the_new_face_alone() {
    let (mut body, outer, ab, bc) = path();
    let (ba, cb) = (twin(&body, ab), twin(&body, bc));
    let made = split(&mut body, Corner::Before(bc), Corner::Before(bc));
    let back = twin(&body, made);
    assert_eq!(cycle(&body, made), [made]);
    assert_eq!(cycle(&body, back), [back, bc, cb, ba, ab]);
    assert_eq!(loop_of(&body, back), outer);
}

#[test]
fn killing_a_face_undoes_making_it() {
    let (mut body, _, ab, bc) = path();
    let before = shape(&body);
    let corners = [ab, bc, twin(&body, ab), twin(&body, bc)].map(Corner::Before);
    for from in corners {
        for to in corners {
            // Two corners of B are at one vertex, and get a circle.
            let made = split(&mut body, from, to);
            body.kill_edge_face(made, None).unwrap();
            check_fans(&body);
            assert_eq!(shape(&body), before, "{from:?} {to:?}");
        }
    }
}

// Killing from the other side keeps the new face and removes the old one.
#[test]
fn the_face_killed_is_the_one_the_halfedge_is_on() {
    let (mut body, outer) = seed();
    let corner = Corner::LoneVertex(outer);
    let rim = split(&mut body, corner, corner);
    let spoke = add(&mut body, Corner::Before(rim), A, B);
    let (back, kept) = (twin(&body, rim), loop_of(&body, rim));
    body.kill_edge_face(back, None).unwrap();
    check_fans(&body);
    assert_eq!(
        body.loops().get(outer).map(|_| ()),
        Err(TopologyError::StaleHandle)
    );
    assert_eq!(loop_of(&body, spoke), kept);
    assert_eq!(cycle(&body, spoke), [spoke, twin(&body, spoke)]);
}

// Halfedges that change face need p-curves on its surface, in loop order from
// the halfedge that was made or killed.
#[test]
fn halfedges_moved_to_another_surface_get_new_pcurves() {
    let marker = |u: f64| -> Arc<dyn Curve2 + Send + Sync> {
        let side = ParameterRange::new(0.0, 1.0).unwrap();
        Arc::new(Line2::new(Point2::new(u, 0.0), Vector2::new(1.0, 0.0), side).unwrap())
    };
    let z = Vector3::new(0.0, 0.0, 1.0);
    let tilted = Frame::new(A, Vector3::new(0.0, 1.0, 0.0), z, Tolerance::default()).unwrap();
    let side = ParameterRange::new(0.0, 9.0).unwrap();
    let surface = Arc::new(Plane::new(tilted, side, side, Tolerance::default()).unwrap());
    let geometry = |count: u8| {
        Some(FaceGeometry {
            surface: surface.clone(),
            pcurves: (0..count).map(|i| marker(10.0 + f64::from(i))).collect(),
        })
    };

    let (mut body, _, ab, bc) = path();
    let (ba, cb) = (twin(&body, ab), twin(&body, bc));
    let before = shape(&body);
    let (from, to) = (Corner::Before(ab), Corner::Before(cb));
    for count in [1, 3] {
        let made = body.make_edge_face(from, to, segment(A, C), geometry(count));
        assert_eq!(made, Err(TopologyError::WrongPcurveCount));
        assert_eq!(shape(&body), before);
    }
    let made = body
        .make_edge_face(from, to, segment(A, C), geometry(2))
        .unwrap();
    check_fans(&body);
    assert_eq!(pcurve_start(&body, cb), Point2::new(10.0, 0.0));
    assert_eq!(pcurve_start(&body, ba), Point2::new(11.0, 0.0));
    assert_eq!(pcurve_start(&body, ab), Point2::new(0.0, 0.0));
    let on = |body: &Body, h| {
        let face = body.faces().get(face_of(body, h)).unwrap();
        face.surface().evaluate(1.0, 0.0).unwrap()
    };
    assert_eq!(on(&body, made), A + z);
    assert_eq!(on(&body, ab), B);

    let split = shape(&body);
    for count in [1_u8, 3] {
        let pcurves = (0..count).map(|_| marker(0.0)).collect();
        let killed = body.kill_edge_face(made, Some(pcurves));
        assert_eq!(killed, Err(TopologyError::WrongPcurveCount));
        assert_eq!(shape(&body), split);
    }
    // What CB and BA had to begin with.
    let originals = vec![segment(B, C).against, segment(A, B).against];
    body.kill_edge_face(made, Some(originals)).unwrap();
    check_fans(&body);
    assert_eq!(shape(&body), before);
}

#[test]
fn face_operators_refuse_what_they_cannot_do_and_change_nothing() {
    let (mut body, outer, ab, bc) = path();
    let (ba, cb) = (twin(&body, ab), twin(&body, bc));
    let before = snapshot(&body);
    for halfedge in [ab, ba, bc, cb] {
        let killed = body.kill_edge_face(halfedge, None);
        assert_refused(&body, &before, killed, TopologyError::EdgeInsideLoop);
    }

    split(&mut body, Corner::Before(ab), Corner::Before(cb));
    let before = snapshot(&body);
    // Both start at B, on either side of the new edge.
    let (one_side, other_side) = (Corner::Before(bc), Corner::Before(ba));
    for (from, to) in [(one_side, other_side), (other_side, one_side)] {
        let made = body.make_edge_face(from, to, circle(B), None);
        assert_refused(&body, &before, made, TopologyError::CornersInDifferentLoops);
    }
    let lone = Corner::LoneVertex(outer);
    for (from, to) in [(lone, one_side), (one_side, lone), (lone, lone)] {
        let made = body.make_edge_face(from, to, circle(B), None);
        assert_refused(&body, &before, made, TopologyError::LoopHasEdges);
    }
}

#[test]
fn face_operators_refuse_stale_handles() {
    let (mut body, _, ab, bc) = path();
    body.kill_edge_vertex(bc).unwrap();
    let before = snapshot(&body);
    let (gone, live) = (Corner::Before(bc), Corner::Before(ab));
    let stale = TopologyError::StaleHandle;
    for (from, to) in [(gone, live), (live, gone)] {
        let made = body.make_edge_face(from, to, segment(A, B), None);
        assert_refused(&body, &before, made, stale);
    }
    let killed = body.kill_edge_face(bc, None);
    assert_refused(&body, &before, killed, stale);
}

// Holes.

fn join(body: &mut Body, from: Corner, hole: Corner) -> Handle<HalfEdge> {
    join_genus(body, from, hole, 0)
}

/// `join` in a body of genus `genus`.
fn join_genus(body: &mut Body, from: Corner, hole: Corner, genus: i64) -> Handle<HalfEdge> {
    let geometry = between(body, from, hole);
    let made = body.make_edge_kill_hole(from, hole, geometry).unwrap();
    check_fans_genus(body, genus);
    made
}

fn boundary(body: &Body, bound: Handle<Loop>) -> LoopBoundary {
    body.loops().get(bound).unwrap().boundary()
}

/// A corner of `bound`.
fn some_corner(body: &Body, bound: Handle<Loop>) -> Corner {
    match boundary(body, bound) {
        LoopBoundary::Vertex(_) => Corner::LoneVertex(bound),
        LoopBoundary::HalfEdges(halfedge) => Corner::Before(halfedge),
    }
}

/// A one-edge hole in the face of a triangle: the triangle's halfedge AB in
/// the face with the hole, and the hole.
fn triangle_with_hole() -> (Body, Handle<HalfEdge>, Handle<Loop>) {
    let (mut body, _, ab, bc) = path();
    let cb = twin(&body, bc);
    split(&mut body, Corner::Before(ab), Corner::Before(cb));
    let bridge = add(&mut body, Corner::Before(ab), A, Point3::new(0.5, 0.2, 0.0));
    let end = Corner::Before(twin(&body, bridge));
    add(
        &mut body,
        end,
        Point3::new(0.5, 0.2, 0.0),
        Point3::new(0.6, 0.3, 0.0),
    );
    let hole = body.kill_edge_make_hole(bridge).unwrap();
    check_fans(&body);
    (body, ab, hole)
}

// The part the halfedge runs to becomes the hole.
#[test]
fn killing_an_edge_leaves_a_hole_at_its_far_end() {
    for reversed in [false, true] {
        let (mut body, outer, ab, bc) = path();
        let (ba, cb) = (twin(&body, ab), twin(&body, bc));
        let cd = add(&mut body, Corner::Before(cb), C, D);
        let dc = twin(&body, cd);
        let hole = body.kill_edge_make_hole(if reversed { cb } else { bc });
        let hole = hole.unwrap();
        check_fans(&body);
        let (near, far) = if reversed { (cd, ab) } else { (ab, cd) };
        assert_eq!(loop_of(&body, near), outer);
        assert_eq!(loop_of(&body, far), hole);
        assert_eq!(cycle(&body, ab), [ab, ba]);
        assert_eq!(cycle(&body, cd), [cd, dc]);
        let face = body.faces().get(face_of(&body, far)).unwrap();
        assert_eq!(
            (face.outer_loop(), face.inner_loops()),
            (outer, &[hole][..])
        );
    }
}

#[test]
fn either_end_of_a_killed_edge_can_be_left_a_lone_vertex() {
    let (mut body, outer) = seed();
    let ab = add(&mut body, Corner::LoneVertex(outer), A, B);
    let (a, b) = (origin(&body, ab), origin(&body, twin(&body, ab)));
    let hole = body.kill_edge_make_hole(ab).unwrap();
    check_fans(&body);
    assert_eq!(boundary(&body, outer), LoopBoundary::Vertex(a));
    assert_eq!(boundary(&body, hole), LoopBoundary::Vertex(b));

    // Joined again, the two are one loop, as before.
    let ab = join(
        &mut body,
        Corner::LoneVertex(outer),
        Corner::LoneVertex(hole),
    );
    assert_eq!(cycle(&body, ab), [ab, twin(&body, ab)]);
    assert_eq!((origin(&body, ab), loop_of(&body, ab)), (a, outer));
    assert_eq!(body.loops().len(), 1);

    for far_is_lone in [true, false] {
        let (mut body, outer, ab, bc) = path();
        let cb = twin(&body, bc);
        let c = origin(&body, cb);
        let hole = body.kill_edge_make_hole(if far_is_lone { bc } else { cb });
        let hole = hole.unwrap();
        check_fans(&body);
        let (lone, rest) = if far_is_lone {
            (hole, outer)
        } else {
            (outer, hole)
        };
        assert_eq!(boundary(&body, lone), LoopBoundary::Vertex(c));
        assert_eq!(loop_of(&body, ab), rest);
    }
}

#[test]
fn joining_a_hole_undoes_making_it_and_the_reverse() {
    let (mut body, ab, hole) = triangle_with_hole();
    let outer = loop_of(&body, ab);
    let LoopBoundary::HalfEdges(inside) = boundary(&body, hole) else {
        panic!("hole has no edges");
    };
    let (outer_cycle, hole_cycle) = (cycle(&body, ab), cycle(&body, inside));
    let bridge = join(&mut body, Corner::Before(ab), Corner::Before(inside));
    let mut joined = vec![bridge];
    joined.extend(&hole_cycle);
    joined.push(twin(&body, bridge));
    joined.extend(&outer_cycle);
    assert_eq!(cycle(&body, bridge), joined);
    assert_eq!(loop_of(&body, inside), outer);
    let gone = body.loops().get(hole).map(|_| ());
    assert_eq!(gone, Err(TopologyError::StaleHandle));
    assert!(
        body.faces()
            .get(face_of(&body, ab))
            .unwrap()
            .inner_loops()
            .is_empty()
    );

    let hole = body.kill_edge_make_hole(bridge).unwrap();
    check_fans(&body);
    assert_eq!(cycle(&body, ab), outer_cycle);
    assert_eq!(cycle(&body, inside), hole_cycle);
    assert_eq!((loop_of(&body, ab), loop_of(&body, inside)), (outer, hole));
}

// Splitting a face leaves its holes where they are, whichever side of the new
// edge they are on. One that belongs to the new face is joined to the part of
// the loop that moves, and cut free afterwards.
#[test]
fn a_hole_moves_to_the_new_face_by_way_of_its_loop() {
    let (mut body, ab, hole) = triangle_with_hole();
    let old = face_of(&body, ab);
    let bc = body.halfedges().get(ab).unwrap().next();
    let stays = split(&mut body, Corner::Before(bc), Corner::Before(ab));
    assert_eq!(body.loops().get(hole).unwrap().face(), old);
    body.kill_edge_face(stays, None).unwrap();
    check_fans(&body);

    let from = Corner::Before(bc);
    let corner = some_corner(&body, hole);
    let bridge = join(&mut body, from, corner);
    // The bridge starts at B's corner, so it is in the range from B to A.
    let made = split(&mut body, Corner::Before(ab), Corner::Before(bridge));
    let hole = body.kill_edge_make_hole(bridge).unwrap();
    check_fans(&body);
    let new = body.faces().get(face_of(&body, made)).unwrap();
    assert_ne!(face_of(&body, made), old);
    assert_eq!(new.inner_loops(), [hole]);
    assert!(body.faces().get(old).unwrap().inner_loops().is_empty());
}

#[test]
fn hole_operators_refuse_what_they_cannot_do_and_change_nothing() {
    let (mut body, ab, hole) = triangle_with_hole();
    let other_side = twin(&body, ab);
    let inside = some_corner(&body, hole);
    let Corner::Before(inner_halfedge) = inside else {
        panic!("hole has no edges");
    };
    let (at_a, at_b) = (Corner::Before(ab), Corner::Before(other_side));
    let before = snapshot(&body);

    // A split needs both corners in one loop, not just in one face.
    for (from, to) in [(at_a, inside), (inside, at_a), (at_a, at_b)] {
        let geometry = between(&body, from, to);
        let made = body.make_edge_face(from, to, geometry, None);
        assert_refused(&body, &before, made, TopologyError::CornersInDifferentLoops);
    }
    let made = body.make_edge_kill_hole(at_a, Corner::LoneVertex(hole), circle(A));
    assert_refused(&body, &before, made, TopologyError::LoopHasEdges);

    // The outer loop, a loop joined to itself, and a hole of another face.
    for (from, to) in [
        (inside, at_a),
        (at_a, at_a),
        (inside, inside),
        (at_b, inside),
    ] {
        let geometry = between(&body, from, to);
        let made = body.make_edge_kill_hole(from, to, geometry);
        assert_refused(&body, &before, made, TopologyError::NotAnotherHole);
    }

    let killed = body.kill_edge_face(ab, None);
    assert_refused(&body, &before, killed, TopologyError::FaceHasOtherLoops);
    let killed = body.kill_edge_face(inner_halfedge, None);
    assert_refused(&body, &before, killed, TopologyError::EdgeInsideLoop);
    for halfedge in [ab, other_side] {
        let killed = body.kill_edge_make_hole(halfedge);
        assert_refused(&body, &before, killed, TopologyError::EdgeBetweenLoops);
    }
    // The face that survives may have holes.
    body.kill_edge_face(other_side, None).unwrap();
    check_fans(&body);
    assert_eq!(body.faces().len(), 1);
}

#[test]
fn hole_operators_refuse_stale_handles() {
    let (mut body, _, ab, bc) = path();
    body.kill_edge_vertex(bc).unwrap();
    let before = snapshot(&body);
    let (gone, live) = (Corner::Before(bc), Corner::Before(ab));
    let stale = TopologyError::StaleHandle;
    for (from, to) in [(gone, live), (live, gone)] {
        let made = body.make_edge_kill_hole(from, to, segment(A, B));
        assert_refused(&body, &before, made, stale);
    }
    let killed = body.kill_edge_make_hole(bc);
    assert_refused(&body, &before, killed, stale);
}

/// What `remove_face` must answer, from the rules alone, in the order the
/// checks run: holes, a lone vertex, the only face of a shell, a wire edge, a
/// pinch. It scans every halfedge for a free start instead of walking a
/// vertex's fan, so that it does not share the code under test.
fn predict_remove_face(body: &Body, face: Handle<Face>) -> Result<(), TopologyError> {
    let f = body.faces().get(face).unwrap();
    if !f.inner_loops().is_empty() {
        return Err(TopologyError::FaceHasOtherLoops);
    }
    let outer = f.outer_loop();
    let LoopBoundary::HalfEdges(first) = boundary(body, outer) else {
        return Err(TopologyError::LoopHasNoEdges);
    };
    if body.shells().get(f.shell()).unwrap().faces().len() <= 1 {
        return Err(TopologyError::OnlyFaceOfShell);
    }
    let all = cycle(body, first);
    for &h in &all {
        let beside = body.halfedges().get(twin(body, h)).unwrap().parent_loop();
        if beside.is_none() || beside == Some(outer) {
            return Err(TopologyError::EdgeWouldBeWire);
        }
    }
    let mut seen = HashSet::new();
    for &h in &all {
        let vertex = origin(body, h);
        let starts_free = body
            .halfedges()
            .iter()
            .any(|(_, e)| e.origin() == vertex && e.parent_loop().is_none());
        if starts_free || !seen.insert(vertex) {
            return Err(TopologyError::PinchedBoundary);
        }
    }
    Ok(())
}

fn parent_loop(body: &Body, halfedge: Handle<HalfEdge>) -> Option<Handle<Loop>> {
    body.halfedges().get(halfedge).unwrap().parent_loop()
}

/// What `kill_face_make_handle` must answer, from the rules alone, in the order
/// the checks run: a free halfedge, a face with holes, the same face, another
/// shell, the number of p-curves. `count` is how many p-curves are given.
fn predict_kfmrh(
    body: &Body,
    halfedge: Handle<HalfEdge>,
    into: Handle<Face>,
    count: Option<usize>,
) -> Result<(), TopologyError> {
    let Some(bound) = parent_loop(body, halfedge) else {
        return Err(TopologyError::FreeHalfEdge);
    };
    let face = body.loops().get(bound).unwrap().face();
    if !body.faces().get(face).unwrap().inner_loops().is_empty() {
        return Err(TopologyError::FaceHasOtherLoops);
    }
    if into == face {
        return Err(TopologyError::SameFace);
    }
    let shell = |f: Handle<Face>| body.faces().get(f).unwrap().shell();
    if shell(into) != shell(face) {
        return Err(TopologyError::DifferentShells);
    }
    if count.is_some_and(|n| n != cycle(body, halfedge).len()) {
        return Err(TopologyError::WrongPcurveCount);
    }
    Ok(())
}

/// A face in the walk of `predict_mfkrh`: the one the hole would become, or
/// one that exists now.
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum Part {
    New,
    Face(Handle<Face>),
}

/// What `make_face_kill_handle` must answer, from the rules alone, in the
/// order the checks run: a free halfedge, an outer loop, the number of
/// p-curves, a shell that would fall apart. The last is decided by walking
/// from the new face across twins that are on faces, treating the halfedges
/// of the hole as the new face's, and asking whether the old face is reached.
/// `count` is how many p-curves are given.
fn predict_mfkrh(
    body: &Body,
    halfedge: Handle<HalfEdge>,
    count: Option<usize>,
) -> Result<(), TopologyError> {
    let Some(hole) = parent_loop(body, halfedge) else {
        return Err(TopologyError::FreeHalfEdge);
    };
    let old = body.loops().get(hole).unwrap().face();
    if body.faces().get(old).unwrap().outer_loop() == hole {
        return Err(TopologyError::NotInnerLoop);
    }
    if count.is_some_and(|n| n != cycle(body, halfedge).len()) {
        return Err(TopologyError::WrongPcurveCount);
    }
    let mut seen = HashSet::from([Part::New]);
    let mut todo = vec![Part::New];
    while let Some(part) = todo.pop() {
        let mut halfedges = Vec::new();
        match part {
            Part::New => halfedges.extend(cycle(body, halfedge)),
            Part::Face(face) => {
                let face = body.faces().get(face).unwrap();
                for &bound in std::iter::once(&face.outer_loop()).chain(face.inner_loops()) {
                    if let (false, LoopBoundary::HalfEdges(first)) =
                        (bound == hole, boundary(body, bound))
                    {
                        halfedges.extend(cycle(body, first));
                    }
                }
            }
        }
        for h in halfedges {
            let Some(beside) = parent_loop(body, twin(body, h)) else {
                continue;
            };
            let other = if beside == hole {
                Part::New
            } else {
                Part::Face(body.loops().get(beside).unwrap().face())
            };
            if seen.insert(other) {
                todo.push(other);
            }
        }
    }
    if seen.contains(&Part::Face(old)) {
        Ok(())
    } else {
        Err(TopologyError::ShellWouldSplit)
    }
}

/// Everything that neither operator of a handle may change: every halfedge's
/// links and loop, every vertex's outgoing halfedge, every loop's boundary.
fn links(body: &Body) -> Vec<String> {
    let mut all = Vec::new();
    for (h, v) in body.vertices().iter() {
        all.push(format!(
            "{h:?} {:?} {:?}",
            body.vertices().id(h),
            v.outgoing()
        ));
    }
    for (h, e) in body.halfedges().iter() {
        let links = (e.origin(), e.twin(), e.next(), e.prev(), e.edge());
        all.push(format!("{h:?} {links:?} {:?}", e.parent_loop()));
    }
    for (h, l) in body.loops().iter() {
        all.push(format!("{h:?} {:?} {:?}", body.loops().id(h), l.boundary()));
    }
    all
}

/// The p-curve starts of the loop of `halfedge`, from `halfedge` along `next`.
fn starts_from(body: &Body, halfedge: Handle<HalfEdge>) -> Vec<String> {
    let all = cycle(body, halfedge);
    all.iter()
        .map(|&h| format!("{:?}", pcurve_start(body, h)))
        .collect()
}

/// A p-curve starting at `(u, 0)`, to tell it from the others.
fn marker(u: f64) -> Arc<dyn Curve2 + Send + Sync> {
    let side = ParameterRange::new(0.0, 1.0).unwrap();
    Arc::new(Line2::new(Point2::new(u, 0.0), Vector2::new(1.0, 0.0), side).unwrap())
}

/// `n` markers starting at `(base + k, 0)`.
fn markers(n: usize, base: f64) -> Vec<Arc<dyn Curve2 + Send + Sync>> {
    let step = |k: usize| base + f64::from(u32::try_from(k).unwrap());
    (0..n).map(|k| marker(step(k))).collect()
}

/// Where the k-th p-curve of `markers(_, base)` starts, as `starts_from` shows it.
fn start_of(base: f64, k: usize) -> String {
    format!(
        "{:?}",
        Point2::new(base + f64::from(u32::try_from(k).unwrap()), 0.0)
    )
}

/// A plane at height `z`, to tell surfaces from the plane at 0.
fn plane_at(z: f64) -> Arc<dyn Surface + Send + Sync> {
    let side = ParameterRange::new(-100.0, 100.0).unwrap();
    let (axis, x) = (Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0));
    let frame = Frame::new(Point3::new(0.0, 0.0, z), axis, x, Tolerance::default()).unwrap();
    Arc::new(Plane::new(frame, side, side, Tolerance::default()).unwrap())
}

/// A halfedge of the first hole of any face, if there is one: `(outer
/// corner, hole corner)` as the teardown wants to join them.
fn first_hole(body: &Body) -> Option<(Handle<Loop>, Handle<Loop>)> {
    let mut faces = body.faces().iter();
    faces.find_map(|(_, f)| Some((f.outer_loop(), *f.inner_loops().first()?)))
}

/// An edge with both sides in one loop whose killing leaves a hole with an edge
/// that has a twin in the loop that stays: the two parts of the loop are the
/// halfedges after it, up to its twin, and the halfedges after its twin, up
/// to it. No hole is left, so the loops are the faces'.
fn handle_edge(body: &Body) -> Option<Handle<HalfEdge>> {
    for (h, e) in body.halfedges().iter() {
        let back = e.twin();
        if e.parent_loop().is_none() || parent_loop(body, back) != e.parent_loop() {
            continue;
        }
        let all = cycle(body, h);
        let at = all.iter().position(|&x| x == back).unwrap();
        let (part, rest) = (&all[1..at], &all[at + 1..]);
        if part.iter().any(|&x| rest.contains(&twin(body, x))) {
            return Some(h);
        }
    }
    None
}

/// How many seeds the chains run. Raised from 40 for B3, which adds two
/// operators that must each succeed more than 50 times, and again for P4-20,
/// which adds two more.
const SEEDS: u64 = 200;

// Every operator in random order, each succeeding exactly when its conditions
// hold, then taken back to nothing. Fixed seeds, so that a failure repeats.
#[test]
fn random_sequences_of_all_operators_keep_every_invariant() {
    let mut successes = [0; 10];
    for seed_value in 1..=SEEDS {
        let mut state = seed_value;
        let mut random = |below: usize| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            usize::try_from(state >> 33).unwrap() % below
        };
        let (mut body, _) = seed();
        let mut made = 0.0;
        // The handles made and not yet taken back, which the formula counts.
        let mut genus = 0_i64;
        for _ in 0..80 {
            let halfedges: Vec<_> = body.halfedges().iter().map(|(h, _)| h).collect();
            let free: Vec<_> = halfedges
                .iter()
                .copied()
                .filter(|&h| parent_loop(&body, h).is_none())
                .collect();
            // Corners before free halfedges are included, to be refused.
            let mut corners: Vec<_> = halfedges.iter().map(|&h| Corner::Before(h)).collect();
            for (handle, bound) in body.loops().iter() {
                if matches!(bound.boundary(), LoopBoundary::Vertex(_)) {
                    corners.push(Corner::LoneVertex(handle));
                }
            }
            let (from, to) = (
                corners[random(corners.len())],
                corners[random(corners.len())],
            );
            let loop_at = |corner| match corner {
                Corner::LoneVertex(bound) => Some(bound),
                Corner::Before(halfedge) => parent_loop(&body, halfedge),
            };
            let (from_loop, to_loop) = (loop_at(from), loop_at(to));
            let either_free = from_loop.is_none() || to_loop.is_none();
            let before = snapshot(&body);
            let operator = random(10);
            let (expected, succeeded) = if operator == 0 {
                made += 1.0;
                let start = corner_vertex(&body, from);
                let start = body.vertices().get(start).unwrap().position();
                let end = Point3::new(made, 50.0, 0.0);
                if from_loop.is_some() {
                    add_genus(&mut body, from, start, end, genus);
                    (true, true)
                } else {
                    let result = body.make_edge_vertex(from, end, segment(start, end));
                    assert_refused(&body, &before, result, TopologyError::FreeHalfEdge);
                    (false, false)
                }
            } else if operator == 1 {
                let geometry = between(&body, from, to);
                let result = body.make_edge_face(from, to, geometry, None);
                if either_free {
                    assert_eq!(result.as_ref().err(), Some(&TopologyError::FreeHalfEdge));
                }
                (!either_free && from_loop == to_loop, result.is_ok())
            } else if operator == 2 {
                let joinable = !either_free && from_loop != to_loop && {
                    let from_face = body.loops().get(from_loop.unwrap()).unwrap().face();
                    let holes = body.faces().get(from_face).unwrap().inner_loops();
                    holes.contains(&to_loop.unwrap())
                };
                let geometry = between(&body, from, to);
                let result = body.make_edge_kill_hole(from, to, geometry);
                if either_free {
                    assert_eq!(result.as_ref().err(), Some(&TopologyError::FreeHalfEdge));
                }
                (joinable, result.is_ok())
            } else if halfedges.is_empty() {
                continue;
            } else if operator == 6 {
                let faces: Vec<_> = body.faces().iter().map(|(h, _)| h).collect();
                let face = faces[random(faces.len())];
                let predicted = predict_remove_face(&body, face);
                let result = body.remove_face(face);
                assert_eq!(result.map(|_| ()), predicted, "remove_face");
                (predicted.is_ok(), predicted.is_ok())
            } else if operator == 7 {
                // Half the calls name a free halfedge, if there is one, so
                // that the operator is exercised on what it is for.
                let halfedge = if !free.is_empty() && random(2) == 0 {
                    free[random(free.len())]
                } else {
                    halfedges[random(halfedges.len())]
                };
                let is_free = parent_loop(&body, halfedge).is_none();
                let n = if is_free {
                    cycle(&body, halfedge).len()
                } else {
                    0
                };
                // One call in four on a free halfedge has the wrong count.
                let wrong = is_free && random(4) == 0;
                let given = if wrong {
                    [n + 1, n - 1, 0][random(3)]
                } else {
                    n
                };
                let pcurves = vec![segment(A, B).along; given];
                let result = body.cap_boundary(
                    halfedge,
                    FaceGeometry {
                        surface: plane(),
                        pcurves,
                    },
                );
                let expected = match (is_free, wrong) {
                    (false, _) => Err(TopologyError::NotFreeHalfEdge),
                    (true, true) => Err(TopologyError::WrongPcurveCount),
                    (true, false) => Ok(()),
                };
                assert_eq!(result.map(|_| ()), expected, "cap_boundary");
                (expected.is_ok(), expected.is_ok())
            } else if operator == 8 {
                // KFMRH on a random halfedge and face. Half the calls name a
                // face of the halfedge's own shell.
                let halfedge = halfedges[random(halfedges.len())];
                let faces: Vec<_> = body.faces().iter().map(|(h, _)| h).collect();
                let bound_before = parent_loop(&body, halfedge);
                let killed = bound_before.map(|l| body.loops().get(l).unwrap().face());
                let into = match killed {
                    Some(face) if random(2) == 0 => {
                        let shell = body.faces().get(face).unwrap().shell();
                        let ours = body.shells().get(shell).unwrap().faces().to_vec();
                        ours[random(ours.len())]
                    }
                    _ => faces[random(faces.len())],
                };
                // None, the right number of p-curves, or a wrong one.
                let n = bound_before.map_or(1, |_| cycle(&body, halfedge).len());
                let count = match random(3) {
                    0 => None,
                    1 => Some(n),
                    _ => Some([n + 1, n - 1, n + 2][random(3)]),
                };
                let predicted = predict_kfmrh(&body, halfedge, into, count);
                let before_links = links(&body);
                let given = count.map(|n| markers(n, 500.0));
                let result = body.kill_face_make_handle(halfedge, into, given);
                if let Ok(bound) = result {
                    assert_eq!(Some(bound), bound_before, "the killed face's loop");
                    assert_eq!(links(&body), before_links, "KFMRH changed a link");
                    assert_eq!(body.loops().get(bound).unwrap().face(), into);
                    let holes = body.faces().get(into).unwrap().inner_loops();
                    assert_eq!(holes.last(), Some(&bound));
                    let gone = body.faces().get(killed.unwrap());
                    assert_eq!(gone.err(), Some(TopologyError::StaleHandle));
                    if let Some(n) = count {
                        let expected: Vec<_> = (0..n).map(|k| start_of(500.0, k)).collect();
                        assert_eq!(starts_from(&body, halfedge), expected, "p-curve order");
                    }
                    genus += 1;
                }
                assert_eq!(result.map(|_| ()), predicted, "kill_face_make_handle");
                (predicted.is_ok(), predicted.is_ok())
            } else if operator == 9 {
                // MFKRH on a random halfedge. Half the calls are on a hole.
                let holes: Vec<_> = body
                    .faces()
                    .iter()
                    .flat_map(|(_, f)| f.inner_loops().to_vec())
                    .filter_map(|l| match boundary(&body, l) {
                        LoopBoundary::HalfEdges(first) => Some(first),
                        LoopBoundary::Vertex(_) => None,
                    })
                    .collect();
                let halfedge = if !holes.is_empty() && random(2) == 0 {
                    let all = cycle(&body, holes[random(holes.len())]);
                    all[random(all.len())]
                } else {
                    halfedges[random(halfedges.len())]
                };
                let bound_before = parent_loop(&body, halfedge);
                let old = bound_before.map(|l| body.loops().get(l).unwrap().face());
                let n = bound_before.map_or(1, |_| cycle(&body, halfedge).len());
                let count = match random(3) {
                    0 => None,
                    1 => Some(n),
                    _ => Some([n + 1, n - 1, n + 2][random(3)]),
                };
                let predicted = predict_mfkrh(&body, halfedge, count);
                // The new face copies the sense of the old one, either.
                let sense = random(2) == 0;
                let mut old_surface = None;
                let mut kept = Vec::new();
                if let Some(old) = old {
                    body.set_face_sense(old, sense).unwrap();
                    old_surface = Some(body.faces().get(old).unwrap().surface().evaluate(0.0, 0.0));
                    kept = starts_from(&body, halfedge);
                }
                let before_links = links(&body);
                let given = count.map(|n| FaceGeometry {
                    surface: plane_at(5.0),
                    pcurves: markers(n, 700.0),
                });
                let result = body.make_face_kill_handle(halfedge, given);
                if let Ok(new) = result {
                    let (hole, old) = (bound_before.unwrap(), old.unwrap());
                    let f = body.faces().get(new).unwrap();
                    assert_eq!((f.outer_loop(), f.inner_loops().len()), (hole, 0));
                    assert_eq!(f.shell(), body.faces().get(old).unwrap().shell());
                    assert_eq!(f.same_sense(), sense);
                    let list = body.shells().get(f.shell()).unwrap().faces();
                    assert_eq!(list.last(), Some(&new));
                    assert!(!body.faces().get(old).unwrap().inner_loops().contains(&hole));
                    assert_eq!(body.loops().get(hole).unwrap().face(), new);
                    assert_eq!(links(&body), before_links, "MFKRH changed a link");
                    let surface = f.surface().evaluate(0.0, 0.0);
                    if let Some(n) = count {
                        assert_eq!(surface, Ok(Point3::new(0.0, 0.0, 5.0)));
                        let expected: Vec<_> = (0..n).map(|k| start_of(700.0, k)).collect();
                        assert_eq!(starts_from(&body, halfedge), expected, "p-curve order");
                    } else {
                        assert_eq!(Some(surface), old_surface, "the old surface");
                        assert_eq!(starts_from(&body, halfedge), kept, "p-curves kept");
                    }
                    genus -= 1;
                }
                assert_eq!(result.map(|_| ()), predicted, "make_face_kill_handle");
                (predicted.is_ok(), predicted.is_ok())
            } else {
                let halfedge = halfedges[random(halfedges.len())];
                let back = twin(&body, halfedge);
                let (here, there) = (parent_loop(&body, halfedge), parent_loop(&body, back));
                let any_free = here.is_none() || there.is_none();
                let one_loop = here == there;
                let no_holes = here.is_some_and(|l| {
                    let face = body.loops().get(l).unwrap().face();
                    body.faces().get(face).unwrap().inner_loops().is_empty()
                });
                let dangling = body.halfedges().get(halfedge).unwrap().next() == back;
                let result = match operator {
                    3 => (dangling, body.kill_edge_vertex(halfedge)),
                    4 => (
                        !any_free && !one_loop && no_holes,
                        body.kill_edge_face(halfedge, None),
                    ),
                    _ => (
                        !any_free && one_loop,
                        body.kill_edge_make_hole(halfedge).map(|_| ()),
                    ),
                };
                // A free halfedge is always refused as free, by the operators
                // that need a loop; KEV on the face side of an open edge is
                // refused with VertexHasOtherEdges (the decision recorded by B3).
                if here.is_none() {
                    assert_eq!(
                        result.1,
                        Err(TopologyError::FreeHalfEdge),
                        "operator {operator}"
                    );
                }
                (result.0, result.1.is_ok())
            };
            assert_eq!(succeeded, expected, "operator {operator}");
            if !succeeded {
                assert_eq!(snapshot(&body), before, "refusal changed the body");
            }
            successes[operator] += usize::from(succeeded);
            check_fans_genus(&body, genus);
        }

        // Cap every free cycle, so that what is left is what the chains
        // always had.
        while let Some(boundary) = free_cycles(&body).first().map(|c| c[0]) {
            let n = cycle(&body, boundary).len();
            let pcurves = vec![segment(A, B).along; n];
            body.cap_boundary(
                boundary,
                FaceGeometry {
                    surface: plane(),
                    pcurves,
                },
            )
            .unwrap();
            check_fans_genus(&body, genus);
        }
        // Take every handle back, so that what is left is what the chains
        // always had. A hole that MFKRH accepts becomes a face again. If none
        // does, a hole is joined to its outer loop, which keeps the genus; if
        // no hole is left, faces are merged until an edge has both sides in
        // one loop and its killing leaves a hole that touches the rest, and
        // that hole is the next to become a face.
        let mut steps = 0;
        while genus > 0 {
            steps += 1;
            assert!(steps < 2000, "the handles do not come off");
            let holes: Vec<_> = body
                .faces()
                .iter()
                .flat_map(|(_, f)| f.inner_loops().to_vec())
                .filter_map(|l| match boundary(&body, l) {
                    LoopBoundary::HalfEdges(first) => Some(first),
                    LoopBoundary::Vertex(_) => None,
                })
                .collect();
            let accepted = holes
                .iter()
                .copied()
                .find(|&h| predict_mfkrh(&body, h, None).is_ok());
            if let Some(halfedge) = accepted {
                body.make_face_kill_handle(halfedge, None).unwrap();
                genus -= 1;
            } else if let Some((outer, hole)) = first_hole(&body) {
                let (from, to) = (some_corner(&body, outer), some_corner(&body, hole));
                join_genus(&mut body, from, to, genus);
            } else if let Some(halfedge) = handle_edge(&body) {
                body.kill_edge_make_hole(halfedge).unwrap();
            } else {
                let separating = {
                    let mut all = body.halfedges().iter();
                    all.find(|(_, h)| Some(loop_of(&body, h.twin())) != h.parent_loop())
                        .map(|(h, _)| h)
                };
                let halfedge = separating.expect("a handle, and no edge to take off it");
                body.kill_edge_face(halfedge, None).unwrap();
            }
            check_fans_genus(&body, genus);
        }
        assert_eq!(genus, 0, "the tracked genus reaches 0");
        check_fans(&body);
        // Join every hole, merge every face, then prune the tree that is left.
        let hole = |body: &Body| {
            let mut faces = body.faces().iter();
            faces.find_map(|(_, f)| Some((f.outer_loop(), *f.inner_loops().first()?)))
        };
        while let Some((outer, hole)) = hole(&body) {
            let (from, to) = (some_corner(&body, outer), some_corner(&body, hole));
            join(&mut body, from, to);
        }
        let separating = |body: &Body| {
            let mut all = body.halfedges().iter();
            all.find(|(_, h)| Some(loop_of(body, h.twin())) != h.parent_loop())
                .map(|(h, _)| h)
        };
        while let Some(halfedge) = separating(&body) {
            body.kill_edge_face(halfedge, None).unwrap();
            check_fans(&body);
        }
        let leaf = |body: &Body| {
            let mut all = body.halfedges().iter();
            all.find(|(_, h)| h.next() == h.twin()).map(|(h, _)| h)
        };
        while let Some(halfedge) = leaf(&body) {
            body.kill_edge_vertex(halfedge).unwrap();
            check_fans(&body);
        }
        let (last, _) = body.loops().iter().next().unwrap();
        body.kill_vertex_face_shell(last).unwrap();
        assert!(snapshot(&body).is_empty());
    }
    // Every operator, the four new ones included, succeeds often enough that
    // the chains mean something. If one falls short, raise SEEDS.
    assert!(successes.iter().all(|&n| n > 50), "{successes:?}");
}

/// Positions with one coordinate NaN or infinite and the others finite.
fn non_finite_positions() -> Vec<Point3> {
    let mut all = Vec::new();
    for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        all.push(Point3::new(value, 1.0, 0.0));
        all.push(Point3::new(1.0, value, 0.0));
        all.push(Point3::new(1.0, 1.0, value));
    }
    all
}

#[test]
fn vertex_face_shell_refuses_a_non_finite_position_and_changes_nothing() {
    for position in non_finite_positions() {
        let (mut body, _) = seed();
        let before = snapshot(&body);
        let made = body.make_vertex_face_shell(position, plane());
        assert_refused(&body, &before, made, TopologyError::NonFinitePosition);
        check(&body);
    }
}

#[test]
fn a_refused_vertex_face_shell_uses_up_no_handles() {
    let (mut reference, _) = seed();
    let expected = reference.make_vertex_face_shell(D, plane()).unwrap();

    let (mut body, _) = seed();
    for position in non_finite_positions() {
        let made = body.make_vertex_face_shell(position, plane());
        assert_eq!(made.map(|_| ()), Err(TopologyError::NonFinitePosition));
    }
    let made = body.make_vertex_face_shell(D, plane()).unwrap();
    check(&body);
    assert_eq!(made, expected);
    assert_eq!(snapshot(&body), snapshot(&reference));
}

#[test]
fn edge_vertex_refuses_a_non_finite_position_and_changes_nothing() {
    for position in non_finite_positions() {
        let (mut body, outer) = seed();
        let before = snapshot(&body);
        let made = body.make_edge_vertex(Corner::LoneVertex(outer), position, segment(A, B));
        assert_refused(&body, &before, made, TopologyError::NonFinitePosition);
        check(&body);
    }
}

#[test]
fn a_refused_edge_leaves_the_lone_vertex_for_a_valid_edge() {
    let (mut reference, outer) = seed();
    let expected = add(&mut reference, Corner::LoneVertex(outer), A, B);

    let (mut body, outer) = seed();
    for position in non_finite_positions() {
        let made = body.make_edge_vertex(Corner::LoneVertex(outer), position, segment(A, B));
        assert_eq!(made.map(|_| ()), Err(TopologyError::NonFinitePosition));
    }
    // Still a lone vertex, so a valid edge succeeds and matches the reference.
    let made = add(&mut body, Corner::LoneVertex(outer), A, B);
    assert_eq!(made, expected);
    assert_eq!(snapshot(&body), snapshot(&reference));
}

#[test]
fn the_largest_finite_positions_are_still_accepted() {
    let far = Point3::new(1e300, -1e300, f64::MAX);

    let (mut body, _) = seed();
    let outer = body.make_vertex_face_shell(far, plane()).unwrap();
    check(&body);
    let LoopBoundary::Vertex(vertex) = body.loops().get(outer).unwrap().boundary() else {
        panic!("loop has edges");
    };
    assert_eq!(body.vertices().get(vertex).unwrap().position(), far);

    let (mut body, outer) = seed();
    // Not followed by `check`: a curve from A to B cannot meet the far end
    // within check's gap tolerance, so this asserts only acceptance.
    let made = body
        .make_edge_vertex(Corner::LoneVertex(outer), far, segment(A, B))
        .unwrap();
    let end = origin(&body, twin(&body, made));
    assert_eq!(body.vertices().get(end).unwrap().position(), far);
}

// Each refusal says what is really wrong.

#[test]
fn a_face_with_a_hole_is_not_killed_and_a_hole_is_not_an_outer_loop() {
    // Cutting the only edge frees a lone vertex at each end: A stays the outer
    // loop, and B becomes a hole in the same face.
    let (mut body, outer) = seed();
    let ab = add(&mut body, Corner::LoneVertex(outer), A, B);
    let hole = body.kill_edge_make_hole(ab).unwrap();
    check(&body);
    let before = snapshot(&body);

    let killed = body.kill_vertex_face_shell(outer);
    assert_refused(&body, &before, killed, TopologyError::FaceHasOtherLoops);
    let killed = body.kill_vertex_face_shell(hole);
    assert_refused(&body, &before, killed, TopologyError::NotOuterLoop);
}

#[test]
fn the_edge_of_a_closed_loop_is_not_killed_with_a_vertex() {
    // Closed at a lone vertex: the vertex has no other edges.
    let (mut body, outer) = seed();
    let corner = Corner::LoneVertex(outer);
    let rim = split(&mut body, corner, corner);
    check(&body);
    let before = snapshot(&body);
    for halfedge in [rim, twin(&body, rim)] {
        let killed = body.kill_edge_vertex(halfedge);
        assert_refused(&body, &before, killed, TopologyError::ClosedEdge);
    }

    // Closed at a corner: the vertex also has other edges, but the edge being
    // closed is the first thing wrong.
    let (mut body, _, _, bc) = path();
    let made = split(&mut body, Corner::Before(bc), Corner::Before(bc));
    check(&body);
    let before = snapshot(&body);
    for halfedge in [made, twin(&body, made)] {
        let killed = body.kill_edge_vertex(halfedge);
        assert_refused(&body, &before, killed, TopologyError::ClosedEdge);
    }
}

// Splitting a hole, and merging into one.

/// Every halfedge's vertex names an outgoing halfedge, and that one starts
/// there.
fn assert_outgoing_everywhere(body: &Body) {
    for (_, halfedge) in body.halfedges().iter() {
        let vertex = halfedge.origin();
        let Some(outgoing) = body.vertices().get(vertex).unwrap().outgoing() else {
            panic!("vertex with edges has no outgoing halfedge");
        };
        assert_eq!(origin(body, outgoing), vertex);
    }
}

// The new face takes the halfedges from `to` round to `from`, so the new
// loop is the far side of the hole. The hole loop stays a hole of the old face.
#[test]
fn splitting_a_hole_moves_part_of_it_to_a_new_face() {
    let (mut body, ab, hole) = triangle_with_hole();
    let old = face_of(&body, ab);
    let LoopBoundary::HalfEdges(inside) = boundary(&body, hole) else {
        panic!("hole has no edges");
    };
    let far = twin(&body, inside);
    let before = shape(&body);
    let (faces, loops, edges) = (body.faces().len(), body.loops().len(), body.edges().len());

    let made = split(&mut body, Corner::Before(inside), Corner::Before(far));
    let back = twin(&body, made);
    assert_eq!(cycle(&body, made), [made, far]);
    assert_eq!(cycle(&body, back), [back, inside]);
    assert_eq!(loop_of(&body, back), hole);
    let new_face = face_of(&body, made);
    assert_ne!(new_face, old);
    let new = body.faces().get(new_face).unwrap();
    assert_eq!(new.outer_loop(), loop_of(&body, made));
    assert!(new.inner_loops().is_empty());
    assert_eq!(body.faces().get(old).unwrap().inner_loops(), &[hole]);
    assert_eq!(body.faces().len(), faces + 1);
    assert_eq!(body.loops().len(), loops + 1);
    assert_eq!(body.edges().len(), edges + 1);

    body.kill_edge_face(made, None).unwrap();
    check_fans(&body);
    assert_eq!(shape(&body), before);
}

// Killing the new face's side of the hole's own edge: the hole takes the new
// edge in its place, and the new face goes.
#[test]
fn killing_the_new_side_of_a_hole_edge_merges_into_the_hole() {
    let (mut body, ab, hole) = triangle_with_hole();
    let old = face_of(&body, ab);
    let LoopBoundary::HalfEdges(inside) = boundary(&body, hole) else {
        panic!("hole has no edges");
    };
    let far = twin(&body, inside);
    let made = split(&mut body, Corner::Before(inside), Corner::Before(far));
    let back = twin(&body, made);
    let (faces, edges) = (body.faces().len(), body.edges().len());

    body.kill_edge_face(far, None).unwrap();
    check_fans(&body);
    assert_eq!(body.faces().len(), faces - 1);
    assert_eq!(body.edges().len(), edges - 1);
    assert_eq!(
        body.halfedges().get(far).map(|_| ()),
        Err(TopologyError::StaleHandle)
    );
    assert_eq!(
        body.halfedges().get(inside).map(|_| ()),
        Err(TopologyError::StaleHandle)
    );
    assert_eq!(loop_of(&body, made), hole);
    assert_eq!(loop_of(&body, back), hole);
    assert_eq!(cycle(&body, back).len(), 2);
    assert_eq!(face_of(&body, made), old);
    assert_eq!(body.faces().get(old).unwrap().inner_loops(), &[hole]);
}

// Corners given the other way round make the same split, with the new loop on
// the other side of the edge.
#[test]
fn a_hole_can_be_split_from_either_side() {
    let (mut body, ab, hole) = triangle_with_hole();
    let old = face_of(&body, ab);
    let LoopBoundary::HalfEdges(inside) = boundary(&body, hole) else {
        panic!("hole has no edges");
    };
    let far = twin(&body, inside);
    let made = split(&mut body, Corner::Before(far), Corner::Before(inside));
    let back = twin(&body, made);
    assert_eq!(cycle(&body, made), [made, inside]);
    assert_eq!(cycle(&body, back), [back, far]);
    assert_eq!(loop_of(&body, back), hole);
    assert_eq!(body.faces().get(old).unwrap().inner_loops(), &[hole]);
    assert_ne!(face_of(&body, made), old);
    assert_eq!(
        body.faces().get(face_of(&body, made)).unwrap().outer_loop(),
        loop_of(&body, made)
    );
}

// A hole of one face cannot be joined from a loop of another face.
#[test]
fn joining_a_hole_refuses_a_hole_of_another_face() {
    let (mut body, ab, hole) = triangle_with_hole();
    let face = face_of(&body, ab);
    let other = body
        .faces()
        .iter()
        .map(|(handle, _)| handle)
        .find(|&handle| handle != face)
        .unwrap();
    let other_outer = body.faces().get(other).unwrap().outer_loop();
    let outside = some_corner(&body, other_outer);
    let LoopBoundary::HalfEdges(inside) = boundary(&body, hole) else {
        panic!("hole has no edges");
    };
    let inside = Corner::Before(inside);
    let before = snapshot(&body);

    let made = body.make_edge_kill_hole(outside, inside, between(&body, outside, inside));
    assert_refused(&body, &before, made, TopologyError::NotAnotherHole);
    let made = body.make_edge_kill_hole(inside, outside, between(&body, inside, outside));
    assert_refused(&body, &before, made, TopologyError::NotAnotherHole);

    assert_eq!(body.loops().get(hole).unwrap().face(), face);
    assert_eq!(body.faces().get(face).unwrap().inner_loops(), &[hole]);
    assert!(body.faces().get(other).unwrap().inner_loops().is_empty());
}

// The p-curves go to the halfedges that move, in loop order from the one after
// the halfedge killed. With None, they keep the ones they have.
#[test]
fn killing_a_face_gives_its_moved_halfedges_the_pcurves_passed_in() {
    let marker = |u: f64| -> Arc<dyn Curve2 + Send + Sync> {
        let side = ParameterRange::new(0.0, 1.0).unwrap();
        Arc::new(Line2::new(Point2::new(u, 0.0), Vector2::new(1.0, 0.0), side).unwrap())
    };
    for given in [true, false] {
        let (mut body, outer, ab, bc) = path();
        let (ba, cb) = (twin(&body, ab), twin(&body, bc));
        let made = split(&mut body, Corner::Before(ab), Corner::Before(cb));
        let (cb_before, ba_before) = (pcurve_start(&body, cb), pcurve_start(&body, ba));

        let pcurves = given.then(|| vec![marker(20.0), marker(21.0)]);
        body.kill_edge_face(made, pcurves).unwrap();
        check_fans(&body);
        assert_eq!(
            body.halfedges().get(made).map(|_| ()),
            Err(TopologyError::StaleHandle)
        );
        assert_eq!(loop_of(&body, cb), outer);
        assert_eq!(loop_of(&body, ba), outer);
        if given {
            assert_eq!(pcurve_start(&body, cb), Point2::new(20.0, 0.0));
            assert_eq!(pcurve_start(&body, ba), Point2::new(21.0, 0.0));
        } else {
            assert_eq!(pcurve_start(&body, cb), cb_before);
            assert_eq!(pcurve_start(&body, ba), ba_before);
        }
        assert_eq!(pcurve_start(&body, ab), Point2::new(0.0, 0.0));
    }
}

// The kept side of the killed edge is a single halfedge: the branch where the
// twin's next is the twin itself.
#[test]
fn killing_the_outer_side_of_a_closed_edge_keeps_every_outgoing() {
    let (mut body, _, ab, bc) = path();
    let (ba, cb) = (twin(&body, ab), twin(&body, bc));
    let rim = split(&mut body, Corner::Before(bc), Corner::Before(bc));
    let back = twin(&body, rim);
    assert_eq!(cycle(&body, rim), [rim]);
    let kept = loop_of(&body, rim);

    body.kill_edge_face(back, None).unwrap();
    check_fans(&body);
    assert_outgoing_everywhere(&body);
    assert_eq!(body.faces().len(), 1);
    assert_eq!(loop_of(&body, bc), kept);
    assert_eq!(cycle(&body, bc), [bc, cb, ba, ab]);
    assert_eq!(
        body.halfedges().get(rim).map(|_| ()),
        Err(TopologyError::StaleHandle)
    );
}

// A closed edge at a corner, then its inverse, leaves every vertex with an
// outgoing halfedge and the body as it was.
#[test]
fn closed_edge_at_a_corner_and_its_inverse_keep_every_outgoing() {
    let (mut body, _, _, bc) = path();
    let before = shape(&body);
    let rim = split(&mut body, Corner::Before(bc), Corner::Before(bc));
    assert_outgoing_everywhere(&body);
    body.kill_edge_face(rim, None).unwrap();
    check_fans(&body);
    assert_outgoing_everywhere(&body);
    assert_eq!(shape(&body), before);
}
