//! Behavioural tests for `Body::invert` (task S1, part 2) on bodies built with
//! the Euler operators: the smallest ones, which are the boundaries of what
//! `invert` has to walk (no entity; a face with no halfedge; a loop of two
//! halfedges; a loop of four), and one with a hole.
//!
//! The expected links of `one_edge_swaps_its_ends` and `a_path_...` are worked
//! out by hand, by the rule `origin' = origin of twin, next' = prev,
//! prev' = next` and by reversing the cycle, and are repeated in the comments
//! here. The hole case compares each
//! cycle with itself reversed from the same start.
//!
//! Written before the implementation, against a stub.

use geometry::{
    Curve, Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Surface, Vector2, Vector3,
};
use numeric::Tolerance;
use rcad_topology::{Body, Corner, EdgeGeometry, HalfEdge, Handle, IdSource, Loop, LoopBoundary};
use std::sync::Arc;

const A: Point3 = Point3::new(0.0, 0.0, 0.0);
const B: Point3 = Point3::new(1.0, 0.0, 0.0);
const C: Point3 = Point3::new(1.0, 1.0, 0.0);

fn tolerance() -> Tolerance {
    Tolerance::default()
}

fn plane() -> Arc<dyn Surface + Send + Sync> {
    let (z, x) = (Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0));
    let frame = Frame::new(A, z, x, tolerance()).unwrap();
    let side = ParameterRange::new(-100.0, 100.0).unwrap();
    Arc::new(Plane::new(frame, side, side, tolerance()).unwrap())
}

/// A straight edge in the plane `z = 0`, with the same p-curve on both sides.
fn segment(from: Point3, to: Point3) -> EdgeGeometry {
    let line = Line::between(from, to, tolerance()).unwrap();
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

fn twin(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<HalfEdge> {
    body.halfedges().get(halfedge).unwrap().twin()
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

fn first_halfedge(body: &Body, bound: Handle<Loop>) -> Handle<HalfEdge> {
    match body.loops().get(bound).unwrap().boundary() {
        LoopBoundary::HalfEdges(halfedge) => halfedge,
        LoopBoundary::Vertex(_) => panic!("loop has no edges"),
    }
}

fn check(body: &Body) {
    assert_eq!(body.validate_structure(tolerance()), Ok(()));
}

fn seed() -> (Body, Handle<Loop>) {
    let mut body = Body::new(IdSource::new());
    let outer = body.make_vertex_face_shell(A, plane()).unwrap();
    (body, outer)
}

// No entities: nothing to walk, nothing to fail.
#[test]
fn an_empty_body_inverts_to_itself() {
    let mut body = Body::new(IdSource::new());
    let before = body.record().unwrap();
    assert_eq!(body.invert(), Ok(()));
    assert_eq!(body.record().unwrap(), before);
}

// Zero halfedges: only the face's sense changes.
#[test]
fn a_lone_vertex_face_changes_only_its_sense() {
    let (mut body, outer) = seed();
    let face = body.loops().get(outer).unwrap().face();
    let before = body.record().unwrap();
    assert!(body.faces().get(face).unwrap().same_sense());
    // The vertex has no outgoing halfedge, and still has none.
    assert!(body.vertices().iter().all(|(_, v)| v.outgoing().is_none()));
    body.invert().unwrap();
    assert!(body.vertices().iter().all(|(_, v)| v.outgoing().is_none()));
    assert_eq!(body.halfedges().len(), 0);
    assert!(!body.faces().get(face).unwrap().same_sense());
    let mut expected = before.clone();
    expected.faces[0].same_sense = false;
    assert_eq!(body.record().unwrap(), expected);
    check(&body);
    body.invert().unwrap();
    assert_eq!(body.record().unwrap(), before);
}

// Two halfedges, one loop: `a` from A to B and `b` back. Each is the other's
// `next` and `prev` already, so only the origins and the two edge and vertex
// links change. By hand: origin(a) = B, origin(b) = A;
// next and prev of each are the other one; the edge's own halfedge is b;
// A's outgoing is b and B's is a.
#[test]
fn one_edge_swaps_its_ends() {
    let (mut body, outer) = seed();
    let a = body
        .make_edge_vertex(Corner::LoneVertex(outer), B, segment(A, B))
        .unwrap();
    let b = twin(&body, a);
    let edge = body.halfedges().get(a).unwrap().edge();
    let [va, vb] = [a, b].map(|h| body.halfedges().get(h).unwrap().origin());
    assert_eq!(body.edges().get(edge).unwrap().halfedge(), a);
    assert_eq!(body.vertices().get(va).unwrap().outgoing(), Some(a));
    assert_eq!(body.vertices().get(vb).unwrap().outgoing(), Some(b));

    body.invert().unwrap();
    check(&body);

    let get = |h| body.halfedges().get(h).unwrap();
    assert_eq!((get(a).origin(), get(b).origin()), (vb, va));
    assert_eq!((get(a).next(), get(a).prev()), (b, b));
    assert_eq!((get(b).next(), get(b).prev()), (a, a));
    assert_eq!((get(a).twin(), get(b).twin()), (b, a));
    assert_eq!(body.edges().get(edge).unwrap().halfedge(), b);
    assert_eq!(body.vertices().get(va).unwrap().outgoing(), Some(b));
    assert_eq!(body.vertices().get(vb).unwrap().outgoing(), Some(a));
}

/// The triangle ABC cut off, then a spur from A to a point inside, a short
/// edge on from there, and the spur cut away so that what is left of it is a
/// hole in one face: the same body as `tests/euler.rs` makes.
fn triangle_with_hole() -> (Body, Handle<HalfEdge>, Handle<Loop>) {
    let (mut body, outer) = seed();
    let ab = body
        .make_edge_vertex(Corner::LoneVertex(outer), B, segment(A, B))
        .unwrap();
    let bc = body
        .make_edge_vertex(Corner::Before(twin(&body, ab)), C, segment(B, C))
        .unwrap();
    let cb = twin(&body, bc);
    body.make_edge_face(Corner::Before(ab), Corner::Before(cb), segment(A, C), None)
        .unwrap();
    let inside = Point3::new(0.5, 0.2, 0.0);
    let bridge = body
        .make_edge_vertex(Corner::Before(ab), inside, segment(A, inside))
        .unwrap();
    let end = Corner::Before(twin(&body, bridge));
    let far = Point3::new(0.6, 0.3, 0.0);
    body.make_edge_vertex(end, far, segment(inside, far))
        .unwrap();
    let hole = body.kill_edge_make_hole(bridge).unwrap();
    check(&body);
    (body, ab, hole)
}

#[test]
fn a_hole_is_reversed_with_its_face() {
    let (mut body, ab, hole) = triangle_with_hole();
    let face = {
        let outer = body.halfedges().get(ab).unwrap().parent_loop().unwrap();
        body.loops().get(outer).unwrap().face()
    };
    assert_eq!(body.faces().get(face).unwrap().inner_loops(), [hole]);
    let outer_loop = body.faces().get(face).unwrap().outer_loop();
    let (outer_first, hole_first) = (
        first_halfedge(&body, outer_loop),
        first_halfedge(&body, hole),
    );
    let (outer_before, hole_before) = (cycle(&body, outer_first), cycle(&body, hole_first));
    assert!(outer_before.len() >= 3 && hole_before.len() >= 2);
    let before = body.record().unwrap();

    body.invert().unwrap();
    check(&body);

    // The same halfedges, in the opposite order from the same start.
    let reversed = |c: &[Handle<HalfEdge>]| {
        let mut r = vec![c[0]];
        r.extend(c[1..].iter().rev());
        r
    };
    assert_eq!(cycle(&body, outer_first), reversed(&outer_before));
    assert_eq!(cycle(&body, hole_first), reversed(&hole_before));
    // Which loop is outer, and which is the hole, does not change.
    let data = body.faces().get(face).unwrap();
    assert_eq!(data.outer_loop(), outer_loop);
    assert_eq!(data.inner_loops(), [hole]);
    assert!(!data.same_sense());

    body.invert().unwrap();
    assert_eq!(body.record().unwrap(), before);
}

// An inverted body is an ordinary body: an operator still works on it, and
// what it makes is structurally sound.
#[test]
fn an_operator_can_split_an_inverted_face() {
    let (mut body, outer) = seed();
    let ab = body
        .make_edge_vertex(Corner::LoneVertex(outer), B, segment(A, B))
        .unwrap();
    let bc = body
        .make_edge_vertex(Corner::Before(twin(&body, ab)), C, segment(B, C))
        .unwrap();
    body.invert().unwrap();
    // After inversion `ba` starts at A and `bc` at C: the chord joins them.
    let ba = twin(&body, ab);
    body.make_edge_face(Corner::Before(ba), Corner::Before(bc), segment(A, C), None)
        .unwrap();
    check(&body);
    assert_eq!(body.faces().len(), 2);
    // The face it made takes the sense of the one it split.
    assert!(body.faces().iter().all(|(_, face)| !face.same_sense()));
}

const C2: Point3 = Point3::new(2.0, 0.0, 0.0);

/// Two edges in a row: A to B, then B to C2. One loop of four halfedges.
fn path() -> (Body, [Handle<HalfEdge>; 4]) {
    let (mut body, outer) = seed();
    let ab = body
        .make_edge_vertex(Corner::LoneVertex(outer), B, segment(A, B))
        .unwrap();
    let ba = twin(&body, ab);
    let bc = body
        .make_edge_vertex(Corner::Before(ba), C2, segment(B, C2))
        .unwrap();
    let cb = twin(&body, bc);
    check(&body);
    (body, [ab, bc, cb, ba])
}

// Four halfedges in the loop (the boundary after 0 and 2). Worked by hand.
// Before: loop ab, bc, cb, ba; vertices A, B, C. After:
//   origin: ab B, bc C, cb B, ba A
//   next:   ab ba, bc ab, cb bc, ba cb     prev: ab bc, bc cb, cb ba, ba ab
//   edge halfedges: ab/ba edge -> ba, bc/cb edge -> cb
//   outgoing: A -> ba, B -> ab, C -> bc
#[test]
fn a_path_of_two_edges_is_worked_by_hand() {
    let (mut body, [ab, bc, cb, ba]) = path();
    let vertex = |body: &Body, h| body.halfedges().get(h).unwrap().origin();
    let [va, vb, vc] = [ab, bc, cb].map(|h| vertex(&body, h));
    assert_eq!(vertex(&body, ba), vb);
    assert_eq!(cycle(&body, ab), [ab, bc, cb, ba]);
    let [e1, e2] = [ab, bc].map(|h| body.halfedges().get(h).unwrap().edge());
    assert_ne!(e1, e2);
    let outgoing_before: Vec<_> = [va, vb, vc]
        .map(|v| body.vertices().get(v).unwrap().outgoing().unwrap())
        .to_vec();

    body.invert().unwrap();
    check(&body);

    let get = |h| body.halfedges().get(h).unwrap();
    assert_eq!([ab, bc, cb, ba].map(|h| get(h).origin()), [vb, vc, vb, va]);
    assert_eq!([ab, bc, cb, ba].map(|h| get(h).next()), [ba, ab, bc, cb]);
    assert_eq!([ab, bc, cb, ba].map(|h| get(h).prev()), [bc, cb, ba, ab]);
    assert_eq!([ab, bc, cb, ba].map(|h| get(h).twin()), [ba, cb, bc, ab]);
    assert_eq!(body.edges().get(e1).unwrap().halfedge(), ba);
    assert_eq!(body.edges().get(e2).unwrap().halfedge(), cb);
    let outgoing_after: Vec<_> = [va, vb, vc]
        .map(|v| body.vertices().get(v).unwrap().outgoing().unwrap())
        .to_vec();
    // Each outgoing halfedge became its twin, and starts at its vertex.
    assert_eq!(outgoing_after, [ba, ab, bc]);
    for (v, (before, after)) in [va, vb, vc]
        .iter()
        .zip(outgoing_before.iter().zip(&outgoing_after))
    {
        assert_eq!(twin(&body, *before), *after);
        assert_eq!(get(*after).origin(), *v);
    }
}

// Inverted n times, n = 0 to 4: the input for even n, the once-inverted body
// for odd n (the parity boundary), on bodies with 0, 2 and 4 halfedges in
// their loop.
#[test]
fn the_nth_power_is_the_body_or_its_inverse() {
    let one_edge = || {
        let (mut body, outer) = seed();
        body.make_edge_vertex(Corner::LoneVertex(outer), B, segment(A, B))
            .unwrap();
        body
    };
    let bodies: [Body; 3] = [seed().0, one_edge(), path().0];
    for (which, original) in bodies.into_iter().enumerate() {
        let start = original.record().unwrap();
        let mut once = Body::from_record(&start, IdSource::new(), tolerance()).unwrap();
        once.invert().unwrap();
        let inverted = once.record().unwrap();
        assert_ne!(inverted, start, "body {which}");
        let mut body = original;
        for n in 0..=4 {
            let expected = if n % 2 == 0 { &start } else { &inverted };
            assert_eq!(&body.record().unwrap(), expected, "body {which}, n = {n}");
            check(&body);
            body.invert().unwrap();
        }
    }
}
