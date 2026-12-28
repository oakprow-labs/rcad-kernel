//! The refusals of `Body::sew_edges`, P5-7 part 1, and the order of its
//! checks, through the public API only. Written before the code.
//!
//! Each refusal leaves the body as it was: the same entities, links and
//! handles, and the same record. For each pair of checks next to each other
//! in the order, one call breaks both and expects the earlier error. Helpers
//! are this file's own.

use geometry::{Curve, Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Vector2};
use numeric::Tolerance;
use rcad_topology::{
    Body, BodyKind, BodyRecord, Corner, EdgeGeometry, Face, HalfEdge, Handle, IdSource,
    TopologyError, Vertex,
};
use std::sync::Arc;

fn tol() -> Tolerance {
    Tolerance::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn segment(frame: &Frame, a: Point3, b: Point3) -> EdgeGeometry {
    let line = Line::between(a, b, tol()).unwrap();
    let uv = |q: Point3| {
        let d = q - frame.origin();
        Point2::new(d.dot(frame.x_axis()), d.dot(frame.y_axis()))
    };
    let (start, end) = (uv(a), uv(b));
    let span = line.domain().end() - line.domain().start();
    let velocity = Vector2::new((end.u - start.u) / span, (end.v - start.v) / span);
    let pcurve = Arc::new(Line2::new(start, velocity, line.domain()).unwrap());
    EdgeGeometry {
        curve: Arc::new(line),
        along: pcurve.clone(),
        against: pcurve,
    }
}

fn twin(body: &Body, h: Handle<HalfEdge>) -> Handle<HalfEdge> {
    body.halfedges().get(h).unwrap().twin()
}

fn origin(body: &Body, h: Handle<HalfEdge>) -> Handle<Vertex> {
    body.halfedges().get(h).unwrap().origin()
}

fn face_of(body: &Body, h: Handle<HalfEdge>) -> Handle<Face> {
    let bound = body.halfedges().get(h).unwrap().parent_loop().unwrap();
    body.loops().get(bound).unwrap().face()
}

/// The one free halfedge from `from` to `to`.
fn free(body: &Body, from: Handle<Vertex>, to: Handle<Vertex>) -> Handle<HalfEdge> {
    let found: Vec<_> = body
        .halfedges()
        .iter()
        .filter(|(_, h)| h.parent_loop().is_none() && h.origin() == from)
        .map(|(h, _)| h)
        .filter(|&h| origin(body, twin(body, h)) == to)
        .collect();
    assert_eq!(found.len(), 1, "one free halfedge from {from:?} to {to:?}");
    found[0]
}

/// A one-face sheet on the corners, with a free boundary; returns the
/// vertices at the corners, in order. Its loop runs through them in order.
fn square(body: &mut Body, c: [Point3; 4]) -> [Handle<Vertex>; 4] {
    let x = c[1] - c[0];
    let frame = Frame::new(c[0], x.cross(c[3] - c[0]), x, tol()).unwrap();
    let side = ParameterRange::new(-100.0, 100.0).unwrap();
    let plane = Arc::new(Plane::new(frame, side, side, tol()).unwrap());
    let outer = body.make_vertex_face_shell(c[0], plane).unwrap();
    let first = body
        .make_edge_vertex(Corner::LoneVertex(outer), c[1], segment(&frame, c[0], c[1]))
        .unwrap();
    let mut last = first;
    for i in 1..3 {
        let at = Corner::Before(twin(body, last));
        let geometry = segment(&frame, c[i], c[i + 1]);
        last = body.make_edge_vertex(at, c[i + 1], geometry).unwrap();
    }
    let (from, to) = (Corner::Before(twin(body, last)), Corner::Before(first));
    let front = body
        .make_edge_face(from, to, segment(&frame, c[3], c[0]), None)
        .unwrap();
    body.remove_face(face_of(body, twin(body, front))).unwrap();
    let mut corners = Vec::new();
    let mut at = front;
    for _ in 0..4 {
        corners.push(origin(body, at));
        at = body.halfedges().get(at).unwrap().next();
    }
    c.map(|q| {
        let found = corners.iter().copied();
        found
            .into_iter()
            .find(|&v| body.vertices().get(v).unwrap().position() == q)
            .unwrap()
    })
}

fn unit(x: f64, z: f64) -> [Point3; 4] {
    [
        p(x, 0.0, z),
        p(x + 1.0, 0.0, z),
        p(x + 1.0, 1.0, z),
        p(x, 1.0, z),
    ]
}

fn sheet() -> Body {
    let mut body = Body::new(IdSource::new());
    body.set_kind(BodyKind::Sheet);
    body
}

/// Everything an operator must leave as it was when it refuses, handles
/// included.
fn snapshot(body: &Body) -> Vec<String> {
    let mut all = Vec::new();
    for (h, v) in body.vertices().iter() {
        let id = body.vertices().id(h);
        let state = (v.position(), v.outgoing(), v.tolerance());
        all.push(format!("{h:?} {id:?} {state:?}"));
    }
    for (h, e) in body.halfedges().iter() {
        let links = (e.origin(), e.twin(), e.next(), e.prev(), e.edge());
        let id = body.halfedges().id(h);
        let pcurve = e.pcurve().map(|c| std::ptr::from_ref(c).cast::<()>());
        all.push(format!(
            "{h:?} {id:?} {links:?} {:?} {pcurve:?}",
            e.parent_loop()
        ));
    }
    for (h, e) in body.edges().iter() {
        let id = body.edges().id(h);
        all.push(format!(
            "{h:?} {id:?} {:?} {:?}",
            e.halfedge(),
            e.tolerance()
        ));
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

/// Sews, expecting `error`, and the body as it was.
fn refused(
    body: &mut Body,
    (keep, gone): (Handle<HalfEdge>, Handle<HalfEdge>),
    survivors: [Handle<Vertex>; 2],
    error: TopologyError,
) {
    let before = state(body);
    let result = body.sew_edges(keep, gone, survivors, None);
    assert_eq!(result.map(|_| ()), Err(error));
    assert_eq!(state(body), before);
}

/// Sews, expecting success and a sound structure.
fn sewn(
    body: &mut Body,
    (keep, gone): (Handle<HalfEdge>, Handle<HalfEdge>),
    survivors: [Handle<Vertex>; 2],
) {
    body.sew_edges(keep, gone, survivors, None).unwrap();
    assert_eq!(body.validate_structure(tol()), Ok(()));
}

/// Two squares a unit apart: keep runs from P to Q on the first, gone from
/// Q' to P' on the second, and `other` is a vertex of neither halfedge.
struct Pair {
    body: Body,
    keep: Handle<HalfEdge>,
    gone: Handle<HalfEdge>,
    /// P, Q, P', Q'.
    ends: [Handle<Vertex>; 4],
    other: Handle<Vertex>,
}

fn pair() -> Pair {
    let mut body = sheet();
    let a = square(&mut body, unit(0.0, 0.0));
    let b = square(&mut body, unit(2.0, 0.0));
    let keep = free(&body, a[2], a[1]);
    let gone = free(&body, b[0], b[3]);
    Pair {
        body,
        keep,
        gone,
        ends: [a[2], a[1], b[3], b[0]],
        other: a[0],
    }
}

// ---------------------------------------------------------------- handles

#[test]
fn stale_handles_are_refused_before_anything_else() {
    let mut body = sheet();
    let a = square(&mut body, unit(0.0, 0.0));
    let b = square(&mut body, unit(2.0, 0.0));
    let c = square(&mut body, unit(0.0, 5.0));
    let d = square(&mut body, unit(2.0, 5.0));
    let (old_keep, old_gone) = (free(&body, a[2], a[1]), free(&body, b[0], b[3]));
    sewn(&mut body, (old_keep, old_gone), [a[2], a[1]]);
    let (stale, gone_vertex) = (old_keep, b[3]);
    assert!(body.halfedges().get(stale).is_err());
    assert!(body.vertices().get(gone_vertex).is_err());

    let (keep, gone) = (free(&body, c[2], c[1]), free(&body, d[0], d[3]));
    let ends = [c[2], c[1]];
    let on_face = twin(&body, keep);
    let stale_error = TopologyError::StaleHandle;
    refused(&mut body, (stale, gone), ends, stale_error);
    refused(&mut body, (keep, old_gone), ends, stale_error);
    refused(&mut body, (keep, gone), [gone_vertex, c[1]], stale_error);
    refused(&mut body, (keep, gone), [c[2], gone_vertex], stale_error);
    // Before a halfedge on a face, and before the same halfedge twice.
    refused(&mut body, (stale, on_face), ends, stale_error);
    refused(&mut body, (on_face, gone), [gone_vertex, c[1]], stale_error);
    refused(&mut body, (keep, keep), [c[2], gone_vertex], stale_error);
    sewn(&mut body, (keep, gone), ends);
}

// ---------------------------------------------------------------- halfedges

#[test]
fn a_halfedge_on_a_face_is_refused_before_the_same_halfedge_twice() {
    let Pair {
        mut body,
        keep,
        gone,
        ends: [p_, q, ..],
        other,
    } = pair();
    let not_free = TopologyError::NotFreeHalfEdge;
    let (on_keep, on_gone) = (twin(&body, keep), twin(&body, gone));
    refused(&mut body, (on_keep, gone), [p_, q], not_free);
    refused(&mut body, (keep, on_gone), [p_, q], not_free);
    refused(&mut body, (on_keep, on_keep), [p_, q], not_free);
    // Before the survivors are looked at.
    refused(&mut body, (on_keep, gone), [other, other], not_free);
}

#[test]
fn the_same_free_halfedge_twice_is_refused_before_the_survivors() {
    let Pair {
        mut body,
        keep,
        ends: [p_, q, ..],
        other,
        ..
    } = pair();
    let same = TopologyError::SameHalfEdge;
    refused(&mut body, (keep, keep), [p_, q], same);
    refused(&mut body, (keep, keep), [q, p_], same);
    refused(&mut body, (keep, keep), [other, other], same);
}

// ---------------------------------------------------------------- survivors

#[test]
fn naming_gones_vertex_at_the_wrong_end_is_refused_before_a_vertex_not_at_its_end() {
    let Pair {
        mut body,
        keep,
        gone,
        ends: [p_, q, p2, q2],
        other,
    } = pair();
    let same_way = TopologyError::HalfEdgesRunSameWay;
    refused(&mut body, (keep, gone), [q2, q], same_way);
    refused(&mut body, (keep, gone), [p_, p2], same_way);
    refused(&mut body, (keep, gone), [q2, p2], same_way);
    refused(&mut body, (keep, gone), [q2, other], same_way);
    refused(&mut body, (keep, gone), [other, p2], same_way);
    sewn(&mut body, (keep, gone), [p2, q2]);
}

#[test]
fn a_survivor_that_is_neither_vertex_at_its_end_is_refused() {
    let Pair {
        mut body,
        keep,
        gone,
        ends: [p_, q, p2, q2],
        other,
    } = pair();
    let not_at_end = TopologyError::VertexNotAtEnd;
    refused(&mut body, (keep, gone), [other, q], not_at_end);
    refused(&mut body, (keep, gone), [p_, other], not_at_end);
    refused(&mut body, (keep, gone), [q, q2], not_at_end);
    refused(&mut body, (keep, gone), [p2, p_], not_at_end);
    // keep's own vertices swapped: nothing compares positions, so this is
    // not seen as halfedges running the same way.
    refused(&mut body, (keep, gone), [q, p_], not_at_end);
    sewn(&mut body, (keep, gone), [p_, q2]);
}

#[test]
fn at_a_shared_vertex_the_other_ones_vertex_at_the_wrong_end_runs_the_same_way() {
    // gone follows keep, so Q and Q' are one vertex, c0.
    let mut body = sheet();
    let [c0, c1, _, c3] = square(&mut body, unit(0.0, 0.0));
    let (keep, gone) = (free(&body, c1, c0), free(&body, c0, c3));
    let same_way = TopologyError::HalfEdgesRunSameWay;
    refused(&mut body, (keep, gone), [c0, c0], same_way);
    refused(&mut body, (keep, gone), [c1, c3], same_way);
    refused(&mut body, (keep, gone), [c0, c3], same_way);
    sewn(&mut body, (keep, gone), [c3, c0]);
}

#[test]
fn a_closed_halfedge_makes_one_vertex_of_all_four_ends() {
    // A tube: a square with its bottom sewn to its top; its left and right
    // free halfedges are then closed, at c0 and c1.
    let tube = |body: &mut Body, z: f64| {
        let [c0, c1, c2, c3] = square(body, unit(0.0, z));
        let (left, right) = (free(body, c0, c3), free(body, c2, c1));
        sewn(body, (free(body, c1, c0), free(body, c3, c2)), [c1, c0]);
        (c0, c1, left, right)
    };
    let not_at_end = TopologyError::VertexNotAtEnd;

    // Both closed.
    let mut body = sheet();
    let (c0, c1, left, right) = tube(&mut body, 0.0);
    refused(&mut body, (left, right), [c0, c1], not_at_end);
    refused(&mut body, (left, right), [c1, c0], not_at_end);
    sewn(&mut body, (left, right), [c1, c1]);

    // keep closed, gone open in another shell: Q' and P' join c0 too, so
    // naming one at either end does not run the same way, but both ends
    // must name one vertex.
    let mut body = sheet();
    let (c0, _, left, _) = tube(&mut body, 0.0);
    let s = square(&mut body, unit(3.0, 0.0));
    let open = free(&body, s[1], s[0]);
    let (q2, p2) = (s[1], s[0]);
    refused(&mut body, (left, open), [q2, c0], not_at_end);
    refused(&mut body, (left, open), [c0, p2], not_at_end);
    refused(&mut body, (left, open), [s[2], s[2]], not_at_end);
    sewn(&mut body, (left, open), [q2, q2]);

    // gone closed, keep open.
    let mut body = sheet();
    let (c0, _, left, _) = tube(&mut body, 0.0);
    let s = square(&mut body, unit(3.0, 0.0));
    let open = free(&body, s[1], s[0]);
    refused(&mut body, (open, left), [s[1], c0], not_at_end);
    sewn(&mut body, (open, left), [c0, c0]);
}
