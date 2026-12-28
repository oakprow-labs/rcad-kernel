//! The refusals of `Body::cut_edge`, P5-7 part 2, and running out of IDs at
//! the number a cut needs, through the public API only. The refusals and ID
//! needs were written before the code; the check that refusals come before
//! running out of IDs, and the count checks after each cut, came after it.
//!
//! Each refusal leaves the body as it was: the same entities, links and
//! handles, and the same record apart from its last ID, since an ID taken
//! before a failure is not given back. Helpers are this file's own.

use geometry::{Curve, Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Vector2};
use numeric::Tolerance;
use rcad_topology::{
    Body, BodyKind, Corner, EdgeGeometry, HalfEdge, Handle, IdSource, StableId, TopologyError,
    Vertex,
};
use std::collections::HashSet;
use std::sync::Arc;
use test_bodies::{block, world};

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

fn is_free(body: &Body, h: Handle<HalfEdge>) -> bool {
    body.halfedges().get(h).unwrap().parent_loop().is_none()
}

/// (V, E, B, S, G), after checking the structure. B is walked from the free
/// halfedges, and G comes from Euler-Poincaré, so it must be a whole number
/// of at least 0.
fn tally(body: &Body) -> [i64; 5] {
    assert_eq!(body.validate_structure(tol()), Ok(()));
    let mut seen = HashSet::new();
    let mut b = 0;
    for (h, _) in body.halfedges().iter() {
        if is_free(body, h) && seen.insert(h) {
            let mut at = body.halfedges().get(h).unwrap().next();
            while at != h {
                assert!(seen.insert(at), "boundary cycle does not close");
                at = body.halfedges().get(at).unwrap().next();
            }
            b += 1;
        }
    }
    let n = |len: usize| i64::try_from(len).unwrap();
    let [v, e, f, l, s] = [
        n(body.vertices().len()),
        n(body.edges().len()),
        n(body.faces().len()),
        n(body.loops().len()),
        n(body.shells().len()),
    ];
    let twice = 2 * s - (v - e + f + b - (l - f));
    assert!(twice >= 0 && twice % 2 == 0, "2G is {twice}");
    [v, e, b, s, twice / 2]
}

/// Cuts `keep`, expecting it to succeed and change (V, E, B, S, G) by
/// `change`.
fn cut(body: &mut Body, keep: Handle<HalfEdge>, change: [i64; 5]) -> Handle<HalfEdge> {
    let before = tally(body);
    let g = body.cut_edge(keep).unwrap();
    let expected: Vec<_> = before.iter().zip(change).map(|(x, d)| x + d).collect();
    assert_eq!(tally(body).to_vec(), expected, "(V, E, B, S, G)");
    g
}

/// The one free halfedge from `from` to `to`.
fn free(body: &Body, from: Handle<Vertex>, to: Handle<Vertex>) -> Handle<HalfEdge> {
    let found: Vec<_> = body
        .halfedges()
        .iter()
        .map(|(h, _)| h)
        .filter(|&h| is_free(body, h) && origin(body, h) == from)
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
    let back = body.halfedges().get(twin(body, front)).unwrap();
    let face = body
        .loops()
        .get(back.parent_loop().unwrap())
        .unwrap()
        .face();
    body.remove_face(face).unwrap();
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

fn unit(x: f64) -> [Point3; 4] {
    [
        p(x, 0.0, 0.0),
        p(x + 1.0, 0.0, 0.0),
        p(x + 1.0, 1.0, 0.0),
        p(x, 1.0, 0.0),
    ]
}

fn sheet() -> Body {
    let mut body = Body::new(IdSource::new());
    body.set_kind(BodyKind::Sheet);
    body
}

/// Two unit squares sewn along x = 1, returning the sewn halfedge on the
/// first square's face. Cutting it splits both vertices and the shell.
fn sewn_pair() -> (Body, Handle<HalfEdge>) {
    let mut body = sheet();
    let a = square(&mut body, unit(0.0));
    let b = square(&mut body, unit(1.0));
    let keep = free(&body, a[2], a[1]);
    let gone = free(&body, b[0], b[3]);
    let sewn = body.sew_edges(keep, gone, [a[2], a[1]], None).unwrap();
    (body, sewn)
}

/// Everything an operator must leave as it was when it refuses, handles
/// included, and the record without its last ID.
fn state(body: &Body) -> String {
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
        let curve = std::ptr::from_ref(e.curve()).cast::<()>();
        all.push(format!(
            "{h:?} {id:?} {:?} {curve:?} {:?}",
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
    let mut record = body.record().unwrap();
    record.last_id = None;
    all.push(format!("{record:?}"));
    all.join("\n")
}

/// Cuts, expecting `error`, and the body as it was.
fn refused(body: &mut Body, keep: Handle<HalfEdge>, error: TopologyError) {
    let before = state(body);
    assert_eq!(body.cut_edge(keep).map(|_| ()), Err(error));
    assert_eq!(state(body), before);
}

/// `body` loaded again from its record with exactly `left` IDs to give out,
/// with the halfedge that has `keep`'s ID.
fn with_ids_left(body: &Body, keep: Handle<HalfEdge>, left: u64) -> (Body, Handle<HalfEdge>) {
    let mut record = body.record().unwrap();
    record.last_id = StableId::new(u64::MAX - left);
    let loaded = Body::from_record(&record, IdSource::new(), tol()).unwrap();
    let id = body.halfedges().id(keep).unwrap();
    let keep = loaded.halfedges().handle(id).unwrap();
    (loaded, keep)
}

// ---------------------------------------------------------------- refusals

#[test]
fn a_halfedge_no_longer_in_the_body_is_stale() {
    let mut body = sheet();
    let a = square(&mut body, unit(0.0));
    let b = square(&mut body, unit(1.0));
    let keep = free(&body, a[2], a[1]);
    let gone = free(&body, b[0], b[3]);
    let across = twin(&body, keep);
    body.sew_edges(keep, gone, [a[2], a[1]], None).unwrap();
    refused(&mut body, keep, TopologyError::StaleHandle);
    refused(&mut body, gone, TopologyError::StaleHandle);
    // The halfedge that was across from the stale one is cut.
    cut(&mut body, across, [2, 1, 1, 1, 0]);
}

#[test]
fn a_free_halfedge_is_refused_and_the_halfedge_across_from_it_would_leave_a_wire() {
    let mut body = sheet();
    let c = square(&mut body, unit(0.0));
    for i in 0..4 {
        let free_side = free(&body, c[(i + 1) % 4], c[i]);
        let on_face = twin(&body, free_side);
        assert!(!is_free(&body, on_face));
        refused(&mut body, free_side, TopologyError::FreeHalfEdge);
        refused(&mut body, on_face, TopologyError::EdgeWouldBeWire);
    }
}

#[test]
fn an_edge_with_faces_on_both_sides_is_cut_once_and_its_halves_are_refused() {
    let (mut body, sewn) = sewn_pair();
    let across = twin(&body, sewn);
    let g = cut(&mut body, sewn, [2, 1, 1, 1, 0]);
    let k = twin(&body, sewn);
    refused(&mut body, sewn, TopologyError::EdgeWouldBeWire);
    refused(&mut body, across, TopologyError::EdgeWouldBeWire);
    refused(&mut body, g, TopologyError::FreeHalfEdge);
    refused(&mut body, k, TopologyError::FreeHalfEdge);
}

#[test]
fn the_refusals_come_before_running_out_of_ids() {
    let mut body = sheet();
    let c = square(&mut body, unit(0.0));
    let free_side = free(&body, c[1], c[0]);
    let (mut loaded, free_side) = with_ids_left(&body, free_side, 0);
    let on_face = twin(&loaded, free_side);
    refused(&mut loaded, free_side, TopologyError::FreeHalfEdge);
    refused(&mut loaded, on_face, TopologyError::EdgeWouldBeWire);
}

// ---------------------------------------------------------------- IDs

/// Cuts `keep` with every number of IDs left below `needed`, expecting
/// `IdsExhausted` and the body as it was, then with exactly `needed`,
/// expecting the cut to use them all and change (V, E, B, S, G) by `change`.
fn needs_ids(body: &Body, keep: Handle<HalfEdge>, needed: u64, change: [i64; 5]) {
    for left in 0..needed {
        let (mut loaded, keep) = with_ids_left(body, keep, left);
        refused(&mut loaded, keep, TopologyError::IdsExhausted);
    }
    let (mut loaded, keep) = with_ids_left(body, keep, needed);
    let before = loaded.record().unwrap().last_id.unwrap().get();
    cut(&mut loaded, keep, change);
    let after = loaded.record().unwrap().last_id.unwrap().get();
    assert_eq!((before, after), (u64::MAX - needed, u64::MAX));
}

#[test]
fn an_interior_edge_needs_three_ids() {
    let body = block([1.0, 1.0, 1.0], &world(), tol()).unwrap().body;
    let keep = body.halfedges().iter().map(|(h, _)| h).next().unwrap();
    needs_ids(&body, keep, 3, [0, 1, 1, 0, 0]);
}

#[test]
fn a_bridge_with_two_boundary_ends_needs_six_ids() {
    let (body, sewn) = sewn_pair();
    needs_ids(&body, sewn, 6, [2, 1, 1, 1, 0]);
    let across = twin(&body, sewn);
    needs_ids(&body, across, 6, [2, 1, 1, 1, 0]);
}

#[test]
fn a_seam_with_two_boundary_ends_needs_five_ids() {
    let mut body = sheet();
    let c = square(&mut body, unit(0.0));
    let (keep, gone) = (free(&body, c[1], c[0]), free(&body, c[3], c[2]));
    let seam = body.sew_edges(keep, gone, [c[1], c[0]], None).unwrap();
    needs_ids(&body, seam, 5, [2, 1, -1, 0, 0]);
}
