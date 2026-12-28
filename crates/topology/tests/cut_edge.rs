//! `Body::cut_edge`, P5-7 part 2, through the public API only. The cases
//! were written before the code; the round trips at the end, the plan's "sew
//! then cut" oracle (part 2b), were added after both operators existed.
//!
//! Counts are (V, E, F, L, S, B, G): B is the number of cycles of free
//! halfedges, walked, and G is solved from
//! `V - E + F + B - (L - F) - 2(S - G) = 0`, never read from the body. Each
//! case states the change it expects in V, E, B, S and G, worked out by hand;
//! a cut never changes F or L. The refusals and running out of IDs are in
//! `cut_edge_boundaries.rs`. Helpers are this file's own; most are copies of
//! those in `sew_edges.rs`.

use geometry::{Curve, Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Vector2};
use numeric::Tolerance;
use rcad_topology::{
    Body, BodyKind, Corner, Edge, EdgeGeometry, Face, HalfEdge, Handle, IdSource, LoopBoundary,
    Shell, Vertex,
};
use std::collections::{HashMap, HashSet};
use std::sync::Arc;
use test_bodies::{block, world};

fn tol() -> Tolerance {
    Tolerance::default()
}

// ---------------------------------------------------------------- geometry

/// The plane through `c[0]` that the corners wind anticlockwise about.
fn frame_of(c: &[Point3; 4]) -> Frame {
    let x = c[1] - c[0];
    Frame::new(c[0], x.cross(c[3] - c[0]), x, tol()).unwrap()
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

// ---------------------------------------------------------------- reading

fn twin(body: &Body, h: Handle<HalfEdge>) -> Handle<HalfEdge> {
    body.halfedges().get(h).unwrap().twin()
}

fn next(body: &Body, h: Handle<HalfEdge>) -> Handle<HalfEdge> {
    body.halfedges().get(h).unwrap().next()
}

fn origin(body: &Body, h: Handle<HalfEdge>) -> Handle<Vertex> {
    body.halfedges().get(h).unwrap().origin()
}

fn end(body: &Body, h: Handle<HalfEdge>) -> Handle<Vertex> {
    origin(body, twin(body, h))
}

fn position(body: &Body, v: Handle<Vertex>) -> Point3 {
    body.vertices().get(v).unwrap().position()
}

fn is_free(body: &Body, h: Handle<HalfEdge>) -> bool {
    body.halfedges().get(h).unwrap().parent_loop().is_none()
}

fn face_of(body: &Body, h: Handle<HalfEdge>) -> Handle<Face> {
    let bound = body.halfedges().get(h).unwrap().parent_loop().unwrap();
    body.loops().get(bound).unwrap().face()
}

fn shell_of(body: &Body, h: Handle<HalfEdge>) -> Handle<Shell> {
    body.faces().get(face_of(body, h)).unwrap().shell()
}

fn edge_of(body: &Body, h: Handle<HalfEdge>) -> Handle<Edge> {
    body.halfedges().get(h).unwrap().edge()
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

/// The one free halfedge from `from` to `to`.
fn free(body: &Body, from: Handle<Vertex>, to: Handle<Vertex>) -> Handle<HalfEdge> {
    let found: Vec<_> = body
        .halfedges()
        .iter()
        .map(|(h, _)| h)
        .filter(|&h| is_free(body, h) && origin(body, h) == from && end(body, h) == to)
        .collect();
    assert_eq!(found.len(), 1, "one free halfedge from {from:?} to {to:?}");
    found[0]
}

/// Every halfedge on a face.
fn on_faces(body: &Body) -> Vec<Handle<HalfEdge>> {
    let all = body.halfedges().iter().map(|(h, _)| h);
    all.filter(|&h| !is_free(body, h)).collect()
}

/// (V, E, F, L, S, B, G). Checks the structure first, and that the formula
/// gives a whole G of at least 0.
fn tally(body: &Body) -> [i64; 7] {
    assert_eq!(body.validate_structure(tol()), Ok(()));
    let mut seen = HashSet::new();
    let mut b = 0;
    for (h, _) in body.halfedges().iter() {
        if is_free(body, h) && !seen.contains(&h) {
            seen.extend(cycle(body, h));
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
    [v, e, f, l, s, b, twice / 2]
}

fn changed(before: [i64; 7], change: [i64; 5]) -> [i64; 7] {
    let [dv, de, db, ds, dg] = change;
    let [v, e, f, l, s, b, g] = before;
    [v + dv, e + de, f, l, s + ds, b + db, g + dg]
}

/// Cuts, and checks the change in (V, E, B, S, G), that F and L stay, and
/// what every cut promises: `keep` and its edge stay, its start keeps its
/// vertex (and its end too, for an edge that was open), the halfedge
/// returned is the new free twin of the halfedge across, running the way
/// `keep` does between the same positions, and `keep`'s new twin is free.
fn cut_expecting(body: &mut Body, keep: Handle<HalfEdge>, change: [i64; 5]) -> Handle<HalfEdge> {
    let before = tally(body);
    let (across, edge) = (twin(body, keep), edge_of(body, keep));
    let (p, q) = (origin(body, keep), end(body, keep));
    let (at_p, at_q) = (position(body, p), position(body, q));
    let g = body.cut_edge(keep).unwrap();
    assert_eq!(
        tally(body),
        changed(before, change),
        "(V, E, F, L, S, B, G)"
    );
    assert_eq!(edge_of(body, keep), edge);
    assert_eq!(origin(body, keep), p);
    if p != q {
        assert_eq!(end(body, keep), q);
    }
    assert!(is_free(body, g) && is_free(body, twin(body, keep)));
    assert_eq!(twin(body, g), across);
    assert_eq!(twin(body, across), g);
    assert_ne!(edge_of(body, g), edge);
    assert_eq!(edge_of(body, across), edge_of(body, g));
    assert_eq!(position(body, origin(body, g)), at_p);
    assert_eq!(position(body, end(body, g)), at_q);
    g
}

/// Sews, and checks the change in (V, E, B, S, G).
fn sew_expecting(
    body: &mut Body,
    keep: Handle<HalfEdge>,
    gone: Handle<HalfEdge>,
    survivors: [Handle<Vertex>; 2],
    change: [i64; 5],
) -> Handle<HalfEdge> {
    let before = tally(body);
    let sewn = body.sew_edges(keep, gone, survivors, None).unwrap();
    assert_eq!(
        tally(body),
        changed(before, change),
        "(V, E, F, L, S, B, G)"
    );
    sewn
}

// ---------------------------------------------------------------- bodies

struct Square {
    face: Handle<Face>,
    /// The vertices at the corners given, in that order.
    corners: [Handle<Vertex>; 4],
}

/// A sheet of one face with a free boundary, on the plane the corners wind
/// anticlockwise about, its loop running through the corners in order.
fn square(body: &mut Body, c: [Point3; 4]) -> Square {
    let frame = frame_of(&c);
    let side = ParameterRange::new(-100.0, 100.0).unwrap();
    let plane = Arc::new(Plane::new(frame, side, side, tol()).unwrap());
    let outer = body.make_vertex_face_shell(c[0], plane).unwrap();
    let start = Corner::LoneVertex(outer);
    let first = body
        .make_edge_vertex(start, c[1], segment(&frame, c[0], c[1]))
        .unwrap();
    let mut last = first;
    for i in 1..3 {
        let at = Corner::Before(twin(body, last));
        last = body
            .make_edge_vertex(at, c[i + 1], segment(&frame, c[i], c[i + 1]))
            .unwrap();
    }
    let (from, to) = (Corner::Before(twin(body, last)), Corner::Before(first));
    let front = body
        .make_edge_face(from, to, segment(&frame, c[3], c[0]), None)
        .unwrap();
    body.remove_face(face_of(body, twin(body, front))).unwrap();
    let face = face_of(body, front);
    let corners = c.map(|p| {
        let found = cycle(body, front).into_iter().map(|h| origin(body, h));
        found.into_iter().find(|&v| position(body, v) == p).unwrap()
    });
    Square { face, corners }
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// The unit square in z = `z`.
fn unit(z: f64) -> [Point3; 4] {
    [
        p(0.0, 0.0, z),
        p(1.0, 0.0, z),
        p(1.0, 1.0, z),
        p(0.0, 1.0, z),
    ]
}

/// The unit square beside it, from x = 1 to 2.
fn beside() -> [Point3; 4] {
    [
        p(1.0, 0.0, 0.0),
        p(2.0, 0.0, 0.0),
        p(2.0, 1.0, 0.0),
        p(1.0, 1.0, 0.0),
    ]
}

fn sheet() -> Body {
    let mut body = Body::new(IdSource::new());
    body.set_kind(BodyKind::Sheet);
    body
}

/// A square with its bottom edge sewn to its top: an open tube with two
/// boundaries, each one closed free halfedge. Returns the square, the seam
/// (on the square's face), and the free halfedges on its left and right,
/// now closed.
fn tube(body: &mut Body, z: f64) -> (Square, Handle<HalfEdge>, [Handle<HalfEdge>; 2]) {
    let s = square(body, unit(z));
    let [c0, c1, c2, c3] = s.corners;
    let (left, right) = (free(body, c0, c3), free(body, c2, c1));
    let (keep, gone) = (free(body, c1, c0), free(body, c3, c2));
    let seam = sew_expecting(body, keep, gone, [c1, c0], [-2, -1, 1, 0, 0]);
    (s, seam, [left, right])
}

/// A unit block with the faces whose corners are all at one of `zs` removed.
fn block_without(zs: &[f64]) -> Body {
    let mut body = block([1.0, 1.0, 1.0], &world(), tol()).unwrap().body;
    let caps: Vec<_> = body
        .faces()
        .iter()
        .map(|(f, _)| f)
        .filter(|&f| {
            let outer = body.faces().get(f).unwrap().outer_loop();
            let LoopBoundary::HalfEdges(start) = body.loops().get(outer).unwrap().boundary() else {
                return false;
            };
            let at = |h| position(&body, origin(&body, h)).z;
            let round = cycle(&body, start);
            zs.iter().any(|&z| round.iter().all(|&h| at(h) == z))
        })
        .collect();
    assert_eq!(caps.len(), zs.len());
    body.remove_faces(&caps).unwrap();
    body.set_kind(BodyKind::Sheet);
    body
}

/// The halfedges on faces that run between z = 0 and z = 1.
fn upright(body: &Body) -> Vec<Handle<HalfEdge>> {
    let z = |v| position(body, v).z;
    let all = on_faces(body).into_iter();
    all.filter(|&h| z(origin(body, h)) != z(end(body, h)))
        .collect()
}

// ---------------------------------------------------------------- the cases

#[test]
fn an_interior_edge_opens_a_slit_and_no_vertex_splits() {
    let count = on_faces(&block_without(&[])).len();
    assert_eq!(count, 24);
    for i in 0..count {
        let mut body = block_without(&[]);
        let keep = on_faces(&body)[i];
        let g = cut_expecting(&mut body, keep, [0, 1, 1, 0, 0]);
        assert_eq!(tally(&body), [8, 13, 6, 6, 1, 1, 0]);
        assert_eq!(cycle(&body, g), [g, twin(&body, keep)]);
    }
}

#[test]
fn a_boundary_end_splits_and_an_interior_end_does_not() {
    let body = block_without(&[1.0]);
    assert_eq!(tally(&body), [8, 12, 5, 5, 1, 1, 0]);
    let count = upright(&body).len();
    assert_eq!(count, 8);
    for i in 0..count {
        let mut body = block_without(&[1.0]);
        let keep = upright(&body)[i];
        let g = cut_expecting(&mut body, keep, [1, 1, 0, 0, 0]);
        // g runs the way keep does: they meet at z = 0 and part at z = 1.
        let ends = |h| [origin(&body, h), end(&body, h)];
        for (ours, theirs) in ends(keep).into_iter().zip(ends(g)) {
            let low = position(&body, ours).z == 0.0;
            assert_eq!(ours == theirs, low);
        }
    }
}

#[test]
fn two_boundary_ends_on_two_boundaries_join_them() {
    let body = block_without(&[0.0, 1.0]);
    assert_eq!(tally(&body), [8, 12, 4, 4, 1, 2, 0]);
    let count = upright(&body).len();
    assert_eq!(count, 8);
    for i in 0..count {
        let mut body = block_without(&[0.0, 1.0]);
        let keep = upright(&body)[i];
        cut_expecting(&mut body, keep, [2, 1, -1, 0, 0]);
        assert_eq!(tally(&body), [10, 13, 4, 4, 1, 1, 0]);
    }
}

#[test]
fn a_bridge_splits_the_shell_and_keeps_face_keeps_it() {
    for keeps_first in [true, false] {
        let mut body = sheet();
        let a = square(&mut body, unit(0.0));
        let b = square(&mut body, beside());
        let keep = free(&body, a.corners[2], a.corners[1]);
        let gone = free(&body, b.corners[0], b.corners[3]);
        let ends = [a.corners[2], a.corners[1]];
        let sewn = sew_expecting(&mut body, keep, gone, ends, [-2, -1, -1, -1, 0]);
        let shell = shell_of(&body, sewn);
        let id = body.shells().id(shell).unwrap();
        let (keep, (mine, theirs)) = if keeps_first {
            (sewn, (a.face, b.face))
        } else {
            (twin(&body, sewn), (b.face, a.face))
        };
        cut_expecting(&mut body, keep, [2, 1, 1, 1, 0]);
        assert_eq!(tally(&body), [8, 8, 2, 2, 2, 2, 0]);
        assert_eq!(body.shells().id(shell), Ok(id));
        assert_eq!(body.shells().get(shell).unwrap().faces(), [mine]);
        let other = body.faces().get(theirs).unwrap().shell();
        assert_ne!(other, shell);
        assert_eq!(body.shells().get(other).unwrap().faces(), [theirs]);
    }
}

#[test]
fn a_split_shell_keeps_the_order_of_its_faces() {
    for from_a in [false, true] {
        // Three squares in a row, sewn into one shell as [c, a, b]; the edge
        // between a and b is a bridge.
        let mut body = sheet();
        let a = square(&mut body, unit(0.0));
        let b = square(&mut body, beside());
        let shifted = beside().map(|c| p(c.x + 1.0, c.y, c.z));
        let c = square(&mut body, shifted);
        let ab = free(&body, a.corners[2], a.corners[1]);
        let ba = free(&body, b.corners[0], b.corners[3]);
        let ends = [a.corners[2], a.corners[1]];
        let first = sew_expecting(&mut body, ab, ba, ends, [-2, -1, -1, -1, 0]);
        let cb = free(&body, c.corners[0], c.corners[3]);
        let bc = free(&body, b.corners[2], b.corners[1]);
        let ends = [c.corners[0], c.corners[3]];
        sew_expecting(&mut body, cb, bc, ends, [-2, -1, -1, -1, 0]);
        let shell = shell_of(&body, first);
        let faces = |body: &Body, s| body.shells().get(s).unwrap().faces().to_vec();
        assert_eq!(faces(&body, shell), [c.face, a.face, b.face]);
        // The part with keep's face stays; the other leaves, in its order.
        let (keep, stay, leave) = if from_a {
            (first, vec![a.face], vec![c.face, b.face])
        } else {
            (twin(&body, first), vec![c.face, b.face], vec![a.face])
        };
        cut_expecting(&mut body, keep, [2, 1, 1, 1, 0]);
        assert_eq!(faces(&body, shell), stay);
        let other = body.faces().get(leave[0]).unwrap().shell();
        assert_ne!(other, shell);
        assert_eq!(faces(&body, other), leave);
    }
}

#[test]
fn a_seam_cut_opens_a_tube_into_a_square() {
    for side in [true, false] {
        let mut body = sheet();
        let (_, seam, _) = tube(&mut body, 0.0);
        assert_eq!(face_of(&body, seam), face_of(&body, twin(&body, seam)));
        let keep = if side { seam } else { twin(&body, seam) };
        cut_expecting(&mut body, keep, [2, 1, -1, 0, 0]);
        assert_eq!(tally(&body), [4, 4, 1, 1, 1, 1, 0]);
    }
}

#[test]
fn a_closed_interior_edge_splits_its_vertex_in_two() {
    for pick in 0..4 {
        let mut body = sheet();
        let (s, _, [left, right]) = tube(&mut body, 0.0);
        let at = s.corners[0];
        sew_expecting(&mut body, left, right, [at, at], [-1, -1, -2, 0, 1]);
        assert_eq!(tally(&body), [1, 2, 1, 1, 1, 0, 1]);
        let keep = on_faces(&body)[pick];
        assert_eq!(origin(&body, keep), end(&body, keep));
        let g = cut_expecting(&mut body, keep, [1, 1, 2, 0, -1]);
        assert_eq!(tally(&body), [2, 3, 1, 1, 1, 2, 0]);
        let k = twin(&body, keep);
        assert_eq!((cycle(&body, g), cycle(&body, k)), (vec![g], vec![k]));
        assert_ne!(origin(&body, g), origin(&body, k));
    }
}

#[test]
fn a_closed_edge_on_a_boundary_splits_its_vertex_in_three() {
    for (closed_keeps, side) in [(true, true), (true, false), (false, true), (false, false)] {
        let mut body = sheet();
        let (t, _, [left, _]) = tube(&mut body, 0.0);
        let s = square(&mut body, unit(5.0));
        let open = free(&body, s.corners[1], s.corners[0]);
        let (keep, gone, at) = if closed_keeps {
            (left, open, t.corners[0])
        } else {
            (open, left, s.corners[0])
        };
        let sewn = sew_expecting(&mut body, keep, gone, [at, at], [-2, -1, -1, -1, 0]);
        assert_eq!(origin(&body, sewn), end(&body, sewn));
        let keep = if side { sewn } else { twin(&body, sewn) };
        cut_expecting(&mut body, keep, [2, 1, 1, 1, 0]);
        assert_eq!(tally(&body), [6, 7, 2, 2, 2, 3, 0]);
    }
}

#[test]
fn a_spur_opens_into_a_slit_with_no_vertex_split() {
    for side in [true, false] {
        let mut body = block_without(&[]);
        let corner = on_faces(&body)[0];
        let from = position(&body, origin(&body, corner));
        let to = p(from.x + 0.25, from.y + 0.25, from.z + 0.25);
        let frame = frame_of(&[from, p(from.x + 1.0, from.y, from.z), to, to]);
        let spur = body
            .make_edge_vertex(Corner::Before(corner), to, segment(&frame, from, to))
            .unwrap();
        assert_eq!(face_of(&body, spur), face_of(&body, twin(&body, spur)));
        let keep = if side { spur } else { twin(&body, spur) };
        let g = cut_expecting(&mut body, keep, [0, 1, 1, 0, 0]);
        assert_eq!(cycle(&body, g).len(), 2);
    }
}

// ---------------------------------------------------------------- what the new edge gets

#[test]
fn the_new_edge_shares_the_curve_and_its_own_halfedge_runs_the_curves_way() {
    let mut seen = [0, 0];
    for i in 0..24 {
        let mut body = block_without(&[]);
        let keep = on_faces(&body)[i];
        let (across, edge) = (twin(&body, keep), edge_of(&body, keep));
        let own = body.edges().get(edge).unwrap().halfedge();
        let runs = |body: &Body, h| (origin(body, h), end(body, h));
        let way = runs(&body, own);
        let curve = |body: &Body, e| {
            let c: &dyn Curve = body.edges().get(e).unwrap().curve();
            std::ptr::from_ref(c).cast::<()>()
        };
        let shared = curve(&body, edge);
        let g = cut_expecting(&mut body, keep, [0, 1, 1, 0, 0]);
        let k = twin(&body, keep);
        let new = edge_of(&body, g);
        assert_eq!((curve(&body, edge), curve(&body, new)), (shared, shared));
        let (own_kept, own_new) = (
            body.edges().get(edge).unwrap().halfedge(),
            body.edges().get(new).unwrap().halfedge(),
        );
        if own == keep {
            assert_eq!((own_kept, own_new), (keep, g));
        } else {
            assert_eq!(own, across);
            assert_eq!((own_kept, own_new), (k, across));
        }
        assert_eq!(runs(&body, own_kept), way);
        assert_eq!(runs(&body, own_new), way);
        seen[usize::from(own == keep)] += 1;
    }
    assert_eq!(seen, [12, 12]);
}

#[test]
fn the_new_edge_and_split_vertices_copy_the_stored_tolerances() {
    for stored in [None, Some(2e-6)] {
        let mut body = sheet();
        let (s, seam, _) = tube(&mut body, 0.0);
        let edge = edge_of(&body, seam);
        body.set_edge_tolerance(edge, stored).unwrap();
        for v in [s.corners[0], s.corners[1]] {
            body.set_vertex_tolerance(v, stored).unwrap();
        }
        let g = cut_expecting(&mut body, seam, [2, 1, -1, 0, 0]);
        assert_eq!(
            body.edges().get(edge_of(&body, g)).unwrap().tolerance(),
            stored
        );
        assert_eq!(body.edges().get(edge).unwrap().tolerance(), stored);
        assert_eq!(body.vertices().len(), 4);
        for (_, vertex) in body.vertices().iter() {
            assert_eq!(vertex.tolerance(), stored);
        }
    }
}

#[test]
fn the_cut_edge_keeps_its_id_and_everything_made_is_new() {
    let mut body = sheet();
    let a = square(&mut body, unit(0.0));
    let b = square(&mut body, beside());
    let keep = free(&body, a.corners[2], a.corners[1]);
    let gone = free(&body, b.corners[0], b.corners[3]);
    let sewn = sew_expecting(
        &mut body,
        keep,
        gone,
        [a.corners[2], a.corners[1]],
        [-2, -1, -1, -1, 0],
    );
    let edge = edge_of(&body, sewn);
    let edge_id = body.edges().id(edge).unwrap();
    let vertex_ids: Vec<_> = body
        .vertices()
        .iter()
        .map(|(v, _)| (v, body.vertices().id(v).unwrap()))
        .collect();
    let last = body.record().unwrap().last_id.unwrap();

    let g = cut_expecting(&mut body, sewn, [2, 1, 1, 1, 0]);
    assert_eq!(body.edges().id(edge), Ok(edge_id));
    for (v, id) in vertex_ids {
        assert_eq!(body.vertices().id(v), Ok(id));
    }
    let k = twin(&body, sewn);
    let mut made = vec![
        body.halfedges().id(g).unwrap(),
        body.halfedges().id(k).unwrap(),
        body.edges().id(edge_of(&body, g)).unwrap(),
        body.shells().id(shell_of(&body, twin(&body, g))).unwrap(),
    ];
    let old_vertices = [a.corners[2], a.corners[1]];
    for (v, _) in body.vertices().iter() {
        let id = body.vertices().id(v).unwrap();
        if id > last {
            made.push(id);
            assert!(!old_vertices.contains(&v));
        }
    }
    assert_eq!(made.len(), 6);
    assert!(made.iter().all(|&id| id > last));
    let distinct: HashSet<_> = made.iter().collect();
    assert_eq!(distinct.len(), 6);
}

// ---------------------------------------------------------------- round trips

fn negated(change: [i64; 5]) -> [i64; 5] {
    change.map(|d| -d)
}

/// The links of a body, with halfedges and vertices numbered by a walk over
/// `next` and `twin` from the halfedge each loop names, taking faces and
/// loops in handle order. Leaves out what a sew followed by a cut need not
/// give back: handles and IDs of halfedges, edges, vertices and shells,
/// positions, geometry, tolerances, which halfedge is an edge's own or a
/// vertex's outgoing, and the order of faces in a shell.
fn shape(body: &Body) -> String {
    let mut number: HashMap<Handle<HalfEdge>, usize> = HashMap::new();
    let mut order = Vec::new();
    for (_, face) in body.faces().iter() {
        let loops = std::iter::once(face.outer_loop()).chain(face.inner_loops().iter().copied());
        for bound in loops {
            let LoopBoundary::HalfEdges(start) = body.loops().get(bound).unwrap().boundary() else {
                continue;
            };
            let mut todo = vec![start];
            while let Some(h) = todo.pop() {
                if number.contains_key(&h) {
                    continue;
                }
                number.insert(h, order.len());
                order.push(h);
                todo.push(twin(body, h));
                todo.push(next(body, h));
            }
        }
    }
    assert_eq!(
        order.len(),
        body.halfedges().len(),
        "every halfedge reached"
    );
    let mut vertex: HashMap<Handle<Vertex>, usize> = HashMap::new();
    for &h in &order {
        let count = vertex.len();
        vertex.entry(origin(body, h)).or_insert(count);
    }
    assert_eq!(vertex.len(), body.vertices().len(), "every vertex reached");
    let n = |h: Handle<HalfEdge>| number[&h];
    let halfedges: Vec<_> = order
        .iter()
        .map(|&h| {
            let halfedge = body.halfedges().get(h).unwrap();
            (
                n(halfedge.next()),
                n(halfedge.prev()),
                n(halfedge.twin()),
                vertex[&halfedge.origin()],
                halfedge.parent_loop(),
            )
        })
        .collect();
    let loops: Vec<_> = body
        .loops()
        .iter()
        .map(|(l, bound)| match bound.boundary() {
            LoopBoundary::HalfEdges(h) => (l, bound.face(), n(h)),
            LoopBoundary::Vertex(_) => panic!("a loop with no edges"),
        })
        .collect();
    let mut shells: Vec<String> = body
        .shells()
        .iter()
        .map(|(_, shell)| {
            let mut faces: Vec<_> = shell.faces().iter().map(|f| format!("{f:?}")).collect();
            faces.sort();
            faces.join(" ")
        })
        .collect();
    shells.sort();
    let faces: Vec<_> = body
        .faces()
        .iter()
        .map(|(f, face)| (f, face.outer_loop(), face.inner_loops().to_vec()))
        .collect();
    format!("{halfedges:?} {loops:?} {faces:?} {shells:?}")
}

/// Sews, cuts the sewn edge from `keep`'s side, and checks that the counts
/// and the shape are back.
fn sew_then_cut(
    mut body: Body,
    keep: Handle<HalfEdge>,
    gone: Handle<HalfEdge>,
    survivors: [Handle<Vertex>; 2],
    change: [i64; 5],
    note: &str,
) {
    let (before, form) = (tally(&body), shape(&body));
    let sewn = sew_expecting(&mut body, keep, gone, survivors, change);
    cut_expecting(&mut body, sewn, negated(change));
    assert_eq!(tally(&body), before, "{note}");
    assert_eq!(shape(&body), form, "{note}");
}

#[test]
fn every_kind_of_sew_is_undone_by_a_cut() {
    let mut body = sheet();
    let a = square(&mut body, unit(0.0));
    let b = square(&mut body, beside());
    let keep = free(&body, a.corners[2], a.corners[1]);
    let gone = free(&body, b.corners[0], b.corners[3]);
    let ends = [b.corners[3], a.corners[1]];
    sew_then_cut(body, keep, gone, ends, [-2, -1, -1, -1, 0], "two shells");

    let mut body = sheet();
    let [c0, c1, c2, c3] = square(&mut body, unit(0.0)).corners;
    let (keep, gone) = (free(&body, c1, c0), free(&body, c3, c2));
    sew_then_cut(body, keep, gone, [c2, c0], [-2, -1, 1, 0, 0], "one cycle");

    let mut body = sheet();
    let [c0, c1, _, c3] = square(&mut body, unit(0.0)).corners;
    let (keep, gone) = (free(&body, c1, c0), free(&body, c0, c3));
    sew_then_cut(
        body,
        keep,
        gone,
        [c1, c0],
        [-1, -1, 0, 0, 0],
        "a fan closes",
    );

    let mut body = sheet();
    let [c0, c1, c2, c3] = square(&mut body, unit(0.0)).corners;
    let (down, up) = (free(&body, c2, c1), free(&body, c3, c2));
    let (keep, gone) = (free(&body, c1, c0), free(&body, c0, c3));
    sew_expecting(&mut body, keep, gone, [c1, c0], [-1, -1, 0, 0, 0]);
    sew_then_cut(
        body,
        down,
        up,
        [c2, c1],
        [0, -1, -1, 0, 0],
        "a cycle of two",
    );

    let body = block_without(&[0.0, 1.0]);
    let at_z = |body: &Body, z: f64| {
        let mut all = body.halfedges().iter().map(|(h, _)| h);
        all.find(|&h| is_free(body, h) && position(body, origin(body, h)).z == z)
            .unwrap()
    };
    let (keep, gone) = (at_z(&body, 1.0), at_z(&body, 0.0));
    let ends = [origin(&body, keep), end(&body, keep)];
    sew_then_cut(body, keep, gone, ends, [-2, -1, -1, 0, 1], "a handle");

    for closed_keeps in [true, false] {
        let mut body = sheet();
        let (t, _, [left, _]) = tube(&mut body, 0.0);
        let s = square(&mut body, unit(5.0));
        let open = free(&body, s.corners[1], s.corners[0]);
        let (keep, gone, at) = if closed_keeps {
            (left, open, t.corners[0])
        } else {
            (open, left, s.corners[0])
        };
        sew_then_cut(
            body,
            keep,
            gone,
            [at, at],
            [-2, -1, -1, -1, 0],
            "closed and open",
        );
    }

    let mut body = sheet();
    let (_, _, [left, _]) = tube(&mut body, 0.0);
    let (b, _, [_, right]) = tube(&mut body, 5.0);
    let at = b.corners[1];
    sew_then_cut(
        body,
        right,
        left,
        [at, at],
        [-1, -1, -2, -1, 0],
        "two tubes",
    );

    let mut body = sheet();
    let (s, _, [left, right]) = tube(&mut body, 0.0);
    let at = s.corners[0];
    sew_then_cut(body, left, right, [at, at], [-1, -1, -2, 0, 1], "a torus");
}

/// Cuts `keep`'s edge, sews it again with `keep`'s vertices, and checks
/// that the counts and the shape are back and `keep` is on the sewn edge.
fn cut_then_sew(mut body: Body, keep: Handle<HalfEdge>, change: [i64; 5], note: &str) {
    let (before, form) = (tally(&body), shape(&body));
    let (p, q) = (origin(&body, keep), end(&body, keep));
    let edge = edge_of(&body, keep);
    let g = cut_expecting(&mut body, keep, change);
    let k = twin(&body, keep);
    let sewn = sew_expecting(&mut body, k, g, [q, p], negated(change));
    assert_eq!(sewn, keep, "{note}");
    assert_eq!(edge_of(&body, keep), edge, "{note}");
    assert_eq!(tally(&body), before, "{note}");
    assert_eq!(shape(&body), form, "{note}");
}

#[test]
fn every_kind_of_cut_is_undone_by_a_sew() {
    for i in [0, 5, 11, 23] {
        let body = block_without(&[]);
        let keep = on_faces(&body)[i];
        cut_then_sew(body, keep, [0, 1, 1, 0, 0], "interior");
    }
    for i in [0, 3, 6] {
        let body = block_without(&[1.0]);
        let keep = upright(&body)[i];
        cut_then_sew(body, keep, [1, 1, 0, 0, 0], "one boundary end");
        let body = block_without(&[0.0, 1.0]);
        let keep = upright(&body)[i];
        cut_then_sew(body, keep, [2, 1, -1, 0, 0], "two boundary ends");
    }
    for side in [true, false] {
        let mut body = sheet();
        let (_, seam, _) = tube(&mut body, 0.0);
        let keep = if side { seam } else { twin(&body, seam) };
        cut_then_sew(body, keep, [2, 1, -1, 0, 0], "a seam");

        let mut body = sheet();
        let (s, _, [left, right]) = tube(&mut body, 0.0);
        let at = s.corners[0];
        let closed = sew_expecting(&mut body, left, right, [at, at], [-1, -1, -2, 0, 1]);
        let keep = if side { closed } else { twin(&body, closed) };
        cut_then_sew(body, keep, [1, 1, 2, 0, -1], "a closed interior edge");

        for closed_keeps in [true, false] {
            let mut body = sheet();
            let (t, _, [left, _]) = tube(&mut body, 0.0);
            let s = square(&mut body, unit(5.0));
            let open = free(&body, s.corners[1], s.corners[0]);
            let (keep, gone, at) = if closed_keeps {
                (left, open, t.corners[0])
            } else {
                (open, left, s.corners[0])
            };
            let sewn = sew_expecting(&mut body, keep, gone, [at, at], [-2, -1, -1, -1, 0]);
            let keep = if side { sewn } else { twin(&body, sewn) };
            cut_then_sew(body, keep, [2, 1, 1, 1, 0], "a closed edge on a boundary");
        }
    }
}
