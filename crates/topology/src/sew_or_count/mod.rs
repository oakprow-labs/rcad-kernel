//! P5-1, sewing or building from known counts: both written out by hand for
//! the plan's four results, with no general algorithm. Test code only.
//!
//! Each case builds its result twice, from one `IdSource`:
//!
//! - **sew**: both operands, already imprinted, as two shells of one working
//!   body; `remove_faces` drops the unwanted faces; [`sew`] joins each pair of
//!   free cycles left along an imprint, with `Body::sew_edges` (P5-7). A
//!   subtracted operand is built inside out, as S1 would leave it.
//!   [`split_edge`] still stands in for P5-5 and uses private fields; unlike
//!   P5-5, it keeps the old edge on its first half. It stays as the trial
//!   was written, since only the sew was P5-7's to replace.
//! - **count**: the result in a new body, with MVFS, MEV, MEF, KEMH and
//!   KFMRH only: a prism sweep for the slab's lumps, the notch and the block
//!   of the hole; a ring (bridge MEV, MEF, KEMH) and KFMRH for the hole; and
//!   for the union, faces added one at a time in an order and on a side
//!   chosen by hand (`UNION_FACES`).
//!
//! The operators get stand-in geometry, and [`realize`] then gives each face
//! the plane its outer loop winds anticlockwise about, and each edge and
//! halfedge its curves. So `validate()` cannot fail a flat outer loop; the
//! volume's sign, the holes and the wall's sense are what catch an inverted
//! face. The oracle is a hand count of V, E, F, L, S and G, the volume, and
//! `validate()`.
//!
//! The plan's five conditions for counting, as these cases show them:
//!
//! 1. Nothing beyond KFMRH: holds; the count tests call nothing else.
//! 2. A call order that reads pairings only: not shown. The union's order and
//!    the side of each MEF, and which end of the bridge KEMH makes the hole,
//!    were chosen by hand.
//! 3. Whole faces and edges keep their IDs: fails in every case (`kept` is
//!    0), and must: `Entities::insert` always takes a new ID, and only
//!    loading may reuse one. Sewing keeps them all.
//! 4. Temporary edges no more than the result's faces: holds. Counting makes
//!    one, the hole's bridge, against 7 faces; sewing makes two in the slab
//!    (12 faces) and two in the hole (7).
//! 5. Untouched parts not rebuilt, or linear: fails; every untouched face is
//!    rebuilt, and linear cost is not shown, since each MEF walks the
//!    halfedges it moves.
//!
//! Decision: sew. Counting is rejected, since conditions 3 and 5 fail and 2
//! is not shown.

mod cases;
mod hole;

use crate::entities::HalfEdgeSide;
use crate::euler::tests::{plane, segment};
use crate::{Body, Corner, Edge, Face, HalfEdge, Handle, Loop, LoopBoundary, Shell, Vertex};
use crate::{MeasureOptions, StableId};
use geometry::{Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Vector2, Vector3};
use numeric::Tolerance;
use std::collections::HashMap;
use std::sync::Arc;

type P = [f64; 3];

fn tol() -> Tolerance {
    Tolerance::default()
}

fn pt([x, y, z]: P) -> Point3 {
    Point3::new(x, y, z)
}

fn position(body: &Body, vertex: Handle<Vertex>) -> Point3 {
    body.vertices.get(vertex).unwrap().position
}

fn twin(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<HalfEdge> {
    body.halfedges.get(halfedge).unwrap().twin
}

fn origin(body: &Body, halfedge: Handle<HalfEdge>) -> Point3 {
    position(body, body.halfedges.get(halfedge).unwrap().origin)
}

fn shell_of(body: &Body, halfedge: Handle<HalfEdge>) -> Option<Handle<Shell>> {
    let parent_loop = body.halfedges.get(halfedge).unwrap().parent_loop()?;
    let face = body.loops.get(parent_loop).unwrap().face;
    Some(body.faces.get(face).unwrap().shell)
}

/// The one halfedge on a face of `shell` from the vertex at `from` to the
/// vertex at `to`.
fn he(body: &Body, shell: Handle<Shell>, from: P, to: P) -> Handle<HalfEdge> {
    let found: Vec<_> = body
        .halfedges
        .iter()
        .map(|(handle, _)| handle)
        .filter(|&h| shell_of(body, h) == Some(shell))
        .filter(|&h| origin(body, h) == pt(from) && origin(body, twin(body, h)) == pt(to))
        .collect();
    assert_eq!(found.len(), 1, "halfedge {from:?} -> {to:?}");
    found[0]
}

/// The one free halfedge from `from` to `to`.
fn free(body: &Body, from: P, to: P) -> Handle<HalfEdge> {
    let found: Vec<_> = body
        .halfedges
        .iter()
        .filter(|(_, h)| h.parent_loop().is_none())
        .map(|(handle, _)| handle)
        .filter(|&h| origin(body, h) == pt(from) && origin(body, twin(body, h)) == pt(to))
        .collect();
    assert_eq!(found.len(), 1, "free halfedge {from:?} -> {to:?}");
    found[0]
}

/// MVFS at `points[0]`, MEV round the rest, and MEF from the first corner
/// to the last: the polygon is the new face and the MVFS face is the rest.
/// Returns the rest's loop and the halfedges of the polygon's twins, from
/// corner `i` to corner `i + 1`, on the rest.
fn polygon(body: &mut Body, points: &[Point3]) -> (Handle<Loop>, Vec<Handle<HalfEdge>>) {
    let rest = body.make_vertex_face_shell(points[0], plane()).unwrap();
    let mut corner = Corner::LoneVertex(rest);
    let mut feet = Vec::new();
    for &point in &points[1..] {
        let foot = body.make_edge_vertex(corner, point, segment()).unwrap();
        corner = Corner::Before(twin(body, foot));
        feet.push(foot);
    }
    let closing = body.make_edge_face(Corner::Before(feet[0]), corner, segment(), None);
    feet.push(twin(body, closing.unwrap()));
    (rest, feet)
}

/// A prism on `corners` at height `z`, `height` tall, swept as
/// `test_bodies::prism::build` sweeps one. Corners anticlockwise seen from
/// above give an outward shell, clockwise an inverted one. Returns its shell.
fn prism(body: &mut Body, corners: &[[f64; 2]], z: f64, height: f64) -> Handle<Shell> {
    let at = |[x, y]: [f64; 2], top: bool| Point3::new(x, y, if top { z + height } else { z });
    let bottom: Vec<_> = corners.iter().map(|&c| at(c, false)).collect();
    let (rest, feet) = polygon(body, &bottom);
    let mut tops = Vec::new();
    for (&foot, &c) in feet.iter().zip(corners) {
        let rising = body.make_edge_vertex(Corner::Before(foot), at(c, true), segment());
        tops.push(twin(body, rising.unwrap()));
    }
    for i in 0..corners.len() {
        let next = (i + 1) % corners.len();
        let (from, to) = (Corner::Before(tops[next]), Corner::Before(tops[i]));
        let made = body.make_edge_face(from, to, segment(), None).unwrap();
        tops[i] = twin(body, made);
    }
    let face = body.loops.get(rest).unwrap().face;
    body.faces.get(face).unwrap().shell
}

/// The one halfedge in the loops of `face` that starts at `at`.
fn corner_in(body: &Body, face: Handle<Face>, at: P) -> Handle<HalfEdge> {
    let face_data = body.faces.get(face).unwrap();
    let loops = std::iter::once(face_data.outer).chain(face_data.inner.iter().copied());
    let found: Vec<_> = loops
        .flat_map(|bound| cycle(body, bound))
        .filter(|&h| origin(body, h) == pt(at))
        .collect();
    assert_eq!(found.len(), 1, "one corner at {at:?}");
    found[0]
}

/// Splits `face` along `points`: MEV from the first through each new vertex
/// between, then MEF from the last new one to the last point. The new face
/// is the side with `via` on its existing path from the first point to the
/// last, or with no vertex on it for `None`; the other side keeps `face`.
/// Returns the new face.
fn chain(body: &mut Body, face: Handle<Face>, points: &[P], via: Option<P>) -> Handle<Face> {
    let (first, last) = (points[0], points[points.len() - 1]);
    let start = corner_in(body, face, first);
    let mut on_path = Vec::new();
    let mut at = body.halfedges.get(start).unwrap().next;
    while origin(body, at) != pt(last) {
        on_path.push(origin(body, at));
        at = body.halfedges.get(at).unwrap().next;
    }
    let forward = match via {
        Some(via) => on_path.contains(&pt(via)),
        None => on_path.is_empty(),
    };
    let mut tip = start;
    for &point in &points[1..points.len() - 1] {
        let made = body.make_edge_vertex(Corner::Before(tip), pt(point), segment());
        tip = twin(body, made.unwrap());
    }
    let end = corner_in(body, face, last);
    let (from, to) = if forward { (end, tip) } else { (tip, end) };
    let made = body.make_edge_face(Corner::Before(from), Corner::Before(to), segment(), None);
    face_of(body, made.unwrap())
}

/// [`chain`] in the one face of `shell` through both ends of `points`.
fn cut(body: &mut Body, shell: Handle<Shell>, points: &[P]) {
    let face = face_with(body, shell, &[points[0], points[points.len() - 1]]);
    chain(body, face, points, None);
}

/// Draws the ring `ring` inside `face`, as a hole round a new face: a bridge
/// MEV from `corner`, MEV round the ring, MEF to close it, and KEMH on the
/// bridge, a temporary edge. Returns the new face.
fn ring_in_face(body: &mut Body, face: Handle<Face>, corner: P, ring: &[P]) -> Handle<Face> {
    let start = Corner::Before(corner_in(body, face, corner));
    let bridge = body
        .make_edge_vertex(start, pt(ring[0]), segment())
        .unwrap();
    let mut tip = bridge;
    let mut first = None;
    for &point in &ring[1..] {
        let made = body.make_edge_vertex(Corner::Before(twin(body, tip)), pt(point), segment());
        tip = made.unwrap();
        first.get_or_insert(tip);
    }
    let (from, to) = (
        Corner::Before(twin(body, tip)),
        Corner::Before(first.unwrap()),
    );
    let made = body.make_edge_face(from, to, segment(), None).unwrap();
    body.kill_edge_make_hole(bridge).unwrap();
    face_of(body, made)
}

fn face_of(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<Face> {
    let parent_loop = body.halfedges.get(halfedge).unwrap().parent_loop().unwrap();
    body.loops.get(parent_loop).unwrap().face
}

/// Every face of `shell` whose outer loop passes through `point`.
fn faces_at(body: &Body, shell: Handle<Shell>, point: P) -> Vec<Handle<Face>> {
    let mut faces = body.shells.get(shell).unwrap().faces.clone();
    faces.retain(|&f| loop_points(body, body.faces.get(f).unwrap().outer).contains(&pt(point)));
    faces
}

/// The one face of `shell` whose outer loop passes through every point.
fn face_with(body: &Body, shell: Handle<Shell>, points: &[P]) -> Handle<Face> {
    let found: Vec<_> = body.shells.get(shell).unwrap().faces.clone();
    let found: Vec<_> = found
        .into_iter()
        .filter(|&f| {
            let corners = loop_points(body, body.faces.get(f).unwrap().outer);
            points.iter().all(|&p| corners.contains(&pt(p)))
        })
        .collect();
    assert_eq!(found.len(), 1, "face through {points:?}");
    found[0]
}

fn cycle(body: &Body, bound: Handle<Loop>) -> Vec<Handle<HalfEdge>> {
    match body.loops.get(bound).unwrap().boundary {
        LoopBoundary::HalfEdges(first) => body.next_cycle(first).unwrap(),
        LoopBoundary::Vertex(_) => Vec::new(),
    }
}

fn loop_points(body: &Body, bound: Handle<Loop>) -> Vec<Point3> {
    let halfedges = cycle(body, bound);
    halfedges.into_iter().map(|h| origin(body, h)).collect()
}

/// Trial edge split, which P5-5 will replace: puts a vertex at `at` inside the
/// edge of `halfedge`, which keeps the first half; the second is a new edge.
fn split_edge(body: &mut Body, halfedge: Handle<HalfEdge>, at: P) {
    let back = twin(body, halfedge);
    let end = body.halfedges.get(back).unwrap().origin;
    let (after, before) = (
        body.halfedges.get(halfedge).unwrap().next,
        body.halfedges.get(back).unwrap().prev,
    );
    let side = |body: &Body, h: Handle<HalfEdge>| match &body.halfedges.get(h).unwrap().side {
        HalfEdgeSide::OnFace {
            parent_loop,
            pcurve,
            collapsed,
        } => HalfEdgeSide::OnFace {
            parent_loop: *parent_loop,
            pcurve: pcurve.clone(),
            collapsed: collapsed.clone(),
        },
        HalfEdgeSide::Free => HalfEdgeSide::Free,
    };
    let middle = body.vertices.insert(Vertex {
        position: pt(at),
        outgoing: None,
        tolerance: None,
    });
    let middle = middle.unwrap();
    let edge = body.edges.next_handle().unwrap();
    let (out_side, back_side) = (side(body, halfedge), side(body, back));
    let out = body.halfedges.insert(HalfEdge {
        origin: middle,
        twin: halfedge,
        next: after,
        prev: halfedge,
        edge,
        side: out_side,
    });
    let out = out.unwrap();
    let new_back = body.halfedges.insert(HalfEdge {
        origin: end,
        twin: out,
        next: back,
        prev: before,
        edge,
        side: back_side,
    });
    let new_back = new_back.unwrap();
    let curve = segment().curve;
    let made = body.edges.insert(Edge {
        halfedge: out,
        curve,
        tolerance: None,
    });
    assert_eq!(made, Ok(edge));
    body.halfedges.get_mut(out).unwrap().twin = new_back;
    body.halfedges.get_mut(halfedge).unwrap().next = out;
    body.halfedges.get_mut(after).unwrap().prev = out;
    body.halfedges.get_mut(before).unwrap().next = new_back;
    let back_data = body.halfedges.get_mut(back).unwrap();
    back_data.prev = new_back;
    back_data.origin = middle;
    body.vertices.get_mut(middle).unwrap().outgoing = Some(out);
    let end = body.vertices.get_mut(end).unwrap();
    if end.outgoing == Some(back) {
        end.outgoing = Some(new_back);
    }
}

/// [`split_edge`] on the halfedge of `shell` from `from` to `to`.
fn split(body: &mut Body, shell: Handle<Shell>, from: P, to: P, at: P) {
    let halfedge = he(body, shell, from, to);
    split_edge(body, halfedge, at);
}

/// Joins the free cycle of `a` to the free cycle of `b` with
/// [`Body::sew_edges`], halfedge by halfedge: `a` with `b`, the next of `a`
/// with the previous of `b`, and so on. The edges and vertices of `a`'s side
/// survive. Two shells become one; within one shell, the genus goes up.
fn sew(body: &mut Body, a: Handle<HalfEdge>, b: Handle<HalfEdge>) {
    let ours = body.next_cycle(a).unwrap();
    let mut theirs = vec![b];
    let mut at = body.halfedges.get(b).unwrap().prev;
    while at != b {
        theirs.push(at);
        at = body.halfedges.get(at).unwrap().prev;
    }
    assert_eq!(ours.len(), theirs.len(), "cycles of equal length");
    for (&x, &y) in ours.iter().zip(&theirs) {
        let survivors = [
            body.halfedges.get(x).unwrap().origin,
            body.halfedges.get(twin(body, x)).unwrap().origin,
        ];
        let drop = body.halfedges.get(twin(body, y)).unwrap().origin;
        assert_eq!(position(body, survivors[0]), position(body, drop));
        body.sew_edges(x, y, survivors, None).unwrap();
    }
}

/// Real geometry from the vertex positions, for a body of flat faces and
/// straight edges: each edge a line from the start of its `halfedge`, each
/// face the plane its outer loop winds anticlockwise about, each halfedge on
/// a face the line in that plane's (u, v).
fn realize(body: &mut Body) {
    let edges: Vec<_> = body
        .edges
        .iter()
        .map(|(e, edge)| (e, edge.halfedge))
        .collect();
    for (edge, halfedge) in edges {
        let (start, end) = (origin(body, halfedge), origin(body, twin(body, halfedge)));
        body.edges.get_mut(edge).unwrap().curve =
            Arc::new(Line::between(start, end, tol()).unwrap());
    }
    let faces: Vec<_> = body.faces.iter().map(|(f, _)| f).collect();
    for face in faces {
        let outer = body.faces.get(face).unwrap().outer;
        let plane = plane_about(&loop_points(body, outer));
        let face_data = body.faces.get_mut(face).unwrap();
        face_data.surface = Arc::new(plane);
        face_data.same_sense = true;
        let loops: Vec<_> = std::iter::once(outer)
            .chain(face_data.inner.iter().copied())
            .collect();
        for bound in loops {
            for halfedge in cycle(body, bound) {
                let pcurve = straight_pcurve(body, &plane, halfedge);
                body.halfedges.get_mut(halfedge).unwrap().side = HalfEdgeSide::OnFace {
                    parent_loop: bound,
                    pcurve,
                    collapsed: None,
                };
            }
        }
    }
}

/// The edge's line, seen in the (u, v) of `plane`, with the edge's parameter.
fn straight_pcurve(body: &Body, plane: &Plane, halfedge: Handle<HalfEdge>) -> Pcurve {
    let edge = body
        .edges
        .get(body.halfedges.get(halfedge).unwrap().edge)
        .unwrap();
    let curve = &edge.curve;
    let domain = curve.domain();
    let start = curve.evaluate(domain.start()).unwrap();
    let end = curve.evaluate(domain.end()).unwrap();
    let frame = plane.frame();
    let uv = |p: Point3| {
        let d = p - frame.origin();
        Point2::new(d.dot(frame.x_axis()), d.dot(frame.y_axis()))
    };
    let along = (end - start).normalized().unwrap();
    let direction = Vector2::new(along.dot(frame.x_axis()), along.dot(frame.y_axis()));
    Arc::new(Line2::new(uv(start), direction, domain).unwrap())
}

type Pcurve = Arc<dyn geometry::Curve2 + Send + Sync>;

/// The plane through `points` whose normal they wind anticlockwise about
/// (Newell's normal), with its x axis along a coordinate axis.
fn plane_about(points: &[Point3]) -> Plane {
    let mut normal = Vector3::new(0.0, 0.0, 0.0);
    for (i, p) in points.iter().enumerate() {
        let q = points[(i + 1) % points.len()];
        let vector = |p: &Point3| Vector3::new(p.x, p.y, p.z);
        normal = normal + vector(p).cross(vector(&q));
    }
    let x = if normal.x.abs() > normal.length() / 2.0 {
        Vector3::new(0.0, 1.0, 0.0)
    } else {
        Vector3::new(1.0, 0.0, 0.0)
    };
    let frame = Frame::new(points[0], normal, x, tol()).unwrap();
    let side = ParameterRange::new(-100.0, 100.0).unwrap();
    Plane::new(frame, side, side, tol()).unwrap()
}

/// V, E, F, L, S, and the genus G solved from
/// `V - E + F - (L - F) - 2(S - G) = 0` for a body of closed shells.
fn tally(body: &Body) -> [usize; 6] {
    let [v, e, f, l, s] = [
        body.vertices.len(),
        body.edges.len(),
        body.faces.len(),
        body.loops.len(),
        body.shells.len(),
    ];
    let twice = 2 * s + e + l - v - 2 * f;
    assert_eq!(twice % 2, 0, "the formula gives a whole genus");
    [v, e, f, l, s, twice / 2]
}

fn volume(body: &Body) -> f64 {
    body.volume(&MeasureOptions::default()).unwrap().value()
}

/// The stable IDs of these faces, and of every edge on them.
fn ids_of(body: &Body, faces: &[Handle<Face>]) -> Vec<StableId> {
    let mut ids = Vec::new();
    for &face in faces {
        ids.push(body.faces.id(face).unwrap());
        for halfedge in cycle(body, body.faces.get(face).unwrap().outer) {
            let edge = body.halfedges.get(halfedge).unwrap().edge;
            ids.push(body.edges.id(edge).unwrap());
        }
    }
    ids
}

/// How many of `ids` name a face or an edge of `body`.
fn kept(body: &Body, ids: &[StableId]) -> usize {
    let found = |id| body.faces.handle(id).is_ok() || body.edges.handle(id).is_ok();
    ids.iter().filter(|&&id| found(id)).count()
}

/// Asserts the oracle on a finished result.
fn check(body: &Body, counts: [usize; 6], expected_volume: f64) {
    assert_eq!(body.validate(tol()), Ok(()));
    assert_eq!(tally(body), counts, "V, E, F, L, S, G");
    let v = volume(body);
    assert!((v - expected_volume).abs() < 1e-6, "volume {v}");
}
