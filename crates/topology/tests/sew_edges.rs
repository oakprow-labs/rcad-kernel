//! `Body::sew_edges`, P5-7 part 1, through the public API only. The cases
//! were written before the code; the box from six squares, the lid on an
//! open block and the last of a fan (part 2b) were added after it.
//!
//! Counts are (V, E, F, L, S, B, G): B is the number of cycles of free
//! halfedges, walked, and G is solved from
//! `V - E + F + B - (L - F) - 2(S - G) = 0`, never read from the body. Each
//! case states the change it expects in V, E, B, S and G, worked out by hand;
//! a sew never changes F or L. The refusals and the order of the checks are
//! in `sew_edges_boundaries.rs`. Helpers are this file's own.

use geometry::{Curve, Curve2, Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Vector2};
use numeric::Tolerance;
use rcad_topology::{
    Body, BodyKind, Corner, Edge, EdgeGeometry, Face, HalfEdge, Handle, IdSource, Loop,
    LoopBoundary, MeasureOptions, Shell, StableId, TopologyError, Vertex,
};
use std::collections::HashSet;
use std::sync::Arc;
use test_bodies::{block, world};

fn tol() -> Tolerance {
    Tolerance::default()
}

type Pcurve = Arc<dyn Curve2 + Send + Sync>;

// ---------------------------------------------------------------- geometry

/// The plane through `c[0]` that the corners wind anticlockwise about.
fn frame_of(c: &[Point3; 4]) -> Frame {
    let x = c[1] - c[0];
    Frame::new(c[0], x.cross(c[3] - c[0]), x, tol()).unwrap()
}

fn uv(frame: &Frame, p: Point3) -> Point2 {
    let d = p - frame.origin();
    Point2::new(d.dot(frame.x_axis()), d.dot(frame.y_axis()))
}

/// A straight curve seen in the plane of `frame`, with the curve's parameter.
fn pcurve(frame: &Frame, curve: &dyn Curve) -> Pcurve {
    let domain = curve.domain();
    let start = uv(frame, curve.evaluate(domain.start()).unwrap());
    let end = uv(frame, curve.evaluate(domain.end()).unwrap());
    let span = domain.end() - domain.start();
    let velocity = Vector2::new((end.u - start.u) / span, (end.v - start.v) / span);
    Arc::new(Line2::new(start, velocity, domain).unwrap())
}

fn segment(frame: &Frame, a: Point3, b: Point3) -> EdgeGeometry {
    let line = Line::between(a, b, tol()).unwrap();
    let p = pcurve(frame, &line);
    EdgeGeometry {
        curve: Arc::new(line),
        along: p.clone(),
        against: p,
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

/// The halfedge a loop with edges names.
fn named(body: &Body, bound: Handle<Loop>) -> Handle<HalfEdge> {
    match body.loops().get(bound).unwrap().boundary() {
        LoopBoundary::HalfEdges(h) => h,
        LoopBoundary::Vertex(_) => panic!("a loop with no edges"),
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

/// The one free halfedge from the position `from` to the position `to`.
fn free_at(body: &Body, from: Point3, to: Point3) -> Handle<HalfEdge> {
    let found: Vec<_> = body
        .halfedges()
        .iter()
        .map(|(h, _)| h)
        .filter(|&h| is_free(body, h))
        .filter(|&h| position(body, origin(body, h)) == from)
        .filter(|&h| position(body, end(body, h)) == to)
        .collect();
    assert_eq!(found.len(), 1, "one free halfedge from {from:?} to {to:?}");
    found[0]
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

/// Sews, and checks the change in (V, E, B, S, G) and that F and L stay.
fn sew_expecting(
    body: &mut Body,
    keep: Handle<HalfEdge>,
    gone: Handle<HalfEdge>,
    survivors: [Handle<Vertex>; 2],
    change: [i64; 5],
) -> Handle<HalfEdge> {
    let before = tally(body);
    let sewn = body.sew_edges(keep, gone, survivors, None).unwrap();
    let after = tally(body);
    let [dv, de, db, ds, dg] = change;
    let expected = [
        before[0] + dv,
        before[1] + de,
        before[2],
        before[3],
        before[4] + ds,
        before[5] + db,
        before[6] + dg,
    ];
    assert_eq!(after, expected, "(V, E, F, L, S, B, G)");
    sewn
}

// ---------------------------------------------------------------- bodies

struct Square {
    face: Handle<Face>,
    frame: Frame,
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
    Square {
        face,
        frame,
        corners,
    }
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
/// boundaries, each one closed free halfedge. Returns the square, and the
/// free halfedges on its left and right, now closed.
fn tube(body: &mut Body, z: f64) -> (Square, Handle<HalfEdge>, Handle<HalfEdge>) {
    let s = square(body, unit(z));
    let [c0, c1, c2, c3] = s.corners;
    let (left, right) = (free(body, c0, c3), free(body, c2, c1));
    let (keep, gone) = (free(body, c1, c0), free(body, c3, c2));
    sew_expecting(body, keep, gone, [c1, c0], [-2, -1, 1, 0, 0]);
    (s, left, right)
}

// ---------------------------------------------------------------- the cases

#[test]
fn two_shells_along_open_edges_become_one() {
    let mut body = sheet();
    let a = square(&mut body, unit(0.0));
    let b = square(&mut body, beside());
    assert_eq!(tally(&body), [8, 8, 2, 2, 2, 2, 0]);
    // a runs up its right side, b down its left: on their free sides, a's
    // runs down and b's up.
    let keep = free(&body, a.corners[2], a.corners[1]);
    let gone = free(&body, b.corners[0], b.corners[3]);
    let [p_, q] = [a.corners[2], a.corners[1]];
    let sewn = sew_expecting(&mut body, keep, gone, [p_, q], [-2, -1, -1, -1, 0]);
    assert_eq!(tally(&body), [6, 7, 2, 2, 1, 1, 0]);
    assert_eq!(face_of(&body, sewn), a.face);
    assert_eq!(face_of(&body, twin(&body, sewn)), b.face);
    let shell = body.faces().get(a.face).unwrap().shell();
    assert_eq!(body.shells().get(shell).unwrap().faces(), [a.face, b.face]);
    assert_eq!(body.faces().get(b.face).unwrap().shell(), shell);
}

#[test]
fn two_boundaries_of_one_shell_add_a_handle() {
    let mut body = block([1.0, 1.0, 1.0], &world(), tol()).unwrap().body;
    let caps: Vec<_> = body
        .faces()
        .iter()
        .map(|(f, _)| f)
        .filter(|&f| {
            let outer = body.faces().get(f).unwrap().outer_loop();
            let zs: HashSet<_> = cycle(&body, named(&body, outer))
                .into_iter()
                .map(|h| position(&body, origin(&body, h)).z.to_bits())
                .collect();
            zs.len() == 1
        })
        .collect();
    assert_eq!(caps.len(), 2);
    body.remove_faces(&caps).unwrap();
    body.set_kind(BodyKind::Sheet);
    assert_eq!(tally(&body), [8, 12, 4, 4, 1, 2, 0]);
    let free_at_z = |body: &Body, z: f64| {
        body.halfedges()
            .iter()
            .map(|(h, _)| h)
            .find(|&h| is_free(body, h) && position(body, origin(body, h)).z == z)
            .unwrap()
    };
    let keep = free_at_z(&body, 1.0);
    let gone = free_at_z(&body, 0.0);
    let survivors = [origin(&body, keep), end(&body, keep)];
    sew_expecting(&mut body, keep, gone, survivors, [-2, -1, -1, 0, 1]);
    assert_eq!(tally(&body), [6, 11, 4, 4, 1, 1, 1]);
}

#[test]
fn opposite_sides_of_one_boundary_split_it_in_two() {
    let mut body = sheet();
    let s = square(&mut body, unit(0.0));
    let [c0, c1, c2, c3] = s.corners;
    let (keep, gone) = (free(&body, c1, c0), free(&body, c3, c2));
    sew_expecting(&mut body, keep, gone, [c1, c0], [-2, -1, 1, 0, 0]);
    assert_eq!(tally(&body), [2, 3, 1, 1, 1, 2, 0]);
    assert!(body.vertices().get(c2).is_err());
    assert!(body.vertices().get(c3).is_err());
}

#[test]
fn neighbours_on_a_boundary_close_the_vertex_between_them_either_way_round() {
    // gone follows keep: they share keep's end.
    let mut body = sheet();
    let [c0, c1, _, c3] = square(&mut body, unit(0.0)).corners;
    let (keep, gone) = (free(&body, c1, c0), free(&body, c0, c3));
    assert_eq!(next(&body, keep), gone);
    sew_expecting(&mut body, keep, gone, [c1, c0], [-1, -1, 0, 0, 0]);
    assert_eq!(tally(&body), [3, 3, 1, 1, 1, 1, 0]);
    assert!(body.vertices().get(c3).is_err());
    assert!(!fan_has_free(&body, c0));

    // keep follows gone: they share keep's start.
    let mut body = sheet();
    let [c0, c1, _, c3] = square(&mut body, unit(0.0)).corners;
    let (keep, gone) = (free(&body, c0, c3), free(&body, c1, c0));
    assert_eq!(next(&body, gone), keep);
    sew_expecting(&mut body, keep, gone, [c0, c3], [-1, -1, 0, 0, 0]);
    assert_eq!(tally(&body), [3, 3, 1, 1, 1, 1, 0]);
    assert!(body.vertices().get(c1).is_err());
    assert!(!fan_has_free(&body, c0));
}

#[test]
fn a_boundary_of_two_halfedges_sews_shut() {
    let mut body = sheet();
    let [c0, c1, c2, c3] = square(&mut body, unit(0.0)).corners;
    let (down, up) = (free(&body, c2, c1), free(&body, c3, c2));
    let (keep, gone) = (free(&body, c1, c0), free(&body, c0, c3));
    sew_expecting(&mut body, keep, gone, [c1, c0], [-1, -1, 0, 0, 0]);
    assert_eq!(cycle(&body, down), [down, up]);
    sew_expecting(&mut body, down, up, [c2, c1], [0, -1, -1, 0, 0]);
    assert_eq!(tally(&body), [3, 2, 1, 1, 1, 0, 0]);
}

#[test]
fn a_closed_and_an_open_boundary_halfedge_join_two_shells_either_way_round() {
    for closed_keeps in [true, false] {
        let mut body = sheet();
        let (t, left, _) = tube(&mut body, 0.0);
        let s = square(&mut body, unit(5.0));
        assert_eq!(tally(&body), [6, 7, 2, 2, 2, 3, 0]);
        let open = free(&body, s.corners[1], s.corners[0]);
        let c0 = t.corners[0];
        assert_eq!(end(&body, left), c0);
        let (keep, gone, at) = if closed_keeps {
            (left, open, c0)
        } else {
            (open, left, s.corners[0])
        };
        sew_expecting(&mut body, keep, gone, [at, at], [-2, -1, -1, -1, 0]);
        assert_eq!(tally(&body), [4, 6, 2, 2, 1, 2, 0]);
    }
}

#[test]
fn two_closed_boundary_halfedges_of_two_shells_join_them() {
    let mut body = sheet();
    let (a, left, _) = tube(&mut body, 0.0);
    let (_, _, right) = tube(&mut body, 5.0);
    assert_eq!(tally(&body), [4, 6, 2, 2, 2, 4, 0]);
    let at = a.corners[0];
    sew_expecting(&mut body, left, right, [at, at], [-1, -1, -2, -1, 0]);
    assert_eq!(tally(&body), [3, 5, 2, 2, 1, 2, 0]);
}

#[test]
fn a_torus_from_one_square() {
    let mut body = sheet();
    let (s, left, right) = tube(&mut body, 0.0);
    assert_eq!(tally(&body), [2, 3, 1, 1, 1, 2, 0]);
    let at = s.corners[0];
    sew_expecting(&mut body, left, right, [at, at], [-1, -1, -2, 0, 1]);
    assert_eq!(tally(&body), [1, 2, 1, 1, 1, 0, 1]);
    assert!(body.vertices().get(s.corners[1]).is_err());
}

#[test]
fn the_kept_edges_own_halfedge_still_runs_the_way_its_curve_does() {
    // A block's side at y = 0 runs along the curves of its bottom and top
    // edges, so removing it leaves their own halfedges free; a lid closes it.
    let mut body = block([1.0, 1.0, 1.0], &world(), tol()).unwrap().body;
    let on_side = |body: &Body, f| {
        let outer = body.faces().get(f).unwrap().outer_loop();
        let round = cycle(body, named(body, outer));
        round
            .iter()
            .all(|&h| position(body, origin(body, h)).y == 0.0)
    };
    let side = body
        .faces()
        .iter()
        .map(|(f, _)| f)
        .find(|&f| on_side(&body, f));
    body.remove_face(side.unwrap()).unwrap();
    body.set_kind(BodyKind::Sheet);
    let lid = [p(0., 0., 0.), p(1., 0., 0.), p(1., 0., 1.), p(0., 0., 1.)];
    let lid = square(&mut body, lid).face;
    let mut seen = [0, 0];
    let on_block = |body: &Body, h| is_free(body, h) && face_of(body, twin(body, h)) != lid;
    loop {
        let next_keep = body
            .halfedges()
            .iter()
            .map(|(h, _)| h)
            .find(|&h| on_block(&body, h));
        let Some(keep) = next_keep else {
            break;
        };
        let (from, to) = (origin(&body, keep), end(&body, keep));
        let at = |v| position(&body, v);
        let gone = body.halfedges().iter().map(|(h, _)| h).find(|&h| {
            is_free(&body, h) && at(origin(&body, h)) == at(to) && at(end(&body, h)) == at(from)
        });
        let (gone, fa) = (gone.unwrap(), twin(&body, keep));
        let fb = twin(&body, gone);
        let kept = edge_of(&body, keep);
        let own_was_keep = body.edges().get(kept).unwrap().halfedge() == keep;
        body.sew_edges(keep, gone, [from, to], None).unwrap();
        tally(&body);
        let own = body.edges().get(kept).unwrap().halfedge();
        assert_eq!(own, if own_was_keep { fb } else { fa });
        seen[usize::from(own_was_keep)] += 1;
    }
    assert!(seen[0] > 0 && seen[1] > 0, "{seen:?}");
}

// ---------------------------------------------------------------- fans

/// Whether a free halfedge starts at `v`, walking its fan.
fn fan_has_free(body: &Body, v: Handle<Vertex>) -> bool {
    fan(body, v).into_iter().any(|h| is_free(body, h))
}

/// The halfedges starting at `v`, walking `twin` then `next`.
fn fan(body: &Body, v: Handle<Vertex>) -> Vec<Handle<HalfEdge>> {
    let first = body.vertices().get(v).unwrap().outgoing().unwrap();
    let mut all = vec![first];
    loop {
        let at = next(body, twin(body, all[all.len() - 1]));
        if at == first {
            return all;
        }
        assert!(all.len() <= body.halfedges().len(), "fan does not close");
        all.push(at);
    }
}

#[test]
fn the_last_of_a_fan_closes_it() {
    // Four triangles round the centre of a square, open along the spoke to
    // its first corner, whose two sides are two vertices at one position.
    let centre = p(0.5, 0.5, 0.0);
    let rim = [
        p(0.0, 0.0, 0.0),
        p(1.0, 0.0, 0.0),
        p(1.0, 1.0, 0.0),
        p(0.0, 1.0, 0.0),
        p(0.0, 0.0, 0.0),
    ];
    let frame = frame_of(&unit(0.0));
    let side = ParameterRange::new(-100.0, 100.0).unwrap();
    let plane = Arc::new(Plane::new(frame, side, side, tol()).unwrap());
    let mut body = sheet();
    let outer = body.make_vertex_face_shell(centre, plane).unwrap();
    let spoke = body
        .make_edge_vertex(
            Corner::LoneVertex(outer),
            rim[0],
            segment(&frame, centre, rim[0]),
        )
        .unwrap();
    let mut last = spoke;
    for i in 0..4 {
        let at = Corner::Before(twin(&body, last));
        let geometry = segment(&frame, rim[i], rim[i + 1]);
        last = body.make_edge_vertex(at, rim[i + 1], geometry).unwrap();
    }
    let closing = segment(&frame, rim[4], centre);
    let (from, to) = (Corner::Before(twin(&body, last)), Corner::Before(spoke));
    let front = body.make_edge_face(from, to, closing, None).unwrap();
    body.remove_face(face_of(&body, twin(&body, front)))
        .unwrap();
    let hub = origin(&body, twin(&body, front));
    assert_eq!(position(&body, hub), centre);
    for &corner in &rim[1..4] {
        let face = face_of(&body, front);
        let outer = body.faces().get(face).unwrap().outer_loop();
        let round = cycle(&body, named(&body, outer));
        let from = *round.iter().find(|&&h| origin(&body, h) == hub).unwrap();
        let to = *round
            .iter()
            .find(|&&h| position(&body, origin(&body, h)) == corner)
            .unwrap();
        let chord = segment(&frame, centre, corner);
        body.make_edge_face(Corner::Before(from), Corner::Before(to), chord, None)
            .unwrap();
    }
    assert_eq!(tally(&body), [6, 9, 4, 4, 1, 1, 0]);
    assert!(fan_has_free(&body, hub));

    let keep = free_at(&body, rim[0], centre);
    let gone = free_at(&body, centre, rim[4]);
    assert_eq!(next(&body, keep), gone);
    let survivors = [origin(&body, keep), hub];
    let kept = body.halfedges().get(keep).unwrap().edge();
    let curve = body.edges().get(kept).unwrap().curve();
    let along = pcurve(&frame, curve);
    let before = tally(&body);
    body.sew_edges(keep, gone, survivors, Some(along)).unwrap();
    let after = tally(&body);
    assert_eq!(after, [before[0] - 1, before[1] - 1, 4, 4, 1, 1, 0]);
    assert!(!fan_has_free(&body, hub));
    assert_eq!(fan(&body, hub).len(), 4);
    assert_eq!(body.validate(tol()), Ok(()));
}

// ---------------------------------------------------------------- a box

/// Sews every free halfedge to the one running back between the same
/// positions, keeping the first free halfedge in storage order and its
/// vertices, with a p-curve on `gone`'s side from the kept curve, until none
/// is left. Checks each sew, including which way the edge's own halfedge
/// runs. Returns how many sews were made, and of those, how many found the
/// edge's own halfedge free and how many on a face.
fn sew_shut(body: &mut Body, frame_of_face: impl Fn(Handle<Face>) -> Frame) -> [usize; 3] {
    let mut made = [0; 3];
    loop {
        let first_free = body
            .halfedges()
            .iter()
            .map(|(h, _)| h)
            .find(|&h| is_free(body, h));
        let Some(keep) = first_free else {
            return made;
        };
        let (from, to) = (origin(body, keep), end(body, keep));
        let gone = free_at(body, position(body, to), position(body, from));
        let (fa, fb) = (twin(body, keep), twin(body, gone));
        let kept = body.halfedges().get(keep).unwrap().edge();
        let own_was_keep = body.edges().get(kept).unwrap().halfedge() == keep;
        let curve = body.edges().get(kept).unwrap().curve();
        let along = pcurve(&frame_of_face(face_of(body, fb)), curve);
        let before = tally(body);
        let sewn = body.sew_edges(keep, gone, [from, to], Some(along.clone()));
        let after = tally(body);
        assert_eq!(sewn, Ok(fa));
        assert_eq!(after[1], before[1] - 1);
        assert_eq!((after[2], after[3], after[6]), (before[2], before[3], 0));
        let own = body.edges().get(kept).unwrap().halfedge();
        assert_eq!(own, if own_was_keep { fb } else { fa });
        made[0] += 1;
        made[if own_was_keep { 1 } else { 2 }] += 1;
        let on_fb = body.halfedges().get(fb).unwrap().pcurve().unwrap();
        assert!(std::ptr::addr_eq(on_fb, &*along));
        assert_eq!(body.halfedges().get(fb).unwrap().edge(), kept);
    }
}

fn assert_unit_cube(mut body: Body) {
    assert_eq!(tally(&body), [8, 12, 6, 6, 1, 0, 0]);
    body.set_kind(BodyKind::Solid);
    assert_eq!(body.validate(tol()), Ok(()));
    let volume = body.volume(&MeasureOptions::default()).unwrap().value();
    assert!((volume - 1.0).abs() < 1e-12, "volume {volume}");
}

#[test]
fn a_box_from_six_squares() {
    let faces = [
        [p(0., 0., 0.), p(0., 1., 0.), p(1., 1., 0.), p(1., 0., 0.)],
        [p(0., 0., 1.), p(1., 0., 1.), p(1., 1., 1.), p(0., 1., 1.)],
        [p(0., 0., 0.), p(1., 0., 0.), p(1., 0., 1.), p(0., 0., 1.)],
        [p(0., 1., 0.), p(0., 1., 1.), p(1., 1., 1.), p(1., 1., 0.)],
        [p(0., 0., 0.), p(0., 0., 1.), p(0., 1., 1.), p(0., 1., 0.)],
        [p(1., 0., 0.), p(1., 1., 0.), p(1., 1., 1.), p(1., 0., 1.)],
    ];
    let mut body = sheet();
    let squares: Vec<_> = faces.iter().map(|&c| square(&mut body, c)).collect();
    assert_eq!(tally(&body), [24, 24, 6, 6, 6, 6, 0]);
    let frame_of_face = |f| squares.iter().find(|s| s.face == f).unwrap().frame;
    let [sews, ..] = sew_shut(&mut body, frame_of_face);
    assert_eq!(sews, 12);
    assert_unit_cube(body);
}

#[test]
fn a_lid_sewn_on_edges_whose_own_halfedge_is_free_or_on_a_face() {
    // A block's side at y = 0 runs along the curves of its bottom and top
    // edges, so removing it leaves their own halfedges free.
    let mut body = block([1.0, 1.0, 1.0], &world(), tol()).unwrap().body;
    let front = body
        .faces()
        .iter()
        .map(|(f, _)| f)
        .find(|&f| {
            let outer = body.faces().get(f).unwrap().outer_loop();
            let round = cycle(&body, named(&body, outer));
            round
                .iter()
                .all(|&h| position(&body, origin(&body, h)).y == 0.0)
        })
        .unwrap();
    body.remove_face(front).unwrap();
    body.set_kind(BodyKind::Sheet);
    let lid = square(&mut body, front_side());
    assert_eq!(tally(&body), [12, 16, 6, 6, 2, 2, 0]);
    let frame = lid.frame;
    let [sews, own_free, own_on_face] = sew_shut(&mut body, |_| frame);
    assert_eq!(sews, 4);
    assert!(own_free > 0 && own_on_face > 0, "{own_free} {own_on_face}");
    assert_unit_cube(body);
}

/// The unit cube's side at y = 0, anticlockwise about -y.
fn front_side() -> [Point3; 4] {
    [p(0., 0., 0.), p(1., 0., 0.), p(1., 0., 1.), p(0., 0., 1.)]
}

// ---------------------------------------------------------------- IDs

/// Two squares a gap apart, so that nothing about a sew depends on where the
/// vertices are. `keep` runs from `ours[0]` (P) to `ours[1]` (Q) on the first
/// square, `gone` from `theirs[1]` (Q') to `theirs[0]` (P') on the second.
struct Apart {
    body: Body,
    keep: Handle<HalfEdge>,
    gone: Handle<HalfEdge>,
    ours: [Handle<Vertex>; 2],
    theirs: [Handle<Vertex>; 2],
}

fn apart() -> Apart {
    let mut body = sheet();
    let a = square(&mut body, unit(0.0));
    let shifted = beside().map(|c| p(c.x + 0.5, c.y, c.z));
    let b = square(&mut body, shifted);
    let keep = free(&body, a.corners[2], a.corners[1]);
    let gone = free(&body, b.corners[0], b.corners[3]);
    Apart {
        body,
        keep,
        gone,
        ours: [a.corners[2], a.corners[1]],
        theirs: [b.corners[3], b.corners[0]],
    }
}

fn shell_of(body: &Body, h: Handle<HalfEdge>) -> Handle<Shell> {
    body.faces().get(face_of(body, h)).unwrap().shell()
}

fn edge_of(body: &Body, h: Handle<HalfEdge>) -> Handle<Edge> {
    body.halfedges().get(h).unwrap().edge()
}

#[test]
fn the_survivors_named_keep_their_ids_and_positions_and_the_rest_go() {
    for (start, finish) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
        let Apart {
            mut body,
            keep,
            gone,
            ours,
            theirs,
        } = apart();
        let pick = |i: usize, which: usize| if which == 0 { ours[i] } else { theirs[i] };
        let survivors = [pick(0, start), pick(1, finish)];
        let lost = [pick(0, 1 - start), pick(1, 1 - finish)];
        let kept_ids = survivors.map(|v| body.vertices().id(v).unwrap());
        let places = survivors.map(|v| position(&body, v));
        let lost_ids = lost.map(|v| body.vertices().id(v).unwrap());
        let (fa, fb) = (twin(&body, keep), twin(&body, gone));
        let kept_edge = body.edges().id(edge_of(&body, keep)).unwrap();
        let gone_edge = body.edges().id(edge_of(&body, gone)).unwrap();
        let kept_shell = body.shells().id(shell_of(&body, fa)).unwrap();
        let gone_shell = body.shells().id(shell_of(&body, fb)).unwrap();
        let gone_halfedges = [keep, gone].map(|h| body.halfedges().id(h).unwrap());

        let sewn = sew_expecting(&mut body, keep, gone, survivors, [-2, -1, -1, -1, 0]);
        assert_eq!(sewn, fa);
        assert_eq!(twin(&body, fa), fb);
        assert_eq!(origin(&body, fb), survivors[0]);
        assert_eq!(origin(&body, fa), survivors[1]);
        for (i, &v) in survivors.iter().enumerate() {
            assert_eq!(body.vertices().handle(kept_ids[i]), Ok(v));
            assert_eq!(position(&body, v), places[i]);
        }
        let unknown = Err(TopologyError::UnknownId);
        for id in lost_ids {
            assert_eq!(body.vertices().handle(id).map(|_| ()), unknown);
        }
        for id in gone_halfedges {
            assert_eq!(body.halfedges().handle(id).map(|_| ()), unknown);
        }
        let kept: Result<StableId, _> = body.edges().id(edge_of(&body, fb));
        assert_eq!(kept, Ok(kept_edge));
        assert_eq!(body.edges().handle(gone_edge).map(|_| ()), unknown);
        assert_eq!(body.shells().id(shell_of(&body, fb)), Ok(kept_shell));
        assert_eq!(body.shells().handle(gone_shell).map(|_| ()), unknown);
    }
}

#[test]
fn the_shell_on_keeps_side_survives_with_the_other_shells_faces_after_its_own() {
    let Apart {
        mut body,
        keep,
        gone,
        theirs,
        ..
    } = apart();
    let (first, second) = (
        shell_of(&body, twin(&body, keep)),
        shell_of(&body, twin(&body, gone)),
    );
    let faces = |body: &Body, s| body.shells().get(s).unwrap().faces().to_vec();
    let expected = [faces(&body, second), faces(&body, first)].concat();
    // The second square's halfedge is kept this time.
    let survivors = [theirs[1], theirs[0]];
    sew_expecting(&mut body, gone, keep, survivors, [-2, -1, -1, -1, 0]);
    assert!(body.shells().get(first).is_err());
    assert_eq!(faces(&body, second), expected);
    for face in &expected {
        assert_eq!(body.faces().get(*face).unwrap().shell(), second);
    }
}

// ---------------------------------------------------------------- tolerances

#[test]
fn a_merged_vertex_and_the_sewn_edge_keep_the_larger_stored_tolerance() {
    let cases = [
        (None, None, None),
        (Some(2e-6), None, Some(2e-6)),
        (None, Some(3e-6), Some(3e-6)),
        (Some(2e-6), Some(3e-6), Some(3e-6)),
        (Some(3e-6), Some(2e-6), Some(3e-6)),
        (Some(2e-6), Some(2e-6), Some(2e-6)),
    ];
    for (ours, theirs, larger) in cases {
        let Apart {
            mut body,
            keep,
            gone,
            ours: mine,
            theirs: other,
        } = apart();
        let (kept, lost) = (edge_of(&body, keep), edge_of(&body, gone));
        for i in 0..2 {
            body.set_vertex_tolerance(mine[i], ours).unwrap();
            body.set_vertex_tolerance(other[i], theirs).unwrap();
        }
        body.set_edge_tolerance(kept, ours).unwrap();
        body.set_edge_tolerance(lost, theirs).unwrap();
        // One end keeps keep's vertex and the other gone's, so the larger
        // value must come from the merge and not from the survivor.
        body.sew_edges(keep, gone, [mine[0], other[1]], None)
            .unwrap();
        let tolerance = |v| body.vertices().get(v).unwrap().tolerance();
        assert_eq!((tolerance(mine[0]), tolerance(other[1])), (larger, larger));
        assert_eq!(body.edges().get(kept).unwrap().tolerance(), larger);
        tally(&body);
    }
}

// ---------------------------------------------------------------- p-curves

#[test]
fn a_pcurve_given_replaces_the_one_on_gones_side_and_none_keeps_it() {
    let Apart {
        mut body,
        keep,
        gone,
        ours,
        ..
    } = apart();
    let (fa, fb) = (twin(&body, keep), twin(&body, gone));
    let pcurve_of = |body: &Body, h| {
        let p = body.halfedges().get(h).unwrap().pcurve().unwrap();
        std::ptr::from_ref(p).cast::<()>()
    };
    let (on_fa, on_fb) = (pcurve_of(&body, fa), pcurve_of(&body, fb));
    body.sew_edges(keep, gone, ours, None).unwrap();
    assert_eq!((pcurve_of(&body, fa), pcurve_of(&body, fb)), (on_fa, on_fb));

    let Apart {
        mut body,
        keep,
        gone,
        ours,
        ..
    } = apart();
    let given: Pcurve = Arc::new(
        Line2::new(
            Point2::new(0.0, 0.0),
            Vector2::new(1.0, 0.0),
            ParameterRange::new(0.0, 1.0).unwrap(),
        )
        .unwrap(),
    );
    let (fa, fb) = (twin(&body, keep), twin(&body, gone));
    let on_fa = pcurve_of(&body, fa);
    body.sew_edges(keep, gone, ours, Some(given.clone()))
        .unwrap();
    assert_eq!(pcurve_of(&body, fa), on_fa);
    let on_fb = body.halfedges().get(fb).unwrap().pcurve().unwrap();
    assert!(std::ptr::addr_eq(on_fb, &*given));
}
