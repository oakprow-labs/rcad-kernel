//! Behaviour of `kill_face_make_handle` (KFMRH) and `make_face_kill_handle`
//! (MFKRH), P4-20, through the public API only. Written before the code.
//!
//! Every count is worked out by hand and checked against the formula
//! `V - E + F + B - (L - F) - 2(S - G) = 0`, solved for G of each shell by
//! `genus_of` below. It does not use `validate_structure`, which is also
//! asserted, so that each checks the other. The counts in the tables are
//! (V, E, F, L); the hand values were cross-checked with Python fractions
//! (`X = V - E + F + B - (L - F)` and `G = 1 - X / 2` for one shell).
//!
//! The thresholds, the order of the checks, the ID limits and the cases that
//! fall apart are in `genus_boundaries.rs`. The random chains are in
//! `euler.rs`. Helpers are this file's own.

use geometry::{
    Circle, Circle2, Curve, Curve2, Frame, Line, Line2, ParameterRange, Plane, Point2, Point3,
    Surface, Vector2, Vector3, Winding,
};
use numeric::Tolerance;
use rcad_topology::{
    Body, Corner, EdgeGeometry, Face, FaceGeometry, HalfEdge, Handle, IdSource, Loop, LoopBoundary,
    Shell, TopologyError, Vertex,
};
use std::collections::HashSet;
use std::sync::Arc;
use test_bodies::{BlindHole, block, block_with_blind_hole, cylinder, world};

fn tol() -> Tolerance {
    Tolerance::default()
}

// ---------------------------------------------------------------- geometry

fn plane_at(z: f64) -> Arc<dyn Surface + Send + Sync> {
    let (zz, x) = (Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0));
    let frame = Frame::new(Point3::new(0.0, 0.0, z), zz, x, tol()).unwrap();
    let side = ParameterRange::new(-100.0, 100.0).unwrap();
    Arc::new(Plane::new(frame, side, side, tol()).unwrap())
}

/// The k-th point of a ring: distinct from its neighbours.
fn point(k: usize) -> Point3 {
    let k = u32::try_from(k).unwrap();
    Point3::new(f64::from(k), f64::from(k * k % 5), 0.0)
}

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

/// A circle of radius 1 starting and ending at `at`.
fn circle(at: Point3) -> EdgeGeometry {
    let (z, x) = (Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0));
    let frame = Frame::new(at - x, z, x, tol()).unwrap();
    let turn = ParameterRange::FULL_TURN;
    let centre = Point2::new(at.x - 1.0, at.y);
    let start = Vector2::new(1.0, 0.0);
    let pcurve = Arc::new(Circle2::new(centre, start, Winding::CounterClockwise, turn).unwrap());
    EdgeGeometry {
        curve: Arc::new(Circle::new(frame, 1.0, turn, tol()).unwrap()),
        along: pcurve.clone(),
        against: pcurve,
    }
}

type Pcurve = Arc<dyn Curve2 + Send + Sync>;

/// A p-curve that starts at `(u, 0)`, so that it can be told from the others.
fn marker(u: f64) -> Pcurve {
    let side = ParameterRange::new(0.0, 1.0).unwrap();
    Arc::new(Line2::new(Point2::new(u, 0.0), Vector2::new(1.0, 0.0), side).unwrap())
}

fn markers(n: usize, base: f64) -> Vec<Pcurve> {
    (0..n)
        .map(|k| marker(base + f64::from(u32::try_from(k).unwrap())))
        .collect()
}

fn marker_start(u: f64) -> String {
    format!("{:?}", Point2::new(u, 0.0))
}

// ---------------------------------------------------------------- reading a body

fn twin(body: &Body, h: Handle<HalfEdge>) -> Handle<HalfEdge> {
    body.halfedges().get(h).unwrap().twin()
}

fn next(body: &Body, h: Handle<HalfEdge>) -> Handle<HalfEdge> {
    body.halfedges().get(h).unwrap().next()
}

fn origin(body: &Body, h: Handle<HalfEdge>) -> Handle<Vertex> {
    body.halfedges().get(h).unwrap().origin()
}

fn parent_loop(body: &Body, h: Handle<HalfEdge>) -> Option<Handle<Loop>> {
    body.halfedges().get(h).unwrap().parent_loop()
}

fn loop_of(body: &Body, h: Handle<HalfEdge>) -> Handle<Loop> {
    parent_loop(body, h).unwrap()
}

fn face_of(body: &Body, h: Handle<HalfEdge>) -> Handle<Face> {
    body.loops().get(loop_of(body, h)).unwrap().face()
}

fn shell_of(body: &Body, face: Handle<Face>) -> Handle<Shell> {
    body.faces().get(face).unwrap().shell()
}

fn inner(body: &Body, face: Handle<Face>) -> Vec<Handle<Loop>> {
    body.faces().get(face).unwrap().inner_loops().to_vec()
}

fn shell_faces(body: &Body, shell: Handle<Shell>) -> Vec<Handle<Face>> {
    body.shells().get(shell).unwrap().faces().to_vec()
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

/// The halfedge a loop names.
fn named(body: &Body, bound: Handle<Loop>) -> Handle<HalfEdge> {
    match body.loops().get(bound).unwrap().boundary() {
        LoopBoundary::HalfEdges(first) => first,
        LoopBoundary::Vertex(_) => panic!("a lone vertex has no halfedge"),
    }
}

fn pcurve_start(body: &Body, h: Handle<HalfEdge>) -> String {
    match body.halfedges().get(h).unwrap().pcurve() {
        Some(c) => format!("{:?}", c.evaluate(c.domain().start()).unwrap()),
        None => "free".to_string(),
    }
}

fn free_halfedges(body: &Body) -> Vec<Handle<HalfEdge>> {
    let all = body.halfedges().iter();
    all.filter(|(_, h)| h.parent_loop().is_none())
        .map(|(h, _)| h)
        .collect()
}

/// The genus of one shell from its own counts, by
/// `V - E + F + B - (L - F) - 2(1 - G) = 0`: G = 1 - X / 2 for
/// `X = V - E + F + B - (L - F)`. B is the number of cycles of free
/// halfedges whose twins are on the shell, found by walking them.
fn genus_of(body: &Body, shell: Handle<Shell>) -> i64 {
    let faces = shell_faces(body, shell);
    let mut loops = 0_i64;
    let (mut vertices, mut edges, mut halfedges) = (HashSet::new(), HashSet::new(), HashSet::new());
    for &face in &faces {
        let f = body.faces().get(face).unwrap();
        for &bound in std::iter::once(&f.outer_loop()).chain(f.inner_loops()) {
            loops += 1;
            match body.loops().get(bound).unwrap().boundary() {
                LoopBoundary::Vertex(v) => {
                    vertices.insert(v);
                }
                LoopBoundary::HalfEdges(first) => {
                    for h in cycle(body, first) {
                        halfedges.insert(h);
                        vertices.insert(origin(body, h));
                        edges.insert(body.halfedges().get(h).unwrap().edge());
                    }
                }
            }
        }
    }
    let mut seen = HashSet::new();
    let mut cycles = 0_i64;
    for h in free_halfedges(body) {
        if seen.contains(&h) {
            continue;
        }
        let one = cycle(body, h);
        seen.extend(one.iter().copied());
        cycles += i64::from(halfedges.contains(&twin(body, h)));
    }
    let count = |n: usize| i64::try_from(n).unwrap();
    let f = count(faces.len());
    let x = count(vertices.len()) - count(edges.len()) + f + cycles - (loops - f);
    assert_eq!(x % 2, 0, "odd Euler characteristic");
    1 - x / 2
}

fn total_genus(body: &Body) -> i64 {
    let shells: Vec<_> = body.shells().iter().map(|(h, _)| h).collect();
    shells.iter().map(|&s| genus_of(body, s)).sum()
}

/// (V, E, F, L, S, B): B counted by walking free cycles.
fn counts(body: &Body) -> [usize; 6] {
    let mut seen = HashSet::new();
    let mut cycles = 0;
    for h in free_halfedges(body) {
        if !seen.contains(&h) {
            seen.extend(cycle(body, h));
            cycles += 1;
        }
    }
    [
        body.vertices().len(),
        body.edges().len(),
        body.faces().len(),
        body.loops().len(),
        body.shells().len(),
        cycles,
    ]
}

/// `counts`, after checking the structure and that the whole-body formula
/// gives the same total genus as the shells added up.
fn checked(body: &Body) -> [usize; 6] {
    assert_eq!(body.validate_structure(tol()), Ok(()));
    let c = counts(body);
    let n = |i: usize| i64::try_from(c[i]).unwrap();
    let x = n(0) - n(1) + n(2) + n(5) - (n(3) - n(2));
    assert_eq!(x % 2, 0);
    assert_eq!(n(4) - x / 2, total_genus(body), "{c:?}");
    c
}

/// Everything about the links that neither operator may change.
fn links(body: &Body) -> Vec<String> {
    let mut all = Vec::new();
    for (h, v) in body.vertices().iter() {
        all.push(format!(
            "V {h:?} {:?} {:?}",
            body.vertices().id(h),
            v.outgoing()
        ));
    }
    for (h, e) in body.halfedges().iter() {
        let links = (e.origin(), e.twin(), e.next(), e.prev(), e.edge());
        let id = body.halfedges().id(h);
        all.push(format!("H {h:?} {id:?} {links:?} {:?}", e.parent_loop()));
    }
    for (h, e) in body.edges().iter() {
        all.push(format!(
            "E {h:?} {:?} {:?}",
            body.edges().id(h),
            e.halfedge()
        ));
    }
    for (h, l) in body.loops().iter() {
        all.push(format!(
            "L {h:?} {:?} {:?}",
            body.loops().id(h),
            l.boundary()
        ));
    }
    all
}

fn face_line(body: &Body, face: Handle<Face>, inner: &[Handle<Loop>]) -> String {
    let f = body.faces().get(face).unwrap();
    format!(
        "{:?} {:?} {inner:?} {}",
        f.shell(),
        f.outer_loop(),
        f.same_sense()
    )
}

fn surface_point(body: &Body, face: Handle<Face>) -> String {
    let at = body.faces().get(face).unwrap().surface().evaluate(0.0, 0.0);
    format!("{at:?}")
}

/// Everything, with the face `skip` left out and shown as `-` where a loop
/// names it, and with the loop `last` moved to the end of its face's holes.
fn snapshot(body: &Body, skip: Option<Handle<Face>>, last: Option<Handle<Loop>>) -> Vec<String> {
    let mut all = links(body);
    for (h, _) in body.halfedges().iter() {
        all.push(format!("P {h:?} {}", pcurve_start(body, h)));
    }
    for (h, l) in body.loops().iter() {
        let face = if Some(l.face()) == skip {
            "-".to_string()
        } else {
            format!("{:?}", l.face())
        };
        all.push(format!("LF {h:?} {face}"));
    }
    for (h, _) in body.faces().iter() {
        if Some(h) == skip {
            continue;
        }
        let mut holes = inner(body, h);
        if let Some(position) = last.and_then(|l| holes.iter().position(|&x| x == l)) {
            let moved = holes.remove(position);
            holes.push(moved);
        }
        let line = face_line(body, h, &holes);
        all.push(format!(
            "F {h:?} {:?} {line} {}",
            body.faces().id(h),
            surface_point(body, h)
        ));
    }
    for (h, s) in body.shells().iter() {
        let faces: Vec<_> = s.faces().iter().filter(|&&f| Some(f) != skip).collect();
        all.push(format!("S {h:?} {:?} {faces:?}", body.shells().id(h)));
    }
    all
}

// ---------------------------------------------------------------- the operators, with their rules checked

/// KFMRH, after which everything the rules say about a call is asserted:
/// only F (-1) and the genus (+1) change, no link changes, the loop is
/// returned and is now the last hole of `into`, the face is gone and the
/// faces left in its shell keep their order, free halfedges stay free.
fn kfmrh(
    body: &mut Body,
    halfedge: Handle<HalfEdge>,
    into: Handle<Face>,
    pcurves: Option<Vec<Pcurve>>,
) -> Handle<Loop> {
    let (c, g, before) = (checked(body), total_genus(body), links(body));
    let (killed, bound) = (face_of(body, halfedge), loop_of(body, halfedge));
    let shell = shell_of(body, killed);
    let list = shell_faces(body, shell);
    let holes = inner(body, into);
    let (outer_before, free) = (
        body.faces().get(into).unwrap().outer_loop(),
        free_halfedges(body),
    );
    let sense = body.faces().get(into).unwrap().same_sense();
    let ids = body.loops().id(bound);

    let got = body.kill_face_make_handle(halfedge, into, pcurves).unwrap();

    assert_eq!(got, bound, "returns the killed face's loop");
    assert_eq!(checked(body), [c[0], c[1], c[2] - 1, c[3], c[4], c[5]]);
    assert_eq!(total_genus(body), g + 1);
    assert_eq!(links(body), before, "no link changes");
    assert_eq!(body.loops().id(bound), ids);
    assert_eq!(body.loops().get(bound).unwrap().face(), into);
    let mut expected = holes;
    expected.push(bound);
    assert_eq!(inner(body, into), expected, "the loop is the last hole");
    let f = body.faces().get(into).unwrap();
    assert_eq!((f.outer_loop(), f.same_sense()), (outer_before, sense));
    assert_eq!(
        body.faces().get(killed).err(),
        Some(TopologyError::StaleHandle)
    );
    let rest: Vec<_> = list.into_iter().filter(|&f| f != killed).collect();
    assert_eq!(shell_faces(body, shell), rest);
    assert_eq!(free_halfedges(body), free);
    got
}

/// MFKRH, after which the rules are asserted in the same way.
fn mfkrh(body: &mut Body, halfedge: Handle<HalfEdge>, face: Option<FaceGeometry>) -> Handle<Face> {
    let (c, g, before) = (checked(body), total_genus(body), links(body));
    let (old, hole) = (face_of(body, halfedge), loop_of(body, halfedge));
    let shell = shell_of(body, old);
    let list = shell_faces(body, shell);
    let old_sense = body.faces().get(old).unwrap().same_sense();
    let old_surface = body.faces().get(old).unwrap().surface().evaluate(0.0, 0.0);
    let holes: Vec<_> = inner(body, old)
        .into_iter()
        .filter(|&l| l != hole)
        .collect();
    let given = face.as_ref().map(|g| g.surface.evaluate(0.0, 0.0));
    let starts_before: Vec<_> = cycle(body, halfedge)
        .iter()
        .map(|&h| pcurve_start(body, h))
        .collect();
    let keeps = face.is_none();

    let new = body.make_face_kill_handle(halfedge, face).unwrap();

    assert_eq!(checked(body), [c[0], c[1], c[2] + 1, c[3], c[4], c[5]]);
    assert_eq!(total_genus(body), g - 1);
    assert_eq!(links(body), before, "no link changes");
    let f = body.faces().get(new).unwrap();
    assert_eq!(f.outer_loop(), hole);
    assert!(f.inner_loops().is_empty());
    assert_eq!(f.shell(), shell);
    assert_eq!(f.same_sense(), old_sense, "the sense is the old face's");
    let surface = f.surface().evaluate(0.0, 0.0);
    assert_eq!(surface, given.unwrap_or(old_surface));
    assert_eq!(body.loops().get(hole).unwrap().face(), new);
    assert_eq!(inner(body, old), holes, "the others keep their order");
    let mut expected = list;
    expected.push(new);
    assert_eq!(shell_faces(body, shell), expected, "the face is last");
    if keeps {
        let now: Vec<_> = cycle(body, halfedge)
            .iter()
            .map(|&h| pcurve_start(body, h))
            .collect();
        assert_eq!(now, starts_before, "None keeps the p-curves");
    }
    new
}

// ---------------------------------------------------------------- bodies

/// One shell of a face split by an edge round each of `n` vertices, so that
/// both faces have `n` halfedges: 1 is a closed edge at a lone vertex, 2 a
/// digon, 4 a square pillow. Faces: V=n, E=n, F=2, L=2.
struct Ring {
    body: Body,
    /// A halfedge of the new face, and its twin on the old one.
    made: Handle<HalfEdge>,
    back: Handle<HalfEdge>,
    new: Handle<Face>,
    old: Handle<Face>,
}

fn ring(n: usize) -> Ring {
    let mut body = Body::new(IdSource::new());
    let outer = body
        .make_vertex_face_shell(point(0), plane_at(3.0))
        .unwrap();
    let made = if n == 1 {
        let corner = Corner::LoneVertex(outer);
        let geometry = circle(point(0));
        body.make_edge_face(corner, corner, geometry, None).unwrap()
    } else {
        let at = Corner::LoneVertex(outer);
        let first = body
            .make_edge_vertex(at, point(1), segment(point(0), point(1)))
            .unwrap();
        let mut last = first;
        for k in 2..n {
            let at = Corner::Before(twin(&body, last));
            let geometry = segment(point(k - 1), point(k));
            last = body.make_edge_vertex(at, point(k), geometry).unwrap();
        }
        let closing = Corner::Before(twin(&body, last));
        let geometry = segment(point(n - 1), point(0));
        let to = Corner::Before(first);
        body.make_edge_face(closing, to, geometry, None).unwrap()
    };
    let back = twin(&body, made);
    let (new, old) = (face_of(&body, made), face_of(&body, back));
    assert_ne!(new, old);
    assert_eq!(cycle(&body, made).len(), n);
    assert_eq!(cycle(&body, back).len(), n);
    Ring {
        body,
        made,
        back,
        new,
        old,
    }
}

/// `k` faces each bounded by a closed edge at one vertex, and the old face,
/// whose outer loop has all `k` closed edges' other sides: V=1, E=k, F=k+1,
/// L=k+1.
struct Closed {
    body: Body,
    /// The halfedge on each new face.
    made: Vec<Handle<HalfEdge>>,
    old: Handle<Face>,
}

fn closed_edges(k: usize) -> Closed {
    let mut body = Body::new(IdSource::new());
    let outer = body
        .make_vertex_face_shell(point(0), plane_at(3.0))
        .unwrap();
    let lone = Corner::LoneVertex(outer);
    let mut made = vec![
        body.make_edge_face(lone, lone, circle(point(0)), None)
            .unwrap(),
    ];
    for _ in 1..k {
        let at = Corner::Before(twin(&body, made[made.len() - 1]));
        made.push(body.make_edge_face(at, at, circle(point(0)), None).unwrap());
    }
    let old = face_of(&body, twin(&body, made[0]));
    Closed { body, made, old }
}

fn faces_where(body: &Body, wanted: impl Fn(&[Point3]) -> bool) -> Vec<Handle<Face>> {
    let mut found = Vec::new();
    for (face, f) in body.faces().iter() {
        let LoopBoundary::HalfEdges(first) = body.loops().get(f.outer_loop()).unwrap().boundary()
        else {
            continue;
        };
        let points: Vec<_> = cycle(body, first)
            .iter()
            .map(|&h| body.vertices().get(origin(body, h)).unwrap().position())
            .collect();
        if wanted(&points) {
            found.push(face);
        }
    }
    found
}

/// A face of a block by where it is. Exact, because the points come from the
/// same sizes.
fn block_face(body: &Body, side: &str) -> Handle<Face> {
    let all: Vec<_> = body.vertices().iter().map(|(_, v)| v.position()).collect();
    let low = |f: fn(&Point3) -> f64| all.iter().map(f).fold(f64::INFINITY, f64::min);
    let high = |f: fn(&Point3) -> f64| all.iter().map(f).fold(f64::NEG_INFINITY, f64::max);
    let found = faces_where(body, |points| match side {
        "top" => points.iter().all(|p| p.z == high(|p| p.z)),
        "bottom" => points.iter().all(|p| p.z == low(|p| p.z)),
        "front" => points.iter().all(|p| p.y == low(|p| p.y)),
        "back" => points.iter().all(|p| p.y == high(|p| p.y)),
        other => panic!("{other}"),
    });
    assert_eq!(found.len(), 1, "{side}");
    found[0]
}

fn some_halfedge(body: &Body, face: Handle<Face>) -> Handle<HalfEdge> {
    named(body, body.faces().get(face).unwrap().outer_loop())
}

fn small_block() -> Body {
    let made = block([2.0, 3.0, 5.0], &world(), tol()).unwrap();
    let c = checked(&made.body);
    assert_eq!(c, [8, 12, 6, 6, 1, 0]);
    made.body
}

// ================================================================ (1) the plan's torus

// Counts by hand. MVFS: V1 E0 F1 L1. MEF with a closed edge at the lone
// vertex: V1 E1 F2 L2. KFMRH of the new face into the old: the face goes and
// its loop stays as a hole: V1 E1 F1 L2, and X = 1 - 1 + 1 - (2 - 1) = 0 so
// G = 1. MEKH joining the outer loop and the hole by a second closed edge:
// V1 E2 F1 L1, and X = 1 - 2 + 1 - 0 = 0, G = 1.
#[test]
fn the_plans_torus_has_the_counts_worked_out_by_hand() {
    let mut body = Body::new(IdSource::new());
    let outer = body
        .make_vertex_face_shell(point(0), plane_at(3.0))
        .unwrap();
    assert_eq!(checked(&body), [1, 0, 1, 1, 1, 0]);

    let lone = Corner::LoneVertex(outer);
    let rim = body
        .make_edge_face(lone, lone, circle(point(0)), None)
        .unwrap();
    assert_eq!(checked(&body), [1, 1, 2, 2, 1, 0]);
    assert_eq!(total_genus(&body), 0);
    let (new, old) = (face_of(&body, rim), face_of(&body, twin(&body, rim)));

    let hole = kfmrh(&mut body, rim, old, None);
    assert_eq!(checked(&body), [1, 1, 1, 2, 1, 0]);
    assert_eq!(total_genus(&body), 1);
    assert_eq!(
        body.faces().get(new).err(),
        Some(TopologyError::StaleHandle)
    );
    assert_eq!(body.validate_structure(tol()), Ok(()));

    let back = twin(&body, rim);
    let from = Corner::Before(back);
    let to = Corner::Before(rim);
    let bridge = body
        .make_edge_kill_hole(from, to, circle(point(0)))
        .unwrap();
    assert_eq!(checked(&body), [1, 2, 1, 1, 1, 0]);
    assert_eq!(total_genus(&body), 1);
    assert_eq!(body.validate_structure(tol()), Ok(()));
    assert_eq!(
        body.loops().get(hole).err(),
        Some(TopologyError::StaleHandle)
    );
    assert_eq!(face_of(&body, bridge), old);
}

// ================================================================ (2) counts per call

// A block, 8 12 6 6. Killing the top into the front: F5, L6, G1:
// X = 8 - 12 + 5 - (6 - 5) = 0. Making it a face again: G0.
#[test]
fn counts_of_a_block_whose_top_becomes_a_hole_in_the_front() {
    let mut body = small_block();
    let (top, front) = (block_face(&body, "top"), block_face(&body, "front"));
    let h = some_halfedge(&body, top);
    kfmrh(&mut body, h, front, None);
    assert_eq!(checked(&body), [8, 12, 5, 6, 1, 0]);
    assert_eq!(total_genus(&body), 1);
    mfkrh(&mut body, h, None);
    assert_eq!(checked(&body), [8, 12, 6, 6, 1, 0]);
    assert_eq!(total_genus(&body), 0);
}

// A cylinder, 2 3 3 3: side (with its seam), top, bottom. The side into the
// top: V2 E3 F2 L3, X = 2 - 3 + 2 - (3 - 2) = 0, G1. The side's loop holds
// both sides of the seam, and both stay in it.
#[test]
fn the_side_of_a_cylinder_with_its_seam_becomes_a_hole() {
    let made = cylinder(1.0, 2.0, &world(), tol()).unwrap();
    let mut body = made.body;
    assert_eq!(checked(&body), [2, 3, 3, 3, 1, 0]);
    let side = faces_where(&body, |p| p.len() == 4)[0];
    let top = faces_where(&body, |p| p.len() == 1 && p[0].z > 0.0)[0];
    let h = some_halfedge(&body, side);
    let all = cycle(&body, h);
    assert!(all.iter().any(|&x| all.contains(&twin(&body, x))), "a seam");
    let hole = kfmrh(&mut body, h, top, None);
    assert_eq!(checked(&body), [2, 3, 2, 3, 1, 0]);
    assert_eq!(total_genus(&body), 1);
    assert_eq!(cycle(&body, h), all);
    let back = mfkrh(&mut body, h, None);
    assert_eq!(body.faces().get(back).unwrap().outer_loop(), hole);
    assert_eq!(checked(&body), [2, 3, 3, 3, 1, 0]);
}

// A shell of two faces made of one closed edge: V1 E1 F2 L2 is as small as a
// shell with a handle can get, and one more handle on each of 1, 2, 4 edges
// per loop changes F and G only.
#[test]
fn a_loop_of_any_length_changes_only_f_and_the_genus() {
    for n in [1, 2, 3, 4] {
        let Ring {
            mut body,
            made,
            old,
            ..
        } = ring(n);
        assert_eq!(checked(&body), [n, n, 2, 2, 1, 0], "{n}");
        kfmrh(&mut body, made, old, None);
        assert_eq!(checked(&body), [n, n, 1, 2, 1, 0], "{n}");
        assert_eq!(total_genus(&body), 1);
        mfkrh(&mut body, made, None);
        assert_eq!(checked(&body), [n, n, 2, 2, 1, 0], "{n}");
    }
}

// ================================================================ (3) links unchanged

// Every link is compared inside `kfmrh` and `mfkrh`. This test adds the
// calls with p-curves, and the fans round a vertex.
#[test]
fn no_link_changes_with_p_curves_either() {
    let Ring {
        mut body,
        made,
        old,
        ..
    } = ring(4);
    let fans: Vec<_> = body
        .vertices()
        .iter()
        .map(|(h, v)| (h, v.outgoing()))
        .collect();
    kfmrh(&mut body, made, old, Some(markers(4, 10.0)));
    let face = FaceGeometry {
        surface: plane_at(9.0),
        pcurves: markers(4, 20.0),
    };
    mfkrh(&mut body, made, Some(face));
    let now: Vec<_> = body
        .vertices()
        .iter()
        .map(|(h, v)| (h, v.outgoing()))
        .collect();
    assert_eq!(now, fans);
}

// ================================================================ (4) the inverse, one way

fn kfmrh_then_mfkrh_restores(
    mut body: Body,
    halfedge: Handle<HalfEdge>,
    into: Handle<Face>,
    same_surface: bool,
) {
    let killed = face_of(&body, halfedge);
    let surface = surface_point(&body, killed);
    let before = snapshot(&body, Some(killed), None);
    let line = face_line(&body, killed, &inner(&body, killed));
    let id = body.faces().id(killed).unwrap();
    let list = shell_faces(&body, shell_of(&body, killed));

    kfmrh(&mut body, halfedge, into, None);
    let new = mfkrh(&mut body, halfedge, None);

    assert_eq!(snapshot(&body, Some(new), None), before);
    assert_eq!(face_line(&body, new, &[]), line);
    // With no geometry the new face is on the old face's surface.
    assert_eq!(surface_point(&body, new) == surface, same_surface);
    assert_ne!(body.faces().id(new).unwrap(), id, "IDs are never reused");
    assert!(body.faces().id(new).unwrap() > id);
    let shell = shell_of(&body, new);
    let rest: Vec<_> = list.into_iter().filter(|&f| f != killed).collect();
    let (last, others) = shell_faces(&body, shell)
        .split_last()
        .map(|(l, o)| (*l, o.to_vec()))
        .unwrap();
    assert_eq!((last, others), (new, rest));
}

#[test]
fn killing_a_face_into_a_hole_and_back_restores_a_ring() {
    for n in [1, 2, 3, 4] {
        let r = ring(n);
        kfmrh_then_mfkrh_restores(r.body, r.made, r.old, true);
    }
    // From the other side: the old face is the one killed.
    for n in [1, 2, 4] {
        let r = ring(n);
        kfmrh_then_mfkrh_restores(r.body, r.back, r.new, true);
    }
}

#[test]
fn killing_a_face_into_a_hole_and_back_restores_a_block() {
    for (killed, into) in [("top", "front"), ("front", "top"), ("bottom", "back")] {
        let body = small_block();
        let (k, i) = (block_face(&body, killed), block_face(&body, into));
        let h = some_halfedge(&body, k);
        kfmrh_then_mfkrh_restores(body, h, i, false);
    }
}

// The killed face is not the last of its shell's list, so that the new one
// takes the last place and the others close up.
#[test]
fn the_new_face_goes_last_in_its_shell() {
    let mut body = small_block();
    let (top, front) = (block_face(&body, "top"), block_face(&body, "front"));
    let before = shell_faces(&body, shell_of(&body, top));
    let h = some_halfedge(&body, top);
    kfmrh(&mut body, h, front, None);
    let new = mfkrh(&mut body, h, None);
    let after = shell_faces(&body, shell_of(&body, new));
    let mut expected: Vec<_> = before.into_iter().filter(|&f| f != top).collect();
    expected.push(new);
    assert_eq!(after, expected);
}

// ================================================================ (5) the inverse, the other way

#[test]
fn making_a_face_of_a_hole_and_killing_it_again_restores_the_body() {
    let mut c = closed_edges(2);
    let (h0, h1, old) = (c.made[0], c.made[1], c.old);
    kfmrh(&mut c.body, h0, old, None);
    kfmrh(&mut c.body, h1, old, None);
    let (l0, l1) = (loop_of(&c.body, h0), loop_of(&c.body, h1));
    assert_eq!(inner(&c.body, old), [l0, l1]);

    // The last hole: everything is as it was.
    let before = snapshot(&c.body, None, None);
    mfkrh(&mut c.body, h1, None);
    kfmrh(&mut c.body, h1, old, None);
    assert_eq!(snapshot(&c.body, None, None), before);

    // The first hole goes back last, and nothing else differs.
    let before = snapshot(&c.body, None, Some(l0));
    mfkrh(&mut c.body, h0, None);
    assert_eq!(inner(&c.body, old), [l1]);
    kfmrh(&mut c.body, h0, old, None);
    assert_eq!(inner(&c.body, old), [l1, l0], "the hole is put last");
    assert_eq!(snapshot(&c.body, None, Some(l0)), before);
}

#[test]
fn a_face_made_of_a_hole_and_killed_again_leaves_a_ring_as_it_was() {
    for n in [1, 2, 3] {
        let Ring {
            mut body,
            made,
            old,
            ..
        } = ring(n);
        kfmrh(&mut body, made, old, None);
        let before = snapshot(&body, None, None);
        mfkrh(&mut body, made, None);
        kfmrh(&mut body, made, old, None);
        assert_eq!(snapshot(&body, None, None), before, "{n}");
    }
}

// ================================================================ (6) p-curves, surface, sense

// The k-th p-curve lands on the k-th halfedge from the given one along `next`,
// whichever halfedge of the loop that is. Markers start at (100 + k, 0).
#[test]
fn the_kth_pcurve_goes_on_the_kth_halfedge_from_the_given_one() {
    for n in [1, 2, 3, 4] {
        for start in 0..n {
            let Ring {
                mut body,
                made,
                old,
                ..
            } = ring(n);
            let from = cycle(&body, made)[start];
            kfmrh(&mut body, from, old, Some(markers(n, 100.0)));
            let all = cycle(&body, from);
            for (k, &h) in all.iter().enumerate() {
                let u = 100.0 + f64::from(u32::try_from(k).unwrap());
                assert_eq!(pcurve_start(&body, h), marker_start(u), "{n} {start} {k}");
            }
        }
    }
}

// A loop of 3 or more starting at a halfedge that is not the one the loop
// names.
#[test]
fn the_start_need_not_be_the_halfedge_the_loop_names() {
    let r = ring(4);
    let Ring {
        mut body,
        made,
        old,
        ..
    } = r;
    let bound = loop_of(&body, made);
    let first = named(&body, bound);
    let from = next(&body, first);
    assert_ne!(from, first);
    kfmrh(&mut body, from, old, Some(markers(4, 100.0)));
    assert_eq!(
        named(&body, bound),
        first,
        "the loop names the same halfedge"
    );
    assert_eq!(pcurve_start(&body, from), marker_start(100.0));
    assert_eq!(pcurve_start(&body, next(&body, from)), marker_start(101.0));
    assert_eq!(pcurve_start(&body, first), marker_start(103.0));
}

#[test]
fn no_pcurves_keeps_the_pcurves() {
    let Ring {
        mut body,
        made,
        old,
        ..
    } = ring(3);
    let before: Vec<_> = body
        .halfedges()
        .iter()
        .map(|(h, _)| pcurve_start(&body, h))
        .collect();
    kfmrh(&mut body, made, old, None);
    let kept: Vec<_> = body
        .halfedges()
        .iter()
        .map(|(h, _)| pcurve_start(&body, h))
        .collect();
    assert_eq!(kept, before);
    mfkrh(&mut body, made, None);
    let kept: Vec<_> = body
        .halfedges()
        .iter()
        .map(|(h, _)| pcurve_start(&body, h))
        .collect();
    assert_eq!(kept, before);
}

#[test]
fn make_face_with_geometry_sets_the_surface_and_the_pcurves() {
    for n in [1, 3, 4] {
        for start in 0..n {
            let Ring {
                mut body,
                made,
                old,
                ..
            } = ring(n);
            kfmrh(&mut body, made, old, None);
            let from = cycle(&body, made)[start];
            let face = FaceGeometry {
                surface: plane_at(7.0),
                pcurves: markers(n, 200.0),
            };
            let new = mfkrh(&mut body, from, Some(face));
            let z = body.faces().get(new).unwrap().surface().evaluate(0.0, 0.0);
            assert_eq!(z, Ok(Point3::new(0.0, 0.0, 7.0)));
            for (k, &h) in cycle(&body, from).iter().enumerate() {
                let u = 200.0 + f64::from(u32::try_from(k).unwrap());
                assert_eq!(pcurve_start(&body, h), marker_start(u), "{n} {start} {k}");
            }
        }
    }
}

#[test]
fn make_face_without_geometry_uses_the_old_surface() {
    let Ring {
        mut body,
        made,
        old,
        ..
    } = ring(2);
    kfmrh(&mut body, made, old, None);
    let new = mfkrh(&mut body, made, None);
    let z = body.faces().get(new).unwrap().surface().evaluate(0.0, 0.0);
    assert_eq!(z, Ok(Point3::new(0.0, 0.0, 3.0)));
}

#[test]
fn the_new_face_has_the_sense_of_the_old_one() {
    for sense in [true, false] {
        for with_geometry in [false, true] {
            let Ring {
                mut body,
                made,
                old,
                ..
            } = ring(2);
            body.set_face_sense(old, sense).unwrap();
            kfmrh(&mut body, made, old, None);
            assert_eq!(body.faces().get(old).unwrap().same_sense(), sense);
            let face = with_geometry.then(|| FaceGeometry {
                surface: plane_at(7.0),
                pcurves: markers(2, 0.0),
            });
            let new = mfkrh(&mut body, made, face);
            assert_eq!(body.faces().get(new).unwrap().same_sense(), sense);
            assert_eq!(body.faces().get(old).unwrap().same_sense(), sense);
        }
    }
}

// KFMRH changes nothing about `into`'s surface or sense, even when the killed
// face had the other sense.
#[test]
fn killing_a_face_leaves_the_sense_of_the_other_alone() {
    for (killed, into) in [(true, false), (false, true)] {
        let Ring {
            mut body,
            made,
            new,
            old,
            ..
        } = ring(2);
        body.set_face_sense(new, killed).unwrap();
        body.set_face_sense(old, into).unwrap();
        kfmrh(&mut body, made, old, None);
        assert_eq!(body.faces().get(old).unwrap().same_sense(), into);
    }
}

// ================================================================ (7) allowed cases

// `into` beside the killed face is the torus case; every ring has it. These
// are the others.

// Into a face that already has a hole: a block with a blind hole, 10 15 8 9.
// The front into the top, whose hole is the rim: F7, L9, G1
// (X = 10 - 15 + 7 - (9 - 7) = 0), and the new hole is the last of two.
#[test]
fn into_a_face_that_already_has_holes() {
    let hole = BlindHole {
        centre: [5.0, 5.0],
        radius: 2.0,
        depth: 4.0,
    };
    let made = block_with_blind_hole([10.0; 3], hole, &world(), tol()).unwrap();
    let mut body = made.body;
    assert_eq!(checked(&body), [10, 15, 8, 9, 1, 0]);
    let (top, front) = (block_face(&body, "top"), block_face(&body, "front"));
    assert_eq!(inner(&body, top).len(), 1);
    let h = some_halfedge(&body, front);
    let rim = inner(&body, top)[0];
    let bound = kfmrh(&mut body, h, top, None);
    assert_eq!(inner(&body, top), [rim, bound]);
    assert_eq!(checked(&body), [10, 15, 7, 9, 1, 0]);
    assert_eq!(total_genus(&body), 1);
    // A second one: X = 10 - 15 + 6 - (9 - 6) = -2, G2.
    let back = block_face(&body, "back");
    let h2 = some_halfedge(&body, back);
    let second = kfmrh(&mut body, h2, top, None);
    assert_eq!(inner(&body, top), [rim, bound, second]);
    assert_eq!(checked(&body), [10, 15, 6, 9, 1, 0]);
    assert_eq!(total_genus(&body), 2);
    mfkrh(&mut body, h2, None);
    mfkrh(&mut body, h, None);
    assert_eq!(checked(&body), [10, 15, 8, 9, 1, 0]);
    assert_eq!(total_genus(&body), 0);
}

// Beside a free boundary: the top of a block is removed (B3), 8 12 5 5 B1,
// four free halfedges. The front is on the boundary. Into the bottom:
// F4, G1 (X = 8 - 12 + 4 + 1 - (5 - 4) = 0). The free twins stay free, B is
// still 1.
#[test]
fn a_face_beside_a_free_boundary() {
    let mut body = small_block();
    let (top, front, bottom) = (
        block_face(&body, "top"),
        block_face(&body, "front"),
        block_face(&body, "bottom"),
    );
    body.remove_face(top).unwrap();
    assert_eq!(checked(&body), [8, 12, 5, 5, 1, 1]);
    assert_eq!(total_genus(&body), 0);
    let free = free_halfedges(&body);
    assert_eq!(free.len(), 4);
    let h = some_halfedge(&body, front);
    assert!(
        cycle(&body, h)
            .iter()
            .any(|&x| free.contains(&twin(&body, x))),
        "the front is on the boundary"
    );
    kfmrh(&mut body, h, bottom, None);
    assert_eq!(checked(&body), [8, 12, 4, 5, 1, 1]);
    assert_eq!(total_genus(&body), 1);
    for &f in &free {
        assert!(parent_loop(&body, f).is_none(), "still free");
    }
    mfkrh(&mut body, h, None);
    assert_eq!(checked(&body), [8, 12, 5, 5, 1, 1]);
    assert_eq!(total_genus(&body), 0);
}

// The killed face is the one beside the boundary and the hole is made in a
// face that is not beside it at all.
#[test]
fn a_face_into_one_far_from_the_free_boundary() {
    let mut body = small_block();
    let (top, front, back) = (
        block_face(&body, "top"),
        block_face(&body, "front"),
        block_face(&body, "back"),
    );
    body.remove_face(top).unwrap();
    let h = some_halfedge(&body, front);
    kfmrh(&mut body, h, back, None);
    assert_eq!(checked(&body), [8, 12, 4, 5, 1, 1]);
    assert_eq!(total_genus(&body), 1);
}

// A killed loop with both sides of an edge: a face with a spur. A closed edge
// on a lone vertex, then a spur inside the new face's loop. The new face's
// loop is the closed edge and the spur's two sides, and its only other twin
// is the old face's.
#[test]
fn a_loop_with_both_sides_of_an_edge() {
    let Ring {
        mut body,
        made,
        new,
        old,
        ..
    } = ring(1);
    let spur = body
        .make_edge_vertex(Corner::Before(made), point(3), segment(point(0), point(3)))
        .unwrap();
    assert_eq!(cycle(&body, made).len(), 3);
    assert_eq!(face_of(&body, spur), new);
    assert_eq!(face_of(&body, twin(&body, spur)), new);
    assert_eq!(checked(&body), [2, 2, 2, 2, 1, 0]);
    kfmrh(&mut body, made, old, Some(markers(3, 50.0)));
    assert_eq!(checked(&body), [2, 2, 1, 2, 1, 0]);
    assert_eq!(total_genus(&body), 1);
    let face = mfkrh(&mut body, spur, None);
    assert_eq!(
        body.faces().get(face).unwrap().outer_loop(),
        loop_of(&body, made)
    );
    assert_eq!(total_genus(&body), 0);
}

// ================================================================ (8) order independence

#[test]
fn two_handles_in_either_order_give_genus_two() {
    let mut results = Vec::new();
    for order in [[0, 1], [1, 0]] {
        let mut c = closed_edges(2);
        let old = c.old;
        assert_eq!(checked(&c.body), [1, 2, 3, 3, 1, 0]);
        for (step, &i) in order.iter().enumerate() {
            let h = c.made[i];
            kfmrh(&mut c.body, h, old, None);
            assert_eq!(total_genus(&c.body), i64::try_from(step).unwrap() + 1);
        }
        // V1 E2 F1 L3: X = 1 - 2 + 1 - (3 - 1) = -2, G2.
        assert_eq!(checked(&c.body), [1, 2, 1, 3, 1, 0]);
        assert_eq!(total_genus(&c.body), 2);
        let holes: Vec<_> = order.iter().map(|&i| loop_of(&c.body, c.made[i])).collect();
        assert_eq!(inner(&c.body, old), holes, "in the order they were made");
        results.push(checked(&c.body));
    }
    assert_eq!(results[0], results[1]);
}

#[test]
fn two_handles_taken_back_in_either_order_give_genus_zero() {
    for first in [0, 1] {
        let mut c = closed_edges(2);
        let old = c.old;
        for i in 0..2 {
            let h = c.made[i];
            kfmrh(&mut c.body, h, old, None);
        }
        let order = [first, 1 - first];
        for (step, &i) in order.iter().enumerate() {
            let h = c.made[i];
            mfkrh(&mut c.body, h, None);
            assert_eq!(total_genus(&c.body), 1 - i64::try_from(step).unwrap());
        }
        assert_eq!(checked(&c.body), [1, 2, 3, 3, 1, 0]);
        assert_eq!(total_genus(&c.body), 0);
        assert!(inner(&c.body, old).is_empty());
    }
}

// ================================================================ (9) the returned values

#[test]
fn the_killed_loop_is_returned_and_is_now_a_hole_of_the_other_face() {
    let Ring {
        mut body,
        made,
        old,
        new,
        ..
    } = ring(3);
    let bound = loop_of(&body, made);
    let got = body.kill_face_make_handle(made, old, None).unwrap();
    assert_eq!(got, bound);
    assert_eq!(body.loops().get(got).unwrap().face(), old);
    assert_eq!(
        body.faces().get(old).unwrap().inner_loops().last(),
        Some(&got)
    );
    assert_eq!(
        body.faces().get(new).err(),
        Some(TopologyError::StaleHandle)
    );
}

#[test]
fn the_new_face_is_returned_with_the_hole_as_its_outer_loop() {
    let Ring {
        mut body,
        made,
        old,
        ..
    } = ring(3);
    let bound = body.kill_face_make_handle(made, old, None).unwrap();
    let shell = shell_of(&body, old);
    let new = body.make_face_kill_handle(made, None).unwrap();
    let f = body.faces().get(new).unwrap();
    assert_eq!(f.outer_loop(), bound);
    assert!(f.inner_loops().is_empty());
    assert_eq!(f.shell(), body.faces().get(old).unwrap().shell());
    assert_eq!(body.shells().get(shell).unwrap().faces().last(), Some(&new));
    assert_eq!(body.loops().get(bound).unwrap().face(), new);
    assert!(
        !body
            .faces()
            .get(old)
            .unwrap()
            .inner_loops()
            .contains(&bound)
    );
}

// IDs: KFMRH makes no entity and so uses no ID. MFKRH makes one face, whose
// ID is above every ID given before.
#[test]
fn only_make_face_uses_an_id() {
    let Ring {
        mut body,
        made,
        old,
        ..
    } = ring(2);
    let before = body.record().unwrap().last_id;
    body.kill_face_make_handle(made, old, None).unwrap();
    assert_eq!(body.record().unwrap().last_id, before);
    let new = body.make_face_kill_handle(made, None).unwrap();
    let after = body.record().unwrap().last_id;
    assert!(after > before);
    assert_eq!(body.faces().id(new).ok(), after);
}
