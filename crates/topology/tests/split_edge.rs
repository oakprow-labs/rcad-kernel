//! `Body::split_edge_make_vertex` (SEMV) and its inverse
//! `Body::join_edges_kill_vertex` (JEKV), P5-5, through the public API only.
//! Written before the code.
//!
//! The oracle is the plan's: a split adds one vertex and one edge, and leaves
//! faces, loops, shells, free cycles and the genus as they were; `validate`
//! passes; split then join gives the same body apart from the IDs of edges and
//! halfedges, which are compared by a canonical walk keyed on vertex and loop
//! IDs, never on edge or halfedge IDs. Counts are (V, E, F, L, S, B, Hl, Hf):
//! vertices, edges, faces, loops, shells, free cycles, halfedges on loops,
//! free halfedges. G is solved from `V - E + F + B - (L - F) - 2(S - G) = 0`,
//! never read from the body. Helpers are this file's own.

use geometry::{
    Circle, Circle2, Curve, Curve2, Line, Line2, ParameterRange, Point2, Point3, Vector2, Vector3,
};
use numeric::Tolerance;
use rcad_topology::{
    Body, BodyKind, Corner, Edge, EdgeGeometry, HalfEdge, Handle, IdSource, LoopBoundary, StableId,
    TopologyError, ValidationError,
};
use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::sync::Arc;
use test_bodies::{block, cylinder, world};

fn tol() -> Tolerance {
    Tolerance::default()
}

// ---------------------------------------------------------------- bodies

fn small_block() -> Body {
    block([2.0, 3.0, 5.0], &world(), tol()).unwrap().body
}

fn small_cylinder() -> Body {
    cylinder(1.5, 4.0, &world(), tol()).unwrap().body
}

fn twin(body: &Body, h: Handle<HalfEdge>) -> Handle<HalfEdge> {
    body.halfedges().get(h).unwrap().twin()
}

fn sides(body: &Body, edge: Handle<Edge>) -> (Handle<HalfEdge>, Handle<HalfEdge>) {
    let own = body.edges().get(edge).unwrap().halfedge();
    (own, twin(body, own))
}

fn is_closed(body: &Body, edge: Handle<Edge>) -> bool {
    let (own, back) = sides(body, edge);
    let origin = |h| body.halfedges().get(h).unwrap().origin();
    origin(own) == origin(back)
}

fn loops_of(
    body: &Body,
    edge: Handle<Edge>,
) -> (
    Option<Handle<rcad_topology::Loop>>,
    Option<Handle<rcad_topology::Loop>>,
) {
    let (own, back) = sides(body, edge);
    let side = |h| body.halfedges().get(h).unwrap().parent_loop();
    (side(own), side(back))
}

/// The first edge, in the body's order, that `pick` accepts.
fn find_edge(body: &Body, pick: impl Fn(&Body, Handle<Edge>) -> bool) -> Handle<Edge> {
    body.edges()
        .iter()
        .map(|(h, _)| h)
        .find(|&e| pick(body, e))
        .expect("the body has such an edge")
}

/// An edge between two faces, with two different vertices.
fn ordinary(body: &Body, e: Handle<Edge>) -> bool {
    let (a, b) = loops_of(body, e);
    !is_closed(body, e) && a.is_some() && b.is_some() && a != b
}

/// An edge with one loop on both sides and two different vertices.
fn seam(body: &Body, e: Handle<Edge>) -> bool {
    let (a, b) = loops_of(body, e);
    !is_closed(body, e) && a.is_some() && a == b
}

fn closed(body: &Body, e: Handle<Edge>) -> bool {
    is_closed(body, e)
}

/// An edge whose twin side is free.
fn free_twin(body: &Body, e: Handle<Edge>) -> bool {
    let (a, b) = loops_of(body, e);
    a.is_some() && b.is_none()
}

/// An edge whose own side is free.
fn free_own(body: &Body, e: Handle<Edge>) -> bool {
    let (a, b) = loops_of(body, e);
    a.is_none() && b.is_some()
}

/// A block with its first face taken away, valid as a sheet.
fn open_block() -> Body {
    let mut body = small_block();
    let face = body.faces().iter().next().unwrap().0;
    body.remove_face(face).unwrap();
    body.set_kind(BodyKind::Sheet);
    body
}

// ---------------------------------------------------------------- geometry

type SharedCurve = Arc<dyn Curve + Send + Sync>;
type SharedCurve2 = Arc<dyn Curve2 + Send + Sync>;

/// The same curve on `range`, with the parameter unchanged.
fn part(curve: &dyn Curve, range: ParameterRange) -> SharedCurve {
    if let Some(line) = curve.as_any().downcast_ref::<Line>() {
        return Arc::new(Line::new(line.origin(), line.direction(), range, tol()).unwrap());
    }
    let circle = curve
        .as_any()
        .downcast_ref::<Circle>()
        .expect("a line or a circle");
    Arc::new(Circle::new(*circle.frame(), circle.radius(), range, tol()).unwrap())
}

fn part2(curve: &dyn Curve2, range: ParameterRange) -> SharedCurve2 {
    if let Some(line) = curve.as_any().downcast_ref::<Line2>() {
        return Arc::new(Line2::new(line.origin(), line.velocity(), range).unwrap());
    }
    let circle = curve
        .as_any()
        .downcast_ref::<Circle2>()
        .expect("a line or a circle");
    let made = Circle2::new(circle.centre(), circle.start(), circle.winding(), range);
    Arc::new(made.unwrap())
}

/// A p-curve that no real face has, for a free side.
fn stand_in() -> SharedCurve2 {
    let domain = ParameterRange::new(0.0, 1.0).unwrap();
    Arc::new(Line2::new(Point2::new(-77.0, -77.0), Vector2::new(1.0, 0.0), domain).unwrap())
}

/// The geometry of `edge` on `range`: its curve and the p-curve of each side,
/// or a stand-in for a free side.
fn geometry_on(body: &Body, edge: Handle<Edge>, range: ParameterRange) -> EdgeGeometry {
    let (own, back) = sides(body, edge);
    let pcurve = |h: Handle<HalfEdge>| {
        body.halfedges()
            .get(h)
            .unwrap()
            .pcurve()
            .map_or_else(stand_in, |p| part2(p, range))
    };
    EdgeGeometry {
        curve: part(body.edges().get(edge).unwrap().curve(), range),
        along: pcurve(own),
        against: pcurve(back),
    }
}

/// The edge's own geometry again, for a join that undoes a split.
fn whole(body: &Body, edge: Handle<Edge>) -> EdgeGeometry {
    let domain = body.edges().get(edge).unwrap().curve().domain();
    geometry_on(body, edge, domain)
}

/// Where to split `edge`, at the fraction `at` of its domain, and the
/// geometry of the two halves, from the start of its curve.
fn halves(body: &Body, edge: Handle<Edge>, at: f64) -> (Point3, EdgeGeometry, EdgeGeometry) {
    let curve = body.edges().get(edge).unwrap().curve();
    let domain = curve.domain();
    let s = domain.start() + at * domain.length();
    let first = ParameterRange::new(domain.start(), s).unwrap();
    let second = ParameterRange::new(s, domain.end()).unwrap();
    let position = curve.evaluate(s).unwrap();
    (
        position,
        geometry_on(body, edge, first),
        geometry_on(body, edge, second),
    )
}

fn split(body: &mut Body, edge: Handle<Edge>) -> Handle<HalfEdge> {
    let (position, first, second) = halves(body, edge, 0.5);
    body.split_edge_make_vertex(edge, position, first, second)
        .unwrap()
}

// ---------------------------------------------------------------- reading a body

type Counts = [usize; 8];

/// Free halfedges, one list per cycle, each found by walking `next`.
fn free_cycles(body: &Body) -> Vec<Vec<Handle<HalfEdge>>> {
    let mut seen = HashSet::new();
    let mut cycles = Vec::new();
    for (start, h) in body.halfedges().iter() {
        if h.parent_loop().is_some() || seen.contains(&start) {
            continue;
        }
        let mut cycle = Vec::new();
        let mut at = start;
        while seen.insert(at) {
            cycle.push(at);
            at = body.halfedges().get(at).unwrap().next();
        }
        cycles.push(cycle);
    }
    cycles
}

fn counts(body: &Body) -> Counts {
    let on_loops = body
        .halfedges()
        .iter()
        .filter(|(_, h)| h.parent_loop().is_some())
        .count();
    [
        body.vertices().len(),
        body.edges().len(),
        body.faces().len(),
        body.loops().len(),
        body.shells().len(),
        free_cycles(body).len(),
        on_loops,
        body.halfedges().len() - on_loops,
    ]
}

/// G from the Euler-Poincaré formula with boundaries, which must give a whole
/// number.
fn genus(c: Counts) -> i64 {
    let [v, e, f, l, s, b] = [c[0], c[1], c[2], c[3], c[4], c[5]].map(|n| n as i64);
    let twice = 2 * s - (v - e + 2 * f + b - l);
    assert_eq!(twice % 2, 0, "{c:?}");
    twice / 2
}

fn vid(body: &Body, v: Handle<rcad_topology::Vertex>) -> u64 {
    body.vertices().id(v).unwrap().get()
}

fn lid(body: &Body, l: Handle<rcad_topology::Loop>) -> u64 {
    body.loops().id(l).unwrap().get()
}

/// A halfedge named by what survives a split and a join: its two vertices
/// and its loop (0 for a free side).
type Key = (u64, u64, u64);

fn key(body: &Body, h: Handle<HalfEdge>) -> Key {
    let halfedge = body.halfedges().get(h).unwrap();
    let end = body.halfedges().get(halfedge.twin()).unwrap().origin();
    let side = halfedge.parent_loop().map_or(0, |l| lid(body, l));
    (vid(body, halfedge.origin()), vid(body, end), side)
}

fn point_bits(p: Point3) -> [u64; 3] {
    [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]
}

fn curve_sig(curve: &dyn Curve) -> Vec<u64> {
    let d = curve.domain();
    let mut sig = vec![d.start().to_bits(), d.end().to_bits()];
    for t in [d.start(), d.start() + 0.375 * d.length(), d.end()] {
        sig.extend(point_bits(curve.evaluate(t).unwrap()));
    }
    sig
}

fn curve2_sig(curve: Option<&(dyn Curve2 + Send + Sync)>) -> Vec<u64> {
    let Some(curve) = curve else {
        return Vec::new();
    };
    let d = curve.domain();
    let mut sig = vec![d.start().to_bits(), d.end().to_bits()];
    for t in [d.start(), d.start() + 0.375 * d.length(), d.end()] {
        let p = curve.evaluate(t).unwrap();
        sig.extend([p.u.to_bits(), p.v.to_bits()]);
    }
    sig
}

/// Every link and every piece of geometry, with edges and halfedges named by
/// [`key`] rather than by ID or handle. Two bodies that differ only in the IDs
/// of their edges and halfedges give the same string.
fn canonical(body: &Body) -> String {
    let mut halfedges = BTreeMap::new();
    for (h, halfedge) in body.halfedges().iter() {
        let edge = body.edges().get(halfedge.edge()).unwrap();
        let entry = (
            key(body, halfedge.next()),
            key(body, halfedge.prev()),
            key(body, halfedge.twin()),
            edge.halfedge() == h,
            curve_sig(edge.curve()),
            edge.tolerance().map(f64::to_bits),
            curve2_sig(halfedge.pcurve()),
        );
        let previous = halfedges.insert(key(body, h), entry);
        assert!(previous.is_none(), "two halfedges share a key");
    }
    let vertices: BTreeMap<_, _> = body
        .vertices()
        .iter()
        .map(|(v, vertex)| {
            let outgoing = vertex.outgoing().map(|h| key(body, h));
            let tolerance = vertex.tolerance().map(f64::to_bits);
            (
                vid(body, v),
                (point_bits(vertex.position()), outgoing, tolerance),
            )
        })
        .collect();
    let loops: BTreeMap<_, _> = body
        .loops()
        .iter()
        .map(|(l, lp)| {
            let boundary = match lp.boundary() {
                LoopBoundary::Vertex(v) => (vid(body, v), 0, 0),
                LoopBoundary::HalfEdges(h) => key(body, h),
            };
            let face = body.faces().id(lp.face()).unwrap();
            (lid(body, l), (face, boundary))
        })
        .collect();
    let faces: BTreeMap<_, _> = body
        .faces()
        .iter()
        .map(|(f, face)| {
            let inner: Vec<_> = face.inner_loops().iter().map(|&l| lid(body, l)).collect();
            let surface = face.surface() as *const _ as *const () as usize;
            let entry = (
                body.shells().id(face.shell()).unwrap(),
                lid(body, face.outer_loop()),
                inner,
                face.same_sense(),
                surface,
            );
            (body.faces().id(f).unwrap(), entry)
        })
        .collect();
    let shells: BTreeMap<_, _> = body
        .shells()
        .iter()
        .map(|(s, shell)| {
            let faces: Vec<_> = shell
                .faces()
                .iter()
                .map(|&f| body.faces().id(f).unwrap())
                .collect();
            (body.shells().id(s).unwrap(), faces)
        })
        .collect();
    format!(
        "{:?}",
        (body.kind(), halfedges, vertices, loops, faces, shells)
    )
}

fn ids<T>(entities: &rcad_topology::Entities<T>) -> BTreeSet<StableId> {
    entities
        .iter()
        .map(|(h, _)| entities.id(h).unwrap())
        .collect()
}

/// Everything, IDs included, and the record without its last ID (an ID taken
/// before a failure is not given back).
fn exact(body: &Body) -> String {
    let mut record = body.record().unwrap();
    record.last_id = None;
    let handles: Vec<_> = body.halfedges().iter().map(|(h, _)| h).collect();
    format!(
        "{}{:?}{:?}{:?}{handles:?}",
        canonical(body),
        ids(body.halfedges()),
        ids(body.edges()),
        record
    )
}

/// `body` loaded again from its record with exactly `left` IDs to give out,
/// and a clone of the source it draws from.
fn with_ids_left(body: &Body, left: u64) -> (Body, IdSource) {
    let mut record = body.record().unwrap();
    record.last_id = StableId::new(u64::MAX - left);
    let source = IdSource::new();
    let loaded = Body::from_record(&record, source.clone(), tol()).unwrap();
    (loaded, source)
}

fn last(source: &IdSource) -> u64 {
    source.last().map_or(0, StableId::get)
}

/// The edge of `loaded` with the ID `edge` has in `body`.
fn same_edge(body: &Body, loaded: &Body, edge: Handle<Edge>) -> Handle<Edge> {
    let id = body.edges().id(edge).unwrap();
    loaded.edges().handle(id).unwrap()
}

fn same_halfedge(body: &Body, loaded: &Body, h: Handle<HalfEdge>) -> Handle<HalfEdge> {
    let id = body.halfedges().id(h).unwrap();
    loaded.halfedges().handle(id).unwrap()
}

// ---------------------------------------------------------------- the oracle

/// Splits `edge` and checks the plan's oracle, then joins the halves and
/// checks that the body is back, apart from IDs.
fn round_trip(body: Body, edge: Handle<Edge>, note: &str) {
    round_trip_with(body, edge, note, Body::validate);
}

type Check = fn(&Body, Tolerance) -> Result<(), ValidationError>;

/// [`round_trip`] with another check than `validate`, for a body whose
/// geometry is only a placeholder.
fn round_trip_with(mut body: Body, edge: Handle<Edge>, note: &str, check: Check) {
    assert_eq!(check(&body, tol()), Ok(()), "{note}: the fixture");
    let before = counts(&body);
    let shape = canonical(&body);
    let old_halfedges = ids(body.halfedges());
    let old_edges = ids(body.edges());
    let (own, back) = sides(&body, edge);
    let gone = [
        body.edges().id(edge).unwrap(),
        body.halfedges().id(own).unwrap(),
        body.halfedges().id(back).unwrap(),
    ];
    let original = whole(&body, edge);
    let source_last = body.record().unwrap().last_id.unwrap().get();

    let onward = split(&mut body, edge);

    let after = counts(&body);
    let on_loops = usize::from(loops_of_halfedge(&body, onward).is_some())
        + usize::from(
            body.halfedges()
                .get(twin(&body, onward))
                .unwrap()
                .parent_loop()
                .is_some(),
        );
    let mut grown = before;
    grown[0] += 1;
    grown[1] += 1;
    grown[6] += on_loops;
    grown[7] += 2 - on_loops;
    assert_eq!(
        after, grown,
        "{note}: V and E up by one, the rest unchanged"
    );
    assert_eq!(genus(after), genus(before), "{note}");
    assert_eq!(check(&body, tol()), Ok(()), "{note}: after the split");

    // Both halves are new, and so are their halfedges; the old ones are gone.
    let first_half = body.halfedges().get(onward).unwrap().prev();
    let new_halfedges = [
        onward,
        twin(&body, onward),
        first_half,
        twin(&body, first_half),
    ];
    for h in new_halfedges {
        let id = body.halfedges().id(h).unwrap();
        assert!(!old_halfedges.contains(&id), "{note}");
        assert!(id.get() > source_last, "{note}");
    }
    for h in [onward, first_half] {
        let id = body
            .edges()
            .id(body.halfedges().get(h).unwrap().edge())
            .unwrap();
        assert!(!old_edges.contains(&id), "{note}");
    }
    assert_ne!(
        body.halfedges().get(onward).unwrap().edge(),
        body.halfedges().get(first_half).unwrap().edge(),
        "{note}"
    );
    assert_eq!(
        body.edges().handle(gone[0]),
        Err(TopologyError::UnknownId),
        "{note}"
    );
    for id in &gone[1..] {
        assert_eq!(
            body.halfedges().handle(*id),
            Err(TopologyError::UnknownId),
            "{note}"
        );
    }
    assert_eq!(
        body.edges().get(edge).err(),
        Some(TopologyError::StaleHandle)
    );

    let middle = body.halfedges().get(onward).unwrap().origin();
    let middle_id = body.vertices().id(middle).unwrap();
    let halves_ids = [onward, first_half].map(|h| {
        body.edges()
            .id(body.halfedges().get(h).unwrap().edge())
            .unwrap()
    });
    let joined = body.join_edges_kill_vertex(onward, original).unwrap();
    assert_eq!(counts(&body), before, "{note}: after the join");
    assert_eq!(check(&body, tol()), Ok(()), "{note}: after the join");
    assert_eq!(canonical(&body), shape, "{note}: split then join");
    assert_eq!(
        body.vertices().handle(middle_id),
        Err(TopologyError::UnknownId)
    );
    for id in halves_ids {
        assert_eq!(
            body.edges().handle(id),
            Err(TopologyError::UnknownId),
            "{note}"
        );
    }
    let joined_edge = body.halfedges().get(joined).unwrap().edge();
    let joined_id = body.edges().id(joined_edge).unwrap();
    assert!(!old_edges.contains(&joined_id) && !halves_ids.contains(&joined_id));
}

fn loops_of_halfedge(body: &Body, h: Handle<HalfEdge>) -> Option<Handle<rcad_topology::Loop>> {
    body.halfedges().get(h).unwrap().parent_loop()
}

#[test]
fn an_ordinary_edge_of_a_box() {
    let body = small_block();
    let edge = find_edge(&body, ordinary);
    round_trip(body, edge, "box edge");
}

#[test]
fn every_edge_of_a_box_and_a_cylinder() {
    for (name, make) in [
        ("box", small_block as fn() -> Body),
        ("cylinder", small_cylinder),
    ] {
        let all: Vec<_> = make().edges().iter().map(|(e, _)| e).collect();
        for edge in all {
            round_trip(make(), edge, &format!("{name} edge {edge:?}"));
        }
    }
}

#[test]
fn a_seam() {
    let body = small_cylinder();
    let edge = find_edge(&body, seam);
    round_trip(body, edge, "seam");
}

#[test]
fn a_closed_edge() {
    let body = small_cylinder();
    let edge = find_edge(&body, closed);
    round_trip(body, edge, "closed edge");
}

#[test]
fn a_free_edge_either_way_round() {
    let body = open_block();
    let edge = find_edge(&body, free_twin);
    round_trip(body, edge, "free twin");

    let mut body = open_block();
    body.invert().unwrap();
    let edge = find_edge(&body, free_own);
    round_trip(body, edge, "free own side");
}

#[test]
fn an_inverted_box() {
    let mut body = small_block();
    body.invert().unwrap();
    let edge = find_edge(&body, ordinary);
    round_trip(body, edge, "inverted box");
}

// The halves run the way the old curve does: each one's own halfedge is on
// the side of the old edge's own halfedge, and `along` and `against` go on
// the sides as they do for a new edge. The returned halfedge starts at the
// new vertex and continues the old own halfedge; the one before it is the
// first half's.
#[test]
fn the_halves_follow_the_old_curve() {
    let mut body = small_block();
    let edge = find_edge(&body, ordinary);
    let (own, back) = sides(&body, edge);
    let (start, end) = {
        let h = body.halfedges().get(own).unwrap();
        (h.origin(), body.halfedges().get(h.twin()).unwrap().origin())
    };
    let (own_loop, back_loop) = loops_of(&body, edge);
    let (position, first, second) = halves(&body, edge, 0.25);
    let sigs = |g: &EdgeGeometry| {
        (
            curve_sig(&*g.curve),
            curve2_sig(Some(&*g.along)),
            curve2_sig(Some(&*g.against)),
        )
    };
    let (first_sig, second_sig) = (sigs(&first), sigs(&second));
    let onward = body
        .split_edge_make_vertex(edge, position, first, second)
        .unwrap();
    let before = body.halfedges().get(onward).unwrap().prev();
    let middle = body.halfedges().get(onward).unwrap().origin();
    assert_eq!(body.vertices().get(middle).unwrap().position(), position);
    assert_eq!(body.vertices().get(middle).unwrap().tolerance(), None);
    for (h, sig, from, to) in [
        (before, first_sig, start, middle),
        (onward, second_sig, middle, end),
    ] {
        let halfedge = body.halfedges().get(h).unwrap();
        let other = body.halfedges().get(halfedge.twin()).unwrap();
        let edge = body.edges().get(halfedge.edge()).unwrap();
        assert_eq!(edge.halfedge(), h);
        assert_eq!((halfedge.origin(), other.origin()), (from, to));
        assert_eq!(
            (halfedge.parent_loop(), other.parent_loop()),
            (own_loop, back_loop)
        );
        let got = (
            curve_sig(edge.curve()),
            curve2_sig(halfedge.pcurve()),
            curve2_sig(other.pcurve()),
        );
        assert_eq!(got, sig);
    }
    assert!(body.halfedges().get(own).is_err() && body.halfedges().get(back).is_err());
    assert_eq!(body.validate(tol()), Ok(()));
}

// A free side stays free: the p-curve given for it is not used.
#[test]
fn a_free_side_gets_no_pcurve() {
    let mut body = open_block();
    let edge = find_edge(&body, free_twin);
    let onward = split(&mut body, edge);
    let before = body.halfedges().get(onward).unwrap().prev();
    for h in [onward, before] {
        let back = body.halfedges().get(twin(&body, h)).unwrap();
        assert!(back.parent_loop().is_none() && back.pcurve().is_none());
        assert!(body.halfedges().get(h).unwrap().pcurve().is_some());
    }
}

// The new vertex is the only one with a single free halfedge more; the free
// cycle runs through it and is one longer.
#[test]
fn a_free_cycle_grows_by_one() {
    let mut body = open_block();
    let edge = find_edge(&body, free_twin);
    let length = free_cycles(&body)[0].len();
    split(&mut body, edge);
    assert_eq!(free_cycles(&body).len(), 1);
    assert_eq!(free_cycles(&body)[0].len(), length + 1);
}

// Both halves get the old edge's stored tolerance; a join keeps the larger of
// two, and a stored value is larger than none.
#[test]
fn tolerances_are_copied_and_the_larger_is_kept() {
    let mut body = small_block();
    let edge = find_edge(&body, ordinary);
    body.set_edge_tolerance(edge, Some(0.002)).unwrap();
    let original = whole(&body, edge);
    let onward = split(&mut body, edge);
    let before = body.halfedges().get(onward).unwrap().prev();
    let tolerance = |body: &Body, h: Handle<HalfEdge>| {
        let e = body.halfedges().get(h).unwrap().edge();
        body.edges().get(e).unwrap().tolerance()
    };
    assert_eq!(tolerance(&body, onward), Some(0.002));
    assert_eq!(tolerance(&body, before), Some(0.002));

    for (a, b, kept) in [
        (Some(0.002), Some(0.003), Some(0.003)),
        (Some(0.003), Some(0.002), Some(0.003)),
        (None, Some(0.002), Some(0.002)),
        (Some(0.002), None, Some(0.002)),
        (None, None, None),
    ] {
        let mut body = small_block();
        let edge = find_edge(&body, ordinary);
        let original = whole(&body, edge);
        let onward = split(&mut body, edge);
        let first = body.halfedges().get(onward).unwrap().prev();
        let edge_of = |h| body.halfedges().get(h).unwrap().edge();
        let (first_edge, second_edge) = (edge_of(first), edge_of(onward));
        body.set_edge_tolerance(first_edge, a).unwrap();
        body.set_edge_tolerance(second_edge, b).unwrap();
        let joined = body.join_edges_kill_vertex(onward, original).unwrap();
        assert_eq!(tolerance(&body, joined), kept, "{a:?} {b:?}");
    }
    let joined = body.join_edges_kill_vertex(onward, original).unwrap();
    assert_eq!(tolerance(&body, joined), Some(0.002));
}

// The join's curve runs the way the halfedge it is given does; the result is
// the halfedge on that side.
#[test]
fn a_join_returns_the_halfedge_on_the_side_it_was_given() {
    let mut body = small_block();
    let edge = find_edge(&body, ordinary);
    let (own, _) = sides(&body, edge);
    let start = body.halfedges().get(own).unwrap().origin();
    let side = loops_of(&body, edge).0;
    let original = whole(&body, edge);
    let onward = split(&mut body, edge);
    let joined = body.join_edges_kill_vertex(onward, original).unwrap();
    let halfedge = body.halfedges().get(joined).unwrap();
    assert_eq!(halfedge.origin(), start);
    assert_eq!(halfedge.parent_loop(), side);
    let edge = body.edges().get(halfedge.edge()).unwrap();
    assert_eq!(edge.halfedge(), joined);
}

// ---------------------------------------------------------------- running out of IDs

type Pick = fn(&Body, Handle<Edge>) -> bool;

/// A body and which of its edges to split, by name.
fn fixture(name: &str) -> (Body, Pick) {
    match name {
        "box" => (small_block(), ordinary),
        "seam" => (small_cylinder(), seam),
        "closed" => (small_cylinder(), closed),
        _ => (open_block(), free_twin),
    }
}

// A split makes a vertex, two edges and four halfedges: seven IDs. With fewer
// left it is refused, with the body as it was; the IDs it took before running
// out are not given back.
#[test]
fn a_split_needs_seven_ids() {
    for name in ["box", "seam", "closed", "free"] {
        let (body, pick) = fixture(name);
        let edge = find_edge(&body, pick);
        for left in 0..=8_u64 {
            let (mut loaded, source) = with_ids_left(&body, left);
            let edge = same_edge(&body, &loaded, edge);
            let (position, first, second) = halves(&loaded, edge, 0.5);
            let before = exact(&loaded);
            let start = last(&source);
            let made = loaded.split_edge_make_vertex(edge, position, first, second);
            if left < 7 {
                assert_eq!(made, Err(TopologyError::IdsExhausted), "{name} {left} left");
                assert_eq!(exact(&loaded), before, "{name} {left} left");
                assert_eq!(last(&source), u64::MAX, "{name} {left} left");
            } else {
                assert!(made.is_ok(), "{name} {left} left");
                assert_eq!(last(&source), start + 7, "{name} {left} left");
                assert_eq!(loaded.validate(tol()), Ok(()), "{name} {left} left");
            }
        }
    }
}

// A join makes one edge and two halfedges: three IDs.
#[test]
fn a_join_needs_three_ids() {
    for name in ["box", "seam", "closed", "free"] {
        let (mut body, pick) = fixture(name);
        let edge = find_edge(&body, pick);
        let original = whole(&body, edge);
        let onward = split(&mut body, edge);
        for left in 0..=4_u64 {
            let (mut loaded, source) = with_ids_left(&body, left);
            let onward = same_halfedge(&body, &loaded, onward);
            let geometry = EdgeGeometry {
                curve: original.curve.clone(),
                along: original.along.clone(),
                against: original.against.clone(),
            };
            let before = exact(&loaded);
            let start = last(&source);
            let made = loaded.join_edges_kill_vertex(onward, geometry);
            if left < 3 {
                assert_eq!(made, Err(TopologyError::IdsExhausted), "{name} {left} left");
                assert_eq!(exact(&loaded), before, "{name} {left} left");
                assert_eq!(last(&source), u64::MAX, "{name} {left} left");
            } else {
                assert!(made.is_ok(), "{name} {left} left");
                assert_eq!(last(&source), start + 3, "{name} {left} left");
                assert_eq!(loaded.validate(tol()), Ok(()), "{name} {left} left");
            }
        }
    }
}

// ---------------------------------------------------------------- refusals

#[test]
fn a_split_refuses_a_stale_edge_and_a_position_that_is_not_finite() {
    let mut body = small_block();
    let edge = find_edge(&body, ordinary);
    let (position, first, second) = halves(&body, edge, 0.5);
    let (_, again, more) = halves(&body, edge, 0.5);
    let before = exact(&body);
    let nan = Point3::new(f64::NAN, 0.0, 0.0);
    let made = body.split_edge_make_vertex(edge, nan, first, second);
    assert_eq!(made, Err(TopologyError::NonFinitePosition));
    assert_eq!(exact(&body), before);
    let infinite = Point3::new(0.0, f64::INFINITY, 0.0);
    let (_, first, second) = halves(&body, edge, 0.5);
    let made = body.split_edge_make_vertex(edge, infinite, first, second);
    assert_eq!(made, Err(TopologyError::NonFinitePosition));
    assert_eq!(exact(&body), before);

    split(&mut body, edge);
    let before = exact(&body);
    let made = body.split_edge_make_vertex(edge, position, again, more);
    assert_eq!(made, Err(TopologyError::StaleHandle));
    assert_eq!(exact(&body), before);
}

/// A plane with one face: a spur `a b` from a lone vertex, then `b c` along
/// the same line, and optionally `b d` off it, so that `b` has one, two or
/// three edges. Returns the body and the halfedge `b c`, or, with one edge,
/// `b a`.
fn spur(edges_at_b: usize) -> (Body, Handle<HalfEdge>) {
    let segment = straight;
    let (a, b) = (Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0));
    let (c, d) = (Point3::new(2.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0));
    let mut body = Body::new(IdSource::new());
    body.set_kind(BodyKind::Sheet);
    let outer = body.make_vertex_face_shell(a, plane()).unwrap();
    let ab = body
        .make_edge_vertex(Corner::LoneVertex(outer), b, segment(a, b))
        .unwrap();
    let ba = twin(&body, ab);
    if edges_at_b == 1 {
        return (body, ba);
    }
    let bc = body
        .make_edge_vertex(Corner::Before(ba), c, segment(b, c))
        .unwrap();
    if edges_at_b == 3 {
        body.make_edge_vertex(Corner::Before(ba), d, segment(b, d))
            .unwrap();
    }
    (body, bc)
}

fn plane() -> Arc<dyn geometry::Surface + Send + Sync> {
    let (z, x) = (Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0));
    let side = ParameterRange::new(-10.0, 10.0).unwrap();
    let frame = geometry::Frame::new(Point3::new(0.0, 0.0, 0.0), z, x, tol()).unwrap();
    Arc::new(geometry::Plane::new(frame, side, side, tol()).unwrap())
}

fn straight(from: Point3, to: Point3) -> EdgeGeometry {
    let line = Line::between(from, to, tol()).unwrap();
    let d = line.direction();
    let pcurve: SharedCurve2 = Arc::new(
        Line2::new(
            Point2::new(from.x, from.y),
            Vector2::new(d.x, d.y),
            line.domain(),
        )
        .unwrap(),
    );
    EdgeGeometry {
        curve: Arc::new(line),
        along: pcurve.clone(),
        against: pcurve,
    }
}

// The boundary of the join: the vertex the halfedge starts at must have
// exactly two edges. One is `VertexHasOneEdge`, three `VertexHasOtherEdges`,
// each with the body as it was and no ID used.
#[test]
fn a_join_needs_a_vertex_of_two_edges() {
    let (a, c) = (Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0));
    for (edges_at_b, expected) in [
        (1, Err(TopologyError::VertexHasOneEdge)),
        (2, Ok(())),
        (3, Err(TopologyError::VertexHasOtherEdges)),
    ] {
        let (mut body, bc) = spur(edges_at_b);
        let source_last = body.record().unwrap().last_id;
        let before = exact(&body);
        let shape = counts(&body);
        let made = body.join_edges_kill_vertex(bc, straight(a, c));
        assert_eq!(made.map(|_| ()), expected, "{edges_at_b} edges at b");
        if expected.is_err() {
            assert_eq!(exact(&body), before, "{edges_at_b} edges at b");
            assert_eq!(body.record().unwrap().last_id, source_last);
        } else {
            let mut joined = shape;
            joined[0] -= 1;
            joined[1] -= 1;
            joined[6] -= 2;
            assert_eq!(counts(&body), joined);
            assert_eq!(body.validate_structure(tol()), Ok(()));
        }
    }
}

// A closed edge alone at its vertex: both ends at the vertex are one edge, so
// there is nothing to join it to, from either side.
#[test]
fn a_join_refuses_a_closed_edge_alone_at_its_vertex() {
    let a = Point3::new(0.0, 0.0, 0.0);
    let mut body = Body::new(IdSource::new());
    body.set_kind(BodyKind::Sheet);
    let lone = body.make_vertex_face_shell(a, plane()).unwrap();
    let corner = Corner::LoneVertex(lone);
    let ring = {
        let (z, x) = (Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0));
        let frame = geometry::Frame::new(Point3::new(-1.0, 0.0, 0.0), z, x, tol()).unwrap();
        let turn = ParameterRange::FULL_TURN;
        let start = Vector2::new(1.0, 0.0);
        let winding = geometry::Winding::CounterClockwise;
        let pcurve: SharedCurve2 =
            Arc::new(Circle2::new(Point2::new(-1.0, 0.0), start, winding, turn).unwrap());
        EdgeGeometry {
            curve: Arc::new(Circle::new(frame, 1.0, turn, tol()).unwrap()),
            along: pcurve.clone(),
            against: pcurve,
        }
    };
    let ring = body.make_edge_face(corner, corner, ring, None).unwrap();
    let before = exact(&body);
    for h in [ring, twin(&body, ring)] {
        let made = body.join_edges_kill_vertex(h, straight(a, Point3::new(1.0, 0.0, 0.0)));
        assert_eq!(made.map(|_| ()), Err(TopologyError::ClosedEdge));
        assert_eq!(exact(&body), before);
    }
}

#[test]
fn a_join_refuses_a_stale_halfedge() {
    let mut body = small_block();
    let edge = find_edge(&body, ordinary);
    let original = whole(&body, edge);
    let again = whole(&body, edge);
    let onward = split(&mut body, edge);
    body.join_edges_kill_vertex(onward, original).unwrap();
    let before = exact(&body);
    let made = body.join_edges_kill_vertex(onward, again);
    assert_eq!(made.map(|_| ()), Err(TopologyError::StaleHandle));
    assert_eq!(exact(&body), before);
}

// A join at the old end of a split edge instead of the new vertex. The ends
// of a box edge keep three edges each; the vertex of a split rim of a
// cylinder has the two halves and the seam.
#[test]
fn a_join_at_an_old_end_is_refused() {
    for (mut body, pick) in [
        (small_block(), ordinary as Pick),
        (small_cylinder(), closed),
    ] {
        let edge = find_edge(&body, pick);
        let onward = split(&mut body, edge);
        let first_half = body.halfedges().get(onward).unwrap().prev();
        let before = exact(&body);
        let geometry = whole(&body, body.halfedges().get(first_half).unwrap().edge());
        let made = body.join_edges_kill_vertex(first_half, geometry);
        assert_eq!(made.map(|_| ()), Err(TopologyError::VertexHasOtherEdges));
        assert_eq!(exact(&body), before);
    }
}

// The operators keep the formula with free halfedges too: a split of a free
// edge, then a cap on the longer boundary, gives a closed box with one more
// vertex and edge.
#[test]
fn a_split_free_edge_can_be_capped() {
    let mut body = open_block();
    let edge = find_edge(&body, free_twin);
    split(&mut body, edge);
    let boundary = free_cycles(&body)[0][0];
    let n = free_cycles(&body)[0].len();
    let pcurves = (0..n).map(|_| stand_in()).collect();
    let surface = plane();
    body.cap_boundary(boundary, rcad_topology::FaceGeometry { surface, pcurves })
        .unwrap();
    assert_eq!(counts(&body), [9, 13, 6, 6, 1, 0, 26, 0]);
    assert_eq!(genus(counts(&body)), 0);
    assert_eq!(body.validate_structure(tol()), Ok(()));
}

// The smallest loops: an edge whose next is its own twin, at the end of a
// spur, alone and at the tip of a longer one.
#[test]
fn the_end_of_a_spur() {
    for edges in [1, 2] {
        let (body, h) = spur(edges);
        let tip = body.halfedges().get(h).unwrap().edge();
        let (own, back) = sides(&body, tip);
        assert_eq!(body.halfedges().get(own).unwrap().next(), back);
        let check: Check = Body::validate_structure;
        round_trip_with(body, tip, &format!("spur of {edges}"), check);
    }
}

// The two-sided square of docs/usage.md, with its back face turned so that both
// faces wind the right way, passes `validate` before and after.
#[test]
fn a_square_sheet() {
    let corners = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
    ];
    let mut body = Body::new(IdSource::new());
    body.set_kind(BodyKind::Sheet);
    let outer = body.make_vertex_face_shell(corners[0], plane()).unwrap();
    let first = body
        .make_edge_vertex(
            Corner::LoneVertex(outer),
            corners[1],
            straight(corners[0], corners[1]),
        )
        .unwrap();
    let mut last = first;
    for i in 1..3 {
        let at = Corner::Before(twin(&body, last));
        let geometry = straight(corners[i], corners[i + 1]);
        last = body.make_edge_vertex(at, corners[i + 1], geometry).unwrap();
    }
    let at = Corner::Before(twin(&body, last));
    let geometry = straight(corners[3], corners[0]);
    let front = body
        .make_edge_face(at, Corner::Before(first), geometry, None)
        .unwrap();
    let back = body
        .halfedges()
        .get(twin(&body, front))
        .unwrap()
        .parent_loop();
    let back = body.loops().get(back.unwrap()).unwrap().face();
    assert!(body.validate(tol()).is_err(), "both faces wind one way");
    body.set_face_sense(back, false).unwrap();
    let edge = body.halfedges().get(first).unwrap().edge();
    round_trip(body, edge, "square sheet");
}

// A join given the other halfedge at the new vertex: the curve runs that way,
// from the old end back to the old start, and the result is on that side and
// is the new edge's own halfedge.
#[test]
fn a_join_from_the_other_side() {
    let mut body = small_block();
    let edge = find_edge(&body, ordinary);
    let (own, back) = sides(&body, edge);
    let start = body.halfedges().get(own).unwrap().origin();
    let end = body.halfedges().get(back).unwrap().origin();
    let back_loop = body.halfedges().get(back).unwrap().parent_loop();
    let onward = split(&mut body, edge);
    let first_half = body.halfedges().get(onward).unwrap().prev();
    let other = twin(&body, first_half);
    let middle = body.halfedges().get(onward).unwrap().origin();
    assert_eq!(body.halfedges().get(other).unwrap().origin(), middle);
    let geometry = whole(&body, body.halfedges().get(other).unwrap().edge());
    let joined = body.join_edges_kill_vertex(other, geometry).unwrap();
    let halfedge = body.halfedges().get(joined).unwrap();
    let start_of_twin = body.halfedges().get(halfedge.twin()).unwrap().origin();
    assert_eq!(halfedge.parent_loop(), back_loop);
    assert_eq!((halfedge.origin(), start_of_twin), (end, start));
    let edge = body.edges().get(halfedge.edge()).unwrap();
    assert_eq!(edge.halfedge(), joined);
    assert_eq!(body.validate_structure(tol()), Ok(()));
}
