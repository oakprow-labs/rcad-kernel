//! Behaviour of the per-entity linear tolerance (T1 part 2): `Vertex::tolerance`,
//! `Edge::tolerance`, `Body::set_vertex_tolerance`, `Body::set_edge_tolerance`,
//! and the `tolerance` field of `VertexRecord` and `EdgeRecord`, through the
//! public API only. Written before the code.
//!
//! The expectations are written by hand: a value is `Some(x)` for the `x` the
//! test stored, or `None` for an entity nothing was stored on, and a table of
//! values is a list of IDs and values written down in the test, never read
//! back from the body under test except for the thing being compared. Values
//! are compared by bit pattern, so `-0.0` or a rounded value cannot pass.
//!
//! The values stored for validation tests are below the session's 1e-5, so
//! they stay without effect when `validate` starts to read them (T2).
//!
//! The thresholds of the setters and of `from_record` (`0.0`, `-0.0`, NaN,
//! infinities, `f64::MAX`) and the order of the checks are in
//! `entity_tolerance_boundaries.rs`. Helpers are this file's own.

use geometry::{
    Curve, Curve2, Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Surface, Vector2,
    Vector3,
};
use numeric::Tolerance;
use rcad_topology::{
    Body, BodyKind, BodyRecord, Corner, Edge, EdgeGeometry, Entity, Face, FaceGeometry, Fault,
    HalfEdge, Handle, IdSource, LoadError, Loop, StableId, ValidationError, Vertex,
};
use std::collections::BTreeMap;
use std::sync::Arc;
use test_bodies::{TestBody, block, cylinder, half_cylinder, world};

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

fn twin(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<HalfEdge> {
    body.halfedges().get(halfedge).unwrap().twin()
}

fn origin(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<Vertex> {
    body.halfedges().get(halfedge).unwrap().origin()
}

fn edge_of(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<Edge> {
    body.halfedges().get(halfedge).unwrap().edge()
}

/// The seed: one face on a plane, bounded by a lone vertex at A.
fn seed() -> (Body, Handle<Loop>) {
    let mut body = Body::new(IdSource::new());
    let outer = body.make_vertex_face_shell(A, plane()).unwrap();
    (body, outer)
}

/// The path A B C D from the seed: three edges, the halfedges running along.
fn path() -> (Body, [Handle<HalfEdge>; 3]) {
    let (mut body, outer) = seed();
    let ab = mev(&mut body, Corner::LoneVertex(outer), A, B);
    let at = Corner::Before(twin(&body, ab));
    let bc = mev(&mut body, at, B, C);
    let at = Corner::Before(twin(&body, bc));
    let cd = mev(&mut body, at, C, D);
    (body, [ab, bc, cd])
}

/// Two square faces sharing four edges: the path closed by MEF. Returns the
/// halfedge MEF made, `D` to `A`.
fn pillow() -> (Body, Handle<HalfEdge>) {
    let (mut body, [ab, _, cd]) = path();
    let closing = Corner::Before(twin(&body, cd));
    let da = mef(&mut body, closing, Corner::Before(ab), D, A);
    (body, da)
}

fn block_body() -> Body {
    block([2.0, 3.0, 5.0], &world(), tol()).unwrap().body
}

fn bodies_of_test_bodies() -> Vec<(&'static str, Body)> {
    let made: Vec<(&str, TestBody)> = vec![
        ("block", block([2.0, 3.0, 5.0], &world(), tol()).unwrap()),
        ("cylinder", cylinder(1.0, 2.0, &world(), tol()).unwrap()),
        (
            "half cylinder",
            half_cylinder(1.0, 2.0, &world(), tol()).unwrap(),
        ),
    ];
    made.into_iter().map(|(n, t)| (n, t.body)).collect()
}

// ---------------------------------------------------------------- tables

/// Every vertex and edge, by ID, with its stored value as a bit pattern. IDs
/// are given out by one source, so one map holds both kinds.
type Table = BTreeMap<StableId, Option<u64>>;

fn table(body: &Body) -> Table {
    let mut all = Table::new();
    for (handle, vertex) in body.vertices().iter() {
        let id = body.vertices().id(handle).unwrap();
        assert!(
            all.insert(id, vertex.tolerance().map(f64::to_bits))
                .is_none()
        );
    }
    for (handle, edge) in body.edges().iter() {
        let id = body.edges().id(handle).unwrap();
        assert!(all.insert(id, edge.tolerance().map(f64::to_bits)).is_none());
    }
    all
}

/// The ID of every entity of every kind, in a fixed order.
fn every_id(body: &Body) -> Vec<StableId> {
    let mut all = Vec::new();
    all.extend(
        body.vertices()
            .iter()
            .map(|(h, _)| body.vertices().id(h).unwrap()),
    );
    all.extend(
        body.halfedges()
            .iter()
            .map(|(h, _)| body.halfedges().id(h).unwrap()),
    );
    all.extend(
        body.edges()
            .iter()
            .map(|(h, _)| body.edges().id(h).unwrap()),
    );
    all.extend(
        body.loops()
            .iter()
            .map(|(h, _)| body.loops().id(h).unwrap()),
    );
    all.extend(
        body.faces()
            .iter()
            .map(|(h, _)| body.faces().id(h).unwrap()),
    );
    all.extend(
        body.shells()
            .iter()
            .map(|(h, _)| body.shells().id(h).unwrap()),
    );
    all
}

fn vertex_handles(body: &Body) -> Vec<Handle<Vertex>> {
    body.vertices().iter().map(|(h, _)| h).collect()
}

fn edge_handles(body: &Body) -> Vec<Handle<Edge>> {
    body.edges().iter().map(|(h, _)| h).collect()
}

fn id_of_vertex(body: &Body, vertex: Handle<Vertex>) -> StableId {
    body.vertices().id(vertex).unwrap()
}

fn id_of_edge(body: &Body, edge: Handle<Edge>) -> StableId {
    body.edges().id(edge).unwrap()
}

/// The value stored for the n-th entity set by `fill`: 1e-7 times n + 1, an
/// ordinary number below the session's linear tolerance.
fn value(n: usize) -> f64 {
    1e-7 * (n + 1) as f64
}

/// Stores a different value on every vertex, then every edge.
fn fill(body: &mut Body) {
    let mut n = 0;
    for vertex in vertex_handles(body) {
        body.set_vertex_tolerance(vertex, Some(value(n))).unwrap();
        n += 1;
    }
    for edge in edge_handles(body) {
        body.set_edge_tolerance(edge, Some(value(n))).unwrap();
        n += 1;
    }
}

fn all_none(body: &Body, what: &str) {
    for (id, stored) in table(body) {
        assert_eq!(stored, None, "{what}: {id:?}");
    }
    for (_, vertex) in body.vertices().iter() {
        assert_eq!(vertex.tolerance(), None, "{what}");
    }
    for (_, edge) in body.edges().iter() {
        assert_eq!(edge.tolerance(), None, "{what}");
    }
}

/// What an operator may do to the table: remove the entities in `removed`,
/// add new ones with no value, change nothing else.
fn kept(before: &Table, after: &Table, removed: &[StableId], added: usize) {
    for (id, stored) in before {
        match after.get(id) {
            Some(now) => {
                assert!(!removed.contains(id), "{id:?} should have gone");
                assert_eq!(now, stored, "{id:?} changed");
            }
            None => assert!(removed.contains(id), "{id:?} went"),
        }
    }
    let new: Vec<_> = after
        .iter()
        .filter(|(id, _)| !before.contains_key(id))
        .collect();
    assert_eq!(new.len(), added);
    for (id, stored) in new {
        assert_eq!(*stored, None, "new {id:?} has a value");
    }
}

fn survivors_keep(before: &Table, after: &Table) {
    assert!(!after.is_empty());
    for (id, stored) in after {
        assert_eq!(before.get(id), Some(stored), "{id:?}");
    }
}

// ---------------------------------------------------------------- 1. none to start with

#[test]
fn mvfs_makes_a_vertex_with_no_value() {
    let (body, _) = seed();
    assert_eq!(body.vertices().len(), 1);
    all_none(&body, "MVFS");
}

#[test]
fn mev_makes_a_vertex_and_an_edge_with_no_value() {
    let (mut body, outer) = seed();
    mev(&mut body, Corner::LoneVertex(outer), A, B);
    assert_eq!((body.vertices().len(), body.edges().len()), (2, 1));
    all_none(&body, "MEV");
    let (body, _) = path();
    assert_eq!((body.vertices().len(), body.edges().len()), (4, 3));
    all_none(&body, "MEV chain");
}

#[test]
fn mef_makes_an_edge_with_no_value() {
    let (body, _) = pillow();
    assert_eq!((body.vertices().len(), body.edges().len()), (4, 4));
    all_none(&body, "MEF");
    // A closed edge, from a lone vertex to itself (the line is a placeholder:
    // the operators do not check geometry).
    let (mut body, outer) = seed();
    mef(
        &mut body,
        Corner::LoneVertex(outer),
        Corner::LoneVertex(outer),
        A,
        B,
    );
    assert_eq!(body.edges().len(), 1);
    all_none(&body, "closed MEF");
}

#[test]
fn mekh_makes_an_edge_with_no_value() {
    let (mut body, outer) = seed();
    let ab = mev(&mut body, Corner::LoneVertex(outer), A, B);
    let hole = body.kill_edge_make_hole(ab).unwrap();
    let join = edge_between(A, B);
    body.make_edge_kill_hole(Corner::LoneVertex(outer), Corner::LoneVertex(hole), join)
        .unwrap();
    assert_eq!((body.vertices().len(), body.edges().len()), (2, 1));
    all_none(&body, "MEKH");
}

#[test]
fn every_entity_of_the_test_bodies_has_no_value() {
    for (name, body) in bodies_of_test_bodies() {
        assert!(
            !body.vertices().is_empty() && !body.edges().is_empty(),
            "{name}"
        );
        all_none(&body, name);
    }
}

// ---------------------------------------------------------------- 2. set and get

#[test]
fn a_vertex_value_reads_back_bit_for_bit() {
    let mut body = block_body();
    let vertex = vertex_handles(&body)[3];
    assert_eq!(body.set_vertex_tolerance(vertex, Some(1e-4)), Ok(()));
    let stored = body.vertices().get(vertex).unwrap().tolerance();
    assert_eq!(stored.map(f64::to_bits), Some(1e-4_f64.to_bits()));
}

#[test]
fn an_edge_value_reads_back_bit_for_bit() {
    let mut body = block_body();
    let edge = edge_handles(&body)[5];
    assert_eq!(body.set_edge_tolerance(edge, Some(2.5e-3)), Ok(()));
    let stored = body.edges().get(edge).unwrap().tolerance();
    assert_eq!(stored.map(f64::to_bits), Some(2.5e-3_f64.to_bits()));
}

#[test]
fn setting_a_vertex_changes_only_that_vertex_and_no_id() {
    let template = block_body();
    let ids = every_id(&template);
    let count = vertex_handles(&template).len();
    assert_eq!(count, 8);
    for k in 0..count {
        let mut body = block_body();
        let vertex = vertex_handles(&body)[k];
        body.set_vertex_tolerance(vertex, Some(3e-4)).unwrap();
        let mut expected = table(&template);
        expected.insert(id_of_vertex(&body, vertex), Some(3e-4_f64.to_bits()));
        assert_eq!(table(&body), expected, "vertex {k}");
        assert_eq!(every_id(&body), ids, "vertex {k}");
    }
}

#[test]
fn setting_an_edge_changes_only_that_edge_and_no_id() {
    let template = block_body();
    let ids = every_id(&template);
    let count = edge_handles(&template).len();
    assert_eq!(count, 12);
    for k in 0..count {
        let mut body = block_body();
        let edge = edge_handles(&body)[k];
        body.set_edge_tolerance(edge, Some(3e-4)).unwrap();
        let mut expected = table(&template);
        expected.insert(id_of_edge(&body, edge), Some(3e-4_f64.to_bits()));
        assert_eq!(table(&body), expected, "edge {k}");
        assert_eq!(every_id(&body), ids, "edge {k}");
    }
}

#[test]
fn an_edge_value_is_not_copied_to_its_vertices_and_a_vertex_value_not_to_its_edges() {
    let mut body = block_body();
    let edge = edge_handles(&body)[0];
    let first = body.edges().get(edge).unwrap().halfedge();
    let ends = [origin(&body, first), origin(&body, twin(&body, first))];
    body.set_edge_tolerance(edge, Some(1e-4)).unwrap();
    for end in ends {
        assert_eq!(body.vertices().get(end).unwrap().tolerance(), None);
    }
    // And the other way: a vertex of that edge, and the edges that leave it.
    let mut body = block_body();
    let vertex = vertex_handles(&body)[0];
    body.set_vertex_tolerance(vertex, Some(1e-4)).unwrap();
    let outgoing = body.vertices().get(vertex).unwrap().outgoing().unwrap();
    let edge = edge_of(&body, outgoing);
    assert_eq!(body.edges().get(edge).unwrap().tolerance(), None);
    for (_, edge) in body.edges().iter() {
        assert_eq!(edge.tolerance(), None);
    }
}

#[test]
fn distinct_values_on_every_entity_each_read_back() {
    let mut body = block_body();
    fill(&mut body);
    let mut n = 0;
    for vertex in vertex_handles(&body) {
        let stored = body.vertices().get(vertex).unwrap().tolerance();
        assert_eq!(stored.map(f64::to_bits), Some(value(n).to_bits()));
        n += 1;
    }
    for edge in edge_handles(&body) {
        let stored = body.edges().get(edge).unwrap().tolerance();
        assert_eq!(stored.map(f64::to_bits), Some(value(n).to_bits()));
        n += 1;
    }
    assert_eq!(n, 20);
}

#[test]
fn setting_again_replaces_the_value() {
    let mut body = block_body();
    let vertex = vertex_handles(&body)[0];
    body.set_vertex_tolerance(vertex, Some(1e-4)).unwrap();
    body.set_vertex_tolerance(vertex, Some(7e-3)).unwrap();
    let stored = body.vertices().get(vertex).unwrap().tolerance();
    assert_eq!(stored.map(f64::to_bits), Some(7e-3_f64.to_bits()));
    let edge = edge_handles(&body)[0];
    body.set_edge_tolerance(edge, Some(1e-4)).unwrap();
    body.set_edge_tolerance(edge, Some(7e-3)).unwrap();
    let stored = body.edges().get(edge).unwrap().tolerance();
    assert_eq!(stored.map(f64::to_bits), Some(7e-3_f64.to_bits()));
}

#[test]
fn setting_none_clears_the_value() {
    let mut body = block_body();
    let (vertex, edge) = (vertex_handles(&body)[1], edge_handles(&body)[1]);
    body.set_vertex_tolerance(vertex, Some(1e-4)).unwrap();
    body.set_edge_tolerance(edge, Some(1e-4)).unwrap();
    assert_eq!(body.set_vertex_tolerance(vertex, None), Ok(()));
    assert_eq!(body.set_edge_tolerance(edge, None), Ok(()));
    assert_eq!(body.vertices().get(vertex).unwrap().tolerance(), None);
    assert_eq!(body.edges().get(edge).unwrap().tolerance(), None);
    all_none(&body, "cleared");
    // Clearing a value that was never there is allowed too.
    assert_eq!(body.set_vertex_tolerance(vertex, None), Ok(()));
    assert_eq!(body.set_edge_tolerance(edge, None), Ok(()));
    all_none(&body, "cleared twice");
}

#[test]
fn clearing_one_entity_leaves_the_others() {
    let mut body = block_body();
    fill(&mut body);
    let before = table(&body);
    let vertex = vertex_handles(&body)[2];
    body.set_vertex_tolerance(vertex, None).unwrap();
    let mut expected = before;
    expected.insert(id_of_vertex(&body, vertex), None);
    assert_eq!(table(&body), expected);
}

// ---------------------------------------------------------------- 3. operators that keep entities

#[test]
fn kef_keeps_every_value_but_the_edge_it_kills() {
    let (mut body, da) = pillow();
    fill(&mut body);
    let before = table(&body);
    let killed = id_of_edge(&body, edge_of(&body, da));
    body.kill_edge_face(da, None).unwrap();
    kept(&before, &table(&body), &[killed], 0);
}

#[test]
fn mef_on_existing_entities_keeps_their_values_and_the_new_edge_has_none() {
    let (mut body, [ab, _, cd]) = path();
    fill(&mut body);
    let before = table(&body);
    let closing = Corner::Before(twin(&body, cd));
    mef(&mut body, closing, Corner::Before(ab), D, A);
    kept(&before, &table(&body), &[], 1);
}

#[test]
fn mev_keeps_the_start_vertex_value_and_the_new_vertex_and_edge_have_none() {
    let (mut body, outer) = seed();
    let a = vertex_handles(&body)[0];
    body.set_vertex_tolerance(a, Some(1e-4)).unwrap();
    let before = table(&body);
    mev(&mut body, Corner::LoneVertex(outer), A, B);
    kept(&before, &table(&body), &[], 2);
}

#[test]
fn kev_keeps_the_start_vertex_value_and_removes_the_end_vertex_with_its_value() {
    let (mut body, outer) = seed();
    let ab = mev(&mut body, Corner::LoneVertex(outer), A, B);
    let (a, b) = (origin(&body, ab), origin(&body, twin(&body, ab)));
    let edge = edge_of(&body, ab);
    body.set_vertex_tolerance(a, Some(1e-4)).unwrap();
    body.set_vertex_tolerance(b, Some(2e-4)).unwrap();
    body.set_edge_tolerance(edge, Some(3e-4)).unwrap();
    let before = table(&body);
    let (b_id, e_id) = (id_of_vertex(&body, b), id_of_edge(&body, edge));
    body.kill_edge_vertex(ab).unwrap();
    let after = table(&body);
    kept(&before, &after, &[b_id, e_id], 0);
    // Written out: one entity left, the start, with its own value.
    assert_eq!(after.len(), 1);
    assert_eq!(body.vertices().get(a).unwrap().tolerance(), Some(1e-4));
    // It is not merged: the end's value is not the start's.
    assert_ne!(body.vertices().get(a).unwrap().tolerance(), Some(2e-4));
}

#[test]
fn kemh_and_mekh_keep_the_vertices_and_the_new_edge_has_none() {
    let (mut body, outer) = seed();
    let ab = mev(&mut body, Corner::LoneVertex(outer), A, B);
    let (a, b) = (origin(&body, ab), origin(&body, twin(&body, ab)));
    let edge = edge_of(&body, ab);
    body.set_vertex_tolerance(a, Some(1e-4)).unwrap();
    body.set_vertex_tolerance(b, Some(2e-4)).unwrap();
    body.set_edge_tolerance(edge, Some(3e-4)).unwrap();
    let before = table(&body);
    let edge_id = id_of_edge(&body, edge);

    let hole = body.kill_edge_make_hole(ab).unwrap();
    let apart = table(&body);
    kept(&before, &apart, &[edge_id], 0);
    assert_eq!(apart.len(), 2);

    let join = edge_between(A, B);
    body.make_edge_kill_hole(Corner::LoneVertex(outer), Corner::LoneVertex(hole), join)
        .unwrap();
    let joined = table(&body);
    kept(&apart, &joined, &[], 1);
    assert_eq!(body.vertices().get(a).unwrap().tolerance(), Some(1e-4));
    assert_eq!(body.vertices().get(b).unwrap().tolerance(), Some(2e-4));
}

#[test]
fn remove_face_and_cap_boundary_keep_every_value() {
    let mut body = block_body();
    fill(&mut body);
    let before = table(&body);
    let face = body.faces().iter().next().map(|(h, _)| h).unwrap();
    let boundary = body.remove_face(face).unwrap();
    assert_eq!(table(&body), before);
    let pcurves = (0..4)
        .map(|k| -> Arc<dyn Curve2 + Send + Sync> {
            let domain = ParameterRange::new(0.0, 1.0).unwrap();
            let line = Line2::new(Point2::new(k as f64, 7.0), Vector2::new(1.0, 0.0), domain);
            Arc::new(line.unwrap())
        })
        .collect();
    let geometry = FaceGeometry {
        surface: plane(),
        pcurves,
    };
    body.cap_boundary(boundary, geometry).unwrap();
    assert_eq!(table(&body), before);
}

#[test]
fn remove_faces_keeps_the_values_of_what_remains() {
    let mut body = block_body();
    fill(&mut body);
    let before = table(&body);
    let faces: Vec<Handle<Face>> = body.faces().iter().map(|(h, _)| h).take(2).collect();
    body.remove_faces(&faces).unwrap();
    survivors_keep(&before, &table(&body));
    // One face alone, by the same call.
    let mut body = block_body();
    fill(&mut body);
    let before = table(&body);
    let face = body.faces().iter().next().map(|(h, _)| h).unwrap();
    body.remove_faces(&[face]).unwrap();
    assert_eq!(table(&body), before);
}

#[test]
fn set_face_sense_and_set_kind_keep_every_value() {
    let mut body = block_body();
    fill(&mut body);
    let before = table(&body);
    let face = body.faces().iter().next().map(|(h, _)| h).unwrap();
    body.set_face_sense(face, false).unwrap();
    assert_eq!(table(&body), before);
    body.set_kind(BodyKind::Sheet);
    assert_eq!(table(&body), before);
    body.set_kind(BodyKind::Solid);
    assert_eq!(table(&body), before);
}

// ---------------------------------------------------------------- 4. validate does not read them

#[test]
fn validate_gives_the_same_result_on_a_valid_box_with_and_without_values() {
    let mut body = block_body();
    assert_eq!(body.validate(tol()), Ok(()));
    assert_eq!(body.validate_structure(tol()), Ok(()));
    fill(&mut body);
    assert_eq!(body.validate(tol()), Ok(()));
    assert_eq!(body.validate_structure(tol()), Ok(()));
}

#[test]
fn validate_reports_the_same_fault_and_entity_with_and_without_values() {
    // A solid with a face removed: its free edges are a fault of `validate`
    // and not of `validate_structure`.
    let open = || {
        let mut body = block_body();
        let face = body.faces().iter().next().map(|(h, _)| h).unwrap();
        body.remove_face(face).unwrap();
        body
    };
    let bare = open();
    let expected = bare.validate(tol());
    let Err(ValidationError { fault, entity }) = expected else {
        panic!("an open solid must not validate");
    };
    assert_eq!(fault, Fault::FreeEdgeOnSolid);
    assert!(matches!(entity, Entity::Edge(_)));
    let bare_structure = bare.validate_structure(tol());
    assert_eq!(bare_structure, Ok(()));

    let mut filled = open();
    fill(&mut filled);
    // Entities have the same handles, so the same entity is the same value.
    assert_eq!(filled.validate(tol()), expected);
    assert_eq!(filled.validate_structure(tol()), bare_structure);
}

#[test]
fn validate_structure_reports_the_same_coincidence_fault_with_and_without_values() {
    // Three lone vertices on an axis at 0, 0.25 and 0.5 under a tolerance of
    // 0.5: the middle is coincident with both ends, and the ends are not
    // coincident with each other (a gap of exactly the tolerance is apart).
    let t = Tolerance::new(0.5, 1e-11).unwrap();
    let make = || {
        let mut body = Body::new(IdSource::new());
        for x in [0.0, 0.25, 0.5] {
            body.make_vertex_face_shell(Point3::new(x, 0.0, 0.0), plane())
                .unwrap();
        }
        body
    };
    let bare = make();
    let middle = vertex_handles(&bare)[1];
    let expected = Err(ValidationError {
        fault: Fault::CoincidenceNotTransitive,
        entity: Entity::Vertex(middle),
    });
    assert_eq!(bare.validate_structure(t), expected);
    assert_eq!(bare.validate(t), expected);
    let mut filled = make();
    fill(&mut filled);
    assert_eq!(filled.validate_structure(t), expected);
    assert_eq!(filled.validate(t), expected);
}

// ---------------------------------------------------------------- 5. records

fn record_values(record: &BodyRecord) -> BTreeMap<StableId, Option<u64>> {
    let mut all = BTreeMap::new();
    for r in &record.vertices {
        all.insert(r.id, r.tolerance.map(f64::to_bits));
    }
    for r in &record.edges {
        all.insert(r.id, r.tolerance.map(f64::to_bits));
    }
    all
}

#[test]
fn a_record_carries_the_values_and_none_for_the_rest() {
    let mut body = block_body();
    let (v, e) = (vertex_handles(&body)[2], edge_handles(&body)[4]);
    body.set_vertex_tolerance(v, Some(1e-4)).unwrap();
    body.set_edge_tolerance(e, Some(9e-4)).unwrap();
    let record = body.record().unwrap();
    let mut expected = Table::new();
    for (id, stored) in table(&block_body()) {
        expected.insert(id, stored);
    }
    expected.insert(id_of_vertex(&body, v), Some(1e-4_f64.to_bits()));
    expected.insert(id_of_edge(&body, e), Some(9e-4_f64.to_bits()));
    assert_eq!(record_values(&record), expected);
}

#[test]
fn from_record_restores_the_values() {
    let mut body = block_body();
    fill(&mut body);
    let record = body.record().unwrap();
    let loaded = Body::from_record(&record, IdSource::new(), tol()).unwrap();
    assert_eq!(table(&loaded), table(&body));
    assert_eq!(every_id(&loaded), every_id(&body));
}

#[test]
fn a_value_put_in_a_record_is_stored_on_the_entity() {
    let mut record = block_body().record().unwrap();
    record.vertices[0].tolerance = Some(4e-5);
    record.edges[1].tolerance = Some(6e-5);
    let (vid, eid) = (record.vertices[0].id, record.edges[1].id);
    let body = Body::from_record(&record, IdSource::new(), tol()).unwrap();
    let mut expected = table(&block_body());
    expected.insert(vid, Some(4e-5_f64.to_bits()));
    expected.insert(eid, Some(6e-5_f64.to_bits()));
    assert_eq!(table(&body), expected);
}

#[test]
fn record_from_record_record_gives_equal_records() {
    for (name, mut body) in bodies_of_test_bodies() {
        for round in 0..2 {
            let first = body.record().unwrap();
            let loaded = Body::from_record(&first, IdSource::new(), tol()).unwrap();
            assert_eq!(loaded.record().unwrap(), first, "{name} round {round}");
            fill(&mut body);
        }
    }
}

#[test]
fn values_at_the_ends_of_the_range_survive_a_record_round_trip_bit_for_bit() {
    let values = [
        5e-324,
        f64::from_bits(2),
        1e-5_f64.next_down(),
        1e-5,
        1e-5_f64.next_up(),
        1e-4,
    ];
    // Above the growth limit (T2) a record still holds the value, bit for
    // bit, but it does not load with this tolerance.
    let too_loose = [1.0, f64::MAX.next_down(), f64::MAX];
    // The vertex stored first, in the body a record loads to.
    let clean = Body::from_record(&block_body().record().unwrap(), IdSource::new(), tol());
    let first = vertex_handles(&clean.unwrap())[0];
    for &x in values.iter().chain(&too_loose) {
        let mut body = block_body();
        let (v, e) = (vertex_handles(&body)[0], edge_handles(&body)[0]);
        body.set_vertex_tolerance(v, Some(x)).unwrap();
        body.set_edge_tolerance(e, Some(x)).unwrap();
        let record = body.record().unwrap();
        assert_eq!(
            record.vertices[0].tolerance.map(f64::to_bits),
            Some(x.to_bits())
        );
        if too_loose.contains(&x) {
            let error = Body::from_record(&record, IdSource::new(), tol()).err();
            assert_eq!(
                error,
                Some(LoadError::Invalid(ValidationError {
                    fault: Fault::ToleranceTooLoose,
                    entity: Entity::Vertex(first),
                })),
                "{x:e}"
            );
            continue;
        }
        let loaded = Body::from_record(&record, IdSource::new(), tol()).unwrap();
        assert_eq!(table(&loaded), table(&body), "{x:e}");
        assert_eq!(loaded.record().unwrap(), record, "{x:e}");
    }
}

#[test]
fn a_record_with_no_value_anywhere_loads_with_no_value() {
    let record = block_body().record().unwrap();
    assert!(record_values(&record).values().all(|v| v.is_none()));
    let body = Body::from_record(&record, IdSource::new(), tol()).unwrap();
    all_none(&body, "loaded");
}

// ---------------------------------------------------------------- 6. JSON

#[cfg(feature = "serde")]
mod json {
    use super::*;
    use rcad_topology::{EdgeRecord, VertexRecord};
    use records::{CurveRecord, RangeRecord};
    use std::path::PathBuf;

    fn id(n: u64) -> StableId {
        StableId::new(n).unwrap()
    }

    fn vertex(tolerance: Option<f64>) -> VertexRecord {
        VertexRecord {
            id: id(1),
            position: Point3::new(0.0, 0.0, 0.0),
            outgoing: Some(id(6)),
            tolerance,
        }
    }

    fn edge(tolerance: Option<f64>) -> EdgeRecord {
        EdgeRecord {
            id: id(8),
            halfedge: id(6),
            curve: CurveRecord::Line {
                origin: Point3::new(0.0, 0.0, 0.0),
                direction: Vector3::new(1.0, 0.0, 0.0),
                domain: RangeRecord {
                    start: 0.0,
                    end: 1.0,
                },
            },
            tolerance,
        }
    }

    // The oracle: JSON written by hand.
    const VERTEX_WITHOUT: &str = r#"{"id":1,"position":{"x":0.0,"y":0.0,"z":0.0},"outgoing":6}"#;
    const VERTEX_WITH: &str =
        r#"{"id":1,"position":{"x":0.0,"y":0.0,"z":0.0},"outgoing":6,"tolerance":0.0001}"#;
    const EDGE_WITHOUT: &str = r#"{"id":8,"halfedge":6,"curve":{"kind":"Line","origin":{"x":0.0,"y":0.0,"z":0.0},"direction":{"x":1.0,"y":0.0,"z":0.0},"domain":{"start":0.0,"end":1.0}}}"#;
    const EDGE_WITH: &str = r#"{"id":8,"halfedge":6,"curve":{"kind":"Line","origin":{"x":0.0,"y":0.0,"z":0.0},"direction":{"x":1.0,"y":0.0,"z":0.0},"domain":{"start":0.0,"end":1.0}},"tolerance":0.0001}"#;

    #[test]
    fn a_vertex_writes_its_value_last_and_nothing_when_none() {
        assert_eq!(
            serde_json::to_string(&vertex(Some(1e-4))).unwrap(),
            VERTEX_WITH
        );
        assert_eq!(
            serde_json::to_string(&vertex(None)).unwrap(),
            VERTEX_WITHOUT
        );
    }

    #[test]
    fn an_edge_writes_its_value_last_and_nothing_when_none() {
        assert_eq!(serde_json::to_string(&edge(Some(1e-4))).unwrap(), EDGE_WITH);
        assert_eq!(serde_json::to_string(&edge(None)).unwrap(), EDGE_WITHOUT);
    }

    #[test]
    fn a_vertex_reads_with_or_without_the_key() {
        let with: VertexRecord = serde_json::from_str(VERTEX_WITH).unwrap();
        assert_eq!(with, vertex(Some(1e-4)));
        let without: VertexRecord = serde_json::from_str(VERTEX_WITHOUT).unwrap();
        assert_eq!(without.tolerance, None);
        assert_eq!(without, vertex(None));
    }

    #[test]
    fn an_edge_reads_with_or_without_the_key() {
        let with: EdgeRecord = serde_json::from_str(EDGE_WITH).unwrap();
        assert_eq!(with, edge(Some(1e-4)));
        let without: EdgeRecord = serde_json::from_str(EDGE_WITHOUT).unwrap();
        assert_eq!(without.tolerance, None);
        assert_eq!(without, edge(None));
    }

    #[test]
    fn a_null_value_loads_as_none_and_is_not_written_back() {
        let null_vertex =
            r#"{"id":1,"position":{"x":0.0,"y":0.0,"z":0.0},"outgoing":6,"tolerance":null}"#;
        let read: VertexRecord = serde_json::from_str(null_vertex).unwrap();
        assert_eq!(read.tolerance, None);
        assert_eq!(serde_json::to_string(&read).unwrap(), VERTEX_WITHOUT);

        let null_edge = format!(
            "{},\"tolerance\":null}}",
            &EDGE_WITHOUT[..EDGE_WITHOUT.len() - 1]
        );
        let read: EdgeRecord = serde_json::from_str(&null_edge).unwrap();
        assert_eq!(read.tolerance, None);
        assert_eq!(serde_json::to_string(&read).unwrap(), EDGE_WITHOUT);
    }

    #[test]
    fn values_round_trip_through_json_bit_for_bit() {
        for x in [
            5e-324,
            1e-5_f64.next_down(),
            1e-5,
            1e-5_f64.next_up(),
            1e-4,
            0.1,
            f64::MAX,
        ] {
            let text = serde_json::to_string(&vertex(Some(x))).unwrap();
            let read: VertexRecord = serde_json::from_str(&text).unwrap();
            assert_eq!(read.tolerance.map(f64::to_bits), Some(x.to_bits()), "{x:e}");
            let text = serde_json::to_string(&edge(Some(x))).unwrap();
            let read: EdgeRecord = serde_json::from_str(&text).unwrap();
            assert_eq!(read.tolerance.map(f64::to_bits), Some(x.to_bits()), "{x:e}");
        }
    }

    #[test]
    fn a_body_with_no_value_writes_no_tolerance_key_anywhere() {
        for (name, body) in bodies_of_test_bodies() {
            let record = body.record().unwrap();
            let compact = serde_json::to_string(&record).unwrap();
            let pretty = serde_json::to_string_pretty(&record).unwrap();
            assert!(!compact.contains("tolerance"), "{name}");
            assert!(!pretty.contains("tolerance"), "{name}");
        }
    }

    #[test]
    fn a_body_with_values_writes_one_key_for_each_in_pretty_json_too() {
        let mut body = block_body();
        let (v, e) = (vertex_handles(&body)[0], edge_handles(&body)[0]);
        body.set_vertex_tolerance(v, Some(1e-4)).unwrap();
        body.set_edge_tolerance(e, Some(5e-5)).unwrap();
        let record = body.record().unwrap();
        let compact = serde_json::to_string(&record).unwrap();
        assert_eq!(compact.matches(r#""tolerance":"#).count(), 2);
        assert_eq!(compact.matches(r#","tolerance":0.0001}"#).count(), 1);
        assert_eq!(compact.matches(r#","tolerance":0.00005}"#).count(), 1);
        let read: BodyRecord = serde_json::from_str(&compact).unwrap();
        assert_eq!(read, record);
        let loaded = Body::from_record(&read, IdSource::new(), tol()).unwrap();
        assert_eq!(table(&loaded), table(&body));
    }

    fn fixtures() -> Vec<(String, String)> {
        let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("examples/data");
        let mut all: Vec<_> = std::fs::read_dir(&dir)
            .unwrap()
            .map(|entry| entry.unwrap().path())
            .filter(|path| path.extension().is_some_and(|x| x == "json"))
            .map(|path| {
                let name = path.file_stem().unwrap().to_string_lossy().into_owned();
                (name, std::fs::read_to_string(&path).unwrap())
            })
            .collect();
        all.sort();
        // square_sheet, square_sheet_split, box, cylinder, two_sided_square,
        // two_sided_square_split.
        assert_eq!(all.len(), 6);
        all
    }

    #[test]
    fn every_fixture_loads_with_no_value_and_is_written_back_byte_for_byte() {
        for (name, original) in fixtures() {
            assert!(!original.contains("tolerance"), "{name}");
            let record: BodyRecord = serde_json::from_str(&original).unwrap();
            assert!(
                record_values(&record).values().all(|v| v.is_none()),
                "{name}"
            );
            // The examples write pretty JSON ending in a newline.
            let written = serde_json::to_string_pretty(&record).unwrap() + "\n";
            assert_eq!(written, original, "{name}");
            // And through a body.
            let loaded = Body::from_record(&record, IdSource::new(), tol()).unwrap();
            all_none(&loaded, &name);
            let saved = serde_json::to_string_pretty(&loaded.record().unwrap()).unwrap() + "\n";
            assert_eq!(saved, original, "{name}");
        }
    }

    #[test]
    fn a_fixture_with_values_added_writes_them_last_in_each_object() {
        let (_, original) = fixtures()
            .into_iter()
            .find(|(name, _)| name == "two_sided_square")
            .unwrap();
        let mut record: BodyRecord = serde_json::from_str(&original).unwrap();
        // Vertex 1 (outgoing 6) and edge 8 (halfedge 6) in the file.
        assert_eq!((record.vertices[0].id, record.edges[0].id), (id(1), id(8)));
        record.vertices[0].tolerance = Some(1e-4);
        record.edges[0].tolerance = Some(5e-5);
        let written = serde_json::to_string_pretty(&record).unwrap() + "\n";
        // Hand-written: the vertex object ends with the key, after `outgoing`,
        // and the edge object ends with it, after `curve`.
        assert!(
            written.contains("      \"outgoing\": 6,\n      \"tolerance\": 0.0001\n    },"),
            "{written}"
        );
        assert!(
            written.contains("        }\n      },\n      \"tolerance\": 0.00005\n    },"),
            "{written}"
        );
        assert_eq!(written.matches("tolerance").count(), 2);
        // Taking the two keys out gives the original file back.
        let without = written
            .replace(",\n      \"tolerance\": 0.0001", "")
            .replace(",\n      \"tolerance\": 0.00005", "");
        assert_eq!(without, original);
        let read: BodyRecord = serde_json::from_str(&written).unwrap();
        assert_eq!(read, record);
        let body = Body::from_record(&read, IdSource::new(), tol()).unwrap();
        assert_eq!(body.record().unwrap(), record);
    }
}
