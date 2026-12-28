//! The growth limit of stored tolerances (docs/plan.md T2, part 1) at its
//! boundaries on a vertex and on an edge, and the order of the faults around
//! it. Written before the code, through the public API only.
//!
//! (The file name differs from the one the brief gave, because another writer
//! already holds `tolerance_growth_boundaries.rs`.)
//!
//! The rule under test (spec, "Growth limit" and "Errors and their order"):
//!
//! - a stored value `x` passes iff `x <= t.max_entity_linear()` (f64 `<=`),
//!   where the limit is `fl(10 * s)`; `None` always passes; above it the body
//!   is refused with `Fault::ToleranceTooLoose` naming the entity;
//! - checked in `validate_structure` (so also in `validate` and
//!   `from_record`), after `NonFinitePosition` and before
//!   `CoincidenceNotTransitive`; and, in `validate`, before
//!   `FreeEdgeOnSolid`;
//! - every vertex in storage order, then every edge in storage order: the
//!   first failing one is named;
//! - `from_record`: `InvalidTolerance` (per entity, at creation) comes before
//!   `Invalid(ToleranceTooLoose)`.
//!
//! Oracles. The limits of the sessions are bit patterns computed once with
//! Python floats (`10.0 * s`, IEEE binary64) and pasted below; see the numeric
//! crate's `growth_limit_boundaries.rs` for the derivation. `prev` and `next`
//! are `f64::from_bits(bits -/+ 1)`, the neighbours of a positive finite value
//! with nothing rounded. The test bodies are the wire `a - b` of two vertices
//! 1.0 apart, and a box; their vertices are never within a session tolerance
//! of each other, so no coincidence fault can hide the answer.
//!
//! Mutations these tests must catch: `<` for `<=` (the at-the-limit rows);
//! the exact real `10 s` instead of the rounded f64 (the `prev(1e-5)` and
//! `1e-6` rows); the check on vertices only or edges only; edges before
//! vertices; the last failing entity reported; the check after coincidence or
//! after `FreeEdgeOnSolid`; a check in `validate` only (the `from_record`
//! rows).

use geometry::{
    Curve, Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Surface, Vector2, Vector3,
};
use numeric::Tolerance;
use rcad_topology::{
    Body, BodyKind, BodyRecord, Corner, Edge, EdgeGeometry, Entity, Fault, Handle, IdSource,
    LoadError, ValidationError, Vertex,
};
use std::sync::Arc;
use test_bodies::{block, world};

fn prev(x: f64) -> f64 {
    f64::from_bits(x.to_bits() - 1)
}
fn next(x: f64) -> f64 {
    f64::from_bits(x.to_bits() + 1)
}

fn tol() -> Tolerance {
    Tolerance::default()
}

fn session(linear: f64) -> Tolerance {
    Tolerance::new(linear, tol().angular()).unwrap()
}

// ------------------------------------------------------------------ fixtures

fn plane() -> Arc<dyn Surface + Send + Sync> {
    let side = ParameterRange::new(-100.0, 100.0).unwrap();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tol(),
    )
    .unwrap();
    Arc::new(Plane::new(frame, side, side, tol()).unwrap())
}

fn segment(from: Point3, to: Point3) -> EdgeGeometry {
    let line = Line::between(from, to, tol()).unwrap();
    let direction = (to - from).normalized().unwrap();
    let pcurve = Arc::new(
        Line2::new(
            Point2::new(from.x, from.y),
            Vector2::new(direction.x, direction.y),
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

/// Two vertices 1.0 apart on the x axis and the edge between them.
fn wire() -> (Body, [Handle<Vertex>; 2], Handle<Edge>) {
    let mut body = Body::new(IdSource::new());
    let outer = body
        .make_vertex_face_shell(Point3::new(0.0, 0.0, 0.0), plane())
        .unwrap();
    let a = Point3::new(0.0, 0.0, 0.0);
    let b = Point3::new(1.0, 0.0, 0.0);
    body.make_edge_vertex(Corner::LoneVertex(outer), b, segment(a, b))
        .unwrap();
    let vertices: Vec<_> = body.vertices().iter().map(|(h, _)| h).collect();
    let edges: Vec<_> = body.edges().iter().map(|(h, _)| h).collect();
    assert_eq!((vertices.len(), edges.len()), (2, 1));
    (body, [vertices[0], vertices[1]], edges[0])
}

fn box_body() -> Body {
    block([2.0, 3.0, 5.0], &world(), tol()).unwrap().body
}

fn vertex_handles(body: &Body) -> Vec<Handle<Vertex>> {
    body.vertices().iter().map(|(h, _)| h).collect()
}

fn edge_handles(body: &Body) -> Vec<Handle<Edge>> {
    body.edges().iter().map(|(h, _)| h).collect()
}

fn too_loose(entity: Entity) -> Result<(), ValidationError> {
    Err(ValidationError {
        fault: Fault::ToleranceTooLoose,
        entity,
    })
}

// ------------------------------------------------------------------ sessions

/// (s, limit), the limit written by hand as bits; see the header.
fn sessions() -> Vec<(f64, f64)> {
    let bits = f64::from_bits;
    vec![
        (1e-5, 1e-4),
        (bits(0x3ee0_0000_0000_0000), bits(0x3f14_0000_0000_0000)), // 2^-17
        (prev(1e-5), bits(0x3f1a_36e2_eb1c_432c)),                  // 9.999999999999999e-05
        (next(1e-5), bits(0x3f1a_36e2_eb1c_432e)),                  // 0.00010000000000000002
        (1e-6, bits(0x3ee4_f8b5_88e3_68f0)),                        // 9.999999999999999e-06
        (5e-324, 5e-323),
    ]
}

/// The pasted limits are what the doc facts say they are.
#[test]
fn the_fixture_limits_are_the_documented_ones() {
    let table = sessions();
    assert_eq!(table[0].1.to_bits(), 1e-4_f64.to_bits());
    assert_eq!(table[1].1, 10.0 * 2.0_f64.powi(-17));
    assert_eq!(table[2].1.to_bits(), prev(1e-4).to_bits());
    assert_eq!(table[3].1.to_bits(), next(1e-4).to_bits());
    assert_eq!(table[4].1.to_bits(), prev(1e-5).to_bits());
    assert_eq!(table[5].1.to_bits(), 0xa);
    for (s, limit) in table {
        assert_eq!(
            session(s).max_entity_linear().to_bits(),
            limit.to_bits(),
            "s = {s:e}"
        );
    }
}

#[derive(Clone, Copy)]
enum Target {
    Vertex,
    Edge,
}

/// Stores `x` on the entity, asks for the answer of `validate_structure`, and
/// clears it again.
fn answer(
    body: &mut Body,
    vertex: Handle<Vertex>,
    edge: Handle<Edge>,
    target: Target,
    t: Tolerance,
    x: Option<f64>,
) -> Result<(), ValidationError> {
    match target {
        Target::Vertex => body.set_vertex_tolerance(vertex, x).unwrap(),
        Target::Edge => body.set_edge_tolerance(edge, x).unwrap(),
    }
    let result = body.validate_structure(t);
    match target {
        Target::Vertex => body.set_vertex_tolerance(vertex, None).unwrap(),
        Target::Edge => body.set_edge_tolerance(edge, None).unwrap(),
    }
    result
}

fn entity_of(target: Target, v: Handle<Vertex>, e: Handle<Edge>) -> Entity {
    match target {
        Target::Vertex => Entity::Vertex(v),
        Target::Edge => Entity::Edge(e),
    }
}

fn check_session(s: f64, limit: f64) {
    let t = session(s);
    assert_eq!(t.max_entity_linear().to_bits(), limit.to_bits());
    let (mut body, [v, _], e) = wire();
    assert_eq!(body.validate_structure(t), Ok(()), "s = {s:e}: base body");
    for (target, name) in [(Target::Vertex, "vertex"), (Target::Edge, "edge")] {
        let entity = entity_of(target, v, e);
        let mut run = |x: Option<f64>| answer(&mut body, v, e, target, t, x);
        // Exactly at the limit passes (`<=`).
        assert_eq!(run(Some(limit)), Ok(()), "{name}, s = {s:e}, at the limit");
        // One ulp under passes.
        assert_eq!(
            run(Some(prev(limit))),
            Ok(()),
            "{name}, s = {s:e}, just under"
        );
        // One ulp over fails.
        assert_eq!(
            run(Some(next(limit))),
            too_loose(entity),
            "{name}, s = {s:e}, just over"
        );
        // The session's value and the value below it act as `None`.
        assert_eq!(run(None), Ok(()), "{name}, s = {s:e}, None");
        assert_eq!(run(Some(s)), Ok(()), "{name}, s = {s:e}, Some(s)");
        if s.to_bits() > 1 {
            assert_eq!(run(Some(prev(s))), Ok(()), "{name}, s = {s:e}, prev(s)");
        }
        assert_eq!(run(Some(next(s))), Ok(()), "{name}, s = {s:e}, next(s)");
    }
}

#[test]
fn each_session_passes_at_and_under_its_limit_and_fails_above_it() {
    for (s, limit) in sessions() {
        check_session(s, limit);
    }
}

#[test]
fn the_literal_ten_times_can_be_one_ulp_over_the_limit() {
    let (mut body, [v, _], e) = wire();
    // (s, literal that fails, limit that passes)
    let rows = [
        (prev(1e-5), Some(1e-4), 9.999999999999999e-05),
        (1e-6, Some(1e-5), 9.999999999999999e-06),
        (1e-5, None, 1e-4), // the literal is the limit: passes
    ];
    for (s, literal, limit) in rows {
        let t = session(s);
        for target in [Target::Vertex, Target::Edge] {
            if let Some(literal) = literal {
                assert_eq!(
                    answer(&mut body, v, e, target, t, Some(literal)),
                    too_loose(entity_of(target, v, e)),
                    "s = {s:e}, literal {literal:e}"
                );
            }
            assert_eq!(
                answer(&mut body, v, e, target, t, Some(limit)),
                Ok(()),
                "s = {s:e}, limit {limit:e}"
            );
        }
    }
}

#[test]
fn an_infinite_limit_lets_every_finite_value_pass() {
    // s = f64::MAX: the limit is +inf, so f64::MAX stored passes. Both
    // vertices coincide at this session (1.0 < f64::MAX), which is two
    // vertices and transitive.
    let t = session(f64::MAX);
    assert_eq!(t.max_entity_linear(), f64::INFINITY);
    let (mut body, [v, _], e) = wire();
    for target in [Target::Vertex, Target::Edge] {
        for x in [Some(f64::MAX), Some(prev(f64::MAX)), Some(5e-324), None] {
            assert_eq!(answer(&mut body, v, e, target, t, x), Ok(()), "{x:?}");
        }
    }
}

#[test]
fn the_last_session_with_a_finite_limit_refuses_nothing_finite_either() {
    // limit == f64::MAX (0x7fb9999999999999 is the last such session): the
    // value above it is +inf, which no setter stores, so nothing is refused.
    let s = f64::from_bits(0x7fb9_9999_9999_9999);
    let t = session(s);
    assert_eq!(t.max_entity_linear().to_bits(), f64::MAX.to_bits());
    let (mut body, [v, _], e) = wire();
    for target in [Target::Vertex, Target::Edge] {
        assert_eq!(answer(&mut body, v, e, target, t, Some(f64::MAX)), Ok(()));
    }
}

#[test]
fn the_limit_is_taken_from_the_tolerance_passed_in() {
    // The same stored value passes under a larger session and fails under a
    // smaller one; the boundary is the bits of the limit.
    let (mut body, [v, _], e) = wire();
    let t = session(5e-5);
    let limit = t.max_entity_linear();
    body.set_vertex_tolerance(v, Some(limit)).unwrap();
    body.set_edge_tolerance(e, Some(limit)).unwrap();
    assert_eq!(body.validate_structure(t), Ok(()));
    assert_eq!(body.validate_structure(session(next(5e-5))), Ok(()));
    // A smaller session, whose limit is below the stored value, refuses it.
    let smaller = session(4.9e-5);
    assert!(smaller.max_entity_linear() < limit);
    assert_eq!(
        body.validate_structure(smaller),
        too_loose(Entity::Vertex(v))
    );
    body.set_vertex_tolerance(v, Some(next(limit))).unwrap();
    assert_eq!(body.validate_structure(t), too_loose(Entity::Vertex(v)));
    body.set_vertex_tolerance(v, Some(limit)).unwrap();
    body.set_edge_tolerance(e, Some(next(limit))).unwrap();
    assert_eq!(body.validate_structure(t), too_loose(Entity::Edge(e)));
}

#[test]
fn validate_and_validate_structure_agree_on_the_limit() {
    // A box is a closed solid, so `validate` reaches its end.
    let mut body = box_body();
    let (vs, es) = (vertex_handles(&body), edge_handles(&body));
    body.set_vertex_tolerance(vs[3], Some(1e-4)).unwrap();
    body.set_edge_tolerance(es[2], Some(1e-4)).unwrap();
    assert_eq!(body.validate_structure(tol()), Ok(()));
    assert_eq!(body.validate(tol()), Ok(()));
    body.set_vertex_tolerance(vs[3], Some(next(1e-4))).unwrap();
    let expected = too_loose(Entity::Vertex(vs[3]));
    assert_eq!(body.validate_structure(tol()), expected);
    assert_eq!(body.validate(tol()), expected);
    body.set_vertex_tolerance(vs[3], None).unwrap();
    body.set_edge_tolerance(es[2], Some(next(1e-4))).unwrap();
    let expected = too_loose(Entity::Edge(es[2]));
    assert_eq!(body.validate_structure(tol()), expected);
    assert_eq!(body.validate(tol()), expected);
}

// --------------------------------------------------------- order of the faults

#[test]
fn the_first_too_loose_vertex_in_storage_order_is_named() {
    let mut body = box_body();
    let vs = vertex_handles(&body);
    // Set the later ones first, so that setting order and storage order differ.
    body.set_vertex_tolerance(vs[5], Some(1.0)).unwrap();
    body.set_vertex_tolerance(vs[2], Some(1.0)).unwrap();
    body.set_vertex_tolerance(vs[7], Some(1.0)).unwrap();
    assert_eq!(
        body.validate_structure(tol()),
        too_loose(Entity::Vertex(vs[2]))
    );
    // Clearing the first moves the answer to the next in storage order.
    body.set_vertex_tolerance(vs[2], None).unwrap();
    assert_eq!(
        body.validate_structure(tol()),
        too_loose(Entity::Vertex(vs[5]))
    );
    body.set_vertex_tolerance(vs[5], None).unwrap();
    assert_eq!(
        body.validate_structure(tol()),
        too_loose(Entity::Vertex(vs[7]))
    );
    body.set_vertex_tolerance(vs[7], None).unwrap();
    assert_eq!(body.validate_structure(tol()), Ok(()));
}

#[test]
fn the_first_too_loose_edge_in_storage_order_is_named() {
    let mut body = box_body();
    let es = edge_handles(&body);
    body.set_edge_tolerance(es[9], Some(1.0)).unwrap();
    body.set_edge_tolerance(es[1], Some(1.0)).unwrap();
    assert_eq!(
        body.validate_structure(tol()),
        too_loose(Entity::Edge(es[1]))
    );
    body.set_edge_tolerance(es[1], None).unwrap();
    assert_eq!(
        body.validate_structure(tol()),
        too_loose(Entity::Edge(es[9]))
    );
}

#[test]
fn every_vertex_comes_before_any_edge_even_when_the_edge_was_set_first() {
    let mut body = box_body();
    let (vs, es) = (vertex_handles(&body), edge_handles(&body));
    let last = *vs.last().unwrap();
    // The first edge and the last vertex.
    body.set_edge_tolerance(es[0], Some(1.0)).unwrap();
    body.set_vertex_tolerance(last, Some(1.0)).unwrap();
    assert_eq!(
        body.validate_structure(tol()),
        too_loose(Entity::Vertex(last))
    );
    assert_eq!(body.validate(tol()), too_loose(Entity::Vertex(last)));
    // With the vertex put right, the edge is named.
    body.set_vertex_tolerance(last, None).unwrap();
    assert_eq!(
        body.validate_structure(tol()),
        too_loose(Entity::Edge(es[0]))
    );
}

#[test]
fn a_non_finite_position_comes_before_a_too_loose_tolerance() {
    // A lone vertex per point, as a record, so that a position can be edited.
    let mut body = Body::new(IdSource::new());
    for x in [0.0, 1.0, 2.0] {
        body.make_vertex_face_shell(Point3::new(x, 0.0, 0.0), plane())
            .unwrap();
    }
    // The non-finite vertex before, after, and the same as the loose one.
    for (bad_k, loose_k) in [(2, 0), (0, 2), (1, 1)] {
        let mut record: BodyRecord = body.record().unwrap();
        record.vertices[bad_k].position = Point3::new(f64::NAN, 0.0, 0.0);
        record.vertices[loose_k].tolerance = Some(1.0);
        match Body::from_record(&record, IdSource::new(), tol()) {
            Err(LoadError::Invalid(error)) => {
                assert_eq!(error.fault, Fault::NonFinitePosition, "{bad_k} {loose_k}")
            }
            other => panic!("expected the non-finite position, got {:?}", other.err()),
        }
    }
}

#[test]
fn a_too_loose_tolerance_comes_before_a_non_transitive_group() {
    // Three vertices in a chain: a - b and b - c are within s, a - c is not.
    // A fourth, far away, is too loose. Whichever is stored first.
    let s = tol().linear();
    let chain = [0.0, 0.6 * s, 1.2 * s];
    for loose_first in [false, true] {
        let mut points: Vec<f64> = chain.to_vec();
        if loose_first {
            points.insert(0, 100.0);
        } else {
            points.push(100.0);
        }
        let mut body = Body::new(IdSource::new());
        for &x in &points {
            body.make_vertex_face_shell(Point3::new(x, 0.0, 0.0), plane())
                .unwrap();
        }
        let vs = vertex_handles(&body);
        let far = if loose_first { vs[0] } else { vs[3] };
        let middle = if loose_first { vs[2] } else { vs[1] };
        let not_transitive = Err(ValidationError {
            fault: Fault::CoincidenceNotTransitive,
            entity: Entity::Vertex(middle),
        });
        // Sanity: without the loose value the fault is the coincidence one.
        assert_eq!(body.validate_structure(tol()), not_transitive);
        body.set_vertex_tolerance(far, Some(1.0)).unwrap();
        assert_eq!(
            body.validate_structure(tol()),
            too_loose(Entity::Vertex(far))
        );
        // Sanity: a value inside the limit leaves the coincidence fault.
        body.set_vertex_tolerance(far, Some(1e-4)).unwrap();
        assert_eq!(body.validate_structure(tol()), not_transitive);
    }
}

#[test]
fn a_too_loose_tolerance_comes_before_a_free_edge_on_a_solid() {
    let mut body = box_body();
    let face = body.faces().iter().next().unwrap().0;
    body.remove_face(face).unwrap();
    assert_eq!(body.kind(), BodyKind::Solid);
    assert_eq!(body.validate_structure(tol()), Ok(()));
    // Sanity: the open solid is refused for its free edge.
    let refused = body.validate(tol()).unwrap_err();
    assert_eq!(refused.fault, Fault::FreeEdgeOnSolid);
    let v = vertex_handles(&body)[0];
    body.set_vertex_tolerance(v, Some(1.0)).unwrap();
    assert_eq!(body.validate(tol()), too_loose(Entity::Vertex(v)));
    assert_eq!(body.validate_structure(tol()), too_loose(Entity::Vertex(v)));
    // And an edge.
    body.set_vertex_tolerance(v, None).unwrap();
    let e = edge_handles(&body)[0];
    body.set_edge_tolerance(e, Some(1.0)).unwrap();
    assert_eq!(body.validate(tol()), too_loose(Entity::Edge(e)));
}

// ------------------------------------------------------------------ records

fn base() -> BodyRecord {
    let record = box_body().record().unwrap();
    assert!(record.vertices.len() >= 8 && record.edges.len() >= 8);
    record
}

fn load_error(record: &BodyRecord, t: Tolerance) -> LoadError {
    let ids = IdSource::new();
    match Body::from_record(record, ids.clone(), t) {
        Ok(_) => panic!("expected a refusal"),
        Err(error) => {
            assert_eq!(ids.last(), None, "a refused load advanced the IDs");
            error
        }
    }
}

#[test]
fn from_record_accepts_the_limit_and_refuses_one_ulp_above_for_each_kind() {
    // Sessions from 1e-6 up: the box is built from the record under the
    // session, and a session near the smallest values is a different test.
    for (s, limit) in sessions().into_iter().filter(|&(s, _)| s >= 1e-6) {
        let t = session(s);
        for on_edge in [false, true] {
            let mut record = base();
            let set = |record: &mut BodyRecord, x: f64| {
                if on_edge {
                    record.edges[3].tolerance = Some(x);
                } else {
                    record.vertices[3].tolerance = Some(x);
                }
            };
            for x in [limit, prev(limit)] {
                set(&mut record, x);
                let loaded = Body::from_record(&record, IdSource::new(), t);
                assert!(loaded.is_ok(), "s = {s:e}, x = {x:e}, edge = {on_edge}");
                assert_eq!(
                    loaded.unwrap().record().unwrap(),
                    record,
                    "round trip, s = {s:e}"
                );
            }
            set(&mut record, next(limit));
            match load_error(&record, t) {
                LoadError::Invalid(error) => {
                    assert_eq!(error.fault, Fault::ToleranceTooLoose, "s = {s:e}");
                    assert!(
                        matches!(
                            (on_edge, error.entity),
                            (false, Entity::Vertex(_)) | (true, Entity::Edge(_))
                        ),
                        "{:?}",
                        error.entity
                    );
                }
                other => panic!("s = {s:e}: expected Invalid(ToleranceTooLoose), got {other:?}"),
            }
        }
    }
}

#[test]
fn the_same_record_loads_under_a_larger_session_and_fails_under_a_smaller_one() {
    let mut record = base();
    record.vertices[0].tolerance = Some(1e-3);
    assert!(Body::from_record(&record, IdSource::new(), session(1e-4)).is_ok());
    assert!(matches!(
        load_error(&record, session(9e-5)),
        LoadError::Invalid(ValidationError {
            fault: Fault::ToleranceTooLoose,
            ..
        })
    ));
}

#[test]
fn from_record_names_the_entity_that_is_too_loose() {
    let loaded = Body::from_record(&base(), IdSource::new(), tol()).unwrap();
    let (vs, es) = (vertex_handles(&loaded), edge_handles(&loaded));
    // Loading keeps list order (the T1 tests rely on it), and handles are
    // deterministic, so record vertex k is the k-th vertex of any load.
    let mut record = base();
    record.vertices[4].tolerance = Some(1.0);
    match load_error(&record, tol()) {
        LoadError::Invalid(error) => {
            assert_eq!(error.fault, Fault::ToleranceTooLoose);
            assert_eq!(error.entity, Entity::Vertex(vs[4]));
        }
        other => panic!("{other:?}"),
    }
    let mut record = base();
    record.edges[6].tolerance = Some(1.0);
    match load_error(&record, tol()) {
        LoadError::Invalid(error) => {
            assert_eq!(error.fault, Fault::ToleranceTooLoose);
            assert_eq!(error.entity, Entity::Edge(es[6]));
        }
        other => panic!("{other:?}"),
    }
    // Both: the vertex first, whatever the list positions.
    let mut record = base();
    record.edges[0].tolerance = Some(1.0);
    record.vertices[7].tolerance = Some(1.0);
    match load_error(&record, tol()) {
        LoadError::Invalid(error) => assert_eq!(error.entity, Entity::Vertex(vs[7])),
        other => panic!("{other:?}"),
    }
}

#[test]
fn from_record_reports_an_invalid_value_before_a_too_loose_one() {
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        // Invalid on an edge, too loose on a vertex.
        let mut record = base();
        record.vertices[1].tolerance = Some(1.0);
        record.edges[2].tolerance = Some(bad);
        let id = record.edges[2].id;
        assert_eq!(load_error(&record, tol()), LoadError::InvalidTolerance(id));
        // Invalid on a vertex listed after the too-loose one.
        let mut record = base();
        record.vertices[1].tolerance = Some(1.0);
        record.vertices[5].tolerance = Some(bad);
        let id = record.vertices[5].id;
        assert_eq!(load_error(&record, tol()), LoadError::InvalidTolerance(id));
        // Invalid on an edge, too loose on another edge listed before it.
        let mut record = base();
        record.edges[1].tolerance = Some(1.0);
        record.edges[4].tolerance = Some(bad);
        let id = record.edges[4].id;
        assert_eq!(load_error(&record, tol()), LoadError::InvalidTolerance(id));
    }
}
