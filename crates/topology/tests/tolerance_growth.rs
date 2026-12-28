//! Behaviour of the growth limit on stored tolerances (T2 part 1), through the
//! public API only. Written before the code.
//!
//! A vertex or an edge may store a linear tolerance up to
//! `Tolerance::max_entity_linear()` of the session passed to `validate`,
//! `validate_structure` and `from_record`; above it the fault is
//! `Fault::ToleranceTooLoose`, at exactly that entity. Vertices are checked
//! before edges, each in storage order, after the finite check and before
//! coincidence.
//!
//! Expectations are written by hand: the limit of the default session
//! (1e-5) is the literal 1e-4 (the product 10 * 1e-5 rounds to it; the worked
//! bits are in `numeric/tests/growth_limit_boundaries.rs`), and the others
//! are taken from `max_entity_linear` only as the value to store. Handles are
//! compared as values: the same body (or the same record loaded again) gives
//! the same handles.
//!
//! The thresholds themselves (at, one float under and over) are in
//! `tolerance_growth_boundaries.rs`.

use geometry::{Frame, ParameterRange, Plane, Point3, Surface, Vector3};
use numeric::Tolerance;
use rcad_topology::{
    Body, BodyRecord, Edge, Entity, Fault, Handle, IdSource, LoadError, StableId, ValidationError,
    Vertex,
};
use std::sync::Arc;
use test_bodies::{block, cylinder, world};

fn tol() -> Tolerance {
    Tolerance::default()
}

fn session(linear: f64) -> Tolerance {
    Tolerance::new(linear, 1e-11).unwrap()
}

fn bodies(t: Tolerance) -> Vec<(&'static str, Body)> {
    vec![
        ("block", block([2.0, 3.0, 5.0], &world(), t).unwrap().body),
        ("cylinder", cylinder(1.0, 2.0, &world(), t).unwrap().body),
    ]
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

/// Values above the default session's limit of 1e-4: the next float, a
/// decade, a unit, and the largest float.
fn above_the_limit() -> [f64; 4] {
    [1e-4f64.next_up(), 1e-3, 1.0, f64::MAX]
}

fn plane() -> Arc<dyn Surface + Send + Sync> {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tol(),
    )
    .unwrap();
    let side = ParameterRange::new(-1.0, 1.0).unwrap();
    Arc::new(Plane::new(frame, side, side, tol()).unwrap())
}

fn scatter(xs: &[f64]) -> Body {
    let mut body = Body::new(IdSource::new());
    for &x in xs {
        body.make_vertex_face_shell(Point3::new(x, 0.0, 0.0), plane())
            .unwrap();
    }
    body
}

// ------------------------------------------------------------- accepted

#[test]
fn the_default_session_has_the_limit_1e_4() {
    assert_eq!(tol().linear(), 1e-5);
    assert_eq!(tol().max_entity_linear(), 1e-4);
}

#[test]
fn a_value_up_to_the_limit_on_any_one_vertex_is_valid() {
    let limit = tol().max_entity_linear();
    for (name, mut body) in bodies(tol()) {
        for v in vertex_handles(&body) {
            for value in [5e-324, 1e-6, tol().linear(), 5e-5, limit] {
                body.set_vertex_tolerance(v, Some(value)).unwrap();
                assert_eq!(body.validate(tol()), Ok(()), "{name} {value:e}");
                assert_eq!(body.validate_structure(tol()), Ok(()), "{name} {value:e}");
            }
            body.set_vertex_tolerance(v, None).unwrap();
        }
    }
}

#[test]
fn a_value_up_to_the_limit_on_any_one_edge_is_valid() {
    let limit = tol().max_entity_linear();
    for (name, mut body) in bodies(tol()) {
        for e in edge_handles(&body) {
            for value in [5e-324, 1e-6, tol().linear(), 5e-5, limit] {
                body.set_edge_tolerance(e, Some(value)).unwrap();
                assert_eq!(body.validate(tol()), Ok(()), "{name} {value:e}");
                assert_eq!(body.validate_structure(tol()), Ok(()), "{name} {value:e}");
            }
            body.set_edge_tolerance(e, None).unwrap();
        }
    }
}

#[test]
fn every_vertex_and_edge_at_the_limit_at_once_is_valid() {
    let limit = tol().max_entity_linear();
    for (name, mut body) in bodies(tol()) {
        for v in vertex_handles(&body) {
            body.set_vertex_tolerance(v, Some(limit)).unwrap();
        }
        for e in edge_handles(&body) {
            body.set_edge_tolerance(e, Some(limit)).unwrap();
        }
        assert_eq!(body.validate(tol()), Ok(()), "{name}");
        assert_eq!(body.validate_structure(tol()), Ok(()), "{name}");
    }
}

#[test]
fn a_loaded_record_with_values_up_to_the_limit_is_accepted() {
    let limit = tol().max_entity_linear();
    for (name, mut body) in bodies(tol()) {
        for v in vertex_handles(&body) {
            body.set_vertex_tolerance(v, Some(limit)).unwrap();
        }
        for e in edge_handles(&body) {
            body.set_edge_tolerance(e, Some(limit)).unwrap();
        }
        let record = body.record().unwrap();
        let loaded = Body::from_record(&record, IdSource::new(), tol()).unwrap();
        assert_eq!(loaded.record().unwrap(), record, "{name}");
    }
}

#[test]
fn the_limit_follows_the_session_across_its_dynamic_range() {
    for linear in [1e-9, 1e-7, 1e-5, 1e-3, 1e-1] {
        let t = session(linear);
        let limit = t.max_entity_linear();
        for (name, mut body) in bodies(t) {
            let v = vertex_handles(&body)[0];
            let e = edge_handles(&body)[0];
            body.set_vertex_tolerance(v, Some(limit)).unwrap();
            body.set_edge_tolerance(e, Some(limit)).unwrap();
            assert_eq!(body.validate(t), Ok(()), "{name} {linear:e}");
            body.set_vertex_tolerance(v, Some(limit.next_up())).unwrap();
            assert_eq!(
                body.validate(t),
                too_loose(Entity::Vertex(v)),
                "{name} {linear:e}"
            );
            body.set_vertex_tolerance(v, None).unwrap();
            body.set_edge_tolerance(e, Some(limit.next_up())).unwrap();
            assert_eq!(
                body.validate(t),
                too_loose(Entity::Edge(e)),
                "{name} {linear:e}"
            );
        }
    }
}

#[test]
fn a_looser_session_accepts_what_a_tighter_one_refuses() {
    let (tight, loose) = (tol(), session(1e-3));
    for (name, mut body) in bodies(tight) {
        let v = vertex_handles(&body)[0];
        // Above 1e-4, below 1e-2.
        body.set_vertex_tolerance(v, Some(5e-4)).unwrap();
        assert_eq!(body.validate(tight), too_loose(Entity::Vertex(v)), "{name}");
        assert_eq!(body.validate(loose), Ok(()), "{name}");
        assert_eq!(body.validate_structure(loose), Ok(()), "{name}");
    }
}

// -------------------------------------------------------------- refused

#[test]
fn a_too_loose_vertex_is_named_by_validate_and_validate_structure() {
    for (name, mut body) in bodies(tol()) {
        for v in vertex_handles(&body) {
            for value in above_the_limit() {
                body.set_vertex_tolerance(v, Some(value)).unwrap();
                let expected = too_loose(Entity::Vertex(v));
                assert_eq!(body.validate(tol()), expected, "{name} {value:e}");
                assert_eq!(body.validate_structure(tol()), expected, "{name} {value:e}");
            }
            body.set_vertex_tolerance(v, None).unwrap();
        }
    }
}

#[test]
fn a_too_loose_edge_is_named_by_validate_and_validate_structure() {
    for (name, mut body) in bodies(tol()) {
        for e in edge_handles(&body) {
            for value in above_the_limit() {
                body.set_edge_tolerance(e, Some(value)).unwrap();
                let expected = too_loose(Entity::Edge(e));
                assert_eq!(body.validate(tol()), expected, "{name} {value:e}");
                assert_eq!(body.validate_structure(tol()), expected, "{name} {value:e}");
            }
            body.set_edge_tolerance(e, None).unwrap();
        }
    }
}

#[test]
fn clearing_a_too_loose_value_restores_the_body() {
    for (name, mut body) in bodies(tol()) {
        let v = vertex_handles(&body)[1];
        let e = edge_handles(&body)[1];
        body.set_vertex_tolerance(v, Some(1.0)).unwrap();
        body.set_edge_tolerance(e, Some(1.0)).unwrap();
        assert!(body.validate(tol()).is_err(), "{name}");
        body.set_vertex_tolerance(v, None).unwrap();
        assert_eq!(body.validate(tol()), too_loose(Entity::Edge(e)), "{name}");
        body.set_edge_tolerance(e, None).unwrap();
        assert_eq!(body.validate(tol()), Ok(()), "{name}");
    }
}

#[test]
fn the_setters_keep_no_upper_limit() {
    for (_, mut body) in bodies(tol()) {
        let v = vertex_handles(&body)[0];
        let e = edge_handles(&body)[0];
        body.set_vertex_tolerance(v, Some(f64::MAX)).unwrap();
        body.set_edge_tolerance(e, Some(f64::MAX)).unwrap();
        assert_eq!(body.vertices().get(v).unwrap().tolerance(), Some(f64::MAX));
        assert_eq!(body.edges().get(e).unwrap().tolerance(), Some(f64::MAX));
    }
}

#[test]
fn the_first_too_loose_vertex_in_storage_order_is_named() {
    for (name, mut body) in bodies(tol()) {
        let vs = vertex_handles(&body);
        assert!(vs.len() >= 2);
        for (a, b) in [(0, 1), (1, 0), (0, vs.len() - 1), (vs.len() - 1, 1)] {
            body.set_vertex_tolerance(vs[a], Some(1.0)).unwrap();
            body.set_vertex_tolerance(vs[b], Some(f64::MAX)).unwrap();
            assert_eq!(
                body.validate(tol()),
                too_loose(Entity::Vertex(vs[a.min(b)])),
                "{name} {a} {b}"
            );
            body.set_vertex_tolerance(vs[a], None).unwrap();
            body.set_vertex_tolerance(vs[b], None).unwrap();
        }
    }
}

#[test]
fn the_first_too_loose_edge_in_storage_order_is_named() {
    for (name, mut body) in bodies(tol()) {
        let es = edge_handles(&body);
        assert!(es.len() >= 2);
        for (a, b) in [(0, 1), (1, 0), (0, es.len() - 1), (es.len() - 1, 1)] {
            body.set_edge_tolerance(es[a], Some(1.0)).unwrap();
            body.set_edge_tolerance(es[b], Some(f64::MAX)).unwrap();
            assert_eq!(
                body.validate(tol()),
                too_loose(Entity::Edge(es[a.min(b)])),
                "{name} {a} {b}"
            );
            body.set_edge_tolerance(es[a], None).unwrap();
            body.set_edge_tolerance(es[b], None).unwrap();
        }
    }
}

#[test]
fn a_too_loose_vertex_is_reported_before_a_too_loose_edge_that_comes_first() {
    for (name, mut body) in bodies(tol()) {
        let vs = vertex_handles(&body);
        let es = edge_handles(&body);
        body.set_edge_tolerance(es[0], Some(1.0)).unwrap();
        body.set_vertex_tolerance(vs[vs.len() - 1], Some(1.0))
            .unwrap();
        assert_eq!(
            body.validate(tol()),
            too_loose(Entity::Vertex(vs[vs.len() - 1])),
            "{name}"
        );
        assert_eq!(
            body.validate_structure(tol()),
            too_loose(Entity::Vertex(vs[vs.len() - 1])),
            "{name}"
        );
    }
}

// ---------------------------------------------------- order of the checks

#[test]
fn a_too_loose_value_is_reported_before_a_coincidence_fault() {
    // Three lone vertices at 0, s/2 and s: the middle is coincident with both
    // ends and the ends are apart. A fourth, far away, is too loose.
    let s = tol().linear();
    let mut body = scatter(&[0.0, s / 2.0, s, 0.5]);
    let vs = vertex_handles(&body);
    assert_eq!(
        body.validate_structure(tol()),
        Err(ValidationError {
            fault: Fault::CoincidenceNotTransitive,
            entity: Entity::Vertex(vs[1]),
        })
    );
    body.set_vertex_tolerance(vs[3], Some(1.0)).unwrap();
    assert_eq!(
        body.validate_structure(tol()),
        too_loose(Entity::Vertex(vs[3]))
    );
    assert_eq!(body.validate(tol()), too_loose(Entity::Vertex(vs[3])));
}

#[test]
fn a_too_loose_value_is_reported_before_a_free_edge_on_a_solid() {
    let mut body = block([2.0, 3.0, 5.0], &world(), tol()).unwrap().body;
    let face = body.faces().iter().next().map(|(h, _)| h).unwrap();
    body.remove_face(face).unwrap();
    assert!(matches!(
        body.validate(tol()),
        Err(ValidationError {
            fault: Fault::FreeEdgeOnSolid,
            ..
        })
    ));
    let v = vertex_handles(&body)[0];
    body.set_vertex_tolerance(v, Some(1.0)).unwrap();
    assert_eq!(body.validate(tol()), too_loose(Entity::Vertex(v)));
    assert_eq!(body.validate_structure(tol()), too_loose(Entity::Vertex(v)));
}

#[test]
fn the_fault_message_says_the_tolerance_is_too_loose() {
    let body = block([2.0, 3.0, 5.0], &world(), tol()).unwrap().body;
    let mut body = body;
    let v = vertex_handles(&body)[0];
    body.set_vertex_tolerance(v, Some(1.0)).unwrap();
    let error = body.validate(tol()).unwrap_err();
    assert!(
        error
            .to_string()
            .ends_with("has a tolerance looser than the growth limit allows"),
        "{error}"
    );
}

// ------------------------------------------------------------ from_record

fn record_of(body: &Body) -> BodyRecord {
    body.record().unwrap()
}

/// The handle of the `n`th vertex and edge a load of `record` makes.
fn handles_of_load(record: &BodyRecord) -> (Vec<Handle<Vertex>>, Vec<Handle<Edge>>) {
    let loaded = Body::from_record(record, IdSource::new(), tol()).unwrap();
    (vertex_handles(&loaded), edge_handles(&loaded))
}

fn load_error(record: &BodyRecord) -> LoadError {
    let ids = IdSource::new();
    let error = Body::from_record(record, ids.clone(), tol())
        .err()
        .expect("expected a refusal");
    assert_eq!(ids.last(), None, "a refused load advanced the IDs");
    error
}

#[test]
fn from_record_refuses_a_too_loose_vertex_and_names_it() {
    for (name, body) in bodies(tol()) {
        let clean = record_of(&body);
        let (vs, _) = handles_of_load(&clean);
        for i in 0..clean.vertices.len() {
            for value in above_the_limit() {
                let mut record = clean.clone();
                record.vertices[i].tolerance = Some(value);
                assert_eq!(
                    load_error(&record),
                    LoadError::Invalid(ValidationError {
                        fault: Fault::ToleranceTooLoose,
                        entity: Entity::Vertex(vs[i]),
                    }),
                    "{name} vertex {i} {value:e}"
                );
            }
        }
    }
}

#[test]
fn from_record_refuses_a_too_loose_edge_and_names_it() {
    for (name, body) in bodies(tol()) {
        let clean = record_of(&body);
        let (_, es) = handles_of_load(&clean);
        for i in 0..clean.edges.len() {
            for value in above_the_limit() {
                let mut record = clean.clone();
                record.edges[i].tolerance = Some(value);
                assert_eq!(
                    load_error(&record),
                    LoadError::Invalid(ValidationError {
                        fault: Fault::ToleranceTooLoose,
                        entity: Entity::Edge(es[i]),
                    }),
                    "{name} edge {i} {value:e}"
                );
            }
        }
    }
}

#[test]
fn from_record_uses_the_session_it_is_given() {
    let (_, body) = bodies(tol()).remove(0);
    let mut record = record_of(&body);
    record.vertices[2].tolerance = Some(5e-4);
    assert!(matches!(load_error(&record), LoadError::Invalid(_)));
    let loaded = Body::from_record(&record, IdSource::new(), session(1e-3)).unwrap();
    assert_eq!(loaded.record().unwrap(), record);
}

#[test]
fn from_record_reports_the_first_too_loose_entity_in_validate_order() {
    let (_, body) = bodies(tol()).remove(0);
    let clean = record_of(&body);
    let (vs, es) = handles_of_load(&clean);
    let mut record = clean.clone();
    record.edges[0].tolerance = Some(1.0);
    record.vertices[5].tolerance = Some(1.0);
    record.vertices[2].tolerance = Some(1.0);
    assert_eq!(
        load_error(&record),
        LoadError::Invalid(ValidationError {
            fault: Fault::ToleranceTooLoose,
            entity: Entity::Vertex(vs[2]),
        })
    );
    record.vertices[5].tolerance = None;
    record.vertices[2].tolerance = None;
    assert_eq!(
        load_error(&record),
        LoadError::Invalid(ValidationError {
            fault: Fault::ToleranceTooLoose,
            entity: Entity::Edge(es[0]),
        })
    );
}

#[test]
fn from_record_reports_an_invalid_value_before_a_too_loose_one() {
    let (_, body) = bodies(tol()).remove(0);
    let mut record = record_of(&body);
    let bad = record.vertices[4].id;
    record.vertices[1].tolerance = Some(1.0);
    record.vertices[4].tolerance = Some(-1.0);
    assert_eq!(load_error(&record), LoadError::InvalidTolerance(bad));
}

#[test]
fn from_record_reports_a_link_fault_before_a_too_loose_value() {
    let (_, body) = bodies(tol()).remove(0);
    let mut record = record_of(&body);
    record.vertices[1].tolerance = Some(1.0);
    record.vertices[0].outgoing = Some(StableId::new(u64::MAX).unwrap());
    assert!(matches!(load_error(&record), LoadError::UnknownId(_)));
    let mut record = record_of(&body);
    record.vertices[1].tolerance = Some(1.0);
    record.vertices[2].id = record.vertices[0].id;
    assert!(matches!(load_error(&record), LoadError::DuplicateId(_)));
}

#[test]
fn from_record_reports_a_non_finite_position_before_a_too_loose_value() {
    let (_, body) = bodies(tol()).remove(0);
    let clean = record_of(&body);
    let (vs, _) = handles_of_load(&clean);
    let mut record = clean.clone();
    record.vertices[3].position = Point3::new(f64::NAN, 0.0, 0.0);
    record.vertices[1].tolerance = Some(1.0);
    assert_eq!(
        load_error(&record),
        LoadError::Invalid(ValidationError {
            fault: Fault::NonFinitePosition,
            entity: Entity::Vertex(vs[3]),
        })
    );
}
