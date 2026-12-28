//! The growth limit at its boundary (T2 part 1): `x <= max_entity_linear()`
//! passes, the next float above fails, on a vertex and on an edge, through
//! `validate`, `validate_structure` and `from_record`. Written before the
//! code, through the public API only.
//!
//! The comparison is `<=` on `f64`, so a value exactly at the limit is
//! allowed. The limit is `fl(10 * s)`; the values below were worked out with
//! Python 3 floats (`10.0 * s`; hex of the bits by `struct`), which round as
//! Rust's do:
//!
//! | session `s`        | limit `fl(10 s)`                | note                    |
//! |--------------------|---------------------------------|-------------------------|
//! | 1e-5               | 1e-4 (0x3f1a36e2eb1c432d)       | the literal             |
//! | prev(1e-5)         | 9.999999999999999e-5 (..432c)   | the literal 1e-4 is over|
//! | next(1e-5)         | 1.0000000000000002e-4 (..432e)  | next(1e-4)              |
//! | 1e-6               | 9.999999999999999e-6 (0x3ee4f8b588e368f0) | the literal 1e-5 is over |
//! | 2^-17              | 7.62939453125e-5 = 10 * 2^-17   | exact                   |
//! | 5e-324             | 5e-323 (bits 0xa)               | ten smallest units      |
//! | f64::MAX           | +inf                            | every finite value ok   |
//!
//! The bodies are built under the default session (the builders refuse sizes
//! near the tolerance) and checked under the one named, which is allowed:
//! the bodies' vertices are at least 1 apart.

use geometry::{Frame, ParameterRange, Plane, Point3, Surface, Vector3};
use numeric::Tolerance;
use rcad_topology::{
    Body, BodyRecord, Edge, Entity, Fault, Handle, IdSource, LoadError, ValidationError, Vertex,
};
use std::sync::Arc;
use test_bodies::{block, world};

fn session(linear: f64) -> Tolerance {
    Tolerance::new(linear, 1e-11).unwrap()
}

fn base() -> Body {
    block([2.0, 3.0, 5.0], &world(), Tolerance::default())
        .unwrap()
        .body
}

fn loose(entity: Entity) -> Result<(), ValidationError> {
    Err(ValidationError {
        fault: Fault::ToleranceTooLoose,
        entity,
    })
}

fn vertices(body: &Body) -> Vec<Handle<Vertex>> {
    body.vertices().iter().map(|(h, _)| h).collect()
}

fn edges(body: &Body) -> Vec<Handle<Edge>> {
    body.edges().iter().map(|(h, _)| h).collect()
}

#[derive(Clone, Copy)]
enum Kind {
    Vertex,
    Edge,
}

/// One entry point's answer.
type Answer = Result<(), ValidationError>;

/// What the three entry points say about `value` stored on the first vertex
/// or edge, checked under `t`: the answer of `validate`, of
/// `validate_structure`, and of `from_record` (as a validation result).
fn answers(kind: Kind, value: f64, t: Tolerance) -> (Entity, Answer, Answer, Answer) {
    let mut body = base();
    let entity = match kind {
        Kind::Vertex => {
            let v = vertices(&body)[0];
            body.set_vertex_tolerance(v, Some(value)).unwrap();
            Entity::Vertex(v)
        }
        Kind::Edge => {
            let e = edges(&body)[0];
            body.set_edge_tolerance(e, Some(value)).unwrap();
            Entity::Edge(e)
        }
    };
    let record: BodyRecord = body.record().unwrap();
    let loaded = match Body::from_record(&record, IdSource::new(), t) {
        Ok(_) => Ok(()),
        Err(LoadError::Invalid(error)) => Err(error),
        Err(other) => panic!("unexpected load error {other:?}"),
    };
    (entity, body.validate(t), body.validate_structure(t), loaded)
}

/// `value` is allowed on a vertex and on an edge under `t`.
fn allowed(value: f64, t: Tolerance, what: &str) {
    for kind in [Kind::Vertex, Kind::Edge] {
        let (_, a, b, c) = answers(kind, value, t);
        assert_eq!((a, b, c), (Ok(()), Ok(()), Ok(())), "{what} {value:e}");
    }
}

/// `value` is refused on a vertex and on an edge under `t`, at that entity,
/// by all three entry points.
fn refused(value: f64, t: Tolerance, what: &str) {
    for kind in [Kind::Vertex, Kind::Edge] {
        let (entity, a, b, c) = answers(kind, value, t);
        let expected = loose(entity);
        assert_eq!(a, expected, "{what} {value:e} validate");
        assert_eq!(b, expected, "{what} {value:e} validate_structure");
        assert_eq!(c, expected, "{what} {value:e} from_record");
    }
}

/// At the limit passes, a float under passes, a float over fails.
fn around(limit: f64, t: Tolerance, what: &str) {
    allowed(limit, t, what);
    allowed(limit.next_down(), t, what);
    refused(limit.next_up(), t, what);
}

// ---------------------------------------------------------- the default

#[test]
fn at_the_default_limit_passes_and_one_float_over_fails() {
    let t = Tolerance::default();
    assert_eq!(t.max_entity_linear().to_bits(), 1e-4f64.to_bits());
    around(1e-4, t, "default");
    refused(1e-4f64.next_up(), t, "default");
}

#[test]
fn the_comparison_is_not_strict_at_the_limit() {
    // `<=`: exactly at the limit is allowed. A `<` would refuse it.
    allowed(
        Tolerance::default().max_entity_linear(),
        Tolerance::default(),
        "at",
    );
}

#[test]
fn values_far_from_the_limit_pass_and_fail_as_expected() {
    // An order of magnitude away on each side: only a sanity check.
    let t = Tolerance::default();
    allowed(1e-5, t, "s");
    allowed(1e-6, t, "tenth");
    allowed(5e-324, t, "tiny");
    refused(1e-3, t, "decade over");
    refused(1.0, t, "unit");
    refused(f64::MAX, t, "max");
}

// ---------------------------------------------------- decimal rounding

#[test]
fn one_ulp_below_1e_5_the_literal_1e_4_is_refused() {
    let t = session(1e-5f64.next_down());
    assert_eq!(t.max_entity_linear(), 9.999999999999999e-5);
    allowed(9.999999999999999e-5, t, "prev(1e-5)");
    refused(1e-4, t, "prev(1e-5)");
}

#[test]
fn one_ulp_above_1e_5_the_limit_is_next_1e_4() {
    let t = session(1e-5f64.next_up());
    assert_eq!(t.max_entity_linear().to_bits(), 1e-4f64.next_up().to_bits());
    allowed(1e-4, t, "next(1e-5)");
    allowed(1e-4f64.next_up(), t, "next(1e-5)");
    refused(1e-4f64.next_up().next_up(), t, "next(1e-5)");
}

#[test]
fn a_session_of_1e_6_refuses_the_literal_1e_5() {
    let t = session(1e-6);
    assert_eq!(
        t.max_entity_linear().to_bits(),
        1e-5f64.next_down().to_bits()
    );
    allowed(1e-5f64.next_down(), t, "1e-6");
    refused(1e-5, t, "1e-6");
}

#[test]
fn a_session_of_1e_7_allows_the_literal_1e_6() {
    let t = session(1e-7);
    allowed(1e-6, t, "1e-7");
    refused(1e-6f64.next_up(), t, "1e-7");
}

#[test]
fn a_power_of_two_session_has_an_exact_limit() {
    let s = 2f64.powi(-17);
    let t = session(s);
    assert_eq!(t.max_entity_linear(), 7.62939453125e-5);
    around(7.62939453125e-5, t, "2^-17");
}

// ----------------------------------------------------------- the extremes

#[test]
fn a_subnormal_session_has_a_limit_of_ten_units() {
    let t = session(f64::from_bits(1));
    assert_eq!(t.max_entity_linear().to_bits(), 10);
    allowed(f64::from_bits(10), t, "5e-324");
    allowed(f64::from_bits(1), t, "5e-324");
    refused(f64::from_bits(11), t, "5e-324");
}

#[test]
fn an_infinite_limit_allows_every_finite_value() {
    let t = session(f64::MAX);
    assert_eq!(t.max_entity_linear(), f64::INFINITY);
    let plane = {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
            Vector3::new(1.0, 0.0, 0.0),
            Tolerance::default(),
        )
        .unwrap();
        let side = ParameterRange::new(-1.0, 1.0).unwrap();
        Arc::new(Plane::new(frame, side, side, Tolerance::default()).unwrap())
            as Arc<dyn Surface + Send + Sync>
    };
    for value in [5e-324, 1.0, f64::MAX / 2.0, f64::MAX] {
        let mut body = Body::new(IdSource::new());
        body.make_vertex_face_shell(Point3::new(0.0, 0.0, 0.0), plane.clone())
            .unwrap();
        let v = vertices(&body)[0];
        body.set_vertex_tolerance(v, Some(value)).unwrap();
        assert_eq!(body.validate_structure(t), Ok(()), "{value:e}");
        assert_eq!(body.validate(t), Ok(()), "{value:e}");
    }
}

// -------------------------------------------------------------- dynamic range

#[test]
fn the_boundary_holds_across_the_range_of_sessions() {
    for linear in [1e-12, 1e-9, 1e-7, 3e-5, 1e-3, 0.1] {
        let t = session(linear);
        around(t.max_entity_linear(), t, &format!("{linear:e}"));
    }
}

#[test]
fn the_limit_applies_to_each_entity_alone() {
    // One at the limit on a vertex and one over on an edge: the edge is named.
    let t = Tolerance::default();
    let mut body = base();
    let v = vertices(&body)[0];
    let e = edges(&body)[0];
    body.set_vertex_tolerance(v, Some(t.max_entity_linear()))
        .unwrap();
    body.set_edge_tolerance(e, Some(t.max_entity_linear().next_up()))
        .unwrap();
    assert_eq!(body.validate(t), loose(Entity::Edge(e)));
    // And the other way round.
    body.set_vertex_tolerance(v, Some(t.max_entity_linear().next_up()))
        .unwrap();
    body.set_edge_tolerance(e, Some(t.max_entity_linear()))
        .unwrap();
    assert_eq!(body.validate(t), loose(Entity::Vertex(v)));
}
