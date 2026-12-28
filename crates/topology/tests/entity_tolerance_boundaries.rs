//! Per-entity tolerance (docs/plan.md T1, part 2) at its boundaries: which
//! values the setters and `from_record` accept, the order of their checks, and
//! the values that must survive a record and JSON bit for bit. Written before
//! the code, through the public API only.
//!
//! The rule under test (spec, "Setters" and "Records"):
//!
//! - a value is valid iff `v > 0.0 && v.is_finite()`; refused: `0.0`, `-0.0`,
//!   `-5e-324`, `-1.0`, NaN, `+inf`, `-inf`; accepted: `5e-324`
//!   (`f64::from_bits(1)`) and `f64::MAX` (the setters have no growth limit;
//!   `from_record` refuses a value above 10x the load tolerance, T2);
//! - a setter checks the handle first (`StaleHandle`), then the value
//!   (`InvalidTolerance`), and changes nothing on an error;
//! - `from_record` checks `DuplicateId`, then in list order the vertices'
//!   tolerances, the halfedges, the edges' tolerances (before each curve is
//!   built), then the rest, then links, then `validate_structure`; it leaves
//!   `ids` as it was on any error.
//!
//! Oracles. The valid and invalid sets are written out from the rule above, not
//! read from the code. `prev` and `next` are `f64::from_bits(bits -/+ 1)`: for
//! positive finite values the order of the bit patterns is the order of the
//! values, so they are the neighbours of `1e-5` with nothing rounded. The
//! JSON tests read the number back with Rust's own `str::parse::<f64>`, which
//! is correctly rounded, and compare bits.
//!
//! Mutations these tests must catch, and the test that catches each:
//! - `>= 0.0` for `> 0.0` in a setter or the loader: `refused_values_*` (`0.0`
//!   and `-0.0`).
//! - a missing finiteness check: `+inf` and NaN rows of the same tests.
//! - an upper limit in a setter: `the_top_of_the_range_is_accepted`.
//! - the value checked before the handle: `a_stale_handle_wins_over_a_bad_value`.
//! - the value stored before it is checked: `a_refused_value_leaves_the_old_one`.
//! - a value rounded or clamped on store or load: `values_round_trip_*`.
//! - a bad value cleared to `None` on load: `from_record_refuses_*`.
//! - the check order in `from_record`: the `order_*` tests.
//! - the key always written, or not last: the JSON tests.

use geometry::{
    Curve, Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Surface, Vector2, Vector3,
};
use numeric::Tolerance;
use rcad_topology::{
    Body, BodyRecord, Corner, Edge, EdgeGeometry, Entity, Fault, Handle, IdSource, LoadError,
    LoopBoundary, StableId, TopologyError, ValidationError, Vertex,
};
use records::CurveRecord;
use std::sync::Arc;
use test_bodies::{block, world};

fn tol() -> Tolerance {
    Tolerance::default()
}

fn prev(x: f64) -> f64 {
    f64::from_bits(x.to_bits() - 1)
}
fn next(x: f64) -> f64 {
    f64::from_bits(x.to_bits() + 1)
}

/// Not valid as a tolerance, each for its own reason.
const REFUSED: [f64; 7] = [
    0.0,
    -0.0,
    -5e-324,
    -1.0,
    f64::NAN,
    f64::INFINITY,
    f64::NEG_INFINITY,
];

/// The edges of the valid range and the values around the session's `1e-5`.
fn accepted() -> [f64; 7] {
    [5e-324, prev(1e-5), 1e-5, next(1e-5), 1e-4, 1.0, f64::MAX]
}

// ------------------------------------------------------------------ fixtures

fn box_body() -> Body {
    block([2.0, 3.0, 5.0], &world(), tol()).unwrap().body
}

fn vertex_handles(body: &Body) -> Vec<Handle<Vertex>> {
    body.vertices().iter().map(|(h, _)| h).collect()
}

fn edge_handles(body: &Body) -> Vec<Handle<Edge>> {
    body.edges().iter().map(|(h, _)| h).collect()
}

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

/// A body whose vertex `gone` has been killed with its face and shell: the
/// handle is stale. The body itself is empty and valid to hold on to.
fn body_with_stale_vertex() -> (Body, Handle<Vertex>) {
    let mut body = Body::new(IdSource::new());
    let outer = body
        .make_vertex_face_shell(Point3::new(0.0, 0.0, 0.0), plane())
        .unwrap();
    let LoopBoundary::Vertex(gone) = body.loops().get(outer).unwrap().boundary() else {
        panic!("a new shell's loop is a lone vertex");
    };
    body.kill_vertex_face_shell(outer).unwrap();
    assert_eq!(
        body.vertices().get(gone).map(|_| ()),
        Err(TopologyError::StaleHandle)
    );
    (body, gone)
}

/// A body with a vertex and an edge that has been killed with its end vertex,
/// and a live vertex (the start).
fn body_with_stale_edge() -> (Body, Handle<Edge>, Handle<Vertex>) {
    let mut body = Body::new(IdSource::new());
    let outer = body
        .make_vertex_face_shell(Point3::new(0.0, 0.0, 0.0), plane())
        .unwrap();
    let a = Point3::new(0.0, 0.0, 0.0);
    let b = Point3::new(1.0, 0.0, 0.0);
    let ab = body
        .make_edge_vertex(Corner::LoneVertex(outer), b, segment(a, b))
        .unwrap();
    let edge = body.halfedges().get(ab).unwrap().edge();
    let start = body.halfedges().get(ab).unwrap().origin();
    body.kill_edge_vertex(ab).unwrap();
    assert_eq!(
        body.edges().get(edge).map(|_| ()),
        Err(TopologyError::StaleHandle)
    );
    (body, edge, start)
}

// ------------------------------------------------------------------ setters

type SetFn<'a> = dyn Fn(&mut Body, Option<f64>) -> Result<(), TopologyError> + 'a;

/// A setter and its reader, over one live entity of a body.
struct Target<'a> {
    body: &'a mut Body,
    set: &'a SetFn<'a>,
    get: &'a dyn Fn(&Body) -> Option<f64>,
}

fn bits(x: Option<f64>) -> Option<u64> {
    x.map(f64::to_bits)
}

/// Every refused value is an error and leaves what was there: `None`, or a
/// stored value.
fn check_refused(t: Target) {
    for v in REFUSED {
        assert_eq!((t.get)(t.body), None);
        assert_eq!(
            (t.set)(t.body, Some(v)),
            Err(TopologyError::InvalidTolerance),
            "value {v:e}"
        );
        assert_eq!((t.get)(t.body), None, "value {v:e} was stored");
    }
    (t.set)(t.body, Some(2e-5)).unwrap();
    for v in REFUSED {
        assert_eq!(
            (t.set)(t.body, Some(v)),
            Err(TopologyError::InvalidTolerance),
            "value {v:e}"
        );
        assert_eq!(
            bits((t.get)(t.body)),
            bits(Some(2e-5)),
            "value {v:e} replaced the old one"
        );
    }
    // `None` clears.
    assert_eq!((t.set)(t.body, None), Ok(()));
    assert_eq!((t.get)(t.body), None);
}

/// Every accepted value is stored as given, bit for bit, including the two
/// ends of the range, and `None` clears it again.
fn check_accepted(t: Target) {
    for v in accepted() {
        assert_eq!((t.set)(t.body, Some(v)), Ok(()), "value {v:e}");
        assert_eq!(bits((t.get)(t.body)), bits(Some(v)), "value {v:e}");
    }
    // The least and the greatest positive finite values, spelled by bits.
    assert_eq!(f64::from_bits(1), 5e-324);
    assert_eq!(f64::MAX.to_bits(), 0x7fef_ffff_ffff_ffff);
    assert_eq!((t.set)(t.body, Some(f64::from_bits(1))), Ok(()));
    assert_eq!((t.get)(t.body), Some(f64::from_bits(1)));
    assert_eq!((t.set)(t.body, None), Ok(()));
    assert_eq!((t.get)(t.body), None);
}

/// A stale handle reports `StaleHandle` for a bad value, a good value and
/// `None`, and the body is unchanged.
fn check_stale(body: &mut Body, set: &SetFn<'_>) {
    let before = body.record().unwrap();
    for v in REFUSED {
        assert_eq!(set(body, Some(v)), Err(TopologyError::StaleHandle), "{v:e}");
    }
    for v in accepted() {
        assert_eq!(set(body, Some(v)), Err(TopologyError::StaleHandle), "{v:e}");
    }
    assert_eq!(set(body, None), Err(TopologyError::StaleHandle));
    assert_eq!(body.record().unwrap(), before);
}

#[test]
fn refused_values_vertex() {
    let mut body = box_body();
    let v = vertex_handles(&body)[3];
    check_refused(Target {
        body: &mut body,
        set: &|b, t| b.set_vertex_tolerance(v, t),
        get: &|b| b.vertices().get(v).unwrap().tolerance(),
    });
}

#[test]
fn refused_values_edge() {
    let mut body = box_body();
    let e = edge_handles(&body)[5];
    check_refused(Target {
        body: &mut body,
        set: &|b, t| b.set_edge_tolerance(e, t),
        get: &|b| b.edges().get(e).unwrap().tolerance(),
    });
}

#[test]
fn accepted_values_vertex() {
    let mut body = box_body();
    let v = vertex_handles(&body)[3];
    check_accepted(Target {
        body: &mut body,
        set: &|b, t| b.set_vertex_tolerance(v, t),
        get: &|b| b.vertices().get(v).unwrap().tolerance(),
    });
}

#[test]
fn accepted_values_edge() {
    let mut body = box_body();
    let e = edge_handles(&body)[5];
    check_accepted(Target {
        body: &mut body,
        set: &|b, t| b.set_edge_tolerance(e, t),
        get: &|b| b.edges().get(e).unwrap().tolerance(),
    });
}

/// `v > 0.0`, strictly: `-5e-324` and `-0.0` and `0.0` are refused and `5e-324`
/// is the first value accepted.
#[test]
fn the_threshold_is_the_first_positive_value() {
    let mut body = box_body();
    let (v, e) = (vertex_handles(&body)[0], edge_handles(&body)[0]);
    for just_under in [-5e-324, -0.0, 0.0] {
        assert_eq!(
            body.set_vertex_tolerance(v, Some(just_under)),
            Err(TopologyError::InvalidTolerance)
        );
        assert_eq!(
            body.set_edge_tolerance(e, Some(just_under)),
            Err(TopologyError::InvalidTolerance)
        );
    }
    assert_eq!(body.set_vertex_tolerance(v, Some(5e-324)), Ok(()));
    assert_eq!(body.set_edge_tolerance(e, Some(5e-324)), Ok(()));
}

#[test]
fn the_top_of_the_range_is_accepted() {
    // The setters have no growth limit (T2): `f64::MAX` is stored. `+inf`, the next bit
    // pattern, is not.
    assert_eq!(next(f64::MAX), f64::INFINITY);
    let mut body = box_body();
    let (v, e) = (vertex_handles(&body)[0], edge_handles(&body)[0]);
    assert_eq!(body.set_vertex_tolerance(v, Some(f64::MAX)), Ok(()));
    assert_eq!(body.set_edge_tolerance(e, Some(f64::MAX)), Ok(()));
    assert_eq!(body.vertices().get(v).unwrap().tolerance(), Some(f64::MAX));
    assert_eq!(body.edges().get(e).unwrap().tolerance(), Some(f64::MAX));
    assert_eq!(
        body.set_vertex_tolerance(v, Some(next(f64::MAX))),
        Err(TopologyError::InvalidTolerance)
    );
    assert_eq!(body.vertices().get(v).unwrap().tolerance(), Some(f64::MAX));
}

#[test]
fn a_refused_value_leaves_the_old_one() {
    // Covered inside `check_refused`; this is the one-line statement of it.
    let mut body = box_body();
    let v = vertex_handles(&body)[1];
    body.set_vertex_tolerance(v, Some(1e-4)).unwrap();
    assert!(body.set_vertex_tolerance(v, Some(f64::NAN)).is_err());
    assert_eq!(body.vertices().get(v).unwrap().tolerance(), Some(1e-4));
    assert_eq!(body.record().unwrap().vertices[1].tolerance, Some(1e-4));
}

#[test]
fn a_stale_handle_wins_over_a_bad_value() {
    let (mut body, gone) = body_with_stale_vertex();
    check_stale(&mut body, &|b, t| b.set_vertex_tolerance(gone, t));
    let (mut body, gone, _) = body_with_stale_edge();
    check_stale(&mut body, &|b, t| b.set_edge_tolerance(gone, t));
}

#[test]
fn a_live_entity_of_a_body_with_a_stale_handle_still_takes_a_value() {
    let (mut body, _, start) = body_with_stale_edge();
    assert_eq!(body.set_vertex_tolerance(start, Some(f64::MAX)), Ok(()));
    assert_eq!(
        body.vertices().get(start).unwrap().tolerance(),
        Some(f64::MAX)
    );
}

#[test]
fn setting_one_entity_changes_nothing_else() {
    let mut body = box_body();
    let ids_before = body.record().unwrap();
    let (vs, es) = (vertex_handles(&body), edge_handles(&body));
    body.set_vertex_tolerance(vs[2], Some(5e-324)).unwrap();
    body.set_edge_tolerance(es[4], Some(f64::MAX)).unwrap();
    for (i, &v) in vs.iter().enumerate() {
        let expected = (i == 2).then_some(5e-324);
        assert_eq!(
            bits(body.vertices().get(v).unwrap().tolerance()),
            bits(expected)
        );
    }
    for (i, &e) in es.iter().enumerate() {
        let expected = (i == 4).then_some(f64::MAX);
        assert_eq!(
            bits(body.edges().get(e).unwrap().tolerance()),
            bits(expected)
        );
    }
    // Only the two fields differ from the record taken before.
    let mut after = body.record().unwrap();
    assert_eq!(after.vertices[2].tolerance, Some(5e-324));
    assert_eq!(after.edges[4].tolerance, Some(f64::MAX));
    after.vertices[2].tolerance = None;
    after.edges[4].tolerance = None;
    assert_eq!(after, ids_before);
}

#[test]
fn a_box_with_the_largest_values_is_refused_by_validate() {
    // The setters keep the values; `validate` has the growth limit (T2), so the
    // first vertex in storage order is too loose.
    let mut body = box_body();
    for v in vertex_handles(&body) {
        body.set_vertex_tolerance(v, Some(f64::MAX)).unwrap();
    }
    for e in edge_handles(&body) {
        body.set_edge_tolerance(e, Some(f64::MAX)).unwrap();
    }
    assert_eq!(
        body.validate(tol()),
        Err(ValidationError {
            fault: Fault::ToleranceTooLoose,
            entity: Entity::Vertex(vertex_handles(&body)[0]),
        })
    );
}

// ------------------------------------------------------------------ records

fn id_list(record: &BodyRecord) -> Vec<StableId> {
    let mut ids: Vec<_> = record.vertices.iter().map(|r| r.id).collect();
    ids.extend(record.halfedges.iter().map(|r| r.id));
    ids.extend(record.edges.iter().map(|r| r.id));
    ids.extend(record.loops.iter().map(|r| r.id));
    ids.extend(record.faces.iter().map(|r| r.id));
    ids.extend(record.shells.iter().map(|r| r.id));
    ids
}

fn base() -> BodyRecord {
    let record = box_body().record().unwrap();
    assert!(record.vertices.len() >= 6 && record.edges.len() >= 6);
    assert!(record.vertices.iter().all(|v| v.tolerance.is_none()));
    assert!(record.edges.iter().all(|e| e.tolerance.is_none()));
    record
}

/// The load's answer, and whether it left the source untouched.
fn load(record: &BodyRecord) -> Result<Body, LoadError> {
    let ids = IdSource::new();
    let result = Body::from_record(record, ids.clone(), tol());
    if result.is_err() {
        assert_eq!(ids.last(), None, "a refused load advanced the IDs");
    }
    result
}

fn refusal(record: &BodyRecord) -> LoadError {
    match load(record) {
        Ok(_) => panic!("expected a refusal"),
        Err(error) => error,
    }
}

/// 5e-324, prev(1e-5), 1e-5, next(1e-5), 1e-4, f64::MAX: one per vertex and
/// per edge.
fn trip_values() -> [f64; 6] {
    [5e-324, prev(1e-5), 1e-5, next(1e-5), 1e-4, f64::MAX]
}

/// `trip_values` with the top one brought down to the growth limit (T2), so a
/// record with them loads under the default tolerance: the limit is 1e-4.
fn load_values() -> [f64; 6] {
    let mut values = trip_values();
    values[5] = prev(1e-4);
    values
}

fn with_values() -> BodyRecord {
    let mut record = base();
    for (k, v) in load_values().into_iter().enumerate() {
        record.vertices[k].tolerance = Some(v);
        record.edges[k].tolerance = Some(v);
    }
    record
}

#[test]
fn values_round_trip_through_a_body() {
    let body = load(&with_values()).unwrap();
    let saved = body.record().unwrap();
    for (k, v) in load_values().into_iter().enumerate() {
        assert_eq!(
            bits(saved.vertices[k].tolerance),
            bits(Some(v)),
            "vertex {k}"
        );
        assert_eq!(bits(saved.edges[k].tolerance), bits(Some(v)), "edge {k}");
    }
    for v in &saved.vertices[6..] {
        assert_eq!(v.tolerance, None);
    }
    assert_eq!(saved, with_values());
}

#[test]
fn values_round_trip_through_the_setters() {
    let mut body = box_body();
    let (vs, es) = (vertex_handles(&body), edge_handles(&body));
    for (k, v) in load_values().into_iter().enumerate() {
        body.set_vertex_tolerance(vs[k], Some(v)).unwrap();
        body.set_edge_tolerance(es[k], Some(v)).unwrap();
    }
    let saved = body.record().unwrap();
    let again = load(&saved).unwrap().record().unwrap();
    assert_eq!(again, saved);
    for (k, v) in load_values().into_iter().enumerate() {
        assert_eq!(bits(again.vertices[k].tolerance), bits(Some(v)));
        assert_eq!(bits(again.edges[k].tolerance), bits(Some(v)));
    }
}

#[test]
fn from_record_refuses_each_invalid_value_on_a_vertex() {
    for v in REFUSED {
        let mut record = base();
        record.vertices[4].tolerance = Some(v);
        let id = record.vertices[4].id;
        assert_eq!(refusal(&record), LoadError::InvalidTolerance(id), "{v:e}");
    }
}

#[test]
fn from_record_refuses_each_invalid_value_on_an_edge() {
    for v in REFUSED {
        let mut record = base();
        record.edges[4].tolerance = Some(v);
        let id = record.edges[4].id;
        assert_eq!(refusal(&record), LoadError::InvalidTolerance(id), "{v:e}");
    }
}

#[test]
fn from_record_accepts_the_ends_of_the_range() {
    // The top is the growth limit (T2) of the load tolerance, 1e-4 here; a
    // value above it is refused by validation, not as an invalid value.
    for v in [5e-324, 1e-4] {
        let mut record = base();
        record.vertices[4].tolerance = Some(v);
        record.edges[4].tolerance = Some(v);
        let body = load(&record).unwrap();
        assert_eq!(body.record().unwrap(), record);
    }
    let mut record = base();
    record.vertices[4].tolerance = Some(f64::MAX);
    match refusal(&record) {
        LoadError::Invalid(ValidationError {
            fault: Fault::ToleranceTooLoose,
            entity: Entity::Vertex(_),
        }) => {}
        other => panic!("{other:?}"),
    }
    let mut record = base();
    record.edges[4].tolerance = Some(f64::MAX);
    match refusal(&record) {
        LoadError::Invalid(ValidationError {
            fault: Fault::ToleranceTooLoose,
            entity: Entity::Edge(_),
        }) => {}
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_successful_load_advances_the_ids_past_the_record() {
    let record = with_values();
    let ids = IdSource::new();
    Body::from_record(&record, ids.clone(), tol()).unwrap();
    let top = id_list(&record).into_iter().max().unwrap();
    assert!(ids.last().unwrap() >= top);
}

// Order of the checks.

#[test]
fn order_duplicate_id_comes_first() {
    let mut record = base();
    record.vertices[1].tolerance = Some(0.0);
    let taken = record.vertices[0].id;
    record.shells[0].id = taken;
    assert_eq!(refusal(&record), LoadError::DuplicateId(taken));
    // Also when the bad value is on an edge.
    let mut record = base();
    record.edges[1].tolerance = Some(f64::NAN);
    let taken = record.vertices[0].id;
    record.shells[0].id = taken;
    assert_eq!(refusal(&record), LoadError::DuplicateId(taken));
}

fn without_pcurve(record: &mut BodyRecord) -> StableId {
    let k = record
        .halfedges
        .iter()
        .position(|h| h.parent_loop.is_some())
        .unwrap();
    record.halfedges[k].pcurve = None;
    record.halfedges[k].id
}

#[test]
fn order_a_bad_vertex_comes_before_a_halfedge_fault() {
    let mut record = base();
    without_pcurve(&mut record);
    record.vertices[2].tolerance = Some(-1.0);
    let id = record.vertices[2].id;
    assert_eq!(refusal(&record), LoadError::InvalidTolerance(id));
}

#[test]
fn order_a_halfedge_fault_comes_before_a_bad_edge() {
    let mut record = base();
    let halfedge = without_pcurve(&mut record);
    record.edges[2].tolerance = Some(-1.0);
    assert_eq!(refusal(&record), LoadError::LoopWithoutPcurve(halfedge));
    // Without the bad value the same fault is reported.
    record.edges[2].tolerance = None;
    assert_eq!(refusal(&record), LoadError::LoopWithoutPcurve(halfedge));
}

fn zero_direction(record: &mut BodyRecord, k: usize) {
    match &mut record.edges[k].curve {
        CurveRecord::Line { direction, .. } => *direction = Vector3::new(0.0, 0.0, 0.0),
        other => panic!("expected a line, got {other:?}"),
    }
}

#[test]
fn order_a_bad_edge_value_comes_before_its_curve_is_built() {
    let mut record = base();
    zero_direction(&mut record, 3);
    // Alone, the curve is the fault.
    assert!(matches!(refusal(&record), LoadError::Geometry(_)));
    record.edges[3].tolerance = Some(0.0);
    let id = record.edges[3].id;
    assert_eq!(refusal(&record), LoadError::InvalidTolerance(id));
}

#[test]
fn order_a_bad_value_comes_before_a_dangling_link() {
    let mut record = base();
    let missing = StableId::new(1_000_000).unwrap();
    assert!(!id_list(&record).contains(&missing));
    record.vertices[0].outgoing = Some(missing);
    assert_eq!(refusal(&record), LoadError::UnknownId(missing));
    record.vertices[3].tolerance = Some(f64::INFINITY);
    let id = record.vertices[3].id;
    assert_eq!(refusal(&record), LoadError::InvalidTolerance(id));
    record.vertices[3].tolerance = None;
    record.edges[3].tolerance = Some(f64::NEG_INFINITY);
    let id = record.edges[3].id;
    assert_eq!(refusal(&record), LoadError::InvalidTolerance(id));
}

#[test]
fn order_two_bad_vertices_report_the_first_in_list_order() {
    // Reversed, so that list order and ID order disagree.
    let mut record = base();
    record.vertices.reverse();
    record.vertices[1].tolerance = Some(f64::NAN);
    record.vertices[4].tolerance = Some(0.0);
    let (first, second) = (record.vertices[1].id, record.vertices[4].id);
    assert!(
        first > second,
        "the fixture needs list order against ID order"
    );
    assert_eq!(refusal(&record), LoadError::InvalidTolerance(first));
    // And the other way round.
    record.vertices[1].tolerance = None;
    assert_eq!(refusal(&record), LoadError::InvalidTolerance(second));
}

#[test]
fn order_two_bad_edges_report_the_first_in_list_order() {
    let mut record = base();
    record.edges.reverse();
    record.edges[1].tolerance = Some(-1.0);
    record.edges[4].tolerance = Some(0.0);
    let (first, second) = (record.edges[1].id, record.edges[4].id);
    assert!(
        first > second,
        "the fixture needs list order against ID order"
    );
    assert_eq!(refusal(&record), LoadError::InvalidTolerance(first));
    record.edges[1].tolerance = None;
    assert_eq!(refusal(&record), LoadError::InvalidTolerance(second));
}

#[test]
fn order_vertices_are_checked_before_edges() {
    let mut record = base();
    record.edges[0].tolerance = Some(0.0);
    record.vertices[5].tolerance = Some(0.0);
    let id = record.vertices[5].id;
    assert_eq!(refusal(&record), LoadError::InvalidTolerance(id));
}

// ------------------------------------------------------------------ JSON

#[cfg(feature = "serde")]
mod json {
    use super::*;
    use rcad_topology::{EdgeRecord, VertexRecord};

    /// The number after the last `,"tolerance":` of an object's text, which
    /// must be the object's last key.
    fn tail_number(text: &str) -> f64 {
        let key = ",\"tolerance\":";
        let at = text.rfind(key).expect("the key is written");
        let tail = text[at + key.len()..]
            .strip_suffix('}')
            .expect("the key is last");
        tail.parse::<f64>()
            .unwrap_or_else(|_| panic!("not a number: {tail}"))
    }

    fn vertex_text(tolerance: Option<f64>) -> String {
        let mut record = base().vertices[0];
        record.tolerance = tolerance;
        serde_json::to_string(&record).unwrap()
    }

    fn edge_text(tolerance: Option<f64>) -> String {
        let mut record = base().edges[0].clone();
        record.tolerance = tolerance;
        serde_json::to_string(&record).unwrap()
    }

    /// The text of an object with its last `}` replaced by `,"tolerance":<raw>}`.
    fn with_raw(text: &str, raw: &str) -> String {
        let body = text.strip_suffix('}').unwrap();
        format!("{body},\"tolerance\":{raw}}}")
    }

    #[test]
    fn values_round_trip_bit_for_bit_through_json() {
        for v in trip_values() {
            let vertex = vertex_text(Some(v));
            assert_eq!(tail_number(&vertex).to_bits(), v.to_bits(), "{vertex}");
            let back: VertexRecord = serde_json::from_str(&vertex).unwrap();
            assert_eq!(bits(back.tolerance), bits(Some(v)));
            let edge = edge_text(Some(v));
            assert_eq!(tail_number(&edge).to_bits(), v.to_bits(), "{edge}");
            let back: EdgeRecord = serde_json::from_str(&edge).unwrap();
            assert_eq!(bits(back.tolerance), bits(Some(v)));
        }
    }

    #[test]
    fn a_whole_body_round_trips_through_json_and_a_load() {
        let record = with_values();
        let text = serde_json::to_string(&record).unwrap();
        let back: BodyRecord = serde_json::from_str(&text).unwrap();
        assert_eq!(back, record);
        let body = load(&back).unwrap();
        assert_eq!(body.record().unwrap(), record);
    }

    #[test]
    fn none_is_left_out_and_missing_is_none() {
        assert!(!vertex_text(None).contains("tolerance"));
        assert!(!edge_text(None).contains("tolerance"));
        assert!(
            !serde_json::to_string(&base())
                .unwrap()
                .contains("tolerance")
        );
        let back: VertexRecord = serde_json::from_str(&vertex_text(None)).unwrap();
        assert_eq!(back.tolerance, None);
        let null = with_raw(&vertex_text(None), "null");
        let back: VertexRecord = serde_json::from_str(&null).unwrap();
        assert_eq!(back.tolerance, None);
        let null = with_raw(&edge_text(None), "null");
        let back: EdgeRecord = serde_json::from_str(&null).unwrap();
        assert_eq!(back.tolerance, None);
    }

    #[test]
    fn a_number_out_of_range_fails_to_parse() {
        for text in [
            with_raw(&vertex_text(None), "1e400"),
            with_raw(&vertex_text(None), "-1e400"),
        ] {
            let error = serde_json::from_str::<VertexRecord>(&text).unwrap_err();
            assert!(error.to_string().contains("number out of range"), "{error}");
        }
        let text = with_raw(&edge_text(None), "1e400");
        let error = serde_json::from_str::<EdgeRecord>(&text).unwrap_err();
        assert!(error.to_string().contains("number out of range"), "{error}");
    }

    /// `0`, `-1`, `0.0` and `-0.0` are numbers, so they parse, and the load
    /// refuses them.
    #[test]
    fn zero_and_negative_parse_and_the_load_refuses_them() {
        for raw in ["0", "-1", "0.0", "-0.0", "-5e-324"] {
            let vertex: VertexRecord =
                serde_json::from_str(&with_raw(&vertex_text(None), raw)).unwrap();
            let expected: f64 = raw.parse().unwrap();
            assert_eq!(bits(vertex.tolerance), bits(Some(expected)), "{raw}");
            let mut record = base();
            let id = record.vertices[2].id;
            record.vertices[2] = VertexRecord { id, ..vertex };
            assert_eq!(refusal(&record), LoadError::InvalidTolerance(id), "{raw}");

            let edge: EdgeRecord = serde_json::from_str(&with_raw(&edge_text(None), raw)).unwrap();
            assert_eq!(bits(edge.tolerance), bits(Some(expected)), "{raw}");
            let mut record = base();
            let id = record.edges[2].id;
            record.edges[2] = EdgeRecord { id, ..edge };
            assert_eq!(refusal(&record), LoadError::InvalidTolerance(id), "{raw}");
        }
    }

    #[test]
    fn the_smallest_number_json_can_spell_parses_and_loads() {
        for raw in ["5e-324", "4.9e-324"] {
            let mut record = base();
            let vertex: VertexRecord =
                serde_json::from_str(&with_raw(&vertex_text(None), raw)).unwrap();
            record.vertices[2].tolerance = vertex.tolerance;
            assert!(load(&record).is_ok(), "{raw}");
        }
        // The largest parses, and the growth limit (T2) refuses it on load.
        let raw = "1.7976931348623157e308";
        let mut record = base();
        let vertex: VertexRecord =
            serde_json::from_str(&with_raw(&vertex_text(None), raw)).unwrap();
        assert_eq!(bits(vertex.tolerance), bits(Some(f64::MAX)));
        record.vertices[2].tolerance = vertex.tolerance;
        assert!(matches!(
            refusal(&record),
            LoadError::Invalid(ValidationError {
                fault: Fault::ToleranceTooLoose,
                entity: Entity::Vertex(_),
            })
        ));
    }
}
