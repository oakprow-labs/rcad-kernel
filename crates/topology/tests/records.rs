//! Behavioural tests for saving a body as a record and loading it back: build,
//! save, load, validate, compare.

use geometry::{
    BoundingBox, Curve, Curve2, Curve2Derivatives, Frame, GeometryError, Line, Line2,
    ParameterRange, Plane, Point2, Point3, Surface, SurfaceDerivatives, Vector2, Vector3,
};
use numeric::Tolerance;
use rcad_topology::{
    Body, BodyRecord, Corner, EdgeGeometry, Fault, HalfEdge, Handle, IdSource, LoadError, Loop,
    LoopBoundary, StableId, TopologyError,
};
use records::{RecordError, SurfaceRecord};
use std::sync::Arc;

fn tolerance() -> Tolerance {
    Tolerance::default()
}

fn plane() -> Arc<dyn Surface + Send + Sync> {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tolerance(),
    );
    let side = ParameterRange::new(-100.0, 100.0).unwrap();
    Arc::new(Plane::new(frame.unwrap(), side, side, tolerance()).unwrap())
}

/// A straight edge in the plane `z = 0`, with the same p-curve on both sides.
fn segment(from: Point3, to: Point3) -> EdgeGeometry {
    let line = Line::between(from, to, tolerance()).unwrap();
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

fn point(x: f64, y: f64) -> Point3 {
    Point3::new(x, y, 0.0)
}

fn twin(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<HalfEdge> {
    body.halfedges().get(halfedge).unwrap().twin()
}

/// A square face split by a diagonal, with a point-sized hole in one half,
/// and a second shell of one lone vertex. Last, an edge is made and removed
/// again, so that the last IDs given out belong to no saved entity. Returns
/// those IDs too.
fn sample_and_removed() -> (Body, Vec<StableId>) {
    let mut body = Body::new(IdSource::new());
    let outer = body
        .make_vertex_face_shell(point(0.0, 0.0), plane())
        .unwrap();
    let corners = [
        point(0.0, 0.0),
        point(4.0, 0.0),
        point(4.0, 4.0),
        point(0.0, 4.0),
    ];
    let mut last = Corner::LoneVertex(outer);
    // `sides[i]` runs from `corners[i]` to `corners[i + 1]`.
    let mut sides = Vec::new();
    for pair in corners.windows(2) {
        let made = body
            .make_edge_vertex(last, pair[1], segment(pair[0], pair[1]))
            .unwrap();
        last = Corner::Before(twin(&body, made));
        sides.push(made);
    }
    let first = Corner::Before(sides[0]);
    let closing = segment(corners[3], corners[0]);
    body.make_edge_face(last, first, closing, None).unwrap();
    let diagonal = segment(corners[0], corners[2]);
    let (from, to) = (Corner::Before(sides[0]), Corner::Before(sides[2]));
    body.make_edge_face(from, to, diagonal, None).unwrap();

    // A spur into one half, cut off to leave a point-sized hole.
    let inside = point(3.0, 1.0);
    let spur = segment(corners[1], inside);
    let spur = body
        .make_edge_vertex(Corner::Before(sides[1]), inside, spur)
        .unwrap();
    body.kill_edge_make_hole(spur).unwrap();

    body.make_vertex_face_shell(point(10.0, 10.0), plane())
        .unwrap();

    let gone = point(-1.0, -1.0);
    let made = body
        .make_edge_vertex(Corner::Before(sides[0]), gone, segment(corners[0], gone))
        .unwrap();
    let removed = vec![
        body.halfedges().id(made).unwrap(),
        body.halfedges().id(twin(&body, made)).unwrap(),
        body.edges()
            .id(body.halfedges().get(made).unwrap().edge())
            .unwrap(),
        body.vertices()
            .id(body.halfedges().get(twin(&body, made)).unwrap().origin())
            .unwrap(),
    ];
    body.kill_edge_vertex(made).unwrap();
    assert_eq!(body.validate_structure(tolerance()), Ok(()));
    (body, removed)
}

fn sample() -> Body {
    sample_and_removed().0
}

/// Every ID in a record.
fn ids(record: &BodyRecord) -> Vec<StableId> {
    let mut ids: Vec<_> = record.vertices.iter().map(|v| v.id).collect();
    ids.extend(record.halfedges.iter().map(|h| h.id));
    ids.extend(record.edges.iter().map(|e| e.id));
    ids.extend(record.loops.iter().map(|l| l.id));
    ids.extend(record.faces.iter().map(|f| f.id));
    ids.extend(record.shells.iter().map(|s| s.id));
    ids
}

fn load(record: &BodyRecord) -> Result<Body, LoadError> {
    Body::from_record(record, IdSource::new(), tolerance())
}

/// Two records describe the same body: the same entities under the same IDs,
/// linked the same way, on geometry that agrees within tolerance.
fn assert_same(a: &BodyRecord, b: &BodyRecord) {
    assert_eq!(a.vertices, b.vertices);
    assert_eq!(a.loops, b.loops);
    assert_eq!(a.shells, b.shells);
    assert_eq!(a.halfedges, b.halfedges);
    let links = |r: &BodyRecord| -> Vec<_> { r.edges.iter().map(|e| (e.id, e.halfedge)).collect() };
    assert_eq!(links(a), links(b));
    for (x, y) in a.edges.iter().zip(&b.edges) {
        let (x, y) = (x.curve.build(tolerance()), y.curve.build(tolerance()));
        let (x, y) = (x.unwrap(), y.unwrap());
        for u in [x.domain().start(), x.domain().end()] {
            let gap = (x.evaluate(u).unwrap() - y.evaluate(u).unwrap()).length();
            assert!(tolerance().is_zero(gap));
        }
    }
    let faces = |r: &BodyRecord| -> Vec<_> {
        r.faces
            .iter()
            .map(|f| (f.id, f.shell, f.outer, f.inner.clone()))
            .collect()
    };
    assert_eq!(faces(a), faces(b));
    for (x, y) in a.faces.iter().zip(&b.faces) {
        let (x, y) = (x.surface.build(tolerance()), y.surface.build(tolerance()));
        let (x, y) = (x.unwrap(), y.unwrap());
        let gap = (x.evaluate(1.0, 2.0).unwrap() - y.evaluate(1.0, 2.0).unwrap()).length();
        assert!(tolerance().is_zero(gap));
    }
}

#[test]
fn a_body_survives_saving_and_loading() {
    let body = sample();
    let saved = body.record().unwrap();
    let loaded = load(&saved).unwrap();
    assert_eq!(loaded.validate_structure(tolerance()), Ok(()));
    assert_same(&loaded.record().unwrap(), &saved);
    assert_eq!(loaded.faces().len(), body.faces().len());
    assert_eq!(loaded.halfedges().len(), body.halfedges().len());
}

#[test]
fn an_empty_body_survives_saving_and_loading() {
    let saved = Body::new(IdSource::new()).record().unwrap();
    let loaded = load(&saved).unwrap();
    assert!(loaded.vertices().is_empty() && loaded.shells().is_empty());
    assert_eq!(loaded.record().unwrap(), saved);
}

#[test]
fn every_entity_keeps_its_id() {
    let body = sample();
    let loaded = load(&body.record().unwrap()).unwrap();
    for (handle, vertex) in body.vertices().iter() {
        let id = body.vertices().id(handle).unwrap();
        let there = loaded.vertices().handle(id).unwrap();
        assert_eq!(
            loaded.vertices().get(there).unwrap().position(),
            vertex.position()
        );
    }
    for (handle, _) in body.halfedges().iter() {
        let id = body.halfedges().id(handle).unwrap();
        assert!(loaded.halfedges().handle(id).is_ok());
    }
}

#[test]
fn ids_made_after_loading_are_new() {
    let (body, removed) = sample_and_removed();
    let saved = body.record().unwrap();
    let mut loaded = load(&saved).unwrap();
    let outer = loaded
        .make_vertex_face_shell(point(20.0, 20.0), plane())
        .unwrap();
    let face = loaded.loops().get(outer).unwrap().face();
    let made = [
        loaded.loops().id(outer).unwrap(),
        loaded.faces().id(face).unwrap(),
    ];
    // Not the ID of anything saved, nor of what was removed before saving:
    // the source carries on from the last ID given out.
    for old in ids(&saved).into_iter().chain(removed) {
        assert!(made.iter().all(|&new| new > old), "{made:?} after {old:?}");
    }
}

#[test]
fn ids_are_saved_in_order() {
    let saved = sample().record().unwrap();
    let vertices: Vec<_> = saved.vertices.iter().map(|v| v.id).collect();
    let mut sorted = vertices.clone();
    sorted.sort();
    assert_eq!(vertices, sorted);
    let all = ids(&saved);
    let unique: std::collections::HashSet<_> = all.iter().collect();
    assert_eq!(unique.len(), all.len());
}

// Loading refuses a record it cannot trust, and says why.

/// An ID that the body's source gave out after `sample` was saved, so the
/// record does not contain it.
fn unsaved_id() -> (BodyRecord, StableId) {
    let mut body = sample();
    let saved = body.record().unwrap();
    let outer = body
        .make_vertex_face_shell(point(30.0, 30.0), plane())
        .unwrap();
    let id = body.loops().id(outer).unwrap();
    (saved, id)
}

#[test]
fn a_link_to_a_missing_entity_is_refused() {
    let (mut record, missing) = unsaved_id();
    record.halfedges[0].next = missing;
    assert_eq!(load(&record).err(), Some(LoadError::UnknownId(missing)));
}

#[test]
fn two_entities_with_one_id_are_refused() {
    let (mut record, _) = unsaved_id();
    let taken = record.vertices[0].id;
    record.vertices[1].id = taken;
    assert_eq!(load(&record).err(), Some(LoadError::DuplicateId(taken)));
}

#[test]
fn an_id_used_by_two_kinds_of_entity_is_refused() {
    let (mut record, _) = unsaved_id();
    let taken = record.vertices[0].id;
    record.shells[0].id = taken;
    assert_eq!(load(&record).err(), Some(LoadError::DuplicateId(taken)));
}

#[test]
fn geometry_its_constructor_refuses_is_refused() {
    let (mut record, _) = unsaved_id();
    if let SurfaceRecord::Plane { u_domain, .. } = &mut record.faces[0].surface {
        u_domain.end = u_domain.start;
    }
    assert!(matches!(
        load(&record).err(),
        Some(LoadError::Geometry(RecordError::Geometry(
            GeometryError::InvalidParameterRange { .. }
        )))
    ));
}

#[test]
fn a_record_that_links_into_an_invalid_body_is_refused() {
    let (mut record, _) = unsaved_id();
    // A halfedge that is its own twin.
    record.halfedges[0].twin = record.halfedges[0].id;
    match load(&record).err() {
        Some(LoadError::Invalid(error)) => assert_eq!(error.fault, Fault::TwinNotReciprocal),
        other => panic!("expected an invalid body, got {other:?}"),
    }
}

#[test]
fn a_lone_vertex_boundary_survives() {
    let body = sample();
    let saved = body.record().unwrap();
    let lone = saved
        .loops
        .iter()
        .filter(|l| matches!(l.boundary, rcad_topology::BoundaryRecord::Vertex(_)))
        .count();
    // The hole and the second shell.
    assert_eq!(lone, 2);
    let loaded = load(&saved).unwrap();
    let bounds: Vec<_> = loaded.loops().iter().map(|(_, l)| l.boundary()).collect();
    let lone_after = bounds
        .iter()
        .filter(|b| matches!(b, LoopBoundary::Vertex(_)))
        .count();
    assert_eq!(lone_after, 2);
}

// Saving geometry this crate cannot rebuild fails rather than guessing.

struct Unrecorded;

impl Surface for Unrecorded {
    fn moved(
        &self,
        _: &geometry::RigidTransform,
    ) -> Result<std::sync::Arc<dyn geometry::Surface + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not moved in this test")
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn u_domain(&self) -> ParameterRange {
        ParameterRange::new(0.0, 1.0).unwrap()
    }

    fn v_domain(&self) -> ParameterRange {
        ParameterRange::new(0.0, 1.0).unwrap()
    }

    fn evaluate(&self, u: f64, v: f64) -> Result<Point3, GeometryError> {
        Ok(Point3::new(u, v, 0.0))
    }

    fn derivatives(&self, _: f64, _: f64, _: usize) -> Result<SurfaceDerivatives, GeometryError> {
        Err(GeometryError::UnsupportedDerivativeOrder {
            requested: 0,
            max: 0,
        })
    }

    fn normal(&self, _: f64, _: f64) -> Result<Vector3, GeometryError> {
        Ok(Vector3::new(0.0, 0.0, 1.0))
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        Err(GeometryError::NonFiniteBoundingBox)
    }
}

/// A p-curve this crate cannot save: it behaves as the line it wraps.
struct UnrecordedPCurve(Line2);

impl Curve2 for UnrecordedPCurve {
    fn domain(&self) -> ParameterRange {
        self.0.domain()
    }

    fn evaluate(&self, t: f64) -> Result<Point2, GeometryError> {
        self.0.evaluate(t)
    }

    fn derivatives(&self, t: f64, order: usize) -> Result<Curve2Derivatives, GeometryError> {
        self.0.derivatives(t, order)
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn restricted(
        &self,
        _: geometry::ParameterRange,
    ) -> Result<std::sync::Arc<dyn Curve2 + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

#[test]
fn a_pcurve_without_a_record_cannot_be_saved() {
    let mut body = Body::new(IdSource::new());
    let outer = body
        .make_vertex_face_shell(point(0.0, 0.0), plane())
        .unwrap();
    let mut geometry = segment(point(0.0, 0.0), point(1.0, 0.0));
    let line = Line2::new(
        Point2::new(0.0, 0.0),
        Vector2::new(1.0, 0.0),
        geometry.curve.domain(),
    );
    geometry.along = Arc::new(UnrecordedPCurve(line.unwrap()));
    body.make_edge_vertex(Corner::LoneVertex(outer), point(1.0, 0.0), geometry)
        .unwrap();
    assert_eq!(body.record().err(), Some(TopologyError::NoGeometryRecord));
}

#[test]
fn geometry_without_a_record_cannot_be_saved() {
    let mut body = Body::new(IdSource::new());
    let outer: Handle<Loop> = body
        .make_vertex_face_shell(point(0.0, 0.0), Arc::new(Unrecorded))
        .unwrap();
    assert!(body.loops().get(outer).is_ok());
    assert_eq!(body.record().err(), Some(TopologyError::NoGeometryRecord));
}

// Through JSON, the record comes back exactly.
#[cfg(feature = "serde")]
mod json {
    use super::*;

    #[test]
    fn a_body_survives_json() {
        let saved = sample().record().unwrap();
        let text = serde_json::to_string(&saved).unwrap();
        let read: BodyRecord = serde_json::from_str(&text).unwrap();
        assert_eq!(read, saved);
        let loaded = load(&read).unwrap();
        assert_eq!(loaded.validate_structure(tolerance()), Ok(()));
        assert_same(&loaded.record().unwrap(), &saved);
    }

    #[test]
    fn an_id_of_zero_is_not_read() {
        let saved = sample().record().unwrap();
        let text = serde_json::to_string(&saved).unwrap();
        let first = saved.vertices[0].id;
        let first = serde_json::to_string(&first).unwrap();
        let broken = text.replacen(&format!("\"id\":{first}"), "\"id\":0", 1);
        assert_ne!(broken, text);
        assert!(serde_json::from_str::<BodyRecord>(&broken).is_err());
    }
}

/// The senses of a body's faces, in the order of its record.
fn senses(record: &BodyRecord) -> Vec<bool> {
    record.faces.iter().map(|f| f.same_sense).collect()
}

#[test]
fn a_face_with_sense_false_survives_saving_and_loading() {
    let mut body = sample();
    let (face, _) = body.faces().iter().nth(1).unwrap();
    body.set_face_sense(face, false).unwrap();
    let saved = body.record().unwrap();
    assert_eq!(senses(&saved).iter().filter(|&&s| !s).count(), 1);
    let loaded = load(&saved).unwrap();
    let again = loaded.record().unwrap();
    assert_eq!(senses(&again), senses(&saved));
    assert!(!loaded.faces().get(face).is_ok_and(|f| f.same_sense()));
}

#[cfg(feature = "serde")]
mod sense_json {
    use super::*;

    // A face with sense true leaves no trace in the JSON, so files from before
    // faces had a sense are unchanged, and load as true.
    #[test]
    fn json_leaves_out_sense_true_and_keeps_false() {
        let mut body = sample();
        let text = serde_json::to_string(&body.record().unwrap()).unwrap();
        assert!(!text.contains("same_sense"));
        let read: BodyRecord = serde_json::from_str(&text).unwrap();
        assert!(senses(&read).iter().all(|&s| s));

        let (face, _) = body.faces().iter().next().unwrap();
        body.set_face_sense(face, false).unwrap();
        let text = serde_json::to_string(&body.record().unwrap()).unwrap();
        assert_eq!(text.matches("\"same_sense\":false").count(), 1);
        let read: BodyRecord = serde_json::from_str(&text).unwrap();
        assert_eq!(senses(&read).iter().filter(|&&s| !s).count(), 1);
        let again = serde_json::to_string(&read).unwrap();
        assert_eq!(again, text);
    }
}
