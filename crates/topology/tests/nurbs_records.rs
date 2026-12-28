//! A body whose edge has a spline curve and spline p-curves saves and loads
//! with the knots, points and weights bit for bit.

use geometry::{Frame, ParameterRange, Plane, Point2, Point3, Surface, Vector3};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, NurbsCurve2, NurbsError};
use rcad_topology::{
    Body, BodyRecord, Corner, EdgeGeometry, Entity, Fault, IdSource, LoadError, ValidationError,
};
use records::{Curve2Record, CurveRecord, RecordError};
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

const KNOTS: [f64; 8] = [-0.0, -0.0, 0.0, 0.25, 0.1 + 0.2, 1.7, 1.7, 1.7];
const WEIGHTS: [f64; 5] = [5e-324, f64::MAX, 1.0 / 3.0, 2.225073858507201e-308, 0.1];

/// The control points of the curve, which lies on the plane z = 0 to within
/// 1e-300 and has its ends at the edge's vertices.
const POINTS3: [[f64; 3]; 5] = [
    [-0.0, 0.0, 0.0],
    [1e-300, 0.1, -0.0],
    [0.1, -2.5, 1e-300],
    [1.0 / 3.0, 7.0, 0.0],
    [4.0, 0.0, 0.0],
];

/// The same in the plane's (u, v), for both sides of the edge.
const POINTS2: [[f64; 2]; 5] = [
    [-0.0, 0.0],
    [1e-300, 0.1],
    [0.1, -2.5],
    [1.0 / 3.0, 7.0],
    [4.0, 0.0],
];

fn knots() -> KnotVector {
    KnotVector::new(2, KNOTS.to_vec()).unwrap()
}

fn curve() -> NurbsCurve {
    let points = POINTS3.iter().map(|c| Point3::new(c[0], c[1], c[2]));
    NurbsCurve::new(knots(), points.collect(), WEIGHTS.to_vec()).unwrap()
}

fn pcurve() -> NurbsCurve2 {
    let points = POINTS2.iter().map(|c| Point2::new(c[0], c[1]));
    NurbsCurve2::new(knots(), points.collect(), WEIGHTS.to_vec()).unwrap()
}

/// A lone vertex at the origin on the plane z = 0, and one edge from it to
/// (4, 0, 0).
fn body() -> Body {
    let mut body = Body::new(IdSource::new());
    let lone = body
        .make_vertex_face_shell(Point3::new(0.0, 0.0, 0.0), plane())
        .unwrap();
    let side = Arc::new(pcurve());
    let geometry = EdgeGeometry {
        curve: Arc::new(curve()),
        along: side.clone(),
        against: side,
    };
    body.make_edge_vertex(
        Corner::LoneVertex(lone),
        Point3::new(4.0, 0.0, 0.0),
        geometry,
    )
    .unwrap();
    body
}

fn load(record: &BodyRecord) -> Result<Body, LoadError> {
    Body::from_record(record, IdSource::new(), tolerance())
}

/// The verdict on the spur: its loop's area cannot be computed.
fn too_thin(body: &Body) -> Result<(), ValidationError> {
    let bound = body.faces().iter().next().unwrap().1.outer_loop();
    Err(ValidationError {
        fault: Fault::LoopTooThin,
        entity: Entity::Loop(bound),
    })
}

fn bits(values: &[f64]) -> Vec<u64> {
    values.iter().map(|v| v.to_bits()).collect()
}

fn flat(points: &[[f64; 3]]) -> Vec<f64> {
    points.iter().flatten().copied().collect()
}

/// The edge's curve record has the test's arrays, bit for bit.
fn assert_curve_is_given(record: &CurveRecord) {
    let CurveRecord::NurbsCurve {
        knots,
        control_points,
        weights,
    } = record
    else {
        panic!("not a spline record: {record:?}");
    };
    assert_eq!(knots.degree, 2);
    assert_eq!(bits(&knots.values), bits(&KNOTS));
    let found: Vec<f64> = control_points
        .iter()
        .flat_map(|p| [p.x, p.y, p.z])
        .collect();
    assert_eq!(bits(&found), bits(&flat(&POINTS3)));
    assert_eq!(bits(weights), bits(&WEIGHTS));
}

fn assert_pcurve_is_given(record: &Curve2Record) {
    let Curve2Record::NurbsCurve2 {
        knots,
        control_points,
        weights,
    } = record
    else {
        panic!("not a spline record: {record:?}");
    };
    assert_eq!(knots.degree, 2);
    assert_eq!(bits(&knots.values), bits(&KNOTS));
    let found: Vec<f64> = control_points.iter().flat_map(|p| [p.u, p.v]).collect();
    let given: Vec<f64> = POINTS2.iter().flatten().copied().collect();
    assert_eq!(bits(&found), bits(&given));
    assert_eq!(bits(weights), bits(&WEIGHTS));
}

// Saves and loads.

#[test]
fn a_body_with_spline_geometry_saves_and_loads() {
    let body = body();
    assert_eq!(body.validate_structure(tolerance()), Ok(()));
    assert_eq!(body.validate(tolerance()), too_thin(&body));
    let saved = body.record().unwrap();
    assert_eq!(saved.edges.len(), 1);
    assert_eq!(saved.halfedges.len(), 2);
    assert_curve_is_given(&saved.edges[0].curve);
    for halfedge in &saved.halfedges {
        assert_pcurve_is_given(halfedge.pcurve.as_ref().unwrap());
    }

    let loaded = load(&saved).unwrap();
    assert_eq!(loaded.validate_structure(tolerance()), Ok(()));
    assert_eq!(loaded.validate(tolerance()), too_thin(&loaded));
    let again = loaded.record().unwrap();
    assert_eq!(again, saved);
    assert_curve_is_given(&again.edges[0].curve);
    for halfedge in &again.halfedges {
        assert_pcurve_is_given(halfedge.pcurve.as_ref().unwrap());
    }
}

// A bad weight in the file is refused.

#[test]
fn a_bad_weight_in_the_file_is_refused() {
    let mut record = body().record().unwrap();
    match &mut record.edges[0].curve {
        CurveRecord::NurbsCurve { weights, .. } => weights[1] = 0.0,
        other => panic!("not a spline record: {other:?}"),
    }
    let ids = IdSource::new();
    assert_eq!(
        Body::from_record(&record, ids.clone(), tolerance()).err(),
        Some(LoadError::Geometry(RecordError::Nurbs(
            NurbsError::InvalidWeight {
                index: 1,
                weight: 0.0
            }
        )))
    );
    assert_eq!(ids.last(), None);
    assert_eq!(ids.next_id().unwrap().get(), 1);
}

#[test]
fn a_bad_weight_in_a_p_curve_is_refused() {
    let mut record = body().record().unwrap();
    match record.halfedges[0].pcurve.as_mut().unwrap() {
        Curve2Record::NurbsCurve2 { weights, .. } => weights[1] = 0.0,
        other => panic!("not a spline record: {other:?}"),
    }
    assert_eq!(
        load(&record).err(),
        Some(LoadError::Geometry(RecordError::Nurbs(
            NurbsError::InvalidWeight {
                index: 1,
                weight: 0.0
            }
        )))
    );
}

#[test]
fn the_error_of_a_refused_spline_reads_as_geometry() {
    let error = LoadError::Geometry(RecordError::Nurbs(NurbsError::InvalidWeight {
        index: 1,
        weight: 0.0,
    }));
    let inner = NurbsError::InvalidWeight {
        index: 1,
        weight: 0.0,
    };
    assert_eq!(error.to_string(), format!("geometry: {inner}"));
}

// Through JSON.

#[cfg(feature = "serde")]
mod json {
    use super::*;

    #[test]
    fn the_text_written_after_loading_is_the_text_before() {
        let saved = body().record().unwrap();
        let before = serde_json::to_string(&saved).unwrap();
        let read: BodyRecord = serde_json::from_str(&before).unwrap();
        let loaded = load(&read).unwrap();
        let after = serde_json::to_string(&loaded.record().unwrap()).unwrap();
        assert_eq!(after, before);
        assert!(before.contains("\"kind\":\"NurbsCurve\""));
        assert!(before.contains("\"kind\":\"NurbsCurve2\""));
    }
}
