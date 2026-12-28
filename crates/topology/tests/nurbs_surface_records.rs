//! A body whose face lies on a spline surface saves and loads with the knots,
//! points and weights bit for bit.

use geometry::{Point3, Surface};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsSurface};
use rcad_topology::{Body, BodyRecord, IdSource};
use records::SurfaceRecord;
use std::sync::Arc;

fn tolerance() -> Tolerance {
    Tolerance::default()
}

const KNOTS: [f64; 4] = [-10.0, -10.0, 10.0, 10.0];

/// The corners of the square `[-10, 10]` squared in the plane z = 0, with `v`
/// running fastest.
const POINTS: [[f64; 3]; 4] = [
    [-10.0, -10.0, 0.0],
    [-10.0, 10.0, -0.0],
    [10.0, -10.0, 0.0],
    [10.0, 10.0, -0.0],
];

const WEIGHTS: [f64; 4] = [1.0, 0.1, 2.5, 1.0 / 3.0];

fn surface() -> Arc<dyn Surface + Send + Sync> {
    let knots = || KnotVector::new(1, KNOTS.to_vec()).unwrap();
    let points = POINTS.iter().map(|c| Point3::new(c[0], c[1], c[2]));
    Arc::new(NurbsSurface::new(knots(), knots(), points.collect(), WEIGHTS.to_vec()).unwrap())
}

/// A lone vertex at the origin, on the surface.
fn body() -> Body {
    let mut body = Body::new(IdSource::new());
    body.make_vertex_face_shell(Point3::new(0.0, 0.0, 0.0), surface())
        .unwrap();
    body
}

fn bits(values: &[f64]) -> Vec<u64> {
    values.iter().map(|v| v.to_bits()).collect()
}

/// The face's surface record has the test's arrays, bit for bit.
fn assert_surface_is_given(record: &SurfaceRecord) {
    let SurfaceRecord::NurbsSurface {
        u_knots,
        v_knots,
        control_points,
        weights,
    } = record
    else {
        panic!("not a spline record: {record:?}");
    };
    for knots in [u_knots, v_knots] {
        assert_eq!(knots.degree, 1);
        assert_eq!(bits(&knots.values), bits(&KNOTS));
    }
    let found: Vec<f64> = control_points
        .iter()
        .flat_map(|p| [p.x, p.y, p.z])
        .collect();
    let given: Vec<f64> = POINTS.iter().flatten().copied().collect();
    assert_eq!(bits(&found), bits(&given));
    assert_eq!(bits(weights), bits(&WEIGHTS));
}

#[test]
fn a_body_with_a_spline_surface_saves_and_loads() {
    let body = body();
    assert_eq!(body.validate_structure(tolerance()), Ok(()));
    assert_eq!(body.validate(tolerance()), Ok(()));
    let saved = body.record().unwrap();
    assert_eq!(saved.faces.len(), 1);
    assert_surface_is_given(&saved.faces[0].surface);

    let loaded = Body::from_record(&saved, IdSource::new(), tolerance()).unwrap();
    assert_eq!(loaded.validate_structure(tolerance()), Ok(()));
    assert_eq!(loaded.validate(tolerance()), Ok(()));
    let again = loaded.record().unwrap();
    assert_eq!(again, saved);
    assert_surface_is_given(&again.faces[0].surface);
}

#[cfg(feature = "serde")]
mod json {
    use super::*;

    #[test]
    fn the_text_written_after_loading_is_the_text_before() {
        let before = serde_json::to_string(&body().record().unwrap()).unwrap();
        let read: BodyRecord = serde_json::from_str(&before).unwrap();
        let loaded = Body::from_record(&read, IdSource::new(), tolerance()).unwrap();
        let after = serde_json::to_string(&loaded.record().unwrap()).unwrap();
        assert_eq!(after, before);
        assert!(before.contains("\"kind\":\"NurbsSurface\""));
    }
}
