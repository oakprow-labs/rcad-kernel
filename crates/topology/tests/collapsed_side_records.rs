//! P4-19: a collapsed side's marker is saved with its halfedge and loaded back.
//! Written before the code.
//!
//! Loading refuses a marker that no body can hold or whose p-curve cannot be
//! built. It does not judge one that does not fit, as it does not judge
//! winding: `validate_geometry` does.

use crate::collapsed_bodies::{
    cone, dome, flip, half_ball, marked, path, sound_bodies, sphere, spline_sphere, tol,
};
use geometry::{Curve2, Curve2Derivatives, GeometryError, ParameterRange, Point2, Vector2};
use rcad_topology::{
    Body, BodyKind, BodyRecord, CollapsedSideMarker, CollapsedSideRecord, Fault, GeometricError,
    HalfEdgeRecord, IdSource, LoadError, MisfitKind, StableId, TopologyError,
};
use records::{Curve2Record, CurveRecord, RangeRecord, RecordError};
use std::any::Any;
use std::sync::Arc;
use test_bodies::{block, world};

/// The marked bodies whose surfaces all have records.
fn saved_bodies() -> [(&'static str, Body); 5] {
    [
        ("cone", cone()),
        ("spline sphere", spline_sphere()),
        ("sphere", sphere()),
        ("half ball", half_ball()),
        ("dome", dome()),
    ]
}

fn load(record: &BodyRecord) -> Result<Body, LoadError> {
    Body::from_record(record, IdSource::new(), tol())
}

/// The ID of each marked halfedge, where its path starts and ends in (u, v),
/// and its flag.
fn markers(body: &Body) -> Vec<(StableId, [Point2; 2], bool)> {
    let mut all: Vec<_> = marked(body)
        .into_iter()
        .map(|h| {
            let marker = body.halfedges().get(h).unwrap().collapsed_side().unwrap();
            let domain = marker.pcurve().domain();
            let ends = [domain.start(), domain.end()];
            let ends = ends.map(|t| marker.pcurve().evaluate(t).unwrap());
            (body.halfedges().id(h).unwrap(), ends, marker.is_reversed())
        })
        .collect();
    all.sort_by_key(|&(id, ..)| id);
    all
}

/// The saved halfedges with a marker.
fn marked_records(record: &mut BodyRecord) -> Vec<&mut HalfEdgeRecord> {
    let halfedges = record.halfedges.iter_mut();
    halfedges.filter(|h| h.collapsed_side.is_some()).collect()
}

/// That the records are equal, but for the last bits of a line's direction,
/// which `Line::new` normalizes again on loading.
fn assert_same(name: &str, loaded: &BodyRecord, saved: &BodyRecord) {
    let mut loaded = loaded.clone();
    for (edge, before) in loaded.edges.iter_mut().zip(&saved.edges) {
        if let CurveRecord::Line { direction, .. } = &mut edge.curve
            && let CurveRecord::Line { direction: was, .. } = &before.curve
        {
            assert!((*direction - *was).length() < 1e-15, "{name}");
            *direction = *was;
        }
    }
    assert_eq!(&loaded, saved, "{name}");
}

/// That `body` comes back from `record` whole, with its markers.
fn assert_comes_back(name: &str, body: &Body, record: &BodyRecord) {
    let loaded = load(record).unwrap_or_else(|e| panic!("{name}: {e}"));
    assert_eq!(markers(&loaded), markers(body), "{name}");
    assert_same(name, &loaded.record().unwrap(), record);
    assert_eq!(loaded.validate(tol()), Ok(()), "{name}");
    assert_eq!(loaded.validate_geometry(tol()), Ok(()), "{name}");
}

/// Inverts the body and makes it a sheet, since a solid would be refused as
/// inside out (S9).
fn turn(body: &mut Body) {
    body.invert().unwrap();
    body.set_kind(BodyKind::Sheet);
}

#[test]
fn a_spline_sphere_is_a_sound_marked_body() {
    let mut body = spline_sphere();
    assert_eq!(marked(&body).len(), 2);
    assert_eq!(body.validate(tol()), Ok(()));
    assert_eq!(body.validate_geometry(tol()), Ok(()));
    for h in marked(&body) {
        body.remove_collapsed_side(h).unwrap();
    }
    assert_eq!(
        body.validate(tol()).unwrap_err().fault,
        Fault::DegenerateLoop
    );
}

#[test]
fn a_marked_body_survives_saving_and_loading() {
    for (name, mut body) in saved_bodies() {
        for way in ["as built", "inverted", "inverted twice"] {
            let record = body.record().unwrap();
            assert_comes_back(&format!("{name}, {way}"), &body, &record);
            turn(&mut body);
        }
    }
}

#[test]
fn a_record_says_which_way_the_loop_runs_along_the_path() {
    let flags = |body: &Body| -> Vec<bool> {
        let mut record = body.record().unwrap();
        let marked = marked_records(&mut record);
        let flags = marked.iter().map(|h| h.collapsed_side.as_ref());
        flags.map(|marker| marker.unwrap().reversed).collect()
    };
    let mut cone = cone();
    assert_eq!(flags(&cone), [false]);
    cone.invert().unwrap();
    assert_eq!(flags(&cone), [true]);

    let mut both = flags(&spline_sphere());
    both.sort_unstable();
    assert_eq!(both, [false, true]);
}

#[test]
fn a_body_with_no_marker_has_none_in_its_record() {
    let body = block([2.0, 3.0, 5.0], &world(), tol()).unwrap().body;
    let record = body.record().unwrap();
    assert!(record.halfedges.iter().all(|h| h.collapsed_side.is_none()));
    assert!(marked(&load(&record).unwrap()).is_empty());
}

// An analytic sphere has a record since G6 part 2, so a body on one is saved.
#[test]
fn a_body_on_an_analytic_sphere_is_saved_and_comes_back() {
    for (name, body) in sound_bodies() {
        let record = body.record().unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_comes_back(name, &body, &record);
    }
}

/// A p-curve of a type that has no record.
pub struct Unrecorded;

impl Curve2 for Unrecorded {
    fn as_any(&self) -> &dyn Any {
        self
    }

    fn domain(&self) -> ParameterRange {
        ParameterRange::FULL_TURN
    }

    fn evaluate(&self, t: f64) -> Result<Point2, GeometryError> {
        Ok(Point2::new(t, 0.0))
    }

    fn derivatives(&self, _: f64, _: usize) -> Result<Curve2Derivatives, GeometryError> {
        unimplemented!("not needed in this test")
    }

    fn restricted(
        &self,
        _: ParameterRange,
    ) -> Result<Arc<dyn Curve2 + Send + Sync>, GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

#[test]
fn a_path_without_a_record_cannot_be_saved() {
    let mut body = cone();
    let h = marked(&body)[0];
    let marker = CollapsedSideMarker::new(Arc::new(Unrecorded), false);
    body.set_collapsed_side(h, marker).unwrap();
    assert_eq!(body.record(), Err(TopologyError::NoGeometryRecord));
}

/// A path that `Line2::new` refuses, as it does not move.
fn stuck() -> CollapsedSideRecord {
    CollapsedSideRecord {
        pcurve: Curve2Record::Line2 {
            origin: Point2::new(0.0, 0.0),
            velocity: Vector2::new(0.0, 0.0),
            domain: RangeRecord {
                start: 0.0,
                end: 1.0,
            },
        },
        reversed: false,
    }
}

#[test]
fn a_path_its_constructor_refuses_is_refused() {
    let mut record = cone().record().unwrap();
    marked_records(&mut record)[0].collapsed_side = Some(stuck());
    let refused = load(&record).err();
    assert!(
        matches!(refused, Some(LoadError::Geometry(RecordError::Geometry(_)))),
        "{refused:?}"
    );
}

#[test]
fn a_marker_on_a_free_halfedge_is_refused() {
    let mut body = block([2.0, 3.0, 5.0], &world(), tol()).unwrap().body;
    let face = body.faces().iter().next().unwrap().0;
    body.remove_face(face).unwrap();
    let record = body.record().unwrap();
    assert!(load(&record).is_ok());
    let free = |h: &HalfEdgeRecord| h.parent_loop.is_none();
    let k = record.halfedges.iter().position(free).unwrap();
    let id = record.halfedges[k].id;

    // A path that cannot be built is not reached.
    let good = CollapsedSideRecord {
        pcurve: Curve2Record::of(&*path([0.0, 0.0], [1.0, 0.0])).unwrap(),
        reversed: false,
    };
    for marker in [good, stuck()] {
        let mut record = record.clone();
        record.halfedges[k].collapsed_side = Some(marker);
        let ids = IdSource::new();
        let refused = Body::from_record(&record, ids.clone(), tol()).err();
        assert_eq!(refused, Some(LoadError::PcurveWithoutLoop(id)));
        assert_eq!(ids.last(), None);
    }
}

// The marker does not stand in for the halfedge's own p-curve.
#[test]
fn a_marker_does_not_replace_a_missing_pcurve() {
    let mut record = cone().record().unwrap();
    let marked = &mut marked_records(&mut record)[0];
    marked.pcurve = None;
    let id = marked.id;
    assert_eq!(load(&record).err(), Some(LoadError::LoopWithoutPcurve(id)));
}

#[test]
fn a_marker_that_does_not_fit_loads_and_the_geometric_check_refuses_it() {
    let apart = |body: &Body| match body.validate_geometry(tol()) {
        Err(GeometricError::Misfit(found)) => assert_eq!(found.kind, MisfitKind::PcurvesApart),
        other => panic!("{other:?}"),
    };
    for (name, body) in saved_bodies() {
        for k in 0..marked(&body).len() {
            let mut record = body.record().unwrap();
            let marker = &mut marked_records(&mut record)[k].collapsed_side;
            let marker = marker.as_mut().unwrap();
            marker.reversed = !marker.reversed;
            let loaded = load(&record).unwrap();
            assert_eq!(loaded.validate(tol()), Ok(()), "{name} {k}");
            assert_same(name, &loaded.record().unwrap(), &record);
            apart(&loaded);
        }
    }

    let mut flipped = cone();
    let h = marked(&flipped)[0];
    flip(&mut flipped, h);
    apart(&load(&flipped.record().unwrap()).unwrap());
}

#[cfg(feature = "serde")]
mod json {
    use super::*;
    use serde_json::Value;

    fn to_json(body: &Body) -> String {
        serde_json::to_string(&body.record().unwrap()).unwrap()
    }

    /// The marker of the first marked halfedge in `value`.
    fn marker(value: &mut Value) -> &mut serde_json::Map<String, Value> {
        let halfedges = value["halfedges"].as_array_mut().unwrap();
        let marked = halfedges
            .iter_mut()
            .find_map(|h| h.get_mut("collapsed_side"));
        marked.unwrap().as_object_mut().unwrap()
    }

    #[test]
    fn a_marked_body_survives_json() {
        for (name, mut body) in saved_bodies() {
            for way in ["as built", "inverted"] {
                let text = to_json(&body);
                let read: BodyRecord = serde_json::from_str(&text).unwrap();
                assert_eq!(read, body.record().unwrap(), "{name}, {way}");
                assert_comes_back(&format!("{name}, {way}"), &body, &read);
                turn(&mut body);
            }
        }
    }

    // The flag is written when it is `false` too.
    #[test]
    fn a_marker_is_written_as_its_path_and_its_flag() {
        let mut body = cone();
        let h = marked(&body)[0];
        for reversed in [false, true] {
            let path = path([0.0, 0.0], [2.0, 0.0]);
            body.set_collapsed_side(h, CollapsedSideMarker::new(path, reversed))
                .unwrap();
            let expected = format!(
                r#","collapsed_side":{{"pcurve":{{"kind":"Line2","origin":{{"u":0.0,"v":0.0}},"velocity":{{"u":2.0,"v":0.0}},"domain":{{"start":0.0,"end":1.0}}}},"reversed":{reversed}}}}}"#
            );
            let text = to_json(&body);
            assert_eq!(text.matches(&expected).count(), 1, "{text}");
        }
    }

    // The fixtures in `examples/data`, written before there were markers and
    // compared byte for byte in `examples.rs`, hold every other key in place.
    #[test]
    fn json_without_a_marker_has_no_trace_of_one() {
        let mut body = cone();
        let with = to_json(&body);
        let h = marked(&body)[0];
        body.remove_collapsed_side(h).unwrap();
        let without = to_json(&body);
        assert!(!without.contains("collapsed_side"));

        let start = with.find(r#","collapsed_side""#).unwrap();
        let length = with[start..].find(r#""reversed":false}"#).unwrap();
        let end = start + length + r#""reversed":false}"#.len();
        assert_eq!([&with[..start], &with[end..]].concat(), without);

        let read: BodyRecord = serde_json::from_str(&without).unwrap();
        assert_eq!(read, body.record().unwrap());
        assert!(marked(&load(&read).unwrap()).is_empty());
    }

    #[test]
    fn a_marker_needs_both_its_path_and_its_flag() {
        let value: Value = serde_json::from_str(&to_json(&cone())).unwrap();
        assert!(serde_json::from_value::<BodyRecord>(value.clone()).is_ok());
        for key in ["pcurve", "reversed"] {
            let mut missing = value.clone();
            marker(&mut missing).remove(key).unwrap();
            let error = serde_json::from_value::<BodyRecord>(missing).unwrap_err();
            let expected = format!("missing field `{key}`");
            assert!(error.to_string().contains(&expected), "{error}");

            let mut null = value.clone();
            marker(&mut null)[key] = Value::Null;
            assert!(serde_json::from_value::<BodyRecord>(null).is_err(), "{key}");
        }
    }
}
