//! Parent records in JSON, P5-6a. Without parents the JSON is what it was
//! before, byte for byte; with them it round-trips; a file from before has no
//! `parents` key and loads with none.

#![cfg(feature = "serde")]

use numeric::Tolerance;
use test_bodies::{block, world};
use topology::{Body, BodyRecord, Entity, IdSource, StableId};

fn tol() -> Tolerance {
    Tolerance::default()
}

fn sample() -> Body {
    block([2.0, 3.0, 5.0], &world(), tol()).unwrap().body
}

fn json(body: &Body) -> String {
    serde_json::to_string_pretty(&body.record().unwrap()).unwrap()
}

#[test]
fn json_without_parents_has_no_parents_key() {
    assert!(!json(&sample()).contains("parents"));
}

#[test]
fn json_with_parents_round_trips() {
    let mut body = sample();
    let vertex = Entity::Vertex(body.vertices().iter().next().unwrap().0);
    let parents = [StableId::new(1000).unwrap(), StableId::new(1001).unwrap()];
    body.set_parents(vertex, &parents).unwrap();

    let text = json(&body);
    assert!(text.contains("parents"));
    let record: BodyRecord = serde_json::from_str(&text).unwrap();
    assert_eq!(record, body.record().unwrap());
    let loaded = Body::from_record(&record, IdSource::new(), tol()).unwrap();
    assert_eq!(json(&loaded), text);
}

#[test]
fn a_file_from_before_parents_loads_with_none() {
    let text = json(&sample());
    let record: BodyRecord = serde_json::from_str(&text).unwrap();
    assert!(record.parents.is_empty());
    let loaded = Body::from_record(&record, IdSource::new(), tol()).unwrap();
    assert_eq!(json(&loaded), text);
}
