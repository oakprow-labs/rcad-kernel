//! Parent records in JSON, P5-6a. Without parents the JSON is what it was
//! before, byte for byte; with them it round-trips; a file from before has no
//! `parents` key and loads with none.

#![cfg(feature = "serde")]

use numeric::Tolerance;
use rcad_topology::{Body, BodyRecord, Entity, IdSource, StableId};
use test_bodies::{block, world};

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

/// The pretty JSON of the sample, with the `parents` value replaced or removed.
fn with_parents_key(parents: Option<serde_json::Value>) -> String {
    let mut value = serde_json::to_value(sample().record().unwrap()).unwrap();
    if let Some(parents) = parents {
        value
            .as_object_mut()
            .unwrap()
            .insert("parents".to_owned(), parents);
    }
    value.to_string()
}

fn load(text: &str) -> Body {
    let record: BodyRecord = serde_json::from_str(text).unwrap();
    Body::from_record(&record, IdSource::new(), tol()).unwrap()
}

fn first_vertex(body: &Body) -> (Entity, StableId) {
    let handle = body.vertices().iter().next().unwrap().0;
    (Entity::Vertex(handle), body.vertices().id(handle).unwrap())
}

#[test]
fn parents_are_one_list_at_the_end_of_the_body_and_nothing_else_changes() {
    let mut body = sample();
    let (vertex, own) = first_vertex(&body);
    let parents = [StableId::new(1000).unwrap(), StableId::new(1001).unwrap()];
    let before = json(&body);
    body.set_parents(vertex, &parents).unwrap();

    let expected = format!(
        ",\n  \"parents\": [\n    {{\n      \"id\": {},\n      \"parents\": [\n        1000,\n        1001\n      ]\n    }}\n  ]\n}}",
        serde_json::to_string(&own).unwrap()
    );
    let start = before.strip_suffix("\n}").unwrap();
    assert_eq!(json(&body), format!("{start}{expected}"));
}

#[test]
fn clearing_the_parents_gives_back_the_same_bytes() {
    let mut body = sample();
    let (vertex, _) = first_vertex(&body);
    let before = json(&body);
    body.set_parents(vertex, &[StableId::new(1000).unwrap()])
        .unwrap();
    body.set_parents(vertex, &[]).unwrap();
    assert_eq!(json(&body), before);
}

#[test]
fn a_parent_named_twice_is_kept_and_the_order_is_the_files() {
    let (_, own) = first_vertex(&sample());
    let text = with_parents_key(Some(serde_json::json!([
        { "id": own, "parents": [1002, 1002, 1000, 1002, 1001] }
    ])));
    let loaded = load(&text);
    let (vertex, _) = first_vertex(&loaded);
    let kept: Vec<_> = [1002, 1002, 1000, 1002, 1001]
        .into_iter()
        .map(|n| StableId::new(n).unwrap())
        .collect();
    assert_eq!(loaded.parents(vertex), Ok(&kept[..]));
    loaded.validate(tol()).unwrap();
    assert_eq!(
        serde_json::to_value(loaded.record().unwrap()).unwrap(),
        serde_json::from_str::<serde_json::Value>(&text).unwrap()
    );
}

#[test]
fn there_is_no_limit_on_the_number_of_parents() {
    let mut body = sample();
    let (vertex, _) = first_vertex(&body);
    let many: Vec<_> = (1000..11_000).map(|n| StableId::new(n).unwrap()).collect();
    body.set_parents(vertex, &many).unwrap();
    let loaded = load(&json(&body));
    let (vertex, _) = first_vertex(&loaded);
    assert_eq!(loaded.parents(vertex), Ok(&many[..]));
    loaded.validate(tol()).unwrap();
}

#[test]
fn an_empty_list_in_a_file_is_accepted_and_not_written_back() {
    let (_, own) = first_vertex(&sample());
    for parents in [
        serde_json::json!([]),
        serde_json::json!([{ "id": own, "parents": [] }]),
    ] {
        let loaded = load(&with_parents_key(Some(parents)));
        assert_eq!(json(&loaded), json(&sample()));
    }
}
