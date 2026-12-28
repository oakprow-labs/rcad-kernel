//! Keeps the examples under `examples/` and their JSON fixtures in
//! `examples/data/` working.
//!
//! The examples and these tests build bodies with the same code, included
//! from `examples/shared/`, so the fixtures cannot drift from what the
//! examples write.

#![cfg(feature = "serde")]

#[path = "../examples/shared/bodies.rs"]
mod bodies;
#[path = "../examples/shared/json.rs"]
mod json;
#[path = "../examples/shared/split.rs"]
mod split;

use numeric::Tolerance;
use rcad_topology::{Body, BodyKind, BodyRecord, IdSource, LoadError, StableId};
use std::collections::BTreeSet;
use std::path::PathBuf;

fn tolerance() -> Tolerance {
    Tolerance::default()
}

fn data() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("examples/data")
}

fn fixture(name: &str) -> String {
    let path = data().join(format!("{name}.json"));
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

fn load(text: &str) -> Result<Body, LoadError> {
    let record: BodyRecord = serde_json::from_str(text).unwrap();
    Body::from_record(&record, IdSource::new(), tolerance())
}

/// The name of the fixture `modify` writes.
const SPLIT: &str = "square_sheet_split";

/// The fixtures of the two-sided square, from before the sheet had one side.
const TWO_SIDED_SPLIT: &str = "two_sided_square_split";

/// Every fixture, with the vertex, edge and face counts it must have.
const COUNTS: [(&str, usize, usize, usize); 6] = [
    ("square_sheet", 4, 4, 1),
    ("box", 8, 12, 6),
    ("cylinder", 2, 3, 3),
    (SPLIT, 4, 5, 2),
    ("two_sided_square", 4, 4, 2),
    (TWO_SIDED_SPLIT, 4, 5, 3),
];

fn counts(body: &Body) -> (usize, usize, usize) {
    (
        body.vertices().len(),
        body.edges().len(),
        body.faces().len(),
    )
}

// A fixture added without a line in COUNTS would go untested.
#[test]
fn every_fixture_is_listed() {
    let found: BTreeSet<String> = std::fs::read_dir(data())
        .unwrap()
        .map(|entry| entry.unwrap().file_name().into_string().unwrap())
        .collect();
    let listed: BTreeSet<String> = COUNTS
        .iter()
        .map(|(name, ..)| format!("{name}.json"))
        .collect();
    assert_eq!(found, listed);
}

// The builders are exactly the bodies `make_bodies` writes.
#[test]
fn every_built_body_is_listed() {
    let built: BTreeSet<&str> = bodies::ALL
        .iter()
        .chain(&bodies::TWO_SIDED)
        .map(|(name, _)| *name)
        .collect();
    let listed: BTreeSet<&str> = COUNTS
        .iter()
        .map(|(name, ..)| *name)
        .filter(|&name| name != SPLIT && name != TWO_SIDED_SPLIT)
        .collect();
    assert_eq!(built, listed);
}

#[test]
fn every_fixture_loads_validates_and_has_its_counts() {
    for (name, vertices, edges, faces) in COUNTS {
        let body = load(&fixture(name)).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(body.validate(tolerance()), Ok(()), "{name}");
        assert_eq!(counts(&body), (vertices, edges, faces), "{name}");
        assert_eq!(body.halfedges().len(), 2 * edges, "{name}");
        assert_eq!(body.shells().len(), 1, "{name}");
    }
}

// Exact for these fixtures, whose lines and frames run along an axis, or for
// the split sheet's diagonal at 45 degrees: those directions come back bit for
// bit. Loading rebuilds each `Line` and `Frame` through its
// constructor, which normalizes, and for a general direction that can move
// the last bit of a `Line`'s direction or a frame's `z_axis` and `x_axis`,
// on every reload rather than once. A fixture on such geometry would need
// these comparisons made within tolerance.
#[test]
fn every_fixture_saves_back_to_the_same_json() {
    for (name, ..) in COUNTS {
        let text = fixture(name);
        let body = load(&text).unwrap();
        assert_eq!(json::to_json(&body).unwrap(), text, "{name}");
    }
}

// The golden test: the code in the examples writes the checked-in fixtures
// byte for byte.
#[test]
fn building_each_body_gives_its_fixture() {
    for (name, build) in bodies::ALL.into_iter().chain(bodies::TWO_SIDED) {
        let body = build().unwrap();
        assert_eq!(body.validate(tolerance()), Ok(()), "{name}");
        assert_eq!(json::to_json(&body).unwrap(), fixture(name), "{name}");
    }
}

#[test]
fn the_sheet_has_one_face_and_four_free_halfedges() {
    let body = load(&fixture("square_sheet")).unwrap();
    assert_eq!(body.kind(), BodyKind::Sheet);
    let free = body
        .halfedges()
        .iter()
        .filter(|(_, h)| h.parent_loop().is_none())
        .count();
    assert_eq!(free, 4);
}

#[test]
fn splitting_the_sheet_adds_one_edge_and_one_face() {
    let mut body = load(&fixture("square_sheet")).unwrap();
    assert_eq!(counts(&body), (4, 4, 1));
    split::split_a_square_face(&mut body, tolerance()).unwrap();
    assert_eq!(counts(&body), (4, 5, 2));
    assert_eq!(body.validate(tolerance()), Ok(()));
}

#[test]
fn splitting_the_sheet_fixture_gives_the_split_fixture() {
    let mut body = load(&fixture("square_sheet")).unwrap();
    split::split_a_square_face(&mut body, tolerance()).unwrap();
    assert_eq!(json::to_json(&body).unwrap(), fixture(SPLIT));
}

#[test]
fn splitting_the_two_sided_square_adds_one_edge_and_one_face() {
    let mut body = load(&fixture("two_sided_square")).unwrap();
    assert_eq!(counts(&body), (4, 4, 2));
    split::split_a_square_face(&mut body, tolerance()).unwrap();
    assert_eq!(counts(&body), (4, 5, 3));
    assert_eq!(body.validate(tolerance()), Ok(()));
    assert_eq!(json::to_json(&body).unwrap(), fixture(TWO_SIDED_SPLIT));
}

#[test]
fn the_two_sided_square_is_the_sheet_and_its_back_face() {
    let sheet = bodies::square_sheet().unwrap();
    let two = bodies::two_sided_square().unwrap();
    assert_eq!(two.kind(), BodyKind::Solid);
    assert_eq!(sheet.faces().len() + 1, two.faces().len());
}

// Each face of the box is a square on a plane, so `modify` works on it too.
#[test]
fn splitting_a_box_face_keeps_the_box_valid() {
    let mut body = load(&fixture("box")).unwrap();
    split::split_a_square_face(&mut body, tolerance()).unwrap();
    assert_eq!(counts(&body), (8, 13, 7));
    assert_eq!(body.validate(tolerance()), Ok(()));
}

// The cylinder has no square face on a plane: the split is refused, and the
// body is left as it was.
#[test]
fn splitting_the_cylinder_is_refused() {
    let text = fixture("cylinder");
    let mut body = load(&text).unwrap();
    assert!(split::split_a_square_face(&mut body, tolerance()).is_err());
    assert_eq!(json::to_json(&body).unwrap(), text);
}

/// The two-sided fixture as JSON values, to edit.
fn sheet_value() -> serde_json::Value {
    serde_json::from_str(&fixture("two_sided_square")).unwrap()
}

fn load_value(value: serde_json::Value) -> Result<Body, LoadError> {
    let record: BodyRecord = serde_json::from_value(value).unwrap();
    Body::from_record(&record, IdSource::new(), tolerance())
}

// A twin ID that names no halfedge is refused as unknown, naming the ID.
#[test]
fn a_fixture_with_a_dangling_twin_is_refused() {
    let mut value = sheet_value();
    value["halfedges"][0]["twin"] = serde_json::json!(999);
    let missing: StableId = serde_json::from_str("999").unwrap();
    assert_eq!(load_value(value).err(), Some(LoadError::UnknownId(missing)));
}

// A twin ID that names a halfedge, but the wrong one, links up and then fails
// validation.
#[test]
fn a_fixture_with_a_wrong_twin_is_refused() {
    let mut value = sheet_value();
    let own = value["halfedges"][0]["id"].clone();
    value["halfedges"][0]["twin"] = own;
    assert!(matches!(load_value(value), Err(LoadError::Invalid(_))));
}

// Two entities with one ID are refused before anything is linked.
#[test]
fn a_fixture_with_a_duplicate_id_is_refused() {
    let mut value = sheet_value();
    let first = value["vertices"][0]["id"].clone();
    value["vertices"][1]["id"] = first.clone();
    let id: StableId = serde_json::from_value(first).unwrap();
    assert_eq!(load_value(value).err(), Some(LoadError::DuplicateId(id)));
}
