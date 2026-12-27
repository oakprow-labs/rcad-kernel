//! The save and load round trip (docs/plan.md P5-31), for the end-to-end
//! tests of phase 5: call [`round_trip`] on every result.
//!
//! "Saved" is the JSON of a `BodyRecord`. The loaded body must pass
//! `validate()` and the geometric check, and be the same body as the original
//! by the rule of `test_bodies::same`, with its volume and area.

use geometry::{Frame, Point3, Vector3};
use numeric::Tolerance;
use test_bodies::same::{
    close, compare, compare_edges, compare_faces, compare_halfedges, compare_measures,
    compare_shapes, compare_vertices,
};
use test_bodies::{BlindHole, block, block_with_blind_hole, cylinder, half_cylinder};
use topology::{Body, BodyKind, BodyRecord, Entity, Face, Handle, IdSource};

/// Saves `body`, loads it back and checks that nothing was lost. Panics with
/// the first difference. Returns the loaded body.
pub fn round_trip(body: &Body, tolerance: Tolerance) -> Body {
    let loaded = round_trip_unmeasured(body, tolerance);
    if let Err(difference) = compare_measures(body, &loaded) {
        panic!("the round trip failed: {difference}");
    }
    loaded
}

/// [`round_trip`] without the volume and area, for bodies that the independent
/// measure takes too long on.
pub fn round_trip_unmeasured(body: &Body, tolerance: Tolerance) -> Body {
    let saved = serde_json::to_string(&body.record().expect("the body can be saved"))
        .expect("a record can be written");
    let record: BodyRecord = serde_json::from_str(&saved).expect("a saved body can be read");
    let loaded = Body::from_record(&record, IdSource::new(), tolerance).expect("it loads");
    loaded
        .validate(tolerance)
        .expect("the loaded body is valid");
    loaded
        .validate_geometry(tolerance)
        .expect("the loaded geometry fits");
    if let Err(difference) = compare_shapes(body, &loaded, tolerance) {
        panic!("the round trip failed: {difference}");
    }
    loaded
}

fn tolerance() -> Tolerance {
    Tolerance::default()
}

fn tilted() -> Frame {
    Frame::new(
        Point3::new(1e3, -30.0, 12.5),
        Vector3::new(1.0, 2.0, 3.0),
        Vector3::new(3.0, 0.0, -1.0),
        tolerance(),
    )
    .expect("a frame")
}

fn sized_block(x: f64) -> Body {
    block([x, 20.0, 30.0], &test_bodies::world(), tolerance())
        .expect("a block")
        .body
}

fn sized_cylinder(radius: f64) -> Body {
    cylinder(radius, 9.0, &test_bodies::world(), tolerance())
        .expect("a cylinder")
        .body
}

fn first_vertex(body: &Body) -> Handle<topology::Vertex> {
    body.vertices().iter().next().expect("a vertex").0
}

fn first_edge(body: &Body) -> Handle<topology::Edge> {
    body.edges().iter().next().expect("an edge").0
}

fn first_face(body: &Body) -> Handle<Face> {
    body.faces().iter().next().expect("a face").0
}

#[test]
fn every_test_body_survives_the_round_trip() {
    let hole = BlindHole {
        centre: [5.0, 6.0],
        radius: 2.0,
        depth: 4.0,
    };
    for frame in [test_bodies::world(), tilted()] {
        let t = tolerance();
        let bodies = [
            block([10.0, 20.0, 30.0], &frame, t).unwrap(),
            cylinder(4.0, 9.0, &frame, t).unwrap(),
            half_cylinder(4.0, 9.0, &frame, t).unwrap(),
            block_with_blind_hole([10.0, 12.0, 8.0], hole, &frame, t).unwrap(),
        ];
        for test in bodies {
            let loaded = round_trip(&test.body, t);
            assert_eq!(loaded.vertices().len(), test.facts.vertices);
            assert_eq!(loaded.edges().len(), test.facts.edges);
            assert_eq!(loaded.faces().len(), test.facts.faces);
            assert_eq!(loaded.loops().len(), test.facts.loops);
        }
    }
}

#[test]
fn tolerances_and_parents_survive_the_round_trip() {
    let mut body = sized_block(10.0);
    let (vertex, edge, face) = (first_vertex(&body), first_edge(&body), first_face(&body));
    let parent = body.faces().id(face).unwrap();
    body.set_vertex_tolerance(vertex, Some(2e-6)).unwrap();
    body.set_edge_tolerance(edge, Some(2e-6)).unwrap();
    body.set_parents(Entity::Edge(edge), &[parent]).unwrap();
    let loaded = round_trip(&body, tolerance());
    assert_eq!(compare(&body, &loaded, tolerance()), Ok(()));
}

#[test]
fn each_lost_property_is_reported() {
    let original = sized_block(10.0);
    let differs = |change: &dyn Fn(&mut Body), what: &str| {
        let mut other = sized_block(10.0);
        change(&mut other);
        let difference = compare(&original, &other, tolerance()).unwrap_err();
        assert!(difference.contains(what), "{what}: {difference}");
    };
    differs(&|b| b.set_kind(BodyKind::Sheet), "body kind");
    differs(
        &|b| b.set_vertex_tolerance(first_vertex(b), Some(2e-6)).unwrap(),
        "tolerance of vertex",
    );
    differs(
        &|b| b.set_edge_tolerance(first_edge(b), Some(2e-6)).unwrap(),
        "tolerance of edge",
    );
    differs(
        &|b| {
            let face = first_face(b);
            let parent = b.faces().id(face).unwrap();
            b.set_parents(Entity::Face(face), &[parent]).unwrap();
        },
        "parents of a face",
    );
    differs(
        &|b| b.set_face_sense(first_face(b), false).unwrap(),
        "sense of face",
    );
    differs(
        &|b| {
            b.renew_id(Entity::Vertex(first_vertex(b))).unwrap();
        },
        "is missing",
    );
    let difference = compare(&original, &sized_cylinder(4.0), tolerance()).unwrap_err();
    assert!(difference.contains("vertex count"), "{difference}");
}

#[test]
fn moved_geometry_is_reported_by_each_sampled_check() {
    let (a, b) = (sized_cylinder(4.0), sized_cylinder(4.5));
    let t = tolerance();
    for (result, what) in [
        (compare_vertices(&a, &b, t), "position of vertex"),
        (compare_halfedges(&a, &b, t), "p-curve of halfedge"),
        (compare_edges(&a, &b, t), "curve of edge"),
        (compare_faces(&a, &b, t), "surface of face"),
        (compare_measures(&a, &b), "area"),
    ] {
        let difference = result.unwrap_err();
        assert!(difference.contains(what), "{what}: {difference}");
    }
}

#[test]
fn points_a_tolerance_apart_differ() {
    let t = Tolerance::new(1.0 / 131_072.0, 1e-11).unwrap();
    let from = Point3::new(1.0, 0.0, 0.0);
    let at = |gap: f64| Point3::new(1.0 + gap, 0.0, 0.0);
    assert!(close(from, at(t.linear() / 2.0), t));
    assert!(!close(from, at(t.linear()), t));
    assert!(!close(from, at(t.linear() * 2.0), t));
}
