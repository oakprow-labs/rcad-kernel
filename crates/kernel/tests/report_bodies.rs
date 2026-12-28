//! The checker on real bodies: a box, loaded from `topology`'s fixture.

use geometry::{Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Vector2, Vector3};
use numeric::Tolerance;
use rcad_kernel::{EntityRef, Entry, Inventory, Kind, Report, ReportError};
use std::collections::BTreeSet;
use std::sync::Arc;
use topology::{Body, BodyRecord, Corner, EdgeGeometry, IdSource, StableId};

const BOX: &str = include_str!("../../topology/examples/data/box.json");

fn load_box() -> Body {
    let record: BodyRecord = serde_json::from_str(BOX).unwrap();
    Body::from_record(&record, IdSource::new(), Tolerance::default()).unwrap()
}

fn ids<T>(entities: &topology::Entities<T>) -> Vec<StableId> {
    let mut ids: Vec<_> = entities
        .iter()
        .map(|(handle, _)| entities.id(handle).unwrap())
        .collect();
    ids.sort();
    ids
}

fn all_kept(body: &Body) -> Report<()> {
    let mut report = Report::new();
    for entity in Inventory::of(body).iter() {
        report.set(entity, Entry::Kept);
    }
    report
}

#[test]
fn inventory_of_a_body() {
    let body = load_box();
    let inventory = Inventory::of(&body);
    assert_eq!(inventory.count(Kind::Vertex), 8);
    assert_eq!(inventory.count(Kind::Edge), 12);
    assert_eq!(inventory.count(Kind::Face), 6);
    // Not the shells, loops and halfedges.
    assert_eq!(inventory.iter().count(), 26);
    for id in ids(body.vertices()) {
        assert!(inventory.contains(EntityRef::vertex(id)));
        assert!(!inventory.contains(EntityRef::edge(id)));
    }
    for id in ids(body.edges()) {
        assert!(inventory.contains(EntityRef::edge(id)));
    }
    for id in ids(body.faces()) {
        assert!(inventory.contains(EntityRef::face(id)));
    }
}

/// Every entity of `body` by ID, as the body itself lists them.
fn live(body: &Body) -> BTreeSet<EntityRef> {
    let vertices = ids(body.vertices()).into_iter().map(EntityRef::vertex);
    let edges = ids(body.edges()).into_iter().map(EntityRef::edge);
    let faces = ids(body.faces()).into_iter().map(EntityRef::face);
    vertices.chain(edges).chain(faces).collect()
}

/// After the Euler operators remove a vertex, an edge and a face, and make new
/// ones in the freed slots, the inventory lists the live entities only.
#[test]
fn inventory_of_a_body_with_removed_entities() {
    let tolerance = Tolerance::default();
    let x = Vector3::new(1.0, 0.0, 0.0);
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        x,
        tolerance,
    );
    let domain = ParameterRange::new(-2.0, 2.0).unwrap();
    let plane = Arc::new(Plane::new(frame.unwrap(), domain, domain, tolerance).unwrap());
    let span = ParameterRange::new(0.0, 1.0).unwrap();
    let line = Line::new(Point3::new(0.0, 0.0, 0.0), x, span, tolerance).unwrap();
    let pcurve = Arc::new(Line2::new(Point2::new(0.0, 0.0), Vector2::new(1.0, 0.0), span).unwrap());
    let edge = EdgeGeometry {
        curve: Arc::new(line),
        along: pcurve.clone(),
        against: pcurve,
    };

    let mut body = Body::new(IdSource::new());
    let kept = body
        .make_vertex_face_shell(Point3::new(0.0, 0.0, 0.0), plane.clone())
        .unwrap();
    let gone = body
        .make_vertex_face_shell(Point3::new(0.0, 1.0, 0.0), plane.clone())
        .unwrap();
    let out = body
        .make_edge_vertex(Corner::LoneVertex(kept), Point3::new(1.0, 0.0, 0.0), edge)
        .unwrap();
    let before = live(&body);
    assert_eq!(Inventory::of(&body).iter().collect::<BTreeSet<_>>(), before);
    assert_eq!(before.len(), 6);

    body.kill_vertex_face_shell(gone).unwrap();
    body.kill_edge_vertex(out).unwrap();
    let after = live(&body);
    let inventory = Inventory::of(&body);
    assert_eq!(inventory.iter().collect::<BTreeSet<_>>(), after);
    assert_eq!(inventory.count(Kind::Vertex), ids(body.vertices()).len());
    assert_eq!(inventory.count(Kind::Edge), ids(body.edges()).len());
    assert_eq!(inventory.count(Kind::Face), ids(body.faces()).len());
    assert_eq!(
        (inventory.count(Kind::Vertex), inventory.count(Kind::Edge)),
        (1, 0)
    );
    assert_eq!(inventory.count(Kind::Face), 1);
    let removed: Vec<_> = before.difference(&after).copied().collect();
    assert_eq!(removed.len(), 4);
    for entity in &removed {
        assert!(!inventory.contains(*entity));
    }

    // New entities take the freed slots with new IDs.
    body.make_vertex_face_shell(Point3::new(0.0, 1.0, 0.0), plane)
        .unwrap();
    let again = live(&body);
    let inventory = Inventory::of(&body);
    assert_eq!(inventory.iter().collect::<BTreeSet<_>>(), again);
    assert_eq!(inventory.iter().count(), 4);
    for entity in &removed {
        assert!(!inventory.contains(*entity));
    }
}

#[test]
fn a_body_kept_whole_passes() {
    let operand = load_box();
    let result = load_box();
    let mut report = all_kept(&operand);
    assert_eq!(
        report.check(&[Inventory::of(&operand)], &Inventory::of(&result), 0),
        Ok(())
    );
    let face = EntityRef::face(ids(operand.faces())[0]);
    report.set(face, Entry::Moved);
    assert_eq!(
        report.check(&[Inventory::of(&operand)], &Inventory::of(&result), 0),
        Ok(())
    );
}

#[test]
fn a_missing_entry_names_the_first_vertex() {
    let operand = load_box();
    let result = load_box();
    let first = EntityRef::vertex(ids(operand.vertices())[0]);
    let mut report: Report<()> = Report::new();
    for (entity, entry) in all_kept(&operand).entries() {
        if entity != first {
            report.set(entity, entry.clone());
        }
    }
    assert_eq!(
        report.check(&[Inventory::of(&operand)], &Inventory::of(&result), 0),
        Err(ReportError::MissingEntry { entity: first })
    );
    let mut report = all_kept(&operand);
    let stranger = EntityRef::face(StableId::new(9999).unwrap());
    report.mark_removed(stranger);
    assert_eq!(
        report.check(&[Inventory::of(&operand)], &Inventory::of(&result), 0),
        Err(ReportError::RemovedNotOperand { entity: stranger })
    );
}

#[test]
fn two_operands_with_the_same_ids() {
    let one = load_box();
    let two = load_box();
    let result = load_box();
    let report = all_kept(&one);
    let first = EntityRef::vertex(ids(one.vertices())[0]);
    assert_eq!(
        report.check(
            &[Inventory::of(&one), Inventory::of(&two)],
            &Inventory::of(&result),
            0
        ),
        Err(ReportError::SharedOperandId { entity: first })
    );
    let empty = Body::new(IdSource::new());
    assert_eq!(
        report.check(
            &[Inventory::of(&one), Inventory::of(&empty)],
            &Inventory::of(&result),
            0
        ),
        Ok(())
    );
}
