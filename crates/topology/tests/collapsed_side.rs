//! The collapsed-side marker (P4-18): setting, reading and removing it.

use geometry::{Curve2, Line2, ParameterRange, Point2, Vector2};
use numeric::Tolerance;
use rcad_topology::{
    Body, CollapsedSideMarker, CollapsedSideRecord, Face, HalfEdge, Handle, IdSource, TopologyError,
};
use records::Curve2Record;
use std::sync::Arc;
use test_bodies::{block, cylinder, world};

fn drum() -> Body {
    cylinder(2.0, 3.0, &world(), Tolerance::default())
        .unwrap()
        .body
}

fn path() -> Arc<dyn Curve2 + Send + Sync> {
    let domain = ParameterRange::new(0.0, 1.0).unwrap();
    Arc::new(Line2::new(Point2::new(0.0, 0.0), Vector2::new(1.0, 0.0), domain).unwrap())
}

fn halfedges(body: &Body) -> Vec<Handle<HalfEdge>> {
    body.halfedges().iter().map(|(handle, _)| handle).collect()
}

fn marker(body: &Body, halfedge: Handle<HalfEdge>) -> Option<&CollapsedSideMarker> {
    body.halfedges().get(halfedge).unwrap().collapsed_side()
}

fn is(marker: &CollapsedSideMarker, pcurve: &Arc<dyn Curve2 + Send + Sync>) -> bool {
    std::ptr::addr_eq(marker.pcurve(), &**pcurve)
}

/// Removes the first face it can, and returns a halfedge that became free.
fn open(body: &mut Body) -> Handle<HalfEdge> {
    let faces: Vec<Handle<Face>> = body.faces().iter().map(|(handle, _)| handle).collect();
    faces
        .into_iter()
        .find_map(|face| body.remove_face(face).ok())
        .unwrap()
}

#[test]
fn no_halfedge_starts_with_a_marker() {
    let body = drum();
    for halfedge in halfedges(&body) {
        assert!(marker(&body, halfedge).is_none());
    }
}

#[test]
fn a_marker_is_set_on_one_halfedge_and_read_back() {
    for reversed in [false, true] {
        let mut body = drum();
        let all = halfedges(&body);
        let pcurve = path();
        let made = CollapsedSideMarker::new(pcurve.clone(), reversed);
        assert_eq!(body.set_collapsed_side(all[0], made), Ok(()));
        let read = marker(&body, all[0]).unwrap();
        assert!(is(read, &pcurve));
        assert_eq!(read.is_reversed(), reversed);
        for &other in &all[1..] {
            assert!(marker(&body, other).is_none());
        }
    }
}

#[test]
fn setting_again_replaces_the_marker() {
    let mut body = drum();
    let halfedge = halfedges(&body)[0];
    let second = path();
    body.set_collapsed_side(halfedge, CollapsedSideMarker::new(path(), false))
        .unwrap();
    body.set_collapsed_side(halfedge, CollapsedSideMarker::new(second.clone(), true))
        .unwrap();
    let read = marker(&body, halfedge).unwrap();
    assert!(is(read, &second));
    assert!(read.is_reversed());
}

#[test]
fn removing_returns_the_marker_once() {
    let mut body = drum();
    let halfedge = halfedges(&body)[0];
    let pcurve = path();
    body.set_collapsed_side(halfedge, CollapsedSideMarker::new(pcurve.clone(), true))
        .unwrap();
    let removed = body.remove_collapsed_side(halfedge).unwrap().unwrap();
    assert!(is(&removed, &pcurve));
    assert!(removed.is_reversed());
    assert!(marker(&body, halfedge).is_none());
    assert!(body.remove_collapsed_side(halfedge).unwrap().is_none());
}

#[test]
fn a_marker_changes_no_count_and_no_structure_check() {
    let mut body = drum();
    let halfedge = halfedges(&body)[0];
    let counts = |b: &Body| {
        [
            b.vertices().len(),
            b.halfedges().len(),
            b.edges().len(),
            b.loops().len(),
            b.faces().len(),
        ]
    };
    let before = counts(&body);
    body.set_collapsed_side(halfedge, CollapsedSideMarker::new(path(), false))
        .unwrap();
    assert_eq!(counts(&body), before);
    assert_eq!(body.validate(Tolerance::default()), Ok(()));
}

#[test]
fn a_stale_handle_is_refused() {
    let donor = block([1.0, 1.0, 1.0], &world(), Tolerance::default())
        .unwrap()
        .body;
    let stale = halfedges(&donor)[0];
    let mut body = Body::new(IdSource::new());
    let made = CollapsedSideMarker::new(path(), false);
    assert_eq!(
        body.set_collapsed_side(stale, made),
        Err(TopologyError::StaleHandle)
    );
    assert_eq!(
        body.remove_collapsed_side(stale).unwrap_err(),
        TopologyError::StaleHandle
    );
}

#[test]
fn a_free_halfedge_takes_no_marker() {
    let mut body = drum();
    let free = open(&mut body);
    let made = CollapsedSideMarker::new(path(), false);
    assert_eq!(
        body.set_collapsed_side(free, made),
        Err(TopologyError::FreeHalfEdge)
    );
    assert!(marker(&body, free).is_none());
    assert!(body.remove_collapsed_side(free).unwrap().is_none());
}

#[test]
fn a_copied_body_keeps_the_marker() {
    let mut source = drum();
    let halfedge = halfedges(&source)[0];
    let pcurve = path();
    source
        .set_collapsed_side(halfedge, CollapsedSideMarker::new(pcurve.clone(), true))
        .unwrap();
    let mut target = Body::new(IdSource::new());
    target.copy_from_with_new_ids(&source).unwrap();
    let copied: Vec<_> = halfedges(&target)
        .into_iter()
        .filter_map(|h| marker(&target, h))
        .collect();
    assert_eq!(copied.len(), 1);
    assert!(is(copied[0], &pcurve));
    assert!(copied[0].is_reversed());
}

#[test]
fn a_marked_body_is_saved_with_its_marker() {
    let mut body = drum();
    let unmarked = body.record().unwrap();
    let halfedge = halfedges(&body)[0];
    body.set_collapsed_side(halfedge, CollapsedSideMarker::new(path(), false))
        .unwrap();
    let id = body.halfedges().id(halfedge).unwrap();
    let mut expected = unmarked.clone();
    let saved = expected.halfedges.iter_mut().find(|h| h.id == id).unwrap();
    saved.collapsed_side = Some(CollapsedSideRecord {
        pcurve: Curve2Record::of(&*path()).unwrap(),
        reversed: false,
    });
    assert_eq!(body.record(), Ok(expected));
    body.remove_collapsed_side(halfedge).unwrap();
    assert_eq!(body.record(), Ok(unmarked));
}
