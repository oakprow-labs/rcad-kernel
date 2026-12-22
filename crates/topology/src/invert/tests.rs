//! Inline tests for `Body::invert` (task S1): the bodies here have a link that
//! points at nothing, and no public call can make one (`from_record` refuses
//! them, because it runs `validate_structure`). They reach the `pub(crate)`
//! fields instead. Behaviour on sound bodies is in `tests/invert*.rs`.
//!
//! Written before the implementation, against a stub: the error, the cases
//! that are not errors, and that a failure changes nothing.

use crate::entities::HalfEdgeSide;
use crate::euler::tests::{plane, segment};
use crate::{
    Body, CollapsedSideMarker, Corner, Entities, HalfEdge, Handle, IdSource, TopologyError,
};
use geometry::Point3;
use numeric::Tolerance;

const A: Point3 = Point3::new(0.0, 0.0, 0.0);
const B: Point3 = Point3::new(1.0, 0.0, 0.0);

/// A face with one edge: two halfedges, one edge, two vertices, one loop of
/// two halfedges. Returns the halfedge from A to B.
fn one_edge() -> (Body, Handle<HalfEdge>) {
    let mut body = Body::new(IdSource::new());
    let outer = body.make_vertex_face_shell(A, plane()).unwrap();
    let made = body
        .make_edge_vertex(Corner::LoneVertex(outer), B, segment())
        .unwrap();
    (body, made)
}

/// Two edges in a row (a path, so one loop of four halfedges): three
/// vertices, four halfedges, two edges. Returns the halfedge from A to B.
fn path() -> (Body, Handle<HalfEdge>) {
    let (mut body, made) = one_edge();
    let back = body.halfedges.get(made).unwrap().twin;
    let c = Point3::new(2.0, 0.0, 0.0);
    body.make_edge_vertex(Corner::Before(back), c, segment())
        .unwrap();
    (body, made)
}

/// Every link and value of every entity, as text, for comparing before and
/// after: field by field, so a changed origin, `next`, `prev`, edge halfedge,
/// outgoing halfedge, sense or position shows.
fn snapshot(body: &Body) -> Vec<String> {
    let mut all = Vec::new();
    for (h, v) in body.vertices.iter() {
        all.push(format!("V {h:?} {:?} {:?}", v.position, v.outgoing));
    }
    for (h, e) in body.halfedges.iter() {
        let links = (e.origin, e.twin, e.next, e.prev, e.edge);
        all.push(format!("H {h:?} {links:?} {:?}", e.parent_loop()));
    }
    for (h, e) in body.edges.iter() {
        all.push(format!("E {h:?} {:?}", e.halfedge));
    }
    for (h, l) in body.loops.iter() {
        all.push(format!("L {h:?} {:?} {:?}", l.face, l.boundary));
    }
    for (h, f) in body.faces.iter() {
        let links = (f.shell, f.outer, &f.inner);
        all.push(format!("F {h:?} {links:?} {}", f.same_sense));
    }
    for (h, s) in body.shells.iter() {
        all.push(format!("S {h:?} {:?}", s.faces));
    }
    all
}

/// A handle that refers to nothing: the slot the next insert would use.
fn ghost<T>(entities: &Entities<T>) -> Handle<T> {
    let ghost = entities.next_handle().unwrap();
    assert_eq!(entities.get(ghost).err(), Some(TopologyError::StaleHandle));
    ghost
}

/// The three places `invert` reads a link that can dangle, in its read order.
const TWIN: u8 = 1;
const OUTGOING: u8 = 2;
const EDGE: u8 = 4;

/// The last halfedge, in iteration order, that every place in `places` refers
/// to: with `OUTGOING` it is some vertex's outgoing halfedge, with `EDGE` it is
/// some edge's own halfedge (a twin is always referred to by its twin).
fn victim(body: &Body, places: u8) -> Option<Handle<HalfEdge>> {
    let refers = |h: Handle<HalfEdge>, he: &HalfEdge| {
        (places & OUTGOING == 0 || body.vertices.get(he.origin).unwrap().outgoing == Some(h))
            && (places & EDGE == 0 || body.edges.get(he.edge).unwrap().halfedge == h)
    };
    let mut found = None;
    for (h, he) in body.halfedges.iter() {
        if refers(h, he) {
            found = Some(h);
        }
    }
    found
}

/// Removes halfedge `gone` from the body and leaves dangling exactly the
/// places in `places` (a bit set of `TWIN`, `OUTGOING`, `EDGE`) that referred
/// to it. A place not in the set is pointed at a live halfedge instead (its
/// twin, which is still there), so that it cannot fail by accident.
fn remove_halfedge(body: &mut Body, gone: Handle<HalfEdge>, places: u8) {
    let he = body.halfedges.get(gone).unwrap();
    let (twin, origin, edge) = (he.twin, he.origin, he.edge);
    body.halfedges.remove(gone).unwrap();
    if places & TWIN == 0 {
        body.halfedges.get_mut(twin).unwrap().twin = twin;
    }
    if places & OUTGOING == 0 {
        let vertex = body.vertices.get_mut(origin).unwrap();
        if vertex.outgoing == Some(gone) {
            vertex.outgoing = Some(twin);
        }
    }
    if places & EDGE == 0 {
        body.edges.get_mut(edge).unwrap().halfedge = twin;
    }
}

// One case per place `invert` reads a link that can dangle:
// (1) a halfedge's twin, (2) a vertex's outgoing halfedge, (3) an edge's own
// halfedge. Each gives `StaleHandle`, and the body is as it was, field by
// field. Face handles come from the face store, which holds no stale handle,
// so there is no fourth place.
#[test]
fn each_dangling_place_is_refused_and_nothing_changes() {
    for (name, place) in [("twin", TWIN), ("outgoing", OUTGOING), ("edge", EDGE)] {
        for build in [one_edge, path] {
            let (mut body, _) = build();
            let gone = victim(&body, place).unwrap();
            remove_halfedge(&mut body, gone, place);
            let before = snapshot(&body);
            assert_eq!(body.invert(), Err(TopologyError::StaleHandle), "{name}");
            assert_eq!(snapshot(&body), before, "{name}");
        }
    }
}

// Where two or three places dangle at once, the earlier one in the read order
// (twin, then outgoing, then edge halfedge) is the one that fails. The error
// is the same in each case, so what shows the order is the state: the last
// read to fail still leaves the body as it was, which an `invert` that wrote
// after finishing a place (halfedge origins after the twins, vertices after
// the outgoing links) would break whenever a later place fails. Every
// combination of places, on a one-edge body and on a path.
#[test]
fn a_write_before_the_last_read_would_show() {
    for places in 1..8u8 {
        for build in [one_edge, path] {
            let (mut body, _) = build();
            let gone = victim(&body, places).unwrap();
            remove_halfedge(&mut body, gone, places);
            let before = snapshot(&body);
            assert_eq!(
                body.invert(),
                Err(TopologyError::StaleHandle),
                "places {places:03b}"
            );
            assert_eq!(snapshot(&body), before, "places {places:03b}");
            // Refused again, the same way: nothing was half done.
            assert_eq!(body.invert(), Err(TopologyError::StaleHandle));
            assert_eq!(snapshot(&body), before, "places {places:03b} twice");
        }
    }
}

// The same, with the dangling link on the first entity of its kind and on a
// middle one, not only the last: an `invert` that stops reading at the first
// success, or reads the last one only, is caught by one of the three.
#[test]
fn a_dangling_link_is_found_wherever_it_is() {
    for place in [TWIN, OUTGOING, EDGE] {
        let count = path().0.halfedges.len();
        let mut tried = 0;
        for index in 0..count {
            let (mut body, _) = path();
            let gone = body.halfedges.iter().nth(index).unwrap().0;
            // Only a halfedge that the place refers to can dangle.
            let he = body.halfedges.get(gone).unwrap();
            let refers = match place {
                OUTGOING => body.vertices.get(he.origin).unwrap().outgoing == Some(gone),
                EDGE => body.edges.get(he.edge).unwrap().halfedge == gone,
                _ => true,
            };
            if !refers {
                continue;
            }
            tried += 1;
            remove_halfedge(&mut body, gone, place);
            let before = snapshot(&body);
            assert_eq!(
                body.invert(),
                Err(TopologyError::StaleHandle),
                "place {place}, halfedge {index}"
            );
            assert_eq!(snapshot(&body), before, "place {place}, halfedge {index}");
        }
        // Twins: all 4 halfedges; outgoing: 3 vertices; edge halfedges: 2 edges.
        let expected = match place {
            TWIN => 4,
            OUTGOING => 3,
            _ => 2,
        };
        assert_eq!(tried, expected, "place {place}");
    }
}

// A link pointed at a slot that never held anything dangles in the same way
// as one whose entity was removed (the `ghost` slot is the one the next
// insert would take).
#[test]
fn a_link_to_an_empty_slot_is_refused_too() {
    for place in [TWIN, OUTGOING, EDGE] {
        let (mut body, made) = one_edge();
        let gone = ghost(&body.halfedges);
        match place {
            TWIN => body.halfedges.get_mut(made).unwrap().twin = gone,
            OUTGOING => {
                let vertex = body.halfedges.get(made).unwrap().origin;
                body.vertices.get_mut(vertex).unwrap().outgoing = Some(gone);
            }
            _ => {
                let edge = body.halfedges.get(made).unwrap().edge;
                body.edges.get_mut(edge).unwrap().halfedge = gone;
            }
        }
        let before = snapshot(&body);
        assert_eq!(body.invert(), Err(TopologyError::StaleHandle), "{place}");
        assert_eq!(snapshot(&body), before, "{place}");
    }
}

// Not an error: a body broken in a way `invert` does not need
// to look at is turned over by the same rule and stays as broken as it was:
// `validate_structure` gives the same error before and after.
// Case 0: a loop whose face is gone (a link `invert` never follows).
// Case 1: a vertex whose outgoing halfedge starts at the other vertex.
#[test]
fn a_body_broken_in_another_way_is_turned_over_as_it_is() {
    let tolerance = Tolerance::default();
    for case in 0..2 {
        let (mut body, made) = one_edge();
        match case {
            0 => {
                let gone = ghost(&body.faces);
                let outer = body.halfedges.get(made).unwrap().require_loop().unwrap();
                body.loops.get_mut(outer).unwrap().face = gone;
            }
            _ => {
                let he = body.halfedges.get(made).unwrap();
                let (vertex, twin) = (he.origin, he.twin);
                body.vertices.get_mut(vertex).unwrap().outgoing = Some(twin);
            }
        }
        let broken = body.validate_structure(tolerance);
        assert!(broken.is_err(), "case {case}: the break was not made");
        let before = snapshot(&body);
        assert_eq!(body.invert(), Ok(()), "case {case}");
        assert_ne!(snapshot(&body), before, "case {case}: nothing turned");
        assert_eq!(body.validate_structure(tolerance), broken, "case {case}");
        assert_eq!(body.invert(), Ok(()), "case {case} twice");
        assert_eq!(snapshot(&body), before, "case {case} twice");
    }
}

// A marker moves to the halfedge before it, so that link is read as well, but
// only where there is a marker.
#[test]
fn a_marker_with_no_halfedge_on_a_face_before_it_is_refused() {
    for (free, error) in [
        (false, TopologyError::StaleHandle),
        (true, TopologyError::FreeHalfEdge),
    ] {
        let (mut body, made) = path();
        let prev = body.halfedges.get(made).unwrap().prev;
        if free {
            body.halfedges.get_mut(prev).unwrap().side = HalfEdgeSide::Free;
        } else {
            let gone = ghost(&body.halfedges);
            body.halfedges.get_mut(made).unwrap().prev = gone;
        }
        let marker = CollapsedSideMarker::new(segment().along, false);
        body.set_collapsed_side(made, marker).unwrap();
        let before = snapshot(&body);
        assert_eq!(body.invert(), Err(error));
        assert_eq!(snapshot(&body), before);
        let kept = body.remove_collapsed_side(made).unwrap().unwrap();
        assert!(!kept.is_reversed());
        assert_eq!(body.invert(), Ok(()));
    }
}
