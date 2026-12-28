//! `Body::copy_from`, `copy_from_with_new_ids`, `duplicate` and `renew_id`,
//! P5-6, through the public API only. Written before the code.
//!
//! The oracle is the plan's: compare records before and after, ID by ID. A
//! record carries `last_id`, which differs between bodies by design, so it is
//! cleared before records are compared, and checked on its own where it
//! matters. Bodies on one source are made by loading a block's record into
//! that source; a second load of the same record is a body whose IDs all clash.
//! Helpers are this file's own.

use geometry::{
    Curve, Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Surface, Vector2, Vector3,
};
use numeric::Tolerance;
use rcad_topology::{
    Body, BodyKind, BodyRecord, BoundaryRecord, Corner, EdgeGeometry, Entity, IdMap, IdSource,
    StableId, TopologyError,
};
use std::collections::BTreeSet;
use std::sync::Arc;
use test_bodies::{block, cylinder, world};

fn tol() -> Tolerance {
    Tolerance::default()
}

/// How a keep-ID copy ended. The error variants cannot be built outside the
/// crate, so a test compares this instead.
#[derive(Debug, PartialEq)]
enum Outcome {
    Copied,
    Shared(StableId),
    NotFresh(StableId),
    Other(TopologyError),
}

fn outcome(result: Result<(), TopologyError>) -> Outcome {
    match result {
        Ok(()) => Outcome::Copied,
        Err(TopologyError::SharedId { id, .. }) => Outcome::Shared(id),
        Err(TopologyError::IdNotFresh { id, .. }) => Outcome::NotFresh(id),
        Err(other) => Outcome::Other(other),
    }
}

fn id(n: u64) -> StableId {
    StableId::new(n).unwrap()
}

fn block_record(size: [f64; 3]) -> BodyRecord {
    block(size, &world(), tol()).unwrap().body.record().unwrap()
}

fn load(record: &BodyRecord, source: &IdSource) -> Body {
    Body::from_record(record, source.clone(), tol()).unwrap()
}

/// `record` with every ID mapped through `f`.
fn remap(record: &BodyRecord, f: impl Fn(StableId) -> StableId) -> BodyRecord {
    let mut r = record.clone();
    r.last_id = r.last_id.map(&f);
    for v in &mut r.vertices {
        v.id = f(v.id);
        v.outgoing = v.outgoing.map(&f);
    }
    for h in &mut r.halfedges {
        h.id = f(h.id);
        for link in [&mut h.origin, &mut h.twin, &mut h.next, &mut h.prev] {
            *link = f(*link);
        }
        h.edge = f(h.edge);
        h.parent_loop = h.parent_loop.map(&f);
    }
    for e in &mut r.edges {
        e.id = f(e.id);
        e.halfedge = f(e.halfedge);
    }
    for l in &mut r.loops {
        l.id = f(l.id);
        l.face = f(l.face);
        l.boundary = match l.boundary {
            BoundaryRecord::Vertex(v) => BoundaryRecord::Vertex(f(v)),
            BoundaryRecord::HalfEdges(h) => BoundaryRecord::HalfEdges(f(h)),
        };
    }
    for face in &mut r.faces {
        face.id = f(face.id);
        face.shell = f(face.shell);
        face.outer = f(face.outer);
        face.inner = face.inner.iter().map(|&i| f(i)).collect();
    }
    for s in &mut r.shells {
        s.id = f(s.id);
        s.faces = s.faces.iter().map(|&i| f(i)).collect();
    }
    r
}

fn shifted(record: &BodyRecord, by: u64) -> BodyRecord {
    remap(record, |i| id(i.get() + by))
}

/// The ID of every entity in the record, with its kind's name.
fn ids_of(r: &BodyRecord) -> Vec<(StableId, &'static str)> {
    let mut all = Vec::new();
    all.extend(r.vertices.iter().map(|e| (e.id, "vertex")));
    all.extend(r.halfedges.iter().map(|e| (e.id, "halfedge")));
    all.extend(r.edges.iter().map(|e| (e.id, "edge")));
    all.extend(r.loops.iter().map(|e| (e.id, "loop")));
    all.extend(r.faces.iter().map(|e| (e.id, "face")));
    all.extend(r.shells.iter().map(|e| (e.id, "shell")));
    all.sort();
    all
}

fn id_set(r: &BodyRecord) -> BTreeSet<StableId> {
    ids_of(r).into_iter().map(|(i, _)| i).collect()
}

/// The record without `last_id`, and with each list in order of ID, which a
/// renumbering can upset.
fn no_last(mut r: BodyRecord) -> BodyRecord {
    r.last_id = None;
    r.vertices.sort_by_key(|e| e.id);
    r.halfedges.sort_by_key(|e| e.id);
    r.edges.sort_by_key(|e| e.id);
    r.loops.sort_by_key(|e| e.id);
    r.faces.sort_by_key(|e| e.id);
    r.shells.sort_by_key(|e| e.id);
    r
}

/// Both records' entities in one record, each list in order of ID, with
/// `first`'s kind.
fn union(first: &BodyRecord, second: &BodyRecord) -> BodyRecord {
    let mut r = no_last(first.clone());
    r.vertices.extend(second.vertices.iter().cloned());
    r.halfedges.extend(second.halfedges.iter().cloned());
    r.edges.extend(second.edges.iter().cloned());
    r.loops.extend(second.loops.iter().cloned());
    r.faces.extend(second.faces.iter().cloned());
    r.shells.extend(second.shells.iter().cloned());
    r.vertices.sort_by_key(|e| e.id);
    r.halfedges.sort_by_key(|e| e.id);
    r.edges.sort_by_key(|e| e.id);
    r.loops.sort_by_key(|e| e.id);
    r.faces.sort_by_key(|e| e.id);
    r.shells.sort_by_key(|e| e.id);
    r
}

fn count(body: &Body) -> usize {
    body.vertices().len()
        + body.halfedges().len()
        + body.edges().len()
        + body.loops().len()
        + body.faces().len()
        + body.shells().len()
}

/// A body of `size`, whose IDs come after every one `source` has given out.
fn on(source: &IdSource, size: [f64; 3]) -> Body {
    let mut body = Body::new(source.clone());
    body.copy_from_with_new_ids(&block(size, &world(), tol()).unwrap().body)
        .unwrap();
    body
}

// ------------------------------------------------------------ keeping IDs

#[test]
fn a_body_copied_into_an_empty_one_has_the_same_record() {
    let source = block([2.0, 3.0, 5.0], &world(), tol()).unwrap().body;
    let mut target = Body::new(IdSource::new());
    assert_eq!(target.copy_from(&source), Ok(()));
    assert_eq!(target.record().unwrap(), source.record().unwrap());
    assert_eq!(target.validate(tol()), Ok(()));
    assert_eq!(target.kind(), BodyKind::Solid);
}

#[test]
fn two_bodies_of_one_source_become_one_with_every_id_kept() {
    let ids = IdSource::new();
    let mut target = on(&ids, [2.0, 3.0, 5.0]);
    let other = on(&ids, [1.0, 1.0, 1.0]);
    let (before, other_before) = (target.record().unwrap(), other.record().unwrap());
    assert_eq!(target.copy_from(&other), Ok(()));

    let after = target.record().unwrap();
    assert_eq!(no_last(after.clone()), union(&before, &other_before));
    assert_eq!(after.last_id, ids.last());
    assert_eq!(other.record().unwrap(), other_before);
    assert_eq!(target.validate(tol()), Ok(()));
    for (i, _) in ids_of(&other_before) {
        let handle = target.vertices().handle(i).is_ok()
            | target.halfedges().handle(i).is_ok()
            | target.edges().handle(i).is_ok()
            | target.loops().handle(i).is_ok()
            | target.faces().handle(i).is_ok()
            | target.shells().handle(i).is_ok();
        assert!(handle, "{i:?} is in the target");
    }
}

#[test]
fn a_target_with_removed_entities_takes_the_copy_into_reused_slots() {
    let ids = IdSource::new();
    let mut target = on(&ids, [2.0, 3.0, 5.0]);
    let face = target.faces().iter().next().unwrap().0;
    let gone = target.faces().id(face).unwrap();
    target.remove_face(face).unwrap();
    let other = on(&ids, [1.0, 2.0, 3.0]);
    let (before, other_before) = (target.record().unwrap(), other.record().unwrap());
    assert_eq!(target.copy_from(&other), Ok(()));
    assert_eq!(
        no_last(target.record().unwrap()),
        union(&before, &other_before)
    );
    assert_eq!(target.faces().handle(gone), Err(TopologyError::UnknownId));
}

#[test]
fn the_copy_shares_geometry_and_keeps_tolerances_and_sense() {
    let mut source = cylinder(1.5, 4.0, &world(), tol()).unwrap().body;
    let vertex = source.vertices().iter().next().unwrap().0;
    let edge = source.edges().iter().next().unwrap().0;
    let face = source.faces().iter().next().unwrap().0;
    source.set_vertex_tolerance(vertex, Some(1e-5)).unwrap();
    source.set_edge_tolerance(edge, Some(2e-5)).unwrap();
    source.set_face_sense(face, false).unwrap();
    let mut target = Body::new(IdSource::new());
    target.copy_from(&source).unwrap();
    assert_eq!(target.record().unwrap(), source.record().unwrap());

    let target_face = target
        .faces()
        .handle(source.faces().id(face).unwrap())
        .unwrap();
    assert!(!target.faces().get(target_face).unwrap().same_sense());
    assert!(std::ptr::addr_eq(
        target.faces().get(target_face).unwrap().surface(),
        source.faces().get(face).unwrap().surface()
    ));
}

#[test]
fn a_sheet_with_free_halfedges_is_copied_and_the_target_keeps_its_kind() {
    let mut source = block([2.0, 3.0, 5.0], &world(), tol()).unwrap().body;
    let face = source.faces().iter().next().unwrap().0;
    source.remove_face(face).unwrap();
    source.set_kind(BodyKind::Sheet);
    let mut target = Body::new(IdSource::new());
    target.copy_from(&source).unwrap();
    assert_eq!(target.kind(), BodyKind::Solid);
    let mut expected = source.record().unwrap();
    expected.kind = BodyKind::Solid;
    assert_eq!(target.record().unwrap(), expected);
    assert!(
        target
            .halfedges()
            .iter()
            .any(|(_, h)| h.parent_loop().is_none())
    );
}

// ------------------------------------------------- IDs that are in both

#[test]
fn equal_ids_of_one_source_are_refused_and_nothing_changes() {
    let ids = IdSource::new();
    let record = block_record([2.0, 3.0, 5.0]);
    let mut target = load(&record, &ids);
    let other = load(&record, &ids);
    let (before, last) = (target.record().unwrap(), ids.last());
    assert_eq!(outcome(target.copy_from(&other)), Outcome::Shared(id(1)));
    assert_eq!(target.record().unwrap(), before);
    assert_eq!(ids.last(), last);
}

#[test]
fn exactly_one_shared_id_is_refused_and_none_is_not() {
    let record = block_record([2.0, 3.0, 5.0]);
    let n = ids_of(&record).len() as u64;
    assert_eq!(id_set(&record), (1..=n).map(id).collect());
    let ids = IdSource::new();
    let mut target = load(&record, &ids);
    let touching = load(&shifted(&record, n - 1), &ids);
    assert_eq!(outcome(target.copy_from(&touching)), Outcome::Shared(id(n)));
    let apart = load(&shifted(&record, n), &ids);
    assert_eq!(target.copy_from(&apart), Ok(()));
    assert_eq!(target.validate(tol()), Ok(()));
}

// The same number names a vertex in one body and a shell in the other, as one
// source never allows within a body.
#[test]
fn a_shared_number_is_an_error_whatever_the_kinds() {
    let record = block_record([2.0, 3.0, 5.0]);
    let kinds = ids_of(&record);
    let n = kinds.len() as u64;
    let mut different = 0;
    for shift in 0..n {
        let ids = IdSource::new();
        let mut target = load(&record, &ids);
        let other = load(&shifted(&record, shift), &ids);
        let smallest = id(shift + 1);
        let in_target = kinds.iter().find(|(i, _)| *i == smallest).unwrap().1;
        let in_other = kinds[0].1;
        different += usize::from(in_target != in_other);
        assert_eq!(
            outcome(target.copy_from(&other)),
            Outcome::Shared(smallest),
            "shift {shift}"
        );
    }
    assert!(different > 0, "some shift pairs two different kinds");
}

// ------------------------------------------------ unrelated ID sources

#[test]
fn from_an_unrelated_source_the_ids_must_be_above_the_targets_last() {
    let record = block_record([2.0, 3.0, 5.0]);
    let n = ids_of(&record).len() as u64;
    let offender = |shift: u64| {
        let mut target = load(&record, &IdSource::new());
        let other = load(&shifted(&record, shift), &IdSource::new());
        let before = target.record().unwrap();
        let result = target.copy_from(&other);
        if result.is_err() {
            assert_eq!(target.record().unwrap(), before);
        }
        outcome(result)
    };
    assert_eq!(offender(0), Outcome::NotFresh(id(1)));
    assert_eq!(offender(n - 1), Outcome::NotFresh(id(n)));
    assert_eq!(offender(n), Outcome::Copied);
}

#[test]
fn after_a_copy_the_target_never_gives_out_an_id_up_to_the_largest_copied() {
    let record = block_record([2.0, 3.0, 5.0]);
    let n = ids_of(&record).len() as u64;
    let ids = IdSource::new();
    let mut target = load(&record, &ids);
    let other = load(&shifted(&record, n + 10), &IdSource::new());
    target.copy_from(&other).unwrap();
    assert_eq!(ids.last(), Some(id(2 * n + 10)));
    assert_eq!(ids.next_id(), Ok(id(2 * n + 11)));
}

// A retired ID must not come back as a different entity: the target gave out
// 1..n, lost some of them, and a body on another source holds those numbers.
#[test]
fn a_retired_id_is_never_found_again_through_a_copy_from_another_source() {
    let record = block_record([2.0, 3.0, 5.0]);
    let mut target = load(&record, &IdSource::new());
    let face = target.faces().iter().next().unwrap().0;
    let retired = target.faces().id(face).unwrap();
    target.remove_face(face).unwrap();
    let other = load(&record, &IdSource::new());
    let before = target.record().unwrap();
    assert_eq!(outcome(target.copy_from(&other)), Outcome::NotFresh(id(1)));
    assert_eq!(target.record().unwrap(), before);
    assert_eq!(
        target.faces().handle(retired),
        Err(TopologyError::UnknownId)
    );
}

// ------------------------------------------------------- new IDs

#[test]
fn a_copy_with_new_ids_maps_every_entity_one_to_one() {
    let ids = IdSource::new();
    let mut target = on(&ids, [1.0, 1.0, 1.0]);
    let last = ids.last().unwrap();
    let source = block([2.0, 3.0, 5.0], &world(), tol()).unwrap().body;
    let (before, source_before) = (target.record().unwrap(), source.record().unwrap());
    let map = target.copy_from_with_new_ids(&source).unwrap();

    assert_eq!(map.len(), count(&source));
    assert!(!map.is_empty());
    let pairs: Vec<_> = map.iter().collect();
    let olds: Vec<_> = pairs.iter().map(|&(old, _)| old).collect();
    let news: Vec<_> = pairs.iter().map(|&(_, new)| new).collect();
    assert_eq!(olds, id_set(&source_before).into_iter().collect::<Vec<_>>());
    assert!(olds.windows(2).all(|w| w[0] < w[1]));
    assert!(news.windows(2).all(|w| w[0] < w[1]), "old order is kept");
    assert!(news.iter().all(|&new| new > last));
    assert_eq!(news.iter().collect::<BTreeSet<_>>().len(), news.len());
    for &(old, new) in &pairs {
        assert_eq!(map.get(old), Some(new));
    }
    assert_eq!(map.get(id(count(&source) as u64 + 1)), None);

    let mapped = remap(&source_before, |i| map.get(i).unwrap());
    assert_eq!(no_last(target.record().unwrap()), union(&before, &mapped));
    assert_eq!(ids.last(), news.last().copied());
    assert_eq!(source.record().unwrap(), source_before);
    assert_eq!(target.validate(tol()), Ok(()));
}

#[test]
fn a_body_copied_twice_with_new_ids_gets_two_disjoint_sets() {
    let ids = IdSource::new();
    let source = block([2.0, 3.0, 5.0], &world(), tol()).unwrap().body;
    let mut target = Body::new(ids.clone());
    let first: IdMap = target.copy_from_with_new_ids(&source).unwrap();
    let second = target.copy_from_with_new_ids(&source).unwrap();
    let firsts: BTreeSet<_> = first.iter().map(|(_, new)| new).collect();
    let seconds: BTreeSet<_> = second.iter().map(|(_, new)| new).collect();
    assert!(firsts.is_disjoint(&seconds));
    assert_eq!(target.validate(tol()), Ok(()));
    assert_eq!(count(&target), 2 * count(&source));
}

#[test]
fn a_body_copied_in_cannot_be_copied_in_again_with_the_same_ids() {
    let ids = IdSource::new();
    let mut a = on(&ids, [2.0, 3.0, 5.0]);
    let b = on(&ids, [2.0, 3.0, 5.0]);
    assert_eq!(a.copy_from(&b), Ok(()));
    assert_eq!(
        outcome(a.copy_from(&b)),
        Outcome::Shared(*id_set(&b.record().unwrap()).iter().next().unwrap())
    );
}

#[test]
fn new_ids_run_out_exactly_at_the_end_of_the_range() {
    let source = block([2.0, 3.0, 5.0], &world(), tol()).unwrap().body;
    let n = count(&source) as u64;
    let empty = |last: u64| BodyRecord {
        last_id: StableId::new(last),
        kind: BodyKind::Solid,
        vertices: Vec::new(),
        halfedges: Vec::new(),
        edges: Vec::new(),
        loops: Vec::new(),
        faces: Vec::new(),
        shells: Vec::new(),
        parents: Vec::new(),
    };

    let ids = IdSource::new();
    let mut fits = load(&empty(u64::MAX - n), &ids);
    let map = fits.copy_from_with_new_ids(&source).unwrap();
    assert_eq!(map.iter().last().unwrap().1, id(u64::MAX));

    let ids = IdSource::new();
    let mut short = load(&empty(u64::MAX - n + 1), &ids);
    assert_eq!(
        short.copy_from_with_new_ids(&source).err(),
        Some(TopologyError::IdsExhausted)
    );
    assert_eq!(count(&short), 0);
    assert_eq!(ids.last(), Some(id(u64::MAX - n + 1)));
}

// ------------------------------------------------------------ duplicate

#[test]
fn a_duplicate_has_the_same_record_and_valid_handles_and_is_independent() {
    let ids = IdSource::new();
    let mut body = on(&ids, [2.0, 3.0, 5.0]);
    let face = body.faces().iter().next().unwrap().0;
    body.set_face_sense(face, false).unwrap();
    let mut copy = body.duplicate();
    assert_eq!(copy.record().unwrap(), body.record().unwrap());
    assert_eq!(copy.kind(), body.kind());
    for (handle, vertex) in body.vertices().iter() {
        assert_eq!(copy.vertices().id(handle), body.vertices().id(handle));
        assert_eq!(
            copy.vertices().get(handle).unwrap().position(),
            vertex.position()
        );
    }

    let before = body.record().unwrap();
    copy.remove_face(face).unwrap();
    assert_eq!(body.record().unwrap(), before);

    let fresh = body.duplicate().renew_id(Entity::Face(face)).unwrap();
    assert_eq!(fresh, id(ids.last().unwrap().get()));
}

#[test]
fn a_duplicate_shares_the_source_so_its_ids_clash_with_the_original() {
    let ids = IdSource::new();
    let mut body = on(&ids, [2.0, 3.0, 5.0]);
    let copy = body.duplicate();
    assert!(matches!(outcome(body.copy_from(&copy)), Outcome::Shared(_)));
}

// ------------------------------------------------------------- renew_id

#[test]
fn a_renewed_entity_has_a_new_id_and_the_old_one_is_never_found_again() {
    let ids = IdSource::new();
    let mut body = on(&ids, [2.0, 3.0, 5.0]);
    let before = body.record().unwrap();
    let last = ids.last().unwrap();
    let face = body.faces().iter().next().unwrap().0;
    let old = body.faces().id(face).unwrap();

    let new = body.renew_id(Entity::Face(face)).unwrap();
    assert!(new > last);
    assert_eq!(ids.last(), Some(new));
    assert_eq!(body.faces().id(face), Ok(new));
    assert_eq!(body.faces().handle(new), Ok(face));
    assert_eq!(body.faces().handle(old), Err(TopologyError::UnknownId));
    assert_eq!(body.validate(tol()), Ok(()));

    let expected = remap(&before, |i| if i == old { new } else { i });
    assert_eq!(no_last(body.record().unwrap()), no_last(expected));

    let again = body.renew_id(Entity::Face(face)).unwrap();
    assert!(again > new);
    assert_eq!(body.faces().handle(new), Err(TopologyError::UnknownId));
    assert_eq!(body.faces().handle(old), Err(TopologyError::UnknownId));
}

#[test]
fn an_earlier_duplicate_cannot_be_copied_back_over_a_renewed_body() {
    let ids = IdSource::new();
    let mut body = on(&ids, [2.0, 3.0, 5.0]);
    let earlier = body.duplicate();
    let face = body.faces().iter().next().unwrap().0;
    body.renew_id(Entity::Face(face)).unwrap();
    let before = body.record().unwrap();

    let result = body.copy_from(&earlier);

    assert!(matches!(result, Err(TopologyError::SharedId { .. })));
    assert_eq!(body.record().unwrap(), before);
}

#[test]
fn every_kind_of_entity_can_be_renewed() {
    let mut body = block([2.0, 3.0, 5.0], &world(), tol()).unwrap().body;
    let before = body.record().unwrap();
    let entities = [
        Entity::Vertex(body.vertices().iter().next().unwrap().0),
        Entity::HalfEdge(body.halfedges().iter().next().unwrap().0),
        Entity::Edge(body.edges().iter().next().unwrap().0),
        Entity::Loop(body.loops().iter().next().unwrap().0),
        Entity::Face(body.faces().iter().next().unwrap().0),
        Entity::Shell(body.shells().iter().next().unwrap().0),
    ];
    for entity in entities {
        body.renew_id(entity).unwrap();
    }
    let after = body.record().unwrap();
    assert_eq!(ids_of(&after).len(), ids_of(&before).len());
    assert_eq!(
        id_set(&after).intersection(&id_set(&before)).count(),
        ids_of(&before).len() - 6
    );
    assert_eq!(body.validate(tol()), Ok(()));
}

#[test]
fn renewing_a_stale_handle_or_with_no_ids_left_changes_nothing() {
    let mut body = block([2.0, 3.0, 5.0], &world(), tol()).unwrap().body;
    let face = body.faces().iter().next().unwrap().0;
    let other = body.faces().iter().nth(1).unwrap().0;
    body.remove_face(other).unwrap();
    let before = body.record().unwrap();
    assert_eq!(
        body.renew_id(Entity::Face(other)),
        Err(TopologyError::StaleHandle)
    );
    assert_eq!(body.record().unwrap(), before);

    let mut record = before.clone();
    record.last_id = StableId::new(u64::MAX);
    let mut spent = load(&record, &IdSource::new());
    let face = spent
        .faces()
        .handle(body.faces().id(face).unwrap())
        .unwrap();
    assert_eq!(
        spent.renew_id(Entity::Face(face)),
        Err(TopologyError::IdsExhausted)
    );
    assert_eq!(spent.record().unwrap(), record);
}

// ------------------------------------------- after a face was split in place

fn square_plane() -> Arc<dyn Surface + Send + Sync> {
    let z = Vector3::new(0.0, 0.0, 1.0);
    let x = Vector3::new(1.0, 0.0, 0.0);
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), z, x, tol()).unwrap();
    let side = ParameterRange::new(-100.0, 100.0).unwrap();
    Arc::new(Plane::new(frame, side, side, tol()).unwrap())
}

fn edge_between(from: Point3, to: Point3) -> EdgeGeometry {
    let line = Line::between(from, to, tol()).unwrap();
    let pcurve = Line2::new(
        Point2::new(from.x, from.y),
        Vector2::new(1.0, 0.0),
        line.domain(),
    );
    let pcurve = Arc::new(pcurve.unwrap());
    EdgeGeometry {
        curve: Arc::new(line),
        along: pcurve.clone(),
        against: pcurve,
    }
}

// A path A B C D, closed by MEF: the face is now two, and the new one has a
// new ID while the old one stays on one piece.
#[test]
fn a_face_that_mef_split_in_place_can_be_given_a_new_id() {
    let ids = IdSource::new();
    let mut body = Body::new(ids.clone());
    let [a, b, c, d] =
        [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)].map(|(x, y)| Point3::new(x, y, 0.0));
    let outer = body.make_vertex_face_shell(a, square_plane()).unwrap();
    let twin = |body: &Body, h| body.halfedges().get(h).unwrap().twin();
    let ab = body
        .make_edge_vertex(Corner::LoneVertex(outer), b, edge_between(a, b))
        .unwrap();
    let at = Corner::Before(twin(&body, ab));
    let bc = body.make_edge_vertex(at, c, edge_between(b, c)).unwrap();
    let at = Corner::Before(twin(&body, bc));
    let cd = body.make_edge_vertex(at, d, edge_between(c, d)).unwrap();
    let old_face = body.faces().iter().next().unwrap().0;
    let old = body.faces().id(old_face).unwrap();
    let before_split = ids.last().unwrap();

    let closing = Corner::Before(twin(&body, cd));
    body.make_edge_face(closing, Corner::Before(ab), edge_between(d, a), None)
        .unwrap();
    assert_eq!(body.faces().len(), 2);
    let new_piece = body.faces().iter().find(|&(h, _)| h != old_face).unwrap().0;
    assert!(body.faces().id(new_piece).unwrap() > before_split);
    assert_eq!(body.faces().id(old_face), Ok(old));
    let before = body.record().unwrap();

    let renewed = body.renew_id(Entity::Face(old_face)).unwrap();
    assert!(renewed > before_split);
    assert_eq!(body.faces().handle(old), Err(TopologyError::UnknownId));
    assert_eq!(body.faces().handle(renewed), Ok(old_face));
    assert_eq!(body.validate_structure(tol()), Ok(()));
    let expected = remap(&before, |i| if i == old { renewed } else { i });
    assert_eq!(no_last(body.record().unwrap()), no_last(expected));
    for (handle, _) in body.faces().iter() {
        assert!(body.faces().id(handle).unwrap() > before_split);
    }
}

#[test]
fn a_copy_with_new_ids_does_not_bring_back_a_removed_id() {
    let ids = IdSource::new();
    let mut target = on(&ids, [2.0, 3.0, 5.0]);
    let face = target.faces().iter().next().unwrap().0;
    let retired = target.faces().id(face).unwrap();
    target.remove_face(face).unwrap();
    let source = block([1.0, 1.0, 1.0], &world(), tol()).unwrap().body;
    let map = target.copy_from_with_new_ids(&source).unwrap();
    assert!(map.iter().all(|(_, new)| new != retired));
    assert_eq!(
        target.faces().handle(retired),
        Err(TopologyError::UnknownId)
    );
}
