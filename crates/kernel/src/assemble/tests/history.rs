//! Where everything in a result comes from, and what became of the operands.

use super::touching::{on_the_corner, ridge, whole_turn};
use super::*;
use crate::assemble::history::record_history;
use crate::locate::parameter_on;
use crate::{BooleanRole, Entry, Fate, Inventory, Kind, Report, ReportError};
use std::collections::BTreeMap;
use topology::Entity;

pub(super) type Recorded = (Assembled, Report<BooleanRole>);

pub(super) fn recorded(case: &Case, made: &Assembled) -> Result<Recorded, AssembleError> {
    let made = Assembled {
        body: made.body.duplicate(),
        arcs: made.arcs.clone(),
        vertices: made.vertices.clone(),
    };
    let [first, second] = &case.bodies;
    let [a, b] = &case.splits;
    record_history(made, [first, second], [a, b], &case.arcs, &case.vertices)
}

/// The one of the operands that has this entity.
fn owner(operands: &[Body; 2], entity: EntityRef) -> &Body {
    let has = |body: &&Body| Inventory::of(body).contains(entity);
    let mut found = operands.iter().filter(has);
    let owner = found.next().unwrap();
    assert!(found.next().is_none());
    owner
}

fn edge_of(body: &Body, entity: EntityRef) -> &Edge {
    let edge = body.edges().handle(entity.id).unwrap();
    body.edges().get(edge).unwrap()
}

fn face_with(body: &Body, entity: EntityRef) -> Handle<Face> {
    body.faces().handle(entity.id).unwrap()
}

fn position(body: &Body, entity: EntityRef) -> Point3 {
    let vertex = body.vertices().handle(entity.id).unwrap();
    body.vertices().get(vertex).unwrap().position()
}

/// The edges round a face.
fn edges_round(body: &Body, face: Handle<Face>) -> BTreeSet<EntityRef> {
    let face = body.faces().get(face).unwrap();
    let bounds = [&[face.outer_loop()], face.inner_loops()].concat();
    let sides = bounds.into_iter().flat_map(|bound| around(body, bound));
    sides
        .map(|side| body.halfedges().get(side).unwrap().edge())
        .map(|edge| EntityRef::edge(body.edges().id(edge).unwrap()))
        .collect()
}

/// That `at` is on an entity of an operand, up to a few of the tolerances that the
/// cases store.
fn assert_on(operand: &Body, entity: EntityRef, at: Point3) {
    let near = Tolerance::new(12.0 * T, 1e-11).unwrap();
    let on = match entity.kind {
        Kind::Vertex => position(operand, entity),
        Kind::Edge => {
            let curve = edge_of(operand, entity).curve();
            let t = parameter_on(curve, at, near).unwrap();
            curve.evaluate(t).unwrap()
        }
        Kind::Face => {
            let face = face_with(operand, entity);
            let place = locate_in_face(operand, face, at, near).unwrap();
            assert_ne!(place, PointInFace::Outside);
            return;
        }
    };
    assert!((on - at).length() < near.linear(), "{entity:?}");
}

/// The entities that an entry names.
fn sources(entry: &Entry<BooleanRole>) -> BTreeSet<EntityRef> {
    match entry {
        Entry::Kept | Entry::Moved => BTreeSet::new(),
        Entry::Piece(of) => BTreeSet::from([*of]),
        Entry::Merged(of) => of.clone(),
        Entry::Made { from, .. } => from.clone(),
    }
}

/// How many of the sources are of the first operand, and how many of the second.
fn of_each(operands: &[Body; 2], of: &BTreeSet<EntityRef>) -> [usize; 2] {
    let from = operands.each_ref().map(Inventory::of);
    from.map(|has| of.iter().filter(|&&source| has.contains(source)).count())
}

/// That the shape of an edge is where its entry says it is from.
fn assert_edge(operands: &[Body; 2], body: &Body, entity: EntityRef, entry: &Entry<BooleanRole>) {
    let curve = edge_of(body, entity).curve();
    let domain = curve.domain();
    let middle = 0.5 * (domain.start() + domain.end());
    match entry {
        Entry::Kept | Entry::Piece(_) => {
            let of = *sources(entry).first().unwrap_or(&entity);
            let old = edge_of(owner(operands, of), of).curve();
            for t in [domain.start(), middle, domain.end()] {
                assert_eq!(curve.evaluate(t).unwrap(), old.evaluate(t).unwrap());
            }
            let whole = domain == old.domain();
            assert_eq!(whole, *entry == Entry::Kept);
        }
        Entry::Made { role, from, .. } => {
            assert_eq!(*role, BooleanRole::IntersectionEdge {});
            assert!(from.iter().all(|of| of.kind == Kind::Face));
            assert_eq!(of_each(operands, from), [1, 1]);
            for &of in from {
                assert_on(owner(operands, of), of, curve.evaluate(middle).unwrap());
            }
        }
        entry => panic!("{entry:?}"),
    }
}

fn assert_vertex(operands: &[Body; 2], body: &Body, entity: EntityRef, entry: &Entry<BooleanRole>) {
    let at = position(body, entity);
    match entry {
        Entry::Kept => assert_on(owner(operands, entity), entity, at),
        Entry::Merged(from) => assert_eq!(of_each(operands, from), [1, 1]),
        Entry::Made { role, from, .. } => {
            assert_eq!(*role, BooleanRole::IntersectionVertex {});
            assert!(of_each(operands, from).iter().all(|&of| of > 0));
        }
        entry => panic!("{entry:?}"),
    }
    for of in sources(entry) {
        assert_on(owner(operands, of), of, at);
    }
}

/// A face that was split has an arc round each piece, and one that was not has none.
fn assert_face(
    operands: &[Body; 2],
    body: &Body,
    (entity, entry): (EntityRef, &Entry<BooleanRole>),
    report: &Report<BooleanRole>,
) {
    let of = match entry {
        Entry::Kept => entity,
        Entry::Piece(of) => *of,
        entry => panic!("{entry:?}"),
    };
    let face = face_with(body, entity);
    let round = edges_round(body, face);
    let mut entries = round.iter().map(|&edge| report.entry(edge).unwrap());
    let is_cut = entries.any(|entry| matches!(entry, Entry::Made { .. }));
    assert_eq!(is_cut, *entry != Entry::Kept);
    let owner = owner(operands, of);
    let [found, old] = [(body, face), (owner, face_with(owner, of))]
        .map(|(body, face)| body.faces().get(face).unwrap().surface());
    let [u, v] = [old.u_domain(), old.v_domain()].map(|d| 0.5 * (d.start() + d.end()));
    assert_eq!(found.evaluate(u, v).unwrap(), old.evaluate(u, v).unwrap());
}

fn parents(body: &Body, entity: EntityRef) -> Vec<topology::StableId> {
    let entity = match entity.kind {
        Kind::Vertex => Entity::Vertex(body.vertices().handle(entity.id).unwrap()),
        Kind::Edge => Entity::Edge(body.edges().handle(entity.id).unwrap()),
        Kind::Face => Entity::Face(body.faces().handle(entity.id).unwrap()),
    };
    body.parents(entity).unwrap().to_vec()
}

pub(super) fn share_an_id(operands: &[Body; 2]) -> bool {
    let [first, second] = operands.each_ref().map(Inventory::of);
    first.iter().any(|entity| second.contains(entity))
}

/// That everything in the result has one origin, which is where its shape is
/// from and what its parents say, and that everything in the operands has one fate.
pub(super) fn assert_history(case: &Case, made: &Assembled) {
    let found = recorded(case, made);
    let operands = &case.bodies;
    if share_an_id(operands) {
        let error = found.map(|_| ()).unwrap_err();
        let shared = ReportError::SharedOperandId {
            entity: first_shared(operands),
        };
        assert_eq!(error, AssembleError::History(shared));
        return;
    }
    let (recorded, report) = found.unwrap();
    let body = &recorded.body;
    body.validate(tolerance()).unwrap();
    assert_eq!(counts(body), counts(&made.body));
    assert_eq!(recorded.arcs, made.arcs);
    assert_eq!(recorded.vertices, made.vertices);
    assert_entries(operands, body, &report);
}

/// The part of [`assert_history`] that reads a report.
pub(super) fn assert_entries(operands: &[Body; 2], body: &Body, report: &Report<BooleanRole>) {
    let inventories = operands.each_ref().map(Inventory::of);
    report.check(&inventories, &Inventory::of(body), 0).unwrap();
    for (entity, entry) in report.entries() {
        match entity.kind {
            Kind::Vertex => assert_vertex(operands, body, entity, entry),
            Kind::Edge => assert_edge(operands, body, entity, entry),
            Kind::Face => assert_face(operands, body, (entity, entry), report),
        }
        let mut named = parents(body, entity);
        if *entry == Entry::Kept {
            assert_eq!(named, parents(owner(operands, entity), entity));
            continue;
        }
        // Those of the first operand come first.
        if let [a, b] = named[..] {
            assert!(inventories[0].iter().any(|of| of.id == a));
            assert!(inventories[1].iter().any(|of| of.id == b));
        }
        named.sort();
        let mut want: Vec<_> = sources(entry).iter().map(|of| of.id).collect();
        want.sort();
        assert_eq!(named, want);
    }
}

fn first_shared(operands: &[Body; 2]) -> EntityRef {
    let mut kinds = BTreeMap::new();
    let inventories = operands.each_ref().map(Inventory::of);
    let mut all = inventories.iter().flat_map(Inventory::iter);
    all.find(|of| kinds.insert(of.id, of.kind).is_some())
        .unwrap()
}

/// Entries of one kind: kept, pieces, merged and made. Then how many entities of
/// that kind of the operands are removed.
pub(super) type Tally = [usize; 5];

pub(super) fn tally(report: &Report<BooleanRole>) -> [Tally; 3] {
    let mut tally = [[0; 5]; 3];
    let kind = |entity: EntityRef| match entity.kind {
        Kind::Vertex => 0,
        Kind::Edge => 1,
        Kind::Face => 2,
    };
    for (entity, entry) in report.entries() {
        let place = match entry {
            Entry::Kept => 0,
            Entry::Piece(_) => 1,
            Entry::Merged(_) => 2,
            Entry::Made { .. } => 3,
            Entry::Moved => panic!("nothing moves"),
        };
        tally[kind(entity)][place] += 1;
    }
    for entity in report.removed() {
        tally[kind(entity)][4] += 1;
    }
    tally
}

pub(super) fn history(case: &Case, operation: Operation) -> Recorded {
    recorded(case, &case.make(operation).unwrap()).unwrap()
}

#[test]
fn a_box_over_a_corner_has_the_history_counted_by_hand() {
    let [a, b] = &boxes::corner(&world(), 1.0).solids;
    for solids in [[a, b], [b, a]] {
        let case = Case::new(solids);
        let found = OPERATIONS.map(|operation| tally(&history(&case, operation).1));
        assert_eq!(
            found,
            [
                [[14, 0, 0, 6, 2], [18, 6, 0, 6, 0], [6, 6, 0, 0, 0]],
                [[2, 0, 0, 6, 14], [0, 6, 0, 6, 18], [0, 6, 0, 0, 6]],
                [[8, 0, 0, 6, 8], [9, 6, 0, 6, 9], [3, 6, 0, 0, 3]],
            ]
        );
    }
}

#[test]
fn a_drum_through_a_box_has_the_history_counted_by_hand() {
    let [cube, drum] = &drums::through(&world(), 1.0, 1.0).solids;
    let case = Case::new([cube, drum]);
    let found = OPERATIONS.map(|operation| tally(&history(&case, operation).1));
    assert_eq!(
        found,
        [
            [[10, 0, 0, 2, 0], [14, 2, 0, 2, 0], [6, 4, 0, 0, 0]],
            [[0, 0, 0, 2, 10], [0, 1, 0, 2, 14], [0, 3, 0, 0, 6]],
            [[8, 0, 0, 2, 2], [12, 1, 0, 2, 2], [4, 3, 0, 0, 2]],
        ]
    );
}

#[test]
fn what_is_kept_whole_or_not_at_all_has_no_other_history() {
    let cube = boxed(&world(), [0.0; 3], [8.0; 3]);
    let far = boxed(&world(), [9.0; 3], [11.0; 3]);
    let case = Case::new([&cube, &far]);
    let found = OPERATIONS.map(|operation| tally(&history(&case, operation).1));
    let whole = |kept: usize| [8, 12, 6].map(|n| [kept * n, 0, 0, 0, (2 - kept) * n]);
    assert_eq!(found, [2, 0, 1].map(whole));
}

#[test]
fn a_vertex_of_one_of_each_operand_is_new_and_names_both() {
    let cube = boxed(&world(), [0.0; 3], [8.0; 3]);
    let other = on_the_corner(&whole_turn(), 0.0);
    for solids in [[&cube, &other], [&other, &cube]] {
        let case = Case::new(solids);
        let place = case.vertices.iter().position(|v| v.old.len() == 2);
        let place = place.unwrap();
        let olds: Vec<_> = (case.vertices[place].old.iter())
            .map(|&(side, vertex)| case.bodies[side_index(side)].vertices().id(vertex).unwrap())
            .collect();
        for operation in OPERATIONS {
            let (made, report) = history(&case, operation);
            let vertex = made.vertices[place].unwrap();
            let id = made.body.vertices().id(vertex).unwrap();
            assert!(!olds.contains(&id));
            assert_eq!(made.body.parents(Entity::Vertex(vertex)).unwrap(), olds);
            let both: BTreeSet<_> = olds.iter().map(|&id| EntityRef::vertex(id)).collect();
            let entry = report.entry(EntityRef::vertex(id));
            assert_eq!(entry, Some(&Entry::Merged(both.clone())));
            assert_eq!(tally(&report)[0][2], 1);
            let fates = report.fates();
            for of in both {
                assert_eq!(fates[&of], BTreeSet::from([Fate::Merged]));
            }
        }
    }
}

#[test]
fn a_corner_that_rests_on_the_corner_that_is_kept_does_not_change_it() {
    let cube = boxed(&world(), [0.0; 3], [8.0; 3]);
    // Every edge from the corner leaves the cube, and none in the plane of a face.
    let [z, x] = [[-1.0, 2.0, 2.0], [2.0, -1.0, 2.0]].map(|way| way.map(|c| c / 3.0));
    let place = frame(&world(), [8.0; 3], z, x);
    let other = boxed(&place, [0.0; 3], [1.0, 2.0, 3.0]);
    for solids in [[&cube, &other], [&other, &cube]] {
        let case = Case::new(solids);
        assert_eq!(case.vertices.len(), 1);
        assert_eq!(case.vertices[0].old.len(), 2);
        let (made, report) = history(&case, Operation::Subtraction);
        assert_eq!(tally(&report), [8, 12, 6].map(|n| [n, 0, 0, 0, n]));
        assert_history(&case, &made);
    }
}

// As above, at the opposite corner of a cube that is turned.
#[test]
fn a_corner_of_a_turned_cube_stays_where_another_rests_on_it() {
    for to in near(1.0) {
        let cube = boxed(&to, [0.0; 3], [8.0; 3]);
        let [z, x] = [[-2.0, 1.0, -2.0], [1.0, -2.0, -2.0]].map(|way| way.map(|c| c / 3.0));
        let other = boxed(&frame(&to, [0.0; 3], z, x), [0.0; 3], [3.0, 1.0, 2.0]);
        for solids in [[&cube, &other], [&other, &cube]] {
            let case = Case::new(solids);
            assert_eq!(case.vertices.len(), 1);
            assert_eq!(case.vertices[0].old.len(), 2);
            let (_, report) = history(&case, Operation::Subtraction);
            assert_eq!(tally(&report), [8, 12, 6].map(|n| [n, 0, 0, 0, n]));
        }
    }
}

// The other bar only rests on the edge, and is gone.
#[test]
fn an_edge_that_the_other_operand_touches_is_in_pieces() {
    let (low, high) = (ridge(false, 10.0, 0.0), ridge(true, 9.0, 6.0));
    let case = Case::new([&low, &high]);
    let (made, report) = history(&case, Operation::Subtraction);
    assert_eq!(
        tally(&report),
        [[8, 0, 0, 1, 8], [11, 2, 0, 0, 12], [6, 0, 0, 0, 6]]
    );
    let vertex = made.body.vertices().id(made.vertices[0].unwrap()).unwrap();
    let Some(Entry::Made { from, .. }) = report.entry(EntityRef::vertex(vertex)) else {
        panic!("{report:?}");
    };
    assert!(from.iter().all(|of| of.kind == Kind::Edge));
    let pieces = report.entries().filter_map(|(_, entry)| match entry {
        Entry::Piece(of) => Some(*of),
        _ => None,
    });
    let cut: BTreeSet<_> = pieces.collect();
    assert_eq!(cut.len(), 1);
    assert!(cut.is_subset(from));
}

/// An entity by its shape, so that it is the same in bodies with other IDs: a
/// vertex by its place, an edge by that of its middle, and a face by its edges.
fn label(sites: &mut same::Sites, body: &Body, entity: EntityRef) -> (Kind, Vec<usize>) {
    let mut middle = |edge: EntityRef| {
        let curve = edge_of(body, edge).curve();
        let domain = curve.domain();
        let middle = 0.5 * (domain.start() + domain.end());
        sites.of(curve.evaluate(middle).unwrap())
    };
    let places = match entity.kind {
        Kind::Vertex => vec![sites.of(position(body, entity))],
        Kind::Edge => vec![middle(entity)],
        Kind::Face => {
            let round = edges_round(body, face_with(body, entity));
            let places: BTreeSet<_> = round.into_iter().map(&mut middle).collect();
            places.into_iter().collect()
        }
    };
    (entity.kind, places)
}

pub(super) type Label = (Kind, Vec<usize>);
/// The kind of an entry, or that it is removed, with what the entry is for and
/// from.
pub(super) type Told = BTreeSet<(&'static str, Label, BTreeSet<Label>)>;

pub(super) fn told(sites: &mut same::Sites, case: &Case, (made, report): &Recorded) -> Told {
    let mut told = Told::new();
    for (entity, entry) in report.entries() {
        let what = match entry {
            Entry::Kept => "kept",
            Entry::Moved => "moved",
            Entry::Piece(_) => "piece",
            Entry::Merged(_) => "merged",
            Entry::Made { .. } => "made",
        };
        let own = label(sites, &made.body, entity);
        let from = sources(entry).into_iter();
        let from = from.map(|of| label(sites, owner(&case.bodies, of), of));
        told.insert((what, own, from.collect()));
    }
    for entity in report.removed() {
        let own = label(sites, owner(&case.bodies, entity), entity);
        told.insert(("removed", own, BTreeSet::new()));
    }
    told
}

#[test]
fn the_history_is_the_same_in_every_order() {
    let mut pairs = same::pairs();
    let cube = boxed(&world(), [0.0; 3], [8.0; 3]);
    pairs.push([cube, on_the_corner(&whole_turn(), 0.0)]);
    for [a, b] in &pairs {
        let mut sites = same::Sites::default();
        let mut of = |solids: [&Solid; 2], built, seed| {
            let bodies = on_one_source(solids.map(|s| &s.body), built);
            let case = Case::build(bodies, seed).unwrap();
            OPERATIONS.map(|operation| told(&mut sites, &case, &history(&case, operation)))
        };
        let want = of([a, b], 0, None);
        assert!(want.iter().all(|told| !told.is_empty()));
        for (built, seed) in [(1, None), (0, Some(1)), (1, Some(2))] {
            assert_eq!(of([a, b], built, seed), want);
        }
        let back = of([b, a], 0, Some(3));
        assert_eq!(back[..2], want[..2]);
    }
}

// The lists that the first operand brings are of the boolean before.
#[test]
fn a_boolean_of_a_result_names_what_it_is_made_of_and_no_step_before() {
    let solids = &boxes::corner(&world(), 1.0).solids;
    let through = drum(&world(), [2.0, 2.0, -2.0], [1.0, 12.0], 1.0);
    let ids = IdSource::new();
    let [cube, corner, bar] = [&solids[0], &solids[1], &through].map(|solid| {
        let mut body = Body::new(ids.clone());
        body.copy_from_with_new_ids(&solid.body).unwrap();
        body
    });
    let first = Case::build([cube, corner], None).unwrap();
    let (made, _) = history(&first, Operation::Subtraction);
    let case = Case::build([made.body, bar], None).unwrap();
    for operation in OPERATIONS {
        assert_sound(&case, &case.make(operation).unwrap(), false);
    }
    let (body, report) = history(&case, Operation::Subtraction);
    let body = &body.body;
    let [.., faces] = tally(&report);
    // The bottom and the top have a hole now, and the wall is new to the body.
    assert_eq!(faces, [7, 3, 0, 0, 2]);
    let kept = report.entries().filter(|(_, entry)| **entry == Entry::Kept);
    let old = kept.filter(|&(entity, _)| !parents(body, entity).is_empty());
    // Of the nine faces, six are pieces of the boolean before and one of them,
    // the top, is cut again. So are its six pieces of edges, its six arcs and the
    // six vertices of these.
    assert_eq!(old.count(), 5 + 6 + 6 + 6);
}

// No face of a box or a drum gives such an arc yet, as each circle on a drum
// crosses its seam. The vertices are taken out by hand.
#[test]
fn the_vertex_of_a_closed_arc_that_had_none_is_from_its_two_faces() {
    let [cube, drum] = &drums::through(&world(), 1.0, 1.0).solids;
    let mut case = Case::new([cube, drum]);
    for arc in &mut case.arcs {
        let [start, end] = arc.ends.take().unwrap();
        assert_eq!(start, end);
    }
    let whole = split_edges(&case.bodies[0], Operand::First, &[], tolerance()).unwrap();
    let split = split_faces(&whole, Operand::First, &case.arcs, &[], tolerance());
    case.splits[0] = split.unwrap();
    case.vertices.clear();
    for operation in OPERATIONS {
        let made = case.make(operation).unwrap();
        assert_history(&case, &made);
        let (made, report) = history(&case, operation);
        for (arc, edge) in case.arcs.iter().zip(&made.arcs) {
            let edge = made.body.edges().get(edge.unwrap()).unwrap();
            let start = made.body.halfedges().get(edge.halfedge()).unwrap();
            let id = made.body.vertices().id(start.origin()).unwrap();
            let want = Entry::Made {
                role: BooleanRole::IntersectionVertex {},
                from: BTreeSet::from(arc.names),
                request: BTreeSet::new(),
            };
            assert_eq!(report.entry(EntityRef::vertex(id)), Some(&want));
        }
    }
}

// Each operand has a source of its own, and no number is in both. A piece of the
// first then gets a number that the second has.
#[test]
fn a_new_number_that_an_operand_has_is_refused() {
    let (low, high) = (ridge(false, 10.0, 0.0).body, ridge(true, 9.0, 6.0).body);
    let [ours, theirs] = [IdSource::new(), IdSource::new()];
    let mut first = Body::new(ours);
    first.copy_from_with_new_ids(&low).unwrap();
    // The source of the second has given out as many before.
    let mut before = Body::new(theirs.clone());
    before.copy_from_with_new_ids(&low).unwrap();
    let mut second = Body::new(theirs);
    second.copy_from_with_new_ids(&high).unwrap();
    assert!(!share_an_id(&[first.duplicate(), second.duplicate()]));

    let case = Case::build([first, second], None).unwrap();
    let made = case.make(Operation::Subtraction).unwrap();
    let error = recorded(&case, &made).map(|_| ()).unwrap_err();
    let AssembleError::History(ReportError::NewEntityReusesId { entity }) = error else {
        panic!("{error:?}");
    };
    let taken = Inventory::of(&case.bodies[1]);
    let kinds = [Kind::Vertex, Kind::Edge, Kind::Face];
    let mut same = kinds.map(|kind| EntityRef { kind, ..entity }).into_iter();
    assert!(same.any(|of| taken.contains(of)));
}
