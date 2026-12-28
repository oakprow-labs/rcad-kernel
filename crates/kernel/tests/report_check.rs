//! The checker on reports written by hand: a box cut in two, each broken in
//! one way, and small scenarios for the limits.

use rcad_kernel::{EntityRef, Entry, Fate, Inventory, Kind, Report, ReportError};
use std::collections::BTreeSet;
use topology::StableId;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Role {
    Cap,
    CutEdge,
    CutVertex,
    Fill,
}

fn id(n: u64) -> StableId {
    StableId::new(n).unwrap()
}
fn v(n: u64) -> EntityRef {
    EntityRef::vertex(id(n))
}
fn e(n: u64) -> EntityRef {
    EntityRef::edge(id(n))
}
fn f(n: u64) -> EntityRef {
    EntityRef::face(id(n))
}

fn inventory(entities: impl IntoIterator<Item = EntityRef>) -> Inventory {
    let mut inventory = Inventory::new();
    for entity in entities {
        inventory.insert(entity);
    }
    inventory
}

/// A box cut in two by a plane across its length. Operand: vertices 1 to 8,
/// edges 11 to 22 (11 to 14 run along the length), faces 31 to 36 (31 and 32
/// are the ends). Result: two boxes, 16 vertices, 24 edges, 12 faces.
struct Cut {
    operand: Inventory,
    result: Inventory,
    report: Report<Role>,
}

fn cut() -> Cut {
    let operand = inventory(
        (1..=8)
            .map(v)
            .chain((11..=22).map(e))
            .chain((31..=36).map(f)),
    );
    let result = inventory(
        (1..=8)
            .chain(201..=208)
            .map(v)
            .chain((15..=22).chain(111..=126).map(e))
            .chain([31, 32].into_iter().chain(101..=110).map(f)),
    );
    let mut report = Report::new();
    for n in 1..=8 {
        report.set(v(n), Entry::Kept);
    }
    for n in 15..=22 {
        report.set(e(n), Entry::Kept);
    }
    report.set(f(31), Entry::Kept);
    report.set(f(32), Entry::Kept);
    for n in 101..=108 {
        report.set(f(n), Entry::Piece(f(33 + (n - 101) / 2)));
    }
    for n in 111..=118 {
        report.set(e(n), Entry::Piece(e(11 + (n - 111) / 2)));
    }
    for n in [109, 110] {
        let entry = made(Role::Cap, vec![], vec![0]);
        report.set(f(n), entry);
    }
    for n in 119..=126 {
        let side = 33 + (n - 119) % 4;
        let entry = made(Role::CutEdge, vec![f(side)], vec![0]);
        report.set(e(n), entry);
    }
    for n in 201..=208 {
        let along = 11 + (n - 201) % 4;
        let entry = made(Role::CutVertex, vec![e(along)], vec![0]);
        report.set(v(n), entry);
    }
    Cut {
        operand,
        result,
        report,
    }
}

impl Cut {
    fn check(&self, request_count: usize) -> Result<(), ReportError> {
        self.report.check(
            std::slice::from_ref(&self.operand),
            &self.result,
            request_count,
        )
    }
}

fn made(role: Role, from: Vec<EntityRef>, request: Vec<usize>) -> Entry<Role> {
    Entry::Made {
        role,
        from: from.into_iter().collect(),
        request: request.into_iter().collect(),
    }
}

fn merge(list: &[EntityRef]) -> Entry<Role> {
    Entry::Merged(list.iter().copied().collect())
}

fn fates(report: &Report<Role>, entity: EntityRef) -> Vec<Fate> {
    let fates = report.fates().remove(&entity).unwrap_or_default();
    fates.into_iter().collect()
}

/// One operand face, 1, which is removed, and one new face, 100, made as
/// given.
fn made_face(from: Vec<EntityRef>, request: Vec<usize>, count: usize) -> Result<(), ReportError> {
    let mut report = Report::new();
    report.mark_removed(f(1));
    report.set(f(100), made(Role::Fill, from, request));
    report.check(&[inventory([f(1)])], &inventory([f(100)]), count)
}

/// Edges 11 and 12, merged into 301.
fn merged(list: Vec<EntityRef>) -> Result<(), ReportError> {
    let mut report: Report<Role> = Report::new();
    report.set(e(301), merge(&list));
    report.check(&[inventory([e(11), e(12)])], &inventory([e(301)]), 0)
}

#[test]
fn the_cut_box_passes() {
    let c = cut();
    assert_eq!(c.operand.count(Kind::Face), 6);
    assert_eq!(c.result.count(Kind::Vertex), 16);
    assert_eq!(c.result.count(Kind::Edge), 24);
    assert_eq!(c.result.count(Kind::Face), 12);
    assert_eq!(c.check(1), Ok(()));
    assert_eq!(c.check(5), Ok(()));
}

#[test]
fn empty_report_and_empty_result() {
    let report: Report<Role> = Report::new();
    assert_eq!(report.check(&[], &Inventory::new(), 0), Ok(()));
    let operand = [inventory([f(1)])];
    assert_eq!(
        report.check(&operand, &Inventory::new(), 0),
        Err(ReportError::NoFate { entity: f(1) })
    );
    let mut removed = Report::<Role>::new();
    removed.mark_removed(f(1));
    assert_eq!(removed.check(&operand, &Inventory::new(), 0), Ok(()));
}

/// The cut box without the entries of the given entities.
fn without(c: &Cut, dropped: &[EntityRef]) -> Report<Role> {
    let mut r = Report::new();
    for (entity, entry) in c.report.entries() {
        if !dropped.contains(&entity) {
            r.set(entity, entry.clone());
        }
    }
    r
}

#[test]
fn missing_entries_are_found_vertex_then_edge_then_face() {
    let mut c = cut();
    c.report = without(&c, &[f(105), e(111), v(201)]);
    assert_eq!(
        c.check(1),
        Err(ReportError::MissingEntry { entity: v(201) })
    );
    let mut c = cut();
    c.report = without(&c, &[f(105), e(111)]);
    assert_eq!(
        c.check(1),
        Err(ReportError::MissingEntry { entity: e(111) })
    );
    let mut c = cut();
    c.report = without(&c, &[f(105)]);
    assert_eq!(
        c.check(1),
        Err(ReportError::MissingEntry { entity: f(105) })
    );
}

#[test]
fn an_entry_for_nothing() {
    let mut c = cut();
    c.report.set(f(999), Entry::Kept);
    assert_eq!(
        c.check(1),
        Err(ReportError::EntryForUnknown { entity: f(999) })
    );
    // Face 105's entry under the wrong kind: the face is then missing.
    let mut c = cut();
    let entry = c.report.set(f(105), Entry::Kept).unwrap();
    let mut wrong = without(&c, &[f(105)]);
    wrong.set(e(105), entry.clone());
    c.report = wrong;
    assert_eq!(
        c.check(1),
        Err(ReportError::MissingEntry { entity: f(105) })
    );
    c.report.set(f(105), entry);
    assert_eq!(
        c.check(1),
        Err(ReportError::EntryForUnknown { entity: e(105) })
    );
}

#[test]
fn kept_and_moved_need_an_operand() {
    for entry in [Entry::Kept, Entry::Moved] {
        let mut c = cut();
        c.report.set(f(101), entry);
        assert_eq!(
            c.check(1),
            Err(ReportError::NotAnOperand { entity: f(101) })
        );
    }
    let mut c = cut();
    c.report.set(f(31), Entry::Moved);
    assert_eq!(c.check(1), Ok(()));

    let mut report = Report::<Role>::new();
    report.set(v(1), Entry::Kept);
    assert_eq!(
        report.check(&[inventory([f(1)])], &inventory([v(1)]), 0),
        Err(ReportError::NotAnOperand { entity: v(1) })
    );
}

#[test]
fn a_new_entity_cannot_take_an_operands_id() {
    let entries = [
        Entry::Piece(f(33)),
        made(Role::Cap, vec![], vec![0]),
        merge(&[f(33), f(34)]),
    ];
    for entry in entries {
        let mut c = cut();
        c.report.set(f(31), entry);
        assert_eq!(
            c.check(1),
            Err(ReportError::NewEntityReusesId { entity: f(31) })
        );
    }
    // Nor the ID of an operand entity of another kind, or of the last operand.
    let mut report = Report::new();
    report.mark_removed(f(1));
    report.mark_removed(e(2));
    report.set(f(2), made(Role::Fill, vec![], vec![]));
    let operands = [inventory([f(1)]), inventory([e(2)])];
    assert_eq!(
        report.check(&operands, &inventory([f(2)]), 0),
        Err(ReportError::NewEntityReusesId { entity: f(2) })
    );
}

#[test]
fn sources_must_be_operand_entities() {
    let cases = [
        (
            Entry::Piece(f(999)),
            ReportError::UnknownSource {
                entity: f(101),
                source: f(999),
            },
        ),
        (
            Entry::Piece(e(11)),
            ReportError::WrongSourceKind {
                entity: f(101),
                source: e(11),
            },
        ),
        (
            Entry::Piece(f(101)),
            ReportError::UnknownSource {
                entity: f(101),
                source: f(101),
            },
        ),
    ];
    for (entry, error) in cases {
        let mut c = cut();
        c.report.set(f(101), entry);
        assert_eq!(c.check(1), Err(error));
    }
    let mut c = cut();
    c.report
        .set(e(119), made(Role::CutEdge, vec![f(33), v(1)], vec![0]));
    assert_eq!(c.check(1), Ok(()));
}

#[test]
fn made_sources() {
    assert_eq!(
        made_face(vec![f(999)], vec![], 0),
        Err(ReportError::UnknownSource {
            entity: f(100),
            source: f(999)
        })
    );
    assert_eq!(made_face(vec![f(1)], vec![], 0), Ok(()));
    // Each source is checked, not the first alone.
    assert_eq!(
        made_face(vec![f(1), f(999)], vec![], 0),
        Err(ReportError::UnknownSource {
            entity: f(100),
            source: f(999)
        })
    );
    // The first bad one is named, and before a request index out of range.
    assert_eq!(
        made_face(vec![f(998), f(999)], vec![5], 1),
        Err(ReportError::UnknownSource {
            entity: f(100),
            source: f(998)
        })
    );
}

#[test]
fn a_merge_needs_two() {
    assert_eq!(merged(vec![e(11), e(12)]), Ok(()));
    for (list, count) in [(vec![e(11)], 1), (vec![], 0)] {
        assert_eq!(
            merged(list),
            Err(ReportError::TooFewMerged {
                entity: e(301),
                count
            })
        );
    }
    // An unknown source comes before the count.
    assert_eq!(
        merged(vec![e(999)]),
        Err(ReportError::UnknownSource {
            entity: e(301),
            source: e(999)
        })
    );
    assert_eq!(
        merged(vec![e(11), e(999)]),
        Err(ReportError::UnknownSource {
            entity: e(301),
            source: e(999)
        })
    );
    assert_eq!(
        merged(vec![e(11), f(12)]),
        Err(ReportError::UnknownSource {
            entity: e(301),
            source: f(12)
        })
    );
    // Past the second source, and the first of two bad ones.
    for (list, source) in [
        (vec![e(11), e(12), e(999)], e(999)),
        (vec![e(998), e(999)], e(998)),
    ] {
        assert_eq!(
            merged(list),
            Err(ReportError::UnknownSource {
                entity: e(301),
                source
            })
        );
    }
}

#[test]
fn a_merge_across_two_operands() {
    let mut report = Report::<Role>::new();
    report.set(e(301), merge(&[e(11), e(12)]));
    let operands = [inventory([e(11)]), inventory([e(12)])];
    assert_eq!(report.check(&operands, &inventory([e(301)]), 0), Ok(()));
}

#[test]
fn a_merge_needs_sources_of_its_own_kind() {
    let mut report = Report::new();
    report.set(e(301), merge(&[e(11), f(12)]));
    assert_eq!(
        report.check(&[inventory([e(11), f(12)])], &inventory([e(301)]), 0),
        Err(ReportError::WrongSourceKind {
            entity: e(301),
            source: f(12)
        })
    );
    // The kind comes before the count.
    report.set(e(301), merge(&[f(12)]));
    assert_eq!(
        report.check(&[inventory([e(11), f(12)])], &inventory([e(301)]), 0),
        Err(ReportError::WrongSourceKind {
            entity: e(301),
            source: f(12)
        })
    );
}

/// Two faces on one plane, 1 and 2, that overlap in part. The union has what
/// only one of them covered, 101 and 102, and the overlap, 103.
#[test]
fn overlapping_faces_are_in_pieces_and_the_overlap_is_merged() {
    let operands = [inventory([f(1)]), inventory([f(2)])];
    let mut report = Report::new();
    report.set(f(101), Entry::Piece(f(1)));
    report.set(f(102), Entry::Piece(f(2)));
    report.set(f(103), merge(&[f(1), f(2)]));
    let result = inventory([f(101), f(102), f(103)]);
    assert_eq!(report.check(&operands, &result, 0), Ok(()));
    assert_eq!(fates(&report, f(1)), [Fate::InPieces]);
    assert_eq!(fates(&report, f(2)), [Fate::InPieces]);

    // Face 2 lies inside face 1: it has only the overlap.
    let mut report = Report::new();
    report.set(f(101), Entry::Piece(f(1)));
    report.set(f(103), merge(&[f(1), f(2)]));
    let result = inventory([f(101), f(103)]);
    assert_eq!(report.check(&operands, &result, 0), Ok(()));
    assert_eq!(fates(&report, f(1)), [Fate::InPieces]);
    assert_eq!(fates(&report, f(2)), [Fate::Merged]);
}

/// Edge 12 runs along both 11 and 13, which are shorter.
#[test]
fn an_entity_in_two_merges_is_in_pieces() {
    let mut report = Report::new();
    report.set(e(301), merge(&[e(11), e(12)]));
    report.set(e(302), merge(&[e(12), e(13)]));
    let operands = [inventory([e(11), e(13)]), inventory([e(12)])];
    let result = inventory([e(301), e(302)]);
    assert_eq!(report.check(&operands, &result, 0), Ok(()));
    assert_eq!(fates(&report, e(11)), [Fate::Merged]);
    assert_eq!(fates(&report, e(12)), [Fate::InPieces]);
    assert_eq!(fates(&report, e(13)), [Fate::Merged]);
}

#[test]
fn request_indices_at_their_bound() {
    let at = |index, count| made_face(vec![], vec![index], count);
    let out = |index, count| {
        Err(ReportError::RequestOutOfRange {
            entity: f(100),
            index,
            count,
        })
    };
    assert_eq!(at(0, 1), Ok(()));
    assert_eq!(at(1, 1), out(1, 1));
    assert_eq!(at(1, 2), Ok(()));
    assert_eq!(at(2, 2), out(2, 2));
    assert_eq!(at(0, 0), out(0, 0));
    assert_eq!(at(usize::MAX - 1, usize::MAX), Ok(()));
    assert_eq!(at(usize::MAX, usize::MAX), out(usize::MAX, usize::MAX));
    // The smallest that is out of range.
    assert_eq!(made_face(vec![], vec![0, 3, 2], 2), out(2, 2));
    assert_eq!(made_face(vec![], vec![0, 1], 2), Ok(()));
}

#[test]
fn the_cut_box_with_a_request_too_far() {
    let mut c = cut();
    c.report.set(f(109), made(Role::Cap, vec![], vec![1]));
    assert_eq!(
        c.check(1),
        Err(ReportError::RequestOutOfRange {
            entity: f(109),
            index: 1,
            count: 1
        })
    );
    assert_eq!(c.check(2), Ok(()));
}

/// The start cap of an extrusion: its role says all there is.
#[test]
fn a_role_alone_is_enough() {
    let mut report = Report::new();
    report.set(f(1), made(Role::Cap, vec![], vec![]));
    assert_eq!(report.check(&[], &inventory([f(1)]), 0), Ok(()));
}

/// Being what something was made from is not a fate.
#[test]
fn a_source_of_a_made_entity_still_needs_a_fate() {
    let mut report = Report::new();
    report.set(f(100), made(Role::Fill, vec![e(1)], vec![]));
    let operands = [inventory([e(1)])];
    let result = inventory([f(100)]);
    assert_eq!(
        report.check(&operands, &result, 0),
        Err(ReportError::NoFate { entity: e(1) })
    );
    report.mark_removed(e(1));
    assert_eq!(report.check(&operands, &result, 0), Ok(()));
}

#[test]
fn removed_entities() {
    let mut c = cut();
    c.report.mark_removed(f(999));
    assert_eq!(
        c.check(1),
        Err(ReportError::RemovedNotOperand { entity: f(999) })
    );
    let mut c = cut();
    c.report.mark_removed(f(31));
    assert_eq!(
        c.check(1),
        Err(ReportError::MixedFates {
            entity: f(31),
            first: Fate::Kept,
            second: Fate::Removed
        })
    );
}

#[test]
fn every_operand_entity_has_one_fate() {
    // Face 33 loses both its pieces.
    let mut c = cut();
    c.report.set(f(101), made(Role::Cap, vec![], vec![0]));
    c.report.set(f(102), made(Role::Cap, vec![], vec![0]));
    assert_eq!(c.check(1), Err(ReportError::NoFate { entity: f(33) }));

    let mut c = cut();
    c.report.set(f(101), Entry::Piece(f(31)));
    assert_eq!(
        c.check(1),
        Err(ReportError::MixedFates {
            entity: f(31),
            first: Fate::Kept,
            second: Fate::InPieces
        })
    );

    let mut c = cut();
    c.report.mark_removed(f(33));
    assert_eq!(
        c.check(1),
        Err(ReportError::MixedFates {
            entity: f(33),
            first: Fate::InPieces,
            second: Fate::Removed
        })
    );

    let mut report = Report::<Role>::new();
    report.set(e(301), merge(&[e(11), e(12)]));
    report.mark_removed(e(11));
    assert_eq!(
        report.check(&[inventory([e(11), e(12)])], &inventory([e(301)]), 0),
        Err(ReportError::MixedFates {
            entity: e(11),
            first: Fate::Merged,
            second: Fate::Removed
        })
    );
}

/// A forgotten entity of the tool, where all is well with the first operand.
#[test]
fn every_operand_is_checked_for_fates() {
    let operands = [inventory([f(1)]), inventory([f(2)])];
    let mut report = Report::<Role>::new();
    report.set(f(1), Entry::Kept);
    assert_eq!(
        report.check(&operands, &inventory([f(1)]), 0),
        Err(ReportError::NoFate { entity: f(2) })
    );
    report.set(f(2), Entry::Kept);
    let result = inventory([f(1), f(2)]);
    assert_eq!(report.check(&operands, &result, 0), Ok(()));
    report.mark_removed(f(2));
    assert_eq!(
        report.check(&operands, &result, 0),
        Err(ReportError::MixedFates {
            entity: f(2),
            first: Fate::Kept,
            second: Fate::Removed
        })
    );
}

/// A fault in the third operand only, which a loop that stops after two
/// operands would miss.
#[test]
fn the_third_operand_is_checked_for_fates() {
    let operands = [inventory([f(1)]), inventory([f(2)]), inventory([f(3)])];
    let mut report = Report::<Role>::new();
    report.set(f(1), Entry::Kept);
    report.set(f(2), Entry::Kept);
    assert_eq!(
        report.check(&operands, &inventory([f(1), f(2)]), 0),
        Err(ReportError::NoFate { entity: f(3) })
    );
    report.set(f(3), Entry::Kept);
    let result = inventory([f(1), f(2), f(3)]);
    assert_eq!(report.check(&operands, &result, 0), Ok(()));
    report.mark_removed(f(3));
    assert_eq!(
        report.check(&operands, &result, 0),
        Err(ReportError::MixedFates {
            entity: f(3),
            first: Fate::Kept,
            second: Fate::Removed
        })
    );
}

#[test]
fn mixed_fates_name_the_first_two_and_entities_go_operand_by_operand() {
    let mut report = Report::<Role>::new();
    report.set(f(5), Entry::Moved);
    report.set(f(20), Entry::Piece(f(5)));
    report.mark_removed(f(5));
    let mixed = Err(ReportError::MixedFates {
        entity: f(5),
        first: Fate::Moved,
        second: Fate::InPieces,
    });
    let result = inventory([f(5), f(20)]);
    assert_eq!(report.check(&[inventory([f(5)])], &result, 0), mixed);
    // Vertex 1 has no fate, but is in the second operand.
    let operands = [inventory([f(5)]), inventory([v(1)])];
    assert_eq!(report.check(&operands, &result, 0), mixed);
    let operands = [inventory([v(1)]), inventory([f(5)])];
    assert_eq!(
        report.check(&operands, &result, 0),
        Err(ReportError::NoFate { entity: v(1) })
    );
}

#[test]
fn operands_must_not_share_ids() {
    let operands = [inventory([f(31)]), inventory([f(31)])];
    let result = Inventory::new();
    let report = Report::<Role>::new();
    assert_eq!(
        report.check(&operands, &result, 0),
        Err(ReportError::SharedOperandId { entity: f(31) })
    );
    // The same number as an edge in another operand: the later one is named.
    let operands = [inventory([f(31)]), inventory([e(31)])];
    assert_eq!(
        report.check(&operands, &result, 0),
        Err(ReportError::SharedOperandId { entity: e(31) })
    );
    // As an edge and a face of one operand: faces come last.
    let operands = [inventory([e(31), f(31)])];
    assert_eq!(
        report.check(&operands, &result, 0),
        Err(ReportError::SharedOperandId { entity: f(31) })
    );
}

/// An ID that only the third operand repeats, under the same kind and under
/// another one.
#[test]
fn the_third_operand_must_not_share_ids() {
    let result = Inventory::new();
    let report = Report::<Role>::new();
    let operands = [inventory([f(1)]), inventory([f(2)]), inventory([f(1)])];
    assert_eq!(
        report.check(&operands, &result, 0),
        Err(ReportError::SharedOperandId { entity: f(1) })
    );
    let operands = [inventory([f(1)]), inventory([f(2)]), inventory([e(2)])];
    assert_eq!(
        report.check(&operands, &result, 0),
        Err(ReportError::SharedOperandId { entity: e(2) })
    );
    // Three operands that share nothing pass.
    let operands = [inventory([f(1)]), inventory([f(2)]), inventory([e(3)])];
    let mut report = Report::<Role>::new();
    report.set(f(1), Entry::Kept);
    report.set(f(2), Entry::Moved);
    report.set(e(3), Entry::Kept);
    assert_eq!(
        report.check(&operands, &inventory([f(1), f(2), e(3)]), 0),
        Ok(())
    );
}

#[test]
fn disjoint_operands_pass() {
    let mut report = Report::<Role>::new();
    report.set(f(1), Entry::Kept);
    report.set(f(2), Entry::Kept);
    report.set(f(3), Entry::Moved);
    let operands = [inventory([f(1), f(2)]), inventory([f(3)])];
    assert_eq!(
        report.check(&operands, &inventory([f(1), f(2), f(3)]), 0),
        Ok(())
    );
}

#[test]
fn the_first_fault_in_the_order_of_checks() {
    // A missing entry before a missing fate.
    let mut c = cut();
    c.report = without(&c, &[f(105)]);
    c.report.set(f(101), made(Role::Cap, vec![], vec![0]));
    c.report.set(f(102), made(Role::Cap, vec![], vec![0]));
    assert_eq!(
        c.check(1),
        Err(ReportError::MissingEntry { entity: f(105) })
    );
    // An entry for nothing before a bad source, though its key is larger.
    let mut c = cut();
    c.report.set(f(101), Entry::Piece(f(999)));
    c.report.set(f(999), Entry::Kept);
    assert_eq!(
        c.check(1),
        Err(ReportError::EntryForUnknown { entity: f(999) })
    );
    // Entries are visited by key.
    let mut c = cut();
    c.report.set(f(101), Entry::Kept);
    c.report.set(f(102), Entry::Piece(f(999)));
    assert_eq!(
        c.check(1),
        Err(ReportError::NotAnOperand { entity: f(101) })
    );
    let mut c = cut();
    c.report.set(f(101), Entry::Piece(f(999)));
    c.report.set(f(102), Entry::Kept);
    assert_eq!(
        c.check(1),
        Err(ReportError::UnknownSource {
            entity: f(101),
            source: f(999)
        })
    );
    // Within one entry, the reused ID comes before the source.
    let mut c = cut();
    c.report.set(f(31), Entry::Piece(f(999)));
    assert_eq!(
        c.check(1),
        Err(ReportError::NewEntityReusesId { entity: f(31) })
    );
    // A bad entry, then a bad removal, then a missing fate.
    let mut c = cut();
    c.report.mark_removed(v(999));
    c.report.set(f(101), made(Role::Cap, vec![], vec![1]));
    c.report.set(f(102), made(Role::Cap, vec![], vec![0]));
    assert_eq!(
        c.check(1),
        Err(ReportError::RequestOutOfRange {
            entity: f(101),
            index: 1,
            count: 1
        })
    );
    assert_eq!(
        c.check(2),
        Err(ReportError::RemovedNotOperand { entity: v(999) })
    );
    // A bad entry before a missing fate.
    let mut c = cut();
    c.report.set(f(101), made(Role::Cap, vec![], vec![0]));
    c.report.set(f(102), made(Role::Cap, vec![], vec![0]));
    c.report.set(f(103), Entry::Piece(f(999)));
    assert_eq!(
        c.check(1),
        Err(ReportError::UnknownSource {
            entity: f(103),
            source: f(999)
        })
    );
}

#[test]
fn every_error_names_its_entities() {
    fn text<T: std::error::Error>(error: T) -> String {
        error.to_string().to_lowercase()
    }
    let (entity, source) = (f(31), e(47));
    let one = [
        ReportError::SharedOperandId { entity },
        ReportError::MissingEntry { entity },
        ReportError::EntryForUnknown { entity },
        ReportError::NotAnOperand { entity },
        ReportError::NewEntityReusesId { entity },
        ReportError::TooFewMerged { entity, count: 1 },
        ReportError::RemovedNotOperand { entity },
        ReportError::NoFate { entity },
        ReportError::MixedFates {
            entity,
            first: Fate::Kept,
            second: Fate::Removed,
        },
    ];
    let mut texts = BTreeSet::new();
    for error in one {
        let text = text(error);
        assert!(text.contains("face 31"), "{text}");
        assert!(texts.insert(text));
    }
    for error in [
        ReportError::UnknownSource { entity, source },
        ReportError::WrongSourceKind { entity, source },
    ] {
        let text = text(error);
        assert!(
            text.contains("face 31") && text.contains("edge 47"),
            "{text}"
        );
        assert!(texts.insert(text));
    }
    let text = text(ReportError::RequestOutOfRange {
        entity: v(8),
        index: 65,
        count: 29,
    });
    for part in ["vertex 8", "65", "29"] {
        assert!(text.contains(part), "{text}");
    }
}

#[test]
fn report_accessors() {
    let mut report: Report<Role> = Report::default();
    assert_eq!(report.set(f(105), Entry::Kept), None);
    report.set(f(101), Entry::Moved);
    report.set(e(500), Entry::Kept);
    report.set(v(900), Entry::Kept);
    assert_eq!(report.set(f(105), Entry::Moved), Some(Entry::Kept));
    let keys: Vec<_> = report.entries().map(|(k, _)| k).collect();
    assert_eq!(keys, vec![v(900), e(500), f(101), f(105)]);
    assert_eq!(report.entry(f(105)), Some(&Entry::Moved));
    assert_eq!(report.entry(f(106)), None);

    assert!(report.mark_removed(f(7)));
    assert!(!report.mark_removed(f(7)));
    report.mark_removed(e(8));
    report.mark_removed(f(3));
    let removed: Vec<_> = report.removed().collect();
    assert_eq!(removed, vec![e(8), f(3), f(7)]);
}

#[test]
fn the_fates_of_a_report() {
    let mut report = Report::new();
    report.set(f(1), Entry::Kept);
    report.set(f(2), Entry::Moved);
    report.set(f(20), Entry::Piece(f(3)));
    report.set(f(21), merge(&[f(4), f(5)]));
    report.set(f(22), made(Role::Fill, vec![f(8)], vec![0]));
    report.mark_removed(f(6));
    let want = [
        (f(1), [Fate::Kept].into()),
        (f(2), [Fate::Moved].into()),
        (f(3), [Fate::InPieces].into()),
        (f(4), [Fate::Merged].into()),
        (f(5), [Fate::Merged].into()),
        (f(6), [Fate::Removed].into()),
    ];
    assert_eq!(report.fates(), want.into());

    // Contradictions are kept apart, for the checker to find.
    report.mark_removed(f(1));
    report.mark_removed(f(3));
    report.set(f(23), Entry::Piece(f(2)));
    report.set(f(24), merge(&[f(1), f(3)]));
    assert_eq!(
        fates(&report, f(1)),
        [Fate::Kept, Fate::Merged, Fate::Removed]
    );
    assert_eq!(fates(&report, f(2)), [Fate::Moved, Fate::InPieces]);
    assert_eq!(fates(&report, f(3)), [Fate::InPieces, Fate::Removed]);
}

#[test]
fn map_roles_changes_roles_only() {
    let mut report = Report::new();
    report.set(f(1), Entry::Kept);
    report.set(f(2), made(Role::Cap, vec![f(9)], vec![3]));
    report.set(f(3), Entry::Moved);
    report.set(f(4), Entry::Piece(f(8)));
    report.set(f(5), merge(&[f(6), f(7)]));
    report.mark_removed(f(9));
    let mapped = report.map_roles(|role| role == Role::Cap);
    let mut expected = Report::new();
    expected.set(f(1), Entry::Kept);
    expected.set(
        f(2),
        Entry::Made {
            role: true,
            from: [f(9)].into(),
            request: [3].into(),
        },
    );
    expected.set(f(3), Entry::Moved);
    expected.set(f(4), Entry::Piece(f(8)));
    expected.set(f(5), Entry::Merged([f(6), f(7)].into()));
    expected.mark_removed(f(9));
    assert_eq!(mapped, expected);
}

#[test]
fn an_inventory() {
    let mut inventory = Inventory::new();
    assert!(inventory.insert(f(3)));
    assert!(!inventory.insert(f(3)));
    inventory.insert(e(9));
    inventory.insert(f(1));
    inventory.insert(v(5));
    assert!(inventory.contains(f(3)));
    assert!(!inventory.contains(e(3)));
    assert_eq!(inventory.count(Kind::Face), 2);
    let all: Vec<_> = inventory.iter().collect();
    assert_eq!(all, vec![v(5), e(9), f(1), f(3)]);
}
