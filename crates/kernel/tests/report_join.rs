//! Joining the reports of two steps, with the answers worked out by hand, and
//! random chains of steps.

use rcad_kernel::{EntityRef, Entry, Fate, Inventory, JoinError, Report, ReportError};
use std::collections::BTreeSet;
use topology::StableId;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Role {
    Fill,
    Wall,
    Cap,
}

fn id(n: u64) -> StableId {
    StableId::new(n).unwrap()
}
fn e(n: u64) -> EntityRef {
    EntityRef::edge(id(n))
}
fn f(n: u64) -> EntityRef {
    EntityRef::face(id(n))
}

fn faces(numbers: &[u64]) -> Inventory {
    let mut inventory = Inventory::new();
    for &n in numbers {
        inventory.insert(f(n));
    }
    inventory
}

fn made<R>(role: R, from: &[u64], request: &[usize]) -> Entry<R> {
    Entry::Made {
        role,
        from: from.iter().map(|&n| f(n)).collect(),
        request: request.iter().copied().collect(),
    }
}

fn fill(from: &[u64], request: &[usize]) -> Entry<Role> {
    made(Role::Fill, from, request)
}

fn merged(list: &[u64]) -> Entry<Role> {
    Entry::Merged(list.iter().map(|&n| f(n)).collect())
}

const A: [u64; 10] = [1, 2, 3, 4, 5, 6, 7, 8, 9, 14];
const B: [u64; 10] = [1, 2, 6, 7, 8, 10, 11, 12, 13, 14];
const C: [u64; 10] = [6, 7, 10, 14, 20, 21, 31, 32, 33, 34];

/// Operands A to B, a request of one entry.
fn step1() -> Report<Role> {
    let mut r = Report::new();
    r.set(f(1), Entry::Kept);
    r.set(f(2), Entry::Moved);
    r.set(f(10), Entry::Piece(f(3)));
    r.set(f(11), Entry::Piece(f(3)));
    r.set(f(12), merged(&[4, 5]));
    r.set(f(13), fill(&[], &[0]));
    r.set(f(6), Entry::Kept);
    r.set(f(7), Entry::Kept);
    r.set(f(8), Entry::Kept);
    r.set(f(14), Entry::Moved);
    r.mark_removed(f(9));
    r
}

/// B to C, a request of two entries.
fn step2() -> Report<Role> {
    let mut r = Report::new();
    r.mark_removed(f(1));
    r.set(f(34), merged(&[2, 12]));
    r.set(f(6), Entry::Moved);
    r.set(f(7), Entry::Kept);
    r.mark_removed(f(8));
    r.set(f(10), Entry::Moved);
    r.set(f(20), Entry::Piece(f(11)));
    r.set(f(21), Entry::Piece(f(11)));
    r.mark_removed(f(13));
    r.set(f(14), Entry::Kept);
    r.set(f(31), fill(&[13], &[1]));
    r.set(f(32), fill(&[2], &[]));
    r.set(f(33), fill(&[10, 12], &[]));
    r
}

fn expected() -> Report<Role> {
    let mut r = Report::new();
    r.set(f(6), Entry::Moved);
    r.set(f(7), Entry::Kept);
    r.set(f(10), Entry::Piece(f(3)));
    r.set(f(14), Entry::Moved);
    r.set(f(20), Entry::Piece(f(3)));
    r.set(f(21), Entry::Piece(f(3)));
    r.set(f(31), fill(&[], &[0, 1]));
    r.set(f(32), fill(&[2], &[]));
    r.set(f(33), fill(&[3, 4, 5], &[]));
    r.set(f(34), merged(&[2, 4, 5]));
    for n in [1, 8, 9] {
        r.mark_removed(f(n));
    }
    r
}

fn keep_all(numbers: &[u64]) -> Report<Role> {
    keep_but(numbers, &[])
}

/// Every face kept, except those in `gone`, which have no fate yet.
fn keep_but(numbers: &[u64], gone: &[u64]) -> Report<Role> {
    let mut r = Report::new();
    for &n in numbers {
        if !gone.contains(&n) {
            r.set(f(n), Entry::Kept);
        }
    }
    r
}

/// Joins `step1` and a second step that gives every face but `gone` the fate
/// `Kept`, and then has `entries`.
fn then(gone: &[u64], entries: &[(u64, Entry<Role>)]) -> Result<Report<Role>, JoinError> {
    let mut second = keep_but(&B, gone);
    for (n, entry) in entries {
        second.set(f(*n), entry.clone());
    }
    Report::join(&step1(), &second)
}

#[test]
fn the_joined_report_by_hand() {
    assert_eq!(Report::join(&step1(), &step2()), Ok(expected()));
}

#[test]
fn the_steps_are_valid_and_so_is_the_join() {
    assert_eq!(step1().check(&[faces(&A)], &faces(&B), 1), Ok(()));
    assert_eq!(step2().check(&[faces(&B)], &faces(&C), 2), Ok(()));
    let joined = Report::join(&step1(), &step2()).unwrap();
    assert_eq!(joined.check(&[faces(&A)], &faces(&C), 2), Ok(()));
}

#[test]
fn an_entity_whose_pieces_are_all_removed_is_removed() {
    let mut second = Report::new();
    for n in [1, 8, 10, 11, 13] {
        second.mark_removed(f(n));
    }
    second.set(f(34), merged(&[2, 12]));
    second.set(f(6), Entry::Moved);
    second.set(f(7), Entry::Kept);
    second.set(f(14), Entry::Kept);
    second.set(f(33), fill(&[10, 12], &[]));
    let joined = Report::join(&step1(), &second).unwrap();
    let removed: Vec<_> = joined.removed().collect();
    assert_eq!(removed, vec![f(1), f(3), f(8), f(9)]);
    let result = faces(&[6, 7, 14, 33, 34]);
    assert_eq!(joined.check(&[faces(&A)], &result, 1), Ok(()));
}

#[test]
fn keeping_everything_changes_nothing() {
    let first = step1();
    assert_eq!(Report::join(&keep_all(&A), &first), Ok(first.clone()));
    assert_eq!(Report::join(&first, &keep_all(&B)), Ok(first));
    let joined = expected();
    assert_eq!(Report::join(&keep_all(&A), &joined), Ok(joined.clone()));
    assert_eq!(Report::join(&joined, &keep_all(&C)), Ok(joined));
}

#[test]
fn a_piece_of_a_merged_entity_is_merged_from_the_same_ones() {
    let joined = then(
        &[12],
        &[(40, Entry::Piece(f(12))), (41, Entry::Piece(f(12)))],
    )
    .unwrap();
    assert_eq!(joined.entry(f(40)), Some(&merged(&[4, 5])));
    assert_eq!(joined.entry(f(41)), Some(&merged(&[4, 5])));
    let fates = joined.fates();
    assert_eq!(fates[&f(4)], [Fate::InPieces].into());
    assert_eq!(fates[&f(5)], [Fate::InPieces].into());
    let result = faces(&[1, 2, 6, 7, 8, 10, 11, 13, 14, 40, 41]);
    assert_eq!(joined.check(&[faces(&A)], &result, 1), Ok(()));
}

#[test]
fn a_merge_of_a_piece_names_the_whole_entity() {
    let joined = then(&[2, 10], &[(40, merged(&[2, 10]))]).unwrap();
    assert_eq!(joined.entry(f(40)), Some(&merged(&[2, 3])));
    assert_eq!(joined.entry(f(11)), Some(&Entry::Piece(f(3))));
    let fates = joined.fates();
    assert_eq!(fates[&f(2)], [Fate::Merged].into());
    assert_eq!(fates[&f(3)], [Fate::InPieces].into());
    let result = faces(&[1, 6, 7, 8, 11, 12, 13, 14, 40]);
    assert_eq!(joined.check(&[faces(&A)], &result, 1), Ok(()));
}

#[test]
fn pieces_merged_again_are_one_piece() {
    let joined = then(&[10, 11], &[(40, merged(&[10, 11]))]).unwrap();
    assert_eq!(joined.entry(f(40)), Some(&Entry::Piece(f(3))));
    assert_eq!(joined.fates()[&f(3)], [Fate::InPieces].into());
}

#[test]
fn what_the_first_step_made_is_still_made() {
    // Kept, moved and in pieces.
    let joined = then(&[], &[]).unwrap();
    assert_eq!(joined.entry(f(13)), Some(&fill(&[], &[0])));
    let joined = then(&[], &[(13, Entry::Moved)]).unwrap();
    assert_eq!(joined.entry(f(13)), Some(&fill(&[], &[0])));
    let joined = then(
        &[13],
        &[(40, Entry::Piece(f(13))), (41, Entry::Piece(f(13)))],
    )
    .unwrap();
    assert_eq!(joined.entry(f(13)), None);
    assert_eq!(joined.entry(f(40)), Some(&fill(&[], &[0])));
    assert_eq!(joined.entry(f(41)), Some(&fill(&[], &[0])));
}

#[test]
fn moved_entities_that_were_changed_before_keep_their_entry() {
    let joined = then(&[], &[(10, Entry::Moved), (12, Entry::Moved)]).unwrap();
    assert_eq!(joined.entry(f(10)), Some(&Entry::Piece(f(3))));
    assert_eq!(joined.entry(f(12)), Some(&merged(&[4, 5])));
}

/// A hole: the first step extrudes a tool, with no operands, and the second
/// cuts the plate (faces 1 and 2, the top and a side) with it. The plate is
/// added to the first report as it is.
#[test]
fn a_tool_made_on_the_way_leaves_only_what_it_made() {
    let plate = faces(&[1, 2]);
    let mut tool = Report::new();
    tool.set(f(10), made(Role::Wall, &[], &[0]));
    tool.set(f(11), made(Role::Cap, &[], &[]));
    tool.set(f(12), made(Role::Cap, &[], &[]));
    assert_eq!(tool.check(&[], &faces(&[10, 11, 12]), 1), Ok(()));

    let mut cut = Report::new();
    cut.set(f(2), Entry::Kept);
    cut.set(f(20), Entry::Piece(f(1)));
    cut.set(f(21), Entry::Piece(f(10)));
    // The rim, where the top meets the wall.
    cut.set(e(30), made(Role::Fill, &[1, 10], &[]));
    cut.mark_removed(f(11));
    cut.mark_removed(f(12));

    // Without the plate, the second step starts from more than the first left.
    assert_eq!(
        Report::join(&tool, &cut),
        Err(JoinError::Second(ReportError::UnknownSource {
            entity: e(30),
            source: f(1)
        }))
    );

    for entity in plate.iter() {
        tool.set(entity, Entry::Kept);
    }
    let joined = Report::join(&tool, &cut).unwrap();
    let mut want = Report::new();
    want.set(f(2), Entry::Kept);
    want.set(f(20), Entry::Piece(f(1)));
    want.set(f(21), made(Role::Wall, &[], &[0]));
    want.set(e(30), made(Role::Fill, &[1], &[0]));
    assert_eq!(joined, want);
    let mut result = faces(&[2, 20, 21]);
    result.insert(e(30));
    assert_eq!(joined.check(&[plate], &result, 1), Ok(()));
}

#[test]
fn merging_what_the_first_step_made() {
    assert_eq!(
        then(&[13, 2], &[(40, merged(&[13, 2]))]),
        Err(JoinError::MergedFromMade {
            entity: f(40),
            source: f(13)
        })
    );
    // The first entity, and its first made source.
    let mut first = keep_all(&[1]);
    for n in [5, 6, 7] {
        first.set(f(n), fill(&[], &[0]));
    }
    let mut second = Report::new();
    second.set(f(21), merged(&[1, 5]));
    second.set(f(20), merged(&[6, 7]));
    assert_eq!(
        Report::join(&first, &second),
        Err(JoinError::MergedFromMade {
            entity: f(20),
            source: f(6)
        })
    );
    // Any fault of the second report comes before it.
    second.mark_removed(f(99));
    assert_eq!(
        Report::join(&first, &second),
        Err(JoinError::Second(ReportError::RemovedNotOperand {
            entity: f(99)
        }))
    );
    // What to say instead.
    let mut second = keep_but(&B, &[2, 13]);
    second.set(f(40), fill(&[13, 2], &[]));
    second.mark_removed(f(2));
    second.mark_removed(f(13));
    let joined = Report::join(&step1(), &second).unwrap();
    assert_eq!(joined.entry(f(40)), Some(&fill(&[2], &[0])));
    assert_eq!(joined.fates()[&f(2)], [Fate::Removed].into());
}

#[test]
fn a_second_report_that_does_not_follow_from_the_first() {
    let second = |error| Err(JoinError::Second(error));
    // Face 5 was merged by the first step, so it is not there to keep.
    assert_eq!(
        then(&[], &[(5, Entry::Kept)]),
        second(ReportError::NotAnOperand { entity: f(5) })
    );
    let unknown = second(ReportError::UnknownSource {
        entity: f(40),
        source: f(99),
    });
    assert_eq!(then(&[], &[(40, Entry::Piece(f(99)))]), unknown);
    assert_eq!(then(&[], &[(40, fill(&[99], &[]))]), unknown);
    assert_eq!(then(&[2], &[(40, merged(&[2, 99]))]), unknown);

    let mut report = keep_all(&B);
    report.mark_removed(f(99));
    assert_eq!(
        Report::join(&step1(), &report),
        second(ReportError::RemovedNotOperand { entity: f(99) })
    );
    // Forgotten is not removed.
    assert_eq!(
        then(&[10], &[]),
        second(ReportError::NoFate { entity: f(10) })
    );
    // Face 10 is a piece of 3, and so would 40 be: the join would hide this.
    assert_eq!(
        then(&[], &[(40, Entry::Piece(f(10)))]),
        second(ReportError::MixedFates {
            entity: f(10),
            first: Fate::Kept,
            second: Fate::InPieces
        })
    );
}

#[test]
fn a_first_report_that_contradicts_itself() {
    let mut first = step1();
    first.mark_removed(f(1));
    let mixed = JoinError::First(ReportError::MixedFates {
        entity: f(1),
        first: Fate::Kept,
        second: Fate::Removed,
    });
    assert_eq!(Report::join(&first, &keep_all(&B)), Err(mixed.clone()));
    // The second is wrong as well, for the first comes first.
    assert_eq!(Report::join(&first, &Report::new()), Err(mixed));
}

/// What a join can't see without the bodies, the check of the answer finds.
#[test]
fn the_final_check_finds_a_reused_id_and_a_forgotten_entity() {
    let mut first = keep_all(&[1]);
    first.mark_removed(f(9));
    let mut second = keep_all(&[1]);
    second.set(f(9), fill(&[], &[]));
    assert_eq!(second.check(&[faces(&[1])], &faces(&[1, 9]), 0), Ok(()));
    let joined = Report::join(&first, &second).unwrap();
    assert_eq!(
        joined.check(&[faces(&[1, 9])], &faces(&[1, 9]), 0),
        Err(ReportError::NewEntityReusesId { entity: f(9) })
    );

    let joined = Report::join(&keep_all(&[1]), &keep_all(&[1])).unwrap();
    assert_eq!(
        joined.check(&[faces(&[1, 2])], &faces(&[1]), 0),
        Err(ReportError::NoFate { entity: f(2) })
    );
}

/// A forgotten operand entity that the first report names as a source is not
/// an operand to the join, so the first report fails.
#[test]
fn a_forgotten_entity_named_as_a_source_fails_the_first_report() {
    let mut first = Report::new();
    first.set(f(5), fill(&[1], &[]));
    let second = keep_all(&[5]);
    assert_eq!(
        Report::join(&first, &second),
        Err(JoinError::First(ReportError::UnknownSource {
            entity: f(5),
            source: f(1)
        }))
    );
    first.mark_removed(f(1));
    let joined = Report::join(&first, &second).unwrap();
    assert_eq!(joined.check(&[faces(&[1])], &faces(&[5]), 0), Ok(()));
}

/// IDs are unique in a body, so only a report made by hand can do this.
#[test]
fn an_id_the_first_step_used_twice_is_found_with_the_second_report() {
    let mut first = Report::new();
    first.set(e(100), fill(&[], &[]));
    first.set(f(100), fill(&[], &[]));
    let mut second: Report<Role> = Report::new();
    second.set(e(100), Entry::Kept);
    second.set(f(100), Entry::Kept);
    assert_eq!(
        Report::join(&first, &second),
        Err(JoinError::Second(ReportError::SharedOperandId {
            entity: f(100)
        }))
    );
}

/// The request's length is not known here, so no index is out of range.
#[test]
fn request_indices_have_no_bound_in_a_join() {
    let first = keep_all(&[1]);
    let mut second = keep_all(&[1]);
    second.set(f(2), fill(&[], &[usize::MAX]));
    assert_eq!(Report::join(&first, &second), Ok(second.clone()));
    assert_eq!(Report::join(&second, &keep_all(&[1, 2])), Ok(second));
}

#[test]
fn join_errors_say_which_report_and_entity() {
    fn text<T: std::error::Error>(error: T) -> String {
        error.to_string().to_lowercase()
    }
    let inner = ReportError::NoFate { entity: f(31) };
    let first = text(JoinError::First(inner.clone()));
    assert!(first.contains("first") && first.contains("face 31"));
    let second = text(JoinError::Second(inner));
    assert!(second.contains("second") && second.contains("face 31"));
    let made = text(JoinError::MergedFromMade {
        entity: f(40),
        source: f(13),
    });
    assert!(made.contains("face 40") && made.contains("face 13"));
}

#[test]
fn roles_of_different_types_join_after_mapping() {
    let mut first = Report::new();
    first.set(f(10), made('c', &[1], &[0]));
    first.set(f(1), Entry::Kept);
    let mut second = Report::new();
    second.set(f(1), Entry::Kept);
    second.set(f(10), Entry::Kept);
    second.set(f(20), made(7u8, &[10], &[]));
    let joined = Report::join(&first.map_roles(u32::from), &second.map_roles(u32::from));
    let mut want = Report::new();
    want.set(f(1), Entry::Kept);
    want.set(f(10), made(u32::from('c'), &[1], &[0]));
    want.set(f(20), made(7, &[1], &[0]));
    assert_eq!(joined, Ok(want));
}

/// Numbers from a linear congruential generator.
struct Random(u64);

impl Random {
    fn below(&mut self, n: usize) -> usize {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((self.0 >> 33) as usize) % n
    }
}

/// A valid random step from `faces`, and the faces after it. Those in `made`
/// are never merged; new ones that were made, or are pieces of those, join it.
fn random_step(
    faces: &[u64],
    made: &mut BTreeSet<u64>,
    next: &mut u64,
    random: &mut Random,
) -> (Report<Role>, Vec<u64>) {
    let mut report = Report::new();
    let mut after = Vec::new();
    let mut partner = None;
    for &n in faces {
        let mut new = |after: &mut Vec<u64>| {
            *next += 1;
            after.push(*next);
            *next
        };
        match random.below(6) {
            0 => {
                report.set(f(n), Entry::Kept);
                after.push(n);
            }
            1 => {
                report.set(f(n), Entry::Moved);
                after.push(n);
            }
            2 => {
                report.mark_removed(f(n));
            }
            3 if !made.contains(&n) => match partner.take() {
                None => partner = Some(n),
                Some(other) => {
                    report.set(f(new(&mut after)), merged(&[other, n]));
                    // Sometimes part of one is left over.
                    if random.below(2) == 0 {
                        report.set(f(new(&mut after)), Entry::Piece(f(n)));
                    }
                }
            },
            pieces => {
                for _ in 2..pieces {
                    let piece = new(&mut after);
                    report.set(f(piece), Entry::Piece(f(n)));
                    if made.contains(&n) {
                        made.insert(piece);
                    }
                }
            }
        }
    }
    if let Some(n) = partner {
        report.set(f(n), Entry::Kept);
        after.push(n);
    }
    for _ in 0..random.below(3) {
        *next += 1;
        let from = [
            faces[random.below(faces.len())],
            faces[random.below(faces.len())],
        ];
        report.set(f(*next), fill(&from, &[random.below(4)]));
        made.insert(*next);
        after.push(*next);
    }
    (report, after)
}

#[test]
fn random_chains_join_the_same_either_way() {
    let mut random = Random(12345);
    let mut chains = 0;
    for _ in 0..2000 {
        let start: Vec<u64> = (1..=8).collect();
        let (mut made, mut next) = (BTreeSet::new(), 100);
        let (a, one) = random_step(&start, &mut made, &mut next, &mut random);
        if one.is_empty() {
            continue;
        }
        // What the first step made counts as made in the second as well, so
        // no join of any two steps merges it.
        let (b, two) = random_step(&one, &mut made, &mut next, &mut random);
        if two.is_empty() {
            continue;
        }
        let (c, three) = random_step(&two, &mut made, &mut next, &mut random);
        assert_eq!(a.check(&[faces(&start)], &faces(&one), 4), Ok(()));
        assert_eq!(b.check(&[faces(&one)], &faces(&two), 4), Ok(()));
        assert_eq!(c.check(&[faces(&two)], &faces(&three), 4), Ok(()));

        let ab = Report::join(&a, &b).unwrap();
        assert_eq!(ab.check(&[faces(&start)], &faces(&two), 4), Ok(()));
        let bc = Report::join(&b, &c).unwrap();
        let left = Report::join(&ab, &c).unwrap();
        assert_eq!(left.check(&[faces(&start)], &faces(&three), 4), Ok(()));
        assert_eq!(left, Report::join(&a, &bc).unwrap());
        chains += 1;
    }
    assert!(chains > 1900, "{chains}");
}
