use super::*;
use crate::edge_contacts::Lie;
use crate::{BooleanFault, BooleanOptions, InvalidOperandCause, check_operands};
use topology::{GeometricError, StableId};

fn overlapping() -> Case {
    let first = boxed(&world(), [0.0; 3], [8.0; 3]);
    let second = boxed(&world(), [5.0, 4.0, 6.0], [13.0; 3]);
    Case::new([&first, &second])
}

/// The choices of a union, with those for what is outside and what is inside
/// each operand set by hand.
fn by_hand(case: &Case, choices: [[Choice; 2]; 2]) -> [Vec<ChosenGroup>; 2] {
    let mut chosen = case.chosen(Operation::Union);
    for (groups, [outside, inside]) in chosen.iter_mut().zip(choices) {
        for group in groups {
            let is_out = group.choice == Choice::Keep;
            group.choice = if is_out { outside } else { inside };
        }
    }
    chosen
}

fn error(found: Result<Assembled, AssembleError>) -> AssembleError {
    match found {
        Err(error) => error,
        Ok(made) => panic!("{:?}", counts(&made.body)),
    }
}

#[test]
fn an_arc_with_four_kept_sides_is_not_a_manifold() {
    let case = overlapping();
    let chosen = by_hand(&case, [[Choice::Keep; 2]; 2]);
    let at = case.arcs[0].names.to_vec();
    let want = AssembleError::Fault(BooleanFault::NonManifoldResult { at });
    assert_eq!(error(case.with(&chosen)), want);
}

#[test]
fn an_arc_with_sides_that_do_not_pair_is_an_error() {
    use Choice::{Drop, Keep, TurnOver};
    let case = overlapping();
    for (choices, kept) in [
        ([[Keep, Drop], [Drop, Drop]], 1),
        ([[Drop, Drop], [Drop, TurnOver]], 1),
        ([[Keep, Keep], [Keep, Drop]], 3),
        // Both of one operand.
        ([[Keep, Keep], [Drop, Drop]], 2),
        // The two run the same way: neither, or the wrong one, is turned over.
        ([[Keep, Drop], [Drop, Keep]], 2),
        ([[Keep, Drop], [TurnOver, Drop]], 2),
        ([[TurnOver, Drop], [Drop, TurnOver]], 2),
    ] {
        let faces = case.arcs[0].names;
        let want = AssembleError::Unpaired { faces, kept };
        assert_eq!(error(case.with(&by_hand(&case, choices))), want);
    }
    // Both turned over is the union inside out.
    let made = case.with(&by_hand(&case, [[TurnOver, Drop]; 2])).unwrap();
    assert!((measures(&made.body, 1016.0)[0] + 992.0).abs() < 1e-6);
}

// Only the first's two sides stay beside an overlap, and then none of the second's.
#[test]
fn an_arc_beside_an_overlap_with_three_kept_sides_does_not_pair() {
    use Choice::{Drop, Keep};
    let mut case = overlapping();
    let on = Lie::On { same: true };
    case.arcs[0].sides = Some([[on, Lie::Outside]; 2]);
    let faces = case.arcs[0].names;
    let want = AssembleError::Unpaired { faces, kept: 3 };
    let chosen = by_hand(&case, [[Keep, Keep], [Keep, Drop]]);
    assert_eq!(error(case.with(&chosen)), want);
}

#[test]
fn every_face_must_have_a_choice_and_a_group_only_one() {
    let case = overlapping();
    for side in [0, 1] {
        let whole = case.chosen(Operation::Union);
        let names = |faces: &[Handle<Face>]| -> Vec<StableId> {
            let body = &case.splits[side].body;
            let own = |&f: &Handle<Face>| body.parents(topology::Entity::Face(f)).unwrap().first();
            faces
                .iter()
                .map(|f| {
                    own(f)
                        .copied()
                        .unwrap_or_else(|| body.faces().id(*f).unwrap())
                })
                .collect()
        };
        let mut chosen = whole.clone();
        let gone = chosen[side].remove(0);
        let AssembleError::NoChoice { face } = error(case.with(&chosen)) else {
            panic!("a face without a choice was let through");
        };
        assert!(names(&gone.group.faces).contains(&face.id));

        let mut chosen = whole.clone();
        let mut part = chosen[side][0].clone();
        let face = chosen[side][0].group.faces.remove(0);
        part.group.faces = vec![face];
        part.choice = match part.choice {
            Choice::Keep => Choice::Drop,
            _ => Choice::Keep,
        };
        chosen[side].push(part);
        let found = error(case.with(&chosen));
        let AssembleError::Torn { faces } = found else {
            panic!("{found:?}");
        };
        assert!(faces.iter().any(|f| f.id == names(&[face])[0]));
        assert_ne!(faces[0], faces[1]);
    }
}

// The shells of an operand can be kept as they are and turned over side by side.
#[test]
fn each_group_is_kept_or_turned_over_on_its_own() {
    let mut body = boxed(&world(), [0.0; 3], [8.0; 3]).body;
    let small = boxed(&world(), [20.0; 3], [22.0; 3]).body;
    body.copy_from_with_new_ids(&small).unwrap();
    let far = boxed(&world(), [30.0; 3], [33.0; 3]).body;
    for flipped in [false, true] {
        let pair = if flipped {
            [&far, &body]
        } else {
            [&body, &far]
        };
        let case = Case::build(on_one_source(pair, 0), None).unwrap();
        let mut chosen = case.chosen(Operation::Union);
        chosen[usize::from(flipped)][1].choice = Choice::TurnOver;
        let made = case.with(&chosen).unwrap();
        made.body.validate(tolerance()).unwrap();
        let volume = measures(&made.body, 600.0)[0];
        assert!((volume - (512.0 - 8.0 + 27.0)).abs() < 1e-6);
    }
}

#[test]
fn bodies_that_are_inside_out_are_refused_before() {
    for side in [0, 1] {
        let mut bodies = overlapping().bodies;
        bodies[side].invert().unwrap();
        let [first, second] = bodies;
        let options = BooleanOptions::default().with_tolerance(tolerance());
        let error = check_operands(first, second, options).err().unwrap();
        let BooleanFault::InvalidOperand { cause } = error.fault() else {
            panic!("{error}");
        };
        let InvalidOperandCause::Invalid { operand, error } = cause else {
            panic!("{cause}");
        };
        assert_eq!(*operand, SIDES[side]);
        assert!(matches!(error, GeometricError::ShellInsideOut { .. }));
    }
}

#[test]
fn operands_whose_ids_do_not_fit_together_are_an_error_where_both_are_kept() {
    let first = boxed(&world(), [0.0; 3], [8.0; 3]).body;
    let second = boxed(&world(), [5.0, 4.0, 6.0], [13.0; 3]).body;
    let case = Case::build([first, second], None).unwrap();
    for operation in OPERATIONS {
        let found = error(case.make(operation));
        assert!(
            matches!(
                found,
                AssembleError::Locate(LocateError::Topology(TopologyError::IdNotFresh { .. }))
            ),
            "{found:?}"
        );
    }
}

/// The error of a body whose IDs mean something else in the other.
fn assert_ids_clash(found: Result<Assembled, AssembleError>, what: &str) {
    let found = error(found);
    let AssembleError::Locate(LocateError::Topology(TopologyError::IdNotFresh { .. })) = found
    else {
        panic!("{what}: {found:?}");
    };
}

/// Makes everything of the cube of 8 and `other`, which has the volume `size`,
/// touches the cube at most in a point and is all in it or all out of it. Each has
/// an ID source of its own, so that one number can name a vertex of both.
fn assert_own_sources(other: impl Fn() -> Body, size: f64, within: bool) {
    for order in [0, 1] {
        let mut pair = [boxed(&world(), [0.0; 3], [8.0; 3]).body, other()];
        pair.rotate_left(order);
        let case = Case::build(pair, None).unwrap();
        assert!(case.arcs.is_empty());
        for operation in OPERATIONS {
            let what = format!("{within} {order} {operation:?}");
            let volume = match (operation, within, order) {
                (Operation::Union, true, _) | (Operation::Subtraction, false, 0) => 512.0,
                (Operation::Intersection, true, _) | (Operation::Subtraction, false, _) => size,
                (Operation::Intersection, false, _) | (Operation::Subtraction, true, 1) => 0.0,
                (Operation::Union, false, _) | (Operation::Subtraction, true, _) => {
                    assert_ids_clash(case.make(operation), &what);
                    continue;
                }
            };
            let made = case.make(operation);
            let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
            assert_sound(&case, &made, false);
            let want = if volume == 0.0 { NOTHING } else { BOX };
            assert_eq!(counts(&made.body), want, "{what}");
            let found = measures(&made.body, 520.0)[0];
            assert!((found - volume).abs() < 1e-5, "{what}: {found}");
        }
    }
}

#[test]
fn a_corner_on_a_face_is_judged_by_what_is_kept_if_each_operand_has_its_own_ids() {
    for rises in [true, false] {
        let place = touching::on_its_corner(&world(), [3.0, 5.0, 8.0], rises);
        let other = || boxed(&place, [0.0; 3], [1.0, 2.0, 3.0]).body;
        assert_own_sources(other, 6.0, !rises);
    }
}

#[test]
fn what_one_operand_alone_gives_needs_no_ids_that_fit_the_other() {
    for (low, within) in [([3.0; 3], true), ([9.0; 3], false)] {
        let high = low.map(|x| x + 2.0);
        assert_own_sources(|| boxed(&world(), low, high).body, 8.0, within);
    }
}
