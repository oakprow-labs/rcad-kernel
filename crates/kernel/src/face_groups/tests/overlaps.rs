//! Groups on a face of the other operand, and the labels that they are checked
//! against. The steps are taken here one by one, from `labelled_contacts`.

use super::*;
use crate::Operation::{self, Intersection, Subtraction, Union};
use crate::arc_edges::contact_edges;
use crate::edge_contacts::{keep_off, labelled_contacts};
use crate::face_groups::choose::{Choice, ChooseError, Side, choice, choose_groups};
use geometry::RigidTransform;

const OPERATIONS: [Operation; 3] = [Union, Intersection, Subtraction];

/// For each group of an operand: its side, its number of faces and its choice.
type Groups = [Vec<(Side, usize, Choice)>; 2];

/// Two operands on one ID source, split.
struct Split {
    bodies: [Body; 2],
    splits: [SplitFaces; 2],
}

fn split(solids: [&Solid; 2], turn: &Frame) -> Split {
    let ids = IdSource::new();
    let turn = RigidTransform::new(*turn);
    let bodies = solids.map(|solid| {
        let mut body = Body::new(ids.clone());
        body.copy_from_with_new_ids(&solid.body).unwrap();
        body.transform(&turn, tolerance()).unwrap();
        body
    });
    let [first, second] = &bodies;
    let (vertices, contacts) =
        labelled_contacts(first, second, tolerance(), |_, _| Ok(())).unwrap();
    let arcs = new_arcs(first, second, (&vertices, &contacts), tolerance()).unwrap();
    let mut edges = arc_edges(first, second, &arcs, tolerance()).unwrap();
    let cut = [0, 1].map(|i| split_edges(&bodies[i], SIDES[i], &vertices, tolerance()).unwrap());
    let of = [&cut[0], &cut[1]];
    edges.extend(contact_edges([first, second], of, &contacts, tolerance()).unwrap());
    let [mut a, mut b] =
        [0, 1].map(|i| split_faces(&cut[i], SIDES[i], &edges, &vertices, tolerance()).unwrap());
    keep_off(
        [first, second],
        [&mut a, &mut b],
        &contacts,
        &vertices,
        tolerance(),
    )
    .unwrap();
    Split {
        bodies,
        splits: [a, b],
    }
}

impl Split {
    fn choose(&self, operation: Operation) -> Result<Groups, ChooseError> {
        let [first, second] = &self.bodies;
        let [a, b] = &self.splits;
        let chosen = choose_groups(operation, [first, second], [a, b], tolerance())?;
        Ok(chosen.map(|groups| {
            let mut found: Vec<_> = groups
                .iter()
                .map(|c| (c.side, c.group.faces.len(), c.choice))
                .collect();
            found.sort_by_key(|group| format!("{group:?}"));
            found
        }))
    }
}

fn cube_of_8() -> Solid {
    boxed(&world(), [0.0; 3], [8.0; 3])
}

fn on_top(gap: f64) -> Solid {
    boxed(&world(), [2.0, 2.0, 8.0 + gap], [6.0, 6.0, 12.0])
}

fn pocket() -> Solid {
    boxed(&world(), [2.0, 2.0, 4.0], [6.0, 6.0, 8.0])
}

/// Upright, and turned two ways.
fn turns() -> Vec<Frame> {
    let mut places = Placements::new(5, 1.0, tolerance()).unwrap();
    let mut turns = vec![world()];
    for _ in 0..2 {
        let at = places.general();
        let turn = Frame::new(p([0.0; 3]), at.z_axis(), at.x_axis(), tolerance()).unwrap();
        turns.push(turn);
    }
    turns
}

/// The groups that have these sides and numbers of faces.
fn want(operation: Operation, groups: [&[(Side, usize)]; 2]) -> Groups {
    [0, 1].map(|i| {
        let operand = SIDES[i];
        let mut found: Vec<_> = groups[i]
            .iter()
            .map(|&(side, faces)| (side, faces, choice(operation, operand, side)))
            .collect();
        found.sort_by_key(|group| format!("{group:?}"));
        found
    })
}

#[test]
fn every_group_of_a_box_on_a_cube_and_of_a_flush_pocket_is_on_its_side() {
    use Side::{Inside, OnOpposite, OnSame, Outside};
    let cube = cube_of_8();
    let copy = vec![(OnSame, 1); 6];
    for (other, groups) in [
        (
            on_top(0.0),
            [
                vec![(OnOpposite, 1), (Outside, 6)],
                vec![(OnOpposite, 1), (Outside, 5)],
            ],
        ),
        (
            pocket(),
            [
                vec![(OnSame, 1), (Outside, 6)],
                vec![(OnSame, 1), (Inside, 5)],
            ],
        ),
        (cube_of_8(), [copy.clone(), copy.clone()]),
    ] {
        for (number, turn) in turns().iter().enumerate() {
            let made = split([&cube, &other], turn);
            for operation in OPERATIONS {
                let found = made.choose(operation).unwrap();
                let groups = [&groups[0][..], &groups[1][..]];
                assert_eq!(
                    found,
                    want(operation, groups),
                    "{operation:?} turn {number}"
                );
            }
        }
    }
}

#[test]
fn a_box_is_on_the_top_only_strictly_under_the_tolerance_from_it() {
    use Side::{OnOpposite, Outside};
    for (gap, on) in [
        (0.5 * T, true),
        (T * 63.0 / 64.0, true),
        (T, false),
        (T * 65.0 / 64.0, false),
    ] {
        let found = split([&cube_of_8(), &on_top(gap)], &world()).choose(Union);
        let sides = found.unwrap().map(|groups| {
            let on = groups.iter().filter(|group| group.0 == OnOpposite).count();
            let outside = groups.iter().filter(|group| group.0 == Outside).count();
            [on, outside]
        });
        let each = if on { [1, 1] } else { [0, 1] };
        assert_eq!(sides, [each; 2], "gap {}", gap / T);
    }
}

/// Whether the choices of `operand` tell the two sides apart.
fn told_apart(operation: Operation, operand: usize, [one, two]: [Side; 2]) -> bool {
    let choose = |side| choice(operation, SIDES[operand], side);
    operation != Subtraction || choose(one) != choose(two)
}

// A contact whose overlap was read as outside: the parity count passes it for a
// box and its copy.
#[test]
fn a_label_read_as_outside_where_faces_are_on_one_another_is_an_error() {
    let cube = cube_of_8();
    for other in [on_top(0.0), pocket(), cube_of_8()] {
        let mut made = split([&cube, &other], &world());
        for operand in [0, 1] {
            for arc in 0..made.splits[operand].labels.len() {
                for end in [0, 1] {
                    let was = made.splits[operand].labels[arc].1;
                    let Lie::On { same } = was[end] else {
                        continue;
                    };
                    made.splits[operand].labels[arc].1[end] = Lie::Outside;
                    let side = if same { Side::OnSame } else { Side::OnOpposite };
                    for operation in OPERATIONS {
                        let found = made.choose(operation);
                        let seen = told_apart(operation, operand, [side, Side::Outside]);
                        match found {
                            Err(ChooseError::Mislabelled {
                                label, side: of, ..
                            }) if seen => {
                                assert_eq!((label, of), (Side::Outside, side));
                            }
                            Ok(_) if !seen => {}
                            found => panic!("{operation:?} {operand} {arc} {end}: {found:?}"),
                        }
                    }
                    made.splits[operand].labels[arc].1 = was;
                }
            }
        }
    }
}

#[test]
fn labels_left_and_right_the_wrong_way_round_are_an_error_that_names_the_face() {
    let cube = cube_of_8();
    for other in [on_top(0.0), pocket()] {
        let mut made = split([&cube, &other], &world());
        for operand in [0, 1] {
            for arc in 0..made.splits[operand].labels.len() {
                let (halfedge, [left, right]) = made.splits[operand].labels[arc];
                assert_ne!(left, right);
                made.splits[operand].labels[arc].1 = [right, left];
                let pieces = Pieces::of(&made.splits[operand]).unwrap();
                let [face, _] = pieces.beside(halfedge).unwrap();
                let face = pieces.name(face).unwrap();
                let found = made.choose(Union);
                let Err(ChooseError::Mislabelled { face: named, .. }) = found else {
                    panic!("{operand} {arc}: {found:?}");
                };
                assert_eq!(named, face);
                made.splits[operand].labels[arc].1 = [left, right];
            }
        }
    }
}

// A square bar tilted along the top of the cube, with two of its long edges in
// the top face. Those contacts cross, and no face is on another.
#[test]
fn labels_the_wrong_way_round_where_no_faces_are_on_one_another_are_an_error() {
    let cube = cube_of_8();
    let tilted = frame(&world(), [4.0, 4.0, 8.0], [1.0, 0.0, 1.0], [1.0, 0.0, -1.0]);
    let half = 2.0_f64.sqrt();
    let bar = boxed(&tilted, [-half, -2.0, -half], [half, 2.0, half]);
    let mut made = split([&cube, &bar], &world());
    for operand in [0, 1] {
        assert!(made.splits[operand].overlaps.is_empty());
        assert!(!made.splits[operand].labels.is_empty());
        for arc in 0..made.splits[operand].labels.len() {
            let (halfedge, [left, right]) = made.splits[operand].labels[arc];
            assert!(![left, right].iter().any(|l| matches!(l, Lie::On { .. })));
            assert_ne!(left, right);
            made.splits[operand].labels[arc].1 = [right, left];
            for operation in OPERATIONS {
                let found = made.choose(operation);
                assert!(
                    matches!(found, Err(ChooseError::Mislabelled { .. })),
                    "{operation:?} {operand} {arc}: {found:?}"
                );
            }
            made.splits[operand].labels[arc] = (halfedge, [left, right]);
        }
    }
}

// What is left of the outline does not part the region from the rest.
#[test]
fn a_contact_left_out_of_a_box_on_a_cube_or_a_flush_pocket_is_an_error() {
    let cube = cube_of_8();
    for other in [on_top(0.0), pocket()] {
        let mut made = split([&cube, &other], &world());
        for arc in 0..made.splits[0].arcs.len() {
            let lost = [0, 1].map(|i| {
                let split = &mut made.splits[i];
                (split.arcs.remove(arc), split.labels.remove(arc))
            });
            let found = made.choose(Union);
            assert!(
                matches!(
                    found,
                    Err(ChooseError::Groups(FaceGroupError::OneSided { .. }))
                ),
                "{arc}: {found:?}"
            );
            for (split, (halfedge, label)) in made.splits.iter_mut().zip(lost) {
                split.arcs.insert(arc, halfedge);
                split.labels.insert(arc, label);
            }
        }
    }
}

#[test]
fn a_point_on_a_face_that_is_not_listed_with_its_own_is_an_error() {
    let cube = cube_of_8();
    for other in [on_top(0.0), pocket(), cube_of_8()] {
        let mut made = split([&cube, &other], &world());
        for operand in [0, 1] {
            let listed: Vec<_> = made.splits[operand].overlaps.clone().into_iter().collect();
            assert!(!listed.is_empty());
            for (pair, same) in listed {
                made.splits[operand].overlaps.remove(&pair);
                let found = made.choose(Union);
                let Err(ChooseError::OnOther { face, on, .. }) = found else {
                    panic!("{operand}: {found:?}");
                };
                assert_eq!([face.id, on.id], pair);
                // A pair that shares only one of the two faces says nothing of
                // this.
                for another in [[pair[0], pair[0]], [pair[1], pair[1]]] {
                    made.splits[operand].overlaps.insert(another, same);
                    let found = made.choose(Union);
                    assert!(
                        matches!(found, Err(ChooseError::OnOther { .. })),
                        "{operand}: {found:?}"
                    );
                    made.splits[operand].overlaps.remove(&another);
                }
                made.splits[operand].overlaps.insert(pair, same);
            }
        }
    }
}

// The box's two points are on its top and bottom once its outline is gone. A
// subtraction drops the tool's faces either way, a union does not.
#[test]
fn a_subtraction_asks_the_two_points_of_a_group_for_one_choice_only() {
    let slab = boxed(&world(), [2.0, 2.0, 8.0], [6.0, 6.0, 9.0]);
    let mut made = split([&cube_of_8(), &slab], &world());
    made.splits[1].arcs.clear();
    made.splits[1].labels.clear();
    let found = made.choose(Union);
    assert!(
        matches!(found, Err(ChooseError::Disagree { .. })),
        "{found:?}"
    );
    let [_, tool] = made.choose(Subtraction).unwrap();
    assert_eq!(tool.len(), 1);
    assert_eq!(tool[0].2, Choice::Drop);
}

// The seam of each is on that of the other where both drums are, and the wall
// there is one group on both sides of it.
#[test]
fn drums_that_overlap_with_seams_in_line_have_their_groups() {
    use Side::{Inside, OnSame, Outside};
    let low = drum(&world(), [0.0; 3], [2.0, 3.0], 0.0);
    let high = drum(&world(), [0.0, 0.0, 1.0], [2.0, 4.0], 0.0);
    let groups: &[(Side, usize)] = &[(Outside, 2), (OnSame, 1), (Inside, 1)];
    for (number, turn) in turns().iter().enumerate() {
        let made = split([&low, &high], turn);
        for operation in OPERATIONS {
            let found = made.choose(operation).unwrap();
            let want = want(operation, [groups, groups]);
            assert_eq!(found, want, "{operation:?} turn {number}");
        }
    }
}
