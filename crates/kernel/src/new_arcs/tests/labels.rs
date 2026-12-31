//! The count of arcs by the labels of the contacts, and the faces that are on
//! one another.

use super::*;
use crate::edge_contacts::{EdgeContact, Lie, labelled_contacts};
use crate::extrude_solid;

type Contacts = (Vec<NewVertex>, Vec<EdgeContact>);

fn labelled(a: &Body, b: &Body) -> Contacts {
    labelled_contacts(a, b, tolerance(), |_, _| Ok(())).unwrap()
}

fn cube() -> Body {
    boxed([0.0; 3], [8.0; 3])
}

fn odd(a: &Body, b: &Body, (vertices, contacts): &Contacts) -> bool {
    match new_arcs(a, b, (vertices, contacts), tolerance()) {
        Ok(_) => false,
        Err(NewArcError::OddVertex { .. }) => true,
        Err(error) => panic!("{error:?}"),
    }
}

/// A box on the top, one sunk flush into it, and one flush over a corner.
fn flush() -> [Body; 3] {
    [
        boxed([2.0, 2.0, 8.0], [6.0, 6.0, 12.0]),
        boxed([2.0, 2.0, 4.0], [6.0, 6.0, 8.0]),
        boxed([4.0, 4.0, 4.0], [12.0, 12.0, 8.0]),
    ]
}

#[test]
fn flush_boxes_have_an_even_count_at_every_vertex() {
    for other in flush().iter().chain([&cube()]) {
        let (a, b) = pair(&cube(), other);
        for (a, b) in [(&a, &b), (&b, &a)] {
            assert!(!odd(a, b, &labelled(a, b)));
        }
    }
}

#[test]
fn a_vertex_of_a_flush_corner_has_two_contacts_and_an_arc() {
    let (a, b) = pair(&cube(), &flush()[2]);
    let (vertices, contacts) = labelled(&a, &b);
    let corner = (0..vertices.len())
        .find(|&i| (vertices[i].position - p([8.0, 4.0, 8.0])).length() < T)
        .unwrap();
    let ends = contacts.iter().flat_map(|c| c.ends);
    assert_eq!(ends.filter(|&end| end == corner).count(), 2);
    let arcs = new_arcs(&a, &b, (&vertices, &contacts), tolerance()).unwrap();
    let ends = arcs.iter().flat_map(|arc| arc.ends.into_iter().flatten());
    assert_eq!(ends.filter(|&end| end == corner).count(), 1);
}

// Left out, a contact is also no longer kept off the arcs of its faces, so it
// is missed by the count or by the arc that then runs along it.
#[test]
fn a_contact_that_is_left_out_is_an_error() {
    for other in flush() {
        let (a, b) = pair(&cube(), &other);
        let (vertices, contacts) = labelled(&a, &b);
        for i in 0..contacts.len() {
            let mut left = contacts.clone();
            left.remove(i);
            let found = new_arcs(&a, &b, (&vertices, &left), tolerance());
            assert!(found.is_err(), "{i}");
        }
    }
}

// The line that the contact covered is where two faces cross, and its middle is
// on the boundary of both. The count does not see it: every label of these
// contacts is `On`, which neither sum counts.
#[test]
fn a_contact_left_out_between_a_box_and_its_copy_has_its_middle_on_a_boundary() {
    let (a, b) = pair(&cube(), &cube());
    let (vertices, contacts) = labelled(&a, &b);
    assert!(!contacts.is_empty());
    for i in 0..contacts.len() {
        let mut left = contacts.clone();
        left.remove(i);
        let found = new_arcs(&a, &b, (&vertices, &left), tolerance());
        assert!(
            matches!(found, Err(NewArcError::MidpointOnBoundary { .. })),
            "{i}: {found:?}"
        );
    }
}

// A side that is on the other body is counted by neither sum.
#[test]
fn a_contact_that_is_not_counted_leaves_an_odd_count() {
    for other in flush() {
        let (a, b) = pair(&cube(), &other);
        let (vertices, contacts) = labelled(&a, &b);
        for i in 0..contacts.len() {
            let mut uncounted = contacts.clone();
            uncounted[i].sides = [[Lie::On { same: true }; 2]; 2];
            assert!(odd(&a, &b, &(vertices.clone(), uncounted)), "{i}");
        }
    }
}

/// Every contact of every flush box with each `On` side of the operands in
/// `sides` read as `read` leaves an odd count.
#[track_caller]
fn assert_misread_is_odd(sides: &[usize], read: Lie, others: &[Body]) {
    for other in others {
        let (a, b) = pair(&cube(), other);
        let (vertices, contacts) = labelled(&a, &b);
        for i in 0..contacts.len() {
            let mut wrong = contacts.clone();
            for &side in sides {
                for label in &mut wrong[i].sides[side] {
                    if matches!(label, Lie::On { .. }) {
                        *label = read;
                    }
                }
            }
            assert!(odd(&a, &b, &(vertices.clone(), wrong)), "{i}");
        }
    }
}

// Only the count of the `Outside` labels sees this.
#[test]
fn an_overlap_read_as_outside_leaves_an_odd_count() {
    for sides in [&[0][..], &[1], &[0, 1]] {
        assert_misread_is_odd(sides, Lie::Outside, &flush());
    }
}

// Only the count of the `Inside` labels sees this.
#[test]
fn an_overlap_read_as_inside_leaves_an_odd_count() {
    for sides in [&[0][..], &[1]] {
        assert_misread_is_odd(sides, Lie::Inside, &flush());
    }
}

#[test]
fn a_contact_with_one_vertex_at_both_ends_counts_twice_there() {
    let (a, b) = cube_pair();
    let (vertices, contacts) = labelled(&a, &b);
    assert!(contacts.is_empty());
    let face = a.faces().iter().next().unwrap().0;
    let found = (0, a.faces().id(face).unwrap(), a.faces().id(face).unwrap());
    let ring = EdgeContact {
        ends: [0, 0],
        of: [crate::edge_contacts::Place::In(face); 2],
        crosses: true,
        sides: [[Lie::Inside, Lie::Outside]; 2],
        on: [None; 4],
        range: None,
        found,
    };
    assert!(!odd(&a, &b, &(vertices, vec![ring])));
}

/// The cube with its top in two faces, parted at x = 4.
fn parted() -> Body {
    let corners = [[0.0, 0.0], [8.0, 0.0], [8.0, 8.0], [4.0, 8.0], [0.0, 8.0]];
    let at = |i: usize| {
        let [x, z] = corners[i % 5];
        p([x, 0.0, z])
    };
    let curves = (0..5)
        .map(|i| Line::between(at(i), at(i + 1), tolerance()).unwrap())
        .map(ProfileCurve::Line)
        .collect();
    let profile = Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
    let by = Vector3::new(0.0, 8.0, 0.0);
    let made = extrude_solid(&profile, by, tolerance(), IdSource::new()).unwrap();
    pair(made.body(), made.body()).0
}

#[test]
fn a_line_inside_an_overlap_is_on_it_on_both_sides_of_both() {
    let (a, b) = pair(&parted(), &flush()[0]);
    for (a, b) in [(&a, &b), (&b, &a)] {
        let found = labelled(a, b);
        let line: Vec<_> = found
            .1
            .iter()
            .filter(|c| {
                c.ends
                    .into_iter()
                    .all(|end| (found.0[end].position.x - 4.0).abs() < T)
            })
            .collect();
        assert_eq!(line.len(), 1);
        assert_eq!(line[0].sides, [[Lie::On { same: false }; 2]; 2]);
        assert!(line[0].crosses);
        assert_eq!(line[0].on.iter().flatten().count(), 2);
        assert!(!odd(a, b, &found));
    }
}

// The bottom of the block is tilted about its diagonal, so the planes cross in
// a line that runs over the overlap, inside both faces and on no edge.
#[test]
fn faces_that_are_on_one_another_have_no_arc_of_their_planes() {
    let z = Vector3::new(-0.99 * T / 4.0, 0.99 * T / 4.0, 1.0);
    let x = Vector3::new(1.0, 0.0, 0.99 * T / 4.0);
    let place = Frame::new(p([2.0, 2.0, 8.0]), z, x, tolerance()).unwrap();
    let tilted = block([4.0; 3], &place, tolerance()).unwrap().body;
    let (a, b) = pair(&cube(), &tilted);
    for (a, b) in [(&a, &b), (&b, &a)] {
        let (vertices, contacts) = labelled(a, b);
        assert!(contacts.iter().any(|c| c.on.iter().flatten().count() > 0));
        let arcs = new_arcs(a, b, (&vertices, &contacts), tolerance()).unwrap();
        for arc in arcs {
            let middle = arc.point(0.5 * (arc.from + arc.to)).unwrap();
            assert!((middle.z - 8.0).abs() > 2.0 * T, "{middle:?}");
        }
    }
}

/// The polygon with these corners in z and x, pushed along y from `from` to
/// `to`.
fn section(corners: &[[f64; 2]], from: f64, to: f64) -> Body {
    let at = |i: usize| {
        let [z, x] = corners[i % corners.len()];
        p([x, from, z])
    };
    let curves = (0..corners.len())
        .map(|i| Line::between(at(i), at(i + 1), tolerance()).unwrap())
        .map(ProfileCurve::Line)
        .collect();
    let profile = Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
    let by = Vector3::new(0.0, to - from, 0.0);
    let made = extrude_solid(&profile, by, tolerance(), IdSource::new()).unwrap();
    pair(made.body(), made.body()).0
}

/// In both orders, a face that is on one face of the other body still has arcs
/// with other faces of it: only the pair that is on one another has none.
#[track_caller]
fn assert_only_the_pair_has_no_arcs(a: &Body, b: &Body) {
    let (a, b) = pair(a, b);
    for (a, b) in [(&a, &b), (&b, &a)] {
        let (vertices, contacts) = labelled(a, b);
        let on: Vec<_> = contacts
            .iter()
            .flat_map(|c| c.on.iter().flatten())
            .collect();
        assert!(!on.is_empty());
        let arcs = new_arcs(a, b, (&vertices, &contacts), tolerance()).unwrap();
        let shares = |arc: &NewArc| {
            on.iter()
                .any(|pair| pair[0] == arc.faces[0] || pair[1] == arc.faces[1])
        };
        assert!(arcs.iter().any(shares));
    }
}

#[test]
fn a_face_that_is_on_one_face_still_has_its_arcs_with_the_others() {
    let first = [[6.0, 4.0], [6.0, 8.0], [2.0, 8.0], [2.0, 4.0]];
    let second = [
        [4.0, 5.0],
        [3.0, 5.0],
        [3.0, 4.0],
        [2.0, 4.0],
        [2.0, 3.0],
        [4.0, 3.0],
    ];
    assert_only_the_pair_has_no_arcs(&section(&first, 1.0, 3.0), &section(&second, 1.0, 2.0));
    let first = [
        [6.0, 2.0],
        [6.0, 8.0],
        [2.0, 8.0],
        [2.0, 6.0],
        [4.0, 6.0],
        [4.0, 4.0],
        [2.0, 4.0],
        [2.0, 2.0],
    ];
    let block = boxed([1.0, 1.0, 4.0 + 0.5 * T], [7.0, 5.0, 6.0 + 0.5 * T]);
    assert_only_the_pair_has_no_arcs(&section(&first, 2.0, 3.0), &block);
}
