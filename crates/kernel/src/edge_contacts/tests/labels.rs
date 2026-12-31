//! The labels of the faces at a contact, as seen from the other body.

use super::*;
use crate::new_arcs::new_arcs;

const IN: Lie = Lie::Inside;
const OUT: Lie = Lie::Outside;
const SAME: Lie = Lie::On { same: true };
const OPPOSITE: Lie = Lie::On { same: false };

/// The contacts of two bodies, those where faces are on one another too.
#[track_caller]
fn labelled(a: &Body, b: &Body) -> (Vec<NewVertex>, Vec<EdgeContact>) {
    labelled_contacts(a, b, tolerance(), |_, _| Ok(())).unwrap()
}

/// The labels of one operand whichever is left and whichever right.
fn either(mut sides: [Lie; 2]) -> [Lie; 2] {
    sides.sort_by_key(|side| format!("{side:?}"));
    sides
}

/// In both orders of the operands, `a` and `b` have `count` contacts, each
/// with these labels for `a` and for `b`.
#[track_caller]
fn assert_labels(a: &Body, b: &Body, count: usize, want: [[Lie; 2]; 2]) {
    let (a, b) = pair(a, b);
    for swapped in [false, true] {
        let (first, second) = if swapped { (&b, &a) } else { (&a, &b) };
        let contacts = labelled(first, second).1;
        assert_eq!(contacts.len(), count, "swapped {swapped}");
        for contact in contacts {
            let mut sides = contact.sides.map(either);
            if swapped {
                sides.reverse();
            }
            assert_eq!(sides, want.map(either), "swapped {swapped}");
            assert!(contact.crosses);
        }
    }
}

fn on_top() -> Body {
    boxed([2.0, 2.0, 8.0], [6.0, 6.0, 12.0])
}

/// Flush with the side `x = 8` from inside, and standing on the top.
fn on_top_and_flush() -> Body {
    let corners = [
        [6.0, 4.0],
        [8.0, 4.0],
        [8.0, 10.0],
        [4.0, 10.0],
        [4.0, 8.0],
        [6.0, 8.0],
    ];
    prism(&corners.map(|[x, z]| [x, 2.0, z]), [0.0, 4.0, 0.0])
}

fn sunk() -> Body {
    boxed([2.0, 2.0, 4.0], [6.0, 6.0, 8.0])
}

fn over_a_corner() -> Body {
    boxed([4.0, 4.0, 4.0], [12.0, 12.0, 8.0])
}

#[test]
fn a_box_on_the_top_is_on_it_facing_the_other_way() {
    assert_labels(&cube(), &on_top(), 4, [[OPPOSITE, OUT]; 2]);
}

#[test]
fn a_box_sunk_flush_into_the_top_is_on_it_facing_the_same_way() {
    assert_labels(&cube(), &sunk(), 4, [[SAME, OUT], [SAME, IN]]);
}

#[test]
fn a_box_and_its_copy_are_on_one_another_at_every_edge() {
    assert_labels(&cube(), &cube(), 12, [[SAME, SAME]; 2]);
}

// The face that the list names is the one that is on the other, on both.
#[test]
fn a_contact_lists_the_pairs_of_faces_that_are_on_one_another() {
    let (cube, block) = pair(&cube(), &on_top());
    let top = face_at(&cube, p(1.0, 1.0, 8.0));
    let bottom = face_at(&block, p(4.0, 4.0, 8.0));
    for contact in labelled(&cube, &block).1 {
        let on: Vec<_> = contact.on.iter().flatten().collect();
        assert_eq!(on, [&[top, bottom]]);
    }
}

#[test]
fn the_refusal_of_a_contact_names_an_edge_and_the_face_that_is_on_the_other() {
    for other in [on_top_and_flush(), sunk(), over_a_corner()] {
        let (a, b) = pair(&cube(), &other);
        for (a, b) in [(&a, &b), (&b, &a)] {
            let first = &labelled(a, b).1[0];
            let (side, edge, _) = first.found;
            let [f, g] = first.on.iter().flatten().next().copied().unwrap();
            let face = if side == 0 {
                b.faces().id(g)
            } else {
                a.faces().id(f)
            };
            let want = on_face((side, edge, face.unwrap()));
            let refused = refuse_overlap([a, b], first);
            assert_eq!(refused, Err(NewVertexError::Fault(want)));
            assert!(touching_contacts(a, b, tolerance()).is_ok());
        }
    }
}

// Each contact of a box and its copy has two pairs, one for each face of its
// edge. The first contact is on the edge that goes up at x = 0, y = 0, found on
// the face y = 0. The face x = 0 is on the left of that edge, and its pair is
// the one that is named.
#[test]
fn the_refusal_of_a_box_and_its_copy_names_the_pair_on_the_left_of_the_edge() {
    let (a, b) = pair(&cube(), &cube());
    for (a, b) in [(&a, &b), (&b, &a)] {
        let first = &labelled(a, b).1[0];
        assert_eq!(first.on.iter().flatten().count(), 2);
        let edge = a.edges().id(edge_at(a, p(0.0, 0.0, 4.0))).unwrap();
        let found = b.faces().id(face_at(b, p(4.0, 0.0, 4.0))).unwrap();
        assert_eq!(first.found, (0, edge, found));
        let named = b.faces().id(face_at(b, p(0.0, 4.0, 4.0))).unwrap();
        let refused = refuse_overlap([a, b], first);
        assert_eq!(
            refused,
            Err(NewVertexError::Fault(on_face((0, edge, named))))
        );
    }
}

/// The bodies as they are, or both turned about the origin.
fn turned(a: &Body, b: &Body, turn: &Frame) -> (Body, Body) {
    let turn = RigidTransform::new(*turn);
    let (mut a, mut b) = pair(a, b);
    a.transform(&turn, tolerance()).unwrap();
    b.transform(&turn, tolerance()).unwrap();
    (a, b)
}

/// Rotations about the origin, every one equally likely.
fn turns() -> impl Iterator<Item = Frame> {
    let mut places = Placements::new(31, 1.0, tolerance()).unwrap();
    (0..24).map(move |_| {
        let at = places.general();
        frame(p(0.0, 0.0, 0.0), at.z_axis(), at.x_axis())
    })
}

/// Two prisms along z that touch along the line y = 2, z = 3 only, where their
/// faces are at right angles.
fn notched_and_trapezium() -> [Body; 2] {
    let at = |z: f64| move |[x, y]: [f64; 2]| [x, y, z];
    let notched = [[7.0, 6.0], [7.0, 2.0], [3.0, 2.0], [5.0, 4.0], [3.0, 6.0]];
    let trapezium = [[4.0, 2.0], [6.0, 2.0], [8.0, 0.0], [2.0, 0.0]];
    [
        prism(&notched.map(at(3.0)), [0.0, 0.0, 2.0]),
        prism(&trapezium.map(at(0.0)), [0.0, 0.0, 3.0]),
    ]
}

#[test]
fn faces_at_a_right_angle_are_not_on_one_another_however_the_bodies_are_turned() {
    let [a, b] = notched_and_trapezium();
    for (number, turn) in turns().enumerate() {
        let (a, b) = turned(&a, &b, &turn);
        for (a, b) in [(&a, &b), (&b, &a)] {
            let (vertices, contacts) = labelled(a, b);
            assert_eq!(contacts.len(), 1, "turn {number}");
            assert_eq!(contacts[0].sides, [[OUT; 2]; 2], "turn {number}");
            assert_eq!(contacts[0].on, [None; 4], "turn {number}");
            let arcs = new_arcs(a, b, (&vertices, &contacts), tolerance());
            assert!(arcs.is_ok(), "turn {number}: {arcs:?}");
        }
    }
}

#[test]
fn faces_that_are_on_one_another_stay_so_however_the_bodies_are_turned() {
    for other in [on_top(), sunk(), over_a_corner(), cube()] {
        let upright = labelled(&cube(), &other);
        let labels = |contacts: &[EdgeContact]| {
            let mut sides: Vec<_> = contacts
                .iter()
                .map(|c| format!("{:?}", c.sides.map(either)))
                .collect();
            sides.sort();
            sides
        };
        for (number, turn) in turns().enumerate() {
            let (a, b) = turned(&cube(), &other, &turn);
            let found = labelled(&a, &b);
            assert_eq!(labels(&found.1), labels(&upright.1), "turn {number}");
            // The box on the top has one solid on each side.
            if labels(&upright.1) == labels(&labelled(&cube(), &on_top()).1) {
                assert_taken(&a, &b);
                continue;
            }
            assert!(edge_contacts(&a, &b, tolerance()).is_ok(), "turn {number}");
        }
    }
}

// --- the gap and the tilt ----------------------------------------------------

#[test]
fn a_face_is_on_another_only_strictly_under_the_tolerance_from_it() {
    for (gap, on) in [
        (0.5 * T, true),
        (T * 63.0 / 64.0, true),
        (T, false),
        (T * 65.0 / 64.0, false),
    ] {
        let block = boxed([2.0, 2.0, 8.0 + gap], [6.0, 6.0, 12.0]);
        let (cube, block) = pair(&cube(), &block);
        let contacts = labelled(&cube, &block).1;
        assert_eq!(contacts.len(), if on { 4 } else { 0 }, "{gap}");
        for contact in contacts {
            let sides = contact.sides.map(either);
            assert_eq!(sides, [[OPPOSITE, OUT]; 2].map(either), "{gap}");
        }
    }
}

// The wedge leaves the top at x = 2 and is `rise` over it at x = 6.
#[test]
fn a_tilted_face_is_on_another_only_if_its_far_side_is_under_the_tolerance() {
    for (rise, want) in [(under(), OPPOSITE), (T, OUT)] {
        let (cube, wedge) = pair(&cube(), &wedge(rise));
        let contacts = labelled(&cube, &wedge).1;
        assert!(!contacts.is_empty(), "{rise}");
        let has_on = contacts.iter().any(|c| c.sides[0].contains(&OPPOSITE));
        assert_eq!(has_on, want == OPPOSITE, "{rise}");
    }
}

// --- which side is which -------------------------------------------------------

/// A prism along y from 2 to 6 whose section has these corners in x and z. Its
/// edges along y run towards `way`.
fn bar(corners: [[f64; 2]; 3], way: f64) -> Body {
    let from = if way > 0.0 { 2.0 } else { 6.0 };
    let bar = prism(&corners.map(|[x, z]| [x, from, z]), [0.0, 4.0 * way, 0.0]);
    let edge = bar.edges().get(edge_at(&bar, p(4.0, 4.0, 8.0))).unwrap();
    let curve = edge.curve();
    let tangent = curve.tangent(curve.domain().start(), tolerance()).unwrap();
    assert!(tangent.y * way > 0.0, "the edge does not run that way");
    bar
}

/// The sides of the one contact along the line through `(4, y, 8)`.
fn sides_at_the_line(a: &Body, b: &Body) -> [[Lie; 2]; 2] {
    let (vertices, contacts) = labelled(a, b);
    let on_line = |end: usize| {
        let at = vertices[end].position;
        (at.x - 4.0).abs() < T && (at.z - 8.0).abs() < T
    };
    let mut found = contacts.iter().filter(|c| c.ends.into_iter().all(on_line));
    let sides = found.next().unwrap().sides;
    assert!(found.next().is_none());
    sides
}

/// The labels of `a` and `b`, in both orders, left and right as listed for the
/// edge running towards +y, and the other way round towards -y.
#[track_caller]
fn assert_hand(a: &Body, b: &Body, mut want: [[Lie; 2]; 2], way: f64) {
    if way < 0.0 {
        want.iter_mut().for_each(|sides| sides.reverse());
    }
    let (a, b) = pair(a, b);
    assert_eq!(sides_at_the_line(&a, &b), want, "way {way}");
    want.reverse();
    assert_eq!(sides_at_the_line(&b, &a), want, "swapped, way {way}");
}

// The arc is the bar's edge. The cube's left as it runs towards +y is -x.
#[test]
fn each_side_of_a_crossing_has_its_label_however_the_edge_runs() {
    for way in [1.0, -1.0] {
        let bar = bar([[4.0, 8.0], [6.0, 6.0], [6.0, 10.0]], way);
        assert_hand(&cube(), &bar, [[OUT, IN], [IN, OUT]], way);
    }
}

#[test]
fn each_side_of_an_overlap_has_its_label_however_the_edge_runs() {
    for way in [1.0, -1.0] {
        let above = bar([[4.0, 8.0], [6.0, 8.0], [6.0, 10.0]], way);
        assert_hand(&cube(), &above, [[OUT, OPPOSITE], [OPPOSITE, OUT]], way);
        let below = bar([[4.0, 8.0], [6.0, 6.0], [6.0, 8.0]], way);
        assert_hand(&cube(), &below, [[OUT, SAME], [IN, SAME]], way);
    }
}

// Two bars on one line: the arc is the edge of the first, whichever way that of
// the second runs. Angles from +x towards +z are 0 to 90 and 45 to 135 degrees.
#[test]
fn two_edges_on_one_line_are_labelled_along_the_first() {
    for [one, two] in [[1.0, 1.0], [1.0, -1.0], [-1.0, 1.0], [-1.0, -1.0]] {
        let low = bar([[4.0, 8.0], [5.0, 8.0], [4.0, 9.0]], one);
        let high = bar([[4.0, 8.0], [6.0, 10.0], [2.0, 10.0]], two);
        let (low, high) = pair(&low, &high);
        let turned = |mut sides: [Lie; 2], way: f64| {
            if way < 0.0 {
                sides.reverse();
            }
            sides
        };
        // Towards +y the lower angle is on the left.
        let want = [[OUT, IN], [IN, OUT]];
        let found = sides_at_the_line(&low, &high);
        assert_eq!(found, want.map(|s| turned(s, one)), "{one} {two}");
        let found = sides_at_the_line(&high, &low);
        let want = [want[1], want[0]].map(|s| turned(s, two));
        assert_eq!(found, want, "swapped {one} {two}");
    }
}

// The stretch can be found along either edge. The labels are those of the
// first operand's, also when the second's, which runs the other way, gave it.
#[test]
fn the_labels_are_along_the_first_edge_whichever_edge_found_the_stretch() {
    let low = bar([[4.0, 8.0], [5.0, 8.0], [4.0, 9.0]], 1.0);
    let high = bar([[4.0, 8.0], [6.0, 10.0], [2.0, 10.0]], -1.0);
    let (low, high) = pair(&low, &high);
    let (vertices, contacts) = labelled(&low, &high);
    let middle = p(4.0, 4.0, 8.0);
    let contact = contacts
        .iter()
        .find(|c| {
            let [a, b] = c.ends.map(|end| vertices[end].position);
            (a + (b - a) * 0.5 - middle).length() < T
        })
        .unwrap();
    let [Place::On(_), Place::On(second)] = contact.of else {
        panic!("{:?}", contact.of);
    };
    let bodies = [&low, &high];
    let found = judged(bodies, contact.of, (1, second), middle, tolerance()).unwrap();
    assert_eq!(found, (contact.sides, contact.on));
}

// Two bars on one line, one over the other: each has one face on the other.
#[test]
fn the_side_that_is_on_stays_with_its_face_however_two_edges_run() {
    for [one, two] in [[1.0, 1.0], [1.0, -1.0], [-1.0, 1.0], [-1.0, -1.0]] {
        let above = bar([[4.0, 8.0], [6.0, 8.0], [6.0, 10.0]], one);
        let below = bar([[4.0, 8.0], [6.0, 6.0], [6.0, 8.0]], two);
        let (above, below) = pair(&above, &below);
        let turned = |mut sides: [Lie; 2], way: f64| {
            if way < 0.0 {
                sides.reverse();
            }
            sides
        };
        // Towards +y the lower angle is on the left.
        let want = [[OPPOSITE, OUT], [OUT, OPPOSITE]];
        let found = sides_at_the_line(&above, &below);
        assert_eq!(found, want.map(|s| turned(s, one)), "{one} {two}");
        let found = sides_at_the_line(&below, &above);
        let want = [want[1], want[0]].map(|s| turned(s, two));
        assert_eq!(found, want, "swapped {one} {two}");
    }
}

/// Every wedge against every other direction, on the eighths of a turn. A wedge
/// is solid from its left face to its right turning against the arc.
#[test]
fn a_direction_is_inside_a_wedge_that_it_is_met_in() {
    let mut inside = 0;
    for code in 0..8_usize.pow(4) {
        let [a, b, c, d] = [0, 1, 2, 3].map(|k| code / 8_usize.pow(k) % 8);
        if a == b || c == d || [a, b].contains(&c) || [a, b].contains(&d) {
            continue;
        }
        let ways = [[way(a), way(b)], [way(c), way(d)]];
        for (up, along) in [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)] {
            let [along, arc] = [along, up].map(|z| v(0.0, 0.0, z));
            let found = labels(ways, along, arc);
            let want = |[left, right]: [usize; 2], w: usize| {
                let from_left = |to: usize| {
                    let turn = if up > 0.0 {
                        left + 8 - to
                    } else {
                        to + 8 - left
                    };
                    turn % 8
                };
                if from_left(w) < from_left(right) {
                    IN
                } else {
                    OUT
                }
            };
            let want = [
                [want([c, d], a), want([c, d], b)],
                [want([a, b], c), want([a, b], d)],
            ];
            assert_eq!(found, want, "{a} {b} {c} {d}, {up}");
            inside += usize::from(want[0][0] == IN);
        }
    }
    assert!(inside > 100);
}
