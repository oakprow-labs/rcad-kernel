//! The contacts of a circle or ellipse edge that lies in a flat face, found
//! and labelled, though a boolean still refuses them.

use super::*;
use crate::{BooleanOptions, boolean};
use std::slice::from_ref;

const IN: Lie = Lie::Inside;
const OUT: Lie = Lie::Outside;
const SAME: Lie = Lie::On { same: true };
const OPPOSITE: Lie = Lie::On { same: false };

const EAST: [f64; 3] = [1.0, 0.0, 0.0];
const WEST: [f64; 3] = [-1.0, 0.0, 0.0];

/// A drum of radius 2 and height 4 that stands on `base`, its seam toward
/// `seam`.
fn drum(base: [f64; 3], seam: [f64; 3]) -> Body {
    let [x, y, z] = base;
    let place = frame(p(x, y, z), v(0.0, 0.0, 1.0), v(seam[0], seam[1], seam[2]));
    cylinder(2.0, 4.0, &place, tolerance()).unwrap().body
}

/// The cube with a plate whose top has two corners, `(6, 4)` and `(2, 4)`,
/// that turn inward.
fn waisted() -> Body {
    let corners = [
        [0.0, 0.0],
        [8.0, 0.0],
        [6.0, 4.0],
        [8.0, 8.0],
        [0.0, 8.0],
        [2.0, 4.0],
    ];
    prism(&corners.map(|[x, y]| [x, y, 0.0]), [0.0, 0.0, 8.0])
}

/// A rim contact: its two ends, and a point in the middle of it.
type Arc = [[f64; 3]; 3];

/// In both orders, `flat` and `round` have exactly these contacts on curved
/// edges, each in a face of `flat` and on a circle or ellipse of `round`, with
/// these labels.
#[track_caller]
fn assert_arcs(flat: &Body, round: &Body, labels: [[Lie; 2]; 2], want: &[Arc]) {
    let (flat, round) = pair(flat, round);
    for swapped in [false, true] {
        let bodies = if swapped {
            [&round, &flat]
        } else {
            [&flat, &round]
        };
        let (vertices, contacts) =
            labelled_contacts(bodies[0], bodies[1], tolerance(), |_, _| Ok(())).unwrap();
        // Straight edges of `flat` in a cap of `round` have contacts of their own.
        let contacts: Vec<_> = contacts.into_iter().filter(|c| c.range.is_some()).collect();
        assert_eq!(
            contacts.len(),
            want.len(),
            "swapped {swapped}: {contacts:?}"
        );
        let mut left = want.to_vec();
        for contact in contacts {
            let ends = contact.ends.map(|i| vertices[i].position);
            let middle = contact.middle(bodies, ends).unwrap();
            let mut of = contact.of;
            let mut sides = contact.sides;
            if swapped {
                of.reverse();
                sides.reverse();
            }
            assert!(
                matches!(of, [Place::In(_), Place::On(_)]),
                "swapped {swapped}: {of:?}"
            );
            for (mut got, mut want) in sides.into_iter().zip(labels) {
                got.sort_by_key(|side| format!("{side:?}"));
                want.sort_by_key(|side| format!("{side:?}"));
                assert_eq!(got, want, "swapped {swapped}");
            }
            assert!(contact.crosses);
            let near = |at: Point3, to: [f64; 3]| (at - p(to[0], to[1], to[2])).length() < 2.0 * T;
            let found = left.iter().position(|&[a, b, mid]| {
                near(middle, mid)
                    && (near(ends[0], a) && near(ends[1], b)
                        || near(ends[0], b) && near(ends[1], a))
            });
            let found = found.unwrap_or_else(|| panic!("no {ends:?} {middle:?} in {left:?}"));
            left.remove(found);
        }
    }
}

/// The fault of the search for contacts, curved ones among them, in both
/// orders.
#[track_caller]
fn refusals(a: &Body, b: &Body) -> [BooleanFault; 2] {
    let (a, b) = pair(a, b);
    [[&a, &b], [&b, &a]].map(
        |[a, b]| match labelled_contacts(a, b, tolerance(), |_, _| Ok(())) {
            Err(NewVertexError::Fault(fault)) => fault,
            other => panic!("not a fault: {other:?}"),
        },
    )
}

#[track_caller]
fn assert_still_on_face(a: &Body, b: &Body) {
    for fault in refusals(a, b) {
        assert!(
            matches!(fault, BooleanFault::EdgeOnFace { .. }),
            "{fault:?}"
        );
    }
}

const ON_TOP: [[Lie; 2]; 2] = [[OPPOSITE, OUT]; 2];

#[test]
fn a_rim_inside_a_face_is_one_contact_that_starts_and_ends_at_the_seam() {
    let seam = [6.0, 4.0, 8.0];
    assert_arcs(
        &cube(),
        &drum([4.0, 4.0, 8.0], EAST),
        ON_TOP,
        &[[seam, seam, [2.0, 4.0, 8.0]]],
    );
}

#[test]
fn a_rim_over_the_side_of_a_face_is_a_contact_only_where_it_is_over_the_face() {
    let [south, north, west] = [[8.0, 2.0, 8.0], [8.0, 6.0, 8.0], [6.0, 4.0, 8.0]];
    // The seam at (10, 4), off the face, and at (6, 4), on it.
    assert_arcs(
        &cube(),
        &drum([8.0, 4.0, 8.0], EAST),
        ON_TOP,
        &[[south, north, west]],
    );
    let half = std::f64::consts::SQRT_2;
    assert_arcs(
        &cube(),
        &drum([8.0, 4.0, 8.0], WEST),
        ON_TOP,
        &[
            [south, west, [8.0 - half, 4.0 - half, 8.0]],
            [west, north, [8.0 - half, 4.0 + half, 8.0]],
        ],
    );
    let quarter = [8.0 - half, 8.0 - half, 8.0];
    assert_arcs(
        &cube(),
        &drum([8.0, 8.0, 8.0], EAST),
        ON_TOP,
        &[[[8.0, 6.0, 8.0], [6.0, 8.0, 8.0], quarter]],
    );
}

// Both stretches are of one edge, between the same two vertices.
#[test]
fn a_rim_cut_in_two_by_two_vertices_is_two_contacts() {
    let [east, west] = [[6.0, 4.0, 8.0], [2.0, 4.0, 8.0]];
    assert_arcs(
        &waisted(),
        &drum([4.0, 4.0, 8.0], EAST),
        ON_TOP,
        &[[east, west, [4.0, 6.0, 8.0]], [east, west, [4.0, 2.0, 8.0]]],
    );
}

#[test]
fn a_rim_flush_inside_a_face_has_both_solids_on_one_side() {
    let seam = [6.0, 4.0, 8.0];
    assert_arcs(
        &cube(),
        &drum([4.0, 4.0, 4.0], EAST),
        [[SAME, OUT], [SAME, IN]],
        &[[seam, seam, [2.0, 4.0, 8.0]]],
    );
}

#[test]
fn an_ellipse_rim_on_a_slab_is_one_contact() {
    // A drum cut at 45 degrees through (0, 0, 4), and a slab on the cut.
    let half = std::f64::consts::FRAC_1_SQRT_2;
    let (normal, along) = (v(0.0, half, half), v(0.0, half, -half));
    let middle = p(0.0, 0.0, 4.0);
    let slab = |size: [f64; 3]| {
        let corner = middle - v(size[0] / 2.0, 0.0, 0.0) - along * (size[1] / 2.0);
        let place = frame(corner, normal, v(1.0, 0.0, 0.0));
        block(size, &place, tolerance()).unwrap().body
    };
    let drum = cylinder(
        2.0,
        8.0,
        &frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        tolerance(),
    )
    .unwrap()
    .body;
    let (drum, tool) = pair(&drum, &slab([20.0, 20.0, 10.0]));
    let options = BooleanOptions::default().with_tolerance(tolerance());
    let cut = boolean(drum, tool, Operation::Subtraction, options)
        .unwrap()
        .into_body();
    let seam = [2.0, 0.0, 4.0];
    assert_arcs(
        &slab([10.0, 10.0, 2.0]),
        &cut,
        ON_TOP,
        &[[seam, seam, [-2.0, 0.0, 4.0]]],
    );
}

#[test]
fn a_rim_over_a_face_is_a_contact_only_below_the_tolerance() {
    let seam = |z| [6.0, 4.0, z];
    let z = 8.0 + 63.0 / 64.0 * T;
    assert_arcs(
        &cube(),
        &drum([4.0, 4.0, z], EAST),
        ON_TOP,
        &[[seam(z), seam(z), [2.0, 4.0, z]]],
    );
    for (over, contacts) in [(under(), 1), (T, 0)] {
        let (a, b) = pair(&cube(), &drum([4.0, 4.0, 8.0 + over], EAST));
        for (a, b) in [(&a, &b), (&b, &a)] {
            let found = labelled_contacts(a, b, tolerance(), |_, _| Ok(())).unwrap();
            assert_eq!(found.1.len(), contacts, "{over}");
        }
    }
}

/// A drum of radius 2 on the cube's top, tilted so that its rim is at the
/// height of the top at its seam and `rise` over it opposite.
fn tilted(rise: f64) -> Body {
    let (sin, cos) = (rise / 4.0, (1.0 - rise * rise / 16.0).sqrt());
    let base = p(4.0, 4.0, 8.0 + rise / 2.0);
    let place = frame(base, v(-sin, 0.0, cos), v(cos, 0.0, sin));
    cylinder(2.0, 4.0, &place, tolerance()).unwrap().body
}

#[test]
fn a_tilted_rim_is_a_contact_only_below_the_tolerance() {
    // Not one step under: the far side of a tilted rim is rounded.
    for rise in [T / 2.0, T - 1e-12] {
        let (a, b) = pair(&cube(), &tilted(rise));
        for (a, b) in [(&a, &b), (&b, &a)] {
            let found = labelled_contacts(a, b, tolerance(), |_, _| Ok(())).unwrap();
            assert_eq!(found.1.len(), 1, "{rise}");
        }
    }
    // At the tolerance the rim leaves the top's plane, which it then touches.
    for fault in refusals(&cube(), &tilted(T)) {
        assert!(
            matches!(fault, BooleanFault::TangentContact { .. }),
            "{fault:?}"
        );
    }
}

// The rim rises to 1.5 T on an edge that stores 3 T, and is under T at its
// seam, at the point opposite, or at both: within what it stores only.
#[test]
fn a_rim_that_only_a_stored_tolerance_keeps_in_a_face_is_refused() {
    let rise = 1.5 * T;
    let (sin, cos) = (rise / 4.0, (1.0 - rise * rise / 16.0).sqrt());
    for turn in [1.0f64, std::f64::consts::FRAC_PI_2, 2.5] {
        let base = p(4.0, 4.0, 8.0 + rise / 2.0);
        let seam = v(cos * turn.cos(), turn.sin(), sin * turn.cos());
        let place = frame(base, v(-sin, 0.0, cos), seam);
        let mut drum = cylinder(2.0, 4.0, &place, tolerance()).unwrap().body;
        let rim = rim_of_base(&drum);
        drum.set_edge_tolerance(rim, Some(3.0 * T)).unwrap();
        assert_still_on_face(&cube(), &drum);
    }
}

#[test]
fn a_rim_that_touches_the_side_of_a_face_is_still_tangent() {
    for fault in refusals(&cube(), &drum([6.0, 4.0, 8.0], EAST)) {
        assert!(
            matches!(fault, BooleanFault::TangentContact { .. }),
            "{fault:?}"
        );
    }
}

#[test]
fn drums_that_stand_on_one_another_are_still_refused() {
    let low = drum([0.0, 0.0, 0.0], EAST);
    assert_still_on_face(&low, &drum([0.0, 0.0, 4.0], EAST));
}

// Each rim is in the other's wall and in no flat face of it.
#[test]
fn a_rim_that_lies_in_a_wall_is_still_refused() {
    let low = drum([0.0, 0.0, 0.0], EAST);
    assert_still_on_face(&low, &drum([0.0, 0.0, 2.0], EAST));
}

/// The circle at the base of a drum that stands at the height of the cube's top.
fn rim_of_base(drum: &Body) -> Handle<Edge> {
    let base = |curve: &(dyn Curve + Send + Sync)| {
        curve.as_any().is::<Circle>() && curve.evaluate(curve.domain().start()).unwrap().z < 9.0
    };
    let mut rims = drum.edges().iter().filter(|(_, edge)| base(edge.curve()));
    rims.next().unwrap().0
}

fn top_of(cube: &Body) -> Handle<Face> {
    face_at(cube, p(4.0, 4.0, 8.0))
}

/// The stretches of the drum's rim against `face` of the cube, the seam being a
/// new vertex.
fn rim_stretches(
    (flat, face): (&Body, Handle<Face>),
    drum: &Body,
    lies: bool,
) -> Result<usize, NewVertexError> {
    let rim = rim_of_base(drum);
    let curve = drum.edges().get(rim).unwrap().curve();
    let parameter = curve.domain().start();
    let seam = NewVertex {
        position: curve.evaluate(parameter).unwrap(),
        tolerance: None,
        old: Vec::new(),
        edges: vec![EdgeAt {
            side: Operand::Second,
            edge: rim,
            parameter,
        }],
        faces: Vec::new(),
    };
    let mut found = Stretches::new();
    stretches(
        [flat, drum],
        1,
        rim,
        &[(face, lies)],
        &[seam],
        tolerance(),
        &mut found,
    )?;
    Ok(found.len())
}

#[test]
fn a_rim_has_stretches_only_in_a_flat_face_that_it_lies_in() {
    let (cube, drum) = pair(&cube(), &drum([4.0, 4.0, 8.0], EAST));
    let top = top_of(&cube);
    assert_eq!(rim_stretches((&cube, top), &drum, true), Ok(1));
    assert_eq!(rim_stretches((&cube, top), &drum, false), Ok(0));
    // A wall that the rim is inside of, as if it lay in it.
    let wide = frame(p(4.0, 4.0, 4.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let (hollow, _) = pair(&cylinder(2.0, 8.0, &wide, tolerance()).unwrap().body, &cube);
    let wall = face_at(&hollow, p(2.0, 4.0, 8.0));
    assert_eq!(rim_stretches((&hollow, wall), &drum, true), Ok(0));
}

// Only rounding puts a rim that the boolean lets by into a face's stretches,
// so the search is asked directly.
#[test]
fn the_stretches_of_a_rim_are_looked_for_only_where_curves_are() {
    let (cube, drum) = pair(&cube(), &drum([4.0, 4.0, 8.0], EAST));
    let (top, rim) = (top_of(&cube), rim_of_base(&drum));
    let curve = drum.edges().get(rim).unwrap().curve();
    let parameter = curve.domain().start();
    let seam = NewVertex {
        position: curve.evaluate(parameter).unwrap(),
        tolerance: None,
        old: Vec::new(),
        edges: vec![EdgeAt {
            side: Operand::Second,
            edge: rim,
            parameter,
        }],
        faces: Vec::new(),
    };
    let near = [Vec::new(), vec![(rim, top, true)]];
    let count = |curved| {
        let found = all_stretches([&cube, &drum], &near, from_ref(&seam), tolerance(), curved);
        found.map(|found| found.len())
    };
    assert_eq!(count(true), Ok(1));
    assert_eq!(count(false), Ok(0));
}

// The middle of the rim, half way round from the seam, is where it touches the
// side x = 8 of the top. `meet` refuses that before the contacts are looked at.
#[test]
fn a_rim_whose_middle_is_on_an_edge_of_the_face_is_refused() {
    let (cube, drum) = pair(&cube(), &drum([6.0, 4.0, 8.0], WEST));
    let top = top_of(&cube);
    let found = rim_stretches((&cube, top), &drum, true);
    assert!(
        matches!(
            found,
            Err(NewVertexError::Fault(BooleanFault::EdgeOnFace { .. }))
        ),
        "{found:?}"
    );
}

// Far from the x axis the two ends of the closed rim are one point to the last
// bit, so it has no chord to give a direction.
#[test]
fn a_contact_on_a_closed_rim_can_be_an_arc() {
    let long = boxed([0.0; 3], [8.0, 128.0, 8.0]);
    let (long, drum) = pair(&long, &drum([4.0, 64.0, 8.0], EAST));
    let top = face_at(&long, p(4.0, 4.0, 8.0));
    let of = [Place::In(top), Place::On(rim_of_base(&drum))];
    assert_eq!(is_arc([&long, &drum], of, tolerance()), Ok(true));
}
