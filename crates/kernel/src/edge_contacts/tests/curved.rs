//! The contacts of a circle or ellipse edge that lies in a flat face or runs
//! along a circle edge: found, labelled, and refused where a boolean cannot
//! take them.

use super::*;
use crate::new_vertices::new_vertices_along;
use crate::test_lean::{Off, cut_at_a_lean};
use crate::{BooleanOptions, boolean};
use std::slice::from_ref;
use topology::MeasureOptions;

const IN: Lie = Lie::Inside;
const OUT: Lie = Lie::Outside;
const SAME: Lie = Lie::On { same: true };
const OPPOSITE: Lie = Lie::On { same: false };

const EAST: [f64; 3] = [1.0, 0.0, 0.0];
const WEST: [f64; 3] = [-1.0, 0.0, 0.0];

/// [`standing`] with its top cut at a lean through the height `top`: an ellipse
/// edge in a shared wall, which is still refused.
fn slanted(radius: f64, [x, y, z]: [f64; 3], top: f64, seam: f64) -> Body {
    let whole = standing(radius, [x, y, z], top - z + 2.0, seam);
    leaned(&whole, [x, y, top])
}

/// `body` with what is above a leaning plane through `at` cut off.
fn leaned(body: &Body, [x, y, z]: [f64; 3]) -> Body {
    let place = frame(p(x, y, z), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    cut_at_a_lean(body, &place, 0.25, Off::Above, 16.0, tolerance())
}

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

/// The fault of [`touching_contacts`], in both orders.
#[track_caller]
fn assert_not_touching(a: &Body, b: &Body) {
    let (a, b) = pair(a, b);
    for (a, b) in [(&a, &b), (&b, &a)] {
        let found = touching_contacts(a, b, tolerance());
        assert!(
            matches!(
                found,
                Err(NewVertexError::Fault(BooleanFault::EdgeOnFace { .. }))
            ),
            "{found:?}"
        );
    }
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
    // One inside the other's wall for half its height, cut at a lean there.
    let low = drum([0.0, 0.0, 0.0], EAST);
    assert_not_touching(
        &low,
        &slanted(2.0, [0.0, 0.0, 2.0], 3.0, std::f64::consts::PI),
    );
}

#[test]
fn drums_that_stand_on_one_another_are_contacts_of_the_boolean() {
    let low = drum([0.0, 0.0, 0.0], EAST);
    let (a, b) = pair(&low, &drum([0.0, 0.0, 4.0], EAST));
    for (a, b) in [(&a, &b), (&b, &a)] {
        let contacts = touching_contacts(a, b, tolerance()).unwrap().1;
        assert!(contacts.iter().any(|c| c.crosses && c.range.is_some()));
    }
}

// Each rim is in the other's wall and in no flat face of it.
#[test]
fn a_rim_that_lies_in_a_wall_is_still_refused() {
    let low = drum([0.0, 0.0, 0.0], EAST);
    let high = slanted(2.0, [0.0, 0.0, 2.0], 3.0, 0.0);
    assert_not_touching(&low, &high);
    assert_refused_by_the_boolean(&low, &high);
}

/// In both orders, each contact on a curved edge is a rim of one body in the
/// wall of the other, `count` of them. The wall is on the rim's own above the
/// rim if that is the foot of a wall, and below it if it is the top, and is
/// outside the other body on the other side of it.
#[track_caller]
fn assert_rims_in_walls(a: &Body, b: &Body, count: usize) {
    for bodies in [[a, b], [b, a]] {
        let (_, contacts) = on_rims(bodies[0], bodies[1]);
        assert_eq!(contacts.len(), count, "{contacts:?}");
        for contact in contacts {
            let (wall, rim) = match contact.of {
                [Place::In(_), Place::On(rim)] => (0, rim),
                [Place::On(rim), Place::In(_)] => (1, rim),
                of => panic!("{of:?}"),
            };
            let curve = bodies[1 - wall].edges().get(rim).unwrap().curve();
            let [from, to] = contact.range.unwrap();
            let middle = curve.evaluate(0.5 * (from + to)).unwrap();
            let tangent = curve.tangent(0.5 * (from + to), tolerance()).unwrap();
            let out = v(middle.x, middle.y, 0.0);
            let [mut above, mut below] = contact.sides[wall];
            if out.cross(tangent).z < 0.0 {
                std::mem::swap(&mut above, &mut below);
            }
            let others = bodies[1 - wall].vertices().iter();
            let is_foot = others
                .map(|(_, at)| at.position().z)
                .all(|z| z > middle.z - T);
            let want = if is_foot { [SAME, OUT] } else { [OUT, SAME] };
            assert_eq!([above, below], want, "{middle:?}");
            let mut of_rim = contact.sides[1 - wall];
            of_rim.sort_by_key(|side| format!("{side:?}"));
            assert_eq!(of_rim, [IN, SAME], "{middle:?}");
            assert!(contact.crosses);
        }
    }
}

// The foot of the second drum is in the wall of the first, and the top of the
// first in that of the second. A seam cuts each rim at its own angle.
#[test]
fn rims_of_drums_that_overlap_lie_in_walls() {
    let low = standing(2.0, [0.0, 0.0, 0.0], 3.0, 0.0);
    for (seam, count) in [(0.0, 2), (1.0, 4)] {
        let (low, high) = pair(&low, &standing(2.0, [0.0, 0.0, 1.0], 4.0, seam));
        assert_rims_in_walls(&low, &high, count);
        let cut = slanted(2.0, [0.0, 0.0, 1.0], 2.0, seam);
        assert_not_touching(&low, &cut);
        assert_refused_by_the_boolean(&low, &cut);
        // Both rims of a short drum are in one wall.
        let (low, short) = pair(&low, &standing(2.0, [0.0, 0.0, 1.0], 1.0, seam));
        assert_rims_in_walls(&low, &short, count);
        let cut = slanted(2.0, [0.0, 0.0, 1.0], 1.75, seam);
        assert_not_touching(&low, &cut);
        assert_refused_by_the_boolean(&low, &cut);
    }
}

// Radii and axes apart, together by less than the tolerance.
#[test]
fn rims_lie_in_a_wall_that_is_off_by_less_than_the_tolerance() {
    let low = standing(2.0, [0.0, 0.0, 0.0], 3.0, 0.0);
    for (radius, x) in [
        (2.0 - 63.0 / 64.0 * T, 0.0),
        (2.0 + 63.0 / 64.0 * T, 0.0),
        (2.0, 63.0 / 64.0 * T),
        (2.0 + 0.5 * T, 0.25 * T),
        (2.0 - 0.25 * T, 0.5 * T),
    ] {
        let (low, high) = pair(&low, &standing(radius, [x, 0.0, 1.0], 4.0, 1.0));
        for (a, b) in [(&low, &high), (&high, &low)] {
            assert_eq!(on_rims(a, b).1.len(), 4, "{radius} {x}");
        }
        assert_not_touching(&low, &slanted(radius, [x, 0.0, 1.0], 2.0, 1.0));
    }
}

/// The plate of side 8 and height 4 with a hole of radius 2 through it.
fn holed() -> Body {
    let plate = boxed([-4.0, -4.0, 0.0], [4.0, 4.0, 4.0]);
    let (plate, drill) = pair(&plate, &standing(2.0, [0.0, 0.0, -1.0], 6.0, 0.0));
    let options = BooleanOptions::default().with_tolerance(tolerance());
    boolean(plate, drill, Operation::Subtraction, options)
        .unwrap()
        .into_body()
}

// The walls are on one another with a solid on each side, and above and below
// the plug there is only the plate's, outside of it. That pair is answered: see
// `a_plug_in_a_hole_is_taken`. A ring inside the plate has its bore on the hole
// with both solids on one side.
#[test]
fn rims_of_a_plug_in_a_hole_lie_in_its_wall() {
    let plug = standing(2.0, [0.0, 0.0, 1.0], 2.0, std::f64::consts::FRAC_PI_2);
    let half = std::f64::consts::SQRT_2;
    let arcs = [1.0, 3.0].map(|z| {
        let [hole, seam] = [[2.0, 0.0, z], [0.0, 2.0, z]];
        [
            [hole, seam, [half, half, z]],
            [seam, hole, [-half, -half, z]],
        ]
    });
    assert_arcs(&holed(), &plug, [[OPPOSITE, OUT]; 2], &arcs.concat());
    let (outer, core) = pair(
        &standing(3.0, [0.0, 0.0, 1.0], 2.0, 0.0),
        &standing(2.0, [0.0, 0.0, 0.0], 4.0, 0.0),
    );
    let options = BooleanOptions::default().with_tolerance(tolerance());
    let ring = boolean(outer, core, Operation::Subtraction, options)
        .unwrap()
        .into_body();
    let cut = leaned(&ring, [0.0, 0.0, 2.0]);
    assert_not_touching(&holed(), &cut);
    assert_refused_by_the_boolean(&holed(), &cut);
}

#[test]
fn a_plug_in_a_hole_is_taken() {
    let plug = standing(2.0, [0.0, 0.0, 1.0], 2.0, std::f64::consts::FRAC_PI_2);
    assert_taken_by_the_boolean(&holed(), &plug);
}

/// A twelfth of a drum of radius 2 and height 1, from 60 to 90 degrees round,
/// whose foot is at the height 1 and whose axis leans away from its wall.
fn leaning_wedge() -> Body {
    let twelfth = std::f64::consts::FRAC_PI_6;
    let (sin, cos) = (2.5 * twelfth).sin_cos();
    let up = v(-cos / 64.0, -sin / 64.0, 1.0).normalized().unwrap();
    let place = frame(p(0.0, 0.0, 1.0), up, v(1.0, 0.0, 0.0));
    let turn = ParameterRange::new(2.0 * twelfth, 3.0 * twelfth).unwrap();
    let arc = Circle::new(place, 2.0, turn, tolerance()).unwrap();
    let [start, end] = [turn.start(), turn.end()].map(|t| arc.evaluate(t).unwrap());
    let side = |a, b| ProfileCurve::Line(Line::between(a, b, tolerance()).unwrap());
    let curves = vec![
        ProfileCurve::Circle(arc),
        side(end, place.origin()),
        side(place.origin(), start),
    ];
    let profile = Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
    let made = crate::extrude_solid(&profile, up, tolerance(), IdSource::new()).unwrap();
    pair(made.body(), made.body()).0
}

// The foot of each second body is in the wall of the first, and its own wall
// leans away from there on: of the drum by 1.07 tolerances at the top of the
// first, of the wedge by 16.
#[test]
fn a_rim_in_a_wall_that_its_own_wall_parts_from_is_refused() {
    let up = v(1.6 * T / 3.0, 0.0, 1.0).normalized().unwrap();
    let place = frame(p(0.0, 0.0, 1.0), up, v(1.0, 0.0, 0.0));
    let drum = cylinder(2.0, 4.0, &place, tolerance()).unwrap().body;
    let low = standing(2.0, [0.0, 0.0, 0.0], 3.0, 0.0);
    for (wall, rim) in [(low, drum), (holed(), leaning_wedge())] {
        let (wall, rim) = pair(&wall, &rim);
        for (a, b) in [(&wall, &rim), (&rim, &wall)] {
            let (_, contacts) = on_rims(a, b);
            let apart = |c: &EdgeContact| c.on == [None; 4];
            assert!(contacts.iter().any(apart), "{contacts:?}");
        }
        assert_not_touching(&wall, &rim);
        assert_refused_by_the_boolean(&wall, &rim);
    }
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
    // A wall that the rim is inside of.
    let wide = frame(p(4.0, 4.0, 4.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let (hollow, _) = pair(&cylinder(2.0, 8.0, &wide, tolerance()).unwrap().body, &cube);
    let wall = face_at(&hollow, p(2.0, 4.0, 8.0));
    assert_eq!(rim_stretches((&hollow, wall), &drum, false), Ok(0));
}

#[test]
fn a_rim_has_a_stretch_in_a_wall_that_it_lies_in() {
    let (cube, drum) = pair(&cube(), &drum([4.0, 4.0, 8.0], EAST));
    let wide = frame(p(4.0, 4.0, 4.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let (long, _) = pair(&cylinder(2.0, 8.0, &wide, tolerance()).unwrap().body, &cube);
    let wall = face_at(&long, p(2.0, 4.0, 8.0));
    assert_eq!(rim_stretches((&long, wall), &drum, true), Ok(1));
    let cut = slanted(2.0, [4.0, 4.0, 8.0], 9.0, 0.0);
    assert_refused_by_the_boolean(&long, &cut);
}

// Not at exactly the tolerance: the last bit of a cosine is in the radius there.
#[test]
fn a_rim_has_a_stretch_in_a_wall_only_below_the_tolerance() {
    let wide = frame(p(4.0, 4.0, 4.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let long = cylinder(2.0, 8.0, &wide, tolerance()).unwrap().body;
    for (off, count) in [(T - 1e-12, 1), (T + 1e-12, 0)] {
        for radius in [2.0 - off, 2.0 + off] {
            let (long, drum) = pair(&long, &standing(radius, [4.0, 4.0, 8.0], 4.0, 0.0));
            let wall = face_at(&long, p(2.0, 4.0, 8.0));
            let found = rim_stretches((&long, wall), &drum, true);
            assert_eq!(found, Ok(count), "{radius}");
        }
    }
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

// The same on the seam of a wall, where the rim has no vertex.
#[test]
fn a_rim_whose_middle_is_on_the_seam_of_a_wall_is_refused() {
    let (cube, drum) = pair(&cube(), &drum([4.0, 4.0, 8.0], WEST));
    let wide = frame(p(4.0, 4.0, 4.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let (long, _) = pair(&cylinder(2.0, 8.0, &wide, tolerance()).unwrap().body, &cube);
    let wall = face_at(&long, p(2.0, 4.0, 8.0));
    let found = rim_stretches((&long, wall), &drum, true);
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

/// A drum that stands on `base`, its seam `seam` radians round from x.
fn standing(radius: f64, base: [f64; 3], height: f64, seam: f64) -> Body {
    let [x, y, z] = base;
    let (sin, cos) = seam.sin_cos();
    let place = frame(p(x, y, z), v(0.0, 0.0, 1.0), v(cos, sin, 0.0));
    cylinder(radius, height, &place, tolerance()).unwrap().body
}

/// Drums of radius 2 from 0 to 3 and from 3 to 5, the second's seam `seam`
/// radians on.
fn stacked(seam: f64) -> (Body, Body) {
    let low = standing(2.0, [0.0, 0.0, 0.0], 3.0, 0.0);
    pair(&low, &standing(2.0, [0.0, 0.0, 3.0], 2.0, seam))
}

#[track_caller]
fn assert_taken_by_the_boolean(a: &Body, b: &Body) {
    let options = BooleanOptions::default().with_tolerance(tolerance());
    for (a, b) in [(a, b), (b, a)] {
        assert!(touching_contacts(a, b, tolerance()).is_ok());
        for operation in [
            Operation::Union,
            Operation::Intersection,
            Operation::Subtraction,
        ] {
            let (a, b) = pair(a, b);
            let found = boolean(a, b, operation, options.clone());
            assert!(found.is_ok(), "{operation:?}: {:?}", found.err());
        }
    }
}

#[track_caller]
fn assert_refused_by_the_boolean(a: &Body, b: &Body) {
    let options = BooleanOptions::default().with_tolerance(tolerance());
    for (a, b) in [(a, b), (b, a)] {
        for operation in [
            Operation::Union,
            Operation::Intersection,
            Operation::Subtraction,
        ] {
            let (a, b) = pair(a, b);
            let found = boolean(a, b, operation, options.clone());
            let found = format!("{:?}", found.err());
            assert!(found.contains("EdgeOnFace"), "{operation:?}: {found}");
        }
    }
}

/// The contacts on curved edges, and how many vertices there are, in the order
/// given.
fn on_rims(a: &Body, b: &Body) -> (usize, Vec<EdgeContact>) {
    let (vertices, contacts) = labelled_contacts(a, b, tolerance(), |_, _| Ok(())).unwrap();
    let curved = contacts.into_iter().filter(|c| c.range.is_some());
    (vertices.len(), curved.collect())
}

#[test]
fn a_rim_on_a_rim_is_one_contact_for_each_stretch() {
    for (seam, count) in [(0.0, 1), (1.0, 2)] {
        let (low, high) = stacked(seam);
        for (a, b) in [(&low, &high), (&high, &low)] {
            let (vertices, contacts) = on_rims(a, b);
            assert_eq!((vertices, contacts.len()), (count, count), "{seam}");
            for contact in &contacts {
                assert!(matches!(contact.of, [Place::On(_), Place::On(_)]));
                // A closed rim with one vertex starts and ends at it.
                assert_eq!(contact.ends[0] == contact.ends[1], count == 1);
                for mut sides in contact.sides {
                    sides.sort_by_key(|side| format!("{side:?}"));
                    assert_eq!(sides, [OPPOSITE, OUT], "{seam}");
                }
                assert!(contact.crosses);
            }
        }
        // Flush at the foot: a rim on a rim, and one wall inside the other.
        let flush = slanted(2.0, [0.0, 0.0, 0.0], 2.0, seam);
        assert_not_touching(&low, &flush);
        assert_refused_by_the_boolean(&low, &flush);
    }
}

// The drum fills the mouth of the ring's hole. The caps leave the rim opposite
// ways, and so do the walls.
#[test]
fn a_rim_on_a_rim_where_the_bodies_only_touch_is_refused_as_well() {
    let wide = standing(2.0, [0.0, 0.0, 0.0], 3.0, 0.0);
    let narrow = standing(1.0, [0.0, 0.0, -1.0], 5.0, 0.0);
    let (wide, narrow) = pair(&wide, &narrow);
    let options = BooleanOptions::default().with_tolerance(tolerance());
    let ring = boolean(wide, narrow, Operation::Subtraction, options)
        .unwrap()
        .into_body();
    let (ring, plug) = pair(&ring, &standing(1.0, [0.0, 0.0, 3.0], 2.0, 0.0));
    for (a, b) in [(&ring, &plug), (&plug, &ring)] {
        let (_, contacts) = on_rims(a, b);
        assert_eq!(contacts.len(), 1);
        assert!(!contacts[0].crosses, "{contacts:?}");
    }
    // A thin ring that reaches down round the hole has its bore on that of the
    // wide one, with both solids outside it. A plug that reaches into the hole
    // is answered: see `a_plug_sunk_in_the_mouth_of_a_ring_is_taken`.
    let (outer, core) = pair(
        &standing(1.5, [0.0, 0.0, 2.0], 2.0, 0.0),
        &standing(1.0, [0.0, 0.0, 1.0], 4.0, 0.0),
    );
    let options = BooleanOptions::default().with_tolerance(tolerance());
    let sleeve = boolean(outer, core, Operation::Subtraction, options)
        .unwrap()
        .into_body();
    let cut = leaned(&sleeve, [0.0, 0.0, 2.5]);
    assert_not_touching(&ring, &cut);
    assert_refused_by_the_boolean(&ring, &cut);
}

#[test]
fn a_plug_sunk_in_the_mouth_of_a_ring_is_taken() {
    let (wide, narrow) = pair(
        &standing(2.0, [0.0, 0.0, 0.0], 3.0, 0.0),
        &standing(1.0, [0.0, 0.0, -1.0], 5.0, 0.0),
    );
    let options = BooleanOptions::default().with_tolerance(tolerance());
    let ring = boolean(wide, narrow, Operation::Subtraction, options)
        .unwrap()
        .into_body();
    let sunk = standing(1.0, [0.0, 0.0, 2.0], 2.0, 0.0);
    assert_taken_by_the_boolean(&ring, &sunk);
}

// As above. The ring of radius 2 and bore 1 and the plug share the rim only, so
// a union of the two would touch itself there.
#[test]
fn a_plug_on_the_mouth_of_a_ring_only_touches_it() {
    let wide = standing(2.0, [0.0, 0.0, 0.0], 3.0, 0.0);
    let narrow = standing(1.0, [0.0, 0.0, -1.0], 5.0, 0.0);
    let (wide, narrow) = pair(&wide, &narrow);
    let options = BooleanOptions::default().with_tolerance(tolerance());
    let ring = boolean(wide, narrow, Operation::Subtraction, options.clone())
        .unwrap()
        .into_body();
    let plug = standing(1.0, [0.0, 0.0, 3.0], 2.0, 0.0);
    let run = |a: &Body, b: &Body, operation| {
        let (a, b) = pair(a, b);
        boolean(a, b, operation, options.clone())
    };
    let pi = std::f64::consts::PI;
    let (whole, short) = ([9.0 * pi, 24.0 * pi], [2.0 * pi, 6.0 * pi]);
    for (a, b, alone) in [(&ring, &plug, whole), (&plug, &ring, short)] {
        let (first, second) = pair(a, b);
        assert!(touching_contacts(&first, &second, tolerance()).is_ok());
        let found = run(a, b, Operation::Union).unwrap_err();
        let fault = found.fault();
        assert!(
            matches!(fault, BooleanFault::NonManifoldResult { .. }),
            "{fault:?}"
        );
        let shared = run(a, b, Operation::Intersection).unwrap().into_body();
        assert!(shared.shells().is_empty());
        let less = run(a, b, Operation::Subtraction).unwrap().into_body();
        for (found, want) in measured(&less).into_iter().zip(alone) {
            assert!((found - want).abs() < 1e-6, "{found} not {want}");
        }
    }
}

/// The volume and area of `body`.
fn measured(body: &Body) -> [f64; 2] {
    let options = MeasureOptions::default().with_error(1e-8);
    let volume = body.volume(&options).unwrap().value();
    [volume, body.area(&options).unwrap().value()]
}

/// Three quarters of a drum of radius 2 from `z` up by `height`, from `from`
/// radians round.
fn three_quarters(z: f64, height: f64, from: f64) -> Body {
    let place = frame(p(0.0, 0.0, z), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let turn = ParameterRange::new(from, from + 1.5 * std::f64::consts::PI).unwrap();
    let arc = Circle::new(place, 2.0, turn, tolerance()).unwrap();
    let [start, end] = [turn.start(), turn.end()].map(|t| arc.evaluate(t).unwrap());
    let middle = p(0.0, 0.0, z);
    let side = |a, b| ProfileCurve::Line(Line::between(a, b, tolerance()).unwrap());
    let curves = vec![
        ProfileCurve::Circle(arc),
        side(end, middle),
        side(middle, start),
    ];
    let profile = Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
    let up = v(0.0, 0.0, height);
    let made = crate::extrude_solid(&profile, up, tolerance(), IdSource::new()).unwrap();
    pair(made.body(), made.body()).0
}

#[test]
fn arcs_that_overlap_in_two_places_are_a_contact_in_each() {
    let low = three_quarters(0.0, 3.0, 0.0);
    let high = three_quarters(3.0, 2.0, std::f64::consts::PI);
    let (low, high) = pair(&low, &high);
    for (a, b) in [(&low, &high), (&high, &low)] {
        let (_, contacts) = on_rims(a, b);
        let on: Vec<_> = contacts
            .iter()
            .filter(|c| matches!(c.of, [Place::On(_), Place::On(_)]))
            .collect();
        assert!(on.len() >= 2, "{contacts:?}");
    }
    // A third of the height of each is inside the other's wall.
    let sunk = three_quarters(2.0, 2.0, std::f64::consts::PI);
    assert_not_touching(&low, &leaned(&sunk, [0.0, 0.0, 3.0]));
}

// Each is three quarters of a drum, and they share two quarters of the disc at
// the joint. A quarter is empty below it and another above it, and the two meet
// only on the axis, so a union would touch itself there.
#[test]
fn arcs_that_overlap_in_two_places_leave_a_union_that_touches_itself() {
    let pi = std::f64::consts::PI;
    let low = three_quarters(0.0, 3.0, 0.0);
    let high = three_quarters(3.0, 2.0, pi);
    let options = BooleanOptions::default().with_tolerance(tolerance());
    let below = [9.0 * pi, 15.0 * pi + 12.0];
    let above = [6.0 * pi, 12.0 * pi + 8.0];
    for (a, b, alone) in [(&low, &high, below), (&high, &low, above)] {
        let (first, second) = pair(a, b);
        let union = boolean(first, second, Operation::Union, options.clone()).unwrap_err();
        let fault = union.fault();
        assert!(
            matches!(fault, BooleanFault::NonManifoldResult { .. }),
            "{fault:?}"
        );
        for (operation, want) in [
            (Operation::Intersection, None),
            (Operation::Subtraction, Some(alone)),
        ] {
            let (a, b) = pair(a, b);
            let made = boolean(a, b, operation, options.clone()).unwrap();
            let made = made.into_body();
            let Some(want) = want else {
                assert!(made.shells().is_empty());
                continue;
            };
            for (found, want) in measured(&made).into_iter().zip(want) {
                assert!(
                    (found - want).abs() < 1e-6,
                    "{operation:?}: {found} not {want}"
                );
            }
        }
    }
}

// The two arcs share both their ends and nothing between them.
#[test]
fn halves_of_one_drum_are_still_joined() {
    let half = |seam: f64| {
        let place = frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
        let turn = ParameterRange::new(seam, seam + std::f64::consts::PI).unwrap();
        let arc = Circle::new(place, 2.0, turn, tolerance()).unwrap();
        let [start, end] = [turn.start(), turn.end()].map(|t| arc.evaluate(t).unwrap());
        let back = Line::between(end, start, tolerance()).unwrap();
        let curves = vec![ProfileCurve::Circle(arc), ProfileCurve::Line(back)];
        let profile = Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
        let up = v(0.0, 0.0, 3.0);
        let made = crate::extrude_solid(&profile, up, tolerance(), IdSource::new()).unwrap();
        pair(made.body(), made.body()).0
    };
    let (a, b) = pair(&half(0.0), &half(std::f64::consts::PI));
    let options = BooleanOptions::default().with_tolerance(tolerance());
    let joined = boolean(a, b, Operation::Union, options)
        .unwrap()
        .into_body();
    let counts = [
        joined.vertices().iter().count(),
        joined.edges().iter().count(),
        joined.faces().iter().count(),
    ];
    assert_eq!(counts, [4, 8, 6]);
}

// The middles of some of these rims are on one another, and the whole circles
// are not one. At exactly the tolerance the last bit of a sine says whether a
// seam is first taken to touch the other wall.
#[test]
fn stacked_drums_off_their_axis_by_the_tolerance_or_more_are_refused() {
    let low = standing(2.0, [0.0, 0.0, 0.0], 3.0, 0.0);
    for off in [T, 65.0 / 64.0 * T, 1.5 * T] {
        for [x, y] in [[off, 0.0], [0.0, off]] {
            let high = standing(2.0, [x, y, 3.0], 2.0, 1.0);
            for fault in refusals(&low, &high) {
                let touches = matches!(fault, BooleanFault::TangentContact { .. });
                assert!(
                    matches!(fault, BooleanFault::EdgeOnFace { .. }) || off == T && touches,
                    "{x} {y}: {fault:?}"
                );
            }
        }
    }
}

/// The circle of `body` at the height `z`, and the flat face there.
fn rim_and_cap(body: &Body, z: f64) -> (Handle<Edge>, Handle<Face>) {
    let (rim, _) = body
        .edges()
        .iter()
        .find(|(_, edge)| {
            let curve = edge.curve();
            curve.as_any().is::<Circle>() && curve.evaluate(curve.domain().start()).unwrap().z == z
        })
        .unwrap();
    (rim, face_at(body, p(0.0, 0.0, z)))
}

#[test]
fn a_rim_on_a_rim_is_kept_as_found_from_the_first_body() {
    let (low, high) = stacked(1.0);
    let bodies = [&low, &high];
    let (vertices, ..) = new_vertices_along(&low, &high, tolerance(), true).unwrap();
    let [(one, cap), (two, base)] = [rim_and_cap(&low, 3.0), rim_and_cap(&high, 3.0)];
    let search = |side: usize, vertices: &[NewVertex], found: &mut Stretches| {
        let (edge, face) = [(one, base), (two, cap)][side];
        let faces = [(face, true)];
        stretches(bodies, side, edge, &faces, vertices, tolerance(), found)
    };
    let is_on_face = |found: Result<(), NewVertexError>| {
        matches!(
            found,
            Err(NewVertexError::Fault(BooleanFault::EdgeOnFace { .. }))
        )
    };
    let mut found = Stretches::new();
    search(0, &vertices, &mut found).unwrap();
    assert_eq!(found.len(), 2);
    search(1, &vertices, &mut found).unwrap();
    assert_eq!(found.len(), 2);
    // One that the first body's edge did not find.
    assert!(is_on_face(search(1, &vertices, &mut Stretches::new())));
    // The second's rim is not cut where the first's is, so it has no piece
    // between the two ends.
    let mut uncut = vertices.clone();
    for vertex in &mut uncut {
        vertex.edges.retain(|on| on.side == Operand::First);
    }
    assert!(is_on_face(search(0, &uncut, &mut Stretches::new())));
}

// Both rims are cut at the same two vertices, so only the middle tells their two
// pieces apart, and only the ends say that a piece is the one asked for.
#[test]
fn a_piece_is_the_one_with_both_the_ends_and_the_middle() {
    let (low, high) = stacked(1.0);
    let (vertices, ..) = new_vertices_along(&low, &high, tolerance(), true).unwrap();
    let (rim, _) = rim_and_cap(&high, 3.0);
    let curve = high.edges().get(rim).unwrap().curve();
    let cut_at: Vec<f64> = vertices
        .iter()
        .flat_map(|vertex| &vertex.edges)
        .filter(|on| on.side == Operand::Second && on.edge == rim)
        .map(|on| on.parameter)
        .collect();
    assert_eq!(cut_at.len(), 2);
    let piece =
        |ends, middle| piece_between(&high, 1, rim, &vertices, ends, middle, tolerance()).unwrap();
    // One inside each piece: the seams are at 0 and 1 radians.
    for angle in [0.5_f64, 3.5] {
        let middle = p(2.0 * angle.cos(), 2.0 * angle.sin(), 3.0);
        let at = parameter_on(curve, middle, tolerance()).unwrap();
        let start = cut_at
            .iter()
            .copied()
            .chain([curve.domain().start()])
            .filter(|&cut| cut <= at)
            .fold(f64::MIN, f64::max);
        let found = piece([0, 1], middle).unwrap();
        assert!(
            (found - start).abs() < 1e-9,
            "{angle}: {found}, not {start}"
        );
        for ends in [[0, 0], [1, 1], [0, 2]] {
            assert_eq!(piece(ends, middle), None, "{angle}: {ends:?}");
        }
    }
}

/// `outer` less `core`.
fn hollow(outer: &Body, core: &Body) -> Body {
    let (outer, core) = pair(outer, core);
    let options = BooleanOptions::default().with_tolerance(tolerance());
    let made = boolean(outer, core, Operation::Subtraction, options);
    made.unwrap().into_body()
}

/// Both orders find the contacts and give the volumes of the union, of what is
/// shared and of each less that, each in pi.
#[track_caller]
fn assert_overlap([a, b]: [&Body; 2], [union, shared]: [f64; 2]) {
    let options = BooleanOptions::default().with_tolerance(tolerance());
    let volume = |body: &Body| match body.shells().is_empty() {
        true => 0.0,
        false => measured(body)[0],
    };
    let [first, second] = [a, b].map(volume);
    let (shared, union) = (shared * std::f64::consts::PI, union * std::f64::consts::PI);
    for ([a, b], less) in [([a, b], first - shared), ([b, a], second - shared)] {
        let (a, b) = pair(a, b);
        let found = touching_contacts(&a, &b, tolerance());
        assert!(found.is_ok(), "{found:?}");
        for (operation, want) in [
            (Operation::Union, union),
            (Operation::Intersection, shared),
            (Operation::Subtraction, less),
        ] {
            let (a, b) = pair(&a, &b);
            let made = boolean(a, b, operation, options.clone());
            let made = made.unwrap_or_else(|e| panic!("{operation:?}: {e}"));
            let found = volume(made.body());
            // Walls that are off by less than the tolerance are one of the two.
            assert!(
                (found - want).abs() < 70.0 * T,
                "{operation:?}: {found} {want}"
            );
        }
    }
}

// Each pair overlaps with both solids on one side of the shared walls.
#[test]
fn drums_and_rings_with_rims_in_walls_that_face_one_way_are_answered() {
    let low = standing(2.0, [0.0, 0.0, 0.0], 3.0, 0.0);
    for seam in [0.0, 1.0] {
        for (other, want) in [
            (standing(2.0, [0.0, 0.0, 1.0], 4.0, seam), [20.0, 8.0]),
            (standing(2.0, [0.0, 0.0, 1.0], 1.0, seam), [12.0, 4.0]),
            (standing(2.0, [0.0, 0.0, 0.0], 5.0, seam), [20.0, 12.0]),
        ] {
            assert_overlap([&low, &other], want);
        }
    }
    let off = 63.0 / 64.0 * T;
    for (radius, x) in [
        (2.0 - off, 0.0),
        (2.0 + off, 0.0),
        (2.0, off),
        (2.0 + 0.5 * T, 0.25 * T),
        (2.0 - 0.25 * T, 0.5 * T),
    ] {
        let other = standing(radius, [x, 0.0, 1.0], 4.0, 1.0);
        assert_overlap([&low, &other], [20.0, 8.0]);
    }
    let tall = drum([0.0, 0.0, 0.0], EAST);
    for seam in [EAST, WEST] {
        assert_overlap([&tall, &drum([0.0, 0.0, 2.0], seam)], [24.0, 8.0]);
    }
    let wide = standing(2.0, [4.0, 4.0, 4.0], 8.0, 0.0);
    assert_overlap([&wide, &drum([4.0, 4.0, 8.0], EAST)], [32.0, 16.0]);
    // A thin ring that reaches down round the hole of a wider one, and a ring
    // inside a plate with its bore on a hole through it.
    let core = standing(1.0, [0.0, 0.0, -1.0], 5.0, 0.0);
    let ring = hollow(&standing(2.0, [0.0, 0.0, 0.0], 3.0, 0.0), &core);
    let core = standing(1.0, [0.0, 0.0, 1.0], 4.0, 0.0);
    let sleeve = hollow(&standing(1.5, [0.0, 0.0, 2.0], 2.0, 0.0), &core);
    assert_overlap([&ring, &sleeve], [10.25, 1.25]);
    let core = standing(2.0, [0.0, 0.0, 0.0], 4.0, 0.0);
    let inner = hollow(&standing(3.0, [0.0, 0.0, 1.0], 2.0, 0.0), &core);
    assert_overlap(
        [&holed(), &inner],
        [256.0 / std::f64::consts::PI - 16.0, 10.0],
    );
}

// What the two share of their height is two quarters that meet at the axis.
#[test]
fn arcs_sunk_into_one_another_in_two_places_share_parts_that_touch() {
    let low = three_quarters(0.0, 3.0, 0.0);
    let sunk = three_quarters(2.0, 2.0, std::f64::consts::PI);
    let options = BooleanOptions::default().with_tolerance(tolerance());
    for ([first, second], less) in [([&low, &sunk], 7.0), ([&sunk, &low], 4.0)] {
        for (operation, want) in [(Operation::Union, 13.0), (Operation::Subtraction, less)] {
            let (a, b) = pair(first, second);
            let made = boolean(a, b, operation, options.clone()).unwrap();
            let found = measured(made.body())[0];
            let want = want * std::f64::consts::PI;
            assert!((found - want).abs() < 1e-6 * want, "{operation:?}: {found}");
        }
        let (a, b) = pair(first, second);
        let refused = boolean(a, b, Operation::Intersection, options.clone()).unwrap_err();
        let touches = matches!(refused.fault(), BooleanFault::NonManifoldResult { .. });
        assert!(touches, "{refused}");
    }
}
