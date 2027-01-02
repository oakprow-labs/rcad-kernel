//! Contacts along edges, listed by hand. The tolerance is `2^-10` mm and
//! coordinates are whole numbers or multiples of it.

use super::*;
use crate::face_pairs::faces_by_id;
use crate::locate::{foot_on, locate_in_face};
use crate::locate_solid::tests::bodies::stored;
use crate::new_vertices::EdgeAt;
use crate::split_edges::split_edges;
use crate::test_lean::{Off, cut_at_a_lean};
use crate::{BooleanFault, EntityRef, Operand, Operation, PointInFace};
use construct::{Profile, ProfileCurve};
use geometry::{Circle, Curve, Frame, Line, ParameterRange, RigidTransform};
use test_bodies::placements::Placements;
use test_bodies::{block, cylinder};
use topology::IdSource;

mod curved;
mod labels;
mod walls;

const T: f64 = 1.0 / 1024.0;

fn tolerance() -> Tolerance {
    Tolerance::new(T, 1e-11).unwrap()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vector3 {
    Vector3::new(x, y, z)
}

fn frame(origin: Point3, z: Vector3, x: Vector3) -> Frame {
    Frame::new(origin, z, x, tolerance()).unwrap()
}

fn boxed(low: [f64; 3], high: [f64; 3]) -> Body {
    let size = [0, 1, 2].map(|k| high[k] - low[k]);
    let [x, y, z] = low;
    let place = frame(p(x, y, z), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    block(size, &place, tolerance()).unwrap().body
}

fn cube() -> Body {
    boxed([0.0; 3], [8.0; 3])
}

/// The polygon with these corners pushed along `by`.
fn prism(corners: &[[f64; 3]], by: [f64; 3]) -> Body {
    let at = |i: usize| {
        let [x, y, z] = corners[i % corners.len()];
        p(x, y, z)
    };
    let curves = (0..corners.len())
        .map(|i| Line::between(at(i), at(i + 1), tolerance()).unwrap())
        .map(ProfileCurve::Line)
        .collect();
    let profile = Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
    let by = v(by[0], by[1], by[2]);
    let made = crate::extrude_solid(&profile, by, tolerance(), IdSource::new()).unwrap();
    pair(made.body(), made.body()).0
}

/// The two bodies as copies on one ID source, so that they share no ID.
fn pair(a: &Body, b: &Body) -> (Body, Body) {
    let ids = IdSource::new();
    let mut first = Body::new(ids.clone());
    first.copy_from_with_new_ids(a).unwrap();
    let mut second = Body::new(ids);
    second.copy_from_with_new_ids(b).unwrap();
    (first, second)
}

/// A square standing on its edge from `(4, 2, z)` to `(4, 6, z)`.
fn diamond(z: f64) -> Body {
    prism(
        &[
            [4.0, 2.0, z],
            [6.0, 2.0, z + 2.0],
            [4.0, 2.0, z + 4.0],
            [2.0, 2.0, z + 2.0],
        ],
        [0.0, 4.0, 0.0],
    )
}

/// A contact: its ends, whether it is in a face (`I`) or on an edge (`O`) of
/// each operand, and whether the bodies cross there.
type Want = ([[f64; 3]; 2], [char; 2], bool);

/// Checks that the handles of a contact hold it, and gives what it is.
fn seen(
    bodies: [&Body; 2],
    vertices: &[NewVertex],
    contact: &EdgeContact,
) -> ([Point3; 2], [char; 2], bool) {
    let ends = contact.ends.map(|i| vertices[i].position);
    let middle = p(
        0.5 * (ends[0].x + ends[1].x),
        0.5 * (ends[0].y + ends[1].y),
        0.5 * (ends[0].z + ends[1].z),
    );
    let kinds = [0, 1].map(|side| match contact.of[side] {
        Place::In(face) => {
            let at = locate_in_face(bodies[side], face, middle, tolerance()).unwrap();
            assert_eq!(at, PointInFace::Inside);
            'I'
        }
        Place::On(edge) => {
            let curve = bodies[side].edges().get(edge).unwrap().curve();
            let foot = foot_on(curve, middle, tolerance()).unwrap();
            assert!((foot - middle).length() < 2.0 * T);
            'O'
        }
    });
    (ends, kinds, contact.crosses)
}

/// The two bodies as they are and moved to each of eight places, in both
/// orders, have exactly these contacts.
#[track_caller]
fn assert_contacts(a: &Body, b: &Body, want: &[Want]) {
    let mut places = Placements::new(29, 50.0, tolerance()).unwrap();
    let level = frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let turned: Vec<_> = (0..8).map(|_| places.general()).collect();
    for (number, place) in [level].into_iter().chain(turned).enumerate() {
        let moved = RigidTransform::new(place);
        let (mut a, mut b) = pair(a, b);
        a.transform(&moved, tolerance()).unwrap();
        b.transform(&moved, tolerance()).unwrap();
        for swapped in [false, true] {
            let what = format!("place {number}, swapped {swapped}");
            let bodies = if swapped { [&b, &a] } else { [&a, &b] };
            let (vertices, contacts) = edge_contacts(bodies[0], bodies[1], tolerance())
                .unwrap_or_else(|error| panic!("{what}: {error:?}"));
            let mut left: Vec<_> = contacts
                .iter()
                .map(|contact| seen(bodies, &vertices, contact))
                .collect();
            assert_eq!(left.len(), want.len(), "{what}: {left:?}");
            for &(ends, mut kinds, crosses) in want {
                if swapped {
                    kinds.reverse();
                }
                let [from, to] = ends.map(|[x, y, z]| moved.apply_point(p(x, y, z)).unwrap());
                let near = |a: Point3, b: Point3| (a - b).length() < 2.0 * T;
                let found = left.iter().position(|&([a, b], k, c)| {
                    (near(a, from) && near(b, to) || near(a, to) && near(b, from))
                        && (k, c) == (kinds, crosses)
                });
                let found =
                    found.unwrap_or_else(|| panic!("{what}: no {ends:?} {kinds:?} in {left:?}"));
                left.remove(found);
            }
        }
    }
}

fn fault(a: &Body, b: &Body) -> BooleanFault {
    match edge_contacts(a, b, tolerance()) {
        Err(NewVertexError::Fault(fault)) => fault,
        other => panic!("not a fault: {other:?}"),
    }
}

#[track_caller]
fn assert_edge_on_face(a: &Body, b: &Body) {
    let (a, b) = pair(a, b);
    for (a, b) in [(&a, &b), (&b, &a)] {
        let found = fault(a, b);
        assert!(
            matches!(found, BooleanFault::EdgeOnFace { .. }),
            "{found:?}"
        );
    }
}

// --- the judge ---------------------------------------------------------------

/// The direction `eighth` eighths of a turn round z.
fn way(eighth: usize) -> Vector3 {
    const S: f64 = std::f64::consts::FRAC_1_SQRT_2;
    let [x, y] = [
        [1.0, 0.0],
        [S, S],
        [0.0, 1.0],
        [-S, S],
        [-1.0, 0.0],
        [-S, -S],
        [0.0, -1.0],
        [S, -S],
    ][eighth];
    v(x, y, 0.0)
}

/// Every pair of pairs of the eight directions, against the order in which they
/// come round: the pairs cross if the owner changes at every one of the four.
#[test]
fn directions_cross_where_their_owners_alternate_round_the_edge() {
    let mut counted = [0; 3];
    for code in 0..8_usize.pow(4) {
        let at = [0, 1, 2, 3].map(|k| code / 8_usize.pow(k) % 8);
        let [a, b, c, d] = at;
        if a == b || c == d {
            continue;
        }
        let shared = [a, b].iter().any(|x| [c, d].contains(x));
        let owners: Vec<bool> = (0..8)
            .filter(|eighth| at.contains(eighth))
            .map(|eighth| eighth == a || eighth == b)
            .collect();
        let found = alternate([way(a), way(b)], [way(c), way(d)], v(0.0, 0.0, 1.0), 1e-11);
        if shared {
            let [i, j] = found.unwrap_err();
            assert_eq!([a, b][i], [c, d][j], "{at:?}");
            counted[0] += 1;
        } else {
            let crosses = (0..4).all(|k| owners[k] != owners[(k + 1) % 4]);
            assert_eq!(found, Ok(crosses), "{at:?}");
            // The other way along the edge sees the same.
            let back = alternate([way(a), way(b)], [way(c), way(d)], v(0.0, 0.0, -1.0), 1e-11);
            assert_eq!(back, Ok(crosses), "{at:?}");
            counted[1 + usize::from(crosses)] += 1;
        }
    }
    // 8 * 7 * 8 * 7 choices, of which 8 * 7 * 6 * 5 are four directions, a
    // third of them alternating.
    assert_eq!(counted, [3136 - 1680, 1120, 560]);
}

#[test]
fn directions_strictly_within_the_angular_tolerance_are_one() {
    let angle: f64 = 1.0 / 1024.0 / 1024.0 / 1024.0 / 64.0;
    // A step of `angle` from x, for which the sine that is measured is exact.
    let near = v(1.0, angle, 0.0);
    for (angular, apart) in [
        (angle.next_down(), true),
        (angle, true),
        (angle.next_up(), false),
    ] {
        let found = alternate([way(0), way(2)], [near, way(4)], v(0.0, 0.0, 1.0), angular);
        assert_eq!(found.is_ok(), apart, "{angular}");
        if !apart {
            assert_eq!(found, Err([0, 0]));
        }
    }
}

// --- where the contacts are --------------------------------------------------

#[test]
fn boxes_that_share_part_of_an_edge_line_touch_along_it() {
    let other = boxed([8.0, 2.0, 8.0], [12.0, 6.0, 12.0]);
    let want: [Want; 1] = [([[8.0, 2.0, 8.0], [8.0, 6.0, 8.0]], ['O', 'O'], false)];
    assert_contacts(&cube(), &other, &want);
    // The same two bodies built from other corners, with other IDs on the faces.
    let half_turn = |x: f64, y: f64, z: f64| frame(p(x, y, z), v(0.0, 0.0, 1.0), v(-1.0, 0.0, 0.0));
    let cube = block([8.0; 3], &half_turn(8.0, 8.0, 0.0), tolerance())
        .unwrap()
        .body;
    let other = block([4.0; 3], &half_turn(12.0, 6.0, 8.0), tolerance())
        .unwrap()
        .body;
    assert_contacts(&cube, &other, &want);
}

#[test]
fn a_prism_on_its_edge_touches_the_face_along_it() {
    let want: [Want; 1] = [([[4.0, 2.0, 8.0], [4.0, 6.0, 8.0]], ['I', 'O'], false)];
    assert_contacts(&cube(), &diamond(8.0), &want);
}

#[test]
fn a_prism_sunk_to_its_middle_crosses_the_face_along_two_edges() {
    let want: [Want; 2] = [
        ([[2.0, 2.0, 8.0], [2.0, 6.0, 8.0]], ['I', 'O'], true),
        ([[6.0, 2.0, 8.0], [6.0, 6.0, 8.0]], ['I', 'O'], true),
    ];
    assert_contacts(&cube(), &diamond(6.0), &want);
}

#[test]
fn a_box_in_the_inner_edge_of_an_l_shaped_block_touches_it() {
    let block = prism(
        &[
            [0.0, 0.0, 0.0],
            [8.0, 0.0, 0.0],
            [8.0, 0.0, 4.0],
            [4.0, 0.0, 4.0],
            [4.0, 0.0, 8.0],
            [0.0, 0.0, 8.0],
        ],
        [0.0, 8.0, 0.0],
    );
    let inside = boxed([2.0, 2.0, 2.0], [4.0, 6.0, 4.0]);
    let want: [Want; 1] = [([[4.0, 2.0, 4.0], [4.0, 6.0, 4.0]], ['O', 'O'], false)];
    assert_contacts(&block, &inside, &want);
}

/// A plate 2 thick whose top is an L: `[0, 8] x [0, 4]` and `[0, 4] x [4, 8]`.
fn l_plate() -> Body {
    prism(
        &[
            [0.0, 0.0, 0.0],
            [8.0, 0.0, 0.0],
            [8.0, 4.0, 0.0],
            [4.0, 4.0, 0.0],
            [4.0, 8.0, 0.0],
            [0.0, 8.0, 0.0],
        ],
        [0.0, 0.0, 2.0],
    )
}

// The edge from x = 2 to 10 at y = 4 is over the face, then along its edge,
// then past the plate.
#[test]
fn an_edge_in_a_face_and_then_along_its_edge_has_a_contact_for_each() {
    let square = prism(
        &[
            [2.0, 4.0, 2.0],
            [2.0, 6.0, 4.0],
            [2.0, 4.0, 6.0],
            [2.0, 2.0, 4.0],
        ],
        [8.0, 0.0, 0.0],
    );
    let want: [Want; 2] = [
        ([[2.0, 4.0, 2.0], [4.0, 4.0, 2.0]], ['I', 'O'], false),
        ([[4.0, 4.0, 2.0], [8.0, 4.0, 2.0]], ['O', 'O'], false),
    ];
    assert_contacts(&l_plate(), &square, &want);
    // With a face on each side of the top, it crosses the top and only touches
    // the plate's edge.
    let wedge = prism(
        &[[2.0, 4.0, 2.0], [2.0, 6.0, 4.0], [2.0, 6.0, 1.0]],
        [8.0, 0.0, 0.0],
    );
    let want: [Want; 2] = [
        ([[2.0, 4.0, 2.0], [4.0, 4.0, 2.0]], ['I', 'O'], true),
        ([[4.0, 4.0, 2.0], [8.0, 4.0, 2.0]], ['O', 'O'], false),
    ];
    assert_contacts(&l_plate(), &wedge, &want);
}

/// `body` with the edge through `at` cut there.
fn cut(body: &Body, at: [f64; 3]) -> Body {
    let [x, y, z] = at;
    let at = p(x, y, z);
    let (edge, parameter) = body
        .edges()
        .iter()
        .find_map(|(handle, edge)| {
            let line = edge.curve().as_any().downcast_ref::<Line>()?;
            let found = line.nearest_point(at).ok()?;
            (found.distance < T).then_some((handle, found.parameter))
        })
        .unwrap();
    let vertex = NewVertex {
        position: at,
        tolerance: None,
        old: Vec::new(),
        edges: vec![EdgeAt {
            side: Operand::First,
            edge,
            parameter,
        }],
        faces: Vec::new(),
    };
    split_edges(body, Operand::First, &[vertex], tolerance())
        .unwrap()
        .body
}

// Both edges at the vertex lie in the other's faces, so it is found by their
// ends alone.
#[test]
fn an_edge_with_a_vertex_in_its_middle_has_a_contact_on_each_side() {
    let square = cut(&diamond(8.0), [4.0, 4.0, 8.0]);
    let want: [Want; 2] = [
        ([[4.0, 2.0, 8.0], [4.0, 4.0, 8.0]], ['I', 'O'], false),
        ([[4.0, 4.0, 8.0], [4.0, 6.0, 8.0]], ['I', 'O'], false),
    ];
    assert_contacts(&cube(), &square, &want);
    let cube = cut(&cube(), [8.0, 4.0, 8.0]);
    let other = boxed([8.0, 2.0, 8.0], [12.0, 6.0, 12.0]);
    let want: [Want; 2] = [
        ([[8.0, 2.0, 8.0], [8.0, 4.0, 8.0]], ['O', 'O'], false),
        ([[8.0, 4.0, 8.0], [8.0, 6.0, 8.0]], ['O', 'O'], false),
    ];
    assert_contacts(&cube, &other, &want);
}

// A drum lying with its seam in the top of the cube.
#[test]
fn a_seam_in_a_face_crosses_it() {
    let place = frame(p(4.0, 2.0, 8.0), v(0.0, 1.0, 0.0), v(1.0, 0.0, 0.0));
    let drum = cylinder(2.0, 4.0, &place, tolerance()).unwrap().body;
    let want: [Want; 1] = [([[6.0, 2.0, 8.0], [6.0, 6.0, 8.0]], ['I', 'O'], true)];
    assert_contacts(&cube(), &drum, &want);
}

// `meet` calls the rims of such a drum tangent before any contact is judged, so
// the judge is asked directly.
#[test]
fn a_wall_along_a_face_on_another_surface_is_tangent() {
    // Its axis leans out of the top by 2^-9 about the middle, so that it is two
    // tolerances off it at one end and two into it at the other: no touch.
    let lean = 1.0 / 512.0;
    let up = v(0.0, 1.0, lean).normalized().unwrap();
    let down = v(0.0, lean, -1.0).normalized().unwrap();
    let place = frame(p(4.0, 4.0, 10.0) - up * 2.0, up, down);
    let drum = cylinder(2.0, 4.0, &place, tolerance()).unwrap().body;
    let (cube, drum) = pair(&cube(), &drum);
    let middle = p(4.0, 4.0, 8.0);
    let top = faces_by_id(&cube)
        .into_iter()
        .find(|&f| locate_in_face(&cube, f, middle, tolerance()).unwrap() == PointInFace::Inside)
        .unwrap();
    let seam = drum
        .edges()
        .iter()
        .find(|(_, edge)| edge.curve().as_any().is::<Line>())
        .unwrap()
        .0;
    let wall = faces_by_id(&drum)
        .into_iter()
        .find(|&f| {
            locate_in_face(&drum, f, middle, tolerance()).unwrap() != PointInFace::Outside
                && drum
                    .faces()
                    .get(f)
                    .unwrap()
                    .surface()
                    .as_any()
                    .is::<geometry::Cylinder>()
        })
        .unwrap();
    let found = judged(
        [&cube, &drum],
        [Place::In(top), Place::On(seam)],
        (1, seam),
        middle,
        tolerance(),
    );
    let fault = BooleanFault::TangentContact {
        first: EntityRef::face(cube.faces().id(top).unwrap()),
        second: EntityRef::face(drum.faces().id(wall).unwrap()),
    };
    assert_eq!(found, Err(NewVertexError::Fault(fault)));
}

// --- what is refused ---------------------------------------------------------

#[test]
fn faces_that_overlap_are_refused_as_an_edge_on_a_face() {
    // Flush only within what they store: two tolerances short.
    let short = 8.0 - 2.0 * T;
    for other in [
        boxed([2.0, 2.0, 4.0], [6.0, 6.0, short]),
        boxed([4.0, 2.0, 2.0], [short, 6.0, 6.0]),
        boxed([4.0, 4.0, 4.0], [12.0, 12.0, short]),
        boxed([2.0 * T; 3], [short; 3]),
    ] {
        assert_edge_on_face(&cube(), &stored(&other, 3.0 * T));
    }
}

#[test]
fn faces_that_overlap_with_both_solids_on_one_side_are_taken() {
    for other in [
        boxed([2.0, 2.0, 4.0], [6.0, 6.0, 8.0]),
        boxed([4.0, 2.0, 2.0], [8.0, 6.0, 6.0]),
        boxed([4.0, 4.0, 4.0], [12.0, 12.0, 8.0]),
        cube(),
    ] {
        assert_flush(&cube(), &other);
    }
}

/// That the two have contacts where faces of both are on one another with both
/// solids on one side, and none with one on each.
#[track_caller]
fn assert_flush(a: &Body, b: &Body) {
    let (a, b) = pair(a, b);
    for (a, b) in [(&a, &b), (&b, &a)] {
        let contacts = edge_contacts(a, b, tolerance()).unwrap().1;
        let labels = contacts.iter().flat_map(|c| c.sides.into_iter().flatten());
        let on: Vec<_> = labels.filter(|l| matches!(l, Lie::On { .. })).collect();
        assert!(!on.is_empty());
        assert!(on.iter().all(|&l| l == Lie::On { same: true }), "{on:?}");
    }
}

#[test]
fn faces_that_overlap_with_one_solid_on_each_side_are_taken() {
    for other in [
        boxed([2.0, 2.0, 8.0], [6.0, 6.0, 12.0]),
        boxed([8.0, 2.0, 2.0], [12.0, 6.0, 6.0]),
        boxed([4.0, 4.0, 8.0], [12.0, 12.0, 12.0]),
    ] {
        assert_taken(&cube(), &other);
    }
}

/// In both orders the two have contacts, and every label of faces on one another
/// is for one solid on each side.
#[track_caller]
fn assert_taken(a: &Body, b: &Body) {
    let (a, b) = pair(a, b);
    for (a, b) in [(&a, &b), (&b, &a)] {
        let contacts = edge_contacts(a, b, tolerance()).unwrap().1;
        let labels = contacts.iter().flat_map(|c| c.sides.into_iter().flatten());
        let on: Vec<_> = labels.filter(|l| matches!(l, Lie::On { .. })).collect();
        assert!(!on.is_empty());
        assert!(on.iter().all(|&l| l == Lie::On { same: false }), "{on:?}");
    }
}

#[test]
fn curved_contacts_are_refused() {
    let up = |x, y, z| frame(p(x, y, z), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let drum = |radius, at: Frame| cylinder(radius, 4.0, &at, tolerance()).unwrap().body;
    // Standing over the top within what its rim stores only, and end to end
    // with one rim for both.
    let mut over = drum(2.0, up(4.0, 4.0, 8.0 + 2.0 * T));
    let edges: Vec<_> = over.edges().iter().map(|(edge, _)| edge).collect();
    for edge in edges {
        over.set_edge_tolerance(edge, Some(3.0 * T)).unwrap();
    }
    assert_edge_on_face(&cube(), &over);
    // One inside the other's wall for half its height.
    let low = drum(2.0, up(0.0, 0.0, 0.0));
    let turned = frame(p(0.0, 0.0, 2.0), v(0.0, 0.0, 1.0), v(0.0, 1.0, 0.0));
    for high in [drum(2.0, up(0.0, 0.0, 2.0)), drum(2.0, turned)] {
        // Its top is cut at a lean inside the first's wall.
        let cut = cut_at_a_lean(
            &high,
            &up(0.0, 0.0, 3.0),
            0.25,
            Off::Above,
            16.0,
            tolerance(),
        );
        let (a, b) = pair(&low, &cut);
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
}

#[test]
fn drums_end_to_end_are_contacts_on_the_rim_where_the_bodies_cross() {
    let up = |z| frame(p(0.0, 0.0, z), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let drum = |at: Frame| cylinder(2.0, 4.0, &at, tolerance()).unwrap().body;
    let turned = frame(p(0.0, 0.0, 4.0), v(0.0, 0.0, 1.0), v(0.0, 1.0, 0.0));
    for (high, count) in [(drum(up(4.0)), 1), (drum(turned), 2)] {
        let (a, b) = pair(&drum(up(0.0)), &high);
        for (a, b) in [(&a, &b), (&b, &a)] {
            let contacts = touching_contacts(a, b, tolerance()).unwrap().1;
            let rims: Vec<_> = contacts.iter().filter(|c| c.range.is_some()).collect();
            assert_eq!(rims.len(), count, "{contacts:?}");
            assert!(rims.iter().all(|c| c.crosses), "{contacts:?}");
        }
    }
}

#[test]
fn a_rim_in_a_flat_face_is_a_contact_where_the_bodies_cross() {
    let up = |x, y, z| frame(p(x, y, z), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let drum = |radius, at: Frame| cylinder(radius, 4.0, &at, tolerance()).unwrap().body;
    let low = drum(2.0, up(0.0, 0.0, 0.0));
    for (flat, round) in [
        (cube(), drum(2.0, up(4.0, 4.0, 8.0))),
        (low, drum(1.0, up(0.0, 0.0, 4.0))),
    ] {
        let (a, b) = pair(&flat, &round);
        for (a, b) in [(&a, &b), (&b, &a)] {
            let contacts = edge_contacts(a, b, tolerance()).unwrap().1;
            let [contact] = &contacts[..] else {
                panic!("{contacts:?}");
            };
            assert!(contact.crosses && contact.range.is_some());
        }
    }
}

// An edge 2 T over the face that stores 3 T: within what it stores only.
#[test]
fn a_contact_that_only_a_stored_tolerance_makes_is_refused() {
    let mut square = diamond(8.0 + 2.0 * T);
    let edges: Vec<_> = square.edges().iter().map(|(edge, _)| edge).collect();
    for edge in edges {
        square.set_edge_tolerance(edge, Some(3.0 * T)).unwrap();
    }
    assert_edge_on_face(&cube(), &square);
    // Beside the top's edge and in the top's plane: within what it stores of
    // that edge only.
    let mut beside = prism(
        &[
            [8.0 + 2.0 * T, 2.0, 8.0],
            [10.0, 2.0, 10.0],
            [8.0 + 2.0 * T, 2.0, 12.0],
            [6.0, 2.0, 10.0],
        ],
        [0.0, 4.0, 0.0],
    );
    let inner = beside
        .edges()
        .iter()
        .find(|(_, edge)| {
            let curve = edge.curve();
            let domain = curve.domain();
            [domain.start(), domain.end()]
                .iter()
                .all(|&t| curve.evaluate(t).unwrap().x < 9.0 && curve.evaluate(t).unwrap().z < 9.0)
        })
        .unwrap()
        .0;
    beside.set_edge_tolerance(inner, Some(3.0 * T)).unwrap();
    assert_edge_on_face(&cube(), &beside);
}

// Leaving the top's edge at x = 8, 0.7 T beside it and rising 8 T in 10, on an
// edge that stores 3 T: the middle of the stretch from y = 2.4 to 3.75 is
// strictly within the tolerance of the top's plane and further than it from the
// top's edge.
#[test]
fn a_stretch_off_an_edge_by_more_than_the_tolerance_that_the_edge_stores_is_refused() {
    let x = 8.0 + 0.7 * T;
    let mut wedge = prism(
        &[
            [x, 2.0, 8.0],
            [x + 2.0, 2.0, 9.0],
            [x + 2.0, 2.0, 11.0],
            [x + 1.0, 2.0, 10.0],
        ],
        [0.0, 10.0, 8.0 * T],
    );
    let long = edge_at(&wedge, p(x, 7.0, 8.0 + 4.0 * T));
    wedge.set_edge_tolerance(long, Some(3.0 * T)).unwrap();
    assert_edge_on_face(&cube(), &wedge);
}

// --- boundaries --------------------------------------------------------------

// Past the ridge of a roof, in the plane of one side and 0.7 T off the other:
// 2 T from the ridge, which stores 3 T.
#[test]
fn a_contact_that_is_off_the_edge_and_near_both_faces_is_refused() {
    let rise = 45.0 / 64.0;
    let mut roof = prism(
        &[
            [0.0, 0.0, 0.0],
            [8.0, 0.0, 0.0],
            [8.0, 0.0, 8.0],
            [4.0, 0.0, 8.0 + rise],
            [0.0, 0.0, 8.0],
        ],
        [0.0, 8.0, 0.0],
    );
    let ridge = roof
        .edges()
        .iter()
        .find(|(_, edge)| {
            let curve = edge.curve();
            let domain = curve.domain();
            [domain.start(), domain.end()].iter().all(|&t| {
                let end = curve.evaluate(t).unwrap();
                end.x == 4.0 && end.z > 8.0
            })
        })
        .unwrap()
        .0;
    roof.set_edge_tolerance(ridge, Some(3.0 * T)).unwrap();
    let (x, z) = (4.0 + 2.0 * T, 8.0 + rise + 2.0 * T * rise / 4.0);
    // A second shallow roof upside down, whose sides leave its ridge at 5 and
    // 200 degrees: the roof's ridge is within 0.4 T of both.
    let out = |degrees: f64| {
        let (sin, cos) = degrees.to_radians().sin_cos();
        [x + 4.0 * cos, z + 4.0 * sin]
    };
    let ([ax, az], [bx, bz]) = (out(5.0), out(200.0));
    let square = prism(
        &[
            [x, 2.0, z],
            [ax, 2.0, az],
            [ax, 2.0, z + 4.0],
            [bx, 2.0, z + 4.0],
            [bx, 2.0, bz],
        ],
        [0.0, 4.0, 0.0],
    );
    assert_edge_on_face(&roof, &square);
}

/// The largest height over 8 that is strictly under the tolerance.
fn under() -> f64 {
    (8.0 + T).next_down() - 8.0
}

#[test]
fn an_edge_over_a_face_is_a_contact_only_below_the_tolerance() {
    for over in [0.5 * T, 0.99 * T] {
        let z = 8.0 + over;
        let want: [Want; 1] = [([[4.0, 2.0, z], [4.0, 6.0, z]], ['I', 'O'], false)];
        assert_contacts(&cube(), &diamond(z), &want);
    }
    // Where the bodies are level, the heights are exact.
    for (over, contacts) in [(under(), 1), (T, 0)] {
        let (a, b) = pair(&cube(), &diamond(8.0 + over));
        for (a, b) in [(&a, &b), (&b, &a)] {
            let found = edge_contacts(a, b, tolerance()).unwrap().1;
            assert_eq!(found.len(), contacts, "{over}");
        }
    }
}

// The edges lean by just under T over their length, so each body's own edges
// point another way than the other's: the four directions share one tangent.
#[test]
fn edges_that_lean_by_just_under_the_tolerance_are_still_contacts() {
    let lean = 0.99 * T;
    let square = |corners: [[f64; 3]; 4]| prism(&corners, [0.0, 4.0, lean]);
    let on = square([
        [4.0, 2.0, 8.0],
        [6.0, 2.0, 10.0],
        [4.0, 2.0, 12.0],
        [2.0, 2.0, 10.0],
    ]);
    let want: [Want; 1] = [([[4.0, 2.0, 8.0], [4.0, 6.0, 8.0 + lean]], ['I', 'O'], false)];
    assert_contacts(&cube(), &on, &want);
    let sunk = square([
        [2.0, 2.0, 8.0],
        [4.0, 2.0, 10.0],
        [6.0, 2.0, 8.0],
        [4.0, 2.0, 6.0],
    ]);
    let want: [Want; 2] = [
        ([[2.0, 2.0, 8.0], [2.0, 6.0, 8.0 + lean]], ['I', 'O'], true),
        ([[6.0, 2.0, 8.0], [6.0, 6.0, 8.0 + lean]], ['I', 'O'], true),
    ];
    assert_contacts(&cube(), &sunk, &want);
    let beside = square([
        [8.0, 2.0, 8.0],
        [10.0, 2.0, 10.0],
        [8.0, 2.0, 12.0],
        [6.0, 2.0, 10.0],
    ]);
    let want: [Want; 1] = [([[8.0, 2.0, 8.0], [8.0, 6.0, 8.0 + lean]], ['O', 'O'], false)];
    assert_contacts(&cube(), &beside, &want);
}

/// A block over the top whose bottom rises by `rise` from x = 2 to x = 6.
fn wedge(rise: f64) -> Body {
    prism(
        &[
            [2.0, 2.0, 8.0],
            [6.0, 2.0, 8.0 + rise],
            [6.0, 2.0, 10.0],
            [2.0, 2.0, 10.0],
        ],
        [0.0, 4.0, 0.0],
    )
}

/// The face of `body` that `at` is inside.
fn face_at(body: &Body, at: Point3) -> Handle<Face> {
    faces_by_id(body)
        .into_iter()
        .find(|&f| locate_in_face(body, f, at, tolerance()).unwrap() == PointInFace::Inside)
        .unwrap()
}

#[test]
fn faces_overlap_if_they_stay_strictly_under_the_tolerance_apart() {
    for (rise, held) in [(under(), true), (T, false), (2.0 * T, false)] {
        let (cube, wedge) = pair(&cube(), &wedge(rise));
        let faces = [
            (&cube, face_at(&cube, p(4.0, 4.0, 8.0))),
            (&wedge, face_at(&wedge, p(4.0, 4.0, 8.0 + 0.5 * rise))),
        ];
        // From the edge at x = 2, both faces go towards x = 6.
        let ways = [v(1.0, 0.0, 0.0), v(4.0, 0.0, rise).normalized().unwrap()];
        let from = p(2.0, 4.0, 8.0);
        assert_eq!(
            overlapping(faces, ways, from, tolerance()).unwrap(),
            held,
            "{rise}"
        );
        let swapped = [faces[1], faces[0]];
        let ways = [ways[1], ways[0]];
        assert_eq!(
            overlapping(swapped, ways, from, tolerance()).unwrap(),
            held,
            "{rise}"
        );
    }
}

// The dot product of the two ways is `near` to the bit.
#[test]
fn faces_overlap_only_if_they_leave_the_contact_strictly_within_sixty_degrees() {
    let (cube, flat) = pair(&cube(), &wedge(0.0));
    let faces = [
        (&cube, face_at(&cube, p(4.0, 4.0, 8.0))),
        (&flat, face_at(&flat, p(4.0, 4.0, 8.0))),
    ];
    let from = p(2.0, 4.0, 8.0);
    for (near, held) in [
        (0.5_f64.next_down(), false),
        (0.5, false),
        (0.5_f64.next_up(), true),
    ] {
        let ways = [v(1.0, 0.0, 0.0), v(near, (1.0 - near * near).sqrt(), 0.0)];
        let found = overlapping(faces, ways, from, tolerance()).unwrap();
        assert_eq!(found, held, "{near}");
    }
}

// From the edge at x = 2 the top of the cube reaches 6 and the block 12: the
// block is off the top by 1.5 T at its own far side, and by 0.75 T at the cube's.
#[test]
fn faces_are_compared_over_the_width_of_the_narrower_one() {
    let wide = prism(
        &[
            [2.0, 2.0, 8.0],
            [14.0, 2.0, 8.0 + 1.5 * T],
            [14.0, 2.0, 10.0],
            [2.0, 2.0, 10.0],
        ],
        [0.0, 4.0, 0.0],
    );
    let (cube, wide) = pair(&cube(), &wide);
    let faces = [
        (&cube, face_at(&cube, p(4.0, 4.0, 8.0))),
        (&wide, face_at(&wide, p(8.0, 4.0, 8.0 + 0.75 * T))),
    ];
    let ways = [v(1.0, 0.0, 0.0), v(8.0, 0.0, T).normalized().unwrap()];
    let from = p(2.0, 4.0, 8.0);
    assert!(overlapping(faces, ways, from, tolerance()).unwrap());
    let swapped = [faces[1], faces[0]];
    assert!(overlapping(swapped, [ways[1], ways[0]], from, tolerance()).unwrap());
}

// Walls of one cylinder lie on one another. A wall and a plane that leave a
// line in one direction are on two surfaces, however near.
#[test]
fn walls_overlap_only_with_walls_of_their_own_cylinder() {
    let drum = |radius| {
        let place = frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
        cylinder(radius, 4.0, &place, tolerance()).unwrap().body
    };
    let wall = |body: &Body| {
        faces_by_id(body)
            .into_iter()
            .find(|&f| {
                let surface = body.faces().get(f).unwrap().surface();
                surface.as_any().is::<geometry::Cylinder>()
            })
            .unwrap()
    };
    let ways = [v(0.0, 1.0, 0.0); 2];
    let from = p(2.0, 0.0, 2.0);
    let (one, same, wider) = (drum(2.0), drum(2.0), drum(2.0 + 2.0 * T));
    let beside = boxed([2.0, 0.0, 0.0], [4.0, 4.0, 4.0]);
    let flat = face_at(&beside, p(2.0, 2.0, 2.0));
    for (other, face, held) in [
        (&same, wall(&same), true),
        (&wider, wall(&wider), false),
        (&beside, flat, false),
    ] {
        let faces = [(&one, wall(&one)), (other, face)];
        let found = overlapping(faces, ways, from, tolerance()).unwrap();
        assert_eq!(found, held);
    }
    // A strip 1 wide is within T of a wall of radius 4096, and is not on it.
    let (large, strip) = (drum(4096.0), boxed([4096.0, 0.0, 0.0], [4097.0, 1.0, 4.0]));
    let faces = [
        (&large, wall(&large)),
        (&strip, face_at(&strip, p(4096.0, 0.5, 2.0))),
    ];
    let from = p(4096.0, 0.0, 2.0);
    assert!(!overlapping(faces, ways, from, tolerance()).unwrap());
}

#[test]
fn a_flush_face_tilted_by_under_the_tolerance_is_refused() {
    // Sunk into the top, about the edge at x = 2, and two tolerances lower than
    // flush: within what they store only.
    let low = |other: Body| {
        let mut body = stored(&other, 3.0 * T);
        let down = frame(p(0.0, 0.0, -2.0 * T), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
        body.transform(&RigidTransform::new(down), tolerance())
            .unwrap();
        body
    };
    for rise in [under(), 0.99 * T] {
        assert_edge_on_face(&cube(), &low(sunk(rise)));
    }
    assert_edge_on_face(&cube(), &low(tilted([2.0, 2.0, 4.0], 0.99 * T)));
}

/// A box sunk into the top with its own top tilted about the edge at x = 2.
fn sunk(rise: f64) -> Body {
    let corners = [
        [2.0, 2.0, 8.0],
        [6.0, 2.0, 8.0 - rise],
        [6.0, 2.0, 4.0],
        [2.0, 2.0, 4.0],
    ];
    prism(&corners, [0.0, 4.0, 0.0])
}

#[test]
fn a_face_sunk_tilted_by_under_the_tolerance_is_taken() {
    assert_flush(&cube(), &sunk(under()));
    assert_flush(&cube(), &sunk(0.99 * T));
    // About a diagonal of the top: two corners stay, one rises and one sinks.
    assert_flush(&cube(), &tilted([2.0, 2.0, 4.0], 0.99 * T));
}

/// A block of side 4 with a corner at `at`, its bottom and top tilted about a
/// diagonal so that two corners stay, one rises by `rise` and one sinks by it.
fn tilted([x, y, z]: [f64; 3], rise: f64) -> Body {
    let up = v(-rise / 4.0, rise / 4.0, 1.0);
    let place = frame(p(x, y, z), up, v(1.0, 0.0, rise / 4.0));
    block([4.0; 3], &place, tolerance()).unwrap().body
}

#[test]
fn a_face_that_stands_tilted_by_under_the_tolerance_is_taken() {
    assert_taken(&cube(), &wedge(under()));
    assert_taken(&cube(), &wedge(0.99 * T));
    assert_taken(&cube(), &tilted([2.0, 2.0, 8.0], 0.99 * T));
}

// A block from x = 6 to 14 whose bottom rises from the top of one that ends at
// x = 8, so that they share a quarter of its length, `gap` apart at x = 8. Its
// sides run level, or slant along y.
#[test]
fn faces_that_overlap_in_part_are_compared_only_where_they_do() {
    let long = boxed([0.0; 3], [8.0, 20.0, 8.0]);
    let over = |y: f64, gap: f64| {
        let far = 8.0 + 4.0 * gap;
        let corners = [
            [6.0, 4.0, 8.0],
            [14.0, y, far],
            [14.0, y + 6.0, far],
            [6.0, 10.0, 8.0],
        ];
        prism(&corners, [0.0, 0.0, -4.0])
    };
    for y in [4.0, 8.0] {
        for gap in [0.9 * T, 0.99 * T] {
            assert_flush(&long, &over(y, gap));
        }
        let (a, b) = pair(&long, &over(y, 1.1 * T));
        for (a, b) in [(&a, &b), (&b, &a)] {
            let found = edge_contacts(a, b, tolerance()).unwrap().1;
            assert!(!found.is_empty(), "{y}");
        }
    }
}

#[test]
fn faces_that_stand_on_one_another_in_part_are_taken() {
    let long = boxed([0.0; 3], [8.0, 20.0, 8.0]);
    let over = |y: f64, gap: f64| {
        let far = 8.0 + 4.0 * gap;
        let corners = [
            [6.0, 4.0, 8.0],
            [14.0, y, far],
            [14.0, y + 6.0, far],
            [6.0, 10.0, 8.0],
        ];
        prism(&corners, [0.0, 0.0, 4.0])
    };
    for y in [4.0, 8.0] {
        for gap in [0.9 * T, 0.99 * T] {
            assert_taken(&long, &over(y, gap));
        }
        let (a, b) = pair(&long, &over(y, 1.1 * T));
        for (a, b) in [(&a, &b), (&b, &a)] {
            let found = edge_contacts(a, b, tolerance()).unwrap().1;
            assert!(!found.is_empty(), "{y}");
        }
    }
}

// The top of the block reaches behind the edge at x = 2, where the other block
// is not: how far makes no difference.
#[test]
fn a_face_that_reaches_far_behind_a_contact_still_overlaps() {
    let wide = prism(
        &[
            [2.0, 2.0, 8.0],
            [14.0, 2.0, 8.0 + 1.5 * T],
            [14.0, 2.0, 10.0],
            [2.0, 2.0, 10.0],
        ],
        [0.0, 4.0, 0.0],
    );
    let ways = [v(1.0, 0.0, 0.0), v(8.0, 0.0, T).normalized().unwrap()];
    let from = p(2.0, 4.0, 8.0);
    for low in [0.0, -6.0, -7.0, -20.0] {
        let (long, wide) = pair(&boxed([low, 0.0, 0.0], [8.0; 3]), &wide);
        let faces = [
            (&long, face_at(&long, p(4.0, 4.0, 8.0))),
            (&wide, face_at(&wide, p(8.0, 4.0, 8.0 + 0.75 * T))),
        ];
        assert!(
            overlapping(faces, ways, from, tolerance()).unwrap(),
            "{low}"
        );
        let swapped = [faces[1], faces[0]];
        assert!(
            overlapping(swapped, [ways[1], ways[0]], from, tolerance()).unwrap(),
            "{low}"
        );
    }
}

#[test]
fn pieces_strictly_within_the_angular_tolerance_of_one_direction_do_not_cross() {
    let angle: f64 = 1.0 / 1024.0 / 1024.0 / 1024.0;
    let one = [p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0)];
    // For pieces 1 long the sine of the angle between them is `angle`, exactly.
    let other = [p(0.0, -0.5 * angle, 0.0), p(1.0, 0.5 * angle, 0.0)];
    for (angular, met) in [
        (angle.next_down(), true),
        (angle, true),
        (angle.next_up(), false),
    ] {
        let found = crossing(one, other, |at| [at.x, at.y], angular);
        assert_eq!(found, met.then(|| p(0.5, 0.0, 0.0)), "{angular}");
    }
}

/// A half disc of radius 4 from x = 0, its top at z = 8.
fn half_disc() -> Body {
    let place = frame(p(0.0, 0.0, 6.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let turn = std::f64::consts::FRAC_PI_2;
    let half = ParameterRange::new(-turn, turn).unwrap();
    let arc = Circle::new(place, 4.0, half, tolerance()).unwrap();
    let back = Line::between(p(0.0, 4.0, 6.0), p(0.0, -4.0, 6.0), tolerance()).unwrap();
    let curves = vec![ProfileCurve::Circle(arc), ProfileCurve::Line(back)];
    let profile = Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
    let up = v(0.0, 0.0, 2.0);
    let made = crate::extrude_solid(&profile, up, tolerance(), IdSource::new()).unwrap();
    pair(made.body(), made.body()).0
}

// The block over the disc is farthest from it at the middle of the arc, five
// times as far as at the chord.
#[test]
fn a_face_with_a_curved_side_is_compared_as_far_as_the_curve_goes() {
    for (most, held) in [(0.99 * T, true), (1.5 * T, false)] {
        let far = 8.0 + most * 9.0 / 5.0;
        let block = prism(
            &[
                [-1.0, -6.0, 8.0],
                [8.0, -6.0, far],
                [8.0, -6.0, 10.0],
                [-1.0, -6.0, 10.0],
            ],
            [0.0, 12.0, 0.0],
        );
        let (disc, block) = pair(&half_disc(), &block);
        let faces = [
            (&disc, face_at(&disc, p(2.0, 0.0, 8.0))),
            (&block, face_at(&block, p(2.0, 0.0, 8.0 + most * 0.6))),
        ];
        let ways = [
            v(1.0, 0.0, 0.0),
            v(9.0, 0.0, far - 8.0).normalized().unwrap(),
        ];
        let from = p(-1.0, 0.0, 8.0);
        let found = overlapping(faces, ways, from, tolerance()).unwrap();
        assert_eq!(found, held, "{most}");
    }
}

// An upright face over the top, longer than it: seen from above it is a line,
// and it is no part of the top.
#[test]
fn an_upright_face_does_not_lie_on_a_level_one() {
    let wall = boxed([4.0, -1.0, 8.0], [6.0, 9.0, 10.0]);
    let (cube, wall) = pair(&cube(), &wall);
    let faces = [
        (&cube, face_at(&cube, p(4.0, 4.0, 8.0))),
        (&wall, face_at(&wall, p(4.0, 4.0, 9.0))),
    ];
    let ways = [v(1.0, 0.0, 0.0), v(T, 0.0, 1.0).normalized().unwrap()];
    let found = overlapping(faces, ways, p(4.0, 4.0, 8.0), tolerance()).unwrap();
    assert!(!found);
}

/// The cube less its quarter past x = 4 and over z = 4: an L, two of whose faces
/// run against their surfaces.
fn notched() -> Body {
    let (cube, tool) = pair(&cube(), &boxed([4.0, -1.0, 4.0], [12.0, 9.0, 12.0]));
    let options = crate::BooleanOptions::default();
    let made = crate::boolean(cube, tool, crate::Operation::Subtraction, options).unwrap();
    let body = made.into_body();
    assert!(body.faces().iter().any(|(_, face)| !face.same_sense()));
    body
}

#[test]
fn faces_that_a_subtraction_makes_are_judged_from_outside_the_solid() {
    let inside = boxed([2.0, 2.0, 2.0], [4.0, 6.0, 4.0]);
    let want: [Want; 1] = [([[4.0, 2.0, 4.0], [4.0, 6.0, 4.0]], ['O', 'O'], false)];
    assert_contacts(&notched(), &inside, &want);
    // One side into what was cut away and one into the solid.
    let through = prism(
        &[[4.0, 2.0, 4.0], [6.0, 2.0, 6.0], [2.0, 2.0, 3.0]],
        [0.0, 4.0, 0.0],
    );
    let want: [Want; 1] = [([[4.0, 2.0, 4.0], [4.0, 6.0, 4.0]], ['O', 'O'], true)];
    assert_contacts(&notched(), &through, &want);
}

// Over the face by exactly the tolerance, on edges that store more: within what
// they store only.
#[test]
fn a_contact_the_tolerance_off_its_face_is_refused() {
    let loose = |z: f64| {
        let mut square = diamond(z);
        let edges: Vec<_> = square.edges().iter().map(|(edge, _)| edge).collect();
        for edge in edges {
            square.set_edge_tolerance(edge, Some(3.0 * T)).unwrap();
        }
        square
    };
    assert_edge_on_face(&cube(), &loose(8.0 + T));
    let (a, b) = pair(&cube(), &loose(8.0 + under()));
    for (a, b) in [(&a, &b), (&b, &a)] {
        assert_eq!(edge_contacts(a, b, tolerance()).unwrap().1.len(), 1);
    }
}

/// A prism on the line `x`, `z = 8` at `y = 2` that has risen by `rise` at
/// `y = 12`, and the cube, on one ID source.
fn leaving(x: f64, rise: f64) -> (Body, Body) {
    let long = prism(
        &[
            [x, 2.0, 8.0],
            [x + 2.0, 2.0, 10.0],
            [x, 2.0, 12.0],
            [x - 2.0, 2.0, 10.0],
        ],
        [0.0, 10.0, rise],
    );
    pair(&cube(), &long)
}

/// Where the contacts start and end along y, in both orders.
fn along_y((a, b): &(Body, Body)) -> [Vec<[f64; 2]>; 2] {
    [(a, b), (b, a)].map(|(a, b)| {
        let (vertices, contacts) = edge_contacts(a, b, tolerance()).unwrap();
        contacts
            .iter()
            .map(|contact: &EdgeContact| {
                assert!(!contact.crosses);
                contact.ends.map(|i| vertices[i].position.y)
            })
            .collect::<Vec<_>>()
    })
}

// The prism ends past the cube's side, T or more off the plane of its top: its
// edge does not lie in that plane.
#[test]
fn a_long_edge_is_a_contact_up_to_the_side_it_leaves_by_within_the_tolerance() {
    // In the top, and on the top's edge at x = 8, 0.9 T up where it leaves.
    for x in [4.0, 8.0] {
        for found in along_y(&leaving(x, 1.5 * T)) {
            let [mut ends] = found[..] else {
                panic!("{x}: {found:?}");
            };
            ends.sort_by(f64::total_cmp);
            assert!(
                (ends[0] - 2.0).abs() < T && (ends[1] - 8.0).abs() < T,
                "{ends:?}"
            );
        }
    }
    // 1.2 T up where it leaves, and T at the middle of the whole edge: nothing
    // in the face. On the top's edge the cube's edge still runs under it, with
    // no vertex where the two part, which is refused.
    assert_eq!(
        along_y(&leaving(4.0, 2.0 * T)),
        [const { Vec::<[f64; 2]>::new() }; 2]
    );
    let (a, b) = leaving(8.0, 2.0 * T);
    for (a, b) in [(&a, &b), (&b, &a)] {
        let found = fault(a, b);
        assert!(
            matches!(found, BooleanFault::EdgeOnFace { .. }),
            "{found:?}"
        );
    }
}

// Two edges of the prism are on the straight edges of a half drum, which it
// crosses there, leaning on them by more than the angular tolerance, each with
// its own edge to name: the refusal names the one that comes first.
#[test]
fn bodies_that_cross_along_two_stretches_are_refused_by_the_first_of_them() {
    let lean = 2.0 * tolerance().angular();
    let corners = [[-5.0, 0.0], [0.0, -2.0], [5.0, 0.0], [0.0, 2.0]];
    let corners = corners.map(|[x, y]| [x - 2.0 * lean, y, 2.0]);
    let rhombus = prism(&corners, [4.0 * lean, 0.0, 4.0]);
    let place = frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let round = test_bodies::half_cylinder(5.0, 8.0, &place, tolerance());
    let (a, b) = pair(&round.unwrap().body, &rhombus);
    for (a, b) in [(&a, &b), (&b, &a)] {
        let contacts = edge_contacts(a, b, tolerance()).unwrap().1;
        let crossing = contacts.iter().filter(|contact| contact.crosses);
        let mut found: Vec<_> = crossing.map(|contact| contact.found).collect();
        found.sort();
        assert_eq!(found.len(), 2);
        assert_ne!(on_face(found[0]), on_face(found[1]));
        let error = touching_contacts(a, b, tolerance()).unwrap_err();
        assert_eq!(error, NewVertexError::Fault(on_face(found[0])));
    }
}

// Two edges of the prism are rulings of the drum's wall, which it crosses there:
// both are arcs.
#[test]
fn two_rulings_that_are_crossed_inside_a_wall_are_not_refused() {
    let place = frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let drum = cylinder(5.0, 8.0, &place, tolerance()).unwrap().body;
    let corners = [[0.0, 0.0], [3.0, 4.0], [3.0, 8.0], [-3.0, 8.0], [-3.0, 4.0]];
    let prism = prism(&corners.map(|[x, y]| [x, y, 2.0]), [0.0, 0.0, 4.0]);
    let (a, b) = pair(&drum, &prism);
    for (a, b) in [(&a, &b), (&b, &a)] {
        let (_, contacts) = touching_contacts(a, b, tolerance()).unwrap();
        assert_eq!(contacts.iter().filter(|contact| contact.crosses).count(), 2);
    }
}

// An edge of the prism rests on the wall from outside and leans along it by
// more than the angular tolerance. The bodies only touch there, so no arc has
// to be solved and the lean does not refuse them.
#[test]
fn an_edge_that_leans_on_a_wall_it_only_touches_is_not_refused() {
    let lean = 2.0 * tolerance().angular();
    let place = frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(-1.0, 0.0, 0.0));
    let drum = cylinder(5.0, 8.0, &place, tolerance()).unwrap().body;
    let corners = [[5.0, 0.0], [8.0, -3.0], [8.0, 3.0]];
    let corners = corners.map(|[x, y]| [x, y - 2.0 * lean, 2.0]);
    let prism = prism(&corners, [0.0, 4.0 * lean, 4.0]);
    let (a, b) = pair(&drum, &prism);
    for (a, b) in [(&a, &b), (&b, &a)] {
        let (_, contacts) = touching_contacts(a, b, tolerance()).unwrap();
        assert_eq!(contacts.len(), 1);
        assert!(!contacts[0].crosses);
    }
}

// The prism crosses the top along two edges that are inside it: both are arcs.
#[test]
fn two_edges_that_are_crossed_inside_a_flat_face_are_not_refused() {
    let (a, b) = pair(&cube(), &diamond(6.0));
    for (a, b) in [(&a, &b), (&b, &a)] {
        let (_, contacts) = touching_contacts(a, b, tolerance()).unwrap();
        assert_eq!(contacts.iter().filter(|contact| contact.crosses).count(), 2);
    }
}

/// The part of a cylinder of radius 4 about z from `start` radians, `turn` long,
/// between two heights.
fn sector(start: f64, turn: f64, [low, high]: [f64; 2]) -> Body {
    let place = frame(p(0.0, 0.0, low), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let range = ParameterRange::new(start, start + turn).unwrap();
    let arc = Circle::new(place, 4.0, range, tolerance()).unwrap();
    let ends = [start, start + turn].map(|a| p(4.0 * a.cos(), 4.0 * a.sin(), low));
    let axis = p(0.0, 0.0, low);
    let out = Line::between(axis, ends[0], tolerance()).unwrap();
    let back = Line::between(ends[1], axis, tolerance()).unwrap();
    let curves = vec![
        ProfileCurve::Line(out),
        ProfileCurve::Circle(arc),
        ProfileCurve::Line(back),
    ];
    let profile = Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
    let up = v(0.0, 0.0, high - low);
    let made = crate::extrude_solid(&profile, up, tolerance(), IdSource::new()).unwrap();
    pair(made.body(), made.body()).0
}

fn wall_of(body: &Body) -> Handle<Face> {
    faces_by_id(body)
        .into_iter()
        .find(|&f| {
            let surface = body.faces().get(f).unwrap().surface();
            surface.as_any().is::<geometry::Cylinder>()
        })
        .unwrap()
}

// The rims of each wall cross the rulings of the other between two of the places
// along them that are looked at, where the chord is 1.4 to 2 T inside the wall.
#[test]
fn walls_of_one_cylinder_that_share_a_part_overlap_in_both_orders() {
    let start: f64 = 0.97;
    let one = sector(0.0, 2.0, [0.0, 8.0]);
    let (sin, cos) = start.sin_cos();
    let ways = [v(-sin, cos, 0.0); 2];
    for heights in [[-2.0, 4.0], [4.0, 12.0], [-2.0, 12.0], [2.0, 6.0]] {
        let (one, other) = pair(&one, &sector(start, 1.7, heights));
        let faces = [(&one, wall_of(&one)), (&other, wall_of(&other))];
        let height = 0.5 * (heights[0].max(0.0) + heights[1].min(8.0));
        let from = p(4.0 * cos, 4.0 * sin, height);
        for faces in [faces, [faces[1], faces[0]]] {
            let found = overlapping(faces, ways, from, tolerance()).unwrap();
            assert!(found, "{heights:?}");
        }
    }
}

// Over a sixteenth from their line, the strip is half the tolerance off the
// wall.
#[test]
fn a_strip_that_is_near_a_wall_all_over_is_not_on_it() {
    let width = 1.0 / 16.0;
    let strip = boxed([4.0, 0.0, 0.0], [5.0, width, 8.0]);
    let (wall, strip) = pair(&sector(0.0, 0.25, [0.0, 8.0]), &strip);
    let faces = [
        (&wall, wall_of(&wall)),
        (&strip, face_at(&strip, p(4.0, 0.5 * width, 4.0))),
    ];
    let ways = [v(0.0, 1.0, 0.0); 2];
    let from = p(4.0, 0.0, 4.0);
    for faces in [faces, [faces[1], faces[0]]] {
        assert!(!overlapping(faces, ways, from, tolerance()).unwrap());
    }
}

// The arc is half the tolerance from its chord, which the box has an edge on:
// the top's side there is that near to the edge and is not it.
#[test]
fn an_edge_along_a_curved_side_of_a_face_is_refused() {
    let (radius, half) = (4096.0, 2.0);
    let out = 0.5 * T;
    let middle = p(2.0, 4.0 + out - radius, 6.0);
    let place = frame(middle, v(0.0, 0.0, 1.0), v(0.0, 1.0, 0.0));
    let turn = f64::asin(half / radius);
    let range = ParameterRange::new(-turn, turn).unwrap();
    let arc = Circle::new(place, radius, range, tolerance()).unwrap();
    let [from, to] = [arc.evaluate(-turn).unwrap(), arc.evaluate(turn).unwrap()];
    let side = |a, b| ProfileCurve::Line(Line::between(a, b, tolerance()).unwrap());
    let curves = vec![
        side(p(0.0, 0.0, 6.0), p(4.0, 0.0, 6.0)),
        side(p(4.0, 0.0, 6.0), from),
        ProfileCurve::Circle(arc),
        side(to, p(0.0, 0.0, 6.0)),
    ];
    let profile = Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
    let up = v(0.0, 0.0, 2.0);
    let made = crate::extrude_solid(&profile, up, tolerance(), IdSource::new()).unwrap();
    let (plate, other) = pair(made.body(), &boxed([0.0, 4.0, 8.0], [4.0, 6.0, 10.0]));

    let top = face_at(&plate, p(2.0, 2.0, 8.0));
    let ends = [p(0.0, 4.0, 8.0), p(4.0, 4.0, 8.0)];
    let (edge, line) = other
        .edges()
        .iter()
        .find_map(|(handle, edge)| {
            let line = edge.curve().as_any().downcast_ref::<Line>()?;
            let on = |at| line.nearest_point(at).unwrap().distance < T;
            ends.into_iter().all(on).then_some((handle, line))
        })
        .unwrap();
    let vertices = ends.map(|position| NewVertex {
        position,
        tolerance: None,
        old: Vec::new(),
        edges: vec![EdgeAt {
            side: Operand::Second,
            edge,
            parameter: line.nearest_point(position).unwrap().parameter,
        }],
        faces: Vec::new(),
    });
    let found = stretches(
        [&plate, &other],
        1,
        edge,
        &[(top, true)],
        &vertices,
        tolerance(),
        &mut Stretches::new(),
    );
    let fault = BooleanFault::EdgeOnFace {
        edge: EntityRef::edge(other.edges().id(edge).unwrap()),
        face: EntityRef::face(plate.faces().id(top).unwrap()),
    };
    assert_eq!(found, Err(NewVertexError::Fault(fault)));
}

/// The straight edge of `body` that is strictly within the tolerance of `at`.
fn edge_at(body: &Body, at: Point3) -> Handle<Edge> {
    let mut edges = body.edges().iter();
    let found = edges.find(|(_, edge)| {
        let curve = edge.curve();
        let domain = curve.domain();
        let foot = foot_on(curve, at, tolerance()).unwrap();
        let [from, to] = [domain.start(), domain.end()].map(|t| curve.evaluate(t).unwrap());
        (foot - at).length() < T && (to - from).length() > (at - from).length()
    });
    found.unwrap().0
}

// A block on the top, turned by 1e-9 rad in it and tilted by T about a line in
// it. The top's way from the contact and the block's are one about either body's
// edge, but not each about its own, which are 1e-9 rad apart. `meet` calls such
// bodies tangent before any contact is judged, so the judge is asked directly.
#[test]
fn the_four_directions_at_a_contact_are_taken_about_one_tangent() {
    let (turn_sin, turn_cos) = 1e-9_f64.sin_cos();
    let (tilt_sin, tilt_cos) = T.sin_cos();
    let turned = |[x, y, z]: [f64; 3]| {
        let [x, y] = [x * turn_cos - y * turn_sin, x * turn_sin + y * turn_cos];
        [x, y * tilt_cos - z * tilt_sin, y * tilt_sin + z * tilt_cos]
    };
    let placed = |[x, y, z]: [f64; 3]| {
        let [x, y, z] = turned([x - 8.0, y - 4.0, z - 8.0]);
        [x + 8.0, y + 4.0, z + 8.0]
    };
    let corners = [
        [8.0, 0.0, 8.0],
        [8.0, 8.0, 8.0],
        [6.0, 8.0, 8.0],
        [6.0, 0.0, 8.0],
    ];
    let block = prism(&corners.map(placed), turned([0.0, 0.0, 2.0]));
    let (cube, block) = pair(&cube(), &block);
    let middle = p(8.0, 4.0, 8.0);
    let edges = [edge_at(&cube, middle), edge_at(&block, middle)];
    for owner in [0, 1] {
        let found = judged(
            [&cube, &block],
            edges.map(Place::On),
            (owner, edges[owner]),
            middle,
            tolerance(),
        );
        assert!(
            matches!(
                found,
                Err(NewVertexError::Fault(BooleanFault::TangentContact { .. }))
            ),
            "{owner}: {found:?}"
        );
    }
}

#[test]
fn a_touched_stretch_carries_the_larger_tolerance_of_its_end_vertices() {
    let cube = cube();
    let face = face_at(&cube, p(4.0, 4.0, 8.0));
    let vertex = |y, tolerance| NewVertex {
        position: p(4.0, y, 8.0),
        tolerance,
        old: Vec::new(),
        edges: Vec::new(),
        faces: Vec::new(),
    };
    let contact = EdgeContact {
        ends: [0, 1],
        of: [Place::In(face); 2],
        crosses: false,
        sides: [[Lie::Outside; 2]; 2],
        on: [None; 4],
        range: None,
        found: (
            0,
            cube.faces().id(face).unwrap(),
            cube.faces().id(face).unwrap(),
        ),
    };
    let (small, large) = (Some(2.0 * T), Some(3.0 * T));
    for ([first, last], want) in [
        ([None, None], None),
        ([small, None], small),
        ([None, small], small),
        ([small, large], large),
        ([large, small], large),
    ] {
        let split = || SplitFaces {
            body: cube.duplicate(),
            vertices: Vec::new(),
            arcs: Vec::new(),
            faces: Default::default(),
            touches: Vec::new(),
            stretches: Vec::new(),
            labels: Vec::new(),
            overlaps: Default::default(),
        };
        let mut splits = [split(), split()];
        let [one, other] = &mut splits;
        let vertices = [vertex(2.0, first), vertex(6.0, last)];
        keep_off(
            [&cube, &cube],
            [one, other],
            &[contact],
            &vertices,
            tolerance(),
        )
        .unwrap();
        for split in &splits {
            let found: Vec<_> = split.stretches.iter().map(|s| s.tolerance).collect();
            assert_eq!(found, [want], "{first:?} {last:?}");
        }
    }
}

// Keeping off the whole rim would only hold a point away from where nothing
// touches.
#[test]
fn a_touched_rim_is_kept_off_only_along_the_range_of_its_contact() {
    let cube = cube();
    let face = face_at(&cube, p(4.0, 4.0, 8.0));
    let place = frame(p(4.0, 4.0, 8.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let drum = cylinder(2.0, 4.0, &place, tolerance()).unwrap().body;
    let on_top = |curve: &(dyn Curve + Send + Sync)| {
        curve.as_any().is::<Circle>() && curve.evaluate(curve.domain().start()).unwrap().z < 9.0
    };
    let (rim, edge) = drum
        .edges()
        .iter()
        .find(|(_, edge)| on_top(edge.curve()))
        .unwrap();
    let range = [1.0, 2.0];
    let ends = range.map(|at| edge.curve().evaluate(at).unwrap());
    let vertices = ends.map(|position| NewVertex {
        position,
        tolerance: None,
        old: Vec::new(),
        edges: Vec::new(),
        faces: Vec::new(),
    });
    let contact = EdgeContact {
        ends: [0, 1],
        of: [Place::In(face), Place::On(rim)],
        crosses: false,
        sides: [[Lie::Outside; 2]; 2],
        on: [None; 4],
        range: Some(range),
        found: (
            0,
            cube.faces().id(face).unwrap(),
            cube.faces().id(face).unwrap(),
        ),
    };
    let split = || SplitFaces {
        body: cube.duplicate(),
        vertices: Vec::new(),
        arcs: Vec::new(),
        faces: Default::default(),
        touches: Vec::new(),
        stretches: Vec::new(),
        labels: Vec::new(),
        overlaps: Default::default(),
    };
    let mut splits = [split(), split()];
    let [one, other] = &mut splits;
    keep_off(
        [&cube, &drum],
        [one, other],
        &[contact],
        &vertices,
        tolerance(),
    )
    .unwrap();
    let curve = splits[0].stretches[0].curve.as_ref().unwrap();
    let domain = curve.domain();
    for (at, want) in [domain.start(), domain.end()].into_iter().zip(ends) {
        let found = curve.evaluate(at).unwrap();
        assert!((found - want).length() < T, "{found:?} {want:?}");
    }
}

/// A slab under `z = 8` whose edge at `x = 6` is rounded with radius 2, along y
/// from 0 to 8.
fn rounded_slab() -> Body {
    let line = |from, to| ProfileCurve::Line(Line::between(from, to, tolerance()).unwrap());
    let place = frame(p(6.0, 0.0, 6.0), v(0.0, -1.0, 0.0), v(1.0, 0.0, 0.0));
    let quarter = ParameterRange::new(0.0, std::f64::consts::FRAC_PI_2).unwrap();
    let round = Circle::new(place, 2.0, quarter, tolerance()).unwrap();
    let curves = vec![
        line(p(0.0, 0.0, 0.0), p(8.0, 0.0, 0.0)),
        line(p(8.0, 0.0, 0.0), p(8.0, 0.0, 6.0)),
        ProfileCurve::Circle(round),
        line(p(6.0, 0.0, 8.0), p(0.0, 0.0, 8.0)),
        line(p(0.0, 0.0, 8.0), p(0.0, 0.0, 0.0)),
    ];
    let profile = Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
    let by = v(0.0, 8.0, 0.0);
    let made = crate::extrude_solid(&profile, by, tolerance(), IdSource::new()).unwrap();
    pair(made.body(), made.body()).0
}

// The box's bottom lies on the flat top on one side of the line where the top
// turns into the round, and leaves that line the way the round does on the
// other. Which side of the round that is, no direction tells.
#[test]
fn a_tangent_wall_at_a_contact_with_faces_on_one_another_is_not_labelled() {
    // The box leans about the middle by 2^-8, which only a loose angular
    // tolerance takes as on the top: the round does not touch its bottom.
    let lean = 1.0 / 256.0;
    let up = v(0.0, -lean, 1.0).normalized().unwrap();
    let right = v(1.0, 0.0, 0.0);
    let origin = p(6.0, 4.0, 8.0) - right * 4.0 - up.cross(right) * 2.0;
    let over = block([8.0, 4.0, 2.0], &frame(origin, up, right), tolerance());
    let over = over.unwrap().body;
    let slab = rounded_slab();
    let (slab, over) = pair(&slab, &over);
    let middle = p(6.0, 4.0, 8.0);
    let edge = edge_at(&slab, middle);
    let under = face_at(&over, p(4.0, 4.0, 8.0));
    let found = judged(
        [&slab, &over],
        [Place::On(edge), Place::In(under)],
        (0, edge),
        middle,
        Tolerance::new(T, 1.0 / 64.0).unwrap(),
    );
    assert!(
        matches!(
            found,
            Err(NewVertexError::Fault(BooleanFault::TangentContact { .. }))
        ),
        "{found:?}"
    );
}

// Straight edges cannot bound a part that two walls share, so the walls are
// given here by hand. With a solid on each side they are taken, which
// `walls_that_are_one_are_taken_facing_two_ways` checks.
#[test]
fn walls_on_one_another_are_not_taken_even_facing_two_ways() {
    let cube = cube();
    let drum = cylinder(
        2.0,
        4.0,
        &frame(p(4.0, 4.0, 8.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        tolerance(),
    )
    .unwrap()
    .body;
    let (cube, drum) = pair(&cube, &drum);
    let flat = [
        face_at(&cube, p(4.0, 4.0, 8.0)),
        face_at(&drum, p(4.0, 4.0, 8.0)),
    ];
    let wall = face_at(&drum, p(2.0, 4.0, 10.0));
    let contact = |faces: [Handle<Face>; 2], same| EdgeContact {
        ends: [0, 1],
        of: faces.map(Place::In),
        crosses: true,
        sides: [[Lie::On { same }, Lie::Outside]; 2],
        on: [Some(faces), None, None, None],
        range: None,
        found: (
            0,
            cube.faces().id(flat[0]).unwrap(),
            drum.faces().id(wall).unwrap(),
        ),
    };
    let lifts = |bodies, contact| lifted(bodies, &contact, tolerance()).unwrap();
    assert!(lifts([&cube, &drum], contact(flat, false)));
    assert!(lifts([&cube, &drum], contact(flat, true)));
    let wider = cylinder(
        2.0 + T,
        4.0,
        &frame(p(4.0, 4.0, 8.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        tolerance(),
    )
    .unwrap()
    .body;
    let wide = face_at(&wider, p(2.0 - T, 4.0, 10.0));
    assert!(!lifts([&drum, &wider], contact([wall, wide], true)));
}

#[test]
fn a_flat_pair_does_not_take_the_walls_after_it_that_are_not_one() {
    let drum = |radius: f64| {
        let place = frame(p(4.0, 4.0, 8.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
        cylinder(radius, 4.0, &place, tolerance()).unwrap().body
    };
    let (one, wider) = pair(&drum(2.0), &drum(2.0 + T));
    let flat = [&one, &wider].map(|body| face_at(body, p(4.0, 4.0, 8.0)));
    let walls = [
        face_at(&one, p(2.0, 4.0, 10.0)),
        face_at(&wider, p(2.0 - T, 4.0, 10.0)),
    ];
    let lifts = |on| {
        let contact = EdgeContact {
            ends: [0, 1],
            of: walls.map(Place::In),
            crosses: true,
            sides: [[Lie::On { same: true }, Lie::Outside]; 2],
            on,
            range: None,
            found: (
                0,
                one.faces().id(walls[0]).unwrap(),
                wider.faces().id(walls[1]).unwrap(),
            ),
        };
        lifted([&one, &wider], &contact, tolerance()).unwrap()
    };
    assert!(lifts([Some(flat), None, None, None]));
    assert!(!lifts([Some(flat), Some(walls), None, None]));
}

#[test]
fn walls_that_are_one_are_taken_facing_one_way() {
    let drum = |radius: f64| {
        let place = frame(p(4.0, 4.0, 8.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
        cylinder(radius, 4.0, &place, tolerance()).unwrap().body
    };
    for radius in [2.0, (2.0 + T).next_down()] {
        let (one, two) = pair(&drum(2.0), &drum(radius));
        let walls = [
            face_at(&one, p(2.0, 4.0, 10.0)),
            face_at(&two, p(4.0 - radius, 4.0, 10.0)),
        ];
        let contact = EdgeContact {
            ends: [0, 1],
            of: walls.map(Place::In),
            crosses: true,
            sides: [[Lie::On { same: true }, Lie::Outside]; 2],
            on: [Some(walls), None, None, None],
            range: None,
            found: (
                0,
                one.faces().id(walls[0]).unwrap(),
                two.faces().id(walls[1]).unwrap(),
            ),
        };
        assert!(lifted([&one, &two], &contact, tolerance()).unwrap());
    }
}

#[test]
fn walls_that_are_one_are_taken_facing_two_ways() {
    let drum = |radius: f64| {
        let place = frame(p(4.0, 4.0, 8.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
        cylinder(radius, 4.0, &place, tolerance()).unwrap().body
    };
    let lifts = |radius: f64, same| {
        let (one, two) = pair(&drum(2.0), &drum(radius));
        let walls = [
            face_at(&one, p(2.0, 4.0, 10.0)),
            face_at(&two, p(4.0 - radius, 4.0, 10.0)),
        ];
        let contact = EdgeContact {
            ends: [0, 1],
            of: walls.map(Place::In),
            crosses: true,
            sides: [[Lie::On { same }, Lie::Outside]; 2],
            on: [Some(walls), None, None, None],
            range: None,
            found: (
                0,
                one.faces().id(walls[0]).unwrap(),
                two.faces().id(walls[1]).unwrap(),
            ),
        };
        lifted([&one, &two], &contact, tolerance()).unwrap()
    };
    assert!(lifts(2.0, false));
    assert!(!lifts(2.0 + T, true));
    // Near enough where the edges are to be labelled, and not one cylinder.
    assert!(lifts((2.0 + T).next_down(), false));
    assert!(!lifts(2.0 + T, false));
}

// Only what nothing but the second body would part, and nothing in the first,
// is let be: the two sides of each take one choice.
#[test]
fn in_a_subtraction_the_outline_of_a_box_on_the_top_only_touches() {
    let (cube, on_top) = pair(&cube(), &boxed([2.0, 2.0, 8.0], [6.0, 6.0, 12.0]));
    let sunk = pair(&self::cube(), &boxed([2.0, 2.0, 4.0], [6.0, 6.0, 12.0]));
    for operation in [Operation::Union, Operation::Intersection] {
        let mut contacts = edge_contacts(&cube, &on_top, tolerance()).unwrap().1;
        part_nothing(operation, &mut contacts);
        assert_eq!(contacts.iter().filter(|c| c.crosses).count(), 4);
    }
    for [one, two] in [[&cube, &on_top], [&on_top, &cube]] {
        let mut contacts = edge_contacts(one, two, tolerance()).unwrap().1;
        part_nothing(Operation::Subtraction, &mut contacts);
        assert_eq!(contacts.len(), 4);
        assert!(contacts.iter().all(|c| !c.crosses));
    }
    let mut contacts = edge_contacts(&sunk.0, &sunk.1, tolerance()).unwrap().1;
    let crossed = contacts.iter().filter(|c| c.crosses).count();
    part_nothing(Operation::Subtraction, &mut contacts);
    assert_eq!(contacts.iter().filter(|c| c.crosses).count(), crossed);
}
