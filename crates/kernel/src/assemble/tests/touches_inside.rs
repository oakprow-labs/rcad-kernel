//! Touches whose line is inside both faces, worked out by hand, and the ones
//! beside them that are still refused (docs/plan.md P5-41).

use super::random::{bounds, kind};
use super::turned_drums::leaned;
use super::*;
use crate::boolean::run::{RunError, run};
use crate::edge_contacts::{Lie, Place};
use crate::locate::boundary_of;
use crate::new_arcs::NewArcError;
use crate::test_lean::Off;
use crate::{BooleanOptions, EntityRef};
use construct::{Profile, ProfileCurve};
use geometry::{Circle, Curve, Cylinder, Line, ParameterRange};
use std::collections::BTreeMap;

/// What a call gives: a body of this volume with these vertices, edges and
/// faces, or the kind of its refusal.
pub(super) enum Told {
    Body(f64, [usize; 3]),
    Refused(&'static str),
}

use Told::{Body as Made, Refused};

pub(super) const NOT_MANIFOLD: Told = Refused("NonManifoldResult");
pub(super) const TOUCHING: Told = Refused("TangentContact");

/// The union, the intersection, the first less the second and the second less
/// the first, each at the tolerance `linear`.
pub(super) fn assert_told(operands: [&Body; 2], linear: f64, want: [Told; 4], what: &str) {
    let tolerance = Tolerance::new(linear, 1e-11).unwrap();
    let calls = [
        (Operation::Union, false),
        (Operation::Intersection, false),
        (Operation::Subtraction, false),
        (Operation::Subtraction, true),
    ];
    for ((operation, swapped), want) in calls.into_iter().zip(want) {
        let mut solids = operands;
        if swapped {
            solids.reverse();
        }
        let [first, second] = on_one_source(solids, 0);
        let options = BooleanOptions::default().with_tolerance(tolerance);
        let what = format!("{what} {operation:?} {swapped}");
        match (run(operation, first, second, options), want) {
            (Ok(made), Made(volume, [v, e, f])) => {
                let body = made.body();
                body.validate(tolerance).unwrap();
                body.validate_geometry(tolerance).unwrap();
                let [found, _] = measures(body, 1000.0);
                let [allowed, _] = bounds(1.0, false);
                assert!((found - volume).abs() < allowed, "{what}: {found}");
                assert_eq!(counts(body)[..3], [v, e, f], "{what}");
            }
            (Err(error), Refused(want)) => assert_eq!(kind(&error), want, "{what}"),
            (Ok(_), Refused(want)) => panic!("{what}: a body, not {want}"),
            (Err(error), Made(..)) => panic!("{what}: {}", kind(&error)),
        }
    }
}

pub(super) const NOTHING: Told = Made(0.0, [0, 0, 0]);
pub(super) const CUBE: Told = Made(512.0, [8, 12, 6]);

pub(super) fn cube(to: &Frame) -> Body {
    boxed(to, [0.0; 3], [8.0; 3]).body
}

/// A drum of radius 2 along y, lying with its lowest line on z = `floor`, its
/// seam off to the side.
pub(super) fn lying(to: &Frame, [x, y, floor]: [f64; 3], length: f64) -> Body {
    let place = frame(to, [x, y, floor + 2.0], [0.0, 1.0, 0.0], RIGHT);
    cylinder(2.0, length, &place, tolerance()).unwrap().body
}

#[test]
fn a_drum_that_lies_on_a_cube_only_touches_it() {
    for (place, to) in near(1.0).iter().enumerate() {
        for gap in [0.0, 0.5, -0.5] {
            let drum = lying(to, [4.0, 2.0, 8.0 + gap * T], 4.0);
            let want = [NOT_MANIFOLD, NOTHING, CUBE, Made(16.0 * PI, [4, 5, 3])];
            assert_told([&cube(to), &drum], T, want, &format!("{place} {gap}"));
        }
    }
}

// The line ends on two edges of the top, which are cut there.
#[test]
fn a_drum_that_reaches_over_both_ends_of_a_cube_cuts_the_edges_it_crosses() {
    for (place, to) in near(1.0).iter().enumerate() {
        for gap in [0.0, 0.5, -0.5] {
            let drum = lying(to, [4.0, -2.0, 8.0 + gap * T], 12.0);
            let want = [
                NOT_MANIFOLD,
                NOTHING,
                Made(512.0, [10, 14, 6]),
                Made(48.0 * PI, [2, 3, 3]),
            ];
            assert_told([&cube(to), &drum], T, want, &format!("{place} {gap}"));
        }
    }
}

#[test]
fn drums_side_by_side_at_two_heights_only_touch() {
    for (place, to) in near(1.0).iter().enumerate() {
        let one = drum(to, [0.0; 3], [3.0, 10.0], 2.0).body;
        let other = drum(to, [5.0, 0.0, 3.0], [2.0, 10.0], 2.0).body;
        let want = [
            NOT_MANIFOLD,
            NOTHING,
            Made(90.0 * PI, [3, 4, 3]),
            Made(40.0 * PI, [3, 4, 3]),
        ];
        assert_told([&one, &other], T, want, &format!("{place}"));
    }
}

#[test]
fn a_short_drum_in_a_drum_that_touches_its_wall_is_joined_and_not_cut_out() {
    for (place, to) in near(1.0).iter().enumerate() {
        let wide = drum(to, [0.0; 3], [3.0, 10.0], 2.0).body;
        let short = drum(to, [1.5, 0.0, 3.0], [1.5, 4.0], 2.0).body;
        let want = [
            Made(90.0 * PI, [2, 3, 3]),
            Made(9.0 * PI, [4, 5, 3]),
            NOT_MANIFOLD,
            NOTHING,
        ];
        assert_told([&wide, &short], T, want, &format!("{place}"));
    }
}

#[test]
fn a_pin_that_touches_a_wider_hole_only_touches_it() {
    let to = world();
    let hole = drum(&to, [4.0, 4.0, -1.0], [3.0, 6.0], 2.0).body;
    let slab = boxed(&to, [0.0; 3], [8.0, 8.0, 4.0]).body;
    let [slab, hole] = on_one_source([&slab, &hole], 0);
    let options = BooleanOptions::default().with_tolerance(tolerance());
    let plate = run(Operation::Subtraction, slab, hole, options).unwrap();
    let pin = drum(&to, [5.5, 4.0, -1.0], [1.5, 6.0], 2.0).body;
    let want = [
        NOT_MANIFOLD,
        NOTHING,
        Made(256.0 - 36.0 * PI, [12, 17, 7]),
        Made(13.5 * PI, [2, 3, 3]),
    ];
    assert_told([plate.body(), &pin], T, want, "pin");
}

// One rim rests on the other at a point: there is no line to keep.
#[test]
fn drums_that_touch_at_one_point_are_still_refused() {
    let to = world();
    let one = drum(&to, [0.0; 3], [2.0, 5.0], 2.0).body;
    let other = drum(&to, [4.0, 0.0, 5.0], [2.0, 5.0], 2.0).body;
    assert_told([&one, &other], T, [(); 4].map(|()| TOUCHING), "one point");
}

// The line ends on both rims at once.
#[test]
fn equal_drums_side_by_side_are_still_refused() {
    let to = world();
    let one = drum(&to, [0.0; 3], [2.0, 8.0], 2.0).body;
    let other = drum(&to, [4.0, 0.0, 0.0], [2.0, 8.0], 2.0).body;
    assert_told([&one, &other], T, [(); 4].map(|()| TOUCHING), "equal");
}

// A drum of radius 2 beside a side of the cube stays within the tolerance of it
// for an arc of `2 acos(1 - T / 2)` to each side of the line.
#[test]
fn a_seam_in_the_band_beside_the_line_is_still_refused() {
    let linear: f64 = 1e-5;
    let band = (1.0 - linear / 2.0).acos();
    let to = world();
    for turn in [-1.0, 1.0] {
        for part in [0.1, 0.9, 1.1] {
            let seam = PI + turn * part * band;
            let drum = drum(&to, [10.0, 4.0, 2.0], [2.0, 4.0], seam).body;
            let want = if part < 1.0 {
                [(); 4].map(|()| TOUCHING)
            } else {
                [NOT_MANIFOLD, NOTHING, CUBE, Made(16.0 * PI, [4, 5, 3])]
            };
            assert_told([&cube(&to), &drum], linear, want, &format!("{turn} {part}"));
        }
    }
}

// An edge of the box that the line passes beside, without reaching it, is in the
// band if the line ends that near to it.
#[test]
fn an_end_of_the_line_in_the_band_of_an_edge_is_still_refused() {
    let to = world();
    // Where a drum of radius 2 is the tolerance off a plane.
    let band = 2.0 * (1.0_f64 - T / 2.0).acos();
    for (part, short) in [(0.5, true), (0.9, true), (1.5, false)] {
        let drum = lying(&to, [4.0, part * band, 8.0], 8.0 - 2.0 * part * band);
        let length = 8.0 - 2.0 * part * band;
        let want = if short {
            [(); 4].map(|()| TOUCHING)
        } else {
            [
                NOT_MANIFOLD,
                NOTHING,
                CUBE,
                Made(4.0 * length * PI, [4, 5, 3]),
            ]
        };
        assert_told([&cube(&to), &drum], T, want, &format!("{part}"));
    }
}

// The edges of the top cross the line at `90 - turned` degrees. At a slant of
// under about 20 degrees the edge runs in the band for too long to be told apart
// from one along the line.
#[test]
fn an_edge_that_crosses_the_line_at_a_slant_is_answered_and_a_flat_one_refused() {
    let to = world();
    for (turned, answered) in [(0.0_f64, true), (60.0, true), (80.0, false)] {
        let (sin, cos) = turned.to_radians().sin_cos();
        let place = frame(&to, [0.0; 3], UP, [cos, sin, 0.0]);
        let cube = boxed(&place, [-20.0, -3.0, 0.0], [20.0, 3.0, 8.0]).body;
        let drum = lying(&to, [0.0, -40.0, 8.0], 80.0);
        let [first, second] = on_one_source([&cube, &drum], 0);
        let options = BooleanOptions::default().with_tolerance(tolerance());
        let found = run(Operation::Intersection, first, second, options);
        let found = found.map(|made| made.body().faces().len());
        let found = found.map_err(|error| kind(&error));
        let want = if answered {
            Ok(0)
        } else {
            Err("TangentContact".to_owned())
        };
        assert_eq!(found, want, "{turned}");
    }
}

#[test]
fn faces_that_are_only_touched_keep_their_ids() {
    let to = world();
    let drum = lying(&to, [4.0, 2.0, 8.0], 4.0);
    let [cube, drum] = on_one_source([&cube(&to), &drum], 0);
    let faces = |body: &Body| {
        let ids = body
            .faces()
            .iter()
            .map(|(f, _)| body.faces().id(f).unwrap());
        let mut ids: Vec<_> = ids.collect();
        ids.sort_unstable();
        ids
    };
    let before = faces(&drum);
    let options = BooleanOptions::default().with_tolerance(tolerance());
    let made = run(Operation::Subtraction, drum, cube, options).unwrap();
    assert_eq!(faces(made.body()), before);
}

// A hole through the cube under the line parts it into two stretches. Where its
// rim only touches the line, the line would leave the top there and come back.
#[test]
fn a_hole_under_the_line_leaves_two_stretches_and_one_beside_it_is_refused() {
    let to = world();
    let radius = 1.5;
    for (x, answered) in [(4.0, true), (4.0 + radius, false)] {
        let hole = drum(&to, [x, 4.0, -1.0], [radius, 10.0], 2.0).body;
        let [slab, hole] = on_one_source([&cube(&to), &hole], 0);
        let options = BooleanOptions::default().with_tolerance(tolerance());
        let plate = run(Operation::Subtraction, slab, hole, options).unwrap();
        let drum = lying(&to, [4.0, 2.0, 8.0], 4.0);
        let want = if answered {
            [
                NOT_MANIFOLD,
                NOTHING,
                Made(512.0 - 8.0 * PI * radius * radius, [12, 17, 7]),
                Made(16.0 * PI, [4, 5, 3]),
            ]
        } else {
            [(); 4].map(|()| TOUCHING)
        };
        assert_told([plate.body(), &drum], T, want, &format!("{x}"));
    }
}

// What a later part owns says that the bodies touch, and no more, also where
// a step after the touch is the one that cannot go on.
#[test]
fn a_seam_or_a_second_touch_that_is_not_solved_is_still_a_tangent_contact() {
    let to = world();
    for linear in [1e-5, T] {
        let parts: &[f64] = if linear < T {
            &[1.05, 1.1, 1.5, 2.0]
        } else {
            &[1.3, 1.7, 2.0]
        };
        for &part in parts {
            // A drum in a drum, out of its top.
            let (r, s) = (5.0, 2.0);
            let half = linear * (2.0 * r - linear) / (4.0 * (r - s) * s);
            let seam = part * 2.0 * half.sqrt().asin();
            let wide = drum(&to, [0.0; 3], [r, 10.0], 2.0).body;
            let thin = drum(&to, [r - s, 0.0, 5.0], [s, 10.0], seam).body;
            let what = format!("nested {linear} {part}");
            assert_told([&wide, &thin], linear, refused_all(), &what);
            // A drum through a cube that touches a side from inside.
            let seam = part * (1.0 - linear / 2.0).acos();
            let through = drum(&to, [6.0, 4.0, -2.0], [2.0, 12.0], seam).body;
            let what = format!("through {linear} {part}");
            assert_told([&cube(&to), &through], linear, refused_all(), &what);
        }
    }
    let [cube, notch] = on_one_source(
        [
            &cube(&to),
            &boxed(&to, [4.0, -1.0, 4.0], [9.0, 9.0, 9.0]).body,
        ],
        0,
    );
    let options = BooleanOptions::default().with_tolerance(tolerance());
    let step = run(Operation::Subtraction, cube, notch, options).unwrap();
    let slab = boxed(&to, [0.0; 3], [8.0, 8.0, 4.0]).body;
    let band = (1.0 - T / 2.0).acos();
    for part in [-0.9, -0.5, 0.5, 0.9] {
        // Along y, with the seam `part` bands round from the lowest line.
        let (sin, cos) = (part * band).sin_cos();
        let lying = |at| {
            let place = frame(&to, at, [0.0, 1.0, 0.0], [sin, 0.0, -cos]);
            cylinder(2.0, 4.0, &place, tolerance()).unwrap().body
        };
        let what = format!("floor and wall {part}");
        assert_told(
            [step.body(), &lying([6.0, 2.0, 6.0])],
            T,
            refused_all(),
            &what,
        );
        let what = format!("top and bottom {part}");
        assert_told([&slab, &lying([4.0, 2.0, 2.0])], T, refused_all(), &what);
    }
}

pub(super) fn refused_all() -> [Told; 4] {
    [(); 4].map(|()| TOUCHING)
}

// The two faces have no arc, however far from its line the intersector draws
// one. Here it cuts them in two lines that the slanted edges of the top meet
// away from the vertices.
#[test]
fn a_shallow_cut_taken_as_a_touch_has_no_arc_where_edges_cross_at_a_slant() {
    let to = world();
    let radius = 1.3835;
    let (sin, cos) = 60.0_f64.to_radians().sin_cos();
    let place = frame(&to, [0.0; 3], UP, [cos, sin, 0.0]);
    let cube = boxed(&place, [-20.0, -3.0, 0.0], [20.0, 3.0, 8.0]).body;
    let lowest = 8.0 - 0.9 * T;
    let along = frame(&to, [0.0, -40.0, lowest + radius], [0.0, 1.0, 0.0], RIGHT);
    let drum = cylinder(radius, 80.0, &along, tolerance()).unwrap().body;
    let want = [
        NOT_MANIFOLD,
        NOTHING,
        Made(1920.0, [10, 14, 6]),
        Made(80.0 * PI * radius * radius, [2, 3, 3]),
    ];
    assert_told([&cube, &drum], T, want, "slant");
}

// A wide and short drum: its rim reaches less far than its radius where it
// leans, by about the radius times the square of the sine.
#[test]
fn a_wide_drum_that_leans_too_far_for_its_radius_is_still_refused() {
    let linear: f64 = 1e-5;
    let (radius, length) = (200.0, 0.1);
    let to = world();
    let slab = boxed(&to, [-8.0, -8.0, 0.0], [8.0, 8.0, 4.0]).body;
    for (part, answered) in [(0.01, true), (0.5, false)] {
        let sine = part * linear / length;
        let at = [0.0, -length / 2.0, 4.0 + radius - part * linear / 2.0];
        let along = [0.0, (1.0 - sine * sine).sqrt(), sine];
        let place = frame(&to, at, along, RIGHT);
        let drum = cylinder(radius, length, &place, tolerance()).unwrap().body;
        let want = if answered {
            [
                NOT_MANIFOLD,
                NOTHING,
                Made(1024.0, [8, 12, 6]),
                Made(PI * radius * radius * length, [4, 5, 3]),
            ]
        } else {
            refused_all()
        };
        assert_told([&slab, &drum], linear, want, &format!("{part}"));
    }
}

// The labels say which face is outside the other solid, for each face of the
// contact by itself, whichever operand's edge found the touch.
#[test]
fn the_contact_of_a_touch_labels_each_face_by_the_bend() {
    let to = world();
    let out = [Lie::Outside; 2];
    let within = [Lie::Inside; 2];
    let wide = drum(&to, [0.0; 3], [3.0, 10.0], 2.0).body;
    let short = drum(&to, [1.5, 0.0, 3.0], [1.5, 4.0], 2.0).body;
    let lain = lying(&to, [4.0, 2.0, 8.0], 4.0);
    for (operands, want) in [
        ([&wide, &short], [out, within]),
        ([&short, &wide], [within, out]),
        ([&cube(&to), &lain], [out, out]),
    ] {
        let [first, second] = on_one_source(operands, 0);
        let (_, contacts) = touching_contacts(&first, &second, tolerance()).unwrap();
        let touches = contacts
            .iter()
            .filter(|c| !c.crosses && c.of.iter().all(|of| matches!(of, Place::In(_))));
        let sides: Vec<_> = touches.map(|contact| contact.sides).collect();
        assert_eq!(sides, [want]);
    }
}

// The narrow drum leaves the top of the wide one, and the circle of that top
// runs into the line and away from it. Asked of the step itself: `run` tells a
// later failure of such a call as the same refusal.
#[test]
fn an_arc_that_leaves_a_point_of_the_line_is_refused_where_the_arcs_are_found() {
    let to = world();
    let wide = drum(&to, [0.0; 3], [3.0, 10.0], 2.0).body;
    let narrow = drum(&to, [1.5, 0.0, 3.0], [1.5, 10.0], 2.0).body;
    let [first, second] = on_one_source([&wide, &narrow], 0);
    let (vertices, contacts) = touching_contacts(&first, &second, tolerance()).unwrap();
    let found = new_arcs(&first, &second, (&vertices, &contacts), tolerance());
    assert!(
        matches!(
            found,
            Err(NewArcError::Fault(BooleanFault::TangentContact { .. }))
        ),
        "{found:?}"
    );
}

/// [`assert_told`] of the two in each order: union, intersection, `a` less `b`
/// and `b` less `a` are the same bodies and refusals whichever is named first.
pub(super) fn assert_either_way(a: &Body, b: &Body, want: impl Fn() -> [Told; 4], what: &str) {
    assert_told([a, b], T, want(), what);
    let [union, both, less, more] = want();
    assert_told(
        [b, a],
        T,
        [union, both, more, less],
        &format!("{what} swapped"),
    );
}

pub(super) fn made(operation: Operation, first: &Body, second: &Body) -> Body {
    let [first, second] = on_one_source([first, second], 0);
    let options = BooleanOptions::default().with_tolerance(tolerance());
    run(operation, first, second, options).unwrap().into_body()
}

/// The plate of side 8 from z 0 to 4 with a hole of radius 2 or more round the z
/// axis.
fn holed(radius: f64) -> Body {
    let to = world();
    let plate = boxed(&to, [-4.0, -4.0, 0.0], [4.0, 4.0, 4.0]).body;
    let drill = drum(&to, [0.0, 0.0, -1.0], [radius, 6.0], 2.0).body;
    made(Operation::Subtraction, &plate, &drill)
}

/// [`sleeve`] with its foot cut at a lean through the height 2, inside a hole
/// of its bore's radius from 0 to 4: an ellipse edge in a shared wall, which is
/// still refused.
fn leaning_sleeve() -> Body {
    leaned(&sleeve(), [0.0, 0.0, 2.0], Off::Below)
}

/// `plate` with a block above it whose face on x = `face` is beside a pin of
/// radius 2 on the z axis, and a column that holds the block.
fn with_a_wall_above(plate: &Body, [face, low]: [f64; 2]) -> Body {
    let to = world();
    let column = boxed(&to, [3.5, -4.0, 3.0], [4.0, 4.0, low + 0.5]).body;
    let block = boxed(&to, [face, -4.0, low], [4.0, 4.0, 8.0]).body;
    let raised = made(Operation::Union, plate, &column);
    made(Operation::Union, &raised, &block)
}

const EDGE_ON_FACE: Told = Refused("EdgeOnFace");

fn all(told: fn() -> Told) -> [Told; 4] {
    [(); 4].map(|()| told())
}

/// A thin ring round the z axis with its bore of radius 2, from z 1 to 7. In a
/// hole of that radius its bore is on the wall with both solids outside it.
fn sleeve() -> Body {
    let to = world();
    let outer = drum(&to, [0.0, 0.0, 1.0], [2.5, 6.0], 2.0).body;
    let core = drum(&to, [0.0, 0.0, 0.0], [2.0, 8.0], 2.0).body;
    made(Operation::Subtraction, &outer, &core)
}

// The bore of the sleeve is on the wall of the hole with both solids outside it,
// so the two overlap there, and the sleeve's outer wall touches the block above.
#[test]
fn a_sleeve_in_a_hole_beside_a_touch_is_answered() {
    // The sleeve is 6 high, its lower half in the plate.
    let shared = || Made(6.75 * PI, [4, 6, 4]);
    for (face, low) in [(2.5, 4.1), (2.5, 5.0), (3.0, 5.0)] {
        let plate = with_a_wall_above(&holed(2.0), [face, low]);
        // The plate, the column over it and the block, less what two share.
        let block = (4.0 - face) * 8.0 * (8.0 - low);
        let solid = 256.0 - 16.0 * PI + 4.0 * (low - 3.5) + block - 2.0;
        let touches = face == 2.5;
        let union = if touches {
            NOT_MANIFOLD
        } else {
            Made(solid + 6.75 * PI, [34, 58, 27])
        };
        let less = if touches { [33, 55, 25] } else { [32, 54, 25] };
        let other = if touches { [5, 7, 4] } else { [4, 6, 4] };
        let want = [
            union,
            shared(),
            Made(solid - 6.75 * PI, less),
            Made(6.75 * PI, other),
        ];
        assert_told([&plate, &sleeve()], T, want, &format!("{face} {low}"));
    }
}

// The rims of the ring's bore lie in the wall of the hole, and its outer wall
// touches the face of the block above. The line starts 1.6 bands above the rim
// of the hole at `low` 4.1; nearer, the block is in the guard band of the plate.
#[test]
fn a_rim_in_a_wall_beside_a_touch_is_refused_as_the_touch() {
    let touching = || all(|| TOUCHING);
    for low in [4.1, 5.0] {
        let both = with_a_wall_above(&holed(2.0), [2.5, low]);
        assert_either_way(&both, &leaning_sleeve(), touching, &format!("both {low}"));
    }
    // The rim alone, with the block half a unit off the ring.
    let rim = with_a_wall_above(&holed(2.0), [3.0, 5.0]);
    assert_either_way(&rim, &leaning_sleeve(), || all(|| EDGE_ON_FACE), "rim");
    // The touch alone, with a wider hole.
    let pin = drum(&world(), [0.0, 0.0, 1.0], [2.0, 6.0], 2.0).body;
    let touch = with_a_wall_above(&holed(3.0), [2.0, 5.0]);
    let plate = 256.0 - 36.0 * PI + 48.0 + 4.0;
    let want = || {
        [
            NOT_MANIFOLD,
            NOTHING,
            Made(plate, [31, 52, 23]),
            Made(24.0 * PI, [3, 4, 3]),
        ]
    };
    assert_either_way(&touch, &pin, want, "touch");
}

// The pin is in the hole, so a union joins it to the plate, and with the block
// against it the result touches itself. The plate is 256 less the hole, with 4
// of the column above it for each unit from 4 to `low + 0.5`, and the block,
// less the 2 that it shares with the column.
#[test]
fn a_pin_in_a_hole_beside_a_touch_is_answered() {
    let pin = drum(&world(), [0.0, 0.0, 1.0], [2.0, 6.0], 2.0).body;
    let volume = |face: f64, low: f64| {
        256.0 - 16.0 * PI + 4.0 * (low - 3.5) + (4.0 - face) * 8.0 * (8.0 - low) - 2.0
    };
    for low in [4.1, 5.0] {
        let both = with_a_wall_above(&holed(2.0), [2.0, low]);
        let want = || {
            [
                NOT_MANIFOLD,
                NOTHING,
                Made(volume(2.0, low), [32, 53, 23]),
                Made(24.0 * PI, [4, 5, 3]),
            ]
        };
        assert_either_way(&both, &pin, want, &format!("both {low}"));
    }
    // With the block half a unit off the pin, the two are joined.
    let rim = with_a_wall_above(&holed(2.0), [2.5, 5.0]);
    let want = || {
        [
            Made(volume(2.5, 5.0) + 24.0 * PI, [32, 54, 26]),
            NOTHING,
            Made(volume(2.5, 5.0), [31, 52, 23]),
            Made(24.0 * PI, [3, 4, 3]),
        ]
    };
    assert_either_way(&rim, &pin, want, "rim");
}

/// A twelfth of a drum of radius 2 and height 1, from 60 to 90 degrees round,
/// whose foot is at the height 1 and whose axis leans away from its wall.
fn leaning_wedge() -> Body {
    let twelfth = PI / 6.0;
    let (sin, cos) = (2.5 * twelfth).sin_cos();
    let up = Vector3::new(-cos / 64.0, -sin / 64.0, 1.0);
    let up = up.normalized().unwrap();
    let place = frame(&world(), [0.0, 0.0, 1.0], [up.x, up.y, up.z], RIGHT);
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
    made.into_parts().0
}

// The foot of the wedge is in the wall of the hole, which its own wall leaves.
// A pin in the hole touches that wall along a line that starts half a unit
// above the end of the foot.
#[test]
fn a_rim_that_parts_from_a_wall_beside_a_touch_is_refused_as_the_touch() {
    let wedge = leaning_wedge();
    let pin = drum(&world(), [0.0, 1.5, 1.5], [0.5, 1.5], 4.0).body;
    let both = made(Operation::Union, &wedge, &pin);
    let plate = holed(2.0);
    assert_either_way(&plate, &both, || all(|| TOUCHING), "both");
    assert_either_way(&plate, &wedge, || all(|| EDGE_ON_FACE), "rim");
    let want = || {
        [
            NOT_MANIFOLD,
            NOTHING,
            Made(256.0 - 16.0 * PI, [10, 15, 7]),
            Made(0.375 * PI, [4, 5, 3]),
        ]
    };
    assert_either_way(&plate, &pin, want, "touch");
}

// A drum covers the mouth of a blind bore of a cube and touches a side of the
// cube from inside: joined, the end of the bore is a cavity.
#[test]
fn a_union_with_a_touch_and_a_cavity_is_void() {
    let to = world();
    let block = boxed(&to, [0.0; 3], [8.0; 3]).body;
    let bore = boxed(&to, [-1.0, 3.0, 3.0], [6.0, 5.0, 5.0]).body;
    let cup = made(Operation::Subtraction, &block, &bore);
    let lid = drum(&to, [1.0, 3.0, 1.0], [3.0, 6.0], 1.5).body;
    // Of the drum, what is past x = 0 is in the block, less what is in the bore.
    let in_block = 6.0 * (9.0 * PI - (9.0 * (1.0_f64 / 3.0).acos() - 8.0_f64.sqrt()));
    let in_bore = 2.0 * (2.0 + 5.0_f64.sqrt() + 4.5 * (2.0_f64 / 3.0).asin());
    let shared = in_block - in_bore;
    let want = || {
        [
            Refused("VoidResult"),
            Made(shared, [16, 23, 9]),
            NOT_MANIFOLD,
            Made(54.0 * PI - shared, [12, 18, 9]),
        ]
    };
    assert_either_way(&cup, &lid, want, "cavity");
}

/// The edges of `body` with every end at a point that `on` takes, the one with
/// the lowest ID first.
fn edges_at(body: &Body, on: impl Fn(Point3) -> bool) -> Vec<EntityRef> {
    let mut ends: BTreeMap<_, bool> = BTreeMap::new();
    for (_, half) in body.halfedges().iter() {
        let end = body.vertices().get(half.origin()).unwrap().position();
        let id = body.edges().id(half.edge()).unwrap();
        *ends.entry(id).or_insert(true) &= on(end);
    }
    let taken = ends.into_iter().filter(|&(_, all)| all);
    taken.map(|(id, _)| EntityRef::edge(id)).collect()
}

/// The one face of `body` that is a cylinder, or the one with every vertex at a
/// point that `on` takes.
fn face_at(body: &Body, round: bool, on: impl Fn(Point3) -> bool) -> EntityRef {
    let found: Vec<_> = body
        .faces()
        .iter()
        .filter(|&(handle, face)| {
            let cylinder = face.surface().as_any().is::<Cylinder>();
            let halfedges = boundary_of(body, handle).unwrap().halfedges;
            cylinder == round
                && (round
                    || halfedges.into_iter().all(|half| {
                        let origin = body.halfedges().get(half).unwrap().origin();
                        on(body.vertices().get(origin).unwrap().position())
                    }))
        })
        .map(|(handle, _)| EntityRef::face(body.faces().id(handle).unwrap()))
        .collect();
    assert_eq!(found.len(), 1);
    found[0]
}

/// The two names of the `TangentContact` that each of `operations` gives.
fn assert_names(operands: [Body; 2], want: [EntityRef; 2], what: &str) {
    for operation in [
        Operation::Union,
        Operation::Intersection,
        Operation::Subtraction,
    ] {
        let [first, second] = [operands[0].duplicate(), operands[1].duplicate()];
        let options = BooleanOptions::default().with_tolerance(tolerance());
        let Err(RunError::Refused(error)) = run(operation, first, second, options) else {
            panic!("{what} {operation:?}: not refused");
        };
        let &BooleanFault::TangentContact { first, second } = error.fault() else {
            panic!("{what} {operation:?}: {:?}", error.fault());
        };
        assert_eq!([first, second], want, "{what} {operation:?}");
    }
}

/// The wall of `body` that is a cylinder of radius `radius`.
fn wall_of_radius(body: &Body, radius: f64) -> EntityRef {
    let found: Vec<_> = body
        .faces()
        .iter()
        .filter(|(_, face)| {
            let cylinder = face.surface().as_any().downcast_ref::<Cylinder>();
            cylinder.is_some_and(|c| c.radius() == radius)
        })
        .map(|(handle, _)| EntityRef::face(body.faces().id(handle).unwrap()))
        .collect();
    assert_eq!(found.len(), 1);
    found[0]
}

// A call that took up a touch and cannot be solved is told as the first touch:
// of an edge of the first operand where that has one that touches, and else of
// the second's. The first operand is named first either way.
#[test]
fn a_refused_touch_names_the_first_touch_with_the_first_operand_first() {
    let to = world();
    // The block and the ring each have an edge on a face of the other.
    let plate = with_a_wall_above(&holed(2.0), [2.5, 5.0]);
    let [plate, ring] = on_one_source([&plate, &leaning_sleeve()], 0);
    let on_wall = |p: Point3| p.x == 2.5;
    let of_plate = edges_at(&plate, |p| p.x == 2.5 && p.z == 5.0);
    let of_ring = edges_at(&ring, |p| p.z == 7.0 && p.x.hypot(p.y) > 2.25);
    assert_eq!((of_plate.len(), of_ring.len()), (1, 1));
    let wall = face_at(&plate, false, on_wall);
    let round = wall_of_radius(&ring, 2.5);
    let [a, b] = [plate.duplicate(), ring.duplicate()];
    assert_names([a, b], [of_plate[0], round], "plate and ring");
    assert_names([ring, plate], [of_ring[0], wall], "ring and plate");
    // Only the cube has edges on the other's face: the seam is beside the band.
    let seam = 1.5 * (1.0 - T / 2.0).acos();
    let through = drum(&to, [6.0, 4.0, -2.0], [2.0, 12.0], seam).body;
    let [cube, through] = on_one_source([&cube(&to), &through], 0);
    let on_side = |p: Point3| p.x == 8.0;
    let mut edges = [0.0, 8.0].map(|z| edges_at(&cube, |p| p.x == 8.0 && p.z == z));
    edges.sort_by_key(|found| found[0].id);
    assert_eq!(edges.each_ref().map(Vec::len), [1, 1]);
    let edge = edges[0][0];
    let round = face_at(&through, true, on_side);
    let [a, b] = [cube.duplicate(), through.duplicate()];
    assert_names([a, b], [edge, round], "cube and drum");
    assert_names([through, cube], [round, edge], "drum and cube");
}
