//! Touches whose line is inside both faces, worked out by hand, and the ones
//! beside them that are still refused (docs/plan.md P5-41).

use super::random::{bounds, kind};
use super::*;
use crate::BooleanOptions;
use crate::boolean::run::run;
use crate::edge_contacts::{Lie, Place};
use crate::new_arcs::NewArcError;

/// What a call gives: a body of this volume with these vertices, edges and
/// faces, or the kind of its refusal.
enum Told {
    Body(f64, [usize; 3]),
    Refused(&'static str),
}

use Told::{Body as Made, Refused};

const NOT_MANIFOLD: Told = Refused("NonManifoldResult");
const TOUCHING: Told = Refused("TangentContact");

/// The union, the intersection, the first less the second and the second less
/// the first, each at the tolerance `linear`.
fn assert_told(operands: [&Body; 2], linear: f64, want: [Told; 4], what: &str) {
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

const NOTHING: Told = Made(0.0, [0, 0, 0]);
const CUBE: Told = Made(512.0, [8, 12, 6]);

fn cube(to: &Frame) -> Body {
    boxed(to, [0.0; 3], [8.0; 3]).body
}

/// A drum of radius 2 along y, lying with its lowest line on z = `floor`, its
/// seam off to the side.
fn lying(to: &Frame, [x, y, floor]: [f64; 3], length: f64) -> Body {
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

fn refused_all() -> [Told; 4] {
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
