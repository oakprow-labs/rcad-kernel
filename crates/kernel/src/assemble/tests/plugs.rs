//! A plug in a hole, and other walls of one cylinder with a solid on each side,
//! through `run`, with the volumes, areas and counts worked out by hand.

use super::drums_on_planes::{Told, assert_told, body};
use super::touching_edges::go;
use super::*;
use crate::boolean::run::RunError;
use crate::boolean::run::run;
use crate::test_lean::{Off, cut_at_a_lean};
use crate::{BooleanFault, BooleanOptions};
use std::collections::BTreeSet;
use std::f64::consts::PI;

/// The seam of every hole.
const SEAM: f64 = 0.3;

/// The seam of a plug in line with that of its hole, and one turned from it.
const SEAMS: [(f64, bool); 2] = [(SEAM, true), (SEAM + 1.0, false)];

fn made(operation: Operation, pair: [&Body; 2]) -> Body {
    let result = go(operation, pair, 0).unwrap_or_else(|e| panic!("{operation:?}: {e:?}"));
    result.body().duplicate()
}

/// A drum of radius `radius` about the middle of the plate, from `low` to `high`.
fn plug(to: &Frame, radius: f64, [low, high]: [f64; 2], seam: f64) -> Body {
    drum(to, [4.0, 4.0, low], [radius, high - low], seam).body
}

/// A plate of 8 by 8 by 4 with a hole of radius `radius` through its middle.
fn holed(to: &Frame, radius: f64) -> Body {
    let plate = boxed(to, [0.0; 3], [8.0, 8.0, 4.0]).body;
    let tool = plug(to, radius, [-1.0, 5.0], SEAM);
    made(Operation::Subtraction, [&plate, &tool])
}

/// A drum of radius `radius` from `low` to `high` with a bore of 2.
fn collar(to: &Frame, radius: f64, [low, high]: [f64; 2], seam: f64) -> Body {
    let outer = drum(to, [0.0, 0.0, low], [radius, high - low], seam).body;
    let tool = drum(to, [0.0, 0.0, low - 1.0], [2.0, high - low + 2.0], seam).body;
    made(Operation::Subtraction, [&outer, &tool])
}

/// The volume and area of the plate with its hole.
const PLATE: [f64; 2] = [256.0 - 16.0 * PI, 256.0 + 8.0 * PI];

/// What two bodies that share walls and no solid make: the union, nothing, and
/// each of them again.
fn apart(union: [f64; 2], first: [f64; 2], second: [f64; 2], counts: [[usize; 3]; 3]) -> [Told; 4] {
    let [joined, less, other] = counts;
    [
        body(union[0], union[1], joined),
        None,
        body(first[0], first[1], less),
        body(second[0], second[1], other),
    ]
}

#[test]
fn a_plug_in_a_hole_fills_it_and_comes_out_again() {
    // The ends of the plug, the volume and area of the union, and the counts of
    // the union, of the plate less the plug and of the plug less the plate, in
    // line and turned. The tool of a subtraction leaves vertices on the rims and
    // the seam of the target, and no face.
    let cases = [
        (
            [1.0, 3.0],
            [256.0 - 8.0 * PI, 256.0 + 8.0 * PI],
            [
                [[12, 18, 10], [12, 17, 7], [2, 3, 3]],
                [[14, 20, 10], [12, 17, 7], [4, 5, 3]],
            ],
        ),
        (
            [0.0, 4.0],
            [256.0, 256.0],
            [
                [[10, 14, 8], [10, 15, 7], [2, 3, 3]],
                [[12, 16, 8], [12, 17, 7], [4, 5, 3]],
            ],
        ),
        (
            [-1.0, 5.0],
            [256.0 + 8.0 * PI, 256.0 + 8.0 * PI],
            [
                [[12, 18, 10], [10, 15, 7], [4, 5, 3]],
                [[14, 20, 10], [12, 17, 7], [4, 5, 3]],
            ],
        ),
        (
            [0.0, 5.0],
            [256.0 + 4.0 * PI, 256.0 + 4.0 * PI],
            [
                [[11, 16, 9], [10, 15, 7], [3, 4, 3]],
                [[13, 18, 9], [12, 17, 7], [4, 5, 3]],
            ],
        ),
    ];
    for to in near(1.0) {
        let plate = holed(&to, 2.0);
        for (ends, union, counts) in cases {
            let height = ends[1] - ends[0];
            let alone = [4.0 * PI * height, 4.0 * PI * (height + 2.0)];
            for (seam, in_line) in SEAMS {
                let filling = plug(&to, 2.0, ends, seam);
                let want = apart(union, PLATE, alone, counts[usize::from(!in_line)]);
                let what = format!("{ends:?} in line {in_line}");
                assert_told([&plate, &filling], want, 1.0, &what);
                let joined = made(Operation::Union, [&plate, &filling]);
                assert_eq!(counts_of(&joined)[4..], [1, 0], "{what}");
            }
        }
    }
}

fn counts_of(body: &Body) -> Counts {
    super::counts(body)
}

// The second body's seam is not drawn, and the plug's rims cut only the seam of
// the hole.
#[test]
fn a_plate_less_its_plug_keeps_the_faces_it_had() {
    let plate = holed(&world(), 2.0);
    let faces = |body: &Body| -> BTreeSet<_> {
        body.faces()
            .iter()
            .map(|(face, _)| body.faces().id(face).unwrap())
            .collect()
    };
    for (seam, in_line) in SEAMS {
        let filling = plug(&world(), 2.0, [1.0, 3.0], seam);
        let [first, second] = on_one_source([&plate, &filling], 0);
        let had = faces(&first);
        assert_eq!(had.len(), 7);
        let options = BooleanOptions::default().with_tolerance(tolerance());
        let less = run(Operation::Subtraction, first, second, options).unwrap();
        assert_eq!(faces(less.body()), had, "in line {in_line}");
        assert_eq!(counts_of(less.body())[..3], [12, 17, 7]);
    }
}

#[test]
fn a_second_plug_on_the_first_shares_a_wall_and_a_cap_at_one_rim() {
    let union = [256.0 - 4.0 * PI, 256.0 + 4.0 * PI];
    let had = [256.0 - 8.0 * PI, 256.0 + 8.0 * PI];
    let alone = [4.0 * PI, 12.0 * PI];
    for to in near(1.0) {
        for (seam, counts) in [
            (SEAM, [[12, 17, 9], [14, 20, 10], [4, 5, 3]]),
            (SEAM + 1.0, [[13, 18, 9], [15, 21, 10], [4, 5, 3]]),
        ] {
            let low = plug(&to, 2.0, [1.0, 3.0], seam);
            let filled = made(Operation::Union, [&holed(&to, 2.0), &low]);
            let high = plug(&to, 2.0, [3.0, 4.0], SEAM + 1.0);
            let want = apart(union, had, alone, counts);
            assert_told([&filled, &high], want, 1.0, &format!("second plug {seam}"));
        }
    }
}

#[test]
fn a_plug_with_a_head_sits_in_a_stepped_hole() {
    let plate = holed(&world(), 2.0);
    let bore = plug(&world(), 3.0, [3.0, 5.0], SEAM);
    let stepped = made(Operation::Subtraction, [&plate, &bore]);
    let head = plug(&world(), 3.0, [3.0, 4.0], SEAM + 1.0);
    let stem = plug(&world(), 2.0, [1.0, 3.0], SEAM + 1.0);
    let filling = made(Operation::Union, [&stem, &head]);
    let volume = 256.0 - 21.0 * PI;
    // Bottom and top less their holes, the sides, the bore, the wider bore and
    // the step.
    let area = (64.0 - 4.0 * PI) + (64.0 - 9.0 * PI) + 128.0 + 12.0 * PI + 6.0 * PI + 5.0 * PI;
    let alone = [17.0 * PI, (4.0 + 8.0 + 5.0 + 6.0 + 9.0) * PI];
    for pair in [[&stepped, &filling], [&filling, &stepped]] {
        let joined = made(Operation::Union, pair);
        assert_measured(&joined, [256.0 - 4.0 * PI, 256.0 + 4.0 * PI]);
        assert_eq!(counts_of(&joined)[4..], [1, 0]);
        assert!(made(Operation::Intersection, pair).shells().is_empty());
    }
    let less = made(Operation::Subtraction, [&stepped, &filling]);
    assert_measured(&less, [volume, area]);
    let less = made(Operation::Subtraction, [&filling, &stepped]);
    assert_measured(&less, alone);
}

#[track_caller]
fn assert_measured(body: &Body, want: [f64; 2]) {
    for (found, want) in measures(body, 600.0).into_iter().zip(want) {
        assert!((found - want).abs() < 1e-6 * want, "{found} not {want}");
    }
}

#[test]
fn a_collar_on_a_shaft_is_joined_to_it() {
    for to in near(1.0) {
        let shaft = drum(&to, [0.0; 3], [2.0, 6.0], 0.0).body;
        for (seam, counts) in [
            (0.0, [[6, 9, 7], [4, 5, 3], [4, 6, 4]]),
            (1.0, [[8, 11, 7], [4, 5, 3], [6, 8, 4]]),
        ] {
            let ring = collar(&to, 3.0, [2.0, 4.0], seam);
            let [volume, area] = [34.0 * PI, 46.0 * PI];
            let shaft_alone = [24.0 * PI, 32.0 * PI];
            let ring_alone = [10.0 * PI, 30.0 * PI];
            let want = apart([volume, area], shaft_alone, ring_alone, counts);
            assert_told([&shaft, &ring], want, 1.0, &format!("collar {seam}"));
        }
    }
}

#[test]
fn a_groove_filled_again_gives_the_drum() {
    let round = drum(&world(), [0.0; 3], [2.0, 4.0], 0.0).body;
    let cutter = {
        let outer = drum(&world(), [0.0, 0.0, 1.0], [3.0, 2.0], 0.0).body;
        let core = drum(&world(), [0.0; 3], [1.0, 4.0], 0.0).body;
        made(Operation::Subtraction, [&outer, &core])
    };
    let grooved = made(Operation::Subtraction, [&round, &cutter]);
    let ring = {
        let outer = drum(&world(), [0.0, 0.0, 1.0], [2.0, 2.0], 1.0).body;
        let core = drum(&world(), [0.0; 3], [1.0, 4.0], 1.0).body;
        made(Operation::Subtraction, [&outer, &core])
    };
    for pair in [[&grooved, &ring], [&ring, &grooved]] {
        let filled = made(Operation::Union, pair);
        assert_measured(&filled, [16.0 * PI, 24.0 * PI]);
        assert_eq!(counts_of(&filled)[4..], [1, 0]);
        assert!(made(Operation::Intersection, pair).shells().is_empty());
    }
}

/// Holes a little off a plug of radius 2, by `off` in radius, along x and half
/// in each.
fn off_by(off: f64) -> [(f64, f64); 4] {
    [
        (2.0 + off, 0.0),
        (2.0 - off, 0.0),
        (2.0, off),
        (2.0 + 0.5 * off, 0.5 * off),
    ]
}

/// A plug of radius 2 from 1 to 3 whose axis is `aside` from that of the hole.
fn aside(aside: f64, seam: f64) -> Body {
    drum(&world(), [4.0 + aside, 4.0, 1.0], [2.0, 2.0], seam).body
}

#[test]
fn a_plug_within_the_tolerance_of_its_hole_is_joined() {
    for (radius, off) in off_by(63.0 / 64.0 * T) {
        let plate = holed(&world(), radius);
        for (seam, _) in SEAMS {
            let filling = aside(off, seam);
            let what = format!("{radius} {off} {seam}");
            for pair in [[&plate, &filling], [&filling, &plate]] {
                let joined = made(Operation::Union, pair);
                assert_eq!(counts_of(&joined)[4..], [1, 0], "{what}");
                let found = measures(&joined, 600.0)[0];
                assert!(
                    (found - (256.0 - 8.0 * PI)).abs() < 64.0 * T,
                    "{what}: {found}"
                );
                assert!(
                    made(Operation::Intersection, pair).shells().is_empty(),
                    "{what}"
                );
            }
        }
    }
}

// The bore of the ring takes the stem, and the ring's outside and the head face
// one way.
#[test]
fn a_pin_with_a_head_as_wide_as_the_ring_is_joined_to_it() {
    let to = world();
    let ring = collar(&to, 3.0, [0.0, 4.0], 0.0);
    let stem = drum(&to, [0.0, 0.0, 1.0], [2.0, 2.0], 1.0).body;
    let head = drum(&to, [0.0, 0.0, 3.0], [3.0, 2.0], 1.0).body;
    let pin = made(Operation::Union, [&stem, &head]);
    // The head's lower half is in the ring.
    let told = [
        body(41.0 * PI, 52.0 * PI, [9, 13, 7]),
        body(5.0 * PI, 20.0 * PI, [7, 9, 4]),
        body(15.0 * PI, 40.0 * PI, [7, 9, 4]),
        body(21.0 * PI, 36.0 * PI, [8, 11, 6]),
    ];
    assert_told([&ring, &pin], told, 1.0, "pin");
}

// The ring's outside and the head face one way.
#[test]
fn walls_facing_one_way_beside_a_plug_are_still_refused() {
    let to = world();
    let ring = collar(&to, 3.0, [0.0, 4.0], 0.0);
    let stem = drum(&to, [0.0, 0.0, 1.0], [2.0, 2.0], 1.0).body;
    let head = drum(&to, [0.0, 0.0, 3.0], [3.0, 2.0], 1.0).body;
    // The head is cut at a lean inside the ring's outer wall.
    let at = frame(&to, [0.0, 0.0, 3.5], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let head = cut_at_a_lean(&head, &at, 0.125, Off::Above, 16.0, tolerance());
    let pin = made(Operation::Union, [&stem, &head]);
    for operation in OPERATIONS {
        for pair in [[&ring, &pin], [&pin, &ring]] {
            let found = go(operation, pair, 0);
            let Err(RunError::Refused(error)) = found else {
                panic!("{operation:?}: {found:?}");
            };
            let on = matches!(error.fault(), BooleanFault::EdgeOnFace { .. });
            assert!(on, "{operation:?}: {error:?}");
        }
    }
}

// The walls are more than the tolerance apart all round, or on one side.
#[test]
fn a_plug_narrower_than_its_hole_by_over_the_tolerance_stays_apart() {
    for (radius, off) in [(2.0 + 65.0 / 64.0 * T, 0.0), (2.0 + 2.0 * T, 0.0)] {
        let plate = holed(&world(), radius);
        for (seam, _) in SEAMS {
            let filling = aside(off, seam);
            for pair in [[&plate, &filling], [&filling, &plate]] {
                let both = made(Operation::Union, pair);
                assert_eq!(counts_of(&both)[4], 2, "{radius} {off} {seam}");
            }
        }
    }
}

// The last bit decides what these are: a body that is given is right, and which
// fault a refusal names is not pinned.
#[test]
fn a_plug_off_its_hole_by_the_tolerance_gives_no_wrong_body() {
    for (radius, off) in off_by(T) {
        let plate = holed(&world(), radius);
        for (seam, _) in SEAMS {
            let filling = aside(off, seam);
            for pair in [[&plate, &filling], [&filling, &plate]] {
                if let Ok(result) = go(Operation::Union, pair, 0) {
                    let found = measures(result.body(), 600.0)[0];
                    assert!((found - (256.0 - 8.0 * PI)).abs() < 64.0 * T, "{found}");
                }
            }
        }
    }
}

// A short plug that leans about its own foot: the walls are one over the 0.1
// that they share. Which point of a piece can be placed depends on the last
// bits, so the call may be refused, and a body that is given is right.
#[test]
fn a_short_leaning_plug_in_a_ring_gives_no_wrong_body() {
    let to = world();
    let ring = collar(&to, 3.0, [0.0, 3.0], 0.0);
    for seam in [0.0, 1.0, 2.5, 4.0] {
        let place = frame(
            &to,
            [0.0, 0.0, 1.5],
            [0.00114, 0.00061, 1.0],
            [1.0, 0.0, 0.0],
        );
        let (sin, cos) = f64::sin_cos(seam);
        let side = place.x_axis() * cos + place.y_axis() * sin;
        let place = Frame::new(place.origin(), place.z_axis(), side, tolerance()).unwrap();
        let short = cylinder(2.0, 0.1, &place, tolerance()).unwrap().body;
        for pair in [[&ring, &short], [&short, &ring]] {
            match go(Operation::Union, pair, 0) {
                Ok(result) => {
                    let found = measures(result.body(), 600.0)[0];
                    assert!((found - 15.4 * PI).abs() < 64.0 * T, "{seam}: {found}");
                }
                Err(RunError::Refused(error)) => {
                    assert!(!matches!(
                        error.fault(),
                        BooleanFault::NonManifoldResult { .. } | BooleanFault::VoidResult {}
                    ));
                }
                Err(RunError::Failed { .. }) => {}
            }
        }
    }
}

// The top of the plug is cut at a lean, inside the hole: the edge where the
// walls are shared is an ellipse.
#[test]
fn a_plug_with_a_slanted_end_in_its_hole_is_still_refused() {
    let plate = holed(&world(), 2.0);
    let slant = frame(
        &world(),
        [4.0, 4.0, 3.0],
        [0.25, 0.0, 1.0],
        [1.0, 0.0, -0.25],
    );
    let above = boxed(&slant, [-4.0, -4.0, 0.0], [4.0, 4.0, 4.0]).body;
    let long = plug(&world(), 2.0, [1.0, 5.0], SEAM + 1.0);
    let slanted = made(Operation::Subtraction, [&long, &above]);
    for operation in OPERATIONS {
        for pair in [[&plate, &slanted], [&slanted, &plate]] {
            let found = go(operation, pair, 0);
            let Err(RunError::Refused(error)) = found else {
                panic!("{operation:?}: {found:?}");
            };
            let on = matches!(error.fault(), BooleanFault::EdgeOnFace { .. });
            assert!(on, "{operation:?}: {error:?}");
        }
    }
}

// A plug flush with the faces of the plate leaves its two rims in them as
// circles, with no wall beside either. A wall that passes through one is not
// answered, so the plug cannot be drilled out again with a longer tool.
#[test]
fn drilling_through_the_outline_of_a_flush_plug_is_still_refused() {
    let to = world();
    let flush = plug(&to, 2.0, [0.0, 4.0], SEAM + 1.0);
    let filled = made(Operation::Union, [&holed(&to, 2.0), &flush]);
    let drill = plug(&to, 2.0, [-1.0, 5.0], SEAM);
    let found = go(Operation::Subtraction, [&filled, &drill], 0);
    let Err(RunError::Refused(error)) = found else {
        panic!("{found:?}");
    };
    let on = matches!(error.fault(), BooleanFault::EdgeOnFace { .. });
    assert!(on, "{error:?}");
}

// A shaft of radius 2 from 0 to 9 with collars of radius 3 from 2 to 3 and
// from 5 to 7.
#[test]
fn a_shaft_through_two_collars_is_joined_to_both() {
    for to in near(1.0) {
        let shaft = drum(&to, [0.0; 3], [2.0, 9.0], 0.0).body;
        let low = collar(&to, 3.0, [2.0, 3.0], 1.0);
        let high = collar(&to, 3.0, [5.0, 7.0], 2.0);
        let one = made(Operation::Union, [&shaft, &low]);
        let both = made(Operation::Union, [&one, &high]);
        // The drums, and what the collars add: rings of 5 over heights 1 and
        // 2. The area is the ends and what is bare of the shaft, and of each
        // collar its outside and its two sides.
        assert_measured(&both, [51.0 * PI, (8.0 + 24.0 + 16.0 + 22.0) * PI]);
        assert_eq!(counts_of(&both)[4..], [1, 0]);
    }
}
