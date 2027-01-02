//! Drums of one radius that stand on one another, through `run`, with the
//! volumes, areas and counts worked out by hand.

use super::drums_on_planes::{Told, assert_told, body};
use super::history::{history, tally};
use super::touching_edges::go;
use super::turned_drums::slanted;
use super::*;
use crate::BooleanFault;
use crate::boolean::run::RunError;
use std::f64::consts::PI;

/// Drums of radius 2 from 0 to 3 and from 3 to 5, the second's seam `seam`
/// radians on, with its axis down if `down`.
fn stacked(to: &Frame, seam: f64, down: bool) -> [Body; 2] {
    let (sin, cos) = seam.sin_cos();
    let (z, up) = if down { (5.0, -1.0) } else { (3.0, 1.0) };
    let place = frame(to, [0.0, 0.0, z], [0.0, 0.0, up], [cos, sin, 0.0]);
    let high = cylinder(2.0, 2.0, &place, tolerance()).unwrap().body;
    [drum(to, [0.0; 3], [2.0, 3.0], 0.0).body, high]
}

/// What [`stacked`] makes, in line or with the seams apart.
fn told(in_line: bool) -> [Told; 4] {
    let (union, less) = if in_line {
        ([3, 5, 4], [2, 3, 3])
    } else {
        ([4, 6, 4], [3, 4, 3])
    };
    [
        body(20.0 * PI, 28.0 * PI, union),
        None,
        body(12.0 * PI, 20.0 * PI, less),
        body(8.0 * PI, 16.0 * PI, less),
    ]
}

#[test]
fn drums_that_stand_on_one_another_are_joined() {
    for to in near(1.0) {
        for (seam, in_line) in [(0.0, true), (1.0, false), (PI, false)] {
            let [low, high] = stacked(&to, seam, false);
            assert_told([&low, &high], told(in_line), 1.0, &format!("seam {seam}"));
        }
    }
}

// The two rims run opposite ways round, and each ends where it starts.
#[test]
fn a_second_drum_with_its_axis_down_is_joined_the_same() {
    for to in near(1.0) {
        for (seam, in_line) in [(0.0, true), (1.0, false)] {
            let [low, high] = stacked(&to, seam, true);
            assert_told([&low, &high], told(in_line), 1.0, &format!("down {seam}"));
        }
    }
}

#[test]
fn the_history_of_a_turned_stack_merges_the_arcs_of_the_shared_rim() {
    let bodies = stacked(&world(), 1.0, false);
    let case = Case::build(on_one_source([&bodies[0], &bodies[1]], 0), None).unwrap();
    let found = tally(&history(&case, Operation::Union).1);
    // Vertices, edges and faces: kept, pieces, merged, made and removed.
    assert_eq!(found, [[4, 0, 0, 0, 0], [4, 0, 2, 0, 0], [4, 0, 0, 0, 2]]);
}

/// A plate of 8 by 8 by 4 with a hole of radius 2 through its middle.
fn holed() -> Body {
    let plate = boxed(&world(), [0.0; 3], [8.0, 8.0, 4.0]).body;
    let tool = drum(&world(), [4.0, 4.0, -1.0], [2.0, 6.0], 0.3).body;
    let made = go(Operation::Subtraction, [&plate, &tool], 0).unwrap();
    made.body().duplicate()
}

#[test]
fn a_drum_on_the_mouth_of_an_equal_hole_only_touches_the_plate() {
    let holed = holed();
    let plug = drum(&world(), [4.0, 4.0, 4.0], [2.0, 2.0], 1.3).body;
    for pair in [[&holed, &plug], [&plug, &holed]] {
        let found = go(Operation::Union, pair, 0);
        let Err(RunError::Refused(error)) = found else {
            panic!("{found:?}");
        };
        let touches = matches!(error.fault(), BooleanFault::NonManifoldResult { .. });
        assert!(touches, "{error:?}");
        let shared = go(Operation::Intersection, pair, 0).unwrap();
        assert!(shared.body().shells().is_empty());
    }
    let plate = [256.0 - 16.0 * PI, 256.0 + 8.0 * PI];
    let short = [8.0 * PI, 16.0 * PI];
    for (pair, alone) in [([&holed, &plug], plate), ([&plug, &holed], short)] {
        let less = go(Operation::Subtraction, pair, 0).unwrap();
        let found = measures(less.body(), 600.0);
        for (found, want) in found.into_iter().zip(alone) {
            assert!((found - want).abs() < 1e-6 * want, "{found} not {want}");
        }
    }
}

#[test]
fn drums_whose_walls_overlap_are_still_edge_on_face() {
    let low = drum(&world(), [0.0; 3], [2.0, 3.0], 0.0).body;
    for seam in [0.0, 1.0] {
        // The rim of its cut is an ellipse inside the shared part of the walls.
        let high = slanted(1.0, 2.0, seam);
        for operation in OPERATIONS {
            for pair in [[&low, &high], [&high, &low]] {
                let found = go(operation, pair, 0);
                let Err(RunError::Refused(error)) = found else {
                    panic!("{operation:?}: {found:?}");
                };
                let on = matches!(error.fault(), BooleanFault::EdgeOnFace { .. });
                assert!(on, "{operation:?}: {error:?}");
            }
        }
    }
}

/// A drum of radius `radius` from the foot, `height` high, with its seam `seam`
/// radians round and its axis tilted by `tilt` radians towards `towards`.
pub(super) fn leaning([radius, height]: [f64; 2], seam: f64, [tilt, towards]: [f64; 2]) -> Body {
    let (sin, cos) = seam.sin_cos();
    let (lean_y, lean_x) = towards.sin_cos();
    let up = [tilt * lean_x, tilt * lean_y, 1.0];
    let place = frame(&world(), [0.0; 3], up, [cos, sin, 0.0]);
    cylinder(radius, height, &place, tolerance()).unwrap().body
}

#[track_caller]
fn assert_edge_on_face([first, second]: [&Body; 2], what: &str) {
    for operation in OPERATIONS {
        for pair in [[first, second], [second, first]] {
            let found = go(operation, pair, 0);
            let Err(RunError::Refused(error)) = found else {
                panic!("{what} {operation:?}: {found:?}");
            };
            let on = matches!(error.fault(), BooleanFault::EdgeOnFace { .. });
            assert!(on, "{what} {operation:?}: {error:?}");
        }
    }
}

// The feet are one circle within the tolerance, and the walls leave it the same
// way and part further up.
#[test]
fn tilted_drums_that_are_flush_at_the_foot_are_still_edge_on_face() {
    for (first, second, seam, lean) in [
        (3.59, [2.0, 6.33], 4.0, [0.49 * T, 3.45]),
        (7.63, [2.0 + 0.236 * T, 6.92], 0.7, [0.25 * T, 3.70]),
    ] {
        let low = drum(&world(), [0.0; 3], [2.0, first], 0.0).body;
        let high = leaning(second, seam, lean);
        assert_edge_on_face([&low, &high], &format!("drum, seam {seam}"));
    }
}

/// A ring of bore 2 and radius 3, from 0 to `height`.
fn ringed(height: f64) -> Body {
    let outer = drum(&world(), [0.0; 3], [3.0, height], 0.0).body;
    let tool = drum(&world(), [0.0, 0.0, -1.0], [2.0, height + 2.0], 0.0).body;
    let made = go(Operation::Subtraction, [&outer, &tool], 0).unwrap();
    made.body().duplicate()
}

#[test]
fn a_tilted_plug_flush_at_the_foot_of_a_bore_is_still_edge_on_face() {
    for (first, second, seam, lean) in [
        (3.59, [2.0, 6.33], 4.0, [0.49 * T, 3.45]),
        (7.63, [2.0 + 0.236 * T, 6.92], 0.7, [0.25 * T, 3.70]),
    ] {
        let bore = ringed(first);
        let plug = leaning(second, seam, lean);
        assert_edge_on_face([&bore, &plug], &format!("ring, seam {seam}"));
    }
}

// The rim at the foot of the upper drum has a wall on both sides here, and only
// the upper one leaves it the way the leaning wall does.
#[test]
fn a_tilted_drum_on_the_joint_of_a_stack_is_still_edge_on_face() {
    let below = drum(&world(), [0.0, 0.0, -2.0], [2.0, 2.0], 0.0).body;
    let above = drum(&world(), [0.0; 3], [2.0, 3.59], 0.0).body;
    let joined = go(Operation::Union, [&below, &above], 0).unwrap();
    let high = leaning([2.0, 6.33], 4.0, [0.49 * T, 3.45]);
    assert_edge_on_face([joined.body(), &high], "joint");
}
