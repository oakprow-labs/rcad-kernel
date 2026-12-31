//! The oracle for bodies that touch along an upright line or at a point
//! (docs/plan.md P5-41), against volumes and answers worked out by hand.

use std::f64::consts::PI;
use test_bodies::touching::Upright;

fn drum([x, y]: [f64; 2], r: f64, heights: [f64; 2]) -> Upright {
    Upright::disc([x, y], r, heights)
}

fn boxed([x, y, z]: [f64; 3], [a, b, c]: [f64; 3]) -> Upright {
    Upright::polygon(&[[x, y], [a, y], [a, b], [x, b]], [z, c])
}

/// Union, intersection, the first less the second and the second less the
/// first: the volume of each, and whether it is a body.
#[track_caller]
fn assert_results(first: &Upright, second: &Upright, want: [(f64, bool); 4]) {
    let found = [
        first.clone().union(second.clone()),
        first.clone().intersection(second.clone()),
        first.clone().less(second.clone()),
        second.clone().less(first.clone()),
    ];
    for (k, (solid, (volume, due))) in found.into_iter().zip(want).enumerate() {
        let got = solid.volume();
        assert!((got - volume).abs() < 1e-7, "{k}: {got} is not {volume}");
        assert_eq!(solid.is_manifold(), due, "{k}");
    }
}

// Two unit discs with their centres 1 apart share a lens of
// 2 pi / 3 - sqrt(3) / 2. A disc of radius 2 with its centre 1 from the side of
// a box has a segment of 4 pi / 3 - sqrt(3) past it.
#[test]
fn a_lens_and_a_segment_times_a_height() {
    let lens = 2.0 * PI / 3.0 - 3.0_f64.sqrt() / 2.0;
    let one = drum([0.0, 0.0], 1.0, [0.0, 3.0]);
    let two = drum([1.0, 0.0], 1.0, [1.0, 5.0]);
    assert_results(
        &one,
        &two,
        [
            (7.0 * PI - 2.0 * lens, true),
            (2.0 * lens, true),
            (3.0 * PI - 2.0 * lens, true),
            (4.0 * PI - 2.0 * lens, true),
        ],
    );
    let segment = 4.0 * PI / 3.0 - 3.0_f64.sqrt();
    let cube = boxed([0.0; 3], [8.0; 3]);
    let out = drum([1.0, 4.0], 2.0, [0.0, 8.0]);
    let held = 8.0 * (4.0 * PI - segment);
    assert_results(
        &cube,
        &out,
        [
            (512.0 + 8.0 * segment, true),
            (held, true),
            (512.0 - held, true),
            (8.0 * segment, true),
        ],
    );
}

// Drums of radii 3 and 1.5, the second inside and touching: heights 0 to 10
// and 3 to 13, so 90 pi and 22.5 pi with 15.75 pi in both. The first less the
// second leaves a wall of no thickness from 3 up.
#[test]
fn a_drum_inside_a_drum_that_touches_it() {
    assert_results(
        &drum([0.0, 0.0], 3.0, [0.0, 10.0]),
        &drum([1.5, 0.0], 1.5, [3.0, 13.0]),
        [
            (96.75 * PI, true),
            (15.75 * PI, true),
            (74.25 * PI, false),
            (6.75 * PI, true),
        ],
    );
}

/// A floor of 8 by 8 by 4 with a wall 4 thick and 4 high on one half.
fn step() -> Upright {
    boxed([0.0; 3], [8.0, 8.0, 4.0]).union(boxed([0.0, 0.0, 4.0], [4.0, 8.0, 8.0]))
}

// A drum of radius 1.5 from 2 to 7 that touches the wall of the step: 4.5 pi of
// it is in the floor. Joined to the step it leaves a line that four faces
// share. Taken out, the wall of the pocket only meets the face above it.
#[test]
fn a_drum_on_the_floor_of_a_step_that_runs_into_its_wall() {
    assert_results(
        &step(),
        &drum([5.5, 4.0], 1.5, [2.0, 7.0]),
        [
            (384.0 + 6.75 * PI, false),
            (4.5 * PI, true),
            (384.0 - 4.5 * PI, true),
            (6.75 * PI, true),
        ],
    );
}

// A plate of 8 by 8 by 4 with a hole of radius 2 in the middle, and a block
// whose side at x = 6 touches the hole from the plate's side. They share
// 160 - 16 pi.
#[test]
fn a_block_that_touches_the_hole_of_a_plate() {
    let plate = boxed([0.0; 3], [8.0, 8.0, 4.0]).less(drum([4.0, 4.0], 2.0, [-1.0, 5.0]));
    assert_results(
        &plate,
        &boxed([1.0, -1.0, -1.0], [6.0, 9.0, 5.0]),
        [
            (396.0, true),
            (160.0 - 16.0 * PI, false),
            (96.0, true),
            (140.0 + 16.0 * PI, true),
        ],
    );
}

// The two share one point of their rims, at (2, 0, 5).
#[test]
fn drums_one_above_the_other_side_by_side_meet_at_a_point() {
    assert_results(
        &drum([0.0, 0.0], 2.0, [0.0, 5.0]),
        &drum([4.0, 0.0], 2.0, [5.0, 10.0]),
        [
            (40.0 * PI, false),
            (0.0, true),
            (20.0 * PI, true),
            (20.0 * PI, true),
        ],
    );
}

// Walls that touch from outside, at, short of and past the touch.
#[test]
fn only_an_exact_touch_pinches_a_union() {
    let one = drum([0.0, 0.0], 2.0, [0.0, 5.0]);
    for (apart, due) in [
        (4.0 - 1.0 / 64.0, true),
        (4.0, false),
        (4.0 + 1.0 / 64.0, true),
    ] {
        let both = one.clone().union(drum([apart, 0.0], 2.0, [1.0, 6.0]));
        assert_eq!(both.is_manifold(), due, "{apart}");
    }
}

// Two boxes that share only an edge, upright or level.
#[test]
fn boxes_that_share_only_an_edge_are_no_body() {
    let one = boxed([0.0; 3], [4.0; 3]);
    for low in [[4.0, 4.0, 0.0], [4.0, 0.0, 4.0]] {
        let other = boxed(low, low.map(|x| x + 4.0));
        assert!(!one.clone().union(other).is_manifold(), "{low:?}");
    }
    let beside = boxed([4.0, 0.0, 0.0], [8.0, 4.0, 4.0]);
    let joined = one.union(beside);
    assert!(joined.is_manifold());
    assert!((joined.volume() - 128.0).abs() < 1e-9);
}
