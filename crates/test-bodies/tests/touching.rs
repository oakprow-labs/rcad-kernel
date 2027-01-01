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

// Cavities of radius 2 in a block of 10 by 8 by 12, from 0 to 5 and from 5 to
// 10, share one point of their rims, at (4, 4, 5): each is 20 pi.
#[test]
fn cavities_that_meet_at_a_point_are_no_body() {
    let holed = boxed([-1.0, 0.0, -1.0], [9.0, 8.0, 11.0])
        .less(drum([2.0, 4.0], 2.0, [0.0, 5.0]))
        .less(drum([6.0, 4.0], 2.0, [5.0, 10.0]));
    assert!((holed.volume() - (960.0 - 40.0 * PI)).abs() < 1e-7);
    assert!(!holed.is_manifold());
}

// The lens, the step with its drum and the plate with its block, as above,
// turned and moved. No side is then along an axis, and a touch is found only to
// rounding.
#[test]
fn scenes_turned_by_odd_angles_keep_their_volumes_and_answers() {
    for angle in [0.3, 1.1, 2.0, 2.9, 4.0, 5.3] {
        let (sin, cos) = f64::sin_cos(angle);
        let at = |[x, y]: [f64; 2]| [3.0 + x * cos - y * sin, 5.0 + x * sin + y * cos];
        let block = |[x, y, z]: [f64; 3], [a, b, c]: [f64; 3]| {
            Upright::polygon(&[[x, y], [a, y], [a, b], [x, b]].map(at), [z, c])
        };
        let lens = 2.0 * PI / 3.0 - 3.0_f64.sqrt() / 2.0;
        assert_results(
            &drum(at([0.0, 0.0]), 1.0, [0.0, 3.0]),
            &drum(at([1.0, 0.0]), 1.0, [1.0, 5.0]),
            [
                (7.0 * PI - 2.0 * lens, true),
                (2.0 * lens, true),
                (3.0 * PI - 2.0 * lens, true),
                (4.0 * PI - 2.0 * lens, true),
            ],
        );
        let step = block([0.0; 3], [8.0, 8.0, 4.0]).union(block([0.0, 0.0, 4.0], [4.0, 8.0, 8.0]));
        assert_results(
            &step,
            &drum(at([5.5, 4.0]), 1.5, [2.0, 7.0]),
            [
                (384.0 + 6.75 * PI, false),
                (4.5 * PI, true),
                (384.0 - 4.5 * PI, true),
                (6.75 * PI, true),
            ],
        );
        let plate = block([0.0; 3], [8.0, 8.0, 4.0]).less(drum(at([4.0, 4.0]), 2.0, [-1.0, 5.0]));
        assert_results(
            &plate,
            &block([1.0, -1.0, -1.0], [6.0, 9.0, 5.0]),
            [
                (396.0, true),
                (160.0 - 16.0 * PI, false),
                (96.0, true),
                (140.0 + 16.0 * PI, true),
            ],
        );
    }
}

// Boxes of side 4 that reach 5e-6 past each other at one corner share a thin
// post, so their union is one body. The post is 5e-6 by 5e-6 by 4.
#[test]
fn a_corner_overlap_finer_than_the_probe_circle_is_one_body() {
    let one = boxed([0.0; 3], [4.0; 3]);
    let low = 4.0 - 5e-6;
    let other = boxed([low, low, 0.0], [low + 4.0, low + 4.0, 4.0]);
    assert_results(
        &one,
        &other,
        [
            (128.0 - 1e-10, true),
            (1e-10, true),
            (64.0 - 1e-10, true),
            (64.0 - 1e-10, true),
        ],
    );
}

// Sides and circles that are off each other by under 1e-11, either way, touch.
#[test]
fn what_is_the_same_is_counted_once() {
    for off in [-9e-12, -5e-12, 0.0, 5e-12, 9e-12] {
        let left = boxed([-4.0, 0.0, 0.0], [0.0, 4.0, 4.0]);
        let right = boxed([off, 0.0, 0.0], [4.0, 4.0, 4.0]);
        let both = left.clone().union(right);
        assert!((both.volume() - 128.0).abs() < 1e-6, "sides {off}");
        assert!(both.is_manifold(), "sides {off}");
        // A drum outside the box, and one inside a drum, that touch.
        let out = drum([3.0 + off, 2.0], 3.0, [0.0, 4.0]);
        let joined = left.union(out);
        assert!(
            (joined.volume() - (64.0 + 36.0 * PI)).abs() < 1e-6,
            "out {off}"
        );
        assert!(!joined.is_manifold(), "out {off}");
        let wide = drum([0.0, 0.0], 3.0, [0.0, 4.0]);
        let walled = wide.less(drum([1.5 + off, 0.0], 1.5, [-1.0, 5.0]));
        assert!((walled.volume() - 27.0 * PI).abs() < 1e-6, "in {off}");
        assert!(!walled.is_manifold(), "in {off}");
    }
}

/// Whether the oracle refuses the solid, for its volume and for whether it is a
/// body alike, saying that it does.
fn refused(solid: &Upright) -> bool {
    let said = |ask: &dyn Fn()| {
        std::panic::catch_unwind(std::panic::AssertUnwindSafe(ask))
            .err()
            .map(|panic| {
                let text = panic.downcast_ref::<String>().expect("a text");
                assert!(text.starts_with("the oracle refuses"), "{text}");
            })
            .is_some()
    };
    let volume = said(&|| {
        solid.volume();
    });
    let body = said(&|| {
        solid.is_manifold();
    });
    assert_eq!(volume, body);
    volume
}

// Sides, heights and circles that are not the same within 1e-11 are 1e-6 apart
// or more; anything between is refused.
#[test]
fn features_that_are_nearly_the_same_are_refused() {
    for (apart, refuses) in [
        (0.0, false),
        (0.99e-11, false),
        (1.01e-11, true),
        (5e-9, true),
        (4e-8, true),
        (0.99e-6, true),
        (1e-6, false),
        (1.01e-6, false),
    ] {
        let sides = boxed([-4.0, 0.0, 0.0], [0.0, 4.0, 4.0])
            .union(boxed([apart, 0.0, 0.0], [4.0, 4.0, 4.0]));
        assert_eq!(refused(&sides), refuses, "sides {apart}");
        let heights = boxed([0.0, 0.0, -4.0], [4.0, 4.0, 0.0])
            .union(boxed([8.0, 0.0, apart], [12.0, 4.0, 4.0]));
        assert_eq!(refused(&heights), refuses, "heights {apart}");
        let circles = drum([0.0, 0.0], 2.0, [0.0, 4.0]).union(drum([apart, 0.0], 2.0, [0.0, 4.0]));
        assert_eq!(refused(&circles), refuses, "circles {apart}");
    }
    // Two circles that are nearly one and touch from inside: the point where
    // they touch is exact, and only the circles themselves are too close.
    let within = drum([0.0; 2], 2.0, [0.0, 4.0]).union(drum([5e-9, 0.0], 2.0 - 5e-9, [0.0, 4.0]));
    assert!(refused(&within));
}

// The same for a drum that all but touches a side, or another drum, from
// outside or from inside: no point is shared there when it falls short.
#[test]
fn a_touch_that_is_nearly_one_is_refused() {
    for (off, refuses) in [
        (0.9e-11, false),
        (1.1e-11, true),
        (5e-9, true),
        (0.9e-6, true),
        (1.1e-6, false),
    ] {
        for off in [off, -off] {
            let side = drum([-2.0 - off, 2.0], 2.0, [0.0, 4.0]).union(boxed([0.0; 3], [4.0; 3]));
            assert_eq!(refused(&side), refuses, "side {off}");
            let beside =
                drum([0.0; 2], 2.0, [0.0, 4.0]).union(drum([4.0 + off, 0.0], 2.0, [0.0, 4.0]));
            assert_eq!(refused(&beside), refuses, "beside {off}");
            let inside =
                drum([0.0; 2], 3.0, [0.0, 4.0]).less(drum([1.5 + off, 0.0], 1.5, [0.0, 4.0]));
            assert_eq!(refused(&inside), refuses, "inside {off}");
        }
    }
}

// A drum that touches a side at a point, with another side 2e-6 off that point:
// the probe circle there has the radius 1e-6, and follows a circle of radius up
// to 1e7 times that.
#[test]
fn a_circle_too_wide_for_a_small_probe_is_refused() {
    for (radius, refuses) in [(9.9, false), (10.0, false), (10.1, true)] {
        let touched = boxed([0.0, -4.0, 0.0], [4.0, 4.0, 1.0])
            .union(boxed([2e-6, -4.0, 0.0], [4.0, 4.0, 1.0]));
        let solid = drum([-radius, 0.0], radius, [0.0, 1.0]).union(touched);
        match std::panic::catch_unwind(|| solid.is_manifold()) {
            Ok(body) => assert!(!refuses && !body, "{radius}"),
            Err(_) => assert!(refuses, "{radius}"),
        }
    }
}

// The square from (3, 5) to (5, 7) with one more corner in the middle of its
// lower side, or 1e-12 off it. With the same square both common parts are 4.
// With a strip of 3 by 1 from (3, 5), 2 of it is in the square.
#[test]
fn a_straight_corner_on_a_shared_side_is_counted_once() {
    let square = boxed([3.0, 5.0, 0.0], [5.0, 7.0, 1.0]);
    let strip = boxed([3.0, 5.0, 0.0], [6.0, 6.0, 1.0]);
    for off in [-1e-12, 0.0, 1e-12] {
        let cornered = Upright::polygon(
            &[
                [3.0, 5.0],
                [4.0, 5.0 + off],
                [5.0, 5.0],
                [5.0, 7.0],
                [3.0, 7.0],
            ],
            [0.0, 1.0],
        );
        assert_results(
            &cornered,
            &square,
            [(4.0, true), (4.0, true), (0.0, true), (0.0, true)],
        );
        assert_results(
            &cornered,
            &strip,
            [(5.0, true), (2.0, true), (2.0, true), (1.0, true)],
        );
    }
}

/// Whether the solid is said to be a body, or none where that is refused.
fn body(solid: &Upright) -> Option<bool> {
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| solid.is_manifold())) {
        Ok(body) => Some(body),
        Err(panic) => {
            let text = panic.downcast_ref::<String>().expect("a text");
            assert!(text.starts_with("the oracle refuses"), "{text}");
            None
        }
    }
}

// A drum of radius 2 reaches 9e-12 past the side of a box, which is a touch. A
// second box from x = g leaves a probe circle of radius g / 2, and between it
// and the side the drum is g * g / 32 away. That has to be more than twice the
// 9e-12: g over 2.4e-5.
#[test]
fn a_probe_circle_too_small_to_pass_over_the_rounding_of_a_touch_is_refused() {
    for (gap, want) in [
        (2e-6, None),
        (2.35e-5, None),
        (2.45e-5, Some(false)),
        (1.0, Some(false)),
    ] {
        let boxes = boxed([0.0, -4.0, 0.0], [4.0, 4.0, 1.0])
            .union(boxed([gap, -4.0, 0.0], [4.0, 4.0, 1.0]));
        let solid = drum([-2.0 + 9e-12, 0.0], 2.0, [0.0, 1.0]).union(boxes);
        assert_eq!(body(&solid), want, "{gap}");
    }
}

// A drum of radius 3 less one of radius 3 - d that touches it from inside. The
// two circles part so slowly there that for a small d no probe circle tells
// them apart.
#[test]
fn circles_too_alike_where_they_touch_are_refused() {
    for (less, want) in [(1e-6, None), (1e-3, Some(false)), (1.0, Some(false))] {
        let walled =
            drum([0.0; 2], 3.0, [0.0, 4.0]).less(drum([less, 0.0], 3.0 - less, [-1.0, 5.0]));
        assert_eq!(body(&walled), want, "{less}");
    }
}

// The probe circle at (0, 0) has the radius 1e-6. A drum of radius 50 that
// does not pass there says nothing about it.
#[test]
fn a_wide_circle_elsewhere_does_not_refuse_a_small_probe() {
    let touched =
        boxed([0.0, -4.0, 0.0], [4.0, 4.0, 1.0]).union(boxed([2e-6, -4.0, 0.0], [4.0, 4.0, 1.0]));
    let solid = drum([-5.0, 0.0], 5.0, [0.0, 1.0])
        .union(touched)
        .union(drum([100.0, 0.0], 50.0, [0.0, 1.0]));
    assert_eq!(body(&solid), Some(false));
}

// A circle 5e-9 short of the line of a side, but past the end of that side, is
// near nothing: 16 of the box and 4 pi of the drum.
#[test]
fn a_circle_nearly_on_the_line_of_a_side_but_past_its_end_is_computed() {
    let solid = boxed([0.0; 3], [4.0, 4.0, 1.0]).union(drum([-2.0 - 5e-9, 10.0], 2.0, [0.0, 1.0]));
    assert!((solid.volume() - (16.0 + 4.0 * PI)).abs() < 1e-7);
    assert_eq!(body(&solid), Some(true));
}

// The heights of the second box lie between those of the first as they are
// listed, and are 5e-9 from one of them.
#[test]
fn nearly_the_same_heights_are_refused_in_any_order() {
    let upper = boxed([0.0, 0.0, 5e-9], [4.0, 4.0, 4.0]);
    let lower = boxed([8.0, 0.0, -4.0], [12.0, 4.0, 0.0]);
    assert!(refused(&upper.union(lower)));
}

// Boxes that meet along the line y = 0 from x = 0 to 4, the lower one with a
// side that leaves (0, 0) by 1e-13 of a turn under it: 32 in all.
#[test]
fn sides_that_leave_a_point_a_hair_apart_are_one() {
    for off in [-4e-13, 4e-13] {
        let below = Upright::polygon(
            &[[0.0, 0.0], [0.0, -4.0], [4.0, -4.0], [4.0, off]],
            [0.0, 1.0],
        );
        let joined = boxed([0.0; 3], [4.0, 4.0, 1.0]).union(below);
        assert!((joined.volume() - 32.0).abs() < 1e-7, "{off}");
        assert!(joined.is_manifold(), "{off}");
    }
}

// Two sides leave the corner (x, 0) 5e-7 of a turn apart, with a
// third 2e-6 off it, so the probe circle passes 2.5e-13 from them. That is
// told at the origin, and is under what rounding moves at 1000 out.
#[test]
fn sides_that_part_too_slowly_for_the_rounding_far_out_are_refused() {
    for (x, want) in [(0.0, Some(false)), (1000.0, None)] {
        let wedge = Upright::polygon(&[[x, 0.0], [x + 4.0, 2e-6], [x + 4.0, 4.0]], [0.0, 1.0]);
        let below = boxed([x, -4.0, 0.0], [x + 4.0, 0.0, 1.0]);
        let beside = boxed([x - 4.0, -4.0, 0.0], [x - 2e-6, 4.0, 1.0]);
        assert_eq!(body(&wedge.union(below).union(beside)), want, "{x}");
    }
}

/// Shifts under 1e-11, which are the same as none.
fn shifts() -> impl Iterator<Item = f64> {
    (-19..=19).map(|k| f64::from(k) * 5e-13)
}

// A triangle of 0.375 whose upright side is along the side of a box of 4: the
// box covers it. The two sides cross the slope up to 3e-11 apart.
#[test]
fn a_side_shared_to_within_rounding_ends_on_a_slope() {
    let triangle = Upright::polygon(&[[10.0, 2.0], [10.5, 2.0], [10.0, 3.5]], [0.0, 1.0]);
    for d in shifts() {
        let block = boxed([10.0 + d, 2.0, 0.0], [12.0, 4.0, 1.0]);
        let want = [(4.0, true), (0.375, true), (0.0, true), (3.625, true)];
        assert_results(&triangle, &block, want);
    }
}

// Two equal discs of radius 1, less a box over y = 1/2 and left of x = -1/2 of
// their centre. With h = sqrt(3) / 2 it takes the integral of
// sqrt(1 - x^2) - 1/2 from -h to -1/2, which is pi / 12 + 1/4 - h / 2.
#[test]
fn equal_discs_less_a_corner_of_a_box() {
    let left = PI - (PI / 12.0 + 0.25 - 3.0_f64.sqrt() / 4.0);
    for [x, y] in shifts().flat_map(|d| [[10.0 + d, 3.0], [10.0, 3.0 + d]]) {
        let solid = drum([10.0, 3.0], 1.0, [0.0, 1.0])
            .intersection(drum([x, y], 1.0, [0.0, 1.0]))
            .less(boxed([9.0, 3.5, -1.0], [9.5, 5.0, 2.0]));
        assert!((solid.volume() - left).abs() < 1e-7, "{x} {y}");
        assert!(solid.is_manifold(), "{x} {y}");
    }
}

// A box of `long` by 1 on a block 1 deep and `short` wide, whose upper side
// leaves (0, 0) at an angle of up to 1e-10, and just under and just over 1e-11.
#[test]
fn sides_along_one_line_are_one_at_any_angle() {
    for (long, short) in [(0.5, 0.5), (0.1, 0.1), (4.0, 0.1)] {
        for off in shifts().chain([-0.9e-11 * short, -1.1e-11 * short]) {
            let above = boxed([0.0; 3], [long, 1.0, 1.0]);
            let corners = [[0.0, 0.0], [0.0, -1.0], [short, -1.0], [short, off]];
            let below = Upright::polygon(&corners, [0.0, 1.0]);
            for solid in [above.clone().union(below.clone()), below.union(above)] {
                assert!((solid.volume() - (long + short)).abs() < 1e-7, "{off}");
                assert_eq!(body(&solid), Some(true), "{long} {short} {off}");
            }
        }
    }
}

// A block less a small drum, and of that what is in the large drum it touches
// from inside: 9 pi less 2.25 pi, times 4, with a wall of no thickness.
#[test]
fn a_small_drum_listed_before_the_one_it_touches_from_inside() {
    let solid = boxed([-4.0, -4.0, 0.0], [4.0; 3])
        .less(drum([1.5, 0.0], 1.5, [0.0, 4.0]))
        .intersection(drum([0.0, 0.0], 3.0, [0.0, 4.0]));
    assert!((solid.volume() - 27.0 * PI).abs() < 1e-7);
    assert!(!solid.is_manifold());
}

// A drum that touches a box, about the least radius of 100 times the 1e-4 of the
// probe circle, and two smaller ones that cross twice within it.
#[test]
fn a_drum_too_small_for_the_probe_circle_is_refused() {
    let block = boxed([0.0; 3], [4.0, 4.0, 1.0]);
    for (radius, want) in [(4e-5, None), (0.0099, None), (0.0101, Some(false))] {
        let solid = block
            .clone()
            .union(drum([-radius, 2.0], radius, [0.0, 1.0]));
        assert_eq!(body(&solid), want, "{radius}");
    }
    let crossed = drum([2.5e-4, 0.0], 1e-4, [0.0, 1.0]).union(drum([0.0; 2], 1.55e-4, [0.0, 1.0]));
    assert_eq!(body(&crossed), None);
}

// Each height is the same as the next, but the last not as the first.
#[test]
fn heights_that_drift_apart_in_steps_are_refused() {
    let block = |x: f64, z| boxed([x, 0.0, z], [x + 1.0, 1.0, 4.0]);
    for (step, refuses) in [(4.9e-12, false), (5.1e-12, true)] {
        let two = block(0.0, 0.0).union(block(3.0, step));
        assert_eq!(refused(&two.union(block(6.0, 2.0 * step))), refuses);
    }
}

/// Places up to 250 from the origin, where the coordinates round differently.
fn places() -> impl Iterator<Item = [f64; 2]> {
    (0..400).map(|k| [k * 197 % 401, k * 311 % 397].map(|n| f64::from(n) * 1.25 - 250.0))
}

// Drums of radii 3 and 2 that touch at (1.8, 2.4), the second then moved by
// `along` across the way between their centres: the gap is along^2 / 10. At
// 1e-5 that is 1e-11, and rounding decides whether it is a touch or refused.
#[test]
fn drums_moved_across_their_touch_still_touch_or_are_refused() {
    for [x, y] in places() {
        let answer = |along: f64| {
            let beside = [x + 3.0 + 0.8 * along, y + 4.0 - 0.6 * along];
            body(&drum([x, y], 3.0, [0.0, 10.0]).union(drum(beside, 2.0, [3.0, 13.0])))
        };
        assert_eq!(answer(0.9e-5), Some(false), "{x} {y}");
        assert_ne!(answer(1e-5), Some(true), "{x} {y}");
        assert_eq!(answer(1.1e-5), None, "{x} {y}");
    }
}

// A drum of radius 0.075 and height 4 less one of 0.050005 and height 1 that
// passes out of it by 5e-6, over less than 1e-7 of area. What is taken from the
// second first, by a drum of 0.125 that touches the first, is out there too. The
// touch is moved across again: the gap is along^2 / 0.4, 1e-11 at 2e-6.
#[test]
fn a_volume_beside_a_touch_moved_across_is_right_or_refused() {
    let want = PI * (4.0 * 0.075 * 0.075 - 0.050005 * 0.050005);
    for [x, y] in places() {
        for (along, answered) in [(1.8e-6, Some(true)), (2e-6, None), (2.2e-6, Some(false))] {
            let kept = drum([x, y + 0.025], 0.050005, [0.0, 1.0]).less(drum(
                [x + along, y + 0.2],
                0.125,
                [0.0, 3.0],
            ));
            let solid = drum([x, y], 0.075, [0.0, 4.0]).less(kept);
            let got = std::panic::catch_unwind(|| solid.volume());
            assert!(answered.is_none_or(|due| due == got.is_ok()), "{x} {y}");
            if let Ok(volume) = got {
                assert!((volume - want).abs() < 1e-7, "{x} {y}: {volume}");
            }
        }
    }
}

// A drum of radius r that reaches g past the wall and the floor of a step, whose
// sides there lie on one line and cross the circle at a small angle. Turned, and
// each coordinate moved by up to 1000. The step is 384, and the drum but for its
// segment past the line is outside it.
#[test]
fn a_drum_just_past_a_step_keeps_its_volume_far_from_the_origin() {
    for (k, [x, y]) in (0..).zip(places()) {
        let (sin, cos) = f64::from(k).sin_cos();
        let at = |[u, v]: [f64; 2]| [4.0 * x + u * cos - v * sin, 4.0 * y + u * sin + v * cos];
        for (r, g, tall) in [(1.5, 5e-6, 1.0), (1.5, 1e-5, 8.0), (50.0, 1e-5, 1.0)] {
            let block = |a, heights: [f64; 2]| {
                let corners = [[0.0, 0.0], [a, 0.0], [a, 8.0], [0.0, 8.0]];
                Upright::polygon(&corners.map(at), heights.map(|z| z * tall))
            };
            let beside = drum(at([2.0, 8.0 + r - g]), r, [2.0 * tall, 7.0 * tall]);
            let solid = (block(8.0, [0.0, 4.0]).union(block(4.0, [4.0, 8.0]))).union(beside);
            let half = ((r - g) / r).acos();
            let segment = r * r * (half - half.sin() * half.cos());
            let want = tall * (384.0 + 5.0 * (PI * r * r - segment));
            let off = solid.volume() - want;
            assert!(off.abs() < 1e-7, "{x} {y} {r} {g} {tall}: {off}");
        }
    }
}

// As above, with a step 100 wide and deep and 64 high, its wall at 50. The touch is
// far from every corner, and each of the two sides on one line has its own crossings
// with the circle, which rounding sets apart.
#[test]
fn a_drum_just_past_a_wide_step_keeps_its_volume_far_from_the_origin() {
    for (k, [x, y]) in (0..).zip(places()) {
        let (sin, cos) = f64::from(k).sin_cos();
        let at = |[u, v]: [f64; 2]| [4.0 * x + u * cos - v * sin, 4.0 * y + u * sin + v * cos];
        for (r, g) in [(1.5, 5e-6), (50.0, 5e-6), (50.0, 1e-5)] {
            let block = |a, heights| {
                let corners = [[0.0, 0.0], [a, 0.0], [a, 100.0], [0.0, 100.0]];
                Upright::polygon(&corners.map(at), heights)
            };
            let beside = drum(at([45.0, 100.0 + r - g]), r, [16.0, 56.0]);
            let solid = block(100.0, [0.0, 32.0]).union(block(50.0, [32.0, 64.0]));
            let half = ((r - g) / r).acos();
            let segment = r * r * (half - half.sin() * half.cos());
            let want = 480_000.0 + 40.0 * (PI * r * r - segment);
            let off = solid.union(beside).volume() - want;
            assert!(off.abs() < 5e-9, "{x} {y} {r} {g}: {off}");
        }
    }
}

// A drum of radius 2 that reaches g past the corner (0, 4) of a triangle. Its
// circle crosses the two sides there within 1e-13 of 1e-6 apart: turned and
// moved, now just nearer and now just further. The two share less than 1e-10.
#[test]
fn crossings_about_the_least_distance_apart_are_not_dropped() {
    for (k, [x, y]) in (0..).zip(places()) {
        let (sin, cos) = f64::from(k).sin_cos();
        let at = |[u, v]: [f64; 2]| [4.0 * x + u * cos - v * sin, 4.0 * y + u * sin + v * cos];
        for (g, steep) in [(5e-6, 5.0), (1e-5, 10.0)] {
            let corners = [[0.0, 0.0], [4.0 / steep, 0.0], [0.0, 4.0]];
            let triangle = Upright::polygon(&corners.map(at), [0.0, 8.0]);
            let shared = triangle.intersection(drum(at([0.0, 6.0 - g]), 2.0, [2.0, 6.0]));
            if let Ok(volume) = std::panic::catch_unwind(|| shared.volume()) {
                assert!(volume.abs() < 1e-7, "{x} {y} {g}: {volume}");
            }
        }
    }
}

// A drum of radius 1000 that reaches 2e-6 past the upper sides of two blocks,
// 5e-12 apart in y, so that its crossings with them are 8e-8 apart in x. The
// wall of the second passes through the crossing with the first.
#[test]
fn crossings_that_one_line_sets_apart_are_one_point() {
    let (r, g) = (1000.0_f64, 2e-6);
    let half = (g * (2.0 * r - g)).sqrt();
    let blocks = boxed([0.0; 3], [8.0, 8.0, 1.0]).union(boxed([0.0; 3], [4.0, 8.0 + 5e-12, 1.0]));
    let solid = blocks.union(drum([4.0 + half, 8.0 + r - g], r, [0.0, 1.0]));
    let turn = (half / r).asin();
    let want = 64.0 + PI * r * r - (r * r * turn - (r - g) * half);
    assert!((solid.volume() - want).abs() < 1e-7);
}

// Two wedges whose tips reach d into each other, so that each tip is within
// 1e-11 of all four sides: 0.02 * 50^2 and 0.02 * 2^2. With a box 50 off, to
// which the ends of a side count by that distance.
#[test]
fn tips_that_reach_into_each_other_keep_the_ends_of_long_sides() {
    for d in [5e-11, 2e-10, 4e-10] {
        let long = Upright::polygon(&[[0.0, 0.0], [50.0, -1.0], [50.0, 1.0]], [0.0, 64.0]);
        let short = [[d, 0.0], [d - 2.0, 0.04], [d - 2.0, -0.04]];
        let solid = boxed([0.0, 50.0, 0.0], [1.0, 51.0, 64.0])
            .union(long)
            .union(Upright::polygon(&short, [0.0, 64.0]));
        let off = solid.volume() - 64.0 * 51.08;
        assert!(off.abs() < 1e-7, "{d}: {off}");
    }
}

// The wedge of `sides_that_part_too_slowly_for_the_rounding_far_out_are_refused`,
// with a post in the block below it. Its side of 1e-5 from (0, 0) is within 1e-11
// of both sides that part there, and must not stand for the two.
#[test]
fn a_short_side_does_not_hide_two_that_part_slowly() {
    let wedge = Upright::polygon(&[[0.0, 0.0], [4.0, 2e-6], [4.0, 4.0]], [0.0, 1.0]);
    let solid = wedge
        .union(boxed([0.0, -4.0, 0.0], [4.0, 0.0, 1.0]))
        .union(boxed([-4.0, -4.0, 0.0], [-2e-6, 4.0, 1.0]));
    let post = boxed([0.0, -4.0, 0.0], [1e-5, 0.0, 1.0]);
    assert_eq!(body(&solid), Some(false));
    assert_ne!(body(&solid.clone().union(post.clone())), Some(true));
    assert_ne!(body(&post.union(solid)), Some(true));
}

// A body and the same one within 1e-11 of it, off to the same side everywhere:
// 100 by 100 by 64, and two drums on one axis. The oracle takes one for the
// other, so it is off by at most what its text states: 2e-11 times the area of
// every face, and the width of the scene times the height of every upright edge.
#[test]
fn copies_that_are_taken_as_one_move_a_volume_by_no_more_than_is_stated() {
    let (d, e, width) = (7e-12, 9.9e-12, 2.0_f64.sqrt() * 100.0);
    let inner = |x: f64, y: f64, z: f64| boxed([x, y, z], [100.0 - x, 100.0 - y, 64.0 - z]);
    let whole = inner(0.0, 0.0, 0.0);
    let box_sum = 2.0 * 1e4 + 4.0 * 6400.0 + 4.0 * 64.0 * width;
    let drum_sum = 2.0 * PI * 50.0 * (50.0 + 64.0);
    let (one, two) = (
        drum([0.0; 2], 50.0, [0.0, 64.0]),
        drum([0.0; 2], 50.0 - e, [e, 64.0 - e]),
    );
    // What the smaller lacks, to first order.
    let lost = |x: f64, y: f64, z: f64| 2.0 * (6400.0 * (x + y) + 1e4 * z);
    let drum_lost = PI * 50.0 * e * 2.0 * (64.0 + 50.0);
    let cut = whole.clone().intersection(inner(e, 0.0, e));
    for (solid, want, sum) in [
        (
            cut.intersection(inner(0.0, e, e)),
            640_000.0 - lost(e, e, e),
            3.0 * box_sum,
        ),
        (whole.union(inner(d, d, e)), 640_000.0, 2.0 * box_sum),
        (
            one.clone().union(two.clone()),
            PI * 160_000.0,
            2.0 * drum_sum,
        ),
        (
            one.intersection(two),
            PI * 160_000.0 - drum_lost,
            2.0 * drum_sum,
        ),
    ] {
        let off = (solid.volume() - want).abs();
        assert!(off < 2e-11 * sum, "{off} is over {}", 2e-11 * sum);
    }
}
