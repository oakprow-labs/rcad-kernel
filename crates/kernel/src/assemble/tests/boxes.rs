use super::*;
use test_bodies::cells::Cells;

/// The cube of 8 and a box over its corner.
pub(super) fn corner(to: &Frame, scale: f64) -> Known {
    let s = |at: [f64; 3]| at.map(|x| x * scale);
    let (a, v) = (scale.powi(2), scale.powi(3));
    Known {
        solids: [
            boxed(to, s([0.0; 3]), s([8.0; 3])),
            boxed(to, s([5.0, 4.0, 6.0]), s([13.0; 3])),
        ],
        volumes: [512.0 * v, 504.0 * v],
        common: 24.0 * v,
        areas: [[26.0 * a, 358.0 * a], [26.0 * a, 356.0 * a]],
        // A corner cut out: one vertex goes and seven come.
        counts: [
            [20, 30, 12, 12, 1, 0],
            BOX,
            [14, 21, 9, 9, 1, 0],
            [14, 21, 9, 9, 1, 0],
        ],
        cavity: [false; 2],
        off: 1e-9,
    }
}

#[test]
fn a_box_over_the_corner_of_another() {
    for to in near(1.0) {
        assert_known(&corner(&to, 1.0));
    }
    for scale in [1.0 / 16.0, 1000.0] {
        for to in near(scale) {
            assert_known(&corner(&to, scale));
        }
    }
}

#[test]
fn a_slab_all_across_a_cube_leaves_two_lumps_or_a_frame() {
    for to in near(1.0) {
        assert_known(&Known {
            solids: [
                boxed(&to, [0.0; 3], [8.0; 3]),
                boxed(&to, [-1.0, 3.0, -1.0], [9.0, 5.0, 9.0]),
            ],
            volumes: [512.0, 200.0],
            common: 128.0,
            areas: [[64.0, 320.0], [128.0, 152.0]],
            counts: [
                // The slab with a block on each side.
                [24, 36, 16, 18, 1, 0],
                BOX,
                both(BOX, BOX),
                [16, 24, 10, 12, 1, 1],
            ],
            cavity: [false; 2],
            off: 1e-9,
        });
    }
}

#[test]
fn a_bar_in_a_cube_makes_a_hole_and_a_hole_right_through() {
    // One end of the bar is in the cube, or neither.
    let post = [16, 24, 11, 12, 1, 0];
    let ring = [16, 24, 10, 12, 1, 1];
    let spit = [24, 36, 16, 18, 1, 0];
    for (low, common, areas, counts) in [
        (4.0, 16.0, [4.0, 36.0], [post, BOX, post, BOX]),
        (-2.0, 32.0, [8.0, 64.0], [spit, BOX, ring, both(BOX, BOX)]),
    ] {
        let length = 12.0 - low;
        let [of_cube, of_bar] = areas;
        for to in near(1.0) {
            assert_known(&Known {
                solids: [
                    boxed(&to, [0.0; 3], [8.0; 3]),
                    boxed(&to, [3.0, 3.0, low], [5.0, 5.0, 12.0]),
                ],
                volumes: [512.0, 4.0 * length],
                common,
                areas: [
                    [of_cube, 384.0 - of_cube],
                    [of_bar, 8.0 * length + 8.0 - of_bar],
                ],
                counts,
                cavity: [false; 2],
                off: 1e-9,
            });
        }
    }
}

#[test]
fn boxes_that_do_not_meet_are_kept_whole_or_not_at_all() {
    for to in near(1.0) {
        let cube = || boxed(&to, [0.0; 3], [8.0; 3]);
        assert_known(&Known {
            solids: [cube(), boxed(&to, [9.0; 3], [11.0; 3])],
            volumes: [512.0, 8.0],
            common: 0.0,
            areas: [[0.0, 384.0], [0.0, 24.0]],
            counts: [both(BOX, BOX), NOTHING, BOX, BOX],
            cavity: [false; 2],
            off: 1e-9,
        });
        // The first less the second has a cavity.
        assert_known(&Known {
            solids: [cube(), boxed(&to, [3.0; 3], [5.0; 3])],
            volumes: [512.0, 8.0],
            common: 8.0,
            areas: [[0.0, 384.0], [24.0, 0.0]],
            counts: [BOX, BOX, both(BOX, BOX), NOTHING],
            cavity: [true, false],
            off: 1e-9,
        });
    }
}

/// How a stretch can lie to that from 0 to 6 with no end in common.
const STRETCHES: [[i32; 2]; 6] = [[-4, -2], [-2, 3], [-2, 8], [2, 4], [3, 8], [8, 10]];

/// Every way for a box to lie to the cube of 6 with these stretches along x.
fn assert_cells(along_x: &[[i32; 2]]) {
    let first = boxed(&world(), [0.0; 3], [6.0; 3]);
    let cells = Cells::block([0; 3], [6; 3]);
    for i in 0..36 * along_x.len() {
        let along = [along_x[i / 36], STRETCHES[i / 6 % 6], STRETCHES[i % 6]];
        let [low, high] = [0, 1].map(|end| along.map(|s| s[end]));
        let second = boxed(&world(), low.map(f64::from), high.map(f64::from));
        let others = Cells::block(low, high);
        let case = Case::new([&first, &second]);
        for operation in OPERATIONS {
            let want = match operation {
                Operation::Union => cells.union(&others),
                Operation::Intersection => cells.intersection(&others),
                Operation::Subtraction => cells.difference(&others),
            };
            let made = case.make(operation).unwrap();
            let cavities = want.cavities();
            assert_sound(&case, &made, cavities > 0);
            let [.., shells, genus] = counts(&made.body);
            let what = format!("{operation:?} {low:?} {high:?}");
            assert_eq!(shells, want.lumps() + cavities, "{what}");
            assert_eq!(Some(genus), want.genus(), "{what}");
            let [volume, area] = measures(&made.body, 1000.0);
            assert!((volume - want.volume() as f64).abs() < 1e-6, "{what}");
            assert!((area - want.area() as f64).abs() < 1e-6, "{what}");
        }
    }
}

#[test]
fn a_box_that_starts_before_another_agrees_with_the_cells() {
    assert_cells(&STRETCHES[..3]);
}

#[test]
fn a_box_that_starts_within_another_or_after_it_agrees_with_the_cells() {
    assert_cells(&STRETCHES[3..]);
}
