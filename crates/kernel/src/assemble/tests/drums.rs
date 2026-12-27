use super::*;
use std::f64::consts::TAU;

/// Places, each with an angle for a seam.
fn seams(scale: f64) -> impl Iterator<Item = (Frame, f64)> {
    near(scale).into_iter().zip([1.0, 0.0, 4.0])
}

/// The cube of 8 and a drum of radius 2 all the way through it.
pub(super) fn through(to: &Frame, scale: f64, seam: f64) -> Known {
    let s = |at: [f64; 3]| at.map(|x| x * scale);
    let (a, v) = (PI * scale.powi(2), PI * scale.powi(3));
    Known {
        solids: [
            boxed(to, s([0.0; 3]), s([8.0; 3])),
            drum(to, s([4.0, 4.0, -2.0]), [2.0 * scale, 12.0 * scale], seam),
        ],
        volumes: [512.0 * scale.powi(3), 48.0 * v],
        common: 32.0 * v,
        areas: [
            [8.0 * a, 384.0 * scale.powi(2) - 8.0 * a],
            [32.0 * a, 24.0 * a],
        ],
        counts: [
            [12, 18, 10, 12, 1, 0],
            DRUM,
            [10, 15, 7, 9, 1, 1],
            both(DRUM, DRUM),
        ],
        cavity: [false; 2],
        off: 1e-9,
    }
}

/// A box with a drum standing on it, or with a blind hole.
const POST: Counts = [10, 15, 8, 9, 1, 0];

#[test]
fn a_drum_through_a_box_and_half_way_into_it() {
    for (to, seam) in seams(1.0) {
        assert_known(&through(&to, 1.0, seam));
        assert_known(&Known {
            solids: [
                boxed(&to, [0.0; 3], [8.0; 3]),
                drum(&to, [4.0, 4.0, 4.0], [2.0, 8.0], seam),
            ],
            volumes: [512.0, 32.0 * PI],
            common: 16.0 * PI,
            areas: [[4.0 * PI, 384.0 - 4.0 * PI], [20.0 * PI, 20.0 * PI]],
            counts: [POST, DRUM, POST, DRUM],
            cavity: [false; 2],
            off: 1e-9,
        });
    }
    for scale in [1.0 / 16.0, 1000.0] {
        for (to, seam) in seams(scale) {
            assert_known(&through(&to, scale, seam));
        }
    }
}

// The plane leans by an angle whose cosine is 0.96, through (0, 0, 3).
#[test]
fn a_drum_cut_across_at_a_lean() {
    for (to, seam) in seams(1.0) {
        let place = frame(&to, [0.0, 0.0, 3.0], [0.28, 0.0, 0.96], [0.96, 0.0, -0.28]);
        let round = 4.0 * PI / 0.96;
        assert_known(&Known {
            solids: [
                drum(&to, [0.0; 3], [2.0, 8.0], seam),
                boxed(&place, [-9.0, -9.0, 0.0], [9.0, 9.0, 12.0]),
            ],
            volumes: [32.0 * PI, 3888.0],
            common: 20.0 * PI,
            areas: [[24.0 * PI, 16.0 * PI], [round, 1512.0 - round]],
            counts: [POST, DRUM, DRUM, POST],
            cavity: [false; 2],
            // The fit may be off by the tolerance all the way round.
            off: T,
        });
    }
}

// The seam of the second is in the first, and that of the first is out of the
// second. Both lines where the walls cross, and both ends of the lens, are
// vertices and edges of every result.
#[test]
fn two_drums_side_by_side() {
    for (scale, radii) in [
        (1.0, [2.0, 2.0]),
        (1.0, [2.0, 1.5]),
        (0.125, [2.0, 1.5]),
        (1000.0, [2.0, 1.5]),
    ] {
        for to in near(scale) {
            let [r, q] = radii;
            // Half the angle of the part of each wall that is in the other.
            let half = |r: f64, q: f64| ((4.0 + r * r - q * q) / (4.0 * r)).acos();
            let halves = [half(r, q), half(q, r)];
            let piece = |r: f64, half: f64| r * r * (half - half.sin() * half.cos());
            let lens = piece(r, halves[0]) + piece(q, halves[1]);
            let areas = [0, 1].map(|i| {
                let held = 5.0 * 2.0 * halves[i] * radii[i] + lens;
                let whole = TAU * radii[i] * (radii[i] + 8.0);
                [held, whole - held].map(|a| a * scale.powi(2))
            });
            let sizes = radii.map(|r| [r * scale, 8.0 * scale]);
            assert_known(&Known {
                solids: [
                    drum(&to, [0.0; 3], sizes[0], 4.0),
                    drum(&to, [2.0 * scale, 0.0, 3.0 * scale], sizes[1], 3.0),
                ],
                volumes: radii.map(|r| 8.0 * PI * r * r * scale.powi(3)),
                common: 5.0 * lens * scale.powi(3),
                areas,
                counts: [
                    [8, 12, 6, 6, 1, 0],
                    [6, 9, 5, 5, 1, 0],
                    [8, 12, 6, 6, 1, 0],
                    [6, 9, 5, 5, 1, 0],
                ],
                cavity: [false; 2],
                off: 1e-9,
            });
        }
    }
}

#[test]
fn a_box_and_a_drum_that_do_not_meet() {
    for (to, seam) in seams(1.0) {
        let cube = || boxed(&to, [0.0; 3], [8.0; 3]);
        assert_known(&Known {
            solids: [cube(), drum(&to, [12.0, 0.0, 0.5], [2.0, 8.0], seam)],
            volumes: [512.0, 32.0 * PI],
            common: 0.0,
            areas: [[0.0, 384.0], [0.0, 40.0 * PI]],
            counts: [both(BOX, DRUM), NOTHING, BOX, DRUM],
            cavity: [false; 2],
            off: 1e-9,
        });
        assert_known(&Known {
            solids: [cube(), drum(&to, [4.0, 4.0, 1.0], [2.0, 6.0], seam)],
            volumes: [512.0, 24.0 * PI],
            common: 24.0 * PI,
            areas: [[0.0, 384.0], [32.0 * PI, 0.0]],
            counts: [BOX, DRUM, both(BOX, DRUM), NOTHING],
            cavity: [true, false],
            off: 1e-9,
        });
    }
}
