//! Touches whose line is on, or within the band of, a seam or an edge, worked
//! out by hand (docs/plan.md P5-41).

use super::random::kind;
use super::touches_inside::{
    CUBE, NOT_MANIFOLD, NOTHING, Told, assert_either_way, assert_told, cube, made, refused_all,
};
use super::*;
use crate::BooleanOptions;
use crate::boolean::run::run;
use construct::{Profile, ProfileCurve};
use geometry::{Circle, Line, ParameterRange};

use Told::Body as Made;

const GAPS: [f64; 5] = [0.0, 0.5, -0.5, 63.0 / 64.0, -63.0 / 64.0];
const LINEAR: [f64; 2] = [1e-5, T];

/// The angle to which a wall of radius `r` stays within `linear` of a plane
/// that it is `gap` tolerances off.
fn band(r: f64, linear: f64, gap: f64) -> f64 {
    (1.0 - linear * (1.0 - gap) / r).acos()
}

/// A drum along y from y 2 to 6 over the cube's top, `gap` tolerances off it,
/// with its seam `turn` radians round from its lowest line.
fn resting(to: &Frame, [x, y]: [f64; 2], [r, length]: [f64; 2], off: f64, turn: f64) -> Body {
    let (sin, cos) = turn.sin_cos();
    let place = frame(to, [x, y, 8.0 + r + off], [0.0, 1.0, 0.0], [sin, 0.0, -cos]);
    cylinder(r, length, &place, tolerance()).unwrap().body
}

/// [`assert_told`] of the two in each order.
fn assert_both(a: &Body, b: &Body, linear: f64, want: impl Fn() -> [Told; 4], what: &str) {
    assert_told([a, b], linear, want(), what);
    let [union, both, less, more] = want();
    let swapped = format!("{what} swapped");
    assert_told([b, a], linear, [union, both, more, less], &swapped);
}

/// What a drum of radius `r` and length 4 that rests on the cube's top gives,
/// its seam `part` bands round. Past the band its rims are cut where the line
/// is, unless the seam is then within the guard band of those points.
fn resting_alone(r: f64, linear: f64, gap: f64, part: f64) -> [Told; 4] {
    let past = part.abs() > 1.0;
    if past && part.abs() * band(r, linear, gap) * r < 100.0 * linear {
        return refused_all();
    }
    let counts = if past { [4, 5, 3] } else { [2, 3, 3] };
    let less = Made(4.0 * PI * r * r, counts);
    [NOT_MANIFOLD, NOTHING, CUBE, less]
}

// The seam stands for the line where it is within the band: the drum is not
// cut. Outside the band the line cuts both rims, as inside both faces.
#[test]
fn a_drum_that_rests_near_its_seam_only_touches_the_cube() {
    for (place, to) in near(1.0).iter().enumerate() {
        for linear in LINEAR {
            for gap in GAPS {
                for (r, parts) in [
                    (2.0, [0.0, 0.1, 0.5, 0.6, -0.99, 0.99, 1.07, -1.07]),
                    (200.0, [0.0, 0.1, -0.5, 0.6, -0.99, 0.99, 1.07, -1.07]),
                ] {
                    for part in parts {
                        let turn = part * band(r, linear, gap);
                        let drum = resting(to, [4.0, 2.0], [r, 4.0], gap * linear, turn);
                        let want = || resting_alone(r, linear, gap, part);
                        let what = format!("{place} {linear} {gap} {r} {part}");
                        assert_both(&cube(to), &drum, linear, want, &what);
                    }
                }
            }
        }
    }
}

#[test]
fn a_thin_drum_that_rests_near_its_seam_only_touches_the_cube() {
    let linear: f64 = 1e-5;
    let r = 0.05;
    for (place, to) in near(1.0).iter().enumerate() {
        for gap in GAPS {
            for part in [0.1, -0.5, 0.99, 1.07, -1.07] {
                let turn = part * band(r, linear, gap);
                let drum = resting(to, [4.0, 2.0], [r, 4.0], gap * linear, turn);
                let want = || resting_alone(r, linear, gap, part);
                let what = format!("{place} {gap} {part}");
                assert_both(&cube(to), &drum, linear, want, &what);
            }
        }
    }
}

// The drum rests on its seam and rises by 0.9 tolerances to its far end, so the
// band there is narrower than at the near end, which it is measured at. A hole
// beside the far end comes into the band without reaching the wall: no vertex
// says how it passes the line. Under no hole the two are answered.
#[test]
fn an_edge_in_the_band_with_no_vertex_beside_a_seam_is_still_refused() {
    let width = (4.0 * T).sqrt();
    for (place, to) in near(1.0).iter().enumerate() {
        let lean = 0.9 * T / 4.0;
        let along = [0.0, (1.0 - lean * lean).sqrt(), lean];
        let down = [0.0, lean, -(1.0 - lean * lean).sqrt()];
        let at = frame(to, [4.0, 2.0, 10.0], along, down);
        let lying = cylinder(2.0, 4.0, &at, tolerance()).unwrap().body;
        for (beside, answered) in [(0.6, false), (3.0, true)] {
            let x = 4.5 + beside * width;
            let hole = drum(to, [x, 5.8, -1.0], [0.5, 10.0], 2.0).body;
            let plate = made(Operation::Subtraction, &cube(to), &hole);
            let want = if answered {
                [
                    NOT_MANIFOLD,
                    NOTHING,
                    Made(512.0 - 2.0 * PI, [10, 15, 7]),
                    Made(16.0 * PI, [2, 3, 3]),
                ]
            } else {
                refused_all()
            };
            assert_told([&plate, &lying], T, want, &format!("{place} {beside}"));
        }
    }
}

// Further off than the tolerance the two are apart, wherever the seam is.
#[test]
fn a_drum_past_the_tolerance_over_the_cube_is_apart_from_it() {
    for (place, to) in near(1.0).iter().enumerate() {
        for linear in LINEAR {
            for gap in [65.0 / 64.0, 2.0] {
                for part in [0.0, 0.5] {
                    let turn = part * band(2.0, linear, 0.0);
                    let drum = resting(to, [4.0, 2.0], [2.0, 4.0], gap * linear, turn);
                    let want = || {
                        [
                            Made(512.0 + 16.0 * PI, [10, 15, 9]),
                            NOTHING,
                            CUBE,
                            Made(16.0 * PI, [2, 3, 3]),
                        ]
                    };
                    let what = format!("{place} {linear} {gap} {part}");
                    assert_both(&cube(to), &drum, linear, want, &what);
                }
            }
        }
    }
}

// Past the band by less than a sixteenth of it the seam still counts as in it,
// as an edge did before. The seam at 95 tolerances round a radius of 0.04 is
// 1.06 bands round: a later step finds it within the guard band of the point
// where a rim touches, and the call is told as the touch.
#[test]
fn a_seam_just_past_the_band_is_still_refused() {
    let linear: f64 = 1e-5;
    for (place, to) in near(1.0).iter().enumerate() {
        let drums = [
            (2.0, 1.01 * band(2.0, linear, 0.0)),
            (0.04, 95.0 * linear / 0.04),
        ];
        for (r, turn) in drums {
            let drum = resting(to, [4.0, 2.0], [r, 4.0], 0.0, turn);
            let what = format!("{place} {r}");
            assert_told([&cube(to), &drum], linear, refused_all(), &what);
        }
    }
}

// The edges of the top are crossed by the seam, which cuts them.
#[test]
fn a_seam_that_crosses_both_ends_of_a_cube_cuts_the_edges_it_crosses() {
    for (place, to) in near(1.0).iter().enumerate() {
        for linear in LINEAR {
            for gap in GAPS {
                for part in [0.1, -0.6, 0.99] {
                    let turn = part * band(2.0, linear, gap);
                    let drum = resting(to, [4.0, -2.0], [2.0, 12.0], gap * linear, turn);
                    let want = [
                        NOT_MANIFOLD,
                        NOTHING,
                        Made(512.0, [10, 14, 6]),
                        Made(48.0 * PI, [4, 5, 3]),
                    ];
                    let what = format!("{place} {linear} {gap} {part}");
                    assert_told([&cube(to), &drum], linear, want, &what);
                }
            }
        }
    }
}

// The line passes beside the edge of the top at x 8, over it or short of it, so
// the edge is within the band and in the wall.
#[test]
fn a_line_beside_an_edge_of_the_top_only_touches_the_cube() {
    for (place, to) in near(1.0).iter().enumerate() {
        for linear in LINEAR {
            for gap in [0.0, 0.5, -0.5] {
                for side in [0.5, -0.5] {
                    let drum = resting(
                        to,
                        [8.0 + side * linear, 2.0],
                        [2.0, 4.0],
                        gap * linear,
                        1.5,
                    );
                    let what = format!("{place} {linear} {gap} {side}");
                    let [first, second] = on_one_source([&cube(to), &drum], 0);
                    let want = [
                        NOT_MANIFOLD,
                        NOTHING,
                        Made(512.0, [10, 14, 6]),
                        Made(16.0 * PI, [4, 5, 3]),
                    ];
                    assert_told([&first, &second], linear, want, &what);
                }
            }
        }
    }
}

// Both walls have their seams at the line, or within the band of it.
#[test]
fn drums_side_by_side_with_both_seams_at_the_line_only_touch() {
    for (place, to) in near(1.0).iter().enumerate() {
        for gap in GAPS {
            for part in [0.0, 0.5, -0.9] {
                // Both seams are as far to one side of the line: `part` of
                // the width to which the walls stay within the tolerance.
                let y: f64 = part * (T * (1.0 - gap) * 12.0 / 5.0).sqrt();
                let one = drum(to, [0.0; 3], [3.0, 10.0], (y / 3.0).asin()).body;
                let seam = PI - (y / 2.0).asin();
                let other = drum(to, [5.0 + gap * T, 0.0, 3.0], [2.0, 10.0], seam).body;
                let want = || {
                    [
                        NOT_MANIFOLD,
                        NOTHING,
                        Made(90.0 * PI, [3, 4, 3]),
                        Made(40.0 * PI, [3, 4, 3]),
                    ]
                };
                assert_either_way(&one, &other, want, &format!("{place} {gap} {part}"));
            }
        }
    }
}

/// A block of side 8 with its edge along y at x 8, z 8 rounded to a radius
/// of 2, so that its top turns into the round along x 6.
fn rounded_slab(to: &Frame) -> Body {
    let at = |x, z| frame(to, [x, 0.0, z], UP, RIGHT).origin();
    let line = |a, b| ProfileCurve::Line(Line::between(a, b, tolerance()).unwrap());
    let place = frame(to, [6.0, 0.0, 6.0], [0.0, -1.0, 0.0], RIGHT);
    let quarter = ParameterRange::new(0.0, PI / 2.0).unwrap();
    let round = Circle::new(place, 2.0, quarter, tolerance()).unwrap();
    let curves = vec![
        line(at(0.0, 0.0), at(8.0, 0.0)),
        line(at(8.0, 0.0), at(8.0, 6.0)),
        ProfileCurve::Circle(round),
        line(at(6.0, 8.0), at(0.0, 8.0)),
        line(at(0.0, 8.0), at(0.0, 0.0)),
    ];
    let profile = Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
    let by = frame(to, [0.0, 8.0, 0.0], UP, RIGHT).origin() - to.origin();
    let made = crate::extrude_solid(&profile, by, tolerance(), IdSource::new()).unwrap();
    made.into_parts().0
}

// The box stands on the flat top and reaches past the line where the top turns
// into the round, which it touches along that edge. Between the round and the
// box the union has a hollow that narrows to nothing at the line.
#[test]
fn a_flat_box_on_a_slab_with_a_rounded_edge_joins_it() {
    let slab_volume = 480.0 + 8.0 * PI;
    for (place, to) in near(1.0).iter().enumerate() {
        for gap in [0.0, 0.5, -0.5] {
            let slab = rounded_slab(to);
            let over = boxed(to, [2.0, 2.0, 8.0 + gap * T], [10.0, 6.0, 10.0]).body;
            // The box's bottom is on the top of the slab, up to the tolerance.
            let box_volume = 32.0 * (2.0 - gap * T);
            let allowed = 32.0 * f64::abs(gap) * T + 1e-6;
            let cases = [
                (Operation::Union, false, slab_volume + box_volume),
                (Operation::Intersection, false, 0.0),
                (Operation::Subtraction, false, slab_volume),
                (Operation::Subtraction, true, box_volume),
            ];
            for (operation, swapped, volume) in cases {
                let mut solids = [&slab, &over];
                if swapped {
                    solids.reverse();
                }
                let what = format!("{place} {gap} {operation:?} {swapped}");
                let [first, second] = on_one_source(solids, 0);
                let options = BooleanOptions::default().with_tolerance(tolerance());
                let found = run(operation, first, second, options);
                let found = found.unwrap_or_else(|e| panic!("{what}: {}", kind(&e)));
                let [found, _] = measures(found.body(), 1000.0);
                assert!((found - volume).abs() <= allowed, "{what}: {found}");
            }
        }
    }
}

// The same drums in the scenes that were refused while a seam was: a drum in the
// inner edge of a step, which touches floor and wall, and one between the top
// and the bottom of a slab, which touches both from inside.
#[test]
fn a_drum_with_its_seam_by_one_of_two_lines_is_answered() {
    let to = world();
    let notch = boxed(&to, [4.0, -1.0, 4.0], [9.0, 9.0, 9.0]).body;
    let step = made(Operation::Subtraction, &cube(&to), &notch);
    let slab = boxed(&to, [0.0; 3], [8.0, 8.0, 4.0]).body;
    let turned = (1.0 - T / 2.0).acos();
    for part in [-0.9, -0.5, 0.5, 0.9] {
        let (sin, cos) = (part * turned).sin_cos();
        let lying = |at| {
            let place = frame(&to, at, [0.0, 1.0, 0.0], [sin, 0.0, -cos]);
            cylinder(2.0, 4.0, &place, tolerance()).unwrap().body
        };
        let want = [
            NOT_MANIFOLD,
            NOTHING,
            Made(384.0, [12, 18, 8]),
            Made(16.0 * PI, [4, 5, 3]),
        ];
        let what = format!("floor and wall {part}");
        assert_told([&step, &lying([6.0, 2.0, 6.0])], T, want, &what);
        let want = [
            Made(256.0, [8, 12, 6]),
            Made(16.0 * PI, [4, 5, 3]),
            NOT_MANIFOLD,
            NOTHING,
        ];
        let what = format!("top and bottom {part}");
        assert_told([&slab, &lying([4.0, 2.0, 2.0])], T, want, &what);
    }
}

// Drum A less drum B, and a box whose edge lies on the line where its side
// touches A: met by the random chains of boxes and drums on shared planes.
#[test]
fn a_box_whose_edge_lies_on_a_touch_line_only_touches_the_drum() {
    let to = world();
    let one = drum(&to, [4.0, 5.0, 4.0], [2.0, 8.0], 0.3).body;
    let other = drum(&to, [5.0, 3.0, 4.0], [2.0, 4.0], 0.0).body;
    let bitten = made(Operation::Subtraction, &one, &other);
    let block = boxed(&to, [6.0, 3.0, 4.0], [12.0, 5.0, 8.0]).body;
    // Two circles of radius 2 with their centres the root of 5 apart.
    let apart = 5.0_f64.sqrt();
    let lens = 8.0 * (apart / 4.0).acos() - apart / 2.0 * (16.0 - 5.0_f64).sqrt();
    let volume = 32.0 * PI - 4.0 * lens;
    let [first, second] = on_one_source([&bitten, &block], 0);
    let cases = [
        (Operation::Union, false, Err("NonManifoldResult".to_owned())),
        (Operation::Intersection, false, Ok(0.0)),
        (Operation::Subtraction, false, Ok(volume)),
        (Operation::Subtraction, true, Ok(48.0)),
    ];
    for (operation, swapped, want) in cases {
        let mut solids = [first.duplicate(), second.duplicate()];
        if swapped {
            solids.reverse();
        }
        let [a, b] = solids;
        let options = BooleanOptions::default().with_tolerance(tolerance());
        let found = run(operation, a, b, options);
        let found = found.map(|made| measures(made.body(), 1000.0)[0]);
        match (found.map_err(|e| kind(&e)), want) {
            (Ok(found), Ok(want)) => assert!((found - want).abs() < 1e-6, "{found} {want}"),
            (found, want) => assert_eq!(found, want, "{operation:?} {swapped}"),
        }
    }
}

/// The volumes or refusals of the union, the intersection, the first less the
/// second and the second less the first at the tolerance `linear`, each volume
/// within `allowed`.
fn assert_volumes(
    operands: [&Body; 2],
    linear: f64,
    (want, allowed): ([Result<f64, &str>; 4], f64),
    what: &str,
) {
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
            (Ok(made), Ok(want)) => {
                made.body().validate_geometry(tolerance).unwrap();
                let [found, _] = measures(made.body(), 1000.0);
                assert!((found - want).abs() <= allowed, "{what}: {found} {want}");
            }
            (found, want) => {
                let found = found.map(|_| "a body").map_err(|e| kind(&e));
                assert_eq!(found.err().as_deref(), want.err(), "{what}");
            }
        }
    }
}

// The top of the drum is level with the top of the cube and its axis is just
// past the side: the edge between them is in the band of a touch whose line is
// off the top, and the drum crosses the side. No line stands for anything.
#[test]
fn a_drum_level_with_the_top_and_just_past_the_side_is_still_cut() {
    for (linear, parts) in [(T, [0.1, 0.5, 0.9]), (1e-5, [0.4, 0.7, 0.8])] {
        for part in parts {
            let past = part * (4.0 * linear).sqrt();
            let place = frame(&world(), [8.0 + past, 2.0, 6.0], [0.0, 1.0, 0.0], RIGHT);
            let drum = cylinder(2.0, 4.0, &place, tolerance()).unwrap().body;
            let segment = 4.0 * (past / 2.0).acos() - past * (4.0 - past * past).sqrt();
            let both = 4.0 * segment;
            let want = [
                Ok(512.0 + 16.0 * PI - both),
                Ok(both),
                Ok(512.0 - both),
                Ok(16.0 * PI - both),
            ];
            let what = format!("{linear} {part}");
            assert_volumes(
                [&cube(&world()), &drum],
                linear,
                (want, 32.0 * linear),
                &what,
            );
        }
    }
}

// The box is flat on the slab and its near side is over the round, past the
// line where the top turns into it by less than the band. Between the two the
// union has a hollow that narrows to nothing there, and one of the answers
// is a refusal of that.
#[test]
fn a_box_just_past_the_rounded_edge_of_a_slab_is_still_answered() {
    let linear = 1e-5;
    let to = world();
    let slab_volume = 480.0 + 8.0 * PI;
    for (part, gap, joins) in [(0.3, -0.5, false), (0.99, 0.5, true)] {
        let past = part * f64::sqrt(4.0 * linear);
        let slab = rounded_slab(&to);
        let bottom = 8.0 + gap * linear;
        let over = boxed(&to, [6.0 + past, 2.0, bottom], [10.0, 6.0, 10.0]).body;
        let box_volume = (4.0 - past) * 4.0 * (10.0 - bottom);
        let union = if joins {
            Ok(slab_volume + box_volume)
        } else {
            Err("NonManifoldResult")
        };
        let want = [union, Ok(0.0), Ok(slab_volume), Ok(box_volume)];
        let what = format!("{part} {gap}");
        assert_volumes([&slab, &over], linear, (want, 32.0 * linear), &what);
    }
}

// A drum rests over the edge of the top at x 8, which is 0.3 bands short of
// its line, and reaches past both ends of the cube. Its seam is in the band too.
#[test]
fn a_drum_over_an_edge_with_its_seam_in_the_band_is_still_answered() {
    let to = world();
    let turned = band(2.0, T, -0.5);
    for part in [0.5, 0.9] {
        let axis = [8.0 + 0.3 * 2.0 * turned, -2.0];
        let drum = resting(&to, axis, [2.0, 12.0], -0.5 * T, part * turned);
        let want = [Err("NonManifoldResult"), Ok(0.0), Ok(512.0), Ok(48.0 * PI)];
        let what = format!("{part}");
        assert_volumes([&cube(&to), &drum], T, (want, 32.0 * T), &what);
    }
}

// A drum with its seam by the line rests beside where the slab's flat top turns
// into the round. The seam's contacts show the touch and a later step stops:
// the call is still told as the touch.
#[test]
fn a_call_that_fails_beside_a_seam_over_a_rounded_edge_is_told_as_the_touch() {
    let turn = -1.07 * band(2.0, T, 0.5);
    let axis = [6.0 - 1.01 * f64::sqrt(4.0 * T), 2.0];
    for (place, to) in near(1.0).iter().enumerate() {
        let drum = resting(to, axis, [2.0, 4.0], -0.5 * T, turn);
        let operands = [&rounded_slab(to), &drum];
        assert_told(operands, T, refused_all(), &format!("{place}"));
    }
}

// The box reaches over the round from past the line, as in the scenes above,
// but no answer comes without the lines: the calls stay refused.
#[test]
fn a_box_past_the_rounded_edge_that_is_not_solved_stays_refused() {
    let to = world();
    let x = 6.0 + 0.3 * f64::sqrt(4.0 * T);
    let over = boxed(&to, [x, 2.0, 8.0], [10.0, 6.0, 10.0]).body;
    assert_told([&rounded_slab(&to), &over], T, refused_all(), "past");
}
