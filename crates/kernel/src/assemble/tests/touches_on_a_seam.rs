//! Touches whose line is on, or within the band of, a seam or an edge, worked
//! out by hand (docs/plan.md P5-41).

use super::random::kind;
use super::touches_inside::{
    CUBE, NOT_MANIFOLD, NOTHING, Told, assert_either_way, assert_told, cube, made,
};
use super::*;
use crate::BooleanOptions;
use crate::boolean::run::run;
use construct::{Profile, ProfileCurve};
use geometry::{Circle, Line, ParameterRange};

use Told::{Body as Made, Refused};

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

// The seam stands for the line where it is within the band: the drum is not
// cut. Outside the band the line cuts both rims, as inside both faces.
#[test]
fn a_drum_that_rests_near_its_seam_only_touches_the_cube() {
    for (place, to) in near(1.0).iter().enumerate() {
        for linear in LINEAR {
            for gap in GAPS {
                for (r, parts) in [
                    (2.0, [0.0, 0.1, 0.5, 0.6, -0.99, 0.99, 1.01]),
                    (200.0, [0.0, 0.1, -0.5, 0.6, -0.99, 0.99, 1.01]),
                ] {
                    for part in parts {
                        let turn = part * band(r, linear, gap);
                        let drum = resting(to, [4.0, 2.0], [r, 4.0], gap * linear, turn);
                        let counts = if f64::abs(part) < 1.0 {
                            [2, 3, 3]
                        } else {
                            [4, 5, 3]
                        };
                        let less = Made(4.0 * PI * r * r, counts);
                        let want = [NOT_MANIFOLD, NOTHING, CUBE, less];
                        let what = format!("{place} {linear} {gap} {r} {part}");
                        assert_told([&cube(to), &drum], linear, want, &what);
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
            for part in [0.1, -0.5, 0.99, 1.01] {
                let turn = part * band(r, linear, gap);
                let drum = resting(to, [4.0, 2.0], [r, 4.0], gap * linear, turn);
                let counts = if f64::abs(part) < 1.0 {
                    [2, 3, 3]
                } else {
                    [4, 5, 3]
                };
                let want = [NOT_MANIFOLD, NOTHING, CUBE, Made(4.0 * PI * r * r, counts)];
                let what = format!("{place} {gap} {part}");
                assert_told([&cube(to), &drum], linear, want, &what);
            }
        }
    }
}

// The seam at 95 tolerances round is past the band of 89 and within the guard
// band of the point where a rim touches.
#[test]
fn a_seam_past_the_band_and_within_the_guard_band_is_refused_as_that() {
    let (linear, r) = (1e-5, 0.04);
    let guard = || [(); 4].map(|()| Refused("GuardBandViolation"));
    for (place, to) in near(1.0).iter().enumerate() {
        let drum = resting(to, [4.0, 2.0], [r, 4.0], 0.0, 95.0 * linear / r);
        assert_told([&cube(to), &drum], linear, guard(), &format!("{place}"));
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
                        Made(48.0 * PI, [2, 3, 3]),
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
                    let want = [NOT_MANIFOLD, NOTHING, CUBE, Made(16.0 * PI, [2, 3, 3])];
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
                // The narrower arc of the two is on the wider wall.
                let turn = part * (2.0 * T * (1.0 - gap) * 3.0 / (5.0 * 2.0)).sqrt() * 2.0 / 3.0;
                let one = drum(to, [0.0; 3], [3.0, 10.0], turn).body;
                let other = drum(to, [5.0 + gap * T, 0.0, 3.0], [2.0, 10.0], PI - turn).body;
                let want = || {
                    [
                        NOT_MANIFOLD,
                        NOTHING,
                        Made(90.0 * PI, [2, 3, 3]),
                        Made(40.0 * PI, [2, 3, 3]),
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
    let (slab_volume, box_volume) = (480.0 + 16.0 * PI / 2.0, 64.0);
    for (place, to) in near(1.0).iter().enumerate() {
        for gap in [0.0, 0.5, -0.5] {
            let slab = rounded_slab(to);
            let over = boxed(to, [2.0, 2.0, 8.0 + gap * T], [10.0, 6.0, 10.0]).body;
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
                assert!((found - volume).abs() < 1e-1 * T * 64.0, "{what}: {found}");
            }
        }
    }
}
