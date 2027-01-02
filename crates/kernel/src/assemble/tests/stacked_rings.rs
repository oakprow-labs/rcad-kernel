//! Rings, wedges and drums stacked on one another, and near misses of a stack,
//! through `run`, with the volumes, areas and counts worked out by hand.

use super::drums_on_planes::{Told, assert_told, body};
use super::stacked_drums::leaning;
use super::touching_edges::go;
use super::*;
use crate::BooleanFault;
use crate::BooleanResult;
use crate::boolean::run::RunError;
use construct::{Profile, ProfileCurve};
use geometry::{Circle, Line, ParameterRange};
use std::f64::consts::{FRAC_PI_2, PI};

/// A ring from `low` to `high`, with both its seams `seam` radians on.
fn ringed(to: &Frame, [inner, outer]: [f64; 2], [low, high]: [f64; 2], seam: f64) -> Body {
    let whole = drum(to, [0.0, 0.0, low], [outer, high - low], seam).body;
    let tool = drum(to, [0.0, 0.0, low - 1.0], [inner, high - low + 2.0], seam).body;
    let made = go(Operation::Subtraction, [&whole, &tool], 0).unwrap();
    made.body().duplicate()
}

/// The quarter of a drum of radius 2 from 3 to 4, from x to y.
fn wedge(to: &Frame) -> Body {
    let place = frame(to, [0.0, 0.0, 3.0], UP, RIGHT);
    let at = |x: f64, y: f64| place.origin() + place.x_axis() * x + place.y_axis() * y;
    let line = |a, b| ProfileCurve::Line(Line::between(a, b, tolerance()).unwrap());
    let quarter = ParameterRange::new(0.0, FRAC_PI_2).unwrap();
    let arc = Circle::new(place, 2.0, quarter, tolerance()).unwrap();
    let curves = vec![
        line(at(0.0, 0.0), at(2.0, 0.0)),
        ProfileCurve::Circle(arc),
        line(at(0.0, 2.0), at(0.0, 0.0)),
    ];
    let profile = Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
    let made = crate::extrude_solid(&profile, place.z_axis(), tolerance(), IdSource::new());
    made.unwrap().body().duplicate()
}

/// What two bodies that only stand on one another make, each with its volume
/// and area, and the counts of their union and of each less the other.
fn standing(
    [a, b]: [[f64; 2]; 2],
    union: [f64; 2],
    [joined, first, second]: [[usize; 3]; 3],
) -> [Told; 4] {
    [
        body(union[0], union[1], joined),
        None,
        body(a[0], a[1], first),
        body(b[0], b[1], second),
    ]
}

/// The part of a disc of radius `radius` that is beyond `x = from`.
fn segment(radius: f64, from: f64) -> f64 {
    if from >= radius {
        return 0.0;
    }
    radius * radius * (from / radius).acos() - from * (radius * radius - from * from).sqrt()
}

/// A box from `x = from` outwards, over the heights `level` - 0.5 to
/// `level` + 0.5, joins `stack`, of volume `volume`, across its joint. `shared`
/// is the area that each of the two heights of the box has in the stack.
#[track_caller]
fn assert_boxed(to: &Frame, stack: &Body, volume: f64, level: f64, from: f64, shared: [f64; 2]) {
    let across = boxed(to, [from, -6.0, level - 0.5], [6.0, 6.0, level + 0.5]).body;
    let want = volume + 12.0 * (6.0 - from) - 0.5 * (shared[0] + shared[1]);
    for pair in [[stack, &across], [&across, stack]] {
        let found = go(Operation::Union, pair, 0);
        let made = found.unwrap_or_else(|e| panic!("box from {from}: {e:?}"));
        let [found, _] = measures(made.body(), 600.0);
        assert!((found - want).abs() < 1e-6 * want, "{found} not {want}");
    }
}

#[track_caller]
pub(super) fn assert_guarded(found: Result<BooleanResult, RunError>, what: &str) {
    let fault = refused(found, what);
    let guarded = matches!(fault, BooleanFault::GuardBandViolation { .. });
    assert!(guarded, "{what}: {fault:?}");
}

/// That a box across the joint of `stack` at 3 is refused, with its side
/// square to the walls and with one that cuts them at a lean.
#[track_caller]
fn assert_box_guarded(stack: &Body, what: &str) {
    for from in [0.0, 1.8] {
        let across = boxed(&world(), [from, -6.0, 2.5], [6.0, 6.0, 3.5]).body;
        for pair in [[stack, &across], [&across, stack]] {
            let what = format!("{what}, box from {from}");
            assert_guarded(go(Operation::Union, pair, 0), &what);
        }
    }
}

fn union_of(pair: [&Body; 2]) -> Body {
    go(Operation::Union, pair, 0).unwrap().body().duplicate()
}

#[test]
fn rings_of_one_bore_and_two_walls_stacked_are_joined() {
    for to in near(1.0) {
        for (seam, counts) in [
            (0.0, [[7, 11, 7], [4, 6, 4], [4, 6, 4]]),
            (1.0, [[8, 12, 7], [5, 7, 4], [5, 7, 4]]),
        ] {
            let low = ringed(&to, [2.0, 3.0], [0.0, 2.0], 0.0);
            let high = ringed(&to, [2.0, 4.0], [2.0, 4.0], seam);
            let alone = [[10.0 * PI, 30.0 * PI], [24.0 * PI, 48.0 * PI]];
            let told = standing(alone, [34.0 * PI, 68.0 * PI], counts);
            assert_told([&low, &high], told, 1.0, &format!("seam {seam}"));
            let joined = union_of([&low, &high]);
            assert_eq!(super::counts(&joined)[5], 1, "seam {seam}");
            for from in [1.4, 2.5] {
                let shared = [[2.0, 3.0], [2.0, 4.0]]
                    .map(|[inner, outer]| segment(outer, from) - segment(inner, from));
                assert_boxed(&to, &joined, 34.0 * PI, 2.0, from, shared);
            }
        }
    }
}

#[test]
fn equal_rings_stacked_are_joined() {
    for to in near(1.0) {
        for (seam, counts) in [
            (0.0, [[6, 10, 6], [4, 6, 4], [4, 6, 4]]),
            (1.0, [[8, 12, 6], [6, 8, 4], [6, 8, 4]]),
        ] {
            let low = ringed(&to, [2.0, 3.0], [0.0, 2.0], 0.0);
            let high = ringed(&to, [2.0, 3.0], [2.0, 3.0], seam);
            let alone = [[10.0 * PI, 30.0 * PI], [5.0 * PI, 20.0 * PI]];
            let told = standing(alone, [15.0 * PI, 40.0 * PI], counts);
            assert_told([&low, &high], told, 1.0, &format!("seam {seam}"));
            let joined = union_of([&low, &high]);
            let shared = segment(3.0, 2.5) - segment(2.0, 2.5);
            assert_boxed(&to, &joined, 15.0 * PI, 2.0, 2.5, [shared; 2]);
        }
    }
}

// The seam of the drum is clear of the wedge, so the shared quarter of the rim
// is one arc.
#[test]
fn a_quarter_wedge_on_a_drum_is_joined() {
    for to in near(1.0) {
        let low = drum(&to, [0.0; 3], [2.0, 3.0], 4.0).body;
        let high = wedge(&to);
        let alone = [[12.0 * PI, 20.0 * PI], [PI, 3.0 * PI + 4.0]];
        let counts = [[8, 13, 7], [4, 5, 3], [6, 9, 5]];
        let told = standing(alone, [13.0 * PI, 21.0 * PI + 4.0], counts);
        assert_told([&low, &high], told, 1.0, "wedge");
        let joined = union_of([&low, &high]);
        let shared = [segment(2.0, 1.0), 0.5 * segment(2.0, 1.0)];
        assert_boxed(&to, &joined, 13.0 * PI, 3.0, 1.0, shared);
    }
}

#[test]
fn a_third_drum_stands_on_two_stacked_ones() {
    for to in near(1.0) {
        for (seams, counts) in [
            ([0.0, 0.0], [[4, 7, 5], [3, 5, 4], [2, 3, 3]]),
            ([1.0, 2.0], [[6, 9, 5], [5, 7, 4], [3, 4, 3]]),
        ] {
            let below = drum(&to, [0.0; 3], [2.0, 3.0], 0.0).body;
            let middle = drum(&to, [0.0, 0.0, 3.0], [2.0, 2.0], seams[0]).body;
            let top = drum(&to, [0.0, 0.0, 5.0], [2.0, 1.0], seams[1]).body;
            let low = union_of([&below, &middle]);
            let alone = [[20.0 * PI, 28.0 * PI], [4.0 * PI, 12.0 * PI]];
            let told = standing(alone, [24.0 * PI, 32.0 * PI], counts);
            assert_told([&low, &top], told, 1.0, &format!("seams {seams:?}"));
            let joined = union_of([&low, &top]);
            for level in [3.0, 5.0] {
                let shared = [segment(2.0, 1.8); 2];
                assert_boxed(&to, &joined, 24.0 * PI, level, 1.8, shared);
            }
        }
    }
}

/// The refusal of a call, which names its cause.
#[track_caller]
pub(super) fn refused(found: Result<BooleanResult, RunError>, what: &str) -> BooleanFault {
    let Err(RunError::Refused(error)) = found else {
        panic!("{what}: {found:?}");
    };
    let unsolved = matches!(error.fault(), BooleanFault::Unsolved { .. });
    assert!(!unsolved, "{what}: {error:?}");
    error.fault().clone()
}

/// A drum of radius 2 from 0 to 3, and one of radius `radius` from `foot`, 2
/// high, with its seam `seam` radians on.
pub(super) fn near_stack(to: &Frame, foot: [f64; 3], radius: f64, seam: f64) -> [Body; 2] {
    let low = drum(to, [0.0; 3], [2.0, 3.0], 0.0).body;
    [low, drum(to, foot, [radius, 2.0], seam).body]
}

/// That a box from the axis outwards, across the joint at `level`, joins
/// `stack` into `want`, out by no more than `within`. Its side is square to
/// both walls; one that cuts them at a lean can be `Unsolved`
/// (docs/enhancements.md).
#[track_caller]
fn assert_halved(to: &Frame, stack: &Body, level: f64, [want, within]: [f64; 2]) {
    let across = boxed(to, [0.0, -6.0, level - 0.5], [6.0, 6.0, level + 0.5]).body;
    for pair in [[stack, &across], [&across, stack]] {
        let made = go(Operation::Union, pair, 0).unwrap_or_else(|e| panic!("box: {e:?}"));
        let [found, _] = measures(made.body(), 600.0);
        assert!((found - want).abs() < within, "{found} not {want}");
    }
}

/// That the union of the two is one shell of the volume and area of the two
/// drums of [`near_stack`], out by no more than `T` times what moved, and that
/// a box across the joint is joined with it.
#[track_caller]
fn assert_joined(to: &Frame, [low, high]: &[Body; 2], radius: f64, what: &str) {
    let volume = 12.0 * PI + 2.0 * PI * radius * radius;
    let area = 20.0 * PI + 2.0 * PI * radius * (radius + 2.0) - 8.0 * PI;
    for pair in [[low, high], [high, low]] {
        let made = go(Operation::Union, pair, 0).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert_eq!(made.body().shells().len(), 1, "{what}");
        let [found_volume, found_area] = measures(made.body(), 600.0);
        assert!(
            (found_volume - volume).abs() < 12.0 * PI * T,
            "{what}: {found_volume}"
        );
        assert!(
            (found_area - area).abs() < 16.0 * PI * T,
            "{what}: {found_area}"
        );
        let halves = 0.5 * (2.0 * PI + 0.5 * PI * radius * radius);
        let with_box = [volume + 72.0 - halves, 12.0 * PI * T];
        assert_halved(to, made.body(), 3.0, with_box);
    }
}

// The offsets are along z, which every seam leaves exact in the world.
#[test]
fn caps_under_the_tolerance_apart_are_joined_and_at_it_are_not() {
    for seam in [0.0, 1.0] {
        for gap in [63.0 / 64.0 * T, -63.0 / 64.0 * T] {
            let pair = near_stack(&world(), [0.0, 0.0, 3.0 + gap], 2.0, seam);
            assert_joined(&world(), &pair, 2.0, &format!("gap {gap} seam {seam}"));
        }
        for gap in [T, 65.0 / 64.0 * T] {
            let [low, high] = near_stack(&world(), [0.0, 0.0, 3.0 + gap], 2.0, seam);
            for pair in [[&low, &high], [&high, &low]] {
                let what = format!("gap {gap} seam {seam}");
                let found = go(Operation::Union, pair, 0);
                // Seams in line put the two rim vertices in the guard band.
                if seam == 0.0 {
                    assert_guarded(found, &what);
                    continue;
                }
                let made = found.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                assert_eq!(made.body().shells().len(), 2, "{what}");
                let want = [20.0 * PI, 36.0 * PI];
                for (found, want) in measures(made.body(), 600.0).into_iter().zip(want) {
                    assert!((found - want).abs() < 1e-6 * want, "{what}: {found} {want}");
                }
                assert_box_guarded(made.body(), &what);
            }
        }
        for gap in [-T, -65.0 / 64.0 * T] {
            let [low, high] = near_stack(&world(), [0.0, 0.0, 3.0 + gap], 2.0, seam);
            for operation in OPERATIONS {
                for pair in [[&low, &high], [&high, &low]] {
                    let what = format!("gap {gap} seam {seam} {operation:?}");
                    let fault = refused(go(operation, pair, 0), &what);
                    let on = matches!(fault, BooleanFault::EdgeOnFace { .. });
                    assert!(on, "{what}: {fault:?}");
                }
            }
        }
    }
}

#[test]
fn radii_and_axes_under_the_tolerance_apart_are_joined() {
    let off = 63.0 / 64.0 * T;
    for to in near(1.0) {
        for seam in [0.0, 1.0] {
            for (foot, radius) in [
                ([0.0, 0.0, 3.0], 2.0 + off),
                ([0.0, 0.0, 3.0], 2.0 - off),
                ([off, 0.0, 3.0], 2.0),
                ([0.0, off, 3.0], 2.0),
            ] {
                let pair = near_stack(&to, foot, radius, seam);
                assert_joined(
                    &to,
                    &pair,
                    radius,
                    &format!("{foot:?} {radius} seam {seam}"),
                );
            }
        }
    }
}

// These seams only: with others the union can be answered
// (docs/enhancements.md, "Flush faces: what is left").
#[test]
fn axes_the_tolerance_or_more_apart_are_refused_with_these_seams() {
    for off in [T, 65.0 / 64.0 * T, 1.5 * T] {
        for foot in [[off, 0.0, 3.0], [0.0, off, 3.0]] {
            for seam in [0.0, 1.0] {
                let [low, high] = near_stack(&world(), foot, 2.0, seam);
                for operation in OPERATIONS {
                    for pair in [[&low, &high], [&high, &low]] {
                        let what = format!("{foot:?} seam {seam} {operation:?}");
                        let found = go(operation, pair, 0);
                        // At the tolerance the last bits pick the fault.
                        if off == T {
                            refused(found, &what);
                        } else if seam == 0.0 {
                            assert_guarded(found, &what);
                        } else {
                            let fault = refused(found, &what);
                            let on = matches!(fault, BooleanFault::EdgeOnFace { .. });
                            assert!(on, "{what}: {fault:?}");
                        }
                    }
                }
            }
        }
    }
}

// The smaller rim is then inside the other cap, which leaves a step. Seams in
// line put the two rim vertices in the guard band.
#[test]
fn radii_more_than_the_tolerance_apart_leave_a_step() {
    for off in [65.0 / 64.0 * T, 1.5 * T] {
        for radius in [2.0 + off, 2.0 - off] {
            for seam in [0.0, 1.0] {
                let [low, high] = near_stack(&world(), [0.0, 0.0, 3.0], radius, seam);
                let step = PI * (radius * radius - 4.0).abs();
                let want = [
                    12.0 * PI + 2.0 * PI * radius * radius,
                    16.0 * PI + step + 4.0 * PI * radius + PI * radius * radius,
                ];
                for pair in [[&low, &high], [&high, &low]] {
                    let what = format!("radius {radius} seam {seam}");
                    let found = go(Operation::Union, pair, 0);
                    if seam == 0.0 {
                        assert_guarded(found, &what);
                        continue;
                    }
                    let made = found.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    assert_eq!(made.body().faces().len(), 5, "{what}");
                    for (found, want) in measures(made.body(), 600.0).into_iter().zip(want) {
                        assert!((found - want).abs() < 1e-6 * want, "{what}: {found} {want}");
                    }
                    assert_box_guarded(made.body(), &what);
                }
            }
        }
    }
}

// Seam vertices of circles that are 100 tolerances apart or more are clear of
// one another. Sunk caps are no near miss of this kind.
#[test]
fn seams_in_line_refuse_gaps_and_steps_only_while_their_vertices_are_near() {
    for (gap, step, answered) in [
        (99.0 * T, 0.0, false),
        (101.0 * T, 0.0, true),
        (0.0, 99.0 * T, false),
        (0.0, -99.0 * T, false),
        (0.0, 101.0 * T, true),
        (0.0, -101.0 * T, true),
    ] {
        let radius = 2.0 + step;
        let [low, high] = near_stack(&world(), [0.0, 0.0, 3.0 + gap], radius, 0.0);
        for pair in [[&low, &high], [&high, &low]] {
            let what = format!("gap {gap} step {step}");
            let found = go(Operation::Union, pair, 0);
            if !answered {
                assert_guarded(found, &what);
                continue;
            }
            let made = found.unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let want = 12.0 * PI + 2.0 * PI * radius * radius;
            let [found, _] = measures(made.body(), 600.0);
            assert!((found - want).abs() < 1e-6 * want, "{what}: {found} {want}");
        }
    }
    for gap in [-T, -99.0 * T] {
        let [low, high] = near_stack(&world(), [0.0, 0.0, 3.0 + gap], 2.0, 0.0);
        for pair in [[&low, &high], [&high, &low]] {
            let what = format!("gap {gap}");
            let fault = refused(go(Operation::Union, pair, 0), &what);
            let on = matches!(fault, BooleanFault::EdgeOnFace { .. });
            assert!(on, "{what}: {fault:?}");
        }
    }
}

#[test]
fn caps_of_one_radius_sunk_by_more_than_the_tolerance_are_joined() {
    for seam in [0.0, 1.0, PI] {
        for depth in [300.0 * T, 1.0] {
            let [low, high] = near_stack(&world(), [0.0, 0.0, 3.0 - depth], 2.0, seam);
            // The first is 3 high, the second 2.
            let [union, shared] = [5.0 - depth, depth];
            let volumes = [union, shared, 3.0 - depth, 2.0 - depth];
            let turn = usize::from(seam != 0.0);
            let both = [[4, 7, 5], [6, 9, 5]][turn];
            let one = [[2, 3, 3], [4, 5, 3]][turn];
            let less = [[2, 3, 3], [3, 4, 3]][turn];
            let counts = [both, one, less, less];
            let [a, b, c, d] = std::array::from_fn(|i| {
                let [volume, area] = [4.0 * PI * volumes[i], 4.0 * PI * volumes[i] + 8.0 * PI];
                body(volume, area, counts[i])
            });
            let what = format!("depth {depth} seam {seam}");
            assert_told([&low, &high], [a, b, c, d], 1.0, &what);
        }
    }
}

// Of one radius and sunk by the tolerance or more and less than about 100
// tolerances, the rims are too near to be two and too far apart to be one. A smaller
// drum sunk into a wider one is a plain union once its rim is clear of the cap.
#[test]
fn caps_of_one_radius_sunk_are_edge_on_face_and_a_smaller_drum_sinks_in() {
    for seam in [0.0, 1.0, PI] {
        let [low, high] = near_stack(&world(), [0.0, 0.0, 3.0 - T], 2.0, seam);
        for pair in [[&low, &high], [&high, &low]] {
            let what = format!("depth {T} seam {seam}");
            let fault = refused(go(Operation::Union, pair, 0), &what);
            let on = matches!(fault, BooleanFault::EdgeOnFace { .. });
            assert!(on, "{what}: {fault:?}");
        }
        for depth in [2.0 * T, 50.0 * T] {
            let [low, high] = near_stack(&world(), [0.0, 0.0, 3.0 - depth], 1.0, seam);
            for pair in [[&low, &high], [&high, &low]] {
                let what = format!("smaller, depth {depth} seam {seam}");
                assert_guarded(go(Operation::Union, pair, 0), &what);
            }
        }
        let depth = 300.0 * T;
        let [low, high] = near_stack(&world(), [0.0, 0.0, 3.0 - depth], 1.0, seam);
        let want = [
            12.0 * PI + PI * (2.0 - depth),
            20.0 * PI + 2.0 * PI * (2.0 - depth),
        ];
        for pair in [[&low, &high], [&high, &low]] {
            let what = format!("smaller, depth {depth} seam {seam}");
            let found = go(Operation::Union, pair, 0);
            let made = found.unwrap_or_else(|e| panic!("{what}: {e:?}"));
            assert_eq!(made.body().faces().len(), 5, "{what}");
            for (found, want) in measures(made.body(), 600.0).into_iter().zip(want) {
                assert!((found - want).abs() < 1e-6 * want, "{what}: {found} {want}");
            }
        }
    }
}

// Which side of the tolerance the radii are on here is a matter of last bits.
#[test]
fn radii_the_tolerance_apart_are_refused_or_right() {
    for radius in [2.0 + T, 2.0 - T] {
        for seam in [0.0, 1.0] {
            let [low, high] = near_stack(&world(), [0.0, 0.0, 3.0], radius, seam);
            let volume = 12.0 * PI + 2.0 * PI * radius * radius;
            for pair in [[&low, &high], [&high, &low]] {
                let what = format!("radius {radius} seam {seam}");
                match go(Operation::Union, pair, 0) {
                    Ok(made) => {
                        let [found, _] = measures(made.body(), 600.0);
                        assert!((found - volume).abs() < 12.0 * PI * T, "{what}: {found}");
                    }
                    found => {
                        refused(found, &what);
                    }
                }
            }
        }
    }
}

// The long drum is tilted towards x. A seam on the far side then runs
// `20 * tilt` into the other's cylinder, extended, and one on the near side as
// far out of it.
#[test]
fn a_long_drum_is_refused_once_its_seam_runs_into_the_other_cylinder() {
    let short = drum(&world(), [0.0, 0.0, -3.0], [2.0, 3.0], 0.0).body;
    for (tilt, seam, joined) in [
        (3e-5, PI, true),
        (63.0 / 64.0 * T / 20.0, PI, true),
        (65.0 / 64.0 * T / 20.0, PI, false),
        (6e-5, PI, false),
        (6e-5, 0.0, true),
        (2e-4, 0.0, true),
    ] {
        let long = leaning([2.0, 20.0], seam, [tilt, 0.0]);
        for pair in [[&short, &long], [&long, &short]] {
            let what = format!("tilt {tilt} seam {seam}");
            let found = go(Operation::Union, pair, 0);
            if joined {
                let made = found.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                assert_eq!(made.body().shells().len(), 1, "{what}");
                let [found, _] = measures(made.body(), 600.0);
                assert!((found - 92.0 * PI).abs() < 4.0 * PI * T, "{what}: {found}");
                let with_box = [92.0 * PI + 72.0 - 2.0 * PI, 4.0 * PI * T];
                assert_halved(&world(), made.body(), 0.0, with_box);
            } else {
                let fault = refused(found, &what);
                let tangent = matches!(fault, BooleanFault::TangentContact { .. });
                assert!(tangent, "{what}: {fault:?}");
            }
        }
    }
}

// The band in which sunken caps of one radius are refused, from both sides of
// both of its edges. At the tolerance itself the last bits decide.
#[test]
fn sunken_caps_of_one_radius_are_refused_between_both_edges_in_any_frame() {
    for to in near(1.0) {
        for seam in [0.0, 1.0, PI] {
            let sunk = |depth: f64| near_stack(&to, [0.0, 0.0, 3.0 - depth], 2.0, seam);
            let pair = sunk(63.0 / 64.0 * T);
            assert_joined(&to, &pair, 2.0, &format!("flush seam {seam}"));
            for times in [65.0 / 64.0, 2.0, 99.0] {
                let [low, high] = sunk(times * T);
                for operation in OPERATIONS {
                    for pair in [[&low, &high], [&high, &low]] {
                        let what = format!("sunk {times} seam {seam} {operation:?}");
                        let fault = refused(go(operation, pair, 0), &what);
                        let on = matches!(fault, BooleanFault::EdgeOnFace { .. });
                        assert!(on, "{what}: {fault:?}");
                    }
                }
            }
            let depth = 101.0 * T;
            let [low, high] = sunk(depth);
            for pair in [[&low, &high], [&high, &low]] {
                let what = format!("sunk past the band, seam {seam}");
                let made = go(Operation::Union, pair, 0);
                let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let [found, _] = measures(made.body(), 600.0);
                let want = 4.0 * PI * (5.0 - depth);
                assert!((found - want).abs() < 1e-6 * want, "{what}: {found} {want}");
            }
        }
    }
}
