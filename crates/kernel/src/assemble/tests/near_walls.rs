//! Near misses of walls of one cylinder that overlap, are flush or are copies,
//! and of rims and seams near one another, through `run`. Volumes, areas and
//! counts are worked out by hand.

use super::stacked_drums::leaning;
use super::stacked_rings::{assert_guarded, near_stack, refused};
use super::touching_edges::go;
use super::*;
use crate::boolean::run::RunError;
use crate::{BooleanFault, BooleanResult};
use std::f64::consts::PI;

/// The seam of the first drum.
const SEAM: f64 = 0.3;

/// The seam of the second in line with that of the first, and turned from it.
const SEAMS: [f64; 2] = [SEAM, SEAM + 1.0];

/// The heights of the second drum against a first from 0 to 3: one that
/// overlaps it, one flush at the foot and a copy.
const SECONDS: [[f64; 2]; 3] = [[1.0, 5.0], [0.0, 5.0], [0.0, 3.0]];

/// How the wall of the second drum is off that of the first.
#[derive(Debug, Clone, Copy)]
enum Off {
    Wider(f64),
    Narrower(f64),
    AlongX(f64),
    AlongY(f64),
    /// Wider and along x, by half each.
    Both(f64),
}

impl Off {
    fn each(off: f64) -> [Self; 5] {
        [
            Self::Wider(off),
            Self::Narrower(off),
            Self::AlongX(off),
            Self::AlongY(off),
            Self::Both(off),
        ]
    }

    /// The radius of the second drum and where its axis is.
    fn second(self) -> (f64, [f64; 2]) {
        match self {
            Self::Wider(off) => (2.0 + off, [0.0, 0.0]),
            Self::Narrower(off) => (2.0 - off, [0.0, 0.0]),
            Self::AlongX(off) => (2.0, [off, 0.0]),
            Self::AlongY(off) => (2.0, [0.0, off]),
            Self::Both(off) => (2.0 + 0.5 * off, [0.5 * off, 0.0]),
        }
    }

    /// The area that the two circles share. Half each, the smaller one is in
    /// the larger and touches it from inside.
    fn common(self) -> f64 {
        match self {
            Self::AlongX(d) | Self::AlongY(d) => {
                8.0 * (0.25 * d).acos() - 0.5 * d * (16.0 - d * d).sqrt()
            }
            _ => {
                let radius = self.second().0.min(2.0);
                PI * radius * radius
            }
        }
    }
}

/// A drum of radius 2 from 0 to 3, and one of the heights `[low, high]` that is
/// `off` it.
fn pair(to: &Frame, [low, high]: [f64; 2], off: Off, seam: f64) -> [Body; 2] {
    let (radius, [x, y]) = off.second();
    [
        drum(to, [0.0; 3], [2.0, 3.0], SEAM).body,
        drum(to, [x, y, low], [radius, high - low], seam).body,
    ]
}

/// The six calls of two bodies, each with which of the union, the intersection,
/// the first less the second and the second less the first it is.
fn calls([a, b]: [&Body; 2]) -> [(usize, Operation, [&Body; 2]); 6] {
    [
        (0, Operation::Union, [a, b]),
        (1, Operation::Intersection, [a, b]),
        (2, Operation::Subtraction, [a, b]),
        (3, Operation::Subtraction, [b, a]),
        (0, Operation::Union, [b, a]),
        (1, Operation::Intersection, [b, a]),
    ]
}

#[track_caller]
fn made(found: Result<BooleanResult, RunError>, what: &str) -> Body {
    let result = found.unwrap_or_else(|e| panic!("{what}: {e:?}"));
    result.body().duplicate()
}

/// That `body` is a drum of radius 2 and height `height`, or nothing where
/// that is 0, out by no more than `T` times what a radius larger by `T` adds.
#[track_caller]
fn assert_one_drum(body: &Body, height: f64, what: &str) {
    if height == 0.0 {
        assert!(body.shells().is_empty(), "{what}");
        return;
    }
    assert_eq!(body.shells().len(), 1, "{what}");
    let volume = 4.0 * PI * height;
    let area = volume + 8.0 * PI;
    let [found_volume, found_area] = measures(body, 600.0);
    let off = (found_volume - volume).abs();
    assert!(off < T * area, "{what}: volume {found_volume} not {volume}");
    let off = (found_area - area).abs();
    let grows = 2.0 * PI * height + 8.0 * PI;
    assert!(off < grows * T, "{what}: area {found_area} not {area}");
}

#[test]
fn walls_under_the_tolerance_apart_are_answered_as_one_cylinder() {
    for to in near(1.0) {
        for heights in SECONDS {
            for off in Off::each(63.0 / 64.0 * T) {
                for seam in SEAMS {
                    let [low, high] = pair(&to, heights, off, seam);
                    let [from, top] = heights;
                    let common = top.min(3.0) - from;
                    let want = [top.max(3.0), common, from, top - from - common];
                    for (kind, operation, bodies) in calls([&low, &high]) {
                        let what = format!("{heights:?} {off:?} {seam} {operation:?} {kind}");
                        let body = made(go(operation, bodies, 0), &what);
                        assert_one_drum(&body, want[kind], &what);
                    }
                }
            }
        }
    }
}

// At the tolerance the last bits pick what is refused, and whether the walls
// are taken as one. Radii two of it apart are answered where the seams are not
// in line: in line, the seam vertices are that far apart too.
#[test]
fn walls_the_tolerance_or_more_apart_are_refused_or_stay_two() {
    for to in near(1.0) {
        for heights in SECONDS {
            for (times, off) in [1.0, 65.0 / 64.0, 2.0]
                .into_iter()
                .flat_map(|times| Off::each(times * T).map(|off| (times, off)))
            {
                for seam in SEAMS {
                    let [low, high] = pair(&to, heights, off, seam);
                    let [from, top] = heights;
                    let radius = off.second().0;
                    let own = [12.0 * PI, PI * radius * radius * (top - from)];
                    let shared = off.common() * (top.min(3.0) - from);
                    let want = [
                        own[0] + own[1] - shared,
                        shared,
                        own[0] - shared,
                        own[1] - shared,
                    ];
                    for (kind, operation, bodies) in calls([&low, &high]) {
                        let what = format!("{heights:?} {off:?} {seam} {operation:?} {kind}");
                        let radii = matches!(off, Off::Wider(_) | Off::Narrower(_));
                        let result = match go(operation, bodies, 0) {
                            Ok(result) => result,
                            Err(e) => {
                                let due = radii && times == 2.0 && seam != SEAM;
                                assert!(!due, "{what}: {e:?}");
                                continue;
                            }
                        };
                        let body = result.body();
                        let found = if body.shells().is_empty() {
                            0.0
                        } else {
                            measures(body, 600.0)[0]
                        };
                        let within = if times == 1.0 {
                            40.0 * PI * T
                        } else {
                            1e-6 * want[kind].max(1.0)
                        };
                        assert!(
                            (found - want[kind]).abs() < within,
                            "{what}: {found} not {}",
                            want[kind]
                        );
                    }
                }
            }
        }
    }
}

/// A drum of radius 2 from 1 to 5 that leans about its own foot, so that its
/// axis is `off` from the z axis at the height 3.
fn tipped(to: &Frame, off: f64, towards: f64, seam: f64) -> Body {
    let (lean_y, lean_x) = towards.sin_cos();
    let up = [0.5 * off * lean_x, 0.5 * off * lean_y, 1.0];
    let (sin, cos) = seam.sin_cos();
    let place = frame(to, [0.0, 0.0, 1.0], up, [cos, sin, 0.0]);
    cylinder(2.0, 4.0, &place, tolerance()).unwrap().body
}

// The seam of the second runs the length of its drum, twice the shared part. The
// step that finds the vertices refuses it where it goes into the first's
// cylinder by the tolerance or more over that length.
#[test]
fn a_drum_that_leans_within_the_tolerance_is_joined_unless_its_seam_runs_in() {
    let off = 63.0 / 64.0 * T;
    let mut refusals = 0;
    for to in near(1.0) {
        let low = drum(&to, [0.0; 3], [2.0, 3.0], SEAM).body;
        for seam in SEAMS {
            // The two at the end run the seam in by just under and just over
            // the tolerance.
            let at_limit = [63.0 / 64.0, 65.0 / 64.0]
                .map(|times| seam - PI + (times * T / (2.0 * off)).acos());
            for towards in [0.0, 1.0, PI].into_iter().chain(at_limit) {
                let high = tipped(&to, off, towards, seam);
                let inwards = -2.0 * off * (seam - towards).cos();
                for bodies in [[&low, &high], [&high, &low]] {
                    let what = format!("towards {towards} seam {seam}");
                    let found = go(Operation::Union, bodies, 0);
                    if inwards >= T {
                        let fault = refused(found, &what);
                        let tangent = matches!(fault, BooleanFault::TangentContact { .. });
                        assert!(tangent, "{what}: {fault:?}");
                        refusals += 1;
                        continue;
                    }
                    let union = made(found, &what);
                    assert_eq!(union.shells().len(), 1, "{what}");
                    let [found, _] = measures(&union, 600.0);
                    assert!((found - 20.0 * PI).abs() < 48.0 * PI * T, "{what}: {found}");
                }
            }
        }
    }
    assert!(refusals > 0);
}

// The walls are one by the rule: they part by a quarter of the tolerance over
// the height that both have. The seam of the long drum leaves the other's
// cylinder by more further up, which the step that finds the vertices refuses.
#[test]
fn a_long_leaning_drum_is_refused_although_the_walls_are_one() {
    let short = drum(&world(), [0.0, 0.0, -5.0], [2.0, 10.0], 0.0).body;
    for (times, joined) in [(63.0 / 64.0, true), (1.02, false)] {
        let long = leaning([2.0, 20.0], PI, [times * T / 20.0, 0.0]);
        for bodies in [[&short, &long], [&long, &short]] {
            let what = format!("{times} tolerances");
            let found = go(Operation::Union, bodies, 0);
            if joined {
                let [found, _] = measures(&made(found, &what), 600.0);
                assert!(
                    (found - 100.0 * PI).abs() < 40.0 * PI * T,
                    "{what}: {found}"
                );
            } else {
                let fault = refused(found, &what);
                let tangent = matches!(fault, BooleanFault::TangentContact { .. });
                assert!(tangent, "{what}: {fault:?}");
            }
        }
    }
}

#[test]
fn seams_of_a_stack_are_one_vertex_apart_or_two() {
    // The arc between the seam vertices, in tolerances, and the counts of the
    // union where there is one.
    for (times, counts) in [
        (0.4, Some([3, 5, 4])),
        (63.0 / 64.0, Some([3, 5, 4])),
        (2.0, None),
        (99.0, None),
        (101.0, Some([4, 6, 4])),
    ] {
        let [low, high] = near_stack(&world(), [0.0, 0.0, 3.0], 2.0, 0.5 * times * T);
        for bodies in [[&low, &high], [&high, &low]] {
            let what = format!("seams {times} tolerances apart");
            let found = go(Operation::Union, bodies, 0);
            let Some(counts) = counts else {
                assert_guarded(found, &what);
                continue;
            };
            let union = made(found, &what);
            assert_eq!(super::counts(&union)[..3], counts, "{what}");
            let [found, _] = measures(&union, 600.0);
            assert!((found - 20.0 * PI).abs() < 1e-6 * found, "{what}: {found}");
        }
    }
}

// The top of the second drum is `gap` above or below that of the first.
#[test]
fn rims_of_an_overlap_are_one_rim_or_two_clear_of_one_another() {
    let low = drum(&world(), [0.0; 3], [2.0, 3.0], SEAM).body;
    for (times, counts) in [
        (63.0 / 64.0, Some([5, 7, 4])),
        (65.0 / 64.0, None),
        (99.0, None),
        (101.0, Some([6, 9, 5])),
    ] {
        for gap in [times * T, -times * T] {
            let high = drum(&world(), [0.0, 0.0, 1.0], [2.0, 2.0 + gap], SEAM + 1.0).body;
            for bodies in [[&low, &high], [&high, &low]] {
                let what = format!("gap {gap}");
                let found = go(Operation::Union, bodies, 0);
                let Some(counts) = counts else {
                    assert_guarded(found, &what);
                    continue;
                };
                let union = made(found, &what);
                assert_eq!(super::counts(&union)[..3], counts, "{what}");
                let height = if times < 1.0 { 3.0 } else { 3.0 + gap.max(0.0) };
                let [found, _] = measures(&union, 600.0);
                let within = if times < 1.0 { 16.0 * PI * T } else { 1e-6 };
                assert!(
                    (found - 4.0 * PI * height).abs() < within,
                    "{what}: {found}"
                );
            }
        }
    }
}

/// The union of drums of heights 0 to 3, 1 to 5 and 2 to 7, each of a radius
/// and an x of its own, one after another. The first two are joined, and what
/// the third gives is returned.
fn chain(drums: [(f64, f64); 3]) -> Result<BooleanResult, RunError> {
    let heights: [[f64; 2]; 3] = [[0.0, 3.0], [1.0, 5.0], [2.0, 7.0]];
    let [first, second, third] = std::array::from_fn(|i| {
        let ((radius, x), [low, high]) = (drums[i], heights[i]);
        let seam = SEAM + i as f64;
        drum(&world(), [x, 0.0, low], [radius, high - low], seam).body
    });
    let two = made(go(Operation::Union, [&first, &second], 0), "the first two");
    go(Operation::Union, [&two, &third], 0)
}

#[test]
fn a_chain_of_walls_under_the_tolerance_from_the_first_is_answered() {
    for (what, drums) in [
        ("radii", [(2.0, 0.0), (2.0 + 0.6 * T, 0.0), (2.0, 0.0)]),
        ("axes", [(2.0, 0.0), (2.0, 0.9 * T), (2.0, 0.0)]),
    ] {
        let union = made(chain(drums), what);
        assert_eq!(union.shells().len(), 1, "{what}");
        let [found, _] = measures(&union, 600.0);
        assert!((found - 28.0 * PI).abs() < 64.0 * PI * T, "{what}: {found}");
    }
}

// Each is under the tolerance from the one before, and the last is over it
// from the first, whose wall the union of the first two kept.
#[test]
fn a_chain_of_walls_that_drifts_past_the_tolerance_is_refused() {
    for (what, drums) in [
        (
            "radii",
            [(2.0, 0.0), (2.0 + 0.6 * T, 0.0), (2.0 + 1.2 * T, 0.0)],
        ),
        ("axes", [(2.0, 0.0), (2.0, 0.9 * T), (2.0, 1.8 * T)]),
    ] {
        refused(chain(drums), what);
    }
}
