//! Boxes on a cube whose shared faces are a hair off one plane and a hair
//! tilted, through `run`: a body of the volume of the tilted solids, or a typed
//! refusal.

use super::touching_edges::go;
use super::*;
use crate::boolean::run::RunError;

/// Offsets of the shared face from the plane of the top, in tolerances.
const OFFSETS: [f64; 10] = [
    -1.5,
    -1.0,
    -0.75,
    -0.5,
    0.0,
    0.25,
    0.5,
    63.0 / 64.0,
    1.0,
    65.0 / 64.0,
];

/// How far the face rises over 8 mm along it, in tolerances.
const RISES: [f64; 5] = [0.0, 0.25, 0.5, 1.0, 2.0];

/// The second box stands on the top of the cube, or is sunk flush into it.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Scene {
    Standing,
    Sunk,
}

/// The cube of side 8, the box of 4 by 4 by 4 whose face over the top is
/// `offset` off it and `rise` tilted, and the volume that the two share: of a
/// face at `offset + slope * u` over the top, for `u` from -2 to 2 and 4 wide,
/// what is under the top for a box on it, and over the top for one in it.
fn tilted(to: &Frame, scene: Scene, offset: f64, rise: f64) -> ([Body; 2], f64) {
    let (offset, slope) = (offset * T, rise * T / 8.0);
    let length = 1.0_f64.hypot(slope);
    let (c, s) = (1.0 / length, slope / length);
    let (up, along) = ([-s, 0.0, c], [c, 0.0, s]);
    let down = if scene == Scene::Sunk { 4.0 } else { 0.0 };
    let origin = [
        4.0 - 2.0 * along[0] - down * up[0],
        2.0,
        8.0 + offset - 2.0 * along[2] - down * up[2],
    ];
    let place = frame(to, origin, up, along);
    let tool = block([4.0; 3], &place, tolerance()).unwrap().body;
    let side = if scene == Scene::Sunk { 1.0 } else { -1.0 };
    let past = (0..4000).map(|i| {
        let u = -2.0 + (f64::from(i) + 0.5) / 1000.0;
        (side * (offset + slope * u)).max(0.0)
    });
    let past = 4.0 * past.sum::<f64>() / 1000.0;
    let shared = match scene {
        Scene::Standing => past,
        Scene::Sunk => 64.0 - past,
    };
    ([boxed(to, [0.0; 3], [8.0; 3]).body, tool], shared)
}

/// The world with each of its axes as the normal of the top, and one turned
/// frame, which tilts one of those normals only.
fn places() -> [Frame; 4] {
    let cycled = |z, x| frame(&world(), [0.0; 3], z, x);
    [
        world(),
        cycled(RIGHT, [0.0, 1.0, 0.0]),
        cycled([0.0, 1.0, 0.0], UP),
        near(1.0)[1],
    ]
}

/// The calls that 48e2e1a2, before faces on one plane were solved, answers,
/// under every maths library tried. It has the two exact offsets only along the
/// axes of the world.
fn answered_before(
    offset: f64,
    rise: f64,
    scene: Scene,
    exact: bool,
    (operation, cube_first): (Operation, bool),
) -> bool {
    let level = rise == 0.0;
    match scene {
        Scene::Standing => level && (offset > 1.0 || offset == 1.0 && exact),
        // The cube less a box inside it would have a cavity.
        Scene::Sunk => {
            let cavity = cube_first && operation == Operation::Subtraction;
            !cavity && (offset == -1.5 || offset == -1.0 && level && exact)
        }
    }
}

fn sweep(offsets: &[f64]) {
    let scenes = [Scene::Standing, Scene::Sunk];
    let cases = offsets.iter().flat_map(|&offset| {
        scenes
            .into_iter()
            .flat_map(move |scene| RISES.map(|rise| (offset, scene, rise)))
    });
    for (offset, scene, rise) in cases {
        for (axis, to) in places().iter().enumerate() {
            let ([cube, tool], shared) = tilted(to, scene, offset, rise);
            let calls = [
                (Operation::Union, true, 576.0 - shared),
                (Operation::Union, false, 576.0 - shared),
                (Operation::Intersection, true, shared),
                (Operation::Intersection, false, shared),
                (Operation::Subtraction, true, 512.0 - shared),
                (Operation::Subtraction, false, 64.0 - shared),
            ];
            for (operation, cube_first, exact) in calls {
                let what = format!(
                    "{scene:?} {offset} rising {rise}, axis {axis}: {operation:?} {cube_first}"
                );
                let pair = if cube_first {
                    [&cube, &tool]
                } else {
                    [&tool, &cube]
                };
                let call = (operation, cube_first);
                let kept = answered_before(offset, rise, scene, axis < 3, call);
                // Level and strictly under the tolerance off, the two are one plane.
                let flush = rise == 0.0 && offset.abs() < 1.0 && axis < 3;
                // A refusal of `run` hands both operands back.
                match go(operation, pair, 0) {
                    Ok(result) => {
                        let body = result.body();
                        let empty = body.faces().is_empty();
                        let volume = if empty { 0.0 } else { measures(body, 600.0)[0] };
                        // The one face nearly shared is 4 by 4.
                        let off = (volume - exact).abs();
                        assert!(off <= 16.0 * T, "{what}: {volume} not {exact}");
                    }
                    Err(RunError::Refused(_)) => assert!(!kept && !flush, "{what}: refused"),
                    Err(error) => panic!("{what}: {error:?}"),
                }
            }
        }
    }
}

#[test]
fn boxes_sunk_below_the_plane_of_the_top_are_right_or_refused() {
    sweep(&OFFSETS[..4]);
}

#[test]
fn boxes_about_the_plane_of_the_top_are_right_or_refused() {
    sweep(&OFFSETS[4..7]);
}

#[test]
fn boxes_about_the_tolerance_over_the_top_are_right_or_refused() {
    sweep(&OFFSETS[7..]);
}

// Stored tolerances do not widen what counts as one plane.
#[test]
fn a_rim_that_stores_more_than_it_is_off_stays_refused() {
    let cube = boxed(&world(), [0.0; 3], [8.0; 3]).body;
    let tool = drum(&world(), [4.0, 4.0, 8.0 - 2.0 * T], [2.0, 3.0], 0.3).body;
    let tool = stored(&tool, 5.0 * T);
    for operation in OPERATIONS {
        for pair in [[&cube, &tool], [&tool, &cube]] {
            let found = go(operation, pair, 0);
            let Err(RunError::Refused(error)) = found else {
                panic!("{operation:?}: {found:?}");
            };
            let fault = error.fault();
            let on = matches!(fault, crate::BooleanFault::EdgeOnFace { .. });
            assert!(on, "{operation:?}: {fault:?}");
        }
    }
}

// Two round walls that overlap by less than 32 tolerances leave a lens in which
// no point is 16 tolerances from its edges.
#[test]
fn drums_that_overlap_in_a_lens_about_32_tolerances_wide() {
    for (wide, answered) in [(28.0, false), (40.0, true)] {
        let low = drum(&world(), [0.0; 3], [2.0, 4.0], 2.0).body;
        let high = drum(&world(), [4.5 - wide * T, 0.0, 0.0], [2.5, 4.0], 1.0).body;
        let found = go(Operation::Intersection, [&low, &high], 0);
        match found {
            Ok(_) => assert!(answered, "{wide}"),
            Err(error) => assert!(!answered, "{wide}: {error:?}"),
        }
    }
}

// A drum with its seam a short way round from a notch in its wall, under a slab
// that lies on the ceiling of the notch: the piece of the rim between the two
// is an arc, though it is shorter than the guard band is wide twice over.
#[test]
fn a_short_piece_of_a_rim_beside_a_notch_is_an_arc() {
    for length in [0.098, 0.1, 0.12, 0.15, 0.17, 0.2] {
        let seam = 0.5_f64.acos() + length / 2.0;
        for to in near(1.0) {
            let whole = drum(&to, [0.0; 3], [2.0, 6.0], seam).body;
            let tool = boxed(&to, [1.0, -3.0, -1.0], [3.0, 3.0, 3.0]).body;
            let notched = go(Operation::Subtraction, [&whole, &tool], 0).unwrap();
            let slab = boxed(&to, [-5.0, -5.0, 3.0], [5.0, 5.0, 4.0]).body;
            let segment = 4.0 * PI / 3.0 - 3.0_f64.sqrt();
            let held = 24.0 * PI - 3.0 * segment;
            let calls = [
                (Operation::Union, held + 100.0 - 4.0 * PI),
                (Operation::Intersection, 4.0 * PI),
                (Operation::Subtraction, held - 4.0 * PI),
            ];
            for (operation, volume) in calls {
                let what = format!("{length} {operation:?}");
                let found = go(operation, [notched.body(), &slab], 0);
                let result = found.unwrap_or_else(|error| panic!("{what}: {error:?}"));
                let found = measures(result.body(), 600.0)[0];
                assert!(
                    (found - volume).abs() <= 1e-6,
                    "{what}: {found} not {volume}"
                );
            }
        }
    }
}
