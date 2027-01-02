//! Two cylinders, from two operands to a checked result, through `run`
//! (docs/plan.md P5-34).
//!
//! The first is an upright drum of radius 3 and height 10 on the origin. The
//! second crosses it, cuts into its side, or stands along it. Counts and the
//! history of each result are worked out by hand. So are the volumes and areas
//! of parallel drums, which are closed forms of the lens. Those of drums that
//! cross are integrals in one variable, which are worked out here with their
//! error.

use super::box_drum::{EXACT, History, ROUNDING, Scene, each_call, fit_off};
use super::*;
use crate::boolean::run::run;
use crate::boolean::run::{Failure, RunError};
use crate::face_groups::choose::ChooseError;
use crate::new_arcs::NewArcError;
use crate::test_lean::{Off, cut_at_a_lean};
use crate::{BooleanFault, BooleanOptions};
use intersect::IntersectError;
use std::f64::consts::TAU;

const RADIUS: f64 = 3.0;
const HEIGHT: f64 = 10.0;
/// The angle of the seam of the first drum. Its line passes through the hole
/// of a drum that cuts into the side, and clear of the others.
const SEAM: f64 = 2.0;

/// Where points are asked about, round the first drum, in units.
const ABOUT: ([f64; 3], f64) = ([0.0, 0.0, 5.0], 6.0);

/// The history where the second drum goes in and out of the first: through two
/// rims that do not meet a seam of the other.
const TWO_RIMS: History = [
    [[4, 0, 0, 2, 0], [5, 2, 0, 2, 0], [4, 3, 0, 0, 0]],
    [[0, 0, 0, 2, 4], [0, 1, 0, 2, 5], [0, 3, 0, 0, 4]],
    [[2, 0, 0, 2, 2], [3, 1, 0, 2, 2], [2, 2, 0, 0, 2]],
    [[2, 0, 0, 2, 2], [2, 2, 0, 2, 3], [2, 4, 0, 0, 2]],
];

/// As [`TWO_RIMS`], but the rims are in the two caps of the first drum, not
/// both in its wall.
const BORE: History = [
    [TWO_RIMS[0][0], TWO_RIMS[0][1], [3, 4, 0, 0, 0]],
    [TWO_RIMS[1][0], TWO_RIMS[1][1], [0, 3, 0, 0, 3]],
    [TWO_RIMS[2][0], TWO_RIMS[2][1], [1, 3, 0, 0, 2]],
    [TWO_RIMS[3][0], TWO_RIMS[3][1], [2, 4, 0, 0, 1]],
];

/// The history where one end of the second drum is in the first.
const ONE_RIM: History = [
    [[3, 0, 0, 1, 1], [4, 1, 0, 1, 1], [3, 2, 0, 0, 1]],
    [[1, 0, 0, 1, 3], [1, 1, 0, 1, 4], [1, 2, 0, 0, 3]],
    [[3, 0, 0, 1, 1], [4, 1, 0, 1, 1], [3, 2, 0, 0, 1]],
    [[1, 0, 0, 1, 3], [1, 1, 0, 1, 4], [1, 2, 0, 0, 3]],
];

/// Where the one rim cuts through the seams of both drums.
const SIDE: History = [
    [[4, 0, 0, 4, 0], [4, 4, 0, 4, 0], [4, 2, 0, 0, 0]],
    [[0, 0, 0, 4, 4], [0, 2, 0, 4, 4], [0, 4, 0, 0, 4]],
    [[2, 0, 0, 4, 2], [2, 3, 0, 4, 2], [2, 3, 0, 0, 2]],
    [[2, 0, 0, 4, 2], [2, 3, 0, 4, 2], [2, 3, 0, 0, 2]],
];

const TWO_RIM_COUNTS: [Counts; 4] = [
    [6, 9, 7, 9, 1, 0],
    DRUM,
    [4, 6, 4, 6, 1, 1],
    [4, 6, 6, 6, 2, 0],
];

const ONE_RIM_COUNTS: [Counts; 4] = [[4, 6, 5, 6, 1, 0], DRUM, [4, 6, 5, 6, 1, 0], DRUM];

/// The integral of `f` from `from` to `to`, where `f` may go as the root or
/// one over the root of the distance to an end, and how far off it may be.
///
/// With `y` the middle less half the length times `cos t`, the integrand in `t`
/// is smooth and even about both ends, so the midpoint rule gains digits with
/// every point. The bound is what twice as many points change, and the
/// rounding of the sum.
fn integral(from: f64, to: f64, f: impl Fn(f64) -> f64) -> [f64; 2] {
    let half = 0.5 * (to - from);
    let sum = |n: u32| {
        let step = PI / f64::from(n);
        let at = |i: u32| {
            let t = (f64::from(i) + 0.5) * step;
            f(from + half - half * t.cos()) * half * t.sin()
        };
        (0..n).map(at).sum::<f64>() * step
    };
    let (coarse, fine) = (sum(512), sum(1024));
    [
        fine,
        (fine - coarse).abs() + 1024.0 * f64::EPSILON * fine.abs(),
    ]
}

/// A drum of radius `r` whose axis passes `d` from that of the first drum, at
/// an angle whose sine is `sine`.
#[derive(Clone, Copy)]
struct Crossing {
    r: f64,
    d: f64,
    sine: f64,
}

/// What a crossing drum that goes all the way through shares with the first: the
/// volume, the area of the wall of each in the other, and the length of the
/// curves round it, in units.
struct Shared {
    volume: f64,
    walls: [f64; 2],
    length: f64,
}

impl Crossing {
    /// Over the plane along both axes, at `y` across it, the second drum is `2a`
    /// wide and a chord of the first is `2b` long, so what is in both is `4ab`
    /// for each unit of `y`, over the sine of the angle. The walls are `4aR/b`
    /// and `4rb/a`.
    fn shared(self) -> Shared {
        let Self { r, d, sine } = self;
        let cosine = (1.0 - sine * sine).sqrt();
        let (from, to) = (d - r, (d + r).min(RADIUS));
        let a = move |y: f64| (r * r - (y - d) * (y - d)).max(0.0).sqrt();
        let b = |y: f64| (RADIUS * RADIUS - y * y).max(0.0).sqrt();
        let measure = |f: &dyn Fn(f64) -> f64| {
            let [value, off] = integral(from, to, f);
            assert!(off <= 1e-11 * value, "{value} {off}");
            value / sine
        };
        // The curves, as chords. Only the bound of an area rests on this.
        let chords = 4096;
        let at = |i: u32, [across, along]: [f64; 2]| {
            let y =
                from + (to - from) * 0.5 * (1.0 - (PI * f64::from(i) / f64::from(chords)).cos());
            let (x, z) = (across * b(y), along * a(y));
            [x, y, (x + z * cosine) / sine * cosine + z * sine]
        };
        let mut length = 0.0;
        for signs in [[1.0, 1.0], [1.0, -1.0], [-1.0, 1.0], [-1.0, -1.0]] {
            for i in 0..chords {
                let [one, other] = [at(i, signs), at(i + 1, signs)];
                length += (p(one) - p(other)).length();
            }
        }
        Shared {
            volume: measure(&|y| 4.0 * a(y) * b(y)),
            walls: [
                measure(&|y| 4.0 * a(y) * RADIUS / b(y)),
                measure(&|y| 4.0 * r * b(y) / a(y)),
            ],
            length,
        }
    }
}

/// The first drum.
fn first(to: &Frame, scale: f64) -> Solid {
    drum(to, [0.0; 3], [RADIUS * scale, HEIGHT * scale], SEAM)
}

/// A drum of radius `r` and length `length` from `origin` along `axis`.
fn lying(
    to: &Frame,
    scale: f64,
    (origin, axis, x): ([f64; 3], [f64; 3], [f64; 3]),
    [r, length]: [f64; 2],
) -> Solid {
    let place = frame(to, origin.map(|c| c * scale), axis, x);
    let (r, length) = (r * scale, length * scale);
    Solid {
        body: cylinder(r, length, &place, tolerance()).unwrap().body,
        shape: Primitive::cylinder(r, length, &place, tolerance()).unwrap(),
    }
}

/// The area of all of a drum, in units.
fn surface(r: f64, height: f64) -> f64 {
    TAU * r * (height + r)
}

struct Place {
    to: Frame,
    scale: f64,
}

/// Along the axes of the model with a unit of 1 mm, and turned and moved with
/// units of 0.125, 1 and 1000 mm.
fn place(which: usize) -> Place {
    let (turn, scale) = [(0, 1.0), (1, 0.125), (2, 1.0), (1, 1000.0)][which];
    let to = near(scale)[turn];
    Place { to, scale }
}

/// What a scene is made of, in units.
struct Parts {
    second: Solid,
    /// Its volume and area, and what is in both.
    of_second: [f64; 2],
    common: f64,
    /// The area of each drum in the other.
    inside: [f64; 2],
    counts: [Counts; 4],
    history: History,
    cavity: [bool; 2],
    /// The area of the faces that fitted curves bound, and the length of the
    /// curves; nothing where every curve is exact.
    cut: Option<[f64; 2]>,
}

impl Place {
    fn scene(&self, parts: Parts) -> Scene {
        let Self { to, scale } = *self;
        let (area, volume) = (scale.powi(2), scale.powi(3));
        let [other_volume, other_area] = parts.of_second;
        let [first_in, second_in] = parts.inside;
        let areas = [(first_in, surface(RADIUS, HEIGHT)), (second_in, other_area)];
        Scene {
            known: Known {
                solids: [first(&to, scale), parts.second],
                volumes: [PI * RADIUS * RADIUS * HEIGHT, other_volume].map(|v| v * volume),
                common: parts.common * volume,
                areas: areas.map(|(held, all)| [held * area, (all - held) * area]),
                counts: parts.counts,
                cavity: parts.cavity,
                // A fitted measure has only the bound of the fit.
                off: if parts.cut.is_some() { 0.0 } else { ROUNDING },
            },
            history: parts.history,
            to,
            scale,
            measured: parts.cut.is_none() && to == world(),
            fit: parts.cut.map_or(EXACT, |[faces, length]| {
                fit_off(faces * area, length * scale)
            }),
        }
    }
}

/// A drum of radius 1.5 across the first, from `x = -6` to 6, at the height 5.
fn across(at: &Place, d: f64, [from, length]: [f64; 2]) -> Solid {
    let lies = ([from, d, 5.0], RIGHT, UP);
    lying(&at.to, at.scale, lies, [1.5, length])
}

/// Right through, `d` from the axis of the first.
fn through(at: &Place, d: f64) -> Parts {
    let shared = Crossing {
        r: 1.5,
        d,
        sine: 1.0,
    }
    .shared();
    let [a, b] = shared.walls;
    Parts {
        second: across(at, d, [-6.0, 12.0]),
        of_second: [PI * 2.25 * 12.0, surface(1.5, 12.0)],
        common: shared.volume,
        inside: shared.walls,
        counts: TWO_RIM_COUNTS,
        history: TWO_RIMS,
        cavity: [false; 2],
        cut: Some([a + b, shared.length]),
    }
}

fn off_the_axis(at: &Place) -> Parts {
    through(at, 0.75)
}

/// The axes cross, so the middle of each rim is on the axis of the second.
fn on_the_axis(at: &Place) -> Parts {
    through(at, 0.0)
}

/// Right through at an angle whose sine is 0.8.
fn slanted(at: &Place) -> Parts {
    let (d, sine, cosine) = (0.75, 0.8, 0.6);
    let shared = Crossing { r: 1.5, d, sine }.shared();
    let [a, b] = shared.walls;
    let from = [-7.0 * sine, d, 5.0 - 7.0 * cosine];
    let lies = (from, [sine, 0.0, cosine], [0.0, 1.0, 0.0]);
    Parts {
        second: lying(&at.to, at.scale, lies, [1.5, 14.0]),
        of_second: [PI * 2.25 * 14.0, surface(1.5, 14.0)],
        common: shared.volume,
        inside: shared.walls,
        counts: TWO_RIM_COUNTS,
        history: TWO_RIMS,
        cavity: [false; 2],
        cut: Some([a + b, shared.length]),
    }
}

/// Part of the way out of the side: one closed curve, which turns back.
fn into_the_side(at: &Place) -> Parts {
    let shared = Crossing {
        r: 1.5,
        d: 2.0,
        sine: 1.0,
    }
    .shared();
    let [a, b] = shared.walls;
    let cut = [8, 12, 6, 6, 1, 0];
    let held = [4, 6, 4, 4, 1, 0];
    let less = [6, 9, 5, 5, 1, 0];
    Parts {
        second: across(at, 2.0, [-6.0, 12.0]),
        of_second: [PI * 2.25 * 12.0, surface(1.5, 12.0)],
        common: shared.volume,
        inside: shared.walls,
        counts: [cut, held, less, less],
        history: SIDE,
        cavity: [false; 2],
        cut: Some([a + b, shared.length]),
    }
}

/// From the plane of the two axes out of one side: a blind hole, or a boss.
fn half_way(at: &Place) -> Parts {
    let shared = Crossing {
        r: 1.5,
        d: 0.75,
        sine: 1.0,
    }
    .shared();
    let [a, b] = shared.walls.map(|wall| 0.5 * wall);
    Parts {
        second: across(at, 0.75, [0.0, 6.0]),
        of_second: [PI * 2.25 * 6.0, surface(1.5, 6.0)],
        common: 0.5 * shared.volume,
        inside: [a, b + PI * 2.25],
        counts: ONE_RIM_COUNTS,
        history: ONE_RIM,
        cavity: [false; 2],
        cut: Some([a + b, 0.5 * shared.length]),
    }
}

/// An upright drum on `origin`.
fn along(at: &Place, origin: [f64; 3], [r, height]: [f64; 2], seam: f64) -> Solid {
    let s = at.scale;
    drum(&at.to, origin.map(|c| c * s), [r * s, height * s], seam)
}

/// Radius 2, its axis 3 from that of the first and 3 higher: the lens, over
/// the 7 of height that both have.
fn lens(at: &Place) -> Parts {
    let (r, q, apart) = (RADIUS, 2.0_f64, 3.0_f64);
    let half = |r: f64, q: f64| ((apart * apart + r * r - q * q) / (2.0 * apart * r)).acos();
    let halves = [half(r, q), half(q, r)];
    let piece = |r: f64, half: f64| r * r * (half - half.sin() * half.cos());
    let lens = piece(r, halves[0]) + piece(q, halves[1]);
    let shared = [8, 12, 6, 6, 1, 0];
    let common = [6, 9, 5, 5, 1, 0];
    Parts {
        second: along(at, [apart, 0.0, 3.0], [q, HEIGHT], 3.0),
        of_second: [PI * q * q * HEIGHT, surface(q, HEIGHT)],
        common: 7.0 * lens,
        inside: [0, 1].map(|i| 7.0 * 2.0 * halves[i] * [r, q][i] + lens),
        counts: [shared, common, shared, common],
        // Both lines where the walls cross end on a cap of each, and the seam
        // of the second goes through the top of the first.
        history: [
            [[3, 0, 0, 5, 1], [3, 4, 0, 5, 0], [2, 4, 0, 0, 0]],
            [[1, 0, 0, 5, 3], [0, 4, 0, 5, 3], [0, 5, 0, 0, 2]],
            [[3, 0, 0, 5, 1], [2, 5, 0, 5, 1], [1, 5, 0, 0, 1]],
            [[1, 0, 0, 5, 3], [1, 3, 0, 5, 2], [1, 4, 0, 0, 1]],
        ],
        cavity: [false; 2],
        cut: None,
    }
}

/// A thin drum along the first, through both its caps.
fn bore(at: &Place) -> Parts {
    Parts {
        second: along(at, [1.0, 0.0, -1.0], [1.0, 12.0], 4.0),
        of_second: [PI * 12.0, surface(1.0, 12.0)],
        common: PI * HEIGHT,
        inside: [TAU, TAU * HEIGHT],
        counts: TWO_RIM_COUNTS,
        history: BORE,
        cavity: [false; 2],
        cut: None,
    }
}

/// A thin drum along the first, from half way up out of its top.
fn boss(at: &Place) -> Parts {
    Parts {
        second: along(at, [1.0, 0.0, 5.0], [1.0, 8.0], 4.0),
        of_second: [PI * 8.0, surface(1.0, 8.0)],
        common: PI * 5.0,
        inside: [PI, 11.0 * PI],
        counts: ONE_RIM_COUNTS,
        history: ONE_RIM,
        cavity: [false; 2],
        cut: None,
    }
}

fn assert_scene(parts: fn(&Place) -> Parts, which: usize) {
    let at = place(which);
    at.scene(parts(&at)).assert_right_about("cylinders", ABOUT);
}

/// One operation in one order, for the fitted curves of large drums, which
/// take seconds to make. Each value is held to the one that is known, so the
/// identities of the values that are known hold for the results too.
fn assert_one(parts: fn(&Place) -> Parts, order: usize, operation: Operation) {
    let at = place(3);
    let mut rng = Rng::new(3 * order as u64 + operation as u64);
    let scene = at.scene(parts(&at));
    scene.assert_result(order, operation, "large", ABOUT, &mut rng);
}

macro_rules! scenes {
    ($($name:ident),+) => {$(
        mod $name {
            #[test]
            fn along_the_axes() {
                super::assert_scene(super::$name, 0);
            }
            #[test]
            fn turned_and_small() {
                super::assert_scene(super::$name, 1);
            }
            #[test]
            fn turned() {
                super::assert_scene(super::$name, 2);
            }
        }
    )+};
}

macro_rules! large {
    ($($module:ident: $name:ident),+) => {$(
        mod $module {
            use super::Operation::{Intersection, Subtraction, Union};
            #[test]
            fn union() {
                super::assert_one(super::$name, 0, Union);
            }
            #[test]
            fn union_in_the_other_order() {
                super::assert_one(super::$name, 1, Union);
            }
            #[test]
            fn intersection() {
                super::assert_one(super::$name, 0, Intersection);
            }
            #[test]
            fn intersection_in_the_other_order() {
                super::assert_one(super::$name, 1, Intersection);
            }
            #[test]
            fn subtraction() {
                super::assert_one(super::$name, 0, Subtraction);
            }
            #[test]
            fn subtraction_in_the_other_order() {
                super::assert_one(super::$name, 1, Subtraction);
            }
        }
    )+};
}

scenes!(
    off_the_axis,
    on_the_axis,
    slanted,
    into_the_side,
    half_way,
    lens,
    bore,
    boss
);

large!(
    large_off_the_axis: off_the_axis,
    large_on_the_axis: on_the_axis,
    large_slanted: slanted,
    large_into_the_side: into_the_side,
    large_half_way: half_way
);

#[test]
fn large_parallel_drums() {
    for parts in [lens, bore, boss] {
        assert_scene(parts, 3);
    }
}

#[test]
fn drums_apart_or_one_in_the_other() {
    let gone = [[0, 0, 0, 0, 4], [0, 0, 0, 0, 6], [0, 0, 0, 0, 6]];
    let all = [[4, 0, 0, 0, 0], [6, 0, 0, 0, 0], [6, 0, 0, 0, 0]];
    let one = [[2, 0, 0, 0, 2], [3, 0, 0, 0, 3], [3, 0, 0, 0, 3]];
    let small = surface(1.0, 4.0);
    for which in 0..4 {
        let at = place(which);
        let apart = Parts {
            second: along(&at, [9.0, 0.0, 2.0], [1.0, 4.0], 4.0),
            of_second: [PI * 4.0, small],
            common: 0.0,
            inside: [0.0, 0.0],
            counts: [both(DRUM, DRUM), NOTHING, DRUM, DRUM],
            history: [all, gone, one, one],
            cavity: [false; 2],
            cut: None,
        };
        at.scene(apart).assert_right_about("apart", ABOUT);
        let inside = Parts {
            second: along(&at, [1.0, 0.0, 2.0], [1.0, 4.0], 4.0),
            of_second: [PI * 4.0, small],
            common: PI * 4.0,
            inside: [0.0, small],
            counts: [DRUM, DRUM, both(DRUM, DRUM), NOTHING],
            // The third is the cavity, which gives no body.
            history: [one, one, all, gone],
            cavity: [true, false],
            cut: None,
        };
        at.scene(inside).assert_right_about("inside", ABOUT);
    }
}

/// Every operation in both orders on the first drum and `other` is refused with
/// an error that `expected` takes.
fn assert_refused(at: &Place, other: &Solid, what: &str, expected: impl Fn(&RunError) -> bool) {
    each_call(
        &first(&at.to, at.scale),
        other,
        |operation, swapped, found| {
            let what = format!("{what} {operation:?} {swapped}");
            match found {
                Err(error) => assert!(expected(&error), "{what}: {error:?}"),
                Ok(_) => panic!("{what}: a body"),
            }
        },
    );
}

fn fault(error: &RunError) -> Option<&BooleanFault> {
    match error {
        RunError::Refused(error) => Some(error.fault()),
        RunError::Failed { .. } => None,
    }
}

// The middle of a rim on a wall is as near to the whole of the rim, or nearly, so
// no one point of the rim is nearest to it.
#[test]
fn the_middle_of_each_rim_is_placed() {
    for which in 0..3 {
        let at = place(which);
        let other = across(&at, 0.0, [-6.0, 12.0]);
        for operation in OPERATIONS {
            let [one, two] = on_one_source([&first(&at.to, at.scale).body, &other.body], 0);
            let options = BooleanOptions::default().with_tolerance(tolerance());
            let result = run(operation, one, two, options).unwrap();
            let solid = locate_solid::Solid::new(result.body(), tolerance());
            let solid = solid.unwrap().unwrap();
            // On the wall of the first, then on that of the second.
            let [on_first, on_second] = [[RADIUS, 0.0, 5.0], [0.0, 0.0, 3.5]].map(|q| {
                let [x, y, z] = q.map(|c| c * at.scale);
                let to = at.to;
                let q = to.origin() + to.x_axis() * x + to.y_axis() * y + to.z_axis() * z;
                solid.locate(q).unwrap()
            });
            let on = |place| matches!(place, PointInSolid::OnFace(_));
            match operation {
                Operation::Union => {
                    assert_eq!(on_first, PointInSolid::Inside);
                    assert_eq!(on_second, PointInSolid::Inside);
                }
                Operation::Intersection => assert!(on(on_first) && on(on_second)),
                Operation::Subtraction => {
                    assert_eq!(on_first, PointInSolid::Outside);
                    assert!(on(on_second));
                }
            }
        }
    }
}

// Two cylinders of one radius that cross have branches that cross (P5-42).
#[test]
fn equal_radii_that_cross_are_refused() {
    for which in 0..4 {
        let at = place(which);
        let other = lying(
            &at.to,
            at.scale,
            ([-6.0, 0.0, 5.0], RIGHT, UP),
            [RADIUS, 12.0],
        );
        assert_refused(&at, &other, "equal", |error| {
            matches!(
                fault(error),
                Some(BooleanFault::SingularIntersection { .. })
            )
        });
    }
}

// Walls that touch where they cross, from inside and from outside (P5-41). The
// step that meets this has only the error of the intersection to give.
#[test]
fn crossing_walls_that_touch_are_refused() {
    for which in 0..4 {
        let at = place(which);
        for d in [1.5, 4.5] {
            let other = across(&at, d, [-6.0, 12.0]);
            assert_refused(&at, &other, "touch", |error| {
                let RunError::Failed { failure, .. } = error else {
                    return false;
                };
                matches!(
                    **failure,
                    Failure::NewArcs(NewArcError::UnsupportedPair {
                        error: IntersectError::SingularIntersection { .. },
                        ..
                    })
                )
            });
        }
    }
}

// Walls that cross and overlap from outside by hardly more than the tolerance:
// no step can tell the sliver from a touch (P5-41).
#[test]
fn crossing_walls_hardly_into_each_other_are_refused() {
    for to in near(1.0) {
        let at = Place { to, scale: 1.0 };
        let other = across(&at, 4.5 - 1.1 * T, [-6.0, 12.0]);
        assert_refused(&at, &other, "sliver", |error| {
            let RunError::Failed { failure, .. } = error else {
                return false;
            };
            matches!(
                **failure,
                Failure::Choose(ChooseError::OnOther { .. })
                    | Failure::NewArcs(NewArcError::UnsupportedPair {
                        error: IntersectError::SingularIntersection { .. },
                        ..
                    })
            )
        });
    }
}

// Parallel walls that touch along a line (P5-41).
#[test]
fn parallel_walls_that_touch_are_refused() {
    for which in 0..4 {
        let at = place(which);
        // Level drums touch where their rims do, and the narrow one leaves the
        // top of the wide one.
        for (apart, r, up) in [(5.0, 2.0, 0.0), (1.5, 1.5, 3.0)] {
            let other = along(&at, [apart, 0.0, up], [r, HEIGHT], 3.0);
            assert_refused(&at, &other, "tangent", |error| {
                matches!(fault(error), Some(BooleanFault::TangentContact { .. }))
            });
        }
    }
}

/// A drum of radius 2 and the height of the first, from 3 up and `apart` from
/// its axis, which only touches it: the union is refused, nothing is in both,
/// and each less the other is itself.
fn assert_only_touching(at: &Place, apart: f64, what: &str) {
    // Its seam is clear of the touch.
    let other = along(at, [apart, 0.0, 3.0], [2.0, HEIGHT], 1.0);
    let [own, its] = [RADIUS, 2.0].map(|r| PI * r * r * HEIGHT * at.scale.powi(3));
    each_call(
        &first(&at.to, at.scale),
        &other,
        |operation, swapped, found| {
            let what = format!("{what} {operation:?} {swapped}");
            match (operation, found) {
                (Operation::Union, Err(error)) => assert!(
                    matches!(fault(&error), Some(BooleanFault::NonManifoldResult { .. })),
                    "{what}: {error:?}"
                ),
                (Operation::Intersection, Ok(found)) => {
                    assert!(found.body().shells().is_empty(), "{what}");
                }
                (Operation::Subtraction, Ok(found)) => {
                    let want = if swapped { its } else { own };
                    let [volume, _] = measures(found.body(), 600.0 * at.scale.powi(3));
                    assert!((volume - want).abs() < 1e-6 * want, "{what}: {volume}");
                }
                (_, found) => panic!("{what}: {:?}", found.err()),
            }
        },
    );
}

#[test]
fn parallel_walls_that_touch_from_outside_are_answered() {
    for which in 0..4 {
        assert_only_touching(&place(which), 5.0, &format!("{which}"));
    }
}

/// The drum of the first's radius from `low`, its top cut at a lean through the
/// height `top`.
fn lean_topped(at: &Place, [low, top]: [f64; 2], seam: f64) -> Solid {
    let s = at.scale;
    let mut whole = along(at, [0.0, 0.0, low], [RADIUS, top - low + 2.0], seam);
    let height = at.to.origin() + at.to.z_axis() * (top * s);
    let plane = Frame::new(height, at.to.z_axis(), at.to.x_axis(), tolerance()).unwrap();
    whole.body = cut_at_a_lean(&whole.body, &plane, 0.25, Off::Above, 16.0 * s, tolerance());
    whole
}

#[test]
fn drums_whose_walls_overlap_are_joined() {
    // A drum on one cylinder with the first that reaches past it, and a short
    // one flush at its foot.
    for which in 0..4 {
        let at = place(which);
        let cube = at.scale * at.scale * at.scale;
        let square = at.scale * at.scale;
        let disc = PI * RADIUS * RADIUS;
        let side = 2.0 * PI * RADIUS;
        let solid = |height: f64| {
            let [volume, area] = [disc * height * cube, (side * height + 2.0 * disc) * square];
            Some([volume, area])
        };
        for (other, want) in [
            (
                along(&at, [0.0, 0.0, 3.0], [RADIUS, HEIGHT], 4.0),
                [solid(13.0), solid(7.0), solid(3.0), solid(3.0)],
            ),
            (
                along(&at, [0.0; 3], [RADIUS, 4.0], 4.0),
                [solid(10.0), solid(4.0), solid(6.0), None],
            ),
        ] {
            each_call(
                &first(&at.to, at.scale),
                &other,
                |operation, swapped, found| {
                    let what = format!("{which} {operation:?} {swapped}");
                    let result = found.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    let body = result.body();
                    let call = match operation {
                        Operation::Union => 0,
                        Operation::Intersection => 1,
                        Operation::Subtraction => 2 + usize::from(swapped),
                    };
                    let Some(want) = want[call] else {
                        assert!(body.shells().is_empty(), "{what}");
                        return;
                    };
                    let found = measures(body, 600.0 * cube);
                    for (found, want) in found.into_iter().zip(want) {
                        assert!((found - want).abs() < 1e-6 * want, "{what}: {found} {want}");
                    }
                },
            );
        }
    }
}

// Faces on one cylinder are still refused where a rim that is an ellipse lies in
// the wall that both have (P5-39).
#[test]
fn drums_with_faces_on_one_surface_are_refused() {
    for which in 0..4 {
        let at = place(which);
        // One wall, and a short drum flush at the foot with its whole rim, each
        // with its top cut at a lean inside the other's wall.
        let others = [
            lean_topped(&at, [3.0, 6.0], 4.0),
            lean_topped(&at, [0.0, 2.0], 4.0),
        ];
        for other in &others {
            assert_refused(&at, other, "flush", |error| {
                matches!(fault(error), Some(BooleanFault::EdgeOnFace { .. }))
            });
        }
    }
}

#[test]
fn an_equal_boss_on_the_top_of_a_drum_is_joined() {
    for which in 0..4 {
        let at = place(which);
        let drum = first(&at.to, at.scale);
        let boss = along(&at, [0.0, 0.0, HEIGHT], [RADIUS, 4.0], 4.0);
        each_call(&drum, &boss, |operation, swapped, found| {
            let what = format!("{which} {operation:?} {swapped}");
            let found = found.unwrap_or_else(|error| panic!("{what}: {error:?}"));
            // Of a drum of radius 3, so high.
            let of = |h: f64| [9.0 * PI * h, (18.0 + 6.0 * h) * PI];
            let want = match (operation, swapped) {
                (Operation::Union, _) => of(HEIGHT + 4.0),
                (Operation::Intersection, _) => [0.0; 2],
                (_, false) => of(HEIGHT),
                (_, true) => of(4.0),
            };
            if operation == Operation::Intersection {
                assert!(found.body().shells().is_empty(), "{what}");
                return;
            }
            let units = [at.scale.powi(3), at.scale.powi(2)];
            let measured = measures(found.body(), 600.0 * units[0]);
            for ((found, want), unit) in measured.into_iter().zip(want).zip(units) {
                let want = want * unit;
                assert!(
                    (found - want).abs() < 1e-6 * want.max(1.0),
                    "{what}: {found} not {want}"
                );
            }
        });
    }
}

#[test]
fn a_narrow_boss_on_the_top_of_a_drum_is_joined() {
    for which in 0..4 {
        let at = place(which);
        let drum = first(&at.to, at.scale);
        let boss = along(&at, [0.0, 0.0, HEIGHT], [1.0, 4.0], 4.0);
        each_call(&drum, &boss, |operation, swapped, found| {
            let what = format!("{which} {operation:?} {swapped}");
            let found = found.unwrap_or_else(|error| panic!("{what}: {error:?}"));
            let [own, other] = [PI * RADIUS * RADIUS * HEIGHT, PI * 4.0];
            let want = match (operation, swapped) {
                (Operation::Union, _) => own + other,
                (Operation::Intersection, _) => 0.0,
                (_, false) => own,
                (_, true) => other,
            };
            let [volume, _] = measures(found.body(), 600.0 * at.scale.powi(3));
            let want = want * at.scale.powi(3);
            assert!(
                (volume - want).abs() < 1e-6 * want.max(1.0),
                "{what}: {volume}"
            );
        });
    }
}

// Parallel walls a gap apart, or that much into each other, from outside and from
// inside. Strictly under the tolerance they touch. Over it the result is right,
// but for walls that overlap from outside by hardly more, where a vertex of one
// is in the guard band. At exactly the tolerance the last bit of a sine decides
// between the two, and which step stops, so there any error will do and only a
// body has to be right.
#[test]
fn parallel_walls_near_each_other_touch_under_the_tolerance() {
    for to in near(1.0) {
        let at = Place { to, scale: 1.0 };
        for (apart, r) in [(5.0, 2.0), (1.5, 1.5)] {
            let outside = apart > RADIUS;
            // Level drums where they are outside each other: their rims touch.
            let up = if outside { 0.0 } else { 3.0 };
            for gap in [0.0, 0.5, -0.5, 63.0 / 64.0, -63.0 / 64.0] {
                if outside {
                    assert_only_touching(&at, apart + gap * T, &format!("{gap}"));
                }
                let other = along(&at, [apart + gap * T, 0.0, up], [r, HEIGHT], 3.0);
                assert_refused(&at, &other, &format!("{gap}"), |error| {
                    matches!(fault(error), Some(BooleanFault::TangentContact { .. }))
                });
            }
            // Level again outside each other: the last bit can make this a
            // touch, which `drums_outside_each_other_by_exactly_the_tolerance`
            // has at the other heights.
            for gap in [1.0, -1.0] {
                assert_near(&at, apart + gap * T, r, up, |_| true);
            }
            let over = [65.0 / 64.0, 2.0, 99.0, 100.0, 101.0];
            for gap in over.into_iter().flat_map(|gap| [gap, -gap]) {
                if outside && gap == -65.0 / 64.0 {
                    let other = along(&at, [apart + gap * T, 0.0, 3.0], [r, HEIGHT], 3.0);
                    assert_refused(&at, &other, "guard band", |error| {
                        matches!(fault(error), Some(BooleanFault::GuardBandViolation { .. }))
                    });
                } else {
                    assert_near(&at, apart + gap * T, r, 3.0, |_| false);
                }
            }
        }
    }
}

// At exactly the tolerance the drums are taken as touching, or as apart or
// crossing, as the last bit of the sine of a placement falls: any error will
// do, and a body has to be that of one of the two.
#[test]
fn drums_outside_each_other_by_exactly_the_tolerance_give_a_right_body() {
    for to in near(1.0) {
        let at = Place { to, scale: 1.0 };
        for gap in [1.0, -1.0] {
            let apart = 5.0 + gap * T;
            let other = along(&at, [apart, 0.0, 3.0], [2.0, HEIGHT], 3.0);
            let [own, its] = [RADIUS, 2.0].map(|r| PI * r * r * HEIGHT);
            let half =
                |r: f64, q: f64| ((apart * apart + r * r - q * q) / (2.0 * apart * r)).acos();
            let piece = |r: f64, half: f64| r * r * (half - half.sin() * half.cos());
            let lens = if gap < 0.0 {
                7.0 * (piece(RADIUS, half(RADIUS, 2.0)) + piece(2.0, half(2.0, RADIUS)))
            } else {
                0.0
            };
            each_call(&first(&at.to, 1.0), &other, |operation, swapped, found| {
                let Ok(found) = found else {
                    return;
                };
                let of = |common: f64| match (operation, swapped) {
                    (Operation::Union, _) => own + its - common,
                    (Operation::Intersection, _) => common,
                    (_, false) => own - common,
                    (_, true) => its - common,
                };
                let body = found.body();
                let volume = if body.faces().is_empty() {
                    0.0
                } else {
                    measures(body, 500.0)[0]
                };
                let right = [of(0.0), of(lens)];
                assert!(
                    right.iter().any(|want| (volume - want).abs() < 1e-6),
                    "{gap} {operation:?} {swapped}: {volume}, not one of {right:?}"
                );
            });
        }
    }
}

/// A drum of radius `r` and height 10 from `up`, `apart` from the axis of the
/// first: all operations in both orders have the volume of the lens form, or an
/// error that `refused` takes.
fn assert_near(at: &Place, apart: f64, r: f64, up: f64, refused: impl Fn(&RunError) -> bool) {
    let other = along(at, [apart, 0.0, up], [r, HEIGHT], 3.0);
    // What the two discs share: all of the smaller, the lens, or nothing.
    let disc = if apart + r <= RADIUS {
        PI * r * r
    } else if apart >= RADIUS + r {
        0.0
    } else {
        let half = |r: f64, q: f64| ((apart * apart + r * r - q * q) / (2.0 * apart * r)).acos();
        let piece = |r: f64, half: f64| r * r * (half - half.sin() * half.cos());
        piece(RADIUS, half(RADIUS, r)) + piece(r, half(r, RADIUS))
    };
    let [first_one, second] = [RADIUS, r].map(|r| PI * r * r * HEIGHT);
    let common = (HEIGHT - up) * disc;
    each_call(&first(&at.to, 1.0), &other, |operation, swapped, found| {
        let what = format!("{apart} {operation:?} {swapped}");
        let result = match found {
            Ok(result) => result,
            Err(error) => return assert!(refused(&error), "{what}: {error:?}"),
        };
        let want = match (operation, swapped) {
            (Operation::Union, _) => first_one + second - common,
            (Operation::Intersection, _) => common,
            (_, false) => first_one - common,
            (_, true) => second - common,
        };
        let body = result.body();
        let volume = if body.faces().is_empty() {
            0.0
        } else {
            measures(body, 500.0)[0]
        };
        assert!((volume - want).abs() < 1e-6, "{what}: {volume} not {want}");
    });
}
