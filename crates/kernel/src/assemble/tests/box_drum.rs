//! A box and a drum, from two operands to a checked result, through `run`
//! (docs/plan.md P5-33).
//!
//! Volumes, areas, counts and the history of each result are worked out by
//! hand.

use super::drums::through;
use super::end_to_end::{round_trip, round_trip_at};
use super::history::{Tally, assert_entries, tally};
use super::*;
use crate::boolean::run::{RunError, run};
use crate::{BooleanFault, BooleanOptions, BooleanResult, Inventory};
use std::f64::consts::TAU;

/// The history of the four results, in the order of [`Known::counts`]: of the
/// vertices, the edges and the faces.
pub(super) type History = [[Tally; 3]; 4];

/// How many points each result is asked about.
const POINTS: usize = 12;

/// Where the middle of the cube of 8 is, in the units of the scene.
const MIDDLE: [f64; 3] = [4.0, 4.0, 4.0];

pub(super) struct Scene {
    pub(super) known: Known,
    pub(super) history: History,
    pub(super) to: Frame,
    pub(super) scale: f64,
    /// Whether the round trip also compares volume and area by the independent
    /// measure of P5-9, which is slow.
    pub(super) measured: bool,
    /// How far the volume and the area may be off for a fitted p-curve, in the
    /// units of the model. Nothing where every p-curve is exact.
    pub(super) fit: [f64; 2],
}

pub(super) const EXACT: [f64; 2] = [0.0; 2];

/// A fitted p-curve is within the tolerance of its edge: over the area of the
/// face the edge bounds, for a volume, and along the edge, for an area.
pub(super) fn fit_off(cut_face: f64, cut_length: f64) -> [f64; 2] {
    [T * cut_face, T * cut_length]
}

/// What of the size of a model is nothing, in a volume or area that is the
/// same by hand or by another result.
pub(super) const ROUNDING: f64 = 1e-9;

impl Scene {
    /// All three operations in both orders, each as [`Scene::assert_result`]
    /// has it, then the identities. Points are asked about in the cube of half
    /// width 8 about the middle of the box.
    fn assert_right(&self, what: &str) {
        self.assert_right_about(what, (MIDDLE, 8.0));
    }

    /// As [`Scene::assert_right`], with points asked about in the cube of half
    /// width `about.1` about `about.0`, in the units of the scene.
    pub(super) fn assert_right_about(&self, what: &str, about: ([f64; 3], f64)) {
        let mut rng = Rng::new(what.len() as u64);
        let found = [0, 1].map(|order| {
            OPERATIONS.map(|operation| self.assert_result(order, operation, what, about, &mut rng))
        });
        self.assert_identities(found, what);
    }

    /// One operation in one order: the counts, volume, area, history and points
    /// that are known, and the same after it is saved and loaded. The volume and
    /// area, or nothing where the result would have a cavity.
    pub(super) fn assert_result(
        &self,
        order: usize,
        operation: Operation,
        what: &str,
        (about, reach): ([f64; 3], f64),
        rng: &mut Rng,
    ) -> Option<[f64; 2]> {
        let known = &self.known;
        let [a, b] = &known.solids;
        let solids = if order == 0 { [a, b] } else { [b, a] };
        let [[in_first, out_first], [in_second, out_second]] = known.areas;
        let [first, second] = known.volumes;
        let size = first + second;
        let all = in_first + out_first + in_second + out_second;
        let [x, y, z] = about.map(|x| x * self.scale);
        let middle =
            self.to.origin() + self.to.x_axis() * x + self.to.y_axis() * y + self.to.z_axis() * z;
        let reach = reach * self.scale;
        let what = format!("{what} {order} {operation:?}");
        let (slot, volume, area, cavity) = match (operation, order) {
            (Operation::Union, _) => (0, size - known.common, out_first + out_second, false),
            (Operation::Intersection, _) => (1, known.common, in_first + in_second, false),
            (_, 0) => {
                let area = out_first + in_second;
                (2, first - known.common, area, known.cavity[0])
            }
            (_, _) => {
                let area = out_second + in_first;
                (3, second - known.common, area, known.cavity[1])
            }
        };
        let operands = || on_one_source(solids.map(|s| &s.body), 0);
        let [one, other] = operands();
        let options = BooleanOptions::default().with_tolerance(tolerance());
        let result = match run(operation, one, other, options) {
            Ok(result) => result,
            Err(RunError::Refused(error)) if cavity => {
                assert_eq!(*error.fault(), BooleanFault::VoidResult {}, "{what}");
                return None;
            }
            Err(error) => panic!("{what}: {error:?}"),
        };
        assert!(!cavity, "{what}: a cavity gave a body");
        let body = result.body();
        assert_eq!(counts(body), known.counts[slot], "{what}");
        let measured = measures(body, size);
        let near = |a: f64, b: f64, off: f64| (a - b).abs() <= off;
        let [volume_off, area_off] = self.off(size, all);
        assert!(
            near(measured[0], volume, volume_off),
            "{what}: {measured:?} not {volume}"
        );
        assert!(
            near(measured[1], area, area_off),
            "{what}: {measured:?} not {area}"
        );

        let before = operands();
        let inventories = before.each_ref().map(Inventory::of);
        let report = result.report();
        let checked = report.check(&inventories, &Inventory::of(body), 0);
        assert_eq!(checked, Ok(()), "{what}");
        assert_entries(&before, body, report);
        assert_eq!(tally(report), self.history[slot], "{what}: history");

        let shapes = solids.map(|s| &s.shape);
        let solid = locate_solid::Solid::new(body, tolerance()).unwrap();
        let mut asked = 0;
        while asked < POINTS {
            let mut off = || (2.0 * rng.unit() - 1.0) * reach;
            let at = middle + Vector3::new(off(), off(), off());
            asked += usize::from(assert_point(solid.as_ref(), operation, shapes, at));
        }

        let loaded = round_trip(body, self.measured);
        assert_eq!(counts(&loaded), known.counts[slot], "{what}: loaded");
        let again = measures(&loaded, size);
        assert!((again[0] - measured[0]).abs() <= ROUNDING * size, "{what}");
        assert!((again[1] - measured[1]).abs() <= ROUNDING * all, "{what}");
        Some(measured)
    }

    /// How far a volume and an area may be from what they should be.
    fn off(&self, size: f64, all: f64) -> [f64; 2] {
        let off = self.known.off;
        [off * size + self.fit[0], off * all + self.fit[1]]
    }

    /// Union and intersection add up to the two solids. A difference has the
    /// volume of its first solid less the intersection, and the two have the
    /// area of the two solids.
    fn assert_identities(&self, found: [[Option<[f64; 2]>; 3]; 2], what: &str) {
        let known = &self.known;
        let [[in_first, out_first], [in_second, out_second]] = known.areas;
        let size = known.volumes[0] + known.volumes[1];
        let all = in_first + out_first + in_second + out_second;
        // Each of the two measures may be off.
        let [volume_off, area_off] = self.off(size, all).map(|off| 2.0 * off);
        let near = |a: f64, b: f64, off: f64| assert!((a - b).abs() <= off, "{what}: {a} {b}");
        for (order, [union, common, less]) in found.into_iter().enumerate() {
            let (union, common) = (union.unwrap(), common.unwrap());
            near(union[0] + common[0], size, volume_off);
            near(union[1] + common[1], all, area_off);
            if let Some(less) = less {
                near(less[0], known.volumes[order] - common[0], volume_off);
            }
        }
        if let [Some(one), Some(other)] = [found[0][2], found[1][2]] {
            near(one[1] + other[1], all, area_off);
        }
    }
}

/// Places, each with a scale and an angle for a seam: along the axes of the
/// model, and turned and moved at three sizes.
fn places() -> impl Iterator<Item = (Frame, f64, f64)> {
    let chosen = [
        (0, 1.0, 1.0),
        (1, 0.125, 0.0),
        (2, 1.0, 4.0),
        (1, 1000.0, 1.0),
    ];
    chosen
        .into_iter()
        .map(|(place, scale, seam)| (near(scale)[place], scale, seam))
}

fn scaled(scale: f64) -> impl Fn([f64; 3]) -> [f64; 3] {
    move |at| at.map(|x| x * scale)
}

const THROUGH: History = [
    [[10, 0, 0, 2, 0], [14, 2, 0, 2, 0], [6, 4, 0, 0, 0]],
    [[0, 0, 0, 2, 10], [0, 1, 0, 2, 14], [0, 3, 0, 0, 6]],
    [[8, 0, 0, 2, 2], [12, 1, 0, 2, 2], [4, 3, 0, 0, 2]],
    [[2, 0, 0, 2, 8], [2, 2, 0, 2, 12], [2, 4, 0, 0, 4]],
];

/// One that goes into a face with one closed edge: the union first, then what
/// is in both, and what is in one only.
const ONE_RIM: [[Tally; 3]; 3] = [
    [[9, 0, 0, 1, 1], [13, 1, 0, 1, 1], [6, 2, 0, 0, 1]],
    [[1, 0, 0, 1, 9], [1, 1, 0, 1, 13], [1, 2, 0, 0, 6]],
    [[1, 0, 0, 1, 9], [1, 1, 0, 1, 13], [1, 2, 0, 0, 6]],
];

#[test]
fn a_through_hole() {
    for (to, scale, seam) in places() {
        let scene = Scene {
            known: through(&to, scale, seam),
            history: THROUGH,
            measured: to == world(),
            fit: EXACT,
            to,
            scale,
        };
        scene.assert_right("through");
    }
}

// A drum that leans by an angle whose cosine is 0.96 goes in by one face of
// the cube and out by the opposite one, along two ellipses.
#[test]
fn a_through_hole_at_a_slant() {
    for (to, scale, seam) in places() {
        let s = scaled(scale);
        let axis = [0.28, 0.0, 0.96];
        let along = |t: f64| [0, 1, 2].map(|k| MIDDLE[k] + t * axis[k]);
        let (sin, cos) = f64::sin_cos(seam);
        let x = [0.96 * cos, sin, -0.28 * cos];
        let place = frame(&to, s(along(-8.0)), axis, x);
        let (radius, height) = (2.0 * scale, 16.0 * scale);
        let drum = Solid {
            body: cylinder(radius, height, &place, tolerance()).unwrap().body,
            shape: Primitive::cylinder(radius, height, &place, tolerance()).unwrap(),
        };
        let (area, volume) = (PI * scale.powi(2), PI * scale.powi(3));
        let inside = 4.0 * 8.0 / 0.96;
        let ends = 8.0 / 0.96;
        let scene = Scene {
            known: Known {
                solids: [boxed(&to, s([0.0; 3]), s([8.0; 3])), drum],
                volumes: [512.0 * scale.powi(3), 64.0 * volume],
                common: inside * volume,
                areas: [
                    [ends * area, 384.0 * scale.powi(2) - ends * area],
                    [inside * area, (72.0 - inside) * area],
                ],
                counts: [
                    [12, 18, 10, 12, 1, 0],
                    DRUM,
                    [10, 15, 7, 9, 1, 1],
                    both(DRUM, DRUM),
                ],
                cavity: [false; 2],
                off: ROUNDING,
            },
            history: THROUGH,
            measured: false,
            // Two ellipses, whose longer half axis is the radius over 0.96.
            fit: fit_off(ends * area, 2.0 * TAU * 2.0 / 0.96 * scale),
            to,
            scale,
        };
        scene.assert_right("slant");
    }
}

// From the middle of the cube up out of its top: a boss on the union, a blind
// hole in the cube less the drum.
#[test]
fn a_boss_and_a_blind_hole() {
    for (to, scale, seam) in places() {
        let s = scaled(scale);
        let (area, volume) = (PI * scale.powi(2), PI * scale.powi(3));
        let post = [10, 15, 8, 9, 1, 0];
        let [union, common, one] = ONE_RIM;
        let scene = Scene {
            known: Known {
                solids: [
                    boxed(&to, s([0.0; 3]), s([8.0; 3])),
                    drum(&to, s([4.0, 4.0, 4.0]), [2.0 * scale, 8.0 * scale], seam),
                ],
                volumes: [512.0 * scale.powi(3), 32.0 * volume],
                common: 16.0 * volume,
                areas: [
                    [4.0 * area, 384.0 * scale.powi(2) - 4.0 * area],
                    [20.0 * area, 20.0 * area],
                ],
                counts: [post, DRUM, post, DRUM],
                cavity: [false; 2],
                off: 1e-9,
            },
            // The cube less the drum keeps what the union does of the cube,
            // and the drum less the cube what the union does of the drum.
            history: [union, common, union, one],
            measured: to == world(),
            fit: EXACT,
            to,
            scale,
        };
        scene.assert_right("boss");
    }
}

/// The normal of a plane that leans.
const LEAN: [f64; 3] = [0.28, 0.0, 0.96];

#[test]
fn a_drum_cut_across_at_a_slant() {
    for (to, scale, seam) in places() {
        let s = scaled(scale);
        let place = frame(&to, s([0.0, 0.0, 3.0]), LEAN, [0.96, 0.0, -0.28]);
        let (area, volume) = (PI * scale.powi(2), PI * scale.powi(3));
        let cut = 4.0 * area / 0.96;
        let [union, common, one] = ONE_RIM;
        let scene = Scene {
            known: Known {
                solids: [
                    drum(&to, [0.0; 3], [2.0 * scale, 8.0 * scale], seam),
                    boxed(&place, s([-9.0, -9.0, 0.0]), s([9.0, 9.0, 12.0])),
                ],
                volumes: [32.0 * volume, 3888.0 * scale.powi(3)],
                common: 20.0 * volume,
                areas: [
                    [24.0 * area, 16.0 * area],
                    [cut, 1512.0 * scale.powi(2) - cut],
                ],
                counts: [[10, 15, 8, 9, 1, 0], DRUM, DRUM, [10, 15, 8, 9, 1, 0]],
                cavity: [false; 2],
                off: ROUNDING,
            },
            history: [union, common, one, union],
            measured: false,
            fit: fit_off(cut, TAU * 2.0 / 0.96 * scale),
            to,
            scale,
        };
        scene.assert_right("lean");
    }
}

// The plane z = c + 7x/24 passes over the top of the drum where x = 1: it cuts
// the wall along part of an ellipse and the top cap along a chord.
#[test]
fn a_drum_cut_at_a_slant_through_its_top() {
    for (to, scale, _) in places() {
        let s = scaled(scale);
        let (r, h, a): (f64, f64, f64) = (2.0, 8.0, 1.0);
        let slope = 7.0 / 24.0;
        let c = h - slope * a;
        let chord = (r * r - a * a).sqrt();
        let turn = (a / r).acos();
        // Of the disc, the part past the chord.
        let segment = r * r * turn - a * chord;
        let over = slope * (2.0 / 3.0 * chord.powi(3) - a * segment);
        let under = PI * r * r * c - over;
        let wall = r * (TAU * c - 2.0 * turn * (c - h) - 2.0 * slope * chord);
        let held = PI * r * r - segment;
        let slant = held * slope.hypot(1.0);
        let area = |x: f64| x * scale.powi(2);
        let place = frame(&to, s([0.0, 0.0, c]), [-0.28, 0.0, 0.96], [0.96, 0.0, 0.28]);
        let cut = [4, 6, 4, 4, 1, 0];
        let dented = [12, 18, 9, 10, 1, 0];
        let scene = Scene {
            known: Known {
                solids: [
                    drum(&to, [0.0; 3], [r * scale, h * scale], PI),
                    boxed(&place, s([-9.0, -9.0, 0.0]), s([9.0, 9.0, 12.0])),
                ],
                volumes: [PI * r * r * h, 3888.0].map(|v| v * scale.powi(3)),
                common: (PI * r * r * h - under) * scale.powi(3),
                areas: [
                    [
                        area(TAU * r * h - wall + held),
                        area(wall + PI * r * r + segment),
                    ],
                    [area(slant), area(1512.0 - slant)],
                ],
                counts: [dented, cut, cut, dented],
                cavity: [false; 2],
                off: ROUNDING,
            },
            history: [
                [[9, 0, 0, 3, 1], [13, 2, 0, 3, 0], [6, 3, 0, 0, 0]],
                [[1, 0, 0, 3, 9], [0, 3, 0, 3, 13], [0, 4, 0, 0, 6]],
                [[1, 0, 0, 3, 9], [1, 2, 0, 3, 12], [1, 3, 0, 0, 5]],
                [[9, 0, 0, 3, 1], [12, 3, 0, 3, 1], [5, 4, 0, 0, 1]],
            ],
            measured: false,
            // The part of the ellipse over what of the disc the plane holds.
            fit: fit_off(
                area(slant),
                r * (TAU - 2.0 * turn) * slope.hypot(1.0) * scale,
            ),
            to,
            scale,
        };
        scene.assert_right("wedge");
    }
}

// The axis is in a side face of the cube, and the seam out of the cube, so
// the drum less the cube leaves half a round slot.
#[test]
fn a_drum_across_a_side_face() {
    for (to, scale, _) in places() {
        let s = scaled(scale);
        let (area, volume) = (PI * scale.powi(2), PI * scale.powi(3));
        let flat = 32.0 * scale.powi(2);
        let scene = Scene {
            known: Known {
                solids: [
                    boxed(&to, s([0.0; 3]), s([8.0; 3])),
                    drum(&to, s([0.0, 4.0, -2.0]), [2.0 * scale, 12.0 * scale], PI),
                ],
                volumes: [512.0 * scale.powi(3), 48.0 * volume],
                common: 16.0 * volume,
                areas: [
                    [flat + 4.0 * area, 384.0 * scale.powi(2) - flat - 4.0 * area],
                    [16.0 * area, 40.0 * area],
                ],
                counts: [
                    [14, 21, 10, 11, 1, 0],
                    [4, 6, 4, 4, 1, 0],
                    [12, 18, 8, 8, 1, 0],
                    [6, 9, 6, 7, 1, 0],
                ],
                cavity: [false; 2],
                off: 1e-9,
            },
            history: [
                [[10, 0, 0, 4, 0], [13, 4, 0, 4, 0], [5, 5, 0, 0, 0]],
                [[0, 0, 0, 4, 10], [0, 2, 0, 4, 13], [0, 4, 0, 0, 5]],
                [[8, 0, 0, 4, 2], [10, 4, 0, 4, 3], [3, 5, 0, 0, 2]],
                [[2, 0, 0, 4, 8], [3, 2, 0, 4, 10], [2, 4, 0, 0, 3]],
            ],
            measured: to == world(),
            fit: EXACT,
            to,
            scale,
        };
        scene.assert_right("slot");
    }
}

#[test]
fn a_drum_apart_from_a_box_or_wholly_in_it() {
    for (to, scale, seam) in places() {
        let s = scaled(scale);
        let (area, volume) = (PI * scale.powi(2), PI * scale.powi(3));
        let cube = || boxed(&to, s([0.0; 3]), s([8.0; 3]));
        let (whole, sides) = (512.0 * scale.powi(3), 384.0 * scale.powi(2));
        let gone = [[0, 0, 0, 0, 10], [0, 0, 0, 0, 15], [0, 0, 0, 0, 9]];
        let cube_only = [[8, 0, 0, 0, 2], [12, 0, 0, 0, 3], [6, 0, 0, 0, 3]];
        let drum_only = [[2, 0, 0, 0, 8], [3, 0, 0, 0, 12], [3, 0, 0, 0, 6]];
        let all = [[10, 0, 0, 0, 0], [15, 0, 0, 0, 0], [9, 0, 0, 0, 0]];

        let at = [12.0, 0.0, 0.5];
        let scene = Scene {
            known: Known {
                solids: [cube(), drum(&to, s(at), [2.0 * scale, 8.0 * scale], seam)],
                volumes: [whole, 32.0 * volume],
                common: 0.0,
                areas: [[0.0, sides], [0.0, 40.0 * area]],
                counts: [both(BOX, DRUM), NOTHING, BOX, DRUM],
                cavity: [false; 2],
                off: 1e-9,
            },
            history: [all, gone, cube_only, drum_only],
            measured: false,
            fit: EXACT,
            to,
            scale,
        };
        scene.assert_right("apart");

        let scene = Scene {
            known: Known {
                solids: [
                    cube(),
                    drum(&to, s([4.0, 4.0, 1.0]), [2.0 * scale, 6.0 * scale], seam),
                ],
                volumes: [whole, 24.0 * volume],
                common: 24.0 * volume,
                areas: [[0.0, sides], [32.0 * area, 0.0]],
                counts: [BOX, DRUM, both(BOX, DRUM), NOTHING],
                cavity: [true, false],
                off: 1e-9,
            },
            // The third is the cavity, which gives no body.
            history: [cube_only, drum_only, all, gone],
            measured: false,
            fit: EXACT,
            to,
            scale,
        };
        scene.assert_right("inside");
    }
}

/// Each operation in both orders on a cube of 8 and `other`.
pub(super) fn each_call(
    cube: &Solid,
    other: &Solid,
    mut check: impl FnMut(Operation, bool, Result<BooleanResult, RunError>),
) {
    for operation in OPERATIONS {
        for swapped in [false, true] {
            let mut solids = [&cube.body, &other.body];
            if swapped {
                solids.reverse();
            }
            let [one, two] = on_one_source(solids, 0);
            let options = BooleanOptions::default().with_tolerance(tolerance());
            check(operation, swapped, run(operation, one, two, options));
        }
    }
}

// A hole whose wall comes near a side face: strictly closer than the tolerance,
// from either side, it touches. At the tolerance and over, it is told apart,
// inside the face or through it. Turned and moved, the gap of exactly the
// tolerance is left out: the last bit of the placement decides it.
#[test]
fn a_wall_near_a_side_face_touches_it_under_the_tolerance() {
    for to in near(1.0) {
        let cube = boxed(&to, [0.0; 3], [8.0; 3]);
        for gap in [0.0, 0.5, -0.5, 63.0 / 64.0, -63.0 / 64.0] {
            let other = drum(&to, [2.0 + gap * T, 4.0, -2.0], [2.0, 12.0], PI);
            each_call(&cube, &other, |operation, swapped, found| {
                let what = format!("{gap} {operation:?} {swapped}");
                let Err(RunError::Refused(error)) = found else {
                    panic!("{what}: {found:?}", found = found.map(|_| ()));
                };
                let touches = matches!(error.fault(), BooleanFault::TangentContact { .. });
                assert!(touches, "{what}: {error:?}");
            });
        }
        let over = [1.0, 65.0 / 64.0, 2.0, 99.0, 100.0, 101.0];
        let gaps = over.into_iter().filter(|&gap| to == world() || gap > 1.0);
        for gap in gaps.flat_map(|gap| [gap, -gap]) {
            let other = drum(&to, [2.0 + gap * T, 4.0, -2.0], [2.0, 12.0], PI);
            // Of the disc of radius 2, the part past the face.
            let from = 2.0 + (gap * T).min(0.0);
            let past = 4.0 * (from / 2.0).acos() - from * (4.0 - from * from).sqrt();
            let common = 8.0 * (4.0 * PI - past);
            each_call(&cube, &other, |operation, swapped, found| {
                let what = format!("{gap} {operation:?} {swapped}");
                let result = found.unwrap_or_else(|error| panic!("{what}: {error:?}"));
                let want = match (operation, swapped) {
                    (Operation::Union, _) => 512.0 + 48.0 * PI - common,
                    (Operation::Intersection, _) => common,
                    (_, false) => 512.0 - common,
                    (_, true) => 48.0 * PI - common,
                };
                let [volume, _] = measures(result.body(), 600.0);
                assert!((volume - want).abs() < 1e-6, "{what}: {volume} not {want}");
            });
        }
    }
}

// The rim of the drum is in a face of the box only by the tolerance that it
// stores, which no step takes: a typed refusal, never a body. Flush drums
// without one are answered in `drums_on_planes`.
#[test]
fn a_drum_flush_with_a_box_is_refused() {
    let cube = boxed(&world(), [0.0; 3], [8.0; 3]);
    let places = [
        // A boss over the top face, and a hole nearly as deep as the box.
        ([4.0, 4.0, 8.0 + 2.0 * T], 4.0),
        ([4.0, 4.0, 2.0 * T], 8.0 - 4.0 * T),
        // A blind hole that starts under the top face.
        ([4.0, 4.0, 4.0], 4.0 - 2.0 * T),
    ];
    for (at, height) in places {
        let mut other = drum(&world(), at, [2.0, height], 1.0);
        other.body = stored(&other.body, 3.0 * T);
        each_call(&cube, &other, |operation, swapped, found| {
            let what = format!("{at:?} {operation:?} {swapped}");
            let Err(RunError::Refused(error)) = found else {
                panic!("{what}: {found:?}", found = found.map(|_| ()));
            };
            let on = matches!(error.fault(), BooleanFault::EdgeOnFace { .. });
            assert!(on, "{what}: {error:?}");
        });
    }
}

// The wall of a drum that touches two faces from inside.
#[test]
fn a_drum_that_touches_two_faces_is_refused() {
    let cube = boxed(&world(), [0.0; 3], [8.0; 3]);
    let other = drum(&world(), [2.0, 2.0, -2.0], [2.0, 12.0], 1.0);
    each_call(&cube, &other, |operation, swapped, found| {
        let what = format!("{operation:?} {swapped}");
        let Err(RunError::Refused(error)) = found else {
            panic!("{what}: {found:?}", found = found.map(|_| ()));
        };
        let touches = matches!(error.fault(), BooleanFault::TangentContact { .. });
        assert!(touches, "{what}: {error:?}");
    });
}

// At the tolerance a caller gets by default, with the fitted p-curves of both
// slanted cuts: a drum that leans through the cube, and one whose top is cut
// off by the plane z = 185/24 + 7x/24, through a chord at x = 1.
#[test]
fn slanted_cuts_are_right_at_the_default_tolerance() {
    let cube = boxed(&world(), [0.0; 3], [8.0; 3]);
    let axis = [0.28, 0.0, 0.96];
    let origin = [4.0 - 8.0 * axis[0], 4.0, 4.0 - 8.0 * axis[2]];
    let place = frame(&world(), origin, axis, [0.96, 0.0, -0.28]);
    let leaning = cylinder(2.0, 16.0, &place, tolerance()).unwrap().body;
    let slant = 32.0 * PI / 0.96;

    let upright = drum(&world(), [0.0; 3], [2.0, 8.0], PI);
    let top = [0.0, 0.0, 8.0 - 7.0 / 24.0];
    let place = frame(&world(), top, [-0.28, 0.0, 0.96], [0.96, 0.0, 0.28]);
    let wedge = boxed(&place, [-9.0, -9.0, 0.0], [9.0, 9.0, 12.0]);
    // Of the disc, the part past the chord, and what of the drum is there over
    // the plane.
    let segment = 4.0 * (0.5_f64).acos() - 3.0_f64.sqrt();
    let over = 7.0 / 24.0 * (2.0 / 3.0 * 3.0_f64.powf(1.5) - segment);
    let under = 4.0 * PI * (8.0 - 7.0 / 24.0) - over;

    let cases = [
        ([&cube.body, &leaning], [512.0, 64.0 * PI], slant),
        (
            [&upright.body, &wedge.body],
            [32.0 * PI, 3888.0],
            32.0 * PI - under,
        ),
    ];
    let options = BooleanOptions::default();
    for (solids, [first, second], common) in cases {
        for operation in OPERATIONS {
            let [one, two] = on_one_source(solids, 0);
            let result = run(operation, one, two, options.clone()).unwrap();
            let want = match operation {
                Operation::Union => first + second - common,
                Operation::Intersection => common,
                Operation::Subtraction => first - common,
            };
            let [volume, _] = measures(result.body(), first + second);
            // The area of the walls, about 100, times the tolerance.
            let off = options.tolerance().linear() * 100.0;
            assert!(
                (volume - want).abs() < off,
                "{operation:?}: {volume} {want}"
            );
            round_trip_at(result.body(), false, options.tolerance());
        }
    }
}
