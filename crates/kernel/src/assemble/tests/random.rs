//! Random pairs of boxes and cylinders, through `run` (docs/plan.md P5-35).
//!
//! Each solid of a pair is turned by itself, so the two are at any angle to each
//! other. Every body is checked, asked about at points against the two
//! primitives, and its history is checked. The volumes, areas and Euler
//! characteristics of the six results must add up as those of the two solids do.

use super::end_to_end::round_trip;
use super::history::assert_entries;
use super::*;
use crate::boolean::run::{RunError, run};
use crate::{BooleanOptions, BooleanResult, Inventory};
use std::collections::BTreeMap;
use std::f64::consts::TAU;

/// The units of the seeds in turn, in millimetres.
const UNITS: [f64; 3] = [0.125, 1.0, 1000.0];

/// How many points each body is asked about.
const POINTS: usize = 10;

/// How many calls gave a body, and how many each kind of typed refusal.
pub(super) type Counted = BTreeMap<String, usize>;

/// A box or a cylinder somewhere, turned any way.
pub(super) struct Random {
    pub(super) solid: Solid,
    /// The middle, and the axes times half the sizes along them.
    middle: Point3,
    halves: [Vector3; 3],
    pub(super) volume: f64,
    pub(super) area: f64,
    pub(super) round: bool,
}

impl Random {
    /// Of sizes between `from` and `to` units, with its middle at `middle`.
    pub(super) fn new(
        rng: &mut Rng,
        turns: &mut Placements,
        middle: Point3,
        [from, to]: [f64; 2],
        unit: f64,
    ) -> Self {
        let turn = turns.general();
        let [x, y, z] = [turn.x_axis(), turn.y_axis(), turn.z_axis()];
        let round = rng.below(2) == 0;
        let mut size = || (from + (to - from) * rng.unit()) * unit;
        if round {
            let (radius, height) = (0.5 * size(), size());
            let place = Frame::new(middle - z * (0.5 * height), z, x, tolerance()).unwrap();
            let solid = Solid {
                body: cylinder(radius, height, &place, tolerance()).unwrap().body,
                shape: Primitive::cylinder(radius, height, &place, tolerance()).unwrap(),
            };
            Self {
                solid,
                middle,
                halves: [x * radius, y * radius, z * (0.5 * height)],
                volume: PI * radius * radius * height,
                area: TAU * radius * (radius + height),
                round,
            }
        } else {
            let [a, b, c] = [size(), size(), size()];
            let halves = [x * (0.5 * a), y * (0.5 * b), z * (0.5 * c)];
            let low = middle - halves[0] - halves[1] - halves[2];
            let place = Frame::new(low, z, x, tolerance()).unwrap();
            let solid = Solid {
                body: block([a, b, c], &place, tolerance()).unwrap().body,
                shape: Primitive::block([a, b, c], &place, tolerance()).unwrap(),
            };
            Self {
                solid,
                middle,
                halves,
                volume: a * b * c,
                area: 2.0 * (a * b + b * c + c * a),
                round,
            }
        }
    }

    pub(super) fn middle(&self) -> Point3 {
        self.middle
    }

    /// A point in or a little round the solid.
    pub(super) fn near(&self, rng: &mut Rng) -> Point3 {
        let mut along = || 2.4 * rng.unit() - 1.2;
        let [x, y, z] = self.halves;
        self.middle + x * along() + y * along() + z * along()
    }
}

/// Within `reach` of the origin along each axis.
pub(super) fn somewhere(rng: &mut Rng, reach: f64) -> Point3 {
    let mut c = || (2.0 * rng.unit() - 1.0) * reach;
    p([c(), c(), c()])
}

/// The names in the debug text of an error: `Failed`, the step and the kind.
fn names(error: &impl std::fmt::Debug) -> String {
    let text = format!("{error:?}");
    let mut names = Vec::new();
    for part in text.split(['(', ' ']) {
        let name: String = part.chars().take_while(char::is_ascii_alphabetic).collect();
        if !name.starts_with(|c: char| c.is_ascii_uppercase()) {
            break;
        }
        names.push(name);
        if !part.ends_with(char::is_alphabetic) {
            break;
        }
    }
    names.join("::")
}

/// The kind of a typed refusal.
pub(super) fn kind(error: &RunError) -> String {
    match error {
        RunError::Refused(error) => names(error.fault()),
        RunError::Failed { failure, .. } => format!("Failed::{}", names(failure.as_ref())),
    }
}

pub(super) fn count(counted: &mut Counted, what: &str) {
    *counted.entry(what.to_owned()).or_default() += 1;
}

/// How far a volume and an area may be off, in a scene of this unit: only
/// rounding where every curve is exact, and else the tolerance over the area of
/// the faces, or along the length of the curves, of any pair of these sizes.
pub(super) fn bounds(unit: f64, fitted: bool) -> [f64; 2] {
    if fitted {
        [T * 500.0 * unit * unit, T * 200.0 * unit]
    } else {
        [1e-6 * unit.powi(3), 1e-6 * unit * unit]
    }
}

/// Volume, area and Euler characteristic of the boundary.
pub(super) fn totals(body: &Body, unit: f64) -> [f64; 3] {
    let [v, e, f, l, ..] = counts(body).map(|n| n as f64);
    let [volume, area] = measures(body, 100.0 * unit.powi(3));
    [volume, area, v - e + 2.0 * f - l]
}

/// What is checked of every body, whatever it is made of. `before` are the
/// operands as they were given.
pub(super) fn assert_body(result: &BooleanResult, before: &[Inventory; 2], what: &str) {
    let body = result.body();
    body.validate(tolerance())
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    body.validate_geometry(tolerance())
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let limit = tolerance().max_entity_linear();
    let vertices = body.vertices().iter().filter_map(|(_, v)| v.tolerance());
    let edges = body.edges().iter().filter_map(|(_, e)| e.tolerance());
    for stored in vertices.chain(edges) {
        assert!(stored <= limit, "{what}: a tolerance of {stored}");
    }
    let checked = result.report().check(before, &Inventory::of(body), 0);
    assert_eq!(checked, Ok(()), "{what}: history");
}

/// That the calls ended as `want` says.
pub(super) fn assert_counted(counted: &Counted, want: &[(&str, usize)]) {
    let want: Counted = want.iter().map(|&(k, n)| (k.to_owned(), n)).collect();
    assert_eq!(*counted, want);
}

/// The two solids of `seed`, and the unit of the scene.
fn pair(seed: u64) -> ([Random; 2], f64) {
    let unit = UNITS[(seed % 3) as usize];
    let mut rng = Rng::new(seed);
    let mut turns = Placements::new(seed ^ 0x5eed, 50.0, tolerance()).unwrap();
    let first = somewhere(&mut rng, 10.0 * unit);
    let off = somewhere(&mut rng, 2.5 * unit);
    let second = first + (off - p([0.0; 3]));
    let solids = [first, second].map(|at| Random::new(&mut rng, &mut turns, at, [2.0, 6.0], unit));
    (solids, unit)
}

/// All three operations on the pair of `seed` in both orders, each body checked,
/// and the identities between those that gave one.
pub(super) fn assert_pair(seed: u64, counted: &mut Counted) {
    let (solids, unit) = pair(seed);
    let fitted = solids.iter().any(|s| s.round);
    let [volume_off, area_off] = bounds(unit, fitted);
    let mut rng = Rng::new(!seed);
    let found = [0, 1].map(|order| {
        let ordered = [&solids[order], &solids[1 - order]];
        OPERATIONS.map(|operation| {
            let what = format!("seed {seed} order {order} {operation:?}");
            let operands = || on_one_source(ordered.map(|s| &s.solid.body), 0);
            let [first, second] = operands();
            let options = BooleanOptions::default().with_tolerance(tolerance());
            let result = match run(operation, first, second, options) {
                Ok(result) => result,
                Err(error) => {
                    count(counted, &kind(&error));
                    return (None, Some(kind(&error)));
                }
            };
            count(counted, "body");
            // The operands are primitives, so their shapes can be compared too.
            let before = operands();
            assert_body(&result, &before.each_ref().map(Inventory::of), &what);
            assert_entries(&before, result.body(), result.report());
            let body = result.body();
            let solid = locate_solid::Solid::new(body, tolerance()).unwrap();
            let shapes = ordered.map(|s| &s.solid.shape);
            let mut asked = 0;
            while asked < POINTS {
                let at = ordered[rng.below(2) as usize].near(&mut rng);
                asked += usize::from(assert_point(solid.as_ref(), operation, shapes, at));
            }
            let found = totals(body, unit);
            if rng.below(8) == 0 && !body.faces().is_empty() {
                let loaded = totals(&round_trip(body, false), unit);
                assert!((loaded[0] - found[0]).abs() <= volume_off, "{what}: loaded");
                assert!((loaded[1] - found[1]).abs() <= area_off, "{what}: loaded");
            }
            (Some(found), None)
        })
    });

    let what = format!("seed {seed}");
    let near = |a: f64, b: f64, off: f64, which: &str| {
        assert!((a - b).abs() <= off, "{what}: {which}: {a} not {b}");
    };
    let same = |a: [f64; 3], b: [f64; 3], which: &str| {
        near(a[0], b[0], volume_off, which);
        near(a[1], b[1], area_off, which);
        near(a[2], b[2], 0.0, which);
    };
    let sum = |a: [f64; 3], b: [f64; 3]| [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
    let whole = [
        solids[0].volume + solids[1].volume,
        solids[0].area + solids[1].area,
        4.0,
    ];
    let [union, both, less] = found[0].each_ref().map(|f| f.0);
    let [other_union, other_both, rest] = found[1].each_ref().map(|f| f.0);
    for (union, both) in [(union, both), (other_union, other_both)] {
        if let (Some(union), Some(both)) = (union, both) {
            same(sum(union, both), whole, "union and intersection");
        }
    }
    for (one, other, which) in [(union, other_union, "union"), (both, other_both, "common")] {
        if let (Some(one), Some(other)) = (one, other) {
            same(one, other, which);
        }
    }
    let common = both.or(other_both);
    let joined = union.or(other_union);
    for (order, difference) in [less, rest].into_iter().enumerate() {
        if let (Some(difference), Some(common)) = (difference, common) {
            near(
                difference[0],
                solids[order].volume - common[0],
                volume_off,
                "less",
            );
        }
        // A cavity comes only of a solid wholly within the other.
        if found[order][2].1.as_deref() == Some("VoidResult") {
            let inner = solids[1 - order].volume;
            if let Some(common) = common {
                near(common[0], inner, volume_off, "within");
            }
        }
    }
    if let (Some(less), Some(rest), Some(joined), Some(common)) = (less, rest, joined, common) {
        near(
            less[0] + rest[0],
            joined[0] - common[0],
            volume_off,
            "differences",
        );
        near(less[1] + rest[1], whole[1], area_off, "differences");
        near(less[2] + rest[2], whole[2], 0.0, "differences");
    }
}

/// Seeds left out of the runs of six: over 10 s each in a debug build.
const SLOW: [u64; 3] = [38, 53, 56];

/// A test for each list of seeds, with how their calls end.
macro_rules! pairs {
    ($($name:ident: $seeds:expr => $want:expr;)+) => {$(
        #[test]
        fn $name() {
            let mut counted = Counted::new();
            for seed in $seeds.into_iter().filter(|seed| !SLOW.contains(seed)) {
                assert_pair(seed, &mut counted);
            }
            assert_counted(&counted, &$want);
        }
    )+};
}

pairs! {
    random_a: 0..6 => [("GuardBandViolation", 12), ("body", 24)];
    random_b: 6..12 => [("GuardBandViolation", 12), ("body", 24)];
    random_c: 12..18 => [("GuardBandViolation", 12), ("body", 24)];
    random_d: 18..24 => [("GuardBandViolation", 6), ("body", 30)];
    random_e: 24..30 => [("GuardBandViolation", 18), ("body", 18)];
    random_f: 30..36 => [
        ("Failed::Choose::Groups::NoInsidePoint", 6),
        ("GuardBandViolation", 18),
        ("body", 12),
    ];
    random_g: 36..42 => [("GuardBandViolation", 12), ("body", 18)];
    random_h: 42..48 => [("GuardBandViolation", 18), ("body", 18)];
    random_i: 48..54 => [("GuardBandViolation", 12), ("body", 18)];
    random_j: 54..60 => [("GuardBandViolation", 12), ("body", 18)];
    random_k: 60..66 => [("GuardBandViolation", 6), ("body", 30)];
    random_l: 66..72 => [("GuardBandViolation", 12), ("body", 24)];
    random_m: 72..78 => [("GuardBandViolation", 12), ("body", 24)];
    random_n: 78..84 => [("GuardBandViolation", 12), ("body", 24)];
    random_o: 84..90 => [
        ("Failed::NewArcs::EndWithoutVertex", 6),
        ("GuardBandViolation", 12),
        ("body", 18),
    ];
    random_p: 90..96 => [("GuardBandViolation", 18), ("body", 18)];
    thin_pieces: [1225, 3292, 3808] => [("Failed::Choose::Groups::NoInsidePoint", 18)];
    walls_that_touch_at_a_point: [1845, 2533] => [("Failed::NewArcs::UnsupportedPair", 12)];
    a_corner_near_a_face: [2394, 3573] => [
        ("Failed::Choose::Groups::NoInsidePoint", 6),
        ("NonManifoldResult", 1),
        ("body", 5),
    ];
    cavities_and_touches: [1416, 1848, 2332] => [
        ("AmbiguousVertices", 6),
        ("TangentContact", 6),
        ("VoidResult", 1),
        ("body", 5),
    ];
}
