//! Chains of booleans through `run`, each on the result of the last, and the
//! same solid made in two ways (docs/plan.md P5-35).

use super::random::{
    Counted, Random, assert_body, assert_counted, bounds, count, kind, somewhere, totals,
};
use super::*;
use crate::boolean::run::{RunError, run};
use crate::{BooleanOptions, BooleanResult, Inventory};

const UNITS: [f64; 3] = [0.125, 1.0, 1000.0];

/// How many booleans a chain does.
const STEPS: usize = 10;

/// How many points each body is asked about.
const POINTS: usize = 10;

fn booleans(operation: Operation, first: Body, second: Body) -> Result<BooleanResult, RunError> {
    let options = BooleanOptions::default().with_tolerance(tolerance());
    run(operation, first, second, options)
}

/// The boolean of copies of two bodies, checked.
fn combine(
    operation: Operation,
    solids: [&Body; 2],
    counted: &mut Counted,
    what: &str,
) -> Option<Body> {
    let operands = || on_one_source(solids, 0);
    let [first, second] = operands();
    match booleans(operation, first, second) {
        Ok(result) => {
            count(counted, "body");
            assert_body(&result, &operands().each_ref().map(Inventory::of), what);
            Some(result.into_body())
        }
        Err(error) => {
            count(counted, &kind(&error));
            None
        }
    }
}

/// Where the solids of a chain or an identity are: a base of about eight units,
/// and tools of two to five that reach into it.
struct Draw {
    rng: Rng,
    turns: Placements,
    unit: f64,
}

impl Draw {
    fn new(seed: u64) -> Self {
        Self {
            rng: Rng::new(seed),
            turns: Placements::new(seed ^ 0x5eed, 50.0, tolerance()).unwrap(),
            unit: UNITS[(seed % 3) as usize],
        }
    }

    fn base(&mut self) -> Random {
        let at = somewhere(&mut self.rng, 10.0 * self.unit);
        Random::new(&mut self.rng, &mut self.turns, at, [7.0, 9.0], self.unit)
    }

    fn tool(&mut self, about: Point3, sizes: [f64; 2]) -> Random {
        let off = somewhere(&mut self.rng, 4.0 * self.unit);
        let at = about + (off - p([0.0; 3]));
        Random::new(&mut self.rng, &mut self.turns, at, sizes, self.unit)
    }
}

/// What a point is in after each of `steps`, from being in `base`.
fn folded(base: &Primitive, steps: &[(Operation, Random)], at: Point3) -> Membership {
    let of = |shape: &Primitive| shape.classify(at, 4.0 * T).unwrap();
    steps.iter().fold(of(base), |held, (operation, tool)| {
        result(*operation, held, of(&tool.solid.shape))
    })
}

/// That `body` holds the points that `want` does, at points near the solids.
fn assert_points(
    body: &Body,
    near: &[&Random],
    rng: &mut Rng,
    what: &str,
    want: impl Fn(Point3) -> Membership,
) {
    // None where the body is empty.
    let solid = locate_solid::Solid::new(body, tolerance()).unwrap();
    let mut asked = 0;
    while asked < POINTS {
        let at = near[rng.below(near.len() as u64) as usize].near(rng);
        let want = match want(at) {
            Membership::InBand => continue,
            Membership::Inside => PointInSolid::Inside,
            Membership::Outside => PointInSolid::Outside,
        };
        let found = match &solid {
            Some(solid) => solid.locate(at).unwrap(),
            None => PointInSolid::Outside,
        };
        assert_eq!(found, want, "{what}: at {at:?}");
        asked += 1;
    }
}

/// Ten booleans, each on what the last one that gave a body left. A refusal
/// hands the body back as it was, and the chain goes on from it.
pub(super) fn assert_chain(seed: u64, counted: &mut Counted) {
    let mut draw = Draw::new(seed);
    let unit = draw.unit;
    let base = draw.base();
    let ids = IdSource::new();
    let copy = |solid: &Body| {
        let mut body = Body::new(ids.clone());
        body.copy_from_with_new_ids(solid).unwrap();
        body
    };
    let mut held = copy(&base.solid.body);
    let mut fitted = base.round;
    let mut steps: Vec<(Operation, Random)> = Vec::new();
    for step in 0..STEPS {
        let operation = match draw.rng.below(7) {
            0..3 => Operation::Union,
            3..6 => Operation::Subtraction,
            _ => Operation::Intersection,
        };
        let sizes = match operation {
            Operation::Intersection => [13.0, 16.0],
            _ => [2.0, 5.0],
        };
        let tool = draw.tool(base.middle(), sizes);
        let what = format!("seed {seed} step {step} {operation:?}");
        fitted |= tool.round;
        let [volume_off, area_off] = bounds(unit, fitted).map(|off| 4.0 * off);
        let had = totals(&held, unit);
        // The other operation whose volume, with this one's, is known.
        let partner = match operation {
            Operation::Intersection => Operation::Union,
            _ => Operation::Intersection,
        };
        let other = combine(partner, [&held, &tool.solid.body], counted, &what)
            .map(|body| totals(&body, unit));

        let second = copy(&tool.solid.body);
        let before = [&held, &second].map(Inventory::of);
        let saved = record(&held);
        match booleans(operation, held, second) {
            Ok(made) => {
                count(counted, "body");
                assert_body(&made, &before, &what);
                held = made.into_body();
                if let Some(other) = other {
                    let found = totals(&held, unit);
                    let given = [tool.volume, tool.area, 2.0];
                    let want = [0, 1, 2].map(|i| had[i] + given[i] - other[i]);
                    let off = [volume_off, area_off, 0.0];
                    // A difference has only a volume that the common part tells.
                    let (want, known) = match operation {
                        Operation::Subtraction => ([had[0] - other[0], 0.0, 0.0], 1),
                        Operation::Union | Operation::Intersection => (want, 3),
                    };
                    for i in 0..known {
                        let near = (found[i] - want[i]).abs() <= off[i];
                        assert!(near, "{what}: {found:?} not {want:?}");
                    }
                }
                steps.push((operation, tool));
                let mut near = vec![&base];
                near.extend(steps.iter().map(|(_, tool)| tool));
                assert_points(&held, &near, &mut draw.rng, &what, |at| {
                    folded(&base.solid.shape, &steps, at)
                });
                if held.faces().is_empty() {
                    count(counted, "emptied");
                    return;
                }
            }
            Err(error) => {
                count(counted, &kind(&error));
                held = match error {
                    RunError::Refused(error) => error.into_operands().0,
                    RunError::Failed { operands, .. } => operands.0,
                };
                assert_eq!(record(&held), saved, "{what}: handed back");
            }
        }
    }
}

/// One solid made in two ways, and what a point of it is in.
struct Identity {
    name: &'static str,
    /// Of `A`, `B` and `C`: first `(x, y)`, then what that and the third make.
    left: Way,
    right: Way,
}

/// `inner` of the two solids named, and `outer` of that and the third, which is
/// the first operand where `third_first`.
struct Way {
    inner: (Operation, [usize; 2]),
    outer: (Operation, usize),
    third_first: bool,
}

const IDENTITIES: [Identity; 3] = [
    Identity {
        name: "A - (B u C) = (A - B) - C",
        left: Way {
            inner: (Operation::Union, [1, 2]),
            outer: (Operation::Subtraction, 0),
            third_first: true,
        },
        right: Way {
            inner: (Operation::Subtraction, [0, 1]),
            outer: (Operation::Subtraction, 2),
            third_first: false,
        },
    },
    Identity {
        name: "(A u B) u C = A u (B u C)",
        left: Way {
            inner: (Operation::Union, [0, 1]),
            outer: (Operation::Union, 2),
            third_first: false,
        },
        right: Way {
            inner: (Operation::Union, [1, 2]),
            outer: (Operation::Union, 0),
            third_first: true,
        },
    },
    Identity {
        name: "(A - B) n C = (A n C) - B",
        left: Way {
            inner: (Operation::Subtraction, [0, 1]),
            outer: (Operation::Intersection, 2),
            third_first: false,
        },
        right: Way {
            inner: (Operation::Intersection, [0, 2]),
            outer: (Operation::Subtraction, 1),
            third_first: false,
        },
    },
];

/// Both ways of each identity for the three solids of `seed`: each body checked
/// and asked about, and the two compared where both ways gave one.
pub(super) fn assert_identities(seed: u64, counted: &mut Counted) {
    let mut draw = Draw::new(seed);
    let unit = draw.unit;
    let a = draw.base();
    let b = draw.tool(a.middle(), [3.0, 7.0]);
    let c = draw.tool(a.middle(), [3.0, 7.0]);
    let solids = [a, b, c];
    let fitted = solids.iter().any(|s| s.round);
    let [volume_off, area_off] = bounds(unit, fitted).map(|off| 3.0 * off);
    for identity in &IDENTITIES {
        let what = format!("seed {seed}: {}", identity.name);
        let found = [&identity.left, &identity.right].map(|way| {
            let (operation, pair) = way.inner;
            let pair = pair.map(|i| &solids[i].solid.body);
            let inner = combine(operation, pair, counted, &what)?;
            if inner.faces().is_empty() {
                count(counted, "emptied");
                return None;
            }
            let (operation, third) = way.outer;
            let third = &solids[third].solid.body;
            let pair = if way.third_first {
                [third, &inner]
            } else {
                [&inner, third]
            };
            let body = combine(operation, pair, counted, &what)?;
            assert_points(&body, &solids.each_ref(), &mut draw.rng, &what, |at| {
                let held = |i: usize| solids[i].solid.shape.classify(at, 4.0 * T).unwrap();
                let (operation, [x, y]) = way.inner;
                let inner = result(operation, held(x), held(y));
                let (operation, third) = way.outer;
                if way.third_first {
                    result(operation, held(third), inner)
                } else {
                    result(operation, inner, held(third))
                }
            });
            Some(totals(&body, unit))
        });
        if let [Some(one), Some(other)] = found {
            count(counted, "compared");
            assert!(
                (one[0] - other[0]).abs() <= volume_off,
                "{what}: {one:?} {other:?}"
            );
            assert!(
                (one[1] - other[1]).abs() <= area_off,
                "{what}: {one:?} {other:?}"
            );
            assert_eq!(one[2], other[2], "{what}: {one:?} {other:?}");
        }
    }
}

/// A test for each list of seeds, with how the calls of their chains end.
macro_rules! chains {
    ($($name:ident: $check:ident $seeds:expr => $want:expr;)+) => {$(
        #[test]
        fn $name() {
            let mut counted = Counted::new();
            for seed in $seeds {
                $check(seed, &mut counted);
            }
            assert_counted(&counted, &$want);
        }
    )+};
}

chains! {
    chain_small: assert_chain [3, 6, 9, 12] => [("GuardBandViolation", 58), ("body", 22)];
    chain_unit_a: assert_chain [4, 16] => [("GuardBandViolation", 10), ("body", 30)];
    chain_unit_b: assert_chain [7, 10, 22] => [
        ("GuardBandViolation", 20),
        ("VoidResult", 2),
        ("body", 38),
    ];
    chain_unit_c: assert_chain [19, 112, 121] => [("GuardBandViolation", 20), ("body", 40)];
    chain_large_a: assert_chain [167] => [("body", 20)];
    chain_large_b: assert_chain [212] => [("VoidResult", 1), ("body", 19)];
    chain_large_c: assert_chain [101] => [("body", 20)];
    chain_corners_near_faces: assert_chain [177, 244] => [
        ("Failed::NewArcs::MidpointOnBoundary", 2),
        ("Failed::NewArcs::OddVertex", 2),
        ("GuardBandViolation", 16),
        ("VoidResult", 1),
        ("body", 19),
    ];
    chain_thin_pieces_in_a_chain: assert_chain [114] => [
        ("Failed::Choose::Groups::NoInsidePoint", 2),
        ("GuardBandViolation", 10),
        ("VoidResult", 1),
        ("body", 7),
    ];
    identity_small: assert_identities [351, 381, 483, 489] => [("body", 48), ("compared", 12)];
    identity_unit: assert_identities [202, 211, 214, 223, 226, 232] => [
        ("body", 72),
        ("compared", 18),
    ];
    identity_large: assert_identities [209, 212, 221, 230] => [("body", 48), ("compared", 12)];
}
