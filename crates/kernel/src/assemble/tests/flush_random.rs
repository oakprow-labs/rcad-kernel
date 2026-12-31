//! Seeded sweeps of bodies with faces on one plane, through `run`: pairs and
//! chains of blocks and 45 degree prisms against the quarter cells, and boxes
//! and drums, alone and chained, against point membership and the identities of
//! volume. A seed names the case.

use super::random::{Counted, assert_counted, count, kind};
use super::touching_edges::{Grid, Operand, assert_cells, go, grids};
use super::*;
use crate::boolean::run::RunError;
use test_bodies::diagonal_cells::DiagonalCells;

/// A block, or with `slanted` half the time a prism with a right angle and two
/// sides of 45 degrees, on the even numbers up to 8, so planes are often shared.
fn piece(grid: &Grid, rng: &mut Rng, slanted: bool) -> Operand {
    let mut even = |n: u64| 2 * rng.below(n) as i32;
    let low = [even(3), even(3), even(3)];
    let size = [even(3) + 2, even(3) + 2, even(3) + 2];
    let high = [0, 1, 2].map(|k| low[k] + size[k]);
    if !slanted || rng.below(2) == 0 {
        return grid.block(low, high);
    }
    let s = 2 + 2 * rng.below(2) as i32;
    let shapes = [
        [[0, 0], [s, 0], [0, s]],
        [[0, 0], [s, 0], [s, s]],
        [[s, 0], [s, s], [0, s]],
        [[0, 0], [2 * s, 0], [s, s]],
        [[0, s], [s, 0], [2 * s, s]],
    ];
    let corners = shapes[rng.below(5) as usize].map(|[x, z]| [x + low[0], z + low[2]]);
    grid.prism(&corners, low[1], high[1])
}

/// The result of an operation with its cells, a body that is as they say, or
/// `None` for a refusal that they allow.
#[track_caller]
fn step(
    operation: Operation,
    [a, b]: [&Operand; 2],
    unit: f64,
    counted: &mut Counted,
    what: &str,
) -> Option<Operand> {
    let want = match operation {
        Operation::Union => a.cells.union(&b.cells),
        Operation::Intersection => a.cells.intersection(&b.cells),
        Operation::Subtraction => a.cells.difference(&b.cells),
    };
    let operands = [&a.body, &b.body];
    match go(operation, operands, 0) {
        Ok(result) => {
            assert!(want.is_manifold(), "{what}: a body");
            assert_cells(&result, operands, &want, (0, unit), what);
            count(counted, "body");
            Some(Operand {
                body: result.body().duplicate(),
                cells: want,
            })
        }
        Err(error) => {
            let kind = kind(&error);
            match kind.as_str() {
                "NonManifoldResult" => assert!(!want.is_manifold(), "{what}"),
                "VoidResult" => assert!(want.is_manifold(), "{what}"),
                _ => panic!("{what}: {error:?}"),
            }
            count(counted, &kind);
            None
        }
    }
}

/// The grid of `seed`, and whether prisms go on it: under 1 mm the diagonal of
/// half a cell is shorter than the guard band.
fn grid_of(seed: u64) -> (Grid, bool) {
    let grid = grids().nth((seed % 9) as usize).unwrap();
    (grid, grid.unit >= 1.0)
}

/// One to four pieces joined, leaving out those that cannot be.
fn composite(grid: &Grid, rng: &mut Rng, slanted: bool) -> Operand {
    let mut whole = piece(grid, rng, slanted);
    for _ in 0..rng.below(4) {
        let other = piece(grid, rng, slanted);
        let mut unused = Counted::new();
        if let Some(joined) = step(
            Operation::Union,
            [&whole, &other],
            grid.unit,
            &mut unused,
            "built",
        ) {
            whole = joined;
        }
    }
    whole
}

fn shape(found: &Option<Operand>) -> Option<Counts> {
    found.as_ref().map(|o| counts(&o.body))
}

fn pairs_of(seeds: std::ops::Range<u64>) -> Counted {
    let mut counted = Counted::new();
    for seed in seeds {
        let (grid, slanted) = grid_of(seed);
        let mut rng = Rng::new(seed);
        let [a, b] = [0; 2].map(|_| composite(&grid, &mut rng, slanted));
        for operation in OPERATIONS {
            let found = [[&a, &b], [&b, &a]].map(|pair| {
                let what = format!("seed {seed} {operation:?}");
                step(operation, pair, grid.unit, &mut counted, &what)
            });
            if operation != Operation::Subtraction {
                let [one, other] = found.each_ref().map(shape);
                assert_eq!(one, other, "seed {seed} {operation:?}");
            }
        }
    }
    counted
}

fn chains_of(seeds: std::ops::Range<u64>) -> Counted {
    let mut counted = Counted::new();
    for seed in seeds {
        let (grid, slanted) = grid_of(seed);
        let mut rng = Rng::new(seed);
        let mut held = piece(&grid, &mut rng, slanted);
        for link in 0..8 {
            let other = piece(&grid, &mut rng, slanted);
            let operation = OPERATIONS[rng.below(3) as usize];
            let what = format!("seed {seed} link {link} {operation:?}");
            let made = step(operation, [&held, &other], grid.unit, &mut counted, &what);
            held = match made {
                Some(made) if made.cells != DiagonalCells::default() => made,
                Some(_) => other,
                None => held,
            };
        }
    }
    counted
}

/// A box or an upright drum from one of the planes z = 0 and z = 4 to 4 or 8
/// over it.
fn solid(to: &Frame, unit: f64, rng: &mut Rng) -> (Solid, f64) {
    let low = 4.0 * rng.below(2) as f64;
    let height = 4.0 + 4.0 * rng.below(2) as f64;
    let mut whole = |n: u64| rng.below(n) as f64;
    let at = [2.0 + whole(5), 2.0 + whole(5), low].map(|c| c * unit);
    if whole(2) == 0.0 {
        let radius = 1.5 + 0.5 * whole(3);
        let seam = 0.3 * whole(2);
        let size = [radius * unit, height * unit];
        let volume = PI * size[0] * size[0] * size[1];
        (drum(to, at, size, seam), volume)
    } else {
        let size = [2.0 + 2.0 * whole(3), 2.0 + 2.0 * whole(3), height].map(|c| c * unit);
        let high = [0, 1, 2].map(|k| at[k] + size[k]);
        (boxed(to, at, high), size.iter().product())
    }
}

fn drums_of(seeds: std::ops::Range<u64>) -> Counted {
    let mut counted = Counted::new();
    for seed in seeds {
        let unit = [1.0, 1000.0][(seed % 2) as usize];
        let places = near(unit);
        let to = &places[(seed / 2 % 3) as usize];
        let mut rng = Rng::new(seed);
        let [(a, of_a), (b, of_b)] = [0; 2].map(|_| solid(to, unit, &mut rng));
        let calls = [
            (Operation::Union, [&a, &b]),
            (Operation::Intersection, [&a, &b]),
            (Operation::Subtraction, [&a, &b]),
            (Operation::Subtraction, [&b, &a]),
        ];
        let found = calls.map(|(operation, pair)| {
            let what = format!("seed {seed} {operation:?}");
            match go(operation, pair.map(|s| &s.body), 0) {
                Ok(result) => {
                    count(&mut counted, "body");
                    let body = result.body();
                    let solid = locate_solid::Solid::new(body, tolerance()).unwrap();
                    let shapes = pair.map(|s| &s.shape);
                    for _ in 0..12 {
                        let mut c = || (14.0 * rng.unit() - 1.0) * unit;
                        let at =
                            to.origin() + to.x_axis() * c() + to.y_axis() * c() + to.z_axis() * c();
                        assert_point(solid.as_ref(), operation, shapes, at);
                    }
                    let empty = body.faces().is_empty();
                    Some(if empty {
                        0.0
                    } else {
                        measures(body, 600.0 * unit.powi(3))[0]
                    })
                }
                Err(error @ RunError::Refused(_)) => {
                    count(&mut counted, &kind(&error));
                    None
                }
                Err(error) => panic!("{what}: {error:?}"),
            }
        });
        let [union, both, less, rest] = found;
        let near = |a: f64, b: f64| {
            assert!(
                (a - b).abs() <= 1e-6 * unit.powi(3),
                "seed {seed}: {a} not {b}"
            );
        };
        if let Some(both) = both {
            union.inspect(|union| near(union + both, of_a + of_b));
            less.inspect(|less| near(less + both, of_a));
            rest.inspect(|rest| near(rest + both, of_b));
        }
    }
    counted
}

/// The result of one call, `None` if it is refused, checked at points against
/// the two operands, with its volume.
fn combined(
    operation: Operation,
    pair: [&Body; 2],
    (to, unit): (&Frame, f64),
    (rng, counted): (&mut Rng, &mut Counted),
    what: &str,
) -> Option<(Body, f64)> {
    let result = match go(operation, pair, 0) {
        Ok(result) => result,
        Err(error @ RunError::Refused(_)) => {
            count(counted, &kind(&error));
            return None;
        }
        Err(error) => panic!("{what}: {error:?}"),
    };
    count(counted, "body");
    let body = result.body();
    let [a, b, made] =
        [pair[0], pair[1], body].map(|body| locate_solid::Solid::new(body, tolerance()).unwrap());
    let inside = |solid: &Option<locate_solid::Solid>, at| match solid {
        Some(solid) => match solid.locate(at).unwrap() {
            PointInSolid::Inside => Some(true),
            PointInSolid::Outside => Some(false),
            _ => None,
        },
        None => Some(false),
    };
    for _ in 0..12 {
        let mut c = || (14.0 * rng.unit() - 1.0) * unit;
        let at = to.origin() + to.x_axis() * c() + to.y_axis() * c() + to.z_axis() * c();
        let (Some(a), Some(b)) = (inside(&a, at), inside(&b, at)) else {
            continue;
        };
        let want = match operation {
            Operation::Union => a || b,
            Operation::Intersection => a && b,
            Operation::Subtraction => a && !b,
        };
        assert_eq!(inside(&made, at), Some(want), "{what} at {at:?}");
    }
    let empty = body.faces().is_empty();
    let volume = if empty {
        0.0
    } else {
        measures(body, 600.0 * unit.powi(3))[0]
    };
    Some((body.duplicate(), volume))
}

/// Chains of boxes and drums, each link a boolean of what the links before it
/// made and one more solid.
fn drum_chains_of(seeds: impl Iterator<Item = u64>) -> Counted {
    let mut counted = Counted::new();
    for seed in seeds {
        let unit = [1.0, 1000.0][(seed % 2) as usize];
        let places = near(unit);
        let to = &places[(seed / 2 % 3) as usize];
        let mut rng = Rng::new(seed);
        let (first, mut of_held) = solid(to, unit, &mut rng);
        let mut held = first.body;
        for link in 0..6 {
            let (other, of_other) = solid(to, unit, &mut rng);
            let calls = [
                (Operation::Union, [&held, &other.body]),
                (Operation::Intersection, [&held, &other.body]),
                (Operation::Subtraction, [&held, &other.body]),
                (Operation::Subtraction, [&other.body, &held]),
            ];
            let mut found = calls.map(|(operation, pair)| {
                let what = format!("seed {seed} link {link} {operation:?}");
                let counted = &mut counted;
                combined(operation, pair, (to, unit), (&mut rng, counted), &what)
            });
            let [union, both, less, rest] = found.each_ref().map(|f| f.as_ref().map(|f| f.1));
            if let Some(both) = both {
                let sums = [
                    (union, of_held + of_other),
                    (less, of_held),
                    (rest, of_other),
                ];
                for (part, whole) in sums {
                    let Some(part) = part else { continue };
                    let off = (part + both - whole).abs();
                    assert!(off <= 1e-6 * unit.powi(3), "seed {seed} link {link}: {off}");
                }
            }
            let next = found[rng.below(3) as usize].take();
            if let Some((body, volume)) = next.filter(|(body, _)| !body.faces().is_empty()) {
                (held, of_held) = (body, volume);
            }
        }
    }
    counted
}

#[test]
fn chains_of_boxes_and_drums_on_shared_planes_agree_with_their_operands() {
    // Every other seed keeps a debug run short; the odd ones are on the large unit.
    let want = [
        ("GuardBandViolation", 4),
        ("NonManifoldResult", 3),
        ("TangentContact", 16),
        ("body", 169),
    ];
    assert_counted(&drum_chains_of((0..16).step_by(2)), &want);
}

#[test]
fn composite_bodies_on_shared_planes_give_the_bodies_of_the_cells() {
    let want = [("NonManifoldResult", 12), ("body", 96)];
    assert_counted(&pairs_of(0..18), &want);
}

#[test]
fn chains_on_shared_planes_give_the_bodies_of_the_cells() {
    let want = [("NonManifoldResult", 9), ("body", 135)];
    assert_counted(&chains_of(0..18), &want);
}

#[test]
fn boxes_and_drums_on_shared_planes_agree_with_their_points_and_volumes() {
    let want = [
        ("NonManifoldResult", 1),
        ("TangentContact", 4),
        ("body", 155),
    ];
    assert_counted(&drums_of(0..40), &want);
}
