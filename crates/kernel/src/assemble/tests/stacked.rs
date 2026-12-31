//! Bodies that stand on one another, or in one another's pockets: faces on one
//! plane with one solid on each side. Through `run`, against the quarter cells,
//! with the counts worked out by hand.

use super::touching_edges::{
    Grid, Operand, PLAIN, assert_edge_on_face, assert_oracle, go, grids, made,
};
use super::*;
use crate::{BooleanFault, BooleanResult, Entry, Fate, Inventory};
use test_bodies::diagonal_cells::DiagonalCells;

const CUBE: [[i32; 3]; 2] = [[0; 3], [8; 3]];

/// Over the top of the cube from 0 to 8, and 8 along y, so two feet and a deck.
const BRIDGE: [[i32; 2]; 8] = [
    [0, 8],
    [2, 8],
    [2, 10],
    [6, 10],
    [6, 8],
    [8, 8],
    [8, 12],
    [0, 12],
];

/// One half stands on the top of the cube, and the other is sunk into it.
const STEPPED: [[i32; 2]; 6] = [[2, 6], [4, 6], [4, 8], [6, 8], [6, 12], [2, 12]];

/// Flush with the side `x = 8` of the cube from inside, and standing on its top.
const MIXED: [[i32; 2]; 6] = [[6, 4], [8, 4], [8, 10], [4, 10], [4, 8], [6, 8]];

fn cube(grid: &Grid) -> Operand {
    grid.block(CUBE[0], CUBE[1])
}

/// The cube and each body that stands on it, which the union counts and the
/// difference counts: volume, vertices, edges, faces, loops, shells, genus.
type Counted = (&'static str, Operand, (f64, Counts), Option<(f64, Counts)>);

fn standing(grid: &Grid) -> Vec<Counted> {
    let block = |low, high| grid.block(low, high);
    vec![
        (
            "as wide as the top",
            block([0, 0, 8], [8, 8, 12]),
            (768.0, [12, 20, 10, 10, 1, 0]),
            Some((512.0, BOX)),
        ),
        (
            "small",
            block([2, 2, 8], [6, 6, 12]),
            (576.0, [16, 24, 11, 12, 1, 0]),
            Some((512.0, BOX)),
        ),
        (
            "wider than the top",
            block([-2, -2, 8], [10, 10, 12]),
            (1088.0, [16, 24, 11, 12, 1, 0]),
            Some((512.0, BOX)),
        ),
        (
            "over a corner",
            block([4, 4, 8], [12, 12, 12]),
            (768.0, [18, 28, 12, 12, 1, 0]),
            Some((512.0, [10, 14, 6, 6, 1, 0])),
        ),
        (
            "a bridge",
            grid.prism(&BRIDGE, 2, 6),
            (608.0, [24, 38, 14, 14, 1, 1]),
            Some((512.0, [12, 16, 6, 6, 1, 0])),
        ),
    ]
}

/// The bodies of the pair by hand: the union as said, nothing in both, and the
/// first less the second if it is said.
#[track_caller]
fn assert_counted(grid: &Grid, [a, b]: [&Operand; 2], counted: &Counted) {
    let (name, _, union, less) = counted;
    let cubed = grid.unit.powi(3);
    let found = |result: &BooleanResult| {
        let size = 2000.0 * cubed;
        let [volume, _] = measures(result.body(), size);
        (volume / cubed, counts(result.body()))
    };
    for pair in [[a, b], [b, a]] {
        let run = |operation| match go(operation, pair.map(|o| &o.body), 0) {
            Ok(result) => result,
            Err(error) => panic!("{name} {operation:?}: {error:?}"),
        };
        let (volume, joined) = found(&run(Operation::Union));
        assert!((volume - union.0).abs() < 1e-6, "{name}: {volume}");
        assert_eq!(joined, union.1, "{name}");
        assert!(
            run(Operation::Intersection).body().shells().is_empty(),
            "{name}"
        );
    }
    if let Some(less) = less {
        let (volume, left) = found(&made_result(Operation::Subtraction, [a, b]));
        assert!((volume - less.0).abs() < 1e-6, "{name}: {volume}");
        assert_eq!(left, less.1, "{name}");
    }
}

#[track_caller]
fn made_result(operation: Operation, pair: [&Operand; 2]) -> BooleanResult {
    match go(operation, pair.map(|o| &o.body), 0) {
        Ok(result) => result,
        Err(error) => panic!("{operation:?}: {error:?}"),
    }
}

#[test]
fn a_body_that_stands_on_a_cube_gives_the_bodies_counted_by_hand() {
    for grid in grids() {
        let cube = cube(&grid);
        for counted in &standing(&grid) {
            assert_counted(&grid, [&cube, &counted.1], counted);
        }
    }
}

#[test]
fn a_body_that_stands_on_a_cube_gives_the_bodies_of_the_cells() {
    for grid in grids() {
        let cube = cube(&grid);
        for (name, other, ..) in &standing(&grid) {
            assert_oracle([&cube, other], grid.unit, name);
        }
    }
}

#[test]
fn bars_that_cross_one_on_the_other_give_the_bodies_of_the_cells() {
    for grid in grids() {
        let low = grid.block([0, 2, 0], [8, 6, 4]);
        let high = grid.block([2, 0, 4], [6, 8, 8]);
        assert_oracle([&low, &high], grid.unit, "bars");
        let joined = made(Operation::Union, [&low, &high]);
        assert_eq!(counts(&joined), [20, 32, 14, 14, 1, 0]);
        let both = made(Operation::Intersection, [&low, &high]);
        assert!(both.shells().is_empty());
    }
}

// The cube keeps every ID and the tool leaves no mark on it.
#[test]
fn a_tool_that_only_stands_on_the_target_leaves_it_as_it_was() {
    for grid in grids() {
        let cube = cube(&grid);
        for [low, high] in [[[2, 2, 8], [6, 6, 12]], [[0, 0, 8], [8, 8, 12]]] {
            let tool = grid.block(low, high);
            let result = made_result(Operation::Subtraction, [&cube, &tool]);
            let report = result.report();
            let [target, used] = on_one_source([&cube.body, &tool.body], 0);
            for entity in Inventory::of(result.body()).iter() {
                assert_eq!(report.entry(entity), Some(&Entry::Kept), "{entity:?}");
                assert!(Inventory::of(&target).contains(entity), "{entity:?}");
            }
            assert_eq!(counts(result.body()), BOX);
            let fates = report.fates();
            for entity in Inventory::of(&used).iter() {
                let fate = fates[&entity].iter().collect::<Vec<_>>();
                assert_eq!(fate, [&Fate::Removed], "{entity:?}");
            }
        }
    }
}

#[test]
fn a_plug_put_back_into_its_pocket_leaves_only_its_outline() {
    for grid in grids() {
        let cube = cube(&grid);
        let plug = grid.block([2, 2, 4], [6, 6, 8]);
        let drill = grid.block([2, 2, 4], [6, 6, 10]);
        let pocketed = Operand {
            body: made(Operation::Subtraction, [&cube, &drill]),
            cells: cube.cells.difference(&drill.cells),
        };
        assert_oracle([&pocketed, &plug], grid.unit, "plug");
        let joined = made(Operation::Union, [&pocketed, &plug]);
        assert_eq!(counts(&joined), [12, 16, 7, 8, 1, 0]);
    }
}

#[test]
fn a_tool_partly_on_the_target_and_partly_in_it_gives_the_bodies_of_the_cells() {
    for grid in grids() {
        let tool = grid.prism(&STEPPED, 2, 6);
        assert_oracle([&cube(&grid), &tool], grid.unit, "stepped");
    }
}

// The outline is one sixteenth of the top inside its edges, so a point
// that places the top is near it.
#[test]
fn a_tool_that_covers_nearly_the_whole_top_gives_the_bodies_of_the_cells() {
    for grid in grids() {
        let cube = grid.block([0; 3], [16; 3]);
        let tool = grid.block([1, 1, 16], [15, 15, 18]);
        assert_oracle([&cube, &tool], grid.unit, "nearly whole");
    }
}

#[test]
fn a_frame_that_stands_on_a_cube_gives_the_bodies_of_the_cells() {
    for grid in grids() {
        let outer = grid.block([1, 1, 8], [7, 7, 10]);
        let hole = grid.block([3, 3, 7], [5, 5, 11]);
        let frame = Operand {
            body: made(Operation::Subtraction, [&outer, &hole]),
            cells: outer.cells.difference(&hole.cells),
        };
        assert_oracle([&cube(&grid), &frame], grid.unit, "frame");
    }
}

fn chained(operation: Operation, [a, b]: [&Operand; 2]) -> Operand {
    let cells: fn(&DiagonalCells, &DiagonalCells) -> DiagonalCells = match operation {
        Operation::Union => DiagonalCells::union,
        Operation::Intersection => DiagonalCells::intersection,
        Operation::Subtraction => DiagonalCells::difference,
    };
    Operand {
        body: made(operation, [a, b]),
        cells: cells(&a.cells, &b.cells),
    }
}

// The union keeps a line where the two boxes met, and the next tool covers it.
#[test]
fn a_chain_of_stacked_boxes_gives_the_bodies_of_the_cells() {
    for grid in grids() {
        let cube = cube(&grid);
        let lid = grid.block([0, 0, 8], [8, 8, 10]);
        let tall = chained(Operation::Union, [&cube, &lid]);
        let side = grid.block([8, 2, 4], [10, 6, 10]);
        assert_oracle([&tall, &side], grid.unit, "beside the line");
        let knob = grid.block([2, 2, 10], [6, 6, 12]);
        let second = chained(Operation::Union, [&tall, &knob]);
        let cap = grid.block([3, 3, 12], [5, 5, 14]);
        assert_oracle([&second, &cap], grid.unit, "three high");
    }
}

#[test]
fn a_body_that_is_both_flush_and_stacked_is_refused() {
    for grid in grids() {
        // Flush and stacked only within what the tool stores.
        let mut tool = grid.raised(&MIXED, [2, 6], 2.0 * T);
        tool.body = stored(&tool.body, 3.0 * T);
        assert_edge_on_face([&cube(&grid), &tool]);
    }
}

const GAP: f64 = 4.0;

/// The small box on the cube, `gap` over its top.
fn over_by(gap: f64) -> [Body; 2] {
    let grid = PLAIN();
    let tool = boxed(&grid.to, [2.0, 2.0, 8.0 + gap], [6.0, 6.0, 8.0 + GAP]);
    [cube(&grid).body, tool.body]
}

// The walls of the tool end up to the tolerance off the plane of the top, so a
// joined volume is that far from the exact one at most.
#[test]
fn a_box_is_joined_to_the_top_only_strictly_under_the_tolerance_from_it() {
    for gap in [-0.5 * T, 0.5 * T, T * 63.0 / 64.0, T, T * 65.0 / 64.0] {
        let [cube, tool] = over_by(gap);
        for pair in [[&cube, &tool], [&tool, &cube]] {
            let what = format!("{gap}");
            let joined = go(Operation::Union, pair, 0).unwrap();
            let body = joined.body();
            let [volume, _] = measures(body, 600.0);
            let exact = 576.0 - 16.0 * gap.max(0.0);
            let [_, _, f, _, shells, _] = counts(body);
            if gap < T {
                assert_eq!([f, shells], [11, 1], "{what}");
                assert!((volume - 576.0).abs() <= 16.0 * T, "{what}: {volume}");
            } else {
                assert_eq!([f, shells], [12, 2], "{what}");
                assert!((volume - exact).abs() < 1e-6, "{what}: {volume}");
            }
            let both = go(Operation::Intersection, pair, 0).unwrap();
            assert!(both.body().shells().is_empty(), "{what}");
        }
        let left = go(Operation::Subtraction, [&cube, &tool], 0).unwrap();
        assert_eq!(counts(left.body()), BOX, "{gap}");
    }
}

#[test]
fn a_box_sunk_by_exactly_the_tolerance_is_refused_for_the_guard_band() {
    let [cube, tool] = over_by(-T);
    for operation in OPERATIONS {
        for pair in [[&cube, &tool], [&tool, &cube]] {
            let found = go(operation, pair, 0);
            let Err(crate::boolean::run::RunError::Refused(error)) = found else {
                panic!("{operation:?}: {found:?}");
            };
            let fault = error.fault();
            assert!(
                matches!(fault, BooleanFault::GuardBandViolation { .. }),
                "{operation:?}: {fault:?}"
            );
        }
    }
}

// A subtraction takes its own steps: what only the tool parts is no arc, and no
// point that places a group may be on it.
#[test]
fn a_subtraction_keeps_the_points_off_the_outline_of_a_box_on_the_top() {
    let cube = boxed(&world(), [0.0; 3], [8.0; 3]);
    let tool = boxed(&world(), [2.0, 2.0, 8.0], [6.0, 6.0, 12.0]);
    let bodies = on_one_source([&cube.body, &tool.body], 0);
    let case = Case::build_for(Operation::Subtraction, bodies, None).unwrap();
    assert!(case.arcs.is_empty());
    assert_eq!(case.splits[0].stretches.len(), 4);
    let made = case.make(Operation::Subtraction).unwrap();
    assert_eq!(counts(&made.body), BOX);
}
