//! Edges that lie in a flat face of the other body while the body crosses it
//! there, through `run`, against the quarter cells.

use super::end_to_end::totals;
use super::touching_edges::{CUBE, Grid, Operand, PLAIN, assert_oracle, go, grids, made};
use super::*;
use crate::boolean::run::RunError;
use crate::{BooleanFault, BooleanResult, EntityRef, Entry, Fate};
use construct::{Profile, ProfileCurve};
use geometry::Line;
use test_bodies::diagonal_cells::DiagonalCells;
use test_bodies::half_cylinder;
use topology::StableId;

/// A square bar along y whose edges at `x = 2` and `x = 6` are in the top of
/// the cube.
const BAR: [[i32; 2]; 4] = [[2, 8], [4, 10], [6, 8], [4, 6]];

/// A wedge with one edge in the top, at `x = 2`, and the others off it.
const WEDGE: [[i32; 2]; 3] = [[2, 8], [6, 12], [6, 4]];

/// The edges of `body` that run from `[x, from, 8]` to `[x, to, 8]`.
fn edge_at(grid: &Grid, body: &Body, x: f64, [from, to]: [f64; 2]) -> StableId {
    let ends = [grid.point([x, from, 8.0]), grid.point([x, to, 8.0])];
    let near = |a: Point3, b: Point3| (a - b).length() < T * grid.unit.min(1.0);
    let found = body.edges().iter().find(|(_, edge)| {
        let domain = edge.curve().domain();
        let at = [domain.start(), domain.end()].map(|t| edge.curve().evaluate(t).unwrap());
        ends.iter().all(|&end| at.iter().any(|&a| near(a, end)))
    });
    body.edges().id(found.unwrap().0).unwrap()
}

#[test]
fn a_bar_with_two_edges_in_a_face_that_it_crosses_gives_the_bodies_of_the_cells() {
    for grid in grids() {
        let cube = grid.block(CUBE[0], CUBE[1]);
        for [from, to] in [[2, 6], [-1, 9]] {
            let bar = grid.prism(&BAR, from, to);
            assert_oracle([&cube, &bar], grid.unit, &format!("bar {from} to {to}"));
        }
        assert_oracle([&cube, &grid.prism(&WEDGE, 2, 6)], grid.unit, "wedge");
        assert_oracle([&cube, &grid.prism(&WEDGE, -1, 9)], grid.unit, "long wedge");
    }
}

#[test]
fn an_edge_in_a_face_keeps_its_id_and_is_not_told_as_made() {
    let grid = PLAIN();
    let cube = grid.block(CUBE[0], CUBE[1]);
    let bar = grid.prism(&BAR, 2, 6);
    let expected = [
        (
            Operation::Union,
            [&cube, &bar],
            [14, 21, 10, 11, 1, 0],
            528.0,
        ),
        (
            Operation::Subtraction,
            [&cube, &bar],
            [14, 21, 10, 11, 1, 0],
            496.0,
        ),
        (
            Operation::Intersection,
            [&cube, &bar],
            [6, 9, 5, 5, 1, 0],
            16.0,
        ),
        (
            Operation::Subtraction,
            [&bar, &cube],
            [6, 9, 5, 5, 1, 0],
            16.0,
        ),
    ];
    for (operation, [a, b], want, volume) in expected {
        let body = made(operation, [a, b]);
        assert_eq!(counts(&body), want, "{operation:?}");
        let found = totals(&body, 1.0)[0];
        assert!((found - volume).abs() < 1e-6, "{operation:?}: {found}");
    }
    // The bar's edges are of no part of the cube less the bar.
    let told = [
        (Operation::Union, false),
        (Operation::Union, true),
        (Operation::Intersection, false),
        (Operation::Intersection, true),
        (Operation::Subtraction, false),
        (Operation::Subtraction, true),
    ];
    for (operation, swapped) in told {
        let mut pair = [&cube.body, &bar.body];
        if swapped {
            pair.reverse();
        }
        let result = run_of(operation, pair);
        let [first, second] = on_one_source(pair, 0);
        let of_bar = if swapped { first } else { second };
        for x in [2.0, 6.0] {
            let id = edge_at(&grid, &of_bar, x, [2.0, 6.0]);
            let what = format!("{operation:?} {swapped}: the edge at {x}");
            assert!(result.body().edges().handle(id).is_ok(), "{what} is gone");
            let entry = result.report().entry(EntityRef::edge(id));
            assert_eq!(entry, Some(&Entry::Kept), "{what}");
        }
    }
}

fn run_of(operation: Operation, pair: [&Body; 2]) -> BooleanResult {
    match go(operation, pair, 0) {
        Ok(result) => result,
        Err(error) => panic!("{operation:?}: {error:?}"),
    }
}

// The edges of the bar go past the cube, so they are cut where they leave the
// top, and the piece in it is the arc.
#[test]
fn an_edge_that_leaves_the_face_is_told_as_a_piece() {
    let grid = PLAIN();
    let cube = grid.block(CUBE[0], CUBE[1]);
    let bar = grid.prism(&BAR, -1, 9);
    for operation in [Operation::Union, Operation::Intersection] {
        let pair = [&cube.body, &bar.body];
        let result = run_of(operation, pair);
        let [_, bar] = on_one_source(pair, 0);
        for x in [2.0, 6.0] {
            let of = edge_at(&grid, &bar, x, [-1.0, 9.0]);
            let piece = edge_at(&grid, result.body(), x, [0.0, 8.0]);
            let entry = result.report().entry(EntityRef::edge(piece));
            assert_eq!(entry, Some(&Entry::Piece(EntityRef::edge(of))));
            let fates = &result.report().fates()[&EntityRef::edge(of)];
            assert!(fates.contains(&Fate::InPieces), "{fates:?}");
        }
    }
}

// The faces of the first operand have parents, of the boolean that made it,
// and the arc that is an edge of it splits none of them.
#[test]
fn an_edge_of_a_result_lies_in_a_face() {
    for grid in grids() {
        let bar = grid.prism(&BAR, 2, 6);
        let notch = grid.block([3, 3, 6], [5, 5, 11]);
        let cut = Operand {
            body: made(Operation::Subtraction, [&bar, &notch]),
            cells: bar.cells.difference(&notch.cells),
        };
        let cube = grid.block(CUBE[0], CUBE[1]);
        assert_oracle([&cube, &cut], grid.unit, "a cut bar");
    }
}

#[test]
fn the_way_the_bodies_are_built_does_not_change_an_edge_in_a_face() {
    let grid = PLAIN();
    for which in 0..24 {
        let cube = Operand {
            body: super::touching::built(&world(), [0.0; 3], [8.0; 3], which).body,
            cells: DiagonalCells::block(CUBE[0], CUBE[1]),
        };
        let mut corners = BAR;
        corners.rotate_left(which % 4);
        let bar = grid.prism(&corners, 2, 6);
        assert_oracle([&cube, &bar], 1.0, &format!("built {which}"));
    }
}

// The straight side of the half drum's end and its rim join the same two
// vertices, and only the edge's ID tells them apart. The drum leans so that the
// end goes into the cube and the flat side out of it.
#[test]
fn the_piece_of_an_edge_is_not_another_edge_between_its_vertices() {
    let grid = PLAIN();
    let cube = grid.block(CUBE[0], CUBE[1]);
    let half = std::f64::consts::FRAC_1_SQRT_2;
    let lean = frame(&world(), [4.0, 4.0, 8.0], [0.0, half, half], RIGHT);
    let round = half_cylinder(2.0, 3.0, &lean, tolerance()).unwrap().body;
    let result = run_of(Operation::Intersection, [&cube.body, &round]);
    let [_, round] = on_one_source([&cube.body, &round], 0);
    let straight = round.edges().iter().find(|(_, edge)| {
        let curve = edge.curve();
        let start = curve.evaluate(curve.domain().start()).unwrap();
        curve.as_any().is::<Line>() && (start - p([6.0, 4.0, 8.0])).length() < T
    });
    let id = round.edges().id(straight.unwrap().0).unwrap();
    let entry = result.report().entry(EntityRef::edge(id));
    assert_eq!(entry, Some(&Entry::Kept));
    let found = measures(result.body(), 512.0)[0];
    assert!((found - 16.0 / 3.0).abs() < 1e-3, "{found}");
}

/// The prism of the profile with these corners, pushed by `by`.
fn extruded(corners: [[f64; 3]; 4], by: Vector3) -> Body {
    let curves = (0..4)
        .map(|i| Line::between(p(corners[i]), p(corners[(i + 1) % 4]), tolerance()).unwrap())
        .map(ProfileCurve::Line)
        .collect();
    let profile = Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
    let made = crate::extrude_solid(&profile, by, tolerance(), IdSource::new()).unwrap();
    on_one_source([made.body(), made.body()], 0)[0].duplicate()
}

// The side of an extruded block is a patch that ends at its sides, so the arc
// ends on the edge of the domain. A line through the two places rounds to just
// outside it for these sizes.
#[test]
fn an_arc_that_ends_on_the_edge_of_a_patch_is_drawn_inside_it() {
    let block = extruded(
        [
            [0.0, 0.0, 0.0],
            [0.0, 3.6, 0.0],
            [0.0, 3.6, 8.0],
            [0.0, 0.0, 8.0],
        ],
        Vector3::new(8.0, 0.0, 0.0),
    );
    let bar = extruded(
        [
            [3.0, -1.8, 8.0],
            [4.0, -1.8, 9.0],
            [5.0, -1.8, 8.0],
            [4.0, -1.8, 7.0],
        ],
        Vector3::new(0.0, 13.8, 0.0),
    );
    let expected = [
        (Operation::Union, false, 254.4),
        (Operation::Subtraction, false, 226.8),
        (Operation::Intersection, false, 3.6),
        (Operation::Subtraction, true, 24.0),
    ];
    for (operation, swapped, volume) in expected {
        let mut pair = [&block, &bar];
        if swapped {
            pair.reverse();
        }
        let result = run_of(operation, pair);
        let found = measures(result.body(), 512.0)[0];
        assert!((found - volume).abs() < 1e-6, "{operation:?}: {found}");
    }
}

// The vertices of the bar store more than the tolerance, so its far end, 1.5 of
// it off the top, is still on the cube. The edge of the result has to store how
// far the p-curve on the top is from it.
#[test]
fn an_edge_beyond_the_tolerance_from_a_face_stores_how_far_it_is() {
    let grid = PLAIN();
    let cube = grid.block(CUBE[0], CUBE[1]);
    for rise in [1.5 * T, -1.5 * T] {
        let mut bar = leaning(rise);
        let vertices: Vec<_> = bar.vertices().iter().map(|(vertex, _)| vertex).collect();
        for vertex in vertices {
            bar.set_vertex_tolerance(vertex, Some(3.0 * T)).unwrap();
        }
        for operation in OPERATIONS {
            for pair in [[&cube.body, &bar], [&bar, &cube.body]] {
                let result = run_of(operation, pair);
                let edges = result.body().edges().iter();
                let stored: Vec<f64> = edges.filter_map(|(_, edge)| edge.tolerance()).collect();
                assert_eq!(stored.len(), 2, "{operation:?}");
                for found in stored {
                    assert!((found / T - 1.5).abs() < 1e-9, "{operation:?}: {found}");
                }
            }
        }
    }
}

// The flat side and the wall of a half drum meet in two straight edges. Each is
// put in a face of a box that is turned to have the one on one side of it and
// the other on the other. The wall is not flat, so it is no arc.
#[test]
fn an_edge_of_a_cylinder_wall_in_a_face_that_it_crosses_is_still_refused() {
    let round = half_cylinder(5.0, 8.0, &world(), tolerance()).unwrap().body;
    let half = std::f64::consts::FRAC_1_SQRT_2;
    for x in [5.0_f64, -5.0] {
        let along = [half * x.signum(), half, 0.0];
        let to = frame(&world(), [x, 0.0, 0.0], UP, along);
        let side = boxed(&to, [-2.0, -2.0, 1.0], [0.0, 2.0, 3.0]);
        for operation in OPERATIONS {
            for pair in [[&side.body, &round], [&round, &side.body]] {
                match go(operation, pair, 0) {
                    Err(RunError::Refused(error)) => {
                        let fault = error.fault();
                        let on = matches!(fault, BooleanFault::EdgeOnFace { .. });
                        assert!(on, "{x} {operation:?}: {fault:?}");
                    }
                    other => panic!("{x} {operation:?}: {other:?}"),
                }
            }
        }
    }
}

/// The bar whose far end, at `y = 6`, is `rise` higher.
fn leaning(rise: f64) -> Body {
    let at = |[x, z]: [i32; 2]| p([f64::from(x), 2.0, f64::from(z)]);
    let curves = (0..4)
        .map(|i| Line::between(at(BAR[i]), at(BAR[(i + 1) % 4]), tolerance()).unwrap())
        .map(ProfileCurve::Line)
        .collect();
    let profile = Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
    let by = Vector3::new(0.0, 4.0, rise);
    let made = crate::extrude_solid(&profile, by, tolerance(), IdSource::new()).unwrap();
    on_one_source([made.body(), made.body()], 0)[0].duplicate()
}

/// That the operations on the cube and `bar` give the bodies of the exact case,
/// to what the lean moves.
#[track_caller]
fn assert_as_exact(bar: &Body, what: &str) {
    let grid = PLAIN();
    let cube = grid.block(CUBE[0], CUBE[1]);
    let inside = [6, 9, 5, 5, 1, 0];
    let outside = [14, 21, 10, 11, 1, 0];
    let expected = [
        (Operation::Union, false, outside, 528.0),
        (Operation::Subtraction, false, outside, 496.0),
        (Operation::Intersection, false, inside, 16.0),
        (Operation::Subtraction, true, inside, 16.0),
        (Operation::Union, true, outside, 528.0),
        (Operation::Intersection, true, inside, 16.0),
    ];
    for (operation, swapped, want, volume) in expected {
        let mut pair = [&cube.body, bar];
        if swapped {
            pair.reverse();
        }
        let result = match go(operation, pair, 0) {
            Ok(result) => result,
            Err(error) => panic!("{what} {operation:?} {swapped}: {error:?}"),
        };
        assert_eq!(
            counts(result.body()),
            want,
            "{what} {operation:?} {swapped}"
        );
        let found = measures(result.body(), 512.0)[0];
        assert!((found - volume).abs() < 1e-1, "{what}: {found}");
    }
}

#[test]
fn an_edge_strictly_within_the_tolerance_of_a_face_that_it_crosses_is_in_it() {
    let under = T * (1.0 - 1.0 / 1024.0);
    for rise in [0.0, 0.5 * T, 0.71 * T, 0.8 * T, under] {
        for rise in [rise, -rise] {
            assert_as_exact(&leaning(rise), &format!("one end {}", rise / T));
        }
    }
    let grid = PLAIN();
    for rise in [under, -under] {
        assert_as_exact(&grid.raised(&BAR, [2, 6], rise).body, "both ends");
    }
}

// From the tolerance on, the end is neither on the face nor clear of it.
#[test]
fn an_edge_the_tolerance_or_more_off_a_face_that_it_crosses_is_refused() {
    let grid = PLAIN();
    let cube = grid.block(CUBE[0], CUBE[1]);
    let over = T * (1.0 + 1.0 / 1024.0);
    for rise in [T, over, 2.0 * T] {
        for rise in [rise, -rise] {
            let both = grid.raised(&BAR, [2, 6], rise).body;
            for bar in [&leaning(rise), &both] {
                for operation in OPERATIONS {
                    for pair in [[&cube.body, bar], [bar, &cube.body]] {
                        let what = format!("{} {operation:?}", rise / T);
                        match go(operation, pair, 0) {
                            Err(RunError::Refused(error)) => {
                                let fault = error.fault();
                                let near = matches!(fault, BooleanFault::GuardBandViolation { .. });
                                assert!(near, "{what}: {fault:?}");
                            }
                            other => panic!("{what}: {other:?}"),
                        }
                    }
                }
            }
        }
    }
}

// The drum's seam is in the side of the box, which the wall crosses there.
#[test]
fn a_seam_in_a_face_that_it_crosses_is_still_refused() {
    let side = boxed(&world(), [-4.0, 0.0, 1.0], [4.0, 4.0, 3.0]);
    let round = drum(&world(), [0.0; 3], [2.0, 4.0], 0.0);
    for operation in OPERATIONS {
        for pair in [[&side.body, &round.body], [&round.body, &side.body]] {
            match go(operation, pair, 0) {
                Err(RunError::Refused(error)) => {
                    let fault = error.fault();
                    let on = matches!(fault, BooleanFault::EdgeOnFace { .. });
                    assert!(on, "{operation:?}: {fault:?}");
                }
                other => panic!("{operation:?}: {other:?}"),
            }
        }
    }
}
