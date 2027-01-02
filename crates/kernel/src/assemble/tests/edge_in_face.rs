//! Edges that lie in a face of the other body while the body crosses it
//! there, through `run`, against the quarter cells.

use super::end_to_end::{round_trip_at, totals};
use super::touching_edges::{CUBE, Grid, Operand, PLAIN, assert_oracle, go, grids, made};
use super::*;
use crate::boolean::run::RunError;
use crate::{BooleanFault, BooleanResult, EntityRef, Entry, Fate, Inventory};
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

/// The frame turned 45 degrees to one side or the other, at `(x, 0, 0)`, where
/// the flat side and the wall of a half drum of radius 5 meet in a straight
/// edge.
pub(super) fn at_side_of_half_drum(x: f64) -> Frame {
    let half = std::f64::consts::FRAC_1_SQRT_2;
    let along = [half * x.signum(), half, 0.0];
    frame(&world(), [x, 0.0, 0.0], UP, along)
}

// The wall edge is on an edge of the box too, which crosses the half drum there,
// and the two lean on one another.
#[test]
fn an_edge_of_a_cylinder_wall_in_a_face_that_it_crosses_is_still_refused() {
    let round = half_cylinder(5.0, 8.0, &world(), tolerance()).unwrap().body;
    for (x, [low, high]) in [(5.0, [0.0, 2.0]), (-5.0, [-2.0, 0.0])] {
        let side = boxed(&leaning_side(x), [-2.0, low, 1.0], [0.0, high, 3.0]);
        for fault in faults([&side.body, &round], &format!("{x}")) {
            assert!(
                matches!(fault, BooleanFault::EdgeOnFace { .. }),
                "{fault:?}"
            );
        }
    }
}

// Each straight edge of the half drum is put inside a face of a box that is
// turned to have the flat side on one side of it and the wall on the other.
#[test]
fn an_edge_of_a_wall_inside_a_flat_face_that_it_crosses_is_answered() {
    let round = half_cylinder(5.0, 8.0, &world(), tolerance()).unwrap().body;
    for x in [5.0_f64, -5.0] {
        let side = boxed(&at_side_of_half_drum(x), [-2.0, -2.0, 1.0], [0.0, 2.0, 3.0]);
        let what = format!("half drum at {x}");
        let found = answered([&side.body, &round], 1.0, &what);
        assert_identities(&found, [&side.body, &round], 1.0);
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

// The seam is on an edge of the box too, which crosses the wall there, and the
// two lean on one another.
#[test]
fn a_seam_in_a_face_that_it_crosses_is_still_refused() {
    let side = leaning_round(2.0 * tolerance().angular());
    let round = drum(&world(), [0.0; 3], [5.0, 8.0], 4.0_f64.atan2(3.0));
    for fault in faults([&side, &round.body], "seam on an edge") {
        assert!(
            matches!(fault, BooleanFault::EdgeOnFace { .. }),
            "{fault:?}"
        );
    }
}

#[test]
fn a_seam_inside_the_side_of_a_box_that_it_crosses_is_answered() {
    let side = boxed(&world(), [-4.0, 0.0, 1.0], [4.0, 4.0, 3.0]);
    let round = drum(&world(), [0.0; 3], [2.0, 4.0], 0.0);
    let found = answered([&side.body, &round.body], 1.0, "seam in a side");
    assert_identities(&found, [&side.body, &round.body], 1.0);
    assert_volume(found[0][1].1[0], 4.0 * PI, "half of the drum, 2 high");
}

/// The three units, each with the places near the origin.
fn units() -> impl Iterator<Item = (Frame, f64)> {
    [0.125, 1.0, 1000.0]
        .into_iter()
        .flat_map(|unit| near(unit).into_iter().map(move |to| (to, unit)))
}

/// The bodies of the three operations on `pair` in both orders and both build
/// orders: each is checked against its report and loaded again. The volume and
/// area of each, by order and operation, in units.
#[track_caller]
fn answered(pair: [&Body; 2], unit: f64, what: &str) -> [[(Counts, [f64; 2]); 3]; 2] {
    [0, 1].map(|order| {
        let pair = [pair[order], pair[1 - order]];
        OPERATIONS.map(|operation| {
            let [one, two] = [0, 1].map(|built| {
                let what = format!("{what} {order} {operation:?} built {built}");
                let result = match go(operation, pair, built) {
                    Ok(result) => result,
                    Err(error) => panic!("{what}: {error:?}"),
                };
                let body = result.body();
                let before = on_one_source(pair, built);
                let before = before.each_ref().map(Inventory::of);
                let checked = result.report().check(&before, &Inventory::of(body), 0);
                assert_eq!(checked, Ok(()), "{what}");
                round_trip_at(body, false, tolerance());
                let [volume, area] = measures(body, 600.0 * unit.powi(3));
                (counts(body), [volume / unit.powi(3), area / unit.powi(2)])
            });
            assert_eq!(one.0, two.0, "{what} {order} {operation:?}");
            one
        })
    })
}

/// The identities of volume and area between the results of [`answered`].
#[track_caller]
fn assert_identities(found: &[[(Counts, [f64; 2]); 3]; 2], [a, b]: [&Body; 2], unit: f64) {
    let [first, second] = [a, b].map(|body| measures(body, 600.0 * unit.powi(3)));
    let sum = [
        (first[0] + second[0]) / unit.powi(3),
        (first[1] + second[1]) / unit.powi(2),
    ];
    for (order, [union, common, less]) in found.iter().enumerate() {
        for i in 0..2 {
            let both = union.1[i] + common.1[i];
            assert!((both - sum[i]).abs() < 1e-5, "{order}: {both} {}", sum[i]);
        }
        let own = [first, second][order][0] / unit.powi(3);
        let rest = less.1[0] + common.1[0];
        assert!((rest - own).abs() < 1e-5, "{order}: {rest} {own}");
    }
}

/// A drum of radius 2 along y, from `y = from` to `to`, with its axis at
/// `(4, 8 + rise)` in `(x, z)` and its seam in the way `seam` of `(x, z)`.
fn lying(to: &Frame, unit: f64, [from, end]: [f64; 2], seam: [f64; 2], rise: f64) -> Body {
    let origin = [4.0 * unit, from * unit, 8.0 * unit + rise];
    let place = frame(to, origin, [0.0, 1.0, 0.0], [seam[0], 0.0, seam[1]]);
    let [radius, height] = [2.0 * unit, (end - from) * unit];
    cylinder(radius, height, &place, tolerance()).unwrap().body
}

fn cube_at(to: &Frame, unit: f64) -> Body {
    boxed(to, [0.0; 3], [8.0 * unit; 3]).body
}

// The same drum short of both ends only touches: the union would meet itself
// along the seam, the two share nothing, and each less the other is itself.
#[test]
fn a_drum_that_rests_on_its_seam_only_touches_the_cube() {
    let cube = cube_at(&world(), 1.0);
    let resting = lying(&world(), 1.0, [2.0, 6.0], [0.0, -1.0], 2.0);
    let cases = [
        (Operation::Union, false, None),
        (Operation::Intersection, false, Some(0.0)),
        (Operation::Subtraction, false, Some(512.0)),
        (Operation::Subtraction, true, Some(16.0 * PI)),
    ];
    for (operation, swapped, volume) in cases {
        let mut solids = [&cube, &resting];
        if swapped {
            solids.reverse();
        }
        let [first, second] = on_one_source(solids, 0);
        let options = crate::BooleanOptions::default().with_tolerance(tolerance());
        match (
            crate::boolean::run::run(operation, first, second, options),
            volume,
        ) {
            (Ok(made), Some(volume)) => {
                let [found, _] = measures(made.body(), 1000.0);
                assert_volume(found, volume, "resting");
            }
            (Err(crate::boolean::run::RunError::Refused(error)), None) => {
                let fault = error.fault();
                let not_manifold = matches!(fault, BooleanFault::NonManifoldResult { .. });
                assert!(not_manifold, "{fault:?}");
            }
            (found, _) => panic!("{operation:?} {swapped}: {found:?}"),
        }
    }
}

#[track_caller]
fn assert_volume(found: f64, want: f64, what: &str) {
    assert!((found - want).abs() < 1e-5, "{what}: {found} not {want}");
}

// The seam is in the top of the cube, and so is the other line of the wall,
// which splits the top without being an edge.
#[test]
fn a_drum_with_its_seam_in_a_face_that_it_crosses_gives_both_halves() {
    let notched = [12, 18, 9, 10, 1, 0];
    let half = [4, 6, 4, 4, 1, 0];
    for (to, unit) in units() {
        let cube = cube_at(&to, unit);
        for seam in [[1.0, 0.0], [-1.0, 0.0]] {
            let drum = lying(&to, unit, [2.0, 6.0], seam, 0.0);
            let what = format!("unit {unit} seam {seam:?}");
            let found = answered([&cube, &drum], unit, &what);
            assert_identities(&found, [&cube, &drum], unit);
            let [[union, common, less], [_, _, other]] = found;
            for ((counts, [volume, area]), want_counts, want) in [
                (union, notched, [512.0 + 8.0 * PI, 368.0 + 12.0 * PI]),
                (common, half, [8.0 * PI, 16.0 + 12.0 * PI]),
                (less, notched, [512.0 - 8.0 * PI, 368.0 + 12.0 * PI]),
                (other, half, [8.0 * PI, 16.0 + 12.0 * PI]),
            ] {
                assert_eq!(counts, want_counts, "{what}");
                assert_volume(volume, want[0], &what);
                assert_volume(area, want[1], &what);
            }
        }
    }
}

// The seam leaves the face, so it is cut at the sides of the cube and the
// piece of it in the top is the arc. With the seam at the top there is no
// contact, and the bodies have the same measures.
#[test]
fn a_seam_that_leaves_the_face_is_cut_there() {
    for (to, unit) in units() {
        let cube = cube_at(&to, unit);
        for seam in [[1.0, 0.0], [-1.0, 0.0], [0.0, 1.0]] {
            let drum = lying(&to, unit, [-1.0, 9.0], seam, 0.0);
            let what = format!("unit {unit} long, seam {seam:?}");
            let found = answered([&cube, &drum], unit, &what);
            assert_identities(&found, [&cube, &drum], unit);
            assert_volume(found[0][0].1[0], 512.0 + 24.0 * PI, &what);
            assert_volume(found[0][1].1[0], 16.0 * PI, &what);
            assert_volume(found[0][2].1[0], 512.0 - 16.0 * PI, &what);
        }
    }
}

/// How much of the drum of radius 5 is in `x` from 3 and `y` from 1 to 4, per
/// unit of height.
fn notch() -> f64 {
    let under = |y: f64| y / 2.0 * (25.0 - y * y).sqrt() + 12.5 * (y / 5.0).asin();
    under(4.0) - under(1.0) - 9.0
}

// The edge of the box at (3, 4) is a ruling of the wall, with the one face of
// the box there in the drum and the other out of it.
#[test]
fn a_box_edge_that_is_a_ruling_of_a_wall_that_it_crosses_gives_the_bodies() {
    let pocketed = [8, 12, 7, 8, 1, 0];
    let prism = [6, 9, 5, 5, 1, 0];
    for (to, unit) in units() {
        for seam in [2.0, PI, 4.0] {
            let round = drum(&to, [0.0; 3], [5.0 * unit, 8.0 * unit], seam).body;
            let at = |v: [f64; 3]| v.map(|x| x * unit);
            let block = boxed(&to, at([3.0, 1.0, 2.0]), at([6.0, 4.0, 6.0])).body;
            let what = format!("unit {unit} seam {seam}");
            let found = answered([&round, &block], unit, &what);
            assert_identities(&found, [&round, &block], unit);
            let [[union, common, less], [_, _, other]] = found;
            assert_eq!(union.0, [10, 15, 8, 9, 1, 0], "{what}");
            assert_eq!(common.0, prism, "{what}");
            assert_eq!(less.0, pocketed, "{what}");
            assert_eq!(other.0, [8, 12, 6, 6, 1, 0], "{what}");
            assert_volume(common.1[0], 4.0 * notch(), &what);

            let long = boxed(&to, at([3.0, 1.0, -1.0]), at([6.0, 4.0, 9.0])).body;
            let found = answered([&round, &long], unit, &format!("{what} long"));
            assert_identities(&found, [&round, &long], unit);
            assert_volume(found[0][1].1[0], 8.0 * notch(), &what);
        }
    }
}

// Each seam of two upright drums is where the other's wall crosses it.
#[test]
fn a_seam_that_is_a_ruling_of_another_wall_that_it_crosses_gives_the_bodies() {
    let lens = 50.0 * 0.6_f64.acos() - 24.0;
    let [first, second] = [4.0_f64.atan2(3.0), 4.0_f64.atan2(-3.0)];
    for (to, unit) in units() {
        for (one, two) in [(first, 2.0), (first, -second), (2.0, second)] {
            let a = drum(&to, [0.0; 3], [5.0 * unit, 8.0 * unit], one).body;
            let low = [6.0 * unit, 0.0, -unit];
            let b = drum(&to, low, [5.0 * unit, 10.0 * unit], two).body;
            let what = format!("unit {unit} seams {one} {two}");
            let found = answered([&a, &b], unit, &what);
            assert_identities(&found, [&a, &b], unit);
            assert_volume(found[0][1].1[0], 8.0 * lens, &what);
        }
    }
}

#[test]
fn a_seam_strictly_within_the_tolerance_of_a_face_that_it_crosses_is_in_it() {
    let under = T * (1.0 - 1.0 / 1024.0);
    let cube = cube_at(&world(), 1.0);
    for rise in [0.5 * T, under] {
        for rise in [rise, -rise] {
            let drum = lying(&world(), 1.0, [2.0, 6.0], [1.0, 0.0], rise);
            let what = format!("{}", rise / T);
            let found = answered([&cube, &drum], 1.0, &what);
            assert_eq!(found[0][2].0, [12, 18, 9, 10, 1, 0], "{what}");
            let volume = found[0][2].1[0];
            assert!(
                (volume - (512.0 - 8.0 * PI)).abs() < 1e-1,
                "{what}: {volume}"
            );
        }
    }
}

/// The fault of each of the six calls on `pair`.
#[track_caller]
pub(super) fn faults(pair: [&Body; 2], what: &str) -> Vec<BooleanFault> {
    let mut found = Vec::new();
    for operation in OPERATIONS {
        for pair in [pair, [pair[1], pair[0]]] {
            match go(operation, pair, 0) {
                Err(RunError::Refused(error)) => found.push(error.fault().clone()),
                other => panic!("{what} {operation:?}: {other:?}"),
            }
        }
    }
    found
}

#[test]
fn a_seam_the_tolerance_or_more_off_a_face_that_it_crosses_is_refused() {
    let cube = cube_at(&world(), 1.0);
    for rise in [T, T * (1.0 + 1.0 / 1024.0), 2.0 * T] {
        for rise in [rise, -rise] {
            let drum = lying(&world(), 1.0, [2.0, 6.0], [1.0, 0.0], rise);
            for fault in faults([&cube, &drum], &format!("{}", rise / T)) {
                let near = matches!(fault, BooleanFault::GuardBandViolation { .. });
                assert!(near, "{}: {fault:?}", rise / T);
            }
        }
    }
}

// A crossing along an edge of each that lean on a wall is not solved, and a drum
// that rests on its seam touches the face along a tangent.
#[test]
fn a_ruling_on_an_edge_of_both_and_a_seam_that_rests_on_a_face_are_refused() {
    let at = |seam| drum(&world(), [0.0; 3], [5.0, 8.0], seam).body;
    let block = leaning_round(2.0 * tolerance().angular());
    for fault in faults([&at(4.0_f64.atan2(3.0)), &block], "edge on seam") {
        assert!(
            matches!(fault, BooleanFault::EdgeOnFace { .. }),
            "{fault:?}"
        );
    }
    // A hole through the cube comes up to the line from one side, where the
    // top is then a point wide, which is not answered yet.
    let place = frame(&world(), [5.5, 4.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let hole = cylinder(1.5, 10.0, &place, tolerance()).unwrap().body;
    let [whole, hole] = on_one_source([&cube_at(&world(), 1.0), &hole], 0);
    let options = crate::BooleanOptions::default().with_tolerance(tolerance());
    let plate = crate::boolean::run::run(Operation::Subtraction, whole, hole, options);
    let plate = plate.unwrap().into_body();
    let resting = lying(&world(), 1.0, [2.0, 6.0], [0.0, -1.0], 2.0);
    for fault in faults([&plate, &resting], "resting") {
        let tangent = matches!(fault, BooleanFault::TangentContact { .. });
        assert!(tangent, "{fault:?}");
    }
}

// Two walls of one radius cross along two ellipses, and one of the drums is
// cut off along one of them, as at a mitred pipe joint. An edge that is not
// straight is no arc.
#[test]
fn a_mitred_drum_that_crosses_another_along_its_ellipse_is_refused() {
    let along = |axis: [f64; 3], side: [f64; 3], from: [f64; 3]| {
        let place = frame(&world(), from, axis, side);
        cylinder(2.0, 16.0, &place, tolerance()).unwrap().body
    };
    let upright = along(UP, RIGHT, [0.0, 0.0, -8.0]);
    let level = along(RIGHT, UP, [-8.0, 0.0, 0.0]);
    let half = std::f64::consts::FRAC_1_SQRT_2;
    let slant = frame(&world(), [0.0; 3], [-half, 0.0, half], [half, 0.0, half]);
    let above = boxed(&slant, [-20.0, -20.0, 0.0], [20.0, 20.0, 20.0]);
    let mitred = match go(Operation::Subtraction, [&upright, &above.body], 0) {
        Ok(result) => result.body().duplicate(),
        Err(error) => panic!("{error:?}"),
    };
    for fault in faults([&mitred, &level], "mitred") {
        let refused = matches!(fault, BooleanFault::EdgeOnFace { .. });
        assert!(refused, "{fault:?}");
    }
}

/// The box with an edge on the ruling at `(3, 4)` of the drum of radius 5, but
/// with that edge leaning round the wall by `angle`.
pub(super) fn leaning_round(angle: f64) -> Body {
    let by = Vector3::new(-0.8, 0.6, 0.0) * (4.0 * angle);
    let corners = [[3.0, 1.0], [6.0, 1.0], [6.0, 4.0], [3.0, 4.0]];
    let at = corners.map(|[x, y]| p([x, y, 2.0]) - by * 0.5);
    let curves = (0..4)
        .map(|i| Line::between(at[i], at[(i + 1) % 4], tolerance()).unwrap())
        .map(ProfileCurve::Line)
        .collect();
    let profile = Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
    let up = by + Vector3::new(0.0, 0.0, 4.0);
    let made = crate::extrude_solid(&profile, up, tolerance(), IdSource::new()).unwrap();
    on_one_source([made.body(), made.body()], 0)[0].duplicate()
}

/// A drum of radius 2 along y with its seam in the top of the cube, but with
/// the far end of the seam higher by the `angle` it leans at.
fn leaning_out(angle: f64) -> Body {
    let origin = [4.0, 2.0, 8.0 - 2.0 * angle];
    let place = frame(&world(), origin, [0.0, 1.0, angle], RIGHT);
    cylinder(2.0, 4.0, &place, tolerance()).unwrap().body
}

#[track_caller]
fn assert_edge_on_face(pair: [&Body; 2], what: &str) {
    for fault in faults(pair, what) {
        let refused = matches!(fault, BooleanFault::EdgeOnFace { .. });
        assert!(refused, "{what}: {fault:?}");
    }
}

// An edge that leans on a wall, or out of a face where the faces beside it are
// curved, is solved only where it runs along the face. Exactly the angular
// tolerance is not tested: the lean is rounded either way there.
#[test]
fn a_leaning_edge_on_a_wall_is_taken_strictly_within_the_angular_tolerance() {
    let round = drum(&world(), [0.0; 3], [5.0, 8.0], PI).body;
    let angle = tolerance().angular();
    for lean in [0.5, 1.0 - 1.0 / 1024.0] {
        for lean in [lean, -lean] {
            let what = format!("{lean}");
            let found = answered([&round, &leaning_round(lean * angle)], 1.0, &what);
            let common = found[0][1].1[0];
            assert!((common - 4.0 * notch()).abs() < 1e-5, "{what}: {common}");
        }
    }
    // Then by parts of the tolerance over the length of the edge, which is 4.
    let far = [1.0 / 16.0, 0.75, 10.0].map(|of| of * T / 4.0);
    for lean in [(1.0 + 1.0 / 1024.0) * angle].into_iter().chain(far) {
        for lean in [lean, -lean] {
            assert_edge_on_face([&round, &leaning_round(lean)], &format!("{lean:e}"));
        }
    }
}

#[test]
fn a_leaning_seam_in_a_face_is_taken_strictly_within_the_angular_tolerance() {
    let cube = cube_at(&world(), 1.0);
    let angle = tolerance().angular();
    for lean in [0.5, 1.0 - 1.0 / 1024.0] {
        for lean in [lean, -lean] {
            let what = format!("{lean}");
            let found = answered([&cube, &leaning_out(lean * angle)], 1.0, &what);
            assert_volume(found[0][1].1[0], 8.0 * PI, &what);
        }
    }
    let far = [1.0 / 16.0, 0.75, 1.5].map(|of| of * T / 4.0);
    for lean in [(1.0 + 1.0 / 1024.0) * angle].into_iter().chain(far) {
        for lean in [lean, -lean] {
            assert_edge_on_face([&cube, &leaning_out(lean)], &format!("{lean:e}"));
        }
    }
}

/// [`at_side_of_half_drum`] tilted by twice the angular tolerance out of the
/// flat side, about the place at `z = 2`.
fn leaning_side(x: f64) -> Frame {
    let lean = 2.0 * tolerance().angular();
    let to = at_side_of_half_drum(x);
    let out = to.x_axis();
    let origin = to.origin() - out * (2.0 * lean);
    let z = to.z_axis() + out * lean;
    Frame::new(origin, z, to.x_axis(), tolerance()).unwrap()
}

// The straight edges of a half drum have the flat side on one hand and the wall
// on the other, so the face that leans from one is that of the box.
#[test]
fn an_edge_of_a_wall_that_leans_off_a_flat_face_is_refused() {
    let round = half_cylinder(5.0, 8.0, &world(), tolerance()).unwrap().body;
    for x in [5.0_f64, -5.0] {
        let side = boxed(&leaning_side(x), [-2.0, -2.0, 1.0], [0.0, 2.0, 3.0]);
        assert_edge_on_face([&side.body, &round], &format!("half drum at {x}"));
    }
}

// The edge of the box is moved square to the wall, out of the drum and into it.
// Exactly the tolerance off is not tested: the distance rounds either way there.
#[test]
fn an_edge_near_a_wall_that_it_crosses_is_on_it_strictly_within_the_tolerance() {
    let round = drum(&world(), [0.0; 3], [5.0, 8.0], PI).body;
    let at = |off: f64| {
        let [x, y] = [3.0 + 0.6 * off * T, 4.0 + 0.8 * off * T];
        boxed(&world(), [x, 1.0, 2.0], [6.0, y, 6.0]).body
    };
    for off in [0.5, 1.0 - 1.0 / 1024.0] {
        for off in [off, -off] {
            let what = format!("{off}");
            let found = answered([&round, &at(off)], 1.0, &what);
            let common = found[0][1].1[0];
            assert!((common - 4.0 * notch()).abs() < 1e-1, "{what}: {common}");
        }
    }
    for off in [1.0 + 1.0 / 1024.0, 2.0] {
        for off in [off, -off] {
            for fault in faults([&round, &at(off)], &format!("{off}")) {
                let near = matches!(fault, BooleanFault::GuardBandViolation { .. });
                assert!(near, "{off}: {fault:?}");
            }
        }
    }
}
