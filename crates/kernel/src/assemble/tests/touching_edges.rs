//! Edges that run along a face or an edge of the other body and touch it there
//! without crossing, through `run`, against the quarter cells and, on the wall
//! of a drum, against volumes.

use super::edge_in_face::faults;
use super::edge_on_edge::pushed;
use super::end_to_end::{round_trip_at, totals};
use super::*;
use crate::boolean::run::{RunError, run};
use crate::{BooleanFault, BooleanOptions, BooleanResult, Inventory};
use construct::{Profile, ProfileCurve};
use geometry::Line;
use test_bodies::diagonal_cells::DiagonalCells;

/// Where the grid of the quarter cells is, and the length of its unit.
#[derive(Clone, Copy)]
pub(super) struct Grid {
    pub(super) to: Frame,
    pub(super) unit: f64,
}

pub(super) const PLAIN: fn() -> Grid = || Grid {
    to: world(),
    unit: 1.0,
};

/// Every grid the bodies are tried on: as given and turned, at three units.
pub(super) fn grids() -> impl Iterator<Item = Grid> {
    [0.125, 1.0, 1000.0]
        .into_iter()
        .flat_map(|unit| near(unit).into_iter().map(move |to| Grid { to, unit }))
}

/// A body and the same as quarter cells.
pub(super) struct Operand {
    pub(super) body: Body,
    pub(super) cells: DiagonalCells,
}

impl Grid {
    pub(super) fn point(&self, [x, y, z]: [f64; 3]) -> Point3 {
        let way = self.to.x_axis() * x + self.to.y_axis() * y + self.to.z_axis() * z;
        self.to.origin() + way * self.unit
    }

    pub(super) fn block(&self, low: [i32; 3], high: [i32; 3]) -> Operand {
        let at = |c: [i32; 3]| c.map(|x| f64::from(x) * self.unit);
        Operand {
            body: boxed(&self.to, at(low), at(high)).body,
            cells: DiagonalCells::block(low, high),
        }
    }

    /// The polygon with these `[x, z]` corners from `y = from` to `y = to`,
    /// with its edges in the order of the corners.
    pub(super) fn prism(&self, corners: &[[i32; 2]], from: i32, to: i32) -> Operand {
        self.raised(corners, [from, to], 0.0)
    }

    /// The same, with the body `rise` further along z than its cells.
    pub(super) fn raised(&self, corners: &[[i32; 2]], [from, to]: [i32; 2], rise: f64) -> Operand {
        let at = |i: usize| {
            let [x, z] = corners[i % corners.len()].map(f64::from);
            self.point([x, f64::from(from), z + rise / self.unit])
        };
        let curves = (0..corners.len())
            .map(|i| Line::between(at(i), at(i + 1), tolerance()).unwrap())
            .map(ProfileCurve::Line)
            .collect();
        let profile = Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
        let by = self.to.y_axis() * (f64::from(to - from) * self.unit);
        let made = crate::extrude_solid(&profile, by, tolerance(), IdSource::new()).unwrap();
        Operand {
            body: on_one_source([made.body(), made.body()], 0)[0].duplicate(),
            cells: DiagonalCells::prism(corners, from, to).unwrap(),
        }
    }
}

pub(super) fn go(
    operation: Operation,
    [first, second]: [&Body; 2],
    built: usize,
) -> Result<BooleanResult, RunError> {
    let [first, second] = on_one_source([first, second], built);
    let options = BooleanOptions::default().with_tolerance(tolerance());
    run(operation, first, second, options)
}

fn of_cells(operation: Operation, [a, b]: [&DiagonalCells; 2]) -> DiagonalCells {
    match operation {
        Operation::Union => a.union(b),
        Operation::Intersection => a.intersection(b),
        Operation::Subtraction => a.difference(b),
    }
}

/// That `result` of these operands is what the cells have, with its report, and
/// is loaded from what it saves.
#[track_caller]
pub(super) fn assert_cells(
    result: &BooleanResult,
    operands: [&Body; 2],
    want: &DiagonalCells,
    (built, unit): (usize, f64),
    what: &str,
) {
    let body = result.body();
    let [.., shells, _] = counts(body);
    assert_eq!(shells, want.lumps(), "{what}");
    let found = totals(body, unit);
    let cells = [want.volume(), want.area(), want.boundary_euler() as f64];
    for (found, want) in found.into_iter().zip(cells) {
        assert!((found - want).abs() < 1e-6, "{what}: {found} not {want}");
    }
    let before = on_one_source(operands, built);
    let before = before.each_ref().map(Inventory::of);
    let checked = result.report().check(&before, &Inventory::of(body), 0);
    assert_eq!(checked, Ok(()), "{what}");
    round_trip_at(body, false, tolerance());
}

/// The three operations in both orders of the operands and of their building:
/// the body that the cells have, or a refusal where that would touch itself.
#[track_caller]
pub(super) fn assert_oracle([a, b]: [&Operand; 2], unit: f64, what: &str) {
    for [one, two] in [[a, b], [b, a]] {
        for operation in OPERATIONS {
            let want = of_cells(operation, [&one.cells, &two.cells]);
            for built in [0, 1] {
                let what = format!("{what}: {operation:?} built {built}");
                let operands = [&one.body, &two.body];
                match go(operation, operands, built) {
                    Ok(result) => {
                        assert!(want.is_manifold(), "{what}: a body");
                        assert_cells(&result, operands, &want, (built, unit), &what);
                    }
                    Err(RunError::Refused(error)) => {
                        let fault = error.fault();
                        let right = matches!(fault, BooleanFault::NonManifoldResult { .. });
                        assert!(right && !want.is_manifold(), "{what}: {fault:?}");
                    }
                    Err(error) => panic!("{what}: {error:?}"),
                }
            }
        }
    }
}

#[track_caller]
pub(super) fn made(operation: Operation, [a, b]: [&Operand; 2]) -> Body {
    match go(operation, [&a.body, &b.body], 0) {
        Ok(result) => result.body().duplicate(),
        Err(error) => panic!("{operation:?}: {error:?}"),
    }
}

/// The two names of a result that would touch itself.
#[track_caller]
fn touching_names(operation: Operation, [a, b]: [&Operand; 2]) -> Vec<&'static str> {
    match go(operation, [&a.body, &b.body], 0) {
        Err(RunError::Refused(error)) => match error.fault() {
            BooleanFault::NonManifoldResult { at } => at
                .iter()
                .map(|entity| match entity.kind {
                    crate::Kind::Face => "face",
                    crate::Kind::Edge => "edge",
                    _ => "other",
                })
                .collect(),
            fault => panic!("{operation:?}: {fault:?}"),
        },
        other => panic!("{operation:?}: {other:?}"),
    }
}

#[track_caller]
pub(super) fn assert_edge_on_face([a, b]: [&Operand; 2]) {
    for pair in [[a, b], [b, a]] {
        for operation in OPERATIONS {
            match go(operation, pair.map(|o| &o.body), 0) {
                Err(RunError::Refused(error)) => {
                    let fault = error.fault();
                    let right = matches!(fault, BooleanFault::EdgeOnFace { .. });
                    assert!(right, "{operation:?}: {fault:?}");
                }
                other => panic!("{operation:?}: {other:?}"),
            }
        }
    }
}

pub(super) const CUBE: [[i32; 3]; 2] = [[0; 3], [8; 3]];

/// A square standing on its edge from `(4, 2, 8)` to `(4, 6, 8)`.
const DIAMOND: [[i32; 2]; 4] = [[4, 8], [6, 10], [4, 12], [2, 10]];

/// A bar under the top of the cube whose ridge is at `x = 4, z = 8`.
const RIDGE: [[i32; 2]; 3] = [[4, 8], [2, 6], [6, 6]];

#[test]
fn boxes_that_share_part_of_an_edge_line_are_subtracted_and_intersected() {
    for grid in grids() {
        let cube = grid.block(CUBE[0], CUBE[1]);
        let other = grid.block([8, 2, 8], [12, 6, 12]);
        assert_oracle([&cube, &other], grid.unit, "edge line");
    }
    let grid = PLAIN();
    let cube = grid.block(CUBE[0], CUBE[1]);
    let other = grid.block([8, 2, 8], [12, 6, 12]);
    let less = made(Operation::Subtraction, [&cube, &other]);
    assert_eq!(counts(&less), [10, 14, 6, 6, 1, 0]);
    let rest = made(Operation::Subtraction, [&other, &cube]);
    assert_eq!(counts(&rest), BOX);
    let both = made(Operation::Intersection, [&cube, &other]);
    assert_eq!(counts(&both), NOTHING);
    let names = touching_names(Operation::Union, [&cube, &other]);
    assert_eq!(names, ["edge", "edge"]);
}

#[test]
fn a_prism_on_its_edge_in_the_middle_of_a_face_only_touches_it() {
    for grid in grids() {
        let cube = grid.block(CUBE[0], CUBE[1]);
        let prism = grid.prism(&DIAMOND, 2, 6);
        assert_oracle([&cube, &prism], grid.unit, "on its edge");
    }
    let grid = PLAIN();
    let cube = grid.block(CUBE[0], CUBE[1]);
    let prism = grid.prism(&DIAMOND, 2, 6);
    assert_eq!(counts(&made(Operation::Subtraction, [&cube, &prism])), BOX);
    let names = touching_names(Operation::Union, [&cube, &prism]);
    assert_eq!(names, ["face", "edge"]);
}

// The faces and edges of both bodies have other IDs in every way of building
// them, and the face that is touched may or may not be one of those that place
// the cube.
#[test]
fn the_way_the_bodies_are_built_does_not_change_the_answer() {
    let grid = PLAIN();
    for which in 0..24 {
        let cube = Operand {
            body: super::touching::built(&world(), [0.0; 3], [8.0; 3], which).body,
            cells: DiagonalCells::block(CUBE[0], CUBE[1]),
        };
        let mut corners = DIAMOND;
        corners.rotate_left(which % 4);
        let prism = grid.prism(&corners, 2, 6);
        assert_oracle([&cube, &prism], 1.0, &format!("built {which}"));
    }
}

// Both ends of the ridge are on arcs, so no vertex tells that the top and the
// ridge would both be kept.
#[test]
fn a_ridge_that_reaches_a_face_from_inside_touches_it() {
    for grid in grids() {
        let cube = grid.block(CUBE[0], CUBE[1]);
        let bar = grid.prism(&RIDGE, -1, 9);
        assert_oracle([&cube, &bar], grid.unit, "ridge");
    }
    let grid = PLAIN();
    let cube = grid.block(CUBE[0], CUBE[1]);
    let bar = grid.prism(&RIDGE, -1, 9);
    let names = touching_names(Operation::Subtraction, [&cube, &bar]);
    assert_eq!(names, ["face", "edge"]);
    let common = made(Operation::Intersection, [&cube, &bar]);
    assert_eq!(counts(&common), [6, 9, 5, 5, 1, 0]);
    let union = made(Operation::Union, [&cube, &bar]);
    assert_eq!(counts(&union)[..3], [20, 32, 14]);
    let rest = made(Operation::Subtraction, [&bar, &cube]);
    assert_eq!(counts(&rest), [12, 18, 10, 10, 2, 0]);
}

/// The solid with an L for its cross-section, whose inner edge is at
/// `x = 4, z = 4`.
const L_BLOCK: [[i32; 2]; 6] = [[0, 0], [8, 0], [8, 4], [4, 4], [4, 8], [0, 8]];

// The union keeps nothing of the box, and a subtraction would keep four sides
// at the inner edge.
#[test]
fn a_box_in_the_inner_edge_of_a_block_touches_it_from_inside() {
    for grid in grids() {
        let block = grid.prism(&L_BLOCK, 0, 8);
        let inner = grid.block([2, 2, 2], [4, 6, 4]);
        assert_oracle([&block, &inner], grid.unit, "inner edge");
    }
    let grid = PLAIN();
    let block = grid.prism(&L_BLOCK, 0, 8);
    let inner = grid.block([2, 2, 2], [4, 6, 4]);
    let names = touching_names(Operation::Subtraction, [&block, &inner]);
    assert_eq!(names, ["edge", "edge"]);
}

/// A U whose arms run along x, with an inner edge at `x = 4, z = 2`.
const U_BLOCK: [[i32; 2]; 8] = [
    [0, 0],
    [0, 8],
    [8, 8],
    [8, 6],
    [4, 6],
    [4, 2],
    [8, 2],
    [8, 0],
];

/// A square bar with a face through `x = 4, z = 2` and a corner in the block.
const SLANTED: [[i32; 2]; 4] = [[3, 3], [5, 5], [7, 3], [5, 1]];

// Past an end of the block the face that slopes is split by it, and the edge
// still runs inside one of its pieces.
#[test]
fn a_bar_that_touches_an_inner_edge_and_runs_past_the_block_is_answered() {
    for grid in grids() {
        let block = grid.prism(&U_BLOCK, 0, 8);
        for [from, to] in [[5, 9], [-1, 5], [-1, 9]] {
            let bar = grid.prism(&SLANTED, from, to);
            assert_oracle([&block, &bar], grid.unit, &format!("bar {from} to {to}"));
        }
    }
}

// The edge at x = 4 runs over the top of the plate, then along an edge of it,
// then past the plate, so two touching stretches share a vertex.
#[test]
fn an_edge_over_a_face_and_then_along_its_edge_touches_both() {
    for grid in grids() {
        let mut plate = grid.block([0, 0, 0], [4, 8, 2]);
        let foot = grid.block([0, 0, 0], [8, 4, 2]);
        plate.cells = plate.cells.union(&foot.cells);
        let l = [[0, 0], [8, 0], [8, 4], [4, 4], [4, 8], [0, 8]];
        plate.body = l_plate(&grid, &l);
        let square = grid.prism(&[[4, 2], [6, 4], [4, 6], [2, 4]], 2, 10);
        assert_oracle([&plate, &square], grid.unit, "face then edge");
    }
}

/// The polygon with these `[x, y]` corners, 2 up from the grid's floor.
fn l_plate(grid: &Grid, corners: &[[i32; 2]]) -> Body {
    let at = |i: usize| {
        let [x, y] = corners[i % corners.len()];
        grid.point([x, y, 0].map(f64::from))
    };
    let curves = (0..corners.len())
        .map(|i| Line::between(at(i), at(i + 1), tolerance()).unwrap())
        .map(ProfileCurve::Line)
        .collect();
    let profile = Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
    let by = grid.to.z_axis() * (2.0 * grid.unit);
    let made = crate::extrude_solid(&profile, by, tolerance(), IdSource::new()).unwrap();
    on_one_source([made.body(), made.body()], 0)[0].duplicate()
}

// The prism's edge on the straight edge of the half drum at x = 5 crosses there,
// edge on edge, and its corner at x = 1 only touches the flat side. The two that
// cross lean on one another by more than the angular tolerance.
#[test]
fn a_crossing_stretch_beside_a_touching_one_is_refused() {
    let round = test_bodies::half_cylinder(5.0, 8.0, &world(), tolerance());
    let round = round.unwrap().body;
    let prism = hooked(2.0 * tolerance().angular());
    for fault in faults([&prism, &round], "hook") {
        let refused = matches!(fault, BooleanFault::EdgeOnFace { .. });
        assert!(refused, "{fault:?}");
    }
}

// The same without the lean.
#[test]
fn a_crossing_along_two_edges_is_answered_beside_a_touching_stretch() {
    let round = test_bodies::half_cylinder(5.0, 8.0, &world(), tolerance());
    let round = round.unwrap().body;
    let prism = hooked(0.0);
    // Above the flat side the prism has a triangle of area 2, and is 2 high.
    let drum = 100.0 * std::f64::consts::PI;
    for operation in OPERATIONS {
        for pair in [[&prism, &round], [&round, &prism]] {
            match go(operation, pair, 0) {
                Ok(result) => {
                    assert!(operation != Operation::Union);
                    let volume = match operation {
                        Operation::Intersection => 4.0,
                        _ if std::ptr::eq(pair[0], &prism) => 36.0,
                        _ => drum - 4.0,
                    };
                    let found = measures(result.body(), 512.0)[0];
                    assert!((found - volume).abs() < 1e-5, "{operation:?}: {found}");
                }
                // The corner reaches the flat side from outside.
                Err(RunError::Refused(error)) => {
                    let fault = error.fault();
                    let right = matches!(fault, BooleanFault::NonManifoldResult { .. });
                    assert!(right && operation == Operation::Union, "{fault:?}");
                }
                Err(error) => panic!("{operation:?}: {error:?}"),
            }
        }
    }
}

/// A prism with its edge at `(5, 0)` leaning in `x` by `lean`, and one at
/// `(1, 0)` that reaches `y = 0` from below.
fn hooked(lean: f64) -> Body {
    let corners = [
        [5.0, 0.0],
        [3.0, 2.0],
        [3.0, -2.0],
        [1.0, 0.0],
        [1.0, -4.0],
        [7.0, -4.0],
    ];
    let low = corners.map(|[x, y]| [x - lean, y, 1.0]);
    pushed(&PLAIN(), &low, [2.0 * lean, 0.0, 2.0])
}

// A face of the wedge is on each side of the top: it crosses the top inside it,
// which is an arc, and only touches the plate's edge. The sunk prism crosses the
// cube's top along two edges.
#[test]
fn a_crossing_stretch_inside_a_face_is_answered_beside_a_touching_one() {
    let grid = PLAIN();
    let mut plate = grid.block([0, 0, 0], [4, 8, 2]);
    plate.cells = plate.cells.union(&grid.block([0, 0, 0], [8, 4, 2]).cells);
    plate.body = l_plate(&grid, &[[0, 0], [8, 0], [8, 4], [4, 4], [4, 8], [0, 8]]);
    let wedge = grid.prism(&[[4, 2], [6, 4], [6, 0]], 2, 10);
    assert_oracle([&plate, &wedge], 1.0, "beside a touching one");
    let cube = grid.block(CUBE[0], CUBE[1]);
    let sunk = grid.prism(&[[4, 6], [6, 8], [4, 10], [2, 8]], 2, 6);
    assert_oracle([&cube, &sunk], 1.0, "sunk to its middle");
}

// The first boolean leaves two vertices in the middle of a straight edge of the
// cube, and a slope of the second tool holds that edge.
#[test]
fn an_edge_with_vertices_in_its_middle_touches_a_face_of_the_next_operand() {
    for grid in grids() {
        let cube = grid.block(CUBE[0], CUBE[1]);
        let other = grid.block([8, 2, 8], [12, 6, 12]);
        let cut = Operand {
            body: made(Operation::Subtraction, [&cube, &other]),
            cells: cube.cells.difference(&other.cells),
        };
        assert_eq!(counts(&cut.body), [10, 14, 6, 6, 1, 0]);
        let slope = grid.prism(&[[6, 10], [10, 6], [10, 10]], -1, 9);
        assert_oracle([&cut, &slope], grid.unit, "slope on a cut edge");
        let again = grid.block([8, 1, 8], [12, 7, 12]);
        assert_oracle([&cut, &again], grid.unit, "box on a cut edge");
    }
}

// Over the face or sunk into it by less than the tolerance, the edge is in it,
// and the faces that slope from a sunk edge meet the top within the guard band.
#[test]
fn an_edge_strictly_within_the_tolerance_of_a_face_gives_the_bodies_of_one_on_it() {
    let grid = PLAIN();
    let cube = grid.block(CUBE[0], CUBE[1]);
    let under = T * (1.0 - 1.0 / 1024.0);
    for rise in [0.0, 0.5 * T, under, -0.5 * T, -under] {
        let prism = grid.raised(&DIAMOND, [2, 6], rise);
        let less = made(Operation::Subtraction, [&cube, &prism]);
        assert_eq!(counts(&less), BOX, "{rise}");
        let rest = made(Operation::Subtraction, [&prism, &cube]);
        assert_eq!(counts(&rest), BOX, "{rise}");
        let both = made(Operation::Intersection, [&cube, &prism]);
        assert_eq!(counts(&both), NOTHING, "{rise}");
        let names = touching_names(Operation::Union, [&cube, &prism]);
        assert_eq!(names.len(), 2, "{rise}");
    }
}

// From the tolerance on, it is no contact: over the face the two are apart, and
// sunk into it the prism would cut a sliver too narrow for its vertices.
#[test]
fn an_edge_the_tolerance_or_more_off_a_face_is_not_in_it() {
    let grid = PLAIN();
    let cube = grid.block(CUBE[0], CUBE[1]);
    for off in [T, T * (1.0 + 1.0 / 1024.0)] {
        let over = grid.raised(&DIAMOND, [2, 6], off);
        let union = made(Operation::Union, [&cube, &over]);
        assert_eq!(counts(&union)[4], 2, "{off}");
        let sunk = grid.raised(&DIAMOND, [2, 6], -off);
        match go(Operation::Union, [&cube.body, &sunk.body], 0) {
            Err(RunError::Refused(error)) => {
                let fault = error.fault();
                let near = matches!(fault, BooleanFault::GuardBandViolation { .. });
                assert!(near, "{off}: {fault:?}");
            }
            other => panic!("{off}: {other:?}"),
        }
    }
}

// A wedge so flat that, with its edge T/2 under the top, its sloping face meets
// the top further from the edge than the guard band, or just not.
#[test]
fn a_face_that_meets_the_other_far_from_a_contact_is_refused() {
    let grid = PLAIN();
    let cube = grid.block(CUBE[0], CUBE[1]);
    for (off, refused) in [(99.0 * T, false), (101.0 * T, true)] {
        let slope = 0.5 * T / off;
        let at = |x: f64, z: f64| p([x, 2.0, z]);
        let low = 8.0 - 0.5 * T;
        let corners = [at(2.0, low), at(6.0, low + 4.0 * slope), at(4.0, low + 4.0)];
        let curves = (0..3)
            .map(|i| Line::between(corners[i], corners[(i + 1) % 3], tolerance()).unwrap())
            .map(ProfileCurve::Line)
            .collect();
        let profile = Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
        let by = Vector3::new(0.0, 4.0, 0.0);
        let made = crate::extrude_solid(&profile, by, tolerance(), IdSource::new()).unwrap();
        let found = go(Operation::Subtraction, [&cube.body, made.body()], 0);
        match found {
            Ok(result) => {
                assert!(!refused, "{off}");
                assert_eq!(counts(result.body()), BOX);
            }
            Err(RunError::Refused(error)) => {
                let right = matches!(error.fault(), BooleanFault::EdgeOnFace { .. });
                assert!(refused && right, "{off}: {:?}", error.fault());
            }
            Err(error) => panic!("{off}: {error:?}"),
        }
    }
}

// A square bar that stands on its edge from y = 2 to past the cube's side, its
// far end `rise` higher: the edge is in the top where the two meet, and the
// tolerance or more off its plane at the far end.
#[test]
fn a_long_edge_that_leaves_the_plane_of_a_face_is_answered_or_refused() {
    let grid = PLAIN();
    let cube = grid.block(CUBE[0], CUBE[1]);
    for x in [4.0, 8.0] {
        for rise in [1.5 * T, 2.0 * T] {
            let corner = |[dx, dz]: [f64; 2]| p([x + dx, 2.0, 8.0 + dz]);
            let corners = [[0.0, 0.0], [2.0, 2.0], [0.0, 4.0], [-2.0, 2.0]].map(corner);
            let curves = (0..4)
                .map(|i| Line::between(corners[i], corners[(i + 1) % 4], tolerance()).unwrap())
                .map(ProfileCurve::Line)
                .collect();
            let profile =
                Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
            let by = Vector3::new(0.0, 10.0, rise);
            let long = crate::extrude_solid(&profile, by, tolerance(), IdSource::new()).unwrap();
            let what = format!("{x} {rise}");
            // On the cube's edge and 1.2 T up where it leaves, the two edges
            // part with no vertex.
            let refused = x == 8.0 && rise == 2.0 * T;
            // Up to 0.9 T there, the side edge is cut where the contact ends.
            let less = if rise < 2.0 * T {
                [9, 13, 6, 6, 1, 0]
            } else {
                BOX
            };
            let pairs = [
                ([&cube.body, long.body()], 512.0),
                ([long.body(), &cube.body], 80.0),
            ];
            for (pair, volume) in pairs {
                for operation in OPERATIONS {
                    match go(operation, pair, 0) {
                        Ok(result) if operation == Operation::Intersection && !refused => {
                            assert_eq!(counts(result.body()), NOTHING, "{what}");
                        }
                        Ok(result) if operation == Operation::Subtraction && !refused => {
                            assert_eq!(counts(result.body()), less, "{what}");
                            let found = measures(result.body(), 512.0)[0];
                            assert!((found - volume).abs() < 1e-2, "{what}: {found}");
                        }
                        Err(RunError::Refused(error)) => {
                            let right = match error.fault() {
                                BooleanFault::EdgeOnFace { .. } => refused,
                                BooleanFault::NonManifoldResult { .. } => {
                                    !refused && operation == Operation::Union
                                }
                                _ => false,
                            };
                            assert!(right, "{what} {operation:?}: {:?}", error.fault());
                        }
                        other => panic!("{what} {operation:?}: {other:?}"),
                    }
                }
            }
        }
    }
}

// The same bar where it has no vertex at the side it leaves by: its edge does
// not lie in the plane of the top, so it is no contact, and the two are
// answered as bodies that meet at its near end.
#[test]
fn a_long_edge_that_leaves_a_face_with_no_vertex_there_is_answered() {
    let cube = boxed(&world(), [0.0; 3], [8.0; 3]);
    let fine = Tolerance::new(1e-5, 1e-11).unwrap();
    let cut_at_the_side = [9, 13, 6, 6, 1, 0];
    for (tolerance, x, rises) in [
        (tolerance(), 4.0, &[1.7, 2.5, 3.0][..]),
        (tolerance(), 8.0, &[2.5, 3.0]),
        (fine, 4.0, &[1.7, 2.0, 2.5, 3.0]),
        (fine, 8.0, &[2.5, 3.0]),
    ] {
        for &rise in rises {
            let what = format!("{:e} {x} {rise}", tolerance.linear());
            let corner = |[dx, dz]: [f64; 2]| p([x + dx, 2.0, 8.0 + dz]);
            let corners = [[0.0, 0.0], [2.0, 2.0], [0.0, 4.0], [-2.0, 2.0]].map(corner);
            let curves = (0..4)
                .map(|i| Line::between(corners[i], corners[(i + 1) % 4], tolerance).unwrap())
                .map(ProfileCurve::Line)
                .collect();
            let profile = Profile::new(curves, Vec::new(), tolerance.angular(), tolerance).unwrap();
            let by = Vector3::new(0.0, 10.0, rise * tolerance.linear());
            let long = crate::extrude_solid(&profile, by, tolerance, IdSource::new()).unwrap();
            let less = if x == 8.0 { cut_at_the_side } else { BOX };
            let pairs = [
                ([&cube.body, long.body()], less, 512.0),
                ([long.body(), &cube.body], BOX, 80.0),
            ];
            for (pair, shape, volume) in pairs {
                for operation in OPERATIONS {
                    let [a, b] = on_one_source(pair, 0);
                    let options = BooleanOptions::default().with_tolerance(tolerance);
                    match run(operation, a, b, options) {
                        Ok(result) if operation == Operation::Intersection => {
                            assert_eq!(counts(result.body()), NOTHING, "{what}");
                        }
                        Ok(result) if operation == Operation::Subtraction => {
                            assert_eq!(counts(result.body()), shape, "{what}");
                            let found = measures(result.body(), 512.0)[0];
                            assert!((found - volume).abs() < 1e-2, "{what}: {found}");
                        }
                        Err(RunError::Refused(error)) => {
                            let fault = error.fault();
                            let right = matches!(fault, BooleanFault::NonManifoldResult { .. });
                            let right = right && operation == Operation::Union;
                            assert!(right, "{what} {operation:?}: {fault:?}");
                        }
                        other => panic!("{what} {operation:?}: {other:?}"),
                    }
                }
            }
        }
    }
}

/// The volume of the bodies for the union, the intersection and the subtraction
/// of one operand from the other, each way round, or none where the result
/// would touch itself.
type Volumes = [[Option<f64>; 3]; 2];

/// That a drum of radius 5 and height 8 and a block give bodies of these volumes,
/// with the seam of the drum at the line from the axis through `(3, 4)`, away
/// from it and opposite the block, as given and turned.
#[track_caller]
fn assert_drum(low: [f64; 3], high: [f64; 3], volumes: Volumes) {
    for (place, to) in near(1.0).into_iter().enumerate() {
        let block = boxed(&to, low, high);
        for seam in [4.0_f64.atan2(3.0), 1.0, PI] {
            let round = drum(&to, [0.0; 3], [5.0, 8.0], seam);
            let pair = [&round.body, &block.body];
            let pairs = [pair, [pair[1], pair[0]]];
            for (pair, volumes) in pairs.into_iter().zip(volumes) {
                for (operation, want) in OPERATIONS.into_iter().zip(volumes) {
                    let what = format!("{low:?} {place} seam {seam} {operation:?} {want:?}");
                    match (go(operation, pair, 0), want) {
                        (Ok(result), Some(want)) => {
                            let body = result.body();
                            let found = measures(body, 600.0)[0];
                            assert!((found - want).abs() < 1e-6, "{what}: {found}");
                            let before = on_one_source(pair, 0);
                            let before = before.each_ref().map(Inventory::of);
                            let report = result.report();
                            let checked = report.check(&before, &Inventory::of(body), 0);
                            assert_eq!(checked, Ok(()), "{what}");
                            round_trip_at(body, false, tolerance());
                        }
                        (Err(RunError::Refused(error)), None) => {
                            let fault = error.fault();
                            let right = matches!(fault, BooleanFault::NonManifoldResult { .. });
                            assert!(right, "{what}: {fault:?}");
                        }
                        (found, _) => panic!("{what}: {:?}", found.map(|_| ())),
                    }
                }
            }
        }
    }
}

const DRUM_VOLUME: f64 = 200.0 * PI;

/// The volumes of a drum and a block of volume `block` that only touch it from
/// outside.
fn apart(block: f64) -> Volumes {
    [
        [None, Some(0.0), Some(DRUM_VOLUME)],
        [None, Some(0.0), Some(block)],
    ]
}

#[test]
fn a_box_edge_that_touches_a_drum_wall_from_outside_is_answered() {
    assert_drum([3.0, 4.0, 2.0], [6.0, 7.0, 6.0], apart(36.0));
    assert_drum([3.0, 4.0, -1.0], [6.0, 7.0, 9.0], apart(90.0));
}

// The wall has its second line in the plane of a side of the box as near as
// twice `off` to the edge, under the guard band or over it, and off that side.
#[test]
fn a_box_edge_beside_which_the_wall_has_another_line_touches_it() {
    for off in [8.0 * T, 49.0 * T, 64.0 * T] {
        let x = (25.0 - off * off).sqrt();
        assert_drum([x, off, 2.0], [x + 3.0, off + 3.0, 6.0], apart(36.0));
    }
}

// Each pair of a side of the bar and the wall has two straight curves, and a
// contact on each. Taking the drum less the bar leaves four walls that meet
// along those lines.
#[test]
fn a_square_bar_inscribed_in_a_drum_touches_its_wall_along_four_lines() {
    let union = Some(DRUM_VOLUME + 96.0);
    let common = Some(384.0);
    assert_drum(
        [-3.0, -4.0, -1.0],
        [3.0, 4.0, 9.0],
        [[union, common, None], [union, common, Some(96.0)]],
    );
}

#[test]
fn a_box_with_one_edge_in_the_wall_of_a_drum_touches_it_from_inside() {
    let union = Some(DRUM_VOLUME + 24.0);
    let common = Some(96.0);
    assert_drum(
        [0.0, 0.0, -1.0],
        [3.0, 4.0, 9.0],
        [[union, common, None], [union, common, Some(24.0)]],
    );
}
