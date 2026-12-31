//! Two straight edges on one line whose bodies cross there, through `run`,
//! against the quarter cells and, on the wall of a drum, against volumes.

use super::edge_in_face::{at_side_of_half_drum, faults, leaning_round};
use super::touching_edges::{
    CUBE, Grid, Operand, PLAIN, assert_edge_on_face, assert_oracle, go, grids, made,
};
use super::*;
use crate::arc_edges::Held;
use crate::boolean::run::RunError;
use crate::{BooleanFault, BooleanResult, EntityRef, Entry, Fate};
use construct::{Profile, ProfileCurve};
use geometry::Line;
use test_bodies::diagonal_cells::DiagonalCells;
use topology::StableId;

/// A square prism along y with its edge at `(0, 8)` on an edge of the cube,
/// which it crosses there, and its edge at `(4, 8)` in the top.
const PRISM: [[i32; 2]; 4] = [[0, 8], [2, 10], [4, 8], [2, 6]];

/// The same on the edge of the cube at `(8, 8)`.
const MIRRORED: [[i32; 2]; 4] = [[8, 8], [6, 10], [4, 8], [6, 6]];

const OUTSIDE: Counts = [14, 22, 10, 10, 1, 0];
const INSIDE: Counts = [6, 9, 5, 5, 1, 0];

/// The prism with these `[x, y, z]` corners, pushed by `by`, both in the grid.
pub(super) fn pushed(grid: &Grid, corners: &[[f64; 3]], by: [f64; 3]) -> Body {
    let at = |i: usize| grid.point(corners[i % corners.len()]);
    let curves = (0..corners.len())
        .map(|i| Line::between(at(i), at(i + 1), tolerance()).unwrap())
        .map(ProfileCurve::Line)
        .collect();
    let profile = Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
    let by = grid.point(by) - grid.point([0.0; 3]);
    let made = crate::extrude_solid(&profile, by, tolerance(), IdSource::new()).unwrap();
    on_one_source([made.body(), made.body()], 0)[0].duplicate()
}

/// The prism of the cells from `y = from` to `to`, built from its far end, so
/// that its edges run the other way.
fn backwards(grid: &Grid, corners: &[[i32; 2]], from: i32, to: i32) -> Operand {
    let [from_y, to_y] = [from, to].map(f64::from);
    let corners_at: Vec<_> = corners
        .iter()
        .map(|&[x, z]| [f64::from(x), to_y, f64::from(z)])
        .collect();
    Operand {
        body: pushed(grid, &corners_at, [0.0, from_y - to_y, 0.0]),
        cells: DiagonalCells::prism(corners, from, to).unwrap(),
    }
}

/// The edge of `body` that runs between the two places.
fn edge_between(grid: &Grid, body: &Body, ends: [[f64; 3]; 2]) -> StableId {
    let ends = ends.map(|end| grid.point(end));
    let near = |a: Point3, b: Point3| (a - b).length() < T * grid.unit.min(1.0);
    let found = body.edges().iter().find(|(_, edge)| {
        let domain = edge.curve().domain();
        let at = [domain.start(), domain.end()].map(|t| edge.curve().evaluate(t).unwrap());
        ends.iter().all(|&end| at.iter().any(|&a| near(a, end)))
    });
    body.edges().id(found.unwrap().0).unwrap()
}

#[track_caller]
fn run_of(operation: Operation, pair: [&Body; 2]) -> BooleanResult {
    match go(operation, pair, 0) {
        Ok(result) => result,
        Err(error) => panic!("{operation:?}: {error:?}"),
    }
}

// Shorter than the edge of the cube, longer, and over half of it from either
// end, with the two edges running the same way and opposite ways.
#[test]
fn two_edges_on_one_line_that_cross_give_the_bodies_of_the_cells() {
    for grid in grids() {
        let cube = grid.block(CUBE[0], CUBE[1]);
        for [from, to] in [[2, 6], [-1, 9], [4, 12], [-4, 4]] {
            for corners in [PRISM, MIRRORED] {
                let what = format!("{:?} {from} to {to}", corners[0]);
                assert_oracle([&cube, &grid.prism(&corners, from, to)], grid.unit, &what);
                let turned = backwards(&grid, &corners, from, to);
                assert_oracle([&cube, &turned], grid.unit, &format!("{what} backwards"));
            }
        }
    }
}

// As long as the cube, the ends of the prism are flush with two of its faces.
#[test]
fn two_edges_on_one_line_beside_flush_faces_are_still_refused() {
    let grid = PLAIN();
    let cube = grid.block(CUBE[0], CUBE[1]);
    // The faces are flush only within what the prism stores.
    let mut prism = grid.raised(&PRISM, [0, 8], 2.0 * T);
    prism.body = stored(&prism.body, 3.0 * T);
    assert_edge_on_face([&cube, &prism]);
}

#[test]
fn two_edges_on_one_line_beside_flush_faces_are_answered() {
    for grid in grids() {
        let cube = grid.block(CUBE[0], CUBE[1]);
        assert_oracle([&cube, &grid.prism(&PRISM, 0, 8)], grid.unit, "flush prism");
    }
}

#[test]
fn two_edges_on_one_line_are_sewn_into_one_that_is_merged() {
    let grid = PLAIN();
    let cube = grid.block(CUBE[0], CUBE[1]);
    let prism = grid.prism(&PRISM, 2, 6);
    let expected = [
        (Operation::Union, false, OUTSIDE, 528.0),
        (Operation::Union, true, OUTSIDE, 528.0),
        (Operation::Subtraction, false, OUTSIDE, 496.0),
        (Operation::Subtraction, true, INSIDE, 16.0),
        (Operation::Intersection, false, INSIDE, 16.0),
        (Operation::Intersection, true, INSIDE, 16.0),
    ];
    for (operation, swapped, want, volume) in expected {
        let what = format!("{operation:?} {swapped}");
        let mut pair = [&cube.body, &prism.body];
        if swapped {
            pair.reverse();
        }
        let result = run_of(operation, pair);
        assert_eq!(counts(result.body()), want, "{what}");
        let found = measures(result.body(), 512.0)[0];
        assert!((found - volume).abs() < 1e-6, "{what}: {found}");

        let [first, second] = on_one_source(pair, 0);
        let (of_cube, of_prism) = if swapped {
            (second, first)
        } else {
            (first, second)
        };
        let whole = edge_between(&grid, &of_cube, [[0.0, 0.0, 8.0], [0.0, 8.0, 8.0]]);
        let part = edge_between(&grid, &of_prism, [[0.0, 2.0, 8.0], [0.0, 6.0, 8.0]]);
        let sewn = edge_between(&grid, result.body(), [[0.0, 2.0, 8.0], [0.0, 6.0, 8.0]]);
        assert!(sewn != whole && sewn != part, "{what}");
        let entry = result.report().entry(EntityRef::edge(sewn));
        let from = [whole, part].map(EntityRef::edge).into_iter().collect();
        assert_eq!(entry, Some(&Entry::Merged(from)), "{what}");
        let handle = result.body().edges().handle(sewn).unwrap();
        let parents = result.body().parents(topology::Entity::Edge(handle));
        let mut parents = parents.unwrap().to_vec();
        parents.sort();
        let mut both = [whole, part];
        both.sort();
        assert_eq!(parents, both, "{what}");
        let fates = result.report().fates();
        let merged = &fates[&EntityRef::edge(part)];
        assert!(!merged.contains(&Fate::InPieces), "{what}: {merged:?}");
        // The rest of the cube's edge is there where the cube is kept.
        let of = &fates[&EntityRef::edge(whole)];
        let kept =
            operation == Operation::Union || (operation == Operation::Subtraction && !swapped);
        assert_eq!(of.contains(&Fate::InPieces), kept, "{what}: {of:?}");
    }
}

// The edge that was sewn from two is an edge of the next boolean.
#[test]
fn a_merged_edge_is_crossed_again_by_the_next_boolean() {
    // Its faces at (0, 8) go down to (2, 6) and (-2, 6).
    let below = [[0, 8], [2, 6], [0, 4], [-2, 6]];
    for grid in grids() {
        let cube = grid.block(CUBE[0], CUBE[1]);
        let prism = grid.prism(&PRISM, 2, 6);
        let union = Operand {
            body: made(Operation::Union, [&cube, &prism]),
            cells: cube.cells.union(&prism.cells),
        };
        for [from, to] in [[2, 6], [3, 5], [1, 7]] {
            let third = grid.prism(&below, from, to);
            assert_oracle([&union, &third], grid.unit, &format!("union {from}"));
        }
    }
}

/// The prism moved by `[x, z]` at its near end and by `[x, z]` more at its far
/// end, `y = 6`.
fn moved([x, z]: [f64; 2], [dx, dz]: [f64; 2]) -> Body {
    let corners = PRISM.map(|[a, b]| [f64::from(a) + x, 2.0, f64::from(b) + z]);
    pushed(&PLAIN(), &corners, [dx, 4.0, dz])
}

/// The six calls on the cube and `prism` give the bodies of the exact case, to
/// what the offset moves.
#[track_caller]
fn assert_as_exact(prism: &Body, what: &str) {
    let cube = PLAIN().block(CUBE[0], CUBE[1]);
    let expected = [
        (Operation::Union, false, OUTSIDE, 528.0),
        (Operation::Union, true, OUTSIDE, 528.0),
        (Operation::Subtraction, false, OUTSIDE, 496.0),
        (Operation::Subtraction, true, INSIDE, 16.0),
        (Operation::Intersection, false, INSIDE, 16.0),
        (Operation::Intersection, true, INSIDE, 16.0),
    ];
    for (operation, swapped, want, volume) in expected {
        let mut pair = [&cube.body, prism];
        if swapped {
            pair.reverse();
        }
        let result = match go(operation, pair, 0) {
            Ok(result) => result,
            Err(error) => panic!("{what} {operation:?} {swapped}: {error:?}"),
        };
        let what = format!("{what} {operation:?} {swapped}");
        assert_eq!(counts(result.body()), want, "{what}");
        let found = measures(result.body(), 512.0)[0];
        assert!((found - volume).abs() < 1e-1, "{what}: {found}");
    }
}

#[test]
fn edges_strictly_within_the_tolerance_of_one_another_are_one() {
    let under = T * (1.0 - 1.0 / 1024.0);
    for off in [0.0, 0.5 * T, under] {
        for off in [off, -off] {
            let what = format!("{}", off / T);
            for way in [[off, 0.0], [0.0, off]] {
                assert_as_exact(&moved(way, [0.0; 2]), &format!("parallel {what}"));
                assert_as_exact(&moved([0.0; 2], way), &format!("leaning {what}"));
            }
        }
    }
}

// The two edges are told apart from the tolerance on, and are then within the
// guard band of one another: two vertices on one edge, or a vertex near an
// edge or a face.
#[test]
fn edges_the_tolerance_or_more_apart_out_of_the_cube_are_refused() {
    let cube = PLAIN().block(CUBE[0], CUBE[1]);
    let over = T * (1.0 + 1.0 / 1024.0);
    for off in [T, over, 2.0 * T] {
        for way in [[-off, 0.0], [0.0, off], [0.0, -off]] {
            let prism = moved(way, [0.0; 2]);
            for operation in OPERATIONS {
                for pair in [[&cube.body, &prism], [&prism, &cube.body]] {
                    let what = format!("{way:?} {operation:?}");
                    match go(operation, pair, 0) {
                        Err(RunError::Refused(error)) => {
                            let fault = error.fault();
                            let near = matches!(
                                fault,
                                BooleanFault::GuardBandViolation { .. }
                                    | BooleanFault::AmbiguousVertices { .. }
                            );
                            assert!(near, "{what}: {fault:?}");
                        }
                        other => panic!("{what}: {other:?}"),
                    }
                }
            }
        }
    }
}

// Moved into the top of the cube by the tolerance or more, the edge of the prism
// is an edge of its own in that face, beside the edge of the cube.
#[test]
fn an_edge_the_tolerance_or_more_inside_the_face_is_not_the_edge_beside_it() {
    let cube = PLAIN().block(CUBE[0], CUBE[1]);
    for off in [T, T * (1.0 + 1.0 / 1024.0), 2.0 * T] {
        let prism = moved([off, 0.0], [0.0; 2]);
        let result = run_of(Operation::Union, [&cube.body, &prism]);
        let what = format!("{}", off / T);
        assert_eq!(counts(result.body()), [14, 21, 10, 11, 1, 0], "{what}");
    }
}

// The end at y = 2 is within the tolerance of the top of the cube and not of its
// edge, so the edge of the cube is not cut there. The middle of the two edges is
// within the tolerance, which alone does not make them one.
#[test]
fn edges_that_part_before_the_end_of_their_contact_are_refused() {
    let cube = PLAIN().block(CUBE[0], CUBE[1]);
    let [x, z] = [0.999 * T, 8.0 + 0.3 * T];
    let wedge = [[x, 2.5, z], [2.25, 2.5, 7.0], [0.7, 2.5, 10.5]];
    let prism = pushed(&PLAIN(), &wedge, [-0.2 * T, 2.5, 0.0]);
    for operation in OPERATIONS {
        for pair in [[&cube.body, &prism], [&prism, &cube.body]] {
            match go(operation, pair, 0) {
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

#[test]
fn edges_that_lean_apart_by_the_tolerance_or_more_are_refused() {
    let cube = PLAIN().block(CUBE[0], CUBE[1]);
    let over = T * (1.0 + 1.0 / 1024.0);
    for off in [T, over, 2.0 * T] {
        for way in [[off, 0.0], [-off, 0.0], [0.0, off], [0.0, -off]] {
            let prism = moved([0.0; 2], way);
            // Its middle is the tolerance into the top, where it is an edge of
            // its own in that face, from the edge of the cube on.
            if way == [2.0 * T, 0.0] {
                let result = run_of(Operation::Union, [&cube.body, &prism]);
                let found = measures(result.body(), 512.0)[0];
                assert!((found - 528.0).abs() < 1e-1, "{found}");
                continue;
            }
            for fault in faults([&cube.body, &prism], &format!("{way:?}")) {
                let refused = matches!(
                    fault,
                    BooleanFault::EdgeOnFace { .. }
                        | BooleanFault::GuardBandViolation { .. }
                        | BooleanFault::AmbiguousVertices { .. }
                );
                assert!(refused, "{way:?}: {fault:?}");
            }
        }
    }
}

// Under the tolerance long, the end of the prism is on the side of the cube, with
// one solid on each side, and the two are joined there. The union lacks what the
// two share to within the tolerance over the end of the prism.
#[test]
fn a_prism_that_ends_under_the_tolerance_inside_a_side_is_joined_to_it() {
    let cube = PLAIN().block(CUBE[0], CUBE[1]);
    let length = 1.0 - 1.0 / 1024.0;
    let low = 8.0 - length * T;
    let corners = PRISM.map(|[x, z]| [f64::from(x), low, f64::from(z)]);
    let prism = pushed(&PLAIN(), &corners, [0.0, 4.0, 0.0]);
    for pair in [[&cube.body, &prism], [&prism, &cube.body]] {
        let result = run_of(Operation::Union, pair);
        assert_eq!(counts(result.body())[4], 1);
        let found = measures(result.body(), 512.0)[0];
        let exact = 544.0 - 4.0 * length * T;
        assert!((found - exact).abs() <= 8.0 * T, "{found}, not {exact}");
    }
}

// The two edges are on one another from the near end of the prism to the end of
// the cube. Shorter than the guard band, that stretch is refused.
#[test]
fn a_stretch_shorter_than_the_guard_band_is_refused() {
    let cube = PLAIN().block(CUBE[0], CUBE[1]);
    for length in [1.0, 1.0 + 1.0 / 1024.0, 99.0, 101.0] {
        let low = 8.0 - length * T;
        let corners = PRISM.map(|[x, z]| [f64::from(x), low, f64::from(z)]);
        let prism = pushed(&PLAIN(), &corners, [0.0, 4.0, 0.0]);
        let pair = [&cube.body, &prism];
        if length > 100.0 {
            let result = run_of(Operation::Intersection, pair);
            let found = measures(result.body(), 512.0)[0];
            assert!((found - 4.0 * length * T).abs() < 1e-6, "{length}: {found}");
        } else {
            for fault in faults(pair, &format!("{length}")) {
                let refused = matches!(fault, BooleanFault::EdgeOnFace { .. });
                assert!(refused, "{length}: {fault:?}");
            }
        }
    }
}

// What the arc says it needs is stored on the edge that the two are sewn into.
#[test]
fn a_merged_edge_stores_the_tolerance_of_its_arc() {
    let grid = PLAIN();
    let cube = grid.block(CUBE[0], CUBE[1]);
    let prism = grid.prism(&PRISM, 2, 6);
    for pair in [[&cube.body, &prism.body], [&prism.body, &cube.body]] {
        let mut case = Case::build(on_one_source(pair, 0), None).unwrap();
        let mut merged = 0;
        for arc in &mut case.arcs {
            if matches!(arc.held, Some(Held::Both { .. })) {
                arc.tolerance = Some(2.0 * T);
                merged += 1;
            }
        }
        assert_eq!(merged, 1);
        let made = case.with(&case.chosen(Operation::Union)).unwrap();
        let edges = made.body.edges().iter();
        let stored: Vec<_> = edges.filter_map(|(_, edge)| edge.tolerance()).collect();
        assert_eq!(stored, [2.0 * T]);
    }
}

/// The volume of the drum of radius 5 in `x` from 3 and `y` from 1 to 4, per
/// unit of height.
fn notch() -> f64 {
    let under = |y: f64| y / 2.0 * (25.0 - y * y).sqrt() + 12.5 * (y / 5.0).asin();
    under(4.0) - under(1.0) - 9.0
}

/// The volume of each of the six calls, which all pass, with the way the
/// operands are ordered first.
#[track_caller]
fn volumes([a, b]: [&Body; 2], unit: f64, what: &str) -> [[f64; 3]; 2] {
    [[a, b], [b, a]].map(|pair| {
        OPERATIONS.map(|operation| {
            let what = format!("{what} {operation:?}");
            let [one, two] = [0, 1].map(|built| match go(operation, pair, built) {
                Ok(result) => {
                    super::end_to_end::round_trip_at(result.body(), false, tolerance());
                    let body = result.body();
                    let volume = measures(body, 600.0 * unit.powi(3))[0];
                    (counts(body), volume / unit.powi(3))
                }
                Err(error) => panic!("{what}: {error:?}"),
            });
            assert_eq!(one.0, two.0, "{what}");
            one.1
        })
    })
}

#[track_caller]
fn assert_close(found: [[f64; 3]; 2], [a, b, common]: [f64; 3], what: &str) {
    let want = [
        [a + b - common, common, a - common],
        [a + b - common, common, b - common],
    ];
    for (found, want) in found.into_iter().flatten().zip(want.into_iter().flatten()) {
        assert!((found - want).abs() < 1e-5, "{what}: {found} not {want}");
    }
}

fn units() -> impl Iterator<Item = (Frame, f64)> {
    [0.125, 1.0, 1000.0]
        .into_iter()
        .flat_map(|unit| near(unit).into_iter().map(move |to| (to, unit)))
}

// The edge of the box at (3, 4) is the seam of the drum.
#[test]
fn a_seam_on_an_edge_that_it_crosses_gives_the_bodies() {
    let seam = 4.0_f64.atan2(3.0);
    for (to, unit) in units() {
        let at = |v: [f64; 3]| v.map(|x| x * unit);
        let round = drum(&to, [0.0; 3], [5.0 * unit, 8.0 * unit], seam).body;
        for [low, high] in [[2.0, 6.0], [-1.0, 9.0]] {
            let block = boxed(&to, at([3.0, 1.0, low]), at([6.0, 4.0, high])).body;
            let what = format!("unit {unit} from {low}");
            let height = high - low;
            let inside = notch() * (f64::min(high, 8.0) - f64::max(low, 0.0));
            let found = volumes([&round, &block], unit, &what);
            assert_close(found, [200.0 * PI, 9.0 * height, inside], &what);
        }
    }
}

// Both edges at (3, 4) are seams.
#[test]
fn a_seam_on_a_seam_that_it_crosses_gives_the_bodies() {
    let lens = 50.0 * 0.6_f64.acos() - 24.0;
    let [first, second] = [4.0_f64.atan2(3.0), 4.0_f64.atan2(-3.0)];
    for (to, unit) in units() {
        let a = drum(&to, [0.0; 3], [5.0 * unit, 8.0 * unit], first).body;
        let low = [6.0 * unit, 0.0, -unit];
        let b = drum(&to, low, [5.0 * unit, 10.0 * unit], second).body;
        let found = volumes([&a, &b], unit, &format!("unit {unit}"));
        let what = format!("unit {unit}");
        assert_close(found, [200.0 * PI, 250.0 * PI, 8.0 * lens], &what);
    }
}

// The straight edges of the half drum are on edges of a box that is turned to
// cross it there.
#[test]
fn an_edge_of_a_half_drum_on_an_edge_that_it_crosses_gives_the_bodies() {
    let round = test_bodies::half_cylinder(5.0, 8.0, &world(), tolerance());
    let round = round.unwrap().body;
    for (x, [low, high]) in [(5.0, [0.0, 2.0]), (-5.0, [-2.0, 0.0])] {
        let side = boxed(&at_side_of_half_drum(x), [-2.0, low, 1.0], [0.0, high, 3.0]);
        let found = volumes([&side.body, &round], 1.0, &format!("{x}"));
        let [[union, common, less], [_, _, other]] = found;
        let [a, b] = [8.0, 100.0 * PI];
        assert!(
            (union + common - a - b).abs() < 1e-5,
            "{x}: {union} {common}"
        );
        assert!((less + common - a).abs() < 1e-5, "{x}: {less}");
        assert!((other + common - b).abs() < 1e-5, "{x}: {other}");
        assert!(common > 0.1 && common < a - 0.1, "{x}: {common}");
    }
}

// Where a face at the contact is a wall, the two edges run along each other.
// Exactly the angular tolerance is not tested: the lean is rounded either way
// there.
#[test]
fn leaning_edges_on_a_wall_are_one_strictly_within_the_angular_tolerance() {
    let round = drum(&world(), [0.0; 3], [5.0, 8.0], 4.0_f64.atan2(3.0)).body;
    let angle = tolerance().angular();
    for lean in [0.5, 1.0 - 1.0 / 1024.0] {
        for lean in [lean, -lean] {
            let what = format!("{lean}");
            let found = volumes([&round, &leaning_round(lean * angle)], 1.0, &what);
            let common = found[0][1];
            assert!((common - 4.0 * notch()).abs() < 1e-5, "{what}: {common}");
        }
    }
    let far = T / 64.0;
    for lean in [(1.0 + 1.0 / 1024.0) * angle, far] {
        for lean in [lean, -lean] {
            for fault in faults([&round, &leaning_round(lean)], &format!("{lean:e}")) {
                let refused = matches!(fault, BooleanFault::EdgeOnFace { .. });
                assert!(refused, "{lean:e}: {fault:?}");
            }
        }
    }
}

/// The box from `(-8, -8, 0)` to `(12, 8, 8)` with a hole of radius 5 about z.
fn bored(to: &Frame, unit: f64) -> Body {
    let at = |v: [f64; 3]| v.map(|x| x * unit);
    let plate = boxed(to, at([-8.0, -8.0, 0.0]), at([12.0, 8.0, 8.0])).body;
    let hole = drum(to, at([0.0, 0.0, -1.0]), [5.0 * unit, 10.0 * unit], PI).body;
    match go(Operation::Subtraction, [&plate, &hole], 0) {
        Ok(result) => result.body().duplicate(),
        Err(error) => panic!("{error:?}"),
    }
}

// The wall of the hole curves inwards. An edge of a box and the seam of a drum
// are crossed on it.
#[test]
fn an_edge_on_the_wall_of_a_hole_that_it_crosses_gives_the_bodies() {
    let lens = 50.0 * 0.6_f64.acos() - 24.0;
    let plate = 2560.0 - 200.0 * PI;
    for (to, unit) in units() {
        let at = |v: [f64; 3]| v.map(|x| x * unit);
        let holed = bored(&to, unit);
        let block = boxed(&to, at([3.0, 1.0, 2.0]), at([6.0, 4.0, 6.0])).body;
        let what = format!("unit {unit} box");
        let found = volumes([&holed, &block], unit, &what);
        assert_close(found, [plate, 36.0, 36.0 - 4.0 * notch()], &what);

        let low = [6.0 * unit, 0.0, -unit];
        let seam = 4.0_f64.atan2(-3.0);
        let round = drum(&to, low, [5.0 * unit, 10.0 * unit], seam).body;
        let what = format!("unit {unit} drum");
        let found = volumes([&holed, &round], unit, &what);
        let common = 200.0 * PI - 8.0 * lens;
        assert_close(found, [plate, 250.0 * PI, common], &what);
    }
}

#[test]
fn a_merged_edge_keeps_the_tolerance_that_either_edge_stored() {
    let grid = PLAIN();
    let cube = grid.block(CUBE[0], CUBE[1]).body;
    let prism = grid.prism(&PRISM, 2, 6).body;
    let ends = [
        [[0.0, 0.0, 8.0], [0.0, 8.0, 8.0]],
        [[0.0, 2.0, 8.0], [0.0, 6.0, 8.0]],
    ];
    for stored in [0, 1] {
        let mut bodies = [cube.duplicate(), prism.duplicate()];
        let id = edge_between(&grid, &bodies[stored], ends[stored]);
        let edge = bodies[stored].edges().handle(id).unwrap();
        bodies[stored]
            .set_edge_tolerance(edge, Some(3.0 * T))
            .unwrap();
        for operation in OPERATIONS {
            for swapped in [false, true] {
                let mut pair = [&bodies[0], &bodies[1]];
                if swapped {
                    pair.reverse();
                }
                let result = run_of(operation, pair);
                let sewn = edge_between(&grid, result.body(), ends[1]);
                let edge = result.body().edges().handle(sewn).unwrap();
                let found = result.body().edges().get(edge).unwrap().tolerance();
                assert_eq!(found, Some(3.0 * T), "{stored} {operation:?} {swapped}");
            }
        }
    }
}

// The edge of a union of edges `off` apart is on the curve of the cube's, and the
// face from the prism is `off` from it. A third edge as far on the other side of
// the curve is strictly within the tolerance of the edge, and twice as far from
// that face. Built from its far end it takes the two faces in the other order.
#[test]
fn a_merged_edge_stores_the_gap_of_the_farther_of_its_faces() {
    let grid = PLAIN();
    let cube = grid.block(CUBE[0], CUBE[1]).body;
    let off = 0.6 * T;
    let union = run_of(Operation::Union, [&cube, &moved([off, 0.0], [0.0; 2])]);
    let union = union.body();
    let below = [[0, 8], [2, 6], [0, 4], [-2, 6]];
    for [from, to] in [[3.0, 5.0], [5.0, 3.0]] {
        let corners = below.map(|[x, z]| [f64::from(x) - off, from, f64::from(z)]);
        let third = pushed(&grid, &corners, [0.0, to - from, 0.0]);
        for operation in OPERATIONS {
            let what = format!("{from} {operation:?}");
            let result = run_of(operation, [&third, union]);
            let edges = result.body().edges().iter();
            let stored: Vec<f64> = edges.filter_map(|(_, edge)| edge.tolerance()).collect();
            assert!(!stored.is_empty(), "{what}");
            for found in stored {
                assert!((found / T - 1.2).abs() < 1e-9, "{what}: {found}");
            }
        }
    }
}

#[test]
fn a_merged_edge_keeps_the_larger_of_a_gap_and_a_stored_tolerance() {
    let grid = PLAIN();
    let cube = grid.block(CUBE[0], CUBE[1]).body;
    let off = 0.6 * T;
    let union = run_of(Operation::Union, [&cube, &moved([off, 0.0], [0.0; 2])]);
    let corners = [[0, 8], [2, 6], [0, 4], [-2, 6]]
        .map(|[x, z]: [i32; 2]| [f64::from(x) - off, 3.0, f64::from(z)]);
    let mut third = pushed(&grid, &corners, [0.0, 2.0, 0.0]);
    let id = edge_between(&grid, &third, [[-off, 3.0, 8.0], [-off, 5.0, 8.0]]);
    let edge = third.edges().handle(id).unwrap();
    third.set_edge_tolerance(edge, Some(3.0 * T)).unwrap();
    for operation in OPERATIONS {
        let result = run_of(operation, [&third, union.body()]);
        let edges = result.body().edges().iter();
        let stored: Vec<f64> = edges.filter_map(|(_, edge)| edge.tolerance()).collect();
        assert!(!stored.is_empty(), "{operation:?}");
        for found in stored {
            assert_eq!(found, 3.0 * T, "{operation:?}");
        }
    }
}
