//! Bodies with faces on one plane and both solids on one side of it. Through
//! `run`, against the quarter cells, with the counts worked out by hand.

use super::drums_on_planes::{assert_told as assert_calls, body};
use super::touching_edges::{Grid, Operand, PLAIN, assert_oracle, go, grids, made};
use super::turned_drums::{leaned, slanted};
use super::*;
use crate::boolean::run::{RunError, run};
use crate::test_lean::Off;
use crate::{BooleanFault, BooleanOptions, BooleanResult, Entry, Fate, Inventory, Kind};
use std::collections::BTreeSet;
use topology::{Entity, StableId};

const CUBE: [[i32; 3]; 2] = [[0; 3], [8; 3]];

/// Arms along z, open at the top, so a bar across them bridges a groove.
const U: [[i32; 2]; 8] = [
    [0, 0],
    [8, 0],
    [8, 8],
    [6, 8],
    [6, 2],
    [2, 2],
    [2, 8],
    [0, 8],
];

/// Flush with the side `x = 8` of the cube from inside, and standing on its top.
const MIXED: [[i32; 2]; 6] = [[6, 4], [8, 4], [8, 10], [4, 10], [4, 8], [6, 8]];

fn cube(grid: &Grid) -> Operand {
    grid.block(CUBE[0], CUBE[1])
}

/// Volume, vertices, edges, faces, and shells; `None` for an empty body.
type Told = Option<(f64, [usize; 3], usize)>;

/// Union, intersection, first less second, second less first.
struct Flush {
    name: &'static str,
    pair: [Operand; 2],
    told: [Told; 4],
}

fn flush(grid: &Grid) -> Vec<Flush> {
    let block = |low, high| grid.block(low, high);
    let case = |name, a, b, told| Flush {
        name,
        pair: [a, b],
        told,
    };
    let one = |volume, counts| Some((volume, counts, 1));
    vec![
        case(
            "a flush pocket",
            cube(grid),
            block([2, 2, 4], [6, 6, 8]),
            [
                one(512.0, [12, 16, 7]),
                one(64.0, [8, 12, 6]),
                one(448.0, [16, 24, 11]),
                None,
            ],
        ),
        case(
            "over a corner, flush on top",
            cube(grid),
            block([4, 4, 4], [12, 12, 8]),
            [
                one(704.0, [20, 31, 13]),
                one(64.0, [8, 12, 6]),
                one(448.0, [14, 21, 9]),
                one(192.0, [12, 18, 8]),
            ],
        ),
        case(
            "over a corner, flush on top and bottom",
            cube(grid),
            block([4, 4, 0], [12, 12, 8]),
            [
                one(896.0, [20, 32, 14]),
                one(128.0, [8, 12, 6]),
                one(384.0, [12, 18, 8]),
                one(384.0, [12, 18, 8]),
            ],
        ),
        case(
            "crossed bars of one height",
            block([0, 2, 0], [8, 6, 4]),
            block([2, 0, 0], [6, 8, 4]),
            [
                one(192.0, [24, 44, 22]),
                one(64.0, [8, 12, 6]),
                Some((64.0, [16, 24, 12], 2)),
                Some((64.0, [16, 24, 12], 2)),
            ],
        ),
        case(
            "a slot flush at both ends",
            cube(grid),
            block([2, 0, 4], [6, 8, 8]),
            [
                one(512.0, [16, 24, 10]),
                one(128.0, [8, 12, 6]),
                one(384.0, [16, 24, 10]),
                None,
            ],
        ),
        case(
            "flush with three faces at a corner",
            cube(grid),
            block([0, 0, 4], [4, 4, 8]),
            [
                one(512.0, [14, 21, 9]),
                one(64.0, [8, 12, 6]),
                one(448.0, [14, 21, 9]),
                None,
            ],
        ),
    ]
}

#[track_caller]
fn result(operation: Operation, pair: [&Operand; 2]) -> BooleanResult {
    match go(operation, pair.map(|o| &o.body), 0) {
        Ok(result) => result,
        Err(error) => panic!("{operation:?}: {error:?}"),
    }
}

#[track_caller]
fn assert_told(unit: f64, operation: Operation, pair: [&Operand; 2], told: Told, what: &str) {
    let result = result(operation, pair);
    let body = result.body();
    let Some((volume, [v, e, f], shells)) = told else {
        assert!(body.shells().is_empty(), "{what}");
        return;
    };
    let [found, _] = measures(body, 2000.0 * unit.powi(3));
    let found = found / unit.powi(3);
    assert!((found - volume).abs() < 1e-6, "{what}: {found}");
    let [vertices, edges, faces, _, lumps, _] = counts(body);
    assert_eq!([vertices, edges, faces, lumps], [v, e, f, shells], "{what}");
}

#[test]
fn flush_bodies_give_the_bodies_counted_by_hand() {
    for grid in grids() {
        for case in flush(&grid) {
            let [a, b] = &case.pair;
            let [union, both, less, rest] = case.told;
            let calls = [
                (Operation::Union, [a, b], union),
                (Operation::Union, [b, a], union),
                (Operation::Intersection, [a, b], both),
                (Operation::Intersection, [b, a], both),
                (Operation::Subtraction, [a, b], less),
                (Operation::Subtraction, [b, a], rest),
            ];
            for (operation, pair, told) in calls {
                let what = format!("{} {operation:?}", case.name);
                assert_told(grid.unit, operation, pair, told, &what);
            }
        }
    }
}

#[test]
fn flush_bodies_give_the_bodies_of_the_cells() {
    for grid in grids() {
        for case in flush(&grid) {
            let [a, b] = &case.pair;
            assert_oracle([a, b], grid.unit, case.name);
        }
    }
}

#[test]
fn a_bar_flush_across_the_arms_of_a_u_leaves_a_tunnel() {
    for grid in grids() {
        let arms = grid.prism(&U, 0, 8);
        let bar = grid.block([-2, 2, 4], [10, 6, 8]);
        assert_oracle([&arms, &bar], grid.unit, "bar across a u");
        for pair in [[&arms, &bar], [&bar, &arms]] {
            let joined = result(Operation::Union, pair);
            assert_eq!(counts(joined.body()), [40, 68, 28, 28, 1, 1]);
        }
    }
}

// The frame's region has a hole, and the cube's top inside it is a face of its
// own.
#[test]
fn a_frame_flush_in_the_top_leaves_both_of_its_outlines() {
    for grid in grids() {
        let outer = grid.block([1, 1, 6], [7, 7, 8]);
        let hole = grid.block([3, 3, 5], [5, 5, 9]);
        let frame = Operand {
            body: made(Operation::Subtraction, [&outer, &hole]),
            cells: outer.cells.difference(&hole.cells),
        };
        let cube = cube(&grid);
        assert_oracle([&cube, &frame], grid.unit, "flush frame");
        for pair in [[&cube, &frame], [&frame, &cube]] {
            let joined = result(Operation::Union, pair);
            assert_eq!(counts(joined.body()), [16, 20, 8, 10, 1, 0]);
            let both = result(Operation::Intersection, pair);
            assert_eq!(counts(both.body()), [16, 24, 10, 12, 1, 1]);
        }
    }
}

// Flush with a side and standing on the top: one overlap of each kind.
#[test]
fn a_body_that_is_flush_and_stacked_gives_the_bodies_counted_by_hand() {
    for grid in grids() {
        let cube = cube(&grid);
        let tool = grid.prism(&MIXED, 2, 6);
        assert_oracle([&cube, &tool], grid.unit, "mixed");
        for pair in [[&cube, &tool], [&tool, &cube]] {
            let joined = result(Operation::Union, pair);
            // The tool keeps its corners on the top, at x = 6.
            assert_eq!(counts(joined.body()), [20, 30, 12, 12, 1, 0]);
            let both = result(Operation::Intersection, pair);
            assert_eq!(counts(both.body()), BOX);
        }
        let less = result(Operation::Subtraction, [&cube, &tool]);
        assert_eq!(counts(less.body()), [16, 24, 10, 10, 1, 0]);
        let rest = result(Operation::Subtraction, [&tool, &cube]);
        assert_eq!(counts(rest.body()), [10, 15, 7, 7, 1, 0]);
    }
}

#[test]
fn a_body_and_its_copy_are_merged_whole() {
    for grid in grids() {
        let cube = cube(&grid);
        for operation in OPERATIONS {
            let result = result(operation, [&cube, &cube]);
            let body = result.body();
            if operation == Operation::Subtraction {
                assert!(body.shells().is_empty());
                continue;
            }
            assert_eq!(counts(body), BOX);
            for entity in Inventory::of(body).iter() {
                let entry = result.report().entry(entity);
                let Some(Entry::Merged(of)) = entry else {
                    panic!("{entity:?}: {entry:?}");
                };
                assert_eq!(of.len(), 2, "{entity:?}");
            }
            for fate in result.report().fates().values() {
                assert_eq!(fate.iter().collect::<Vec<_>>(), [&Fate::Merged]);
            }
        }
    }
}

/// The faces of the result that are merged, each with the number it names.
fn merged_faces(result: &BooleanResult) -> Vec<Vec<crate::EntityRef>> {
    let faces = Inventory::of(result.body());
    let faces = faces.iter().filter(|entity| entity.kind == Kind::Face);
    faces
        .filter_map(|face| match result.report().entry(face) {
            Some(Entry::Merged(of)) => Some(of.iter().copied().collect()),
            _ => None,
        })
        .collect()
}

fn fate_of(result: &BooleanResult, entity: crate::EntityRef) -> Vec<Fate> {
    result.report().fates()[&entity].iter().copied().collect()
}

#[test]
fn an_overlap_is_a_merged_face_and_both_of_its_faces_are_in_pieces() {
    for grid in grids() {
        let cube = cube(&grid);
        let corner = grid.block([4, 4, 4], [12, 12, 8]);
        for pair in [[&cube, &corner], [&corner, &cube]] {
            let joined = result(Operation::Union, pair);
            let [region] = &merged_faces(&joined)[..] else {
                panic!("{:?}", merged_faces(&joined));
            };
            assert_eq!(region.len(), 2);
            for &top in region {
                assert_eq!(fate_of(&joined, top), [Fate::InPieces]);
            }
        }
    }
}

/// How the four outline edges and four vertices of a flush pocket come back.
fn outline(result: &BooleanResult) -> [usize; 3] {
    let mut told = [0; 3];
    for entity in Inventory::of(result.body()).iter() {
        match (entity.kind, result.report().entry(entity)) {
            (Kind::Edge, Some(Entry::Piece(_))) => told[0] += 1,
            (Kind::Vertex, Some(Entry::Made { from, .. })) => {
                let of = |kind| from.iter().filter(|of| of.kind == kind).count();
                assert_eq!([from.len(), of(Kind::Vertex), of(Kind::Face)], [2, 1, 1]);
                told[1] += 1;
            }
            (Kind::Vertex | Kind::Edge, Some(Entry::Kept)) => told[2] += 1,
            (Kind::Face, _) => {}
            (_, entry) => panic!("{entity:?}: {entry:?}"),
        }
    }
    told
}

// With the pocket second its outline is drawn on the cube's top, so it gets new
// IDs. With the pocket first it stays its own.
#[test]
fn the_outline_of_a_flush_pocket_keeps_its_ids_only_from_the_first_operand() {
    for grid in grids() {
        let cube = cube(&grid);
        let pocket = grid.block([2, 2, 4], [6, 6, 8]);
        // Four pieces and four new vertices, and the cube's 8 and 12.
        assert_eq!(
            outline(&result(Operation::Union, [&cube, &pocket])),
            [4, 4, 20]
        );
        assert_eq!(
            outline(&result(Operation::Union, [&pocket, &cube])),
            [0, 0, 28]
        );
    }
}

#[test]
fn a_merged_face_stores_both_of_its_faces_as_its_parents() {
    for grid in grids() {
        let cube = cube(&grid);
        for tool in [
            grid.block([2, 2, 4], [6, 6, 8]),
            grid.block([4, 4, 4], [12, 12, 8]),
        ] {
            for pair in [[&cube, &tool], [&tool, &cube]] {
                let (joined, had) = union_with_operands(pair);
                let body = joined.body();
                let [region] = &merged_faces(&joined)[..] else {
                    panic!("{:?}", merged_faces(&joined));
                };
                for had in had {
                    assert_eq!(region.iter().filter(|&&of| had.contains(of)).count(), 1);
                }
                let want: BTreeSet<_> = region.iter().map(|of| of.id).collect();
                let mut merged = 0;
                for (face, _) in body.faces().iter() {
                    let id = body.faces().id(face).unwrap();
                    let face_of = crate::EntityRef::face(id);
                    if matches!(joined.report().entry(face_of), Some(Entry::Merged(_))) {
                        merged += 1;
                        assert_eq!(parents(body, Entity::Face(face)), want);
                    }
                }
                assert_eq!(merged, 1);
            }
        }
    }
}

/// The union, and what the two operands as `run` had them are made of.
#[track_caller]
fn union_with_operands(pair: [&Operand; 2]) -> (BooleanResult, [Inventory; 2]) {
    let [first, second] = on_one_source(pair.map(|operand| &operand.body), 0);
    let had = [Inventory::of(&first), Inventory::of(&second)];
    let options = BooleanOptions::default().with_tolerance(tolerance());
    let joined = run(Operation::Union, first, second, options).unwrap();
    (joined, had)
}

fn parents(body: &Body, entity: Entity) -> BTreeSet<StableId> {
    body.parents(entity).unwrap().iter().copied().collect()
}

// The pocket's 4 outline edges are all drawn. Of the 6 pieces of the corner
// block's edges, 2 are drawn on the top and 4 reach out of the cube.
#[test]
fn a_drawn_edge_stores_the_edge_of_the_second_body_as_its_parent() {
    for grid in grids() {
        let cube = cube(&grid);
        for (tool, pieces) in [
            (grid.block([2, 2, 4], [6, 6, 8]), 4),
            (grid.block([4, 4, 4], [12, 12, 8]), 6),
        ] {
            let (joined, [_, second]) = union_with_operands([&cube, &tool]);
            let body = joined.body();
            let mut found = 0;
            for (edge, _) in body.edges().iter() {
                let id = body.edges().id(edge).unwrap();
                let entry = joined.report().entry(crate::EntityRef::edge(id));
                if let Some(&Entry::Piece(of)) = entry
                    && second.contains(of)
                {
                    assert_eq!(parents(body, Entity::Edge(edge)), BTreeSet::from([of.id]));
                    found += 1;
                }
            }
            assert_eq!(found, pieces);
        }
    }
}

// Where both bodies have a vertex at an end of a drawn edge, that end is not new.
#[test]
fn an_end_of_a_drawn_edge_on_a_vertex_of_the_first_body_is_merged() {
    for grid in grids() {
        let cube = cube(&grid);
        let tool = grid.block([0, 0, 4], [4, 4, 8]);
        let joined = result(Operation::Union, [&cube, &tool]);
        let mut told = [0; 2];
        for vertex in Inventory::of(joined.body()).iter() {
            match (vertex.kind, joined.report().entry(vertex)) {
                (Kind::Vertex, Some(Entry::Made { .. })) => told[0] += 1,
                (Kind::Vertex, Some(Entry::Merged(_))) => told[1] += 1,
                _ => {}
            }
        }
        // Only (0, 0, 8) is a corner of both. New are (4, 4, 8), (4, 0, 4) and
        // (0, 4, 4) in faces of the cube, and (4, 0, 8), (0, 4, 8) and
        // (0, 0, 4) on its edges.
        assert_eq!(told, [6, 1]);
    }
}

// The lid covers the mouth of the pocket, flush with the top and the sides.
#[test]
fn a_lid_flush_over_a_pocket_shuts_a_cavity_and_is_refused() {
    for grid in grids() {
        let outer = cube(&grid);
        let hole = grid.block([2, 2, 4], [6, 6, 8]);
        let cup = made(Operation::Subtraction, [&outer, &hole]);
        let lid = grid.block([0, 0, 6], [8; 3]).body;
        for pair in [[&cup, &lid], [&lid, &cup]] {
            let found = go(Operation::Union, pair, 0);
            let Err(RunError::Refused(error)) = found else {
                panic!("{found:?}");
            };
            assert_eq!(*error.fault(), BooleanFault::VoidResult {});
        }
    }
}

// The cube is two halves joined, so a line crosses its top. The overlap is two
// faces, and both name the pocket's top.
#[test]
fn an_overlap_split_by_a_line_is_two_faces_that_name_one_top_twice() {
    for grid in grids() {
        let halves = made(
            Operation::Union,
            [
                &grid.block([0; 3], [4, 8, 8]),
                &grid.block([4, 0, 0], [8; 3]),
            ],
        );
        let halves = Operand {
            body: halves,
            cells: cube(&grid).cells,
        };
        let pocket = grid.block([2, 2, 4], [6, 6, 8]);
        assert_oracle([&halves, &pocket], grid.unit, "halves");
        for pair in [[&halves, &pocket], [&pocket, &halves]] {
            let joined = result(Operation::Union, pair);
            let regions = merged_faces(&joined);
            let [one, two] = &regions[..] else {
                panic!("{regions:?}");
            };
            let shared: Vec<_> = one.iter().filter(|of| two.contains(of)).collect();
            let [top] = shared[..] else {
                panic!("{regions:?}");
            };
            assert_eq!(fate_of(&joined, *top), [Fate::InPieces]);
        }
    }
}

// One face of each, in two places: the two merged faces name the same two.
#[test]
fn an_overlap_in_two_places_is_two_faces_with_the_same_parents() {
    for grid in grids() {
        let arms = grid.prism(&U, 0, 8);
        let bar = grid.block([-2, 0, 4], [10, 4, 6]);
        assert_oracle([&arms, &bar], grid.unit, "bar flush with the end");
        let joined = result(Operation::Union, [&arms, &bar]);
        let regions = merged_faces(&joined);
        let [one, two] = &regions[..] else {
            panic!("{regions:?}");
        };
        assert_eq!(one, two);
    }
}

/// The edges and vertices of `body` that store `stored`.
fn storing(body: &Body, stored: f64) -> [usize; 2] {
    let edges = body.edges().iter();
    let vertices = body.vertices().iter();
    [
        edges.filter(|(_, e)| e.tolerance() >= Some(stored)).count(),
        vertices
            .filter(|(_, v)| v.tolerance() >= Some(stored))
            .count(),
    ]
}

// The pocket's 4 outline edges and 4 vertices, in either order: drawn on the
// cube's top from the pocket, or its own.
#[test]
fn an_outline_stores_the_tolerance_of_the_pocket_in_both_orders() {
    let grid = PLAIN();
    let cube = cube(&grid).body;
    let pocket = stored(&grid.block([2, 2, 4], [6, 6, 8]).body, 3.0 * T);
    for pair in [[&cube, &pocket], [&pocket, &cube]] {
        let joined = go(Operation::Union, pair, 0).unwrap();
        assert_eq!(storing(joined.body(), 3.0 * T), [4, 4]);
    }
}

#[test]
fn an_edge_of_both_bodies_stores_the_larger_tolerance_where_nothing_is_sewn() {
    let grid = PLAIN();
    let cube = cube(&grid).body;
    // Three of its edges from the corner lie on edges of the cube.
    let corner = stored(&grid.block([0, 0, 4], [4, 4, 8]).body, 3.0 * T);
    for pair in [[&cube, &corner], [&corner, &cube]] {
        let joined = go(Operation::Union, pair, 0).unwrap();
        // The 3 pieces of the cube's edges, and the 6 drawn in its faces.
        assert_eq!(storing(joined.body(), 3.0 * T)[0], 9);
    }
}

/// The cube and a pocket whose top is `rise` over the cube's.
fn raised(rise: f64) -> [Body; 2] {
    let grid = PLAIN();
    let tool = boxed(&grid.to, [2.0, 2.0, 4.0], [6.0, 6.0, 8.0 + rise]);
    [cube(&grid).body, tool.body]
}

#[test]
fn a_pocket_is_flush_only_strictly_under_the_tolerance_from_the_top() {
    for rise in [-T * 63.0 / 64.0, -0.5 * T, 0.5 * T, T * 63.0 / 64.0] {
        let [cube, tool] = raised(rise);
        for pair in [[&cube, &tool], [&tool, &cube]] {
            let joined = go(Operation::Union, pair, 0).unwrap();
            let body = joined.body();
            let [volume, _] = measures(body, 600.0);
            assert!((volume - 512.0).abs() <= 16.0 * T, "{rise}: {volume}");
            assert_eq!(counts(body)[2], 7, "{rise}");
            let both = go(Operation::Intersection, pair, 0).unwrap();
            assert_eq!(counts(both.body()), BOX, "{rise}");
        }
    }
    // Just the tolerance under, or more, it is a cavity under the top.
    for rise in [-T, -T * 65.0 / 64.0] {
        let [cube, tool] = raised(rise);
        let joined = go(Operation::Union, [&cube, &tool], 0).unwrap();
        assert_eq!(counts(joined.body()), BOX, "{rise}");
        let found = go(Operation::Subtraction, [&cube, &tool], 0);
        let Err(RunError::Refused(error)) = found else {
            panic!("{rise}: {found:?}");
        };
        assert_eq!(*error.fault(), BooleanFault::VoidResult {}, "{rise}");
    }
}

#[test]
fn a_pocket_that_stands_out_by_exactly_the_tolerance_is_refused_for_the_guard_band() {
    let [cube, tool] = raised(T);
    for operation in OPERATIONS {
        for pair in [[&cube, &tool], [&tool, &cube]] {
            let found = go(operation, pair, 0);
            let Err(RunError::Refused(error)) = found else {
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

// Only a point inside the frame of the region can place the top, and none may
// be on the outline.
#[test]
fn a_tool_flush_with_nearly_the_whole_top_gives_the_bodies_of_the_cells() {
    for grid in grids() {
        let cube = grid.block([0; 3], [16; 3]);
        let tool = grid.block([1, 1, 14], [15, 15, 16]);
        assert_oracle([&cube, &tool], grid.unit, "nearly whole");
    }
}

/// A plate from 0 to 8 along y and from `x` to `x + 4`, with its top `rise`
/// over z = 4.
fn plate(x: f64, rise: f64) -> Body {
    boxed(&world(), [x, 0.0, 0.0], [x + 4.0, 8.0, 4.0 + rise]).body
}

#[test]
fn three_plates_stepping_by_under_the_tolerance_give_one_body_in_every_order() {
    for step in [0.25 * T, 0.4 * T] {
        let plates = [0.0, 1.0, 2.0].map(|i| plate(2.0 * i, i * step));
        for order in ORDERS {
            let [a, b, c] = order.map(|i| plates[i].duplicate());
            let two = go(Operation::Union, [&a, &b], 0).unwrap();
            let three = go(Operation::Union, [two.body(), &c], 0).unwrap();
            let body = three.body();
            assert_eq!(counts(body)[4], 1, "{order:?}");
            let [volume, _] = measures(body, 600.0);
            assert!((volume - 256.0).abs() <= 100.0 * T, "{order:?}: {volume}");
        }
    }
}

// The order only picks which typed refusal comes back.
#[test]
fn three_plates_stepping_by_half_the_tolerance_or_more_are_refused_in_every_order() {
    for (step, order) in [0.5 * T, T]
        .into_iter()
        .flat_map(|step| ORDERS.map(|order| (step, order)))
    {
        let plates = [0.0, 1.0, 2.0].map(|i| plate(2.0 * i, i * step));
        let [a, b, c] = order.map(|i| plates[i].duplicate());
        let found = go(Operation::Union, [&a, &b], 0)
            .and_then(|two| go(Operation::Union, [two.body(), &c], 0));
        let Err(RunError::Refused(error)) = found else {
            panic!("{order:?}: {found:?}");
        };
        let fault = error.fault();
        assert!(
            matches!(
                fault,
                BooleanFault::GuardBandViolation { .. } | BooleanFault::AmbiguousVertices { .. }
            ),
            "{order:?}: {fault:?}"
        );
    }
}

#[test]
fn three_slabs_stacked_with_gaps_under_the_tolerance_give_one_body_in_every_order() {
    let gap = T * 63.0 / 64.0;
    let slabs = [0.0, 1.0, 2.0].map(|i| {
        let low = i * (4.0 + gap);
        boxed(&world(), [0.0, 0.0, low], [8.0, 8.0, low + 4.0]).body
    });
    for order in ORDERS {
        let [a, b, c] = order.map(|i| slabs[i].duplicate());
        let two = go(Operation::Union, [&a, &b], 0).unwrap();
        let three = go(Operation::Union, [two.body(), &c], 0).unwrap();
        assert_eq!(counts(three.body())[4], 1, "{order:?}");
    }
}

#[test]
fn a_tube_sunk_round_an_equal_hole_is_joined_for_either_seam_of_the_bore() {
    let cube = cube(&PLAIN()).body;
    for seam in [0.3, 1.3] {
        let bore = drum(&world(), [4.0, 4.0, 5.0], [2.0, 4.0], seam).body;
        let [outer, bore] = on_one_source([&cube, &bore], 0);
        let holed = go(Operation::Subtraction, [&outer, &bore], 0).unwrap();
        let outer = drum(&world(), [4.0, 4.0, 7.0], [3.0, 3.0], 0.3).body;
        let core = drum(&world(), [4.0, 4.0, 6.0], [2.0, 5.0], 0.3).body;
        let tube = go(Operation::Subtraction, [&outer, &core], 0).unwrap();
        // A third of the tube's height is in the cube.
        let rest = 512.0 - 12.0 * PI;
        for (operation, swapped, want) in [
            (Operation::Union, false, rest + 10.0 * PI),
            (Operation::Union, true, rest + 10.0 * PI),
            (Operation::Intersection, false, 5.0 * PI),
            (Operation::Intersection, true, 5.0 * PI),
            (Operation::Subtraction, false, rest - 5.0 * PI),
            (Operation::Subtraction, true, 10.0 * PI),
        ] {
            let mut pair = [holed.body(), tube.body()];
            if swapped {
                pair.reverse();
            }
            let made = go(operation, pair, 0).unwrap();
            let found = measures(made.body(), 600.0)[0];
            assert!((found - want).abs() < 1e-6 * want, "{seam}: {found} {want}");
        }
    }
}

// Each pair shares the rim at its foot, and the top of the second is cut at a
// lean inside the first's wall.
#[test]
fn drums_that_share_a_whole_rim_are_still_refused() {
    let low = drum(&world(), [0.0; 3], [2.0, 4.0], 0.3).body;
    let high = slanted(0.0, 2.0, 0.3);
    assert_fault([&low, &high], |fault| {
        matches!(fault, BooleanFault::EdgeOnFace { .. })
    });
    // Two rings with the same bore.
    let cut = leaned(&ringed(0.0), [0.0, 0.0, 2.0], Off::Above);
    assert_fault([&ringed(0.0), &cut], |fault| {
        matches!(fault, BooleanFault::EdgeOnFace { .. })
    });
}

// Each pair shares half of its height: the walls are on one another.
#[test]
fn drums_and_rings_that_share_half_their_height_are_joined() {
    let low = drum(&world(), [0.0; 3], [2.0, 4.0], 0.3).body;
    let high = drum(&world(), [0.0, 0.0, 2.0], [2.0, 4.0], 0.3).body;
    let union = body(24.0 * PI, 32.0 * PI, [4, 7, 5]);
    let half = body(8.0 * PI, 16.0 * PI, [2, 3, 3]);
    assert_calls([&low, &high], [union, half, half, half], 1.0, "drums");
    let union = body(30.0 * PI, 70.0 * PI, [8, 14, 8]);
    let half = body(10.0 * PI, 30.0 * PI, [4, 6, 4]);
    let pair = [&ringed(0.0), &ringed(2.0)];
    assert_calls(pair, [union, half, half, half], 1.0, "rings");
}

/// A ring of radius 3 with a bore of 2, from `z` up by 4.
fn ringed(z: f64) -> Body {
    let outer = drum(&world(), [0.0, 0.0, z], [3.0, 4.0], 0.3).body;
    let bore = drum(&world(), [0.0, 0.0, z - 1.0], [2.0, 6.0], 0.3).body;
    let [outer, bore] = on_one_source([&outer, &bore], 0);
    let made = go(Operation::Subtraction, [&outer, &bore], 0).unwrap();
    made.body().duplicate()
}

// A drum on an equal drum, and a ring on a ring with the same bore.
#[test]
fn bodies_end_to_end_with_a_whole_rim_are_joined() {
    let low = drum(&world(), [0.0; 3], [2.0, 4.0], 0.3).body;
    let high = drum(&world(), [0.0, 0.0, 4.0], [2.0, 4.0], 0.3).body;
    let less = body(16.0 * PI, 24.0 * PI, [2, 3, 3]);
    let told = [body(32.0 * PI, 40.0 * PI, [3, 5, 4]), None, less, less];
    assert_calls([&low, &high], told, 1.0, "drums");
    let less = body(20.0 * PI, 50.0 * PI, [4, 6, 4]);
    let told = [body(40.0 * PI, 90.0 * PI, [6, 10, 6]), None, less, less];
    assert_calls([&ringed(0.0), &ringed(4.0)], told, 1.0, "rings");
}

#[test]
fn a_drum_on_the_mouth_of_an_equal_blind_hole_is_still_refused() {
    let cube = cube(&PLAIN()).body;
    for seam in [0.3, 1.3] {
        let bore = drum(&world(), [4.0, 4.0, 5.0], [2.0, 4.0], seam).body;
        let [outer, bore] = on_one_source([&cube, &bore], 0);
        let holed = go(Operation::Subtraction, [&outer, &bore], 0).unwrap();
        // A tube round the hole that reaches into the cube has its bore on the
        // wall of the hole, with both solids outside it. A cap that reaches
        // into the hole is answered: see
        // `a_cap_sunk_in_a_blind_hole_shuts_a_cavity_in`.
        let outer = drum(&world(), [4.0, 4.0, 6.0], [3.0, 4.0], 0.3).body;
        let core = drum(&world(), [4.0, 4.0, 5.0], [2.0, 6.0], 0.3).body;
        let tube = go(Operation::Subtraction, [&outer, &core], 0).unwrap();
        // The foot is cut at a lean inside the hole.
        let tube = leaned(tube.body(), [4.0, 4.0, 7.0], Off::Below);
        assert_fault([holed.body(), &tube], |fault| {
            matches!(fault, BooleanFault::EdgeOnFace { .. })
        });
    }
}

// The cap shuts the foot of the pocket in.
#[test]
fn a_cap_sunk_in_a_blind_hole_shuts_a_cavity_in() {
    let cube = cube(&PLAIN()).body;
    for seam in [0.3, 1.3] {
        let bore = drum(&world(), [4.0, 4.0, 5.0], [2.0, 4.0], seam).body;
        let [outer, bore] = on_one_source([&cube, &bore], 0);
        let holed = go(Operation::Subtraction, [&outer, &bore], 0).unwrap();
        let cap = drum(&world(), [4.0, 4.0, 7.0], [2.0, 3.0], 0.3).body;
        let pocketed = [512.0 - 12.0 * PI, 384.0 + 12.0 * PI];
        let whole = [12.0 * PI, 20.0 * PI];
        let pairs = [
            ([holed.body(), &cap], pocketed),
            ([&cap, holed.body()], whole),
        ];
        for (pair, alone) in pairs {
            let found = go(Operation::Union, pair, 0);
            let Err(RunError::Refused(error)) = found else {
                panic!("{found:?}");
            };
            let shut = matches!(error.fault(), BooleanFault::VoidResult {});
            assert!(shut, "{error:?}");
            let shared = go(Operation::Intersection, pair, 0).unwrap();
            assert!(shared.body().shells().is_empty());
            let less = go(Operation::Subtraction, pair, 0).unwrap();
            let found = measures(less.body(), 600.0);
            for (found, want) in found.into_iter().zip(alone) {
                assert!((found - want).abs() < 1e-6 * want, "{found} not {want}");
            }
        }
    }
}

// The two share the rim only, so a union of them would touch itself there.
#[test]
fn a_drum_on_the_mouth_of_an_equal_blind_hole_only_touches_it() {
    let cube = cube(&PLAIN()).body;
    for seam in [0.3, 1.3] {
        let bore = drum(&world(), [4.0, 4.0, 5.0], [2.0, 4.0], seam).body;
        let [outer, bore] = on_one_source([&cube, &bore], 0);
        let holed = go(Operation::Subtraction, [&outer, &bore], 0).unwrap();
        let cap = drum(&world(), [4.0, 4.0, 8.0], [2.0, 3.0], 0.3).body;
        let pocketed = [512.0 - 12.0 * PI, 384.0 + 12.0 * PI];
        let short = [12.0 * PI, 20.0 * PI];
        let pairs = [
            ([holed.body(), &cap], pocketed),
            ([&cap, holed.body()], short),
        ];
        for (pair, alone) in pairs {
            let found = go(Operation::Union, pair, 0);
            let Err(RunError::Refused(error)) = found else {
                panic!("{found:?}");
            };
            let touches = matches!(error.fault(), BooleanFault::NonManifoldResult { .. });
            assert!(touches, "{error:?}");
            let shared = go(Operation::Intersection, pair, 0).unwrap();
            assert!(shared.body().shells().is_empty());
            let rest = go(Operation::Subtraction, pair, 0).unwrap();
            let found = measures(rest.body(), 600.0);
            for (found, want) in found.into_iter().zip(alone) {
                assert!((found - want).abs() < 1e-6 * want, "{found} not {want}");
            }
        }
    }
}

#[test]
fn a_round_rim_that_touches_an_edge_of_the_top_is_tangent_contact() {
    let cube = cube(&PLAIN()).body;
    for seam in [0.0, 0.3] {
        let drum = drum(&world(), [6.0, 4.0, 8.0], [2.0, 3.0], seam).body;
        assert_fault([&cube, &drum], |fault| {
            matches!(fault, BooleanFault::TangentContact { .. })
        });
    }
}

const ORDERS: [[usize; 3]; 4] = [[0, 1, 2], [2, 1, 0], [1, 2, 0], [0, 2, 1]];

/// That each operation is refused in both orders, with a fault that `right`
/// takes.
#[track_caller]
fn assert_fault([a, b]: [&Body; 2], right: fn(&BooleanFault) -> bool) {
    for operation in OPERATIONS {
        for pair in [[a, b], [b, a]] {
            let found = go(operation, pair, 0);
            let Err(RunError::Refused(error)) = found else {
                panic!("{operation:?}: {found:?}");
            };
            assert!(right(error.fault()), "{operation:?}: {:?}", error.fault());
        }
    }
}
