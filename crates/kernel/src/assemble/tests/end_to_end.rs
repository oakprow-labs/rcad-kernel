//! Boxes from two operands to a checked result, through `run`
//! (docs/plan.md P5-32).
//!
//! One box spans 2 to 5 on each axis, and the other is in each of the 13
//! relations to it on each axis, so there are 13³ = 2197 pairs. In 930 of them
//! no face, edge or vertex of one touches the other: the 2197 - 11³ = 866 that
//! an axis holds apart, and the 4³ = 64 that cross or nest with no two ends at
//! one coordinate. Each of those is checked in full: all three operations, both
//! orders of the operands, against the cells of P5-10. The other 1267 have faces
//! on one plane that meet or overlap. Each of them is run too, and must give a
//! typed error or the right body. Where the faces that overlap have a box on
//! each side, the pipeline takes them; where both boxes are on one side, it does
//! not yet (P5-38).
//!
//! The relations are dealt out to parts, which run as tests side by side.

use super::*;
use crate::boolean::run::{RunError, run};
use crate::{BooleanFault, BooleanOptions, BooleanResult, Inventory};
use test_bodies::cells::Cells;
use test_bodies::same::{compare, compare_shapes};
use topology::BodyRecord;

/// The round trip of P5-31: `body` saved as JSON, loaded, checked and compared
/// with itself, with its volume and area if `measured`. The helper of the
/// integration tests imports its neighbours there, so it cannot be used here.
pub(super) fn round_trip(body: &Body, measured: bool) -> Body {
    round_trip_at(body, measured, tolerance())
}

pub(super) fn round_trip_at(body: &Body, measured: bool, tolerance: Tolerance) -> Body {
    let saved = serde_json::to_string(&body.record().unwrap()).unwrap();
    let record: BodyRecord = serde_json::from_str(&saved).unwrap();
    let loaded = Body::from_record(&record, IdSource::new(), tolerance).unwrap();
    loaded.validate(tolerance).unwrap();
    loaded.validate_geometry(tolerance).unwrap();
    let compare = if measured { compare } else { compare_shapes };
    assert_eq!(compare(body, &loaded, tolerance), Ok(()));
    loaded
}

/// The 13 ways an interval can be related to the one from `LOW` to `HIGH`.
const RELATIONS: [[i32; 2]; 13] = [
    [0, 1],
    [0, 2],
    [0, 3],
    [2, 3],
    [3, 4],
    [4, 5],
    [2, 5],
    [6, 7],
    [5, 6],
    [4, 6],
    [2, 6],
    [1, 6],
    [1, 5],
];
const LOW: i32 = 2;
const HIGH: i32 = 5;

/// The second box, as its stretch along each axis.
type Relation = [[i32; 2]; 3];

fn touches(relation: &Relation) -> bool {
    let apart = relation.iter().any(|&[low, high]| high < LOW || low > HIGH);
    let at_an_end = |end: i32| end == LOW || end == HIGH;
    let level = relation.iter().flatten().any(|&end| at_an_end(end));
    !apart && level
}

fn relations(touching: bool) -> Vec<Relation> {
    let mut found = Vec::new();
    for x in RELATIONS {
        for y in RELATIONS {
            for z in RELATIONS {
                if touches(&[x, y, z]) == touching {
                    found.push([x, y, z]);
                }
            }
        }
    }
    found
}

/// Where the boxes are: the frame of the grid, and the length of its unit.
#[derive(Clone, Copy)]
struct Placed {
    to: Frame,
    scale: f64,
}

/// Along the model's axes with a unit of 1 mm, or turned and moved at random.
/// The smallest unit is 128 tolerances, so that no gap is in the guard band.
fn placed(which: usize) -> Placed {
    let scale = [1.0, 0.125, 1.0, 1000.0][which];
    let to = if which == 0 {
        world()
    } else {
        let mut random = Placements::new(which as u64, 50.0, tolerance()).unwrap();
        turned(&mut random, 40.0 * scale)
    };
    Placed { to, scale }
}

impl Placed {
    fn boxed(&self, low: [i32; 3], high: [i32; 3]) -> Solid {
        let at = |corner: [i32; 3]| corner.map(|x| f64::from(x) * self.scale);
        boxed(&self.to, at(low), at(high))
    }

    fn point(&self, at: [f64; 3]) -> Point3 {
        let [x, y, z] = at.map(|x| x * self.scale);
        self.to.origin() + self.to.x_axis() * x + self.to.y_axis() * y + self.to.z_axis() * z
    }
}

fn of_cells(operation: Operation, [first, second]: [&Cells; 2]) -> Cells {
    match operation {
        Operation::Union => first.union(second),
        Operation::Intersection => first.intersection(second),
        Operation::Subtraction => first.difference(second),
    }
}

/// Volume, area and the Euler characteristic of the boundary.
type Totals = [f64; 3];

pub(super) fn totals(body: &Body, scale: f64) -> Totals {
    let [v, e, f, l, ..] = counts(body).map(|n| n as f64);
    let [volume, area] = measures(body, 500.0 * scale.powi(3));
    [
        volume / scale.powi(3),
        area / scale.powi(2),
        v - e + 2.0 * f - l,
    ]
}

fn assert_totals(found: Totals, want: Totals, what: &str) {
    for (i, name) in ["volume", "area", "χ"].into_iter().enumerate() {
        let off = (found[i] - want[i]).abs();
        assert!(off < 1e-6, "{what}: {name} {found:?}, not {want:?}");
    }
}

fn totals_of_cells(cells: &Cells) -> Totals {
    [
        cells.volume() as f64,
        cells.area() as f64,
        cells.boundary_euler() as f64,
    ]
}

fn sum(a: Totals, b: Totals) -> Totals {
    [0, 1, 2].map(|i| a[i] + b[i])
}

const MEASURED: u64 = 32;

/// The two boxes of a relation in one of the two orders.
struct Pair<'a> {
    placed: Placed,
    solids: [&'a Solid; 2],
    cells: [&'a Cells; 2],
}

impl Pair<'_> {
    fn run(&self, operation: Operation) -> Result<BooleanResult, RunError> {
        let [first, second] = on_one_source(self.solids.map(|solid| &solid.body), 0);
        let options = BooleanOptions::default().with_tolerance(tolerance());
        run(operation, first, second, options)
    }

    /// That `result` is what the cells have, by its counts, its measures, its
    /// report, points in and round it, and what is loaded from what it saves.
    /// The independent measure of P5-9 takes most of a second on ten bodies, so
    /// only about one round trip in `MEASURED` uses it; the others ask the
    /// kernel for the volume and area of what was loaded.
    fn assert_right(
        &self,
        result: &BooleanResult,
        operation: Operation,
        rng: &mut Rng,
        what: &str,
    ) -> Totals {
        let want = of_cells(operation, self.cells);
        assert!(want.is_manifold() && want.cavities() == 0, "{what}: a body");
        let body = result.body();
        let [.., shells, genus] = counts(body);
        assert_eq!(shells, want.lumps(), "{what}");
        assert_eq!(Some(genus), want.genus(), "{what}");
        let found = totals(body, self.placed.scale);
        assert_totals(found, totals_of_cells(&want), what);
        // The operands of `run` have these IDs: each call starts a new source.
        let operands = on_one_source(self.solids.map(|solid| &solid.body), 0);
        let before = operands.each_ref().map(Inventory::of);
        let checked = result.report().check(&before, &Inventory::of(body), 0);
        assert_eq!(checked, Ok(()), "{what}");
        self.assert_points(body, operation, rng);
        let loaded = round_trip(body, rng.below(MEASURED) == 0);
        assert_totals(totals(&loaded, self.placed.scale), found, what);
        found
    }

    /// Points in the cells of the two boxes, and points anywhere round them.
    fn assert_points(&self, body: &Body, operation: Operation, rng: &mut Rng) {
        let solid = locate_solid::Solid::new(body, tolerance()).unwrap();
        let [first, second] = self.cells;
        let filled: Vec<_> = grid()
            .filter(|&cell| first.contains(cell) || second.contains(cell))
            .collect();
        let mut asked = 0;
        while asked < 6 {
            let cell = if asked < 4 {
                filled[rng.below(filled.len() as u64) as usize].map(f64::from)
            } else {
                [0; 3].map(|_| rng.below(9) as f64 - 1.0)
            };
            let at = self.placed.point(cell.map(|low| low + rng.unit()));
            let shapes = self.solids.map(|solid| &solid.shape);
            asked += u32::from(assert_point(solid.as_ref(), operation, shapes, at));
        }
    }

    /// All three operations, in both orders: each right, or the cavity that the
    /// cells have. Then the identities of volume, area and Euler characteristic:
    /// union and intersection add up to the two boxes. So do the two
    /// differences, but for their volumes, which lack what is in both twice; and
    /// the volume of a difference is that of its first box less that.
    fn assert_all(pairs: [&Self; 2], rng: &mut Rng, what: &str) {
        let found = [0, 1].map(|order| {
            let pair = pairs[order];
            OPERATIONS.map(|operation| {
                let what = format!("{what} {order} {operation:?}");
                match pair.run(operation) {
                    Ok(result) => Some(pair.assert_right(&result, operation, rng, &what)),
                    Err(RunError::Refused(error)) => {
                        assert_eq!(*error.fault(), BooleanFault::VoidResult {}, "{what}");
                        assert!(of_cells(operation, pair.cells).cavities() > 0, "{what}");
                        None
                    }
                    Err(error) => panic!("{what}: {error:?}"),
                }
            })
        });
        let boxes = pairs[0].cells.map(totals_of_cells);
        let whole = sum(boxes[0], boxes[1]);
        let [union, both, less] = found[0];
        let [other_union, other_both, rest] = found[1];
        let (union, both) = (union.unwrap(), both.unwrap());
        assert_totals(sum(union, both), whole, what);
        assert_totals(sum(other_union.unwrap(), other_both.unwrap()), whole, what);
        if let (Some(less), Some(rest)) = (less, rest) {
            let [_, area, euler] = whole;
            let volume = whole[0] - 2.0 * both[0];
            assert_totals(sum(less, rest), [volume, area, euler], what);
        }
        for (difference, of) in [(less, boxes[0]), (rest, boxes[1])] {
            if let Some(difference) = difference {
                let volume = of[0] - both[0];
                assert!((difference[0] - volume).abs() < 1e-6, "{what}");
            }
        }
    }
}

/// The cells that either box can have.
fn grid() -> impl Iterator<Item = [i32; 3]> {
    (0..343).map(|i| [i / 49, i / 7 % 7, i % 7])
}

/// The relations of one part out of `of`, each with its boxes in both orders.
fn for_each_of_part(
    touching: bool,
    placed: Placed,
    [part, of]: [usize; 2],
    mut check: impl FnMut([&Pair<'_>; 2], &str),
) -> usize {
    let first = placed.boxed([LOW; 3], [HIGH; 3]);
    let cube = Cells::block([LOW; 3], [HIGH; 3]);
    let all = relations(touching);
    let mine = all.iter().skip(part).step_by(of);
    for relation in mine.clone() {
        let [low, high] = [0, 1].map(|end| relation.map(|stretch| stretch[end]));
        let second = placed.boxed(low, high);
        let others = Cells::block(low, high);
        let pair = |solids, cells| Pair {
            placed,
            solids,
            cells,
        };
        let one = pair([&first, &second], [&cube, &others]);
        let other = pair([&second, &first], [&others, &cube]);
        check([&one, &other], &format!("{low:?} {high:?}"));
    }
    mine.count()
}

const APART_PARTS: usize = 8;

fn assert_apart(which: usize, part: usize) {
    let mut rng = Rng::new((APART_PARTS * which + part) as u64);
    let count = for_each_of_part(false, placed(which), [part, APART_PARTS], |pairs, what| {
        Pair::assert_all(pairs, &mut rng, what);
    });
    assert!(count >= 930 / APART_PARTS);
}

const TOUCHING_PARTS: usize = 6;

/// On how many axes the second box ends where the first begins, or begins
/// where it ends: 3 if they share a corner and nothing else, 2 if a stretch of
/// an edge line, and less if faces on one plane overlap.
fn axes_that_only_meet(relation: &Relation) -> usize {
    let meet = |&&[low, high]: &&[i32; 2]| high == LOW || low == HIGH;
    relation.iter().filter(meet).count()
}

/// What boxes that touch give. Where they share a corner or a stretch of an edge
/// line there is a body, or for the union the two boxes that touch there, which
/// no body can be. Where faces on one plane overlap with a box on each side,
/// there is a body, and where both boxes are on one side they are refused, as an
/// edge of one shares a stretch with a face of the other. A body that does come
/// has to be what the cells have.
fn assert_touching(which: usize, part: usize) {
    let mut rng = Rng::new(part as u64);
    let dealt = [part, TOUCHING_PARTS];
    let mut mine = relations(true)
        .into_iter()
        .skip(part)
        .step_by(TOUCHING_PARTS);
    for_each_of_part(true, placed(which), dealt, |pairs, what| {
        // With one such axis the boxes stand on one another, and with more
        // they share no part of a face.
        let shared = axes_that_only_meet(&mine.next().unwrap());
        let (stands, meets) = (shared >= 1, shared >= 2);
        for (order, pair) in pairs.into_iter().enumerate() {
            for operation in OPERATIONS {
                let what = format!("{what} {order} {operation:?}");
                let touching = meets && operation == Operation::Union;
                match pair.run(operation) {
                    Ok(result) => {
                        assert!(stands && !touching, "{what}: a body");
                        pair.assert_right(&result, operation, &mut rng, &what);
                    }
                    Err(RunError::Refused(error)) => {
                        let right = match error.fault() {
                            BooleanFault::NonManifoldResult { .. } => touching,
                            BooleanFault::EdgeOnFace { .. } => !stands,
                            _ => false,
                        };
                        assert!(right, "{what}: {:?}", error.fault());
                    }
                    Err(error) => panic!("{what}: {error:?}"),
                }
            }
        }
    });
}

#[test]
fn the_relations_that_touch_are_counted_by_what_they_share() {
    let mut counts = [0; 4];
    for relation in relations(true) {
        counts[axes_that_only_meet(&relation)] += 1;
    }
    let [one, two, edge_line, corner] = counts;
    assert_eq!([corner, edge_line, one + two], [8, 108, 1151]);
    assert_eq!([one, two], [665, 486]);
    // Three operations in two orders: the bodies, the unions that touch in a
    // point, and the refusals.
    let meet = corner + edge_line;
    let calls = [4 * meet + 6 * two, 2 * meet, 6 * one];
    assert_eq!(calls, [3380, 232, 3990]);
}

#[test]
fn a_box_that_touches_a_cube_at_one_corner_is_subtracted_whole() {
    let cube = boxed(&world(), [0.0; 3], [8.0; 3]);
    let small = boxed(&world(), [8.0; 3], [12.0; 3]);
    let options = BooleanOptions::default().with_tolerance(tolerance());
    for (pair, volume) in [([&cube, &small], 512.0), ([&small, &cube], 64.0)] {
        let [first, second] = on_one_source(pair.map(|solid| &solid.body), 0);
        let result = run(Operation::Subtraction, first, second, options.clone()).unwrap();
        assert_eq!(counts(result.body()), [8, 12, 6, 6, 1, 0]);
        let [found, _] = measures(result.body(), 500.0);
        assert!((found - volume).abs() < 1e-6, "{found}");
    }
}

#[test]
fn the_relations_in_which_nothing_touches_are_counted() {
    let (apart, touching) = (relations(false), relations(true));
    assert_eq!(apart.len(), 13 * 13 * 13 - 11 * 11 * 11 + 4 * 4 * 4);
    assert_eq!([apart.len(), touching.len()], [930, 1267]);
    // Every relation is in one part of its kind.
    for (all, parts) in [(apart, APART_PARTS), (touching, TOUCHING_PARTS)] {
        let dealt: usize = (0..parts)
            .map(|part| all.iter().skip(part).step_by(parts).count())
            .sum();
        assert_eq!(dealt, all.len());
    }
}

/// A test for each part, at one placement.
macro_rules! parts {
    ($($module:ident: $check:ident($which:literal) => $($name:ident = $part:literal),+;)+) => {$(
        mod $module {
            $(
                #[test]
                fn $name() {
                    super::$check($which, $part);
                }
            )+
        }
    )+};
}

parts! {
    along_the_axes: assert_apart(0) =>
        a = 0, b = 1, c = 2, d = 3, e = 4, f = 5, g = 6, h = 7;
    turned_and_small: assert_apart(1) =>
        a = 0, b = 1, c = 2, d = 3, e = 4, f = 5, g = 6, h = 7;
    turned: assert_apart(2) =>
        a = 0, b = 1, c = 2, d = 3, e = 4, f = 5, g = 6, h = 7;
    turned_and_large: assert_apart(3) =>
        a = 0, b = 1, c = 2, d = 3, e = 4, f = 5, g = 6, h = 7;
    touching_along_the_axes: assert_touching(0) =>
        a = 0, b = 1, c = 2, d = 3, e = 4, f = 5;
    touching_turned: assert_touching(2) =>
        a = 0, b = 1, c = 2, d = 3, e = 4, f = 5;
}
