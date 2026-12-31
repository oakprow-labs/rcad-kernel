//! All 2197 relations of two upright boxes through the public boolean
//! (docs/plan.md P5-40).
//!
//! One box spans 2 to 5 on each axis. The other is in each of the 13 relations
//! of an interval to that one on each axis. What each call must give is worked
//! out here from unit cells, with no code of the kernel or of its test support.

use std::collections::{BTreeMap, BTreeSet};

use geometry::{Point3, Vector3};
use rcad_kernel::{
    BooleanError, BooleanFault, BooleanOptions, BooleanResult, EntityRef, Entry, Inventory,
    Operation, boolean,
};
use topology::{Body, IdSource, LoopBoundary, MeasureOptions, StableId};

use crate::boolean::{frame, of_model, saved, tolerance};

/// A lattice point, or the unit cell whose lowest corner it is.
type At = [i32; 3];
/// The lowest and the highest corner of a box.
type Cube = [At; 2];
/// The 13 ways an interval can be related to the one from 2 to 5.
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
const CUBE: Cube = [[2; 3], [5; 3]];
const AXES: [usize; 3] = [0, 1, 2];

// The oracle.

/// A boundary square: the axis it faces along, its plane, and its place in it.
type Square = [i32; 4];

/// Which operand faces a boundary square lies on: whether it faces down the
/// axis, and whether it is on a face of the first and of the second box.
type Label = (bool, bool, bool);

/// The vertices of each loop of a face, and the face of each operand it is on.
type Face = (BTreeSet<BTreeSet<At>>, BTreeSet<(usize, i32, i32)>);

#[derive(Debug, PartialEq)]
struct Shape {
    vertices: BTreeSet<At>,
    edges: BTreeSet<[At; 2]>,
    faces: BTreeSet<BTreeSet<BTreeSet<At>>>,
}

#[derive(Debug)]
enum Expected {
    Body {
        volume: i32,
        area: i32,
        shape: Shape,
        /// Each face with the operand faces it is on.
        sources: BTreeSet<Face>,
    },
    NonManifold,
    Void,
}

fn inside(cube: Cube, cell: At) -> bool {
    AXES.iter()
        .all(|&d| cube[0][d] <= cell[d] && cell[d] < cube[1][d])
}

fn step(mut at: At, d: usize, by: i32) -> At {
    at[d] += by;
    at
}

/// Every point from -1 to 4 on each axis, which has room round two boxes on
/// the lattice of their own ends.
fn lattice() -> impl Iterator<Item = At> {
    (0..216).map(|i| [i / 36 - 1, i / 6 % 6 - 1, i % 6 - 1])
}

/// The parts of `set` that steps from one member to the next hold together.
fn parts<T: Copy + Ord>(set: &BTreeSet<T>, next: impl Fn(T) -> Vec<T>) -> Vec<BTreeSet<T>> {
    let mut left = set.clone();
    let mut found = Vec::new();
    while let Some(first) = left.pop_first() {
        let mut part = BTreeSet::from([first]);
        let mut open = vec![first];
        while let Some(one) = open.pop() {
            for other in next(one) {
                if left.remove(&other) {
                    part.insert(other);
                    open.push(other);
                }
            }
        }
        found.push(part);
    }
    found
}

fn neighbours(cell: At) -> [At; 6] {
    std::array::from_fn(|i| step(cell, i / 2, if i % 2 == 0 { -1 } else { 1 }))
}

/// Whether the cells round `point` are all right: those filled hold together
/// through faces, and so do those empty.
fn manifold_at(filled: &BTreeSet<At>, point: At) -> bool {
    // Bit `d` of a cell's number says that it is below the point on axis `d`.
    let round = (0..8).filter(|i| filled.contains(&AXES.map(|d| point[d] - (i >> d & 1))));
    let mask = round.fold(0_u32, |mask, i| mask | 1 << i);
    [mask, !mask & 0xff].into_iter().all(one_piece)
}

/// Whether the cells of `mask` hold together through faces.
fn one_piece(mask: u32) -> bool {
    let lowest = (0..8).find(|i| mask >> i & 1 == 1);
    let mut held = lowest.map_or(0, |i| 1 << i);
    for _ in 0..8 {
        for i in 0..8 {
            if held >> i & 1 == 1 {
                held |= AXES.iter().fold(0, |next, &d| next | 1 << (i ^ 1 << d)) & mask;
            }
        }
    }
    held == mask
}

/// Whether an empty cell cannot be reached from outside.
fn holds_a_cavity(filled: &BTreeSet<At>) -> bool {
    let index = |at: At| {
        let in_range = at.iter().all(|x| (-1..5).contains(x));
        in_range.then(|| (36 * (at[0] + 1) + 6 * (at[1] + 1) + at[2] + 1) as usize)
    };
    let mut reached = [false; 216];
    reached[0] = true;
    let mut open = vec![[-1; 3]];
    while let Some(cell) = open.pop() {
        for next in neighbours(cell) {
            if let Some(i) = index(next)
                && !reached[i]
                && !filled.contains(&next)
            {
                reached[i] = true;
                open.push(next);
            }
        }
    }
    reached.iter().filter(|&&one| one).count() + filled.len() < 216
}

/// The other two axes, in order.
fn across(d: usize) -> [usize; 2] {
    [[1, 2], [0, 2], [0, 1]][d]
}

/// The four corners of a square in order round it.
fn corners([d, plane, u, v]: Square) -> [At; 4] {
    let [a, b] = across(d as usize);
    [[0, 0], [1, 0], [1, 1], [0, 1]].map(|[i, j]| {
        let mut at = [plane; 3];
        at[a] = u + i;
        at[b] = v + j;
        at
    })
}

fn sides(square: Square) -> [[At; 2]; 4] {
    let at = corners(square);
    std::array::from_fn(|i| {
        let mut side = [at[i], at[(i + 1) % 4]];
        side.sort();
        side
    })
}

fn axis_of([a, b]: [At; 2]) -> usize {
    AXES.into_iter().find(|&d| a[d] != b[d]).unwrap()
}

/// The faces of `cube` that `square` is part of, as plane and way out.
fn on_face(cube: Cube, [d, plane, u, v]: Square) -> Option<i32> {
    let d = d as usize;
    let [a, b] = across(d);
    let within = |axis: usize, x: i32| cube[0][axis] <= x && x < cube[1][axis];
    let end = [cube[0][d], cube[1][d]].iter().position(|&x| x == plane)?;
    (within(a, u) && within(b, v)).then_some(end as i32)
}

/// The axes along which an edge of `cube` runs through `at`.
fn edges_through(cube: Cube, at: At) -> impl Iterator<Item = usize> {
    let end = move |d: usize| at[d] == cube[0][d] || at[d] == cube[1][d];
    AXES.into_iter().filter(move |&d| {
        let reached = cube[0][d] <= at[d] && at[d] <= cube[1][d];
        reached && across(d).into_iter().all(end)
    })
}

/// Whether `at` is a corner of a box, or where an edge of one meets an edge of
/// the other: an edge that passes there is cut in two.
fn cut(boxes: [Cube; 2], at: At) -> bool {
    let [first, second] = boxes.map(|cube| edges_through(cube, at).collect::<Vec<_>>());
    let meet = first.iter().any(|i| second.iter().any(|j| i != j));
    meet || [first, second].iter().any(|edges| edges.len() == 3)
}

/// The four cells round the unit segment that an edge begins with.
fn round([from, to]: [At; 2]) -> impl Iterator<Item = At> {
    let [a, b] = across(axis_of([from, to]));
    [[0, 0], [1, 0], [0, 1], [1, 1]]
        .into_iter()
        .map(move |[i, j]| step(step(from, a, -i), b, -j))
}

/// What `operation` of the two boxes must give.
///
/// A face of the result is a connected stretch of boundary squares on the same
/// faces of the boxes, so the outline of an overlap stays (ADR 506). A tool that
/// only stands on the target of a subtraction leaves no mark (ADR 505). An edge
/// runs between vertices along the lines where two faces meet, and a vertex is
/// where such lines meet or turn, or where an edge of a box is cut.
///
/// The cells are those between the ends of the two boxes, numbered in order on
/// each axis, so there are at most three across each box and the gap.
fn expected(operation: Operation, given: [Cube; 2]) -> Expected {
    let ends = AXES.map(|d| {
        let all: BTreeSet<i32> = given.iter().flatten().map(|corner| corner[d]).collect();
        all.into_iter().collect::<Vec<_>>()
    });
    let rank = |at: At| AXES.map(|d| ends[d].binary_search(&at[d]).unwrap() as i32);
    let boxes = given.map(|cube| cube.map(rank));
    let back = |at: At| AXES.map(|d| ends[d][at[d] as usize]);
    let long = |d: usize, from: i32| ends[d][from as usize + 1] - ends[d][from as usize];
    let filled: BTreeSet<At> = lattice()
        .filter(|&cell| {
            let [a, b] = boxes.map(|cube| inside(cube, cell));
            match operation {
                Operation::Union => a || b,
                Operation::Intersection => a && b,
                Operation::Subtraction => a && !b,
                _ => panic!("{operation:?} is not known"),
            }
        })
        .collect();
    if !lattice().all(|point| manifold_at(&filled, point)) {
        return Expected::NonManifold;
    }
    if holds_a_cavity(&filled) {
        return Expected::Void;
    }

    let mut squares: BTreeMap<Square, Label> = BTreeMap::new();
    for cell in lattice() {
        for d in AXES {
            let here = filled.contains(&cell);
            if here == filled.contains(&step(cell, d, -1)) {
                continue;
            }
            let [a, b] = across(d);
            let square = [d as i32, cell[d], cell[a], cell[b]];
            let [first, second] = boxes.map(|cube| on_face(cube, square).is_some());
            let second = second && !(operation == Operation::Subtraction && first);
            squares.insert(square, (here, first, second));
        }
    }
    let area = squares.keys().map(|&[d, _, u, v]| {
        let [a, b] = across(d as usize);
        long(a, u) * long(b, v)
    });
    let area = area.sum();

    let mut beside: BTreeMap<[At; 2], Vec<Square>> = BTreeMap::new();
    for &square in squares.keys() {
        for side in sides(square) {
            beside.entry(side).or_default().push(square);
        }
    }
    let same_face = |s: Square, t: Square| s[..2] == t[..2] && squares[&s] == squares[&t];
    let all = squares.keys().copied().collect();
    let faces = parts(&all, |square| {
        let near = sides(square)
            .into_iter()
            .flat_map(|side| beside[&side].clone());
        near.filter(|&other| same_face(square, other)).collect()
    });
    let seams: BTreeSet<[At; 2]> = beside
        .iter()
        .filter(|(_, at)| !same_face(at[0], at[1]))
        .map(|(&side, _)| side)
        .collect();

    let mut lines: BTreeMap<At, Vec<[At; 2]>> = BTreeMap::new();
    for &seam in &seams {
        for end in seam {
            lines.entry(end).or_default().push(seam);
        }
    }
    let vertices: BTreeSet<At> = lines
        .iter()
        .filter(|(at, out)| {
            out.len() != 2 || axis_of(out[0]) != axis_of(out[1]) || cut(boxes, **at)
        })
        .map(|(&at, _)| at)
        .collect();

    let mut edges = BTreeSet::new();
    for &vertex in &vertices {
        for &first in &lines[&vertex] {
            let (mut seam, mut at) = (first, vertex);
            loop {
                at = if seam[0] == at { seam[1] } else { seam[0] };
                if vertices.contains(&at) {
                    break;
                }
                seam = *lines[&at].iter().find(|&&next| next != seam).unwrap();
            }
            let mut edge = [vertex, at];
            edge.sort();
            edges.insert(edge.map(back));
        }
    }

    let sources: BTreeSet<Face> = faces
        .iter()
        .map(|face| {
            let rim: BTreeSet<[At; 2]> = face
                .iter()
                .flat_map(|&square| sides(square))
                .filter(|side| !beside[side].iter().all(|s| face.contains(s)))
                .collect();
            let loops = parts(&rim, |[a, b]| {
                let met = |side: &&[At; 2]| side.contains(&a) || side.contains(&b);
                rim.iter().filter(met).copied().collect()
            });
            let loops = loops.into_iter().map(|one| {
                let ends = one.into_iter().flatten();
                let kept = ends.filter(|end| vertices.contains(end));
                kept.map(back).collect()
            });
            let &square = face.first().unwrap();
            let (_, first, second) = squares[&square];
            let on = [first, second]
                .into_iter()
                .zip(boxes)
                .enumerate()
                .filter(|(_, (on, _))| *on)
                .map(|(i, (_, cube))| (i, square[0], on_face(cube, square).unwrap()))
                .collect();
            (loops.collect(), on)
        })
        .collect();
    let shape = Shape {
        vertices: vertices.iter().map(|&at| back(at)).collect(),
        edges,
        faces: sources.iter().map(|(loops, _)| loops.clone()).collect(),
    };
    assert_eq!(shape.faces.len(), faces.len(), "two faces with one outline");
    let volume = filled
        .iter()
        .map(|&cell| AXES.iter().map(|&d| long(d, cell[d])).product::<i32>());
    Expected::Body {
        volume: volume.sum(),
        area,
        shape,
        sources,
    }
}

// The kernel.

/// Where the boxes are: the origin and the axes of the lattice, and its unit.
#[derive(Clone, Copy)]
struct Placed {
    axis: [f64; 3],
    side: [f64; 3],
    origin: [f64; 3],
    unit: f64,
}

const UPRIGHT: Placed = Placed {
    axis: [0.0, 0.0, 1.0],
    side: [1.0, 0.0, 0.0],
    origin: [0.0; 3],
    unit: 1.0,
};

impl Placed {
    fn axes(&self) -> [Vector3; 3] {
        let at = frame(self.origin, self.axis, self.side, tolerance());
        [at.x_axis(), at.y_axis(), at.z_axis()]
    }

    fn boxed(&self, ids: &IdSource, [low, high]: Cube) -> Body {
        let axes = self.axes();
        let from = AXES.map(|d| {
            let along = |i: usize| f64::from(low[i]) * self.unit * axes[i].dot(unit_vector(d));
            self.origin[d] + along(0) + along(1) + along(2)
        });
        let size = AXES.map(|d| f64::from(high[d] - low[d]) * self.unit);
        let place = frame(from, self.axis, self.side, tolerance());
        let made = test_bodies::block(size, &place, tolerance()).unwrap();
        of_model(ids, &made.body)
    }

    /// The lattice point that `point` is on.
    fn lattice(&self, point: Point3) -> At {
        let [x, y, z] = self.origin;
        let from = point - Point3::new(x, y, z);
        self.axes().map(|axis| {
            let found = from.dot(axis) / self.unit;
            assert!((found - found.round()).abs() < 1e-6, "{found}");
            found.round() as i32
        })
    }

    /// The two ends of each edge.
    fn edges(&self, body: &Body) -> BTreeMap<StableId, [At; 2]> {
        let at = |vertex| self.lattice(body.vertices().get(vertex).unwrap().position());
        let half = |edge| body.halfedges().get(edge).unwrap();
        let edges = body.edges().iter().map(|(handle, edge)| {
            let one = half(edge.halfedge());
            let mut ends = [at(one.origin()), at(half(one.twin()).origin())];
            ends.sort();
            (body.edges().id(handle).unwrap(), ends)
        });
        edges.collect()
    }

    fn shape(&self, body: &Body) -> (Shape, BTreeMap<StableId, BTreeSet<BTreeSet<At>>>) {
        let at = |vertex| self.lattice(body.vertices().get(vertex).unwrap().position());
        let half = |edge| body.halfedges().get(edge).unwrap();
        let vertices: BTreeSet<At> = body.vertices().iter().map(|(v, _)| at(v)).collect();
        let edges: BTreeSet<[At; 2]> = self.edges(body).into_values().collect();
        let faces: BTreeMap<StableId, BTreeSet<BTreeSet<At>>> = body
            .faces()
            .iter()
            .map(|(handle, face)| {
                let loops = [face.outer_loop()].into_iter();
                let loops = loops.chain(face.inner_loops().iter().copied()).map(|ring| {
                    let LoopBoundary::HalfEdges(first) = body.loops().get(ring).unwrap().boundary()
                    else {
                        panic!("a loop with no edges");
                    };
                    let mut found = BTreeSet::from([at(half(first).origin())]);
                    let mut next = half(first).next();
                    while next != first {
                        found.insert(at(half(next).origin()));
                        next = half(next).next();
                    }
                    found
                });
                (body.faces().id(handle).unwrap(), loops.collect())
            })
            .collect();
        assert_eq!(
            vertices.len(),
            body.vertices().len(),
            "two vertices in one place"
        );
        assert_eq!(edges.len(), body.edges().len(), "two edges in one place");
        let shape = Shape {
            vertices,
            edges,
            faces: faces.values().cloned().collect(),
        };
        assert_eq!(
            shape.faces.len(),
            body.faces().len(),
            "two faces in one place"
        );
        (shape, faces)
    }

    /// The face of an operand that each face of it is: its box, the axis it
    /// faces along, and whether it is the upper one.
    fn names(
        &self,
        operands: [&Body; 2],
        boxes: [Cube; 2],
    ) -> BTreeMap<StableId, (usize, i32, i32)> {
        let mut names = BTreeMap::new();
        for (i, body) in operands.into_iter().enumerate() {
            for (id, loops) in self.shape(body).1 {
                let ring = loops.first().unwrap();
                let level = |d: &usize| ring.iter().all(|at| at[*d] == ring.first().unwrap()[*d]);
                let d = AXES.into_iter().find(level).unwrap();
                let end = i32::from(ring.first().unwrap()[d] == boxes[i][1][d]);
                names.insert(id, (i, d as i32, end));
            }
        }
        names
    }

    /// Makes the call and holds what comes back against the cells.
    fn check(&self, operation: Operation, boxes: [Cube; 2], [first, second]: [Body; 2]) -> Outcome {
        let want = expected(operation, boxes);
        let what = format!("{operation:?} {boxes:?}");
        let before = [&first, &second].map(Inventory::of);
        // Only a call that is to be refused needs its operands saved, and only
        // one that is to give a body needs the faces of its operands named.
        let (kept, names) = match want {
            Expected::Body { .. } => (None, Some(self.names([&first, &second], boxes))),
            _ => (Some([&first, &second].map(saved)), None),
        };
        let edges = [&first, &second].map(|body| self.edges(body));
        let options = BooleanOptions::default().with_tolerance(tolerance());
        match (boolean(first, second, operation, options), want) {
            (
                Ok(result),
                Expected::Body {
                    volume,
                    area,
                    shape,
                    sources,
                },
            ) => {
                let (found, faces) = self.shape(result.body());
                assert_eq!(found, shape, "{what}");
                self.check_body(result.body(), volume, area, &what);
                result
                    .report()
                    .check(&before, &Inventory::of(result.body()), 0)
                    .unwrap_or_else(|error| panic!("{what}: {error:?}"));
                let found = sources_of(&result, faces, &names.unwrap());
                assert_eq!(found, sources, "{what}");
                self.assert_edge_sources(&result, (operation, boxes), &edges, &what);
                if volume == 0 {
                    Outcome::Empty
                } else {
                    Outcome::Body
                }
            }
            (Err(error), Expected::NonManifold) => {
                let fault = error.fault();
                let right = matches!(fault, BooleanFault::NonManifoldResult { .. });
                assert!(right, "{what}: {fault:?}");
                assert_operands(error, kept, &what);
                Outcome::NonManifold
            }
            (Err(error), Expected::Void) => {
                let fault = error.fault();
                assert!(
                    matches!(fault, BooleanFault::VoidResult { .. }),
                    "{what}: {fault:?}"
                );
                assert_operands(error, kept, &what);
                Outcome::Void
            }
            (found, want) => panic!("{what}: {found:?}, not {want:?}"),
        }
    }

    /// An edge of the result that runs along edges of the operands is reported
    /// as them, and one that runs along none as made. The tool of a subtraction
    /// is not among them where it only touches the target, which is where no
    /// cell round the edge is in both boxes.
    fn assert_edge_sources(
        &self,
        result: &BooleanResult,
        (operation, boxes): (Operation, [Cube; 2]),
        operands: &[BTreeMap<StableId, [At; 2]>; 2],
        what: &str,
    ) {
        let entries: BTreeMap<_, _> = result.report().entries().collect();
        for (id, [from, to]) in self.edges(result.body()) {
            let holds =
                |[low, high]: [At; 2]| AXES.iter().all(|&d| low[d] <= from[d] && to[d] <= high[d]);
            let both = |cell| boxes.into_iter().all(|cube| inside(cube, cell));
            let only_touched = operation == Operation::Subtraction && !round([from, to]).any(both);
            let along: BTreeSet<StableId> = operands
                .iter()
                .take(if only_touched { 1 } else { 2 })
                .flatten()
                .filter(|&(_, &ends)| holds(ends))
                .map(|(&edge, _)| edge)
                .collect();
            let named: BTreeSet<StableId> = match entries.get(&EntityRef::edge(id)) {
                Some(Entry::Piece(one)) => BTreeSet::from([one.id]),
                Some(Entry::Merged(all)) => all.iter().map(|one| one.id).collect(),
                Some(Entry::Kept) => BTreeSet::from([id]),
                Some(Entry::Made { .. }) => BTreeSet::new(),
                other => panic!("an edge that is {other:?}"),
            };
            assert_eq!(named, along, "{what}: {from:?} {to:?}");
        }
    }

    fn check_body(&self, body: &Body, volume: i32, area: i32, what: &str) {
        body.validate(tolerance()).unwrap();
        body.validate_geometry(tolerance()).unwrap();
        if volume == 0 {
            assert_eq!(body.shells().len(), 0, "{what}");
            return;
        }
        // The error a measure is held to is in the unit measured, so it grows
        // with the boxes: far under what is asserted below.
        let options = MeasureOptions::default().with_error(1e-9 * self.unit.powi(3));
        let found = [
            body.volume(&options).unwrap().value() / self.unit.powi(3),
            body.area(&options).unwrap().value() / self.unit.powi(2),
        ];
        let want = [f64::from(volume), f64::from(area)];
        for (found, want) in found.into_iter().zip(want) {
            assert!((found - want).abs() < 1e-6, "{what}: {found}, not {want}");
        }
    }
}

/// Each face of the result with the operand faces the report names for it.
fn sources_of(
    result: &BooleanResult,
    faces: BTreeMap<StableId, BTreeSet<BTreeSet<At>>>,
    names: &BTreeMap<StableId, (usize, i32, i32)>,
) -> BTreeSet<Face> {
    let entries: BTreeMap<_, _> = result.report().entries().collect();
    faces
        .into_iter()
        .map(|(id, loops)| {
            let from = match entries.get(&EntityRef::face(id)) {
                Some(Entry::Piece(one)) => BTreeSet::from([one.id]),
                Some(Entry::Merged(all)) => all.iter().map(|one| one.id).collect(),
                Some(Entry::Kept) => BTreeSet::from([id]),
                other => panic!("a face that is {other:?}"),
            };
            (loops, from.iter().map(|id| names[id]).collect())
        })
        .collect()
}

fn unit_vector(d: usize) -> Vector3 {
    let [x, y, z] = AXES.map(|i| f64::from(u8::from(i == d)));
    Vector3::new(x, y, z)
}

fn assert_operands(error: BooleanError, kept: Option<[serde_json::Value; 2]>, what: &str) {
    let (first, second) = error.into_operands();
    assert_eq!(Some([saved(&first), saved(&second)]), kept, "{what}");
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Outcome {
    Body,
    Empty,
    NonManifold,
    Void,
}

// The relations.

/// Which of the 13 relations to the stretch from 2 to 5 an interval is in.
fn relation([low, high]: [i32; 2]) -> [std::cmp::Ordering; 4] {
    [low.cmp(&2), low.cmp(&5), high.cmp(&2), high.cmp(&5)]
}

fn second_box(index: usize) -> Cube {
    let each = [index / 169, index / 13 % 13, index % 13].map(|i| RELATIONS[i]);
    [each.map(|[low, _]| low), each.map(|[_, high]| high)]
}

/// Every relation of the two boxes: all three operations, both orders.
#[test]
fn every_relation_of_two_boxes_gives_what_its_cells_give() {
    let mine = |part: usize, of: usize| {
        let mut run = BTreeSet::new();
        let mut outcomes: BTreeMap<Outcome, usize> = BTreeMap::new();
        for index in (part..2197).step_by(of) {
            let other = second_box(index);
            run.insert(AXES.map(|d| relation([other[0][d], other[1][d]])));
            let ids = IdSource::new();
            let [a, b] = [CUBE, other].map(|cube| UPRIGHT.boxed(&ids, cube));
            for operation in OPERATIONS {
                for (boxes, pair) in [([CUBE, other], [&a, &b]), ([other, CUBE], [&b, &a])] {
                    let outcome = UPRIGHT.check(operation, boxes, pair.map(Body::duplicate));
                    *outcomes.entry(outcome).or_default() += 1;
                }
            }
        }
        (run, outcomes)
    };
    let count = std::thread::available_parallelism().map_or(1, |n| n.get().min(8));
    let mut run = BTreeSet::new();
    let mut outcomes: BTreeMap<Outcome, usize> = BTreeMap::new();
    std::thread::scope(|scope| {
        let threads: Vec<_> = (0..count)
            .map(|part| scope.spawn(move || mine(part, count)))
            .collect();
        for thread in threads {
            let (some, found) = thread.join().unwrap();
            run.extend(some);
            for (outcome, count) in found {
                *outcomes.entry(outcome).or_default() += count;
            }
        }
    });

    // Every interval over 0 to 7 is in one of the 13, so three of them are all.
    let all: BTreeSet<_> = (0..8)
        .flat_map(|low| (low + 1..8).map(move |high| relation([low, high])))
        .collect();
    assert_eq!(all.len(), 13);
    assert_eq!(run.len(), 13 * 13 * 13);
    // A union is refused where the boxes share only a corner (8 relations) or a
    // stretch of an edge line (108), and a subtraction where the tool is wholly
    // inside the target.
    let count = |outcome| outcomes.get(&outcome).copied().unwrap_or(0);
    assert_eq!(count(Outcome::NonManifold), 2 * (8 + 108));
    assert_eq!(count(Outcome::Void), 2);
    // Both orders of an intersection are empty unless the boxes overlap on every
    // axis, as 9 of the 13 relations do. A subtraction is empty where the tool
    // covers the target, as 4 relations do on an axis, whichever box is which.
    let empty = 2 * (13 * 13 * 13 - 9 * 9 * 9) + 2 * 4 * 4 * 4;
    assert_eq!(count(Outcome::Empty), empty);
    assert_eq!(outcomes.values().sum::<usize>(), 6 * 2197);
}

/// A body and a copy of it with new IDs: their union is the body, and the one
/// less the other is nothing.
#[test]
fn a_box_with_its_copy_is_joined_to_itself_and_subtracted_to_nothing() {
    for index in 0..13 {
        let cube = second_box(index * (169 + 13 + 1));
        let boxes = [cube, cube];
        for operation in OPERATIONS {
            let ids = IdSource::new();
            let body = UPRIGHT.boxed(&ids, cube);
            let copy = of_model(&ids, &body);
            let used = [&body, &copy].map(Inventory::of);
            if operation == Operation::Union {
                let options = BooleanOptions::default();
                let result = boolean(body.duplicate(), copy.duplicate(), operation, options);
                let result = result.unwrap().into_body();
                assert_eq!(UPRIGHT.shape(&result).0, UPRIGHT.shape(&body).0);
                for entity in Inventory::of(&result).iter() {
                    assert!(used.iter().all(|one| !one.contains(entity)), "{entity:?}");
                }
            }
            let outcome = UPRIGHT.check(operation, boxes, [body, copy]);
            let empty = operation == Operation::Subtraction;
            assert_eq!(outcome == Outcome::Empty, empty, "{cube:?} {operation:?}");
        }
    }
}

/// Whole sets of 2197 take too long, so every 37th relation is run turned, and
/// in small and large units. The step shares no factor with 13, so each of the
/// 13 comes up on each axis.
#[test]
fn turned_boxes_in_other_units_give_what_their_cells_give() {
    // The smallest unit is far enough over the tolerance for no gap to be near.
    for unit in [0.125, 1.0, 1000.0] {
        let placed = Placed {
            axis: [1.0, 2.0, 2.0],
            side: [2.0, 1.0, -2.0],
            origin: [3.0, -5.0, 7.0].map(|x| x * unit),
            unit,
        };
        for index in (0..2197).step_by(37) {
            let other = second_box(index);
            let ids = IdSource::new();
            let [a, b] = [CUBE, other].map(|cube| placed.boxed(&ids, cube));
            for operation in OPERATIONS {
                for (boxes, pair) in [([CUBE, other], [&a, &b]), ([other, CUBE], [&b, &a])] {
                    placed.check(operation, boxes, pair.map(Body::duplicate));
                }
            }
        }
    }
}

const OPERATIONS: [Operation; 3] = [
    Operation::Union,
    Operation::Intersection,
    Operation::Subtraction,
];
