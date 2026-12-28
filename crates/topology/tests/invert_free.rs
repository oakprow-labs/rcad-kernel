//! Behavioural tests for `Body::invert` (task S1, part 2) on bodies with open
//! boundaries: halfedge tables written by hand, loaded with `from_record`.
//! The `Table` helper and the tables are copies of B2's
//! (`tests/free_halfedges.rs`): moving them to a shared module would edit that
//! file (docs/adr/0220-invert-test-keeps-own-table-helper.md; revisit when B3's `tests/support` lands).
//!
//! The expected links were worked out twice, by the rule `origin' = origin
//! of twin, next' = prev, prev' = next` and by reversing each cycle list, and
//! the two agree; the constants below are the result. Conventions as B2's:
//! an edge is numbered by and owned by its lower halfedge; a vertex's outgoing
//! halfedge is its first halfedge by index. The free-cycle counts are counted
//! by hand: square 1, annulus 2, tube 2, open box 1, closed box 0,
//! punctured torus 1; cycle lengths: square 4, annulus 2 and 2, tube 1 and 1,
//! open box 4, closed box none, punctured torus 4. Free halfedges per vertex
//! are at most 1 (the pinch rule).
//!
//! Written before the implementation, against a stub.

use geometry::{Point2, Point3, Vector2, Vector3};
use numeric::Tolerance;
use rcad_topology::{
    Body, BodyKind, BodyRecord, BoundaryRecord, EdgeRecord, FaceRecord, HalfEdgeRecord, IdSource,
    LoopRecord, ShellRecord, StableId, VertexRecord,
};
use records::{Curve2Record, CurveRecord, FrameRecord, RangeRecord, SurfaceRecord};

fn tolerance() -> Tolerance {
    Tolerance::default()
}

// IDs, by kind and index.
fn id(n: u64) -> StableId {
    StableId::new(n).unwrap()
}
fn v(i: usize) -> StableId {
    id(100 + i as u64)
}
fn h(i: usize) -> StableId {
    id(200 + i as u64)
}
fn e(i: usize) -> StableId {
    id(300 + i as u64)
}
fn l(i: usize) -> StableId {
    id(400 + i as u64)
}
fn f(i: usize) -> StableId {
    id(500 + i as u64)
}
fn s(i: usize) -> StableId {
    id(600 + i as u64)
}

/// A body written down halfedge by halfedge. Its geometry is the same
/// placeholder everywhere, because `validate_structure` does not look at it.
#[derive(Clone)]
struct Table {
    /// The vertex each halfedge starts at.
    origins: Vec<usize>,
    /// The other side of each halfedge's edge.
    twins: Vec<usize>,
    /// The outer loop of face `i`, as halfedges in `next` order.
    loops: Vec<Vec<usize>>,
    /// Cycles of free halfedges, in `next` order.
    free: Vec<Vec<usize>>,
    /// The faces of each shell.
    shells: Vec<Vec<usize>>,
    /// How many vertices there are.
    vertices: usize,
}

impl Table {
    fn new(
        vertices: usize,
        origins: &[usize],
        twins: &[usize],
        loops: &[&[usize]],
        free: &[&[usize]],
        shells: &[&[usize]],
    ) -> Self {
        let own = |lists: &[&[usize]]| lists.iter().map(|c| c.to_vec()).collect();
        Table {
            origins: origins.to_vec(),
            twins: twins.to_vec(),
            loops: own(loops),
            free: own(free),
            shells: own(shells),
            vertices,
        }
    }

    fn record(&self) -> BodyRecord {
        let count = self.origins.len();
        let (mut next, mut prev) = (vec![0; count], vec![0; count]);
        let mut loop_of = vec![None; count];
        for (i, cycle) in self.loops.iter().chain(&self.free).enumerate() {
            for (k, &he) in cycle.iter().enumerate() {
                next[he] = cycle[(k + 1) % cycle.len()];
                prev[he] = cycle[(k + cycle.len() - 1) % cycle.len()];
                loop_of[he] = (i < self.loops.len()).then_some(i);
            }
        }
        // The edge of a twin pair is numbered by its lower halfedge.
        let edge_of = |he: usize| he.min(self.twins[he]);
        let pcurve = Curve2Record::Line2 {
            origin: Point2::new(0.0, 0.0),
            velocity: Vector2::new(1.0, 0.0),
            domain: RangeRecord {
                start: 0.0,
                end: 1.0,
            },
        };
        let side = RangeRecord {
            start: -10.0,
            end: 10.0,
        };
        let mut record = BodyRecord {
            last_id: None,
            kind: BodyKind::Solid,
            vertices: (0..self.vertices)
                .map(|i| VertexRecord {
                    id: v(i),
                    position: Point3::new(i as f64, 0.0, 0.0),
                    outgoing: self.origins.iter().position(|&o| o == i).map(h),
                    tolerance: None,
                })
                .collect(),
            halfedges: (0..count)
                .map(|i| HalfEdgeRecord {
                    id: h(i),
                    origin: v(self.origins[i]),
                    twin: h(self.twins[i]),
                    next: h(next[i]),
                    prev: h(prev[i]),
                    edge: e(edge_of(i)),
                    parent_loop: loop_of[i].map(l),
                    pcurve: loop_of[i].map(|_| pcurve.clone()),
                    collapsed_side: None,
                })
                .collect(),
            edges: (0..count)
                .filter(|&i| edge_of(i) == i)
                .map(|i| EdgeRecord {
                    id: e(i),
                    halfedge: h(i),
                    curve: CurveRecord::Line {
                        origin: Point3::new(0.0, 0.0, 0.0),
                        direction: Vector3::new(1.0, 0.0, 0.0),
                        domain: RangeRecord {
                            start: 0.0,
                            end: 1.0,
                        },
                    },
                    tolerance: None,
                })
                .collect(),
            loops: self
                .loops
                .iter()
                .enumerate()
                .map(|(i, cycle)| LoopRecord {
                    id: l(i),
                    face: f(i),
                    boundary: BoundaryRecord::HalfEdges(h(cycle[0])),
                })
                .collect(),
            faces: self
                .shells
                .iter()
                .enumerate()
                .flat_map(|(shell, faces)| faces.iter().map(move |&i| (shell, i)))
                .map(|(shell, i)| FaceRecord {
                    id: f(i),
                    shell: s(shell),
                    outer: l(i),
                    inner: Vec::new(),
                    surface: SurfaceRecord::Plane {
                        frame: FrameRecord {
                            origin: Point3::new(0.0, 0.0, 0.0),
                            z_axis: Vector3::new(0.0, 0.0, 1.0),
                            x_axis: Vector3::new(1.0, 0.0, 0.0),
                        },
                        u_domain: side,
                        v_domain: side,
                    },
                    same_sense: true,
                })
                .collect(),
            shells: self
                .shells
                .iter()
                .enumerate()
                .map(|(i, faces)| ShellRecord {
                    id: s(i),
                    faces: faces.iter().map(|&k| f(k)).collect(),
                })
                .collect(),
            parents: Vec::new(),
        };
        record.faces.sort_by_key(|face| face.id);
        // Shell IDs are the highest.
        record.last_id = Some(s(self.shells.len() - 1));
        record
    }
}

/// Four vertices, one face, four free halfedges: `B = 1`.
fn square() -> Table {
    Table::new(
        4,
        &[0, 1, 2, 3, 1, 2, 3, 0],
        &[4, 5, 6, 7, 0, 1, 2, 3],
        &[&[0, 1, 2, 3]],
        &[&[4, 7, 6, 5]],
        &[&[0]],
    )
}

/// Two faces round an inner and an outer circle, each cut in two: `B = 2`.
fn annulus() -> Table {
    Table::new(
        4,
        &[2, 0, 1, 3, 3, 1, 0, 2, 1, 0, 2, 3],
        &[6, 8, 4, 10, 2, 9, 0, 11, 1, 5, 3, 7],
        &[&[0, 1, 2, 3], &[4, 5, 6, 7]],
        &[&[8, 9], &[10, 11]],
        &[&[0, 1]],
    )
}

/// A cylinder's side face with its seam, open at both ends: `B = 2`.
fn tube() -> Table {
    Table::new(
        2,
        &[0, 0, 1, 1, 0, 1],
        &[4, 3, 5, 1, 0, 2],
        &[&[0, 1, 2, 3]],
        &[&[4], &[5]],
        &[&[0]],
    )
}

/// A box: bottom 0 to 3, top 4 to 7 above them; faces bottom, front, right,
/// back, left, and a top that is there or not.
fn cube(with_top: bool) -> Table {
    let origins = [
        0, 3, 2, 1, 0, 1, 5, 4, 1, 2, 6, 5, 2, 3, 7, 6, 3, 0, 4, 7, 4, 5, 6, 7,
    ];
    let twins = [
        16, 12, 8, 4, 3, 11, 20, 17, 2, 15, 21, 5, 1, 19, 22, 9, 0, 7, 23, 13, 6, 10, 14, 18,
    ];
    let sides: [&[usize]; 5] = [
        &[0, 1, 2, 3],
        &[4, 5, 6, 7],
        &[8, 9, 10, 11],
        &[12, 13, 14, 15],
        &[16, 17, 18, 19],
    ];
    let top: &[usize] = &[20, 21, 22, 23];
    if with_top {
        let mut loops = sides.to_vec();
        loops.push(top);
        Table::new(8, &origins, &twins, &loops, &[], &[&[0, 1, 2, 3, 4, 5]])
    } else {
        Table::new(8, &origins, &twins, &sides, &[top], &[&[0, 1, 2, 3, 4]])
    }
}

/// A torus with a disc cut out: an octagon whose sides 0 and 4 are one edge
/// and 2 and 6 another, which leaves one opening along the other four.
fn punctured_torus() -> Table {
    Table::new(
        4,
        &[0, 1, 2, 3, 1, 0, 3, 2, 2, 1, 3, 0],
        &[4, 8, 6, 9, 0, 10, 2, 11, 1, 3, 5, 7],
        &[&[0, 1, 2, 3, 4, 5, 6, 7]],
        &[&[8, 9, 10, 11]],
        &[&[0]],
    )
}

// Worked out by both rules above. For each table: the origin, `next`
// and `prev` of every halfedge after inversion; the halfedge of each edge, in
// the order of the edges' lower halfedge; the outgoing halfedge of each vertex.
const SQUARE_ORIGINS: [usize; 8] = [1, 2, 3, 0, 0, 1, 2, 3];
const SQUARE_NEXT: [usize; 8] = [3, 0, 1, 2, 5, 6, 7, 4];
const SQUARE_PREV: [usize; 8] = [1, 2, 3, 0, 7, 4, 5, 6];
const SQUARE_EDGE_HALFEDGE: [usize; 4] = [4, 5, 6, 7];
const SQUARE_OUTGOING: [usize; 4] = [4, 5, 6, 7];
const ANNULUS_ORIGINS: [usize; 12] = [0, 1, 3, 2, 1, 0, 2, 3, 0, 1, 3, 2];
const ANNULUS_NEXT: [usize; 12] = [3, 0, 1, 2, 7, 4, 5, 6, 9, 8, 11, 10];
const ANNULUS_PREV: [usize; 12] = [1, 2, 3, 0, 5, 6, 7, 4, 9, 8, 11, 10];
const ANNULUS_EDGE_HALFEDGE: [usize; 6] = [6, 8, 4, 10, 9, 11];
const ANNULUS_OUTGOING: [usize; 4] = [8, 4, 6, 10];
const TUBE_ORIGINS: [usize; 6] = [0, 1, 1, 0, 0, 1];
const TUBE_NEXT: [usize; 6] = [3, 0, 1, 2, 4, 5];
const TUBE_PREV: [usize; 6] = [1, 2, 3, 0, 4, 5];
const TUBE_EDGE_HALFEDGE: [usize; 3] = [4, 3, 5];
const TUBE_OUTGOING: [usize; 2] = [4, 5];
const OPEN_BOX_ORIGINS: [usize; 24] = [
    3, 2, 1, 0, 1, 5, 4, 0, 2, 6, 5, 1, 3, 7, 6, 2, 0, 4, 7, 3, 5, 6, 7, 4,
];
const OPEN_BOX_NEXT: [usize; 24] = [
    3, 0, 1, 2, 7, 4, 5, 6, 11, 8, 9, 10, 15, 12, 13, 14, 19, 16, 17, 18, 23, 20, 21, 22,
];
const OPEN_BOX_PREV: [usize; 24] = [
    1, 2, 3, 0, 5, 6, 7, 4, 9, 10, 11, 8, 13, 14, 15, 12, 17, 18, 19, 16, 21, 22, 23, 20,
];
const OPEN_BOX_EDGE_HALFEDGE: [usize; 12] = [16, 12, 8, 4, 11, 20, 17, 15, 21, 19, 22, 23];
const OPEN_BOX_OUTGOING: [usize; 8] = [16, 4, 8, 12, 17, 20, 21, 22];
const CLOSED_BOX_ORIGINS: [usize; 24] = [
    3, 2, 1, 0, 1, 5, 4, 0, 2, 6, 5, 1, 3, 7, 6, 2, 0, 4, 7, 3, 5, 6, 7, 4,
];
const CLOSED_BOX_NEXT: [usize; 24] = [
    3, 0, 1, 2, 7, 4, 5, 6, 11, 8, 9, 10, 15, 12, 13, 14, 19, 16, 17, 18, 23, 20, 21, 22,
];
const CLOSED_BOX_PREV: [usize; 24] = [
    1, 2, 3, 0, 5, 6, 7, 4, 9, 10, 11, 8, 13, 14, 15, 12, 17, 18, 19, 16, 21, 22, 23, 20,
];
const CLOSED_BOX_EDGE_HALFEDGE: [usize; 12] = [16, 12, 8, 4, 11, 20, 17, 15, 21, 19, 22, 23];
const CLOSED_BOX_OUTGOING: [usize; 8] = [16, 4, 8, 12, 17, 20, 21, 22];
const PUNCTURED_TORUS_ORIGINS: [usize; 12] = [1, 2, 3, 1, 0, 3, 2, 0, 1, 3, 0, 2];
const PUNCTURED_TORUS_NEXT: [usize; 12] = [7, 0, 1, 2, 3, 4, 5, 6, 11, 8, 9, 10];
const PUNCTURED_TORUS_PREV: [usize; 12] = [1, 2, 3, 4, 5, 6, 7, 0, 9, 10, 11, 8];
const PUNCTURED_TORUS_EDGE_HALFEDGE: [usize; 6] = [4, 8, 6, 9, 10, 11];
const PUNCTURED_TORUS_OUTGOING: [usize; 4] = [4, 8, 6, 9];

struct Case {
    name: &'static str,
    table: Table,
    origins: &'static [usize],
    next: &'static [usize],
    prev: &'static [usize],
    along: &'static [usize],
    outgoing: &'static [usize],
    /// Lengths of the free cycles, counted by hand, sorted: their number is
    /// the `B` of each table.
    cycles: &'static [usize],
}

fn cases() -> Vec<Case> {
    vec![
        Case {
            name: "square",
            table: square(),
            origins: &SQUARE_ORIGINS,
            next: &SQUARE_NEXT,
            prev: &SQUARE_PREV,
            along: &SQUARE_EDGE_HALFEDGE,
            outgoing: &SQUARE_OUTGOING,
            cycles: &[4],
        },
        Case {
            name: "annulus",
            table: annulus(),
            origins: &ANNULUS_ORIGINS,
            next: &ANNULUS_NEXT,
            prev: &ANNULUS_PREV,
            along: &ANNULUS_EDGE_HALFEDGE,
            outgoing: &ANNULUS_OUTGOING,
            cycles: &[2, 2],
        },
        Case {
            name: "tube",
            table: tube(),
            origins: &TUBE_ORIGINS,
            next: &TUBE_NEXT,
            prev: &TUBE_PREV,
            along: &TUBE_EDGE_HALFEDGE,
            outgoing: &TUBE_OUTGOING,
            cycles: &[1, 1],
        },
        Case {
            name: "open box",
            table: cube(false),
            origins: &OPEN_BOX_ORIGINS,
            next: &OPEN_BOX_NEXT,
            prev: &OPEN_BOX_PREV,
            along: &OPEN_BOX_EDGE_HALFEDGE,
            outgoing: &OPEN_BOX_OUTGOING,
            cycles: &[4],
        },
        Case {
            name: "closed box",
            table: cube(true),
            origins: &CLOSED_BOX_ORIGINS,
            next: &CLOSED_BOX_NEXT,
            prev: &CLOSED_BOX_PREV,
            along: &CLOSED_BOX_EDGE_HALFEDGE,
            outgoing: &CLOSED_BOX_OUTGOING,
            cycles: &[],
        },
        Case {
            name: "punctured torus",
            table: punctured_torus(),
            origins: &PUNCTURED_TORUS_ORIGINS,
            next: &PUNCTURED_TORUS_NEXT,
            prev: &PUNCTURED_TORUS_PREV,
            along: &PUNCTURED_TORUS_EDGE_HALFEDGE,
            outgoing: &PUNCTURED_TORUS_OUTGOING,
            cycles: &[4],
        },
    ]
}

/// The tables index records by position, so every list must be in ID order
/// first: halfedge `i` has ID `h(i)`, vertex `i` has `v(i)`, and edges are in
/// the order of their lower halfedge.
fn assert_in_id_order(record: &BodyRecord, name: &str) {
    for (i, vertex) in record.vertices.iter().enumerate() {
        assert_eq!(vertex.id, v(i), "{name}: vertex {i} out of order");
    }
    for (i, halfedge) in record.halfedges.iter().enumerate() {
        assert_eq!(halfedge.id, h(i), "{name}: halfedge {i} out of order");
    }
    let lowers: Vec<usize> = (0..record.halfedges.len())
        .filter(|&i| record.halfedges[i].edge == e(i))
        .collect();
    assert_eq!(lowers.len(), record.edges.len(), "{name}: edges");
    for (edge, &lower) in record.edges.iter().zip(&lowers) {
        assert_eq!(edge.id, e(lower), "{name}: edge {lower} out of order");
    }
}

fn load(record: &BodyRecord) -> Body {
    Body::from_record(record, IdSource::new(), tolerance()).unwrap()
}

#[test]
fn the_inverse_of_each_table_is_the_one_worked_out() {
    for case in cases() {
        let name = case.name;
        let input = case.table.record();
        assert_in_id_order(&input, name);
        let mut body = load(&input);
        assert_eq!(
            body.validate_structure(tolerance()),
            Ok(()),
            "{name} before"
        );
        body.invert().unwrap();
        assert_eq!(body.validate_structure(tolerance()), Ok(()), "{name} after");
        let now = body.record().unwrap();
        assert_in_id_order(&now, name);

        for (i, (before, after)) in input.halfedges.iter().zip(&now.halfedges).enumerate() {
            assert_eq!(after.id, h(i), "{name}");
            assert_eq!(after.origin, v(case.origins[i]), "{name} origin of {i}");
            assert_eq!(after.next, h(case.next[i]), "{name} next of {i}");
            assert_eq!(after.prev, h(case.prev[i]), "{name} prev of {i}");
            assert_eq!(after.twin, before.twin, "{name} twin of {i}");
            assert_eq!(after.edge, before.edge, "{name} edge of {i}");
            assert_eq!(after.parent_loop, before.parent_loop, "{name} loop of {i}");
            assert_eq!(after.pcurve, before.pcurve, "{name} pcurve of {i}");
        }
        assert_eq!(now.edges.len(), case.along.len(), "{name}");
        for (k, (before, after)) in input.edges.iter().zip(&now.edges).enumerate() {
            assert_eq!(after.id, before.id, "{name}");
            assert_eq!(after.halfedge, h(case.along[k]), "{name} edge {k}");
            assert_eq!(after.curve, before.curve, "{name} curve {k}");
        }
        assert_eq!(now.vertices.len(), case.outgoing.len(), "{name}");
        for (k, (before, after)) in input.vertices.iter().zip(&now.vertices).enumerate() {
            assert_eq!(after.position, before.position, "{name}");
            assert_eq!(
                after.outgoing,
                Some(h(case.outgoing[k])),
                "{name} vertex {k}"
            );
        }
        assert_eq!(now.loops, input.loops, "{name} loops");
        assert_eq!(now.shells, input.shells, "{name} shells");
        for (before, after) in input.faces.iter().zip(&now.faces) {
            assert!(before.same_sense && !after.same_sense, "{name}");
            assert_eq!(after.outer, before.outer, "{name}");
            assert_eq!(after.inner, before.inner, "{name}");
            assert_eq!(after.surface, before.surface, "{name}");
        }
    }
}

#[test]
fn inverting_an_open_body_twice_gives_back_the_input() {
    for case in cases() {
        let input = case.table.record();
        let mut body = load(&input);
        body.invert().unwrap();
        assert_ne!(body.record().unwrap(), input, "{}", case.name);
        body.invert().unwrap();
        assert_eq!(body.record().unwrap(), input, "{}", case.name);
    }
}

// Inverted n times, n = 0 to 4: the input for even n, the once-inverted body
// for odd n, and `validate_structure` holds at every step.
#[test]
fn the_nth_power_is_the_table_or_its_inverse() {
    for case in cases() {
        let name = case.name;
        let input = case.table.record();
        let mut body = load(&input);
        body.invert().unwrap();
        let inverted = body.record().unwrap();
        assert_ne!(inverted, input, "{name}");
        let mut body = load(&input);
        for n in 0..=4 {
            let expected = if n % 2 == 0 { &input } else { &inverted };
            assert_eq!(&body.record().unwrap(), expected, "{name}, n = {n}");
            assert_eq!(body.validate_structure(tolerance()), Ok(()), "{name} {n}");
            body.invert().unwrap();
        }
    }
}

/// Free halfedges starting at each vertex, in vertex order.
fn free_starts(body: &Body) -> Vec<usize> {
    body.vertices()
        .iter()
        .map(|(vertex, _)| {
            body.halfedges()
                .iter()
                .filter(|(_, he)| he.parent_loop().is_none() && he.origin() == vertex)
                .count()
        })
        .collect()
}

/// The length of each cycle of free halfedges, walking `next`, sorted. Its
/// length is the number of cycles, the `B` of the count.
fn free_cycles(body: &Body) -> Vec<usize> {
    let mut seen = std::collections::HashSet::new();
    let mut lengths = Vec::new();
    for (start, he) in body.halfedges().iter() {
        if he.parent_loop().is_some() || !seen.insert(start) {
            continue;
        }
        let mut length = 1;
        let mut at = he.next();
        while at != start {
            assert!(seen.insert(at), "a free cycle that does not close");
            length += 1;
            at = body.halfedges().get(at).unwrap().next();
        }
        lengths.push(length);
    }
    lengths.sort_unstable();
    lengths
}

// The opening stays an opening: the same halfedges are free, there are as many
// cycles (the `B` of the count), and the number of free halfedges starting at
// each vertex is the same as before, at most one. The smallest cycle
// is one halfedge (the tube) and every other case has more.
#[test]
fn the_opening_is_the_same_opening() {
    for case in cases() {
        let name = case.name;
        let mut body = load(&case.table.record());
        let free_before: Vec<bool> = body
            .halfedges()
            .iter()
            .map(|(_, he)| he.parent_loop().is_none())
            .collect();
        let starts_before = free_starts(&body);
        let cycles_before = free_cycles(&body);
        assert_eq!(cycles_before, case.cycles, "{name} before");
        assert!(starts_before.iter().all(|&n| n <= 1), "{name}");

        body.invert().unwrap();

        let free_after: Vec<bool> = body
            .halfedges()
            .iter()
            .map(|(_, he)| he.parent_loop().is_none())
            .collect();
        assert_eq!(free_after, free_before, "{name}");
        // The same number of cycles, of the same lengths. The tube's two
        // openings are one halfedge each (4 and 5, each its own `next` and
        // `prev`): the smallest cycle there is, where exchanging `next` and
        // `prev` must change nothing and the new origin is the old one.
        assert_eq!(free_cycles(&body), cycles_before, "{name} after");
        if name == "tube" {
            assert_eq!(cycles_before, [1, 1], "tube before");
            let now = body.record().unwrap();
            for one in [4, 5] {
                let he = &now.halfedges[one];
                assert_eq!(he.id, h(one), "tube {one}");
                assert_eq!((he.next, he.prev), (h(one), h(one)), "tube {one}");
            }
        }
        // A cycle leaves a vertex as often as it enters it, so the count at
        // each vertex stays, though it is now other halfedges that start there.
        assert_eq!(free_starts(&body), starts_before, "{name}");
        for (_, he) in body.halfedges().iter() {
            if he.parent_loop().is_none() {
                let twin = body.halfedges().get(he.twin()).unwrap();
                assert!(twin.parent_loop().is_some(), "{name}: a wire");
                assert!(he.pcurve().is_none(), "{name}");
            }
        }
    }
}
