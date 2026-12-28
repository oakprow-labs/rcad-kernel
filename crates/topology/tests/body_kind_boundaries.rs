//! `BodyKind` at its boundaries: the free-edge threshold of `validate()`, which
//! edge it names, the order of its checks, toggling, the transitions of a
//! removal and a cap, and the edges of the JSON form. Written before the code,
//! through the public API only. The tables were worked out by hand
//! (docs/plan.md B4); every count and every named edge below is a number
//! written down there, not one read back from the body.
//! Nothing here needed a computer algebra: the Euler sum
//! `V - E + F + B - (L - F) - 2S` of each table is an integer worked out on
//! paper and asserted through `euler`, and each p-curve is a unit step on the
//! plane `z = 0`, whose (u, v) are (x, y).
//!
//! The rule under test: a solid with no free halfedge passes (0), a solid with
//! one or more free halfedges fails (>= 1) with `FreeEdgeOnSolid` on the edge
//! of the first free halfedge in storage order. A sheet always passes. The
//! check runs after `validate_structure` and before the winding check, and
//! `validate_structure` never reads the kind.
//!
//! Mutations these tests must catch, and the test that catches each:
//! - no check: `the_threshold_is_one_free_edge_for_a_solid`.
//! - checking sheets too: the same test (the sheet rows), and
//!   `toggling_the_kind_flips_the_answer_each_time`.
//! - the check inside `validate_structure`: `validate_structure_never_reports_a_free_edge`,
//!   and `structure_is_reported_before_the_kind` (load would name the kind).
//! - winding checked before kind: `the_kind_is_reported_before_the_winding`.
//! - the last free halfedge named instead of the first:
//!   `the_first_free_halfedge_in_storage_order_names_the_edge` (both orders).
//! - the halfedge named instead of the edge: the same test and the threshold
//!   test, which compare the whole `Entity`.
//! - kind not loaded: `an_open_solid_loads_and_a_sheet_keeps_its_kind`,
//!   `json_sheet_round_trips_and_sits_second`.
//! - kind not saved: the same two tests.
//! - kind always written: `json_a_solid_leaves_the_kind_out` (no "kind" text).
//! - the field required in JSON: `json_a_missing_kind_is_a_solid`.
//! - `is_solid` inverted: `json_a_solid_leaves_the_kind_out` and
//!   `json_sheet_round_trips_and_sits_second`.
//!
//! Loading cannot produce a body with a structural fault, so the order
//! "structure before kind" is tested on what a load reports for a record with
//! a fault and free halfedges, which is `validate_structure`'s answer for
//! either kind. The `Table` helper is this file's own copy of the one in
//! `free_halfedges.rs`, with real geometry.

use geometry::{Point2, Point3, Vector2, Vector3, Winding};
use numeric::Tolerance;
use rcad_topology::{
    Body, BodyKind, BodyRecord, BoundaryRecord, EdgeRecord, Entity, FaceGeometry, FaceRecord,
    Fault, HalfEdgeRecord, IdSource, LoadError, LoopRecord, ShellRecord, StableId, ValidationError,
    VertexRecord,
};
use records::{Curve2Record, CurveRecord, FrameRecord, RangeRecord, SurfaceRecord};
use std::collections::HashSet;
use test_bodies::{block, world};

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

const TAU: f64 = std::f64::consts::TAU;

/// A body written down halfedge by halfedge. Every edge is a unit step on the
/// plane `z = 0` between the positions of its two vertices, and every face is
/// that plane, so `validate()` can pass.
#[derive(Clone)]
struct Table {
    origins: Vec<usize>,
    twins: Vec<usize>,
    /// The outer loop of face `i`, as halfedges in `next` order.
    loops: Vec<Vec<usize>>,
    /// Cycles of free halfedges, in `next` order.
    free: Vec<Vec<usize>>,
    shells: Vec<Vec<usize>>,
    positions: Vec<Point3>,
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
            positions: (0..vertices)
                .map(|i| Point3::new(i as f64, 0.0, 0.0))
                .collect(),
        }
    }

    fn at(mut self, positions: &[(f64, f64)]) -> Self {
        assert_eq!(positions.len(), self.positions.len());
        self.positions = positions
            .iter()
            .map(|&(x, y)| Point3::new(x, y, 0.0))
            .collect();
        self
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
        // The edge of a twin pair is numbered by its lower halfedge, and runs
        // from that halfedge's origin to its twin's.
        let edge_of = |he: usize| he.min(self.twins[he]);
        let step = |he: usize| {
            let from = self.positions[self.origins[edge_of(he)]];
            let to = self.positions[self.origins[self.twins[edge_of(he)]]];
            let (dx, dy) = (to.x - from.x, to.y - from.y);
            (from, dx, dy, (dx * dx + dy * dy).sqrt())
        };
        let pcurve = |he: usize| {
            let (from, dx, dy, length) = step(he);
            Curve2Record::Line2 {
                origin: Point2::new(from.x, from.y),
                velocity: Vector2::new(dx / length, dy / length),
                domain: RangeRecord {
                    start: 0.0,
                    end: length,
                },
            }
        };
        let side = RangeRecord {
            start: -10.0,
            end: 10.0,
        };
        let mut record = BodyRecord {
            last_id: None,
            kind: BodyKind::Solid,
            vertices: self
                .positions
                .iter()
                .enumerate()
                .map(|(i, &position)| VertexRecord {
                    id: v(i),
                    position,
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
                    pcurve: loop_of[i].map(|_| pcurve(i)),
                    collapsed_side: None,
                })
                .collect(),
            edges: (0..count)
                .filter(|&i| edge_of(i) == i)
                .map(|i| {
                    let (from, dx, dy, length) = step(i);
                    EdgeRecord {
                        id: e(i),
                        halfedge: h(i),
                        curve: CurveRecord::Line {
                            origin: from,
                            direction: Vector3::new(dx / length, dy / length, 0.0),
                            domain: RangeRecord {
                                start: 0.0,
                                end: length,
                            },
                        },
                        tolerance: None,
                    }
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
        record.last_id = Some(s(self.shells.len() - 1));
        record
    }
}

/// The unit square, anticlockwise from (0, 0): one face of sense true and a
/// free cycle `4 7 6 5` on edges 0 to 3. 4-4+1+1-0-2 = 0.
fn open_square() -> Table {
    Table::new(
        4,
        &[0, 1, 2, 3, 1, 2, 3, 0],
        &[4, 5, 6, 7, 0, 1, 2, 3],
        &[&[0, 1, 2, 3]],
        &[&[4, 7, 6, 5]],
        &[&[0]],
    )
    .at(&[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)])
}

/// The same square with the free cycle as the outer loop of a second face.
/// Face 1 is walked clockwise seen from +z, so its sense is false. 4-4+2+0-0-2 = 0.
fn closed_square() -> Table {
    Table::new(
        4,
        &[0, 1, 2, 3, 1, 2, 3, 0],
        &[4, 5, 6, 7, 0, 1, 2, 3],
        &[&[0, 1, 2, 3], &[4, 7, 6, 5]],
        &[],
        &[&[0, 1]],
    )
    .at(&[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)])
}

fn closed_square_record() -> BodyRecord {
    let mut record = closed_square().record();
    record.faces[1].same_sense = false;
    record
}

/// One vertex at (1, 0, 0), one edge on the unit circle in `z = 0`, one face
/// on the plane with sense true and halfedge 0 on its loop; halfedge 1 is the
/// only free halfedge, its own next and prev. 1-1+1+1-0-2 = 0. The p-curve is
/// the circle about the origin of (u, v), `winding` round.
fn disc_record(winding: Winding) -> BodyRecord {
    let table = Table::new(1, &[0, 0], &[1, 0], &[&[0]], &[&[1]], &[&[0]]).at(&[(1.0, 0.0)]);
    let mut record = table.record();
    record.edges[0].curve = CurveRecord::Circle {
        frame: FrameRecord {
            origin: Point3::new(0.0, 0.0, 0.0),
            z_axis: Vector3::new(0.0, 0.0, 1.0),
            x_axis: Vector3::new(1.0, 0.0, 0.0),
        },
        radius: 1.0,
        domain: RangeRecord {
            start: 0.0,
            end: TAU,
        },
    };
    record.halfedges[0].pcurve = Some(Curve2Record::Circle2 {
        centre: Point2::new(0.0, 0.0),
        start: Vector2::new(1.0, 0.0),
        winding,
        domain: RangeRecord {
            start: 0.0,
            end: TAU,
        },
    });
    record
}

/// Two triangles in two shells sharing vertex 0, where two free halfedges
/// start: a pinched boundary (the table `triangles(true)` of `free_halfedges.rs`).
fn pinched() -> Table {
    Table::new(
        5,
        &[0, 1, 2, 0, 3, 4, 1, 2, 0, 3, 4, 0],
        &[6, 7, 8, 9, 10, 11, 0, 1, 2, 3, 4, 5],
        &[&[0, 1, 2], &[3, 4, 5]],
        &[&[6, 8, 7], &[9, 11, 10]],
        &[&[0], &[1]],
    )
    .at(&[(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)])
}

/// The square with a lone free edge added, two vertices and halfedges 8, 9.
fn wired() -> Table {
    let mut table = open_square();
    table.positions.push(Point3::new(5.0, 0.0, 0.0));
    table.positions.push(Point3::new(6.0, 0.0, 0.0));
    table.origins.extend([4, 5]);
    table.twins.extend([9, 8]);
    table.free.push(vec![8, 9]);
    table
}

fn load(record: &BodyRecord) -> Result<Body, LoadError> {
    Body::from_record(record, IdSource::new(), tolerance())
}

fn body(record: &BodyRecord) -> Body {
    match load(record) {
        Ok(body) => body,
        Err(error) => panic!("expected a body, got {error}"),
    }
}

fn of_kind(mut record: BodyRecord, kind: BodyKind) -> Body {
    record.kind = kind;
    let body = body(&record);
    assert_eq!(body.kind(), kind);
    body
}

fn refused(record: &BodyRecord) -> ValidationError {
    match load(record) {
        Err(LoadError::Invalid(error)) => error,
        Err(error) => panic!("expected an invalid body, got {error}"),
        Ok(_) => panic!("expected an invalid body, got a body"),
    }
}

fn edge_entity(body: &Body, i: usize) -> Entity {
    Entity::Edge(body.edges().handle(e(i)).unwrap())
}

fn free_on_solid(body: &Body, i: usize) -> Result<(), ValidationError> {
    Err(ValidationError {
        fault: Fault::FreeEdgeOnSolid,
        entity: edge_entity(body, i),
    })
}

fn euler(v: i64, e: i64, f: i64, b: i64, l: i64) -> i64 {
    v - e + f + b - (l - f) - 2
}

/// Both kinds of one record, loaded: (solid, sheet).
fn both(record: &BodyRecord) -> (Body, Body) {
    (
        of_kind(record.clone(), BodyKind::Solid),
        of_kind(record.clone(), BodyKind::Sheet),
    )
}

// ---------------------------------------------------------------- threshold

// Free halfedges: 0 passes, 1 fails, 4 fails. The disc is the only way to
// have exactly one free edge. A sheet passes at all three. Each count is
// written down in the tables above; the Euler sums are asserted here so a
// wrong table fails first.
#[test]
fn the_threshold_is_one_free_edge_for_a_solid() {
    assert_eq!(euler(4, 4, 2, 0, 2), 0);
    assert_eq!(euler(1, 1, 1, 1, 1), 0);
    assert_eq!(euler(4, 4, 1, 1, 1), 0);

    let (solid, sheet) = both(&closed_square_record());
    assert_eq!(solid.validate(tolerance()), Ok(()));
    assert_eq!(sheet.validate(tolerance()), Ok(()));

    let (solid, sheet) = both(&disc_record(Winding::CounterClockwise));
    // The only edge is edge 0, whose halfedge 1 is the free one.
    assert_eq!(solid.validate(tolerance()), free_on_solid(&solid, 0));
    assert_eq!(sheet.validate(tolerance()), Ok(()));

    let (solid, sheet) = both(&open_square().record());
    assert_eq!(solid.validate(tolerance()), free_on_solid(&solid, 0));
    assert_eq!(sheet.validate(tolerance()), Ok(()));
}

// ------------------------------------------------------------ which edge

// The first free halfedge in storage order names the edge. Record order is
// storage order. Forward: halfedge 4 first, edge 0. Reversed list: halfedge 7
// is stored first among the free ones, edge 3 (the edge of a pair is numbered
// by its lower halfedge: 7 and 3, so e(3)).
#[test]
fn the_first_free_halfedge_in_storage_order_names_the_edge() {
    let record = open_square().record();
    let solid = of_kind(record.clone(), BodyKind::Solid);
    assert_eq!(solid.validate(tolerance()), free_on_solid(&solid, 0));

    let mut reversed = record.clone();
    reversed.halfedges.reverse();
    let solid = of_kind(reversed.clone(), BodyKind::Solid);
    assert_eq!(solid.validate(tolerance()), free_on_solid(&solid, 3));
    // Storage order is the record's: the first halfedge stored is 7.
    let (first, _) = solid.halfedges().iter().next().unwrap();
    assert_eq!(solid.halfedges().id(first), Ok(h(7)));
    // Only the kind changes the answer, not the order.
    assert_eq!(
        of_kind(reversed, BodyKind::Sheet).validate(tolerance()),
        Ok(())
    );
}

// The disc with its two halfedge records swapped stores the free one first;
// there is one free edge, so the same one is named.
#[test]
fn a_single_free_halfedge_is_named_wherever_it_is_stored() {
    let mut record = disc_record(Winding::CounterClockwise);
    record.halfedges.swap(0, 1);
    let solid = of_kind(record, BodyKind::Solid);
    let (first, _) = solid.halfedges().iter().next().unwrap();
    assert_eq!(solid.halfedges().id(first), Ok(h(1)));
    assert_eq!(solid.validate(tolerance()), free_on_solid(&solid, 0));
}

// ------------------------------------------------------------ error order

// (i) Structure comes first. A record with two free halfedges at a vertex, or
// a wire edge, does not load, and the error is the same for both kinds; it is
// never the kind's. (A body with such a fault cannot be built, so a load is
// the one place validate_structure's answer is visible beside a free
// halfedge.)
#[test]
fn structure_is_reported_before_the_kind() {
    let sound = body(&pinched_sound().record());
    let at = Entity::Vertex(sound.vertices().handle(v(0)).unwrap());
    let pinch = ValidationError {
        fault: Fault::PinchedBoundary,
        entity: at,
    };
    for kind in [BodyKind::Solid, BodyKind::Sheet] {
        let mut record = pinched().record();
        record.kind = kind;
        assert_eq!(refused(&record), pinch, "{kind:?}");
    }

    let two = Table::new(
        8,
        &[0, 1, 2, 3, 1, 2, 3, 0, 4, 5, 6, 7, 5, 6, 7, 4],
        &[4, 5, 6, 7, 0, 1, 2, 3, 12, 13, 14, 15, 8, 9, 10, 11],
        &[&[0, 1, 2, 3], &[8, 9, 10, 11]],
        &[&[4, 7, 6, 5], &[12, 15, 14, 13]],
        &[&[0], &[1]],
    );
    let wire = ValidationError {
        fault: Fault::WireEdge,
        entity: Entity::HalfEdge(body(&two.record()).halfedges().handle(h(8)).unwrap()),
    };
    for kind in [BodyKind::Solid, BodyKind::Sheet] {
        let mut record = wired().record();
        record.kind = kind;
        assert_eq!(refused(&record), wire, "{kind:?}");
    }
}

/// The two triangles apart, which load: their vertex 0 is at the same index,
/// for taking the handle.
fn pinched_sound() -> Table {
    Table::new(
        6,
        &[0, 1, 2, 5, 3, 4, 1, 2, 0, 3, 4, 5],
        &[6, 7, 8, 9, 10, 11, 0, 1, 2, 3, 4, 5],
        &[&[0, 1, 2], &[3, 4, 5]],
        &[&[6, 8, 7], &[9, 11, 10]],
        &[&[0], &[1]],
    )
    .at(&[
        (0.0, 0.0),
        (1.0, 0.0),
        (0.0, 1.0),
        (-1.0, 0.0),
        (0.0, -1.0),
        (-3.0, -3.0),
    ])
}

// (ii) The kind is reported before the winding. The disc with a clockwise
// circle winds the wrong way: as a solid its free edge is named first, as a
// sheet the loop is. The open square with sense false winds the wrong way too
// (a false sense wants clockwise).
#[test]
fn the_kind_is_reported_before_the_winding() {
    let (solid, sheet) = both(&disc_record(Winding::Clockwise));
    assert_eq!(solid.validate(tolerance()), free_on_solid(&solid, 0));
    assert_eq!(
        sheet.validate(tolerance()),
        Err(ValidationError {
            fault: Fault::WrongLoopWinding,
            entity: Entity::Loop(sheet.loops().handle(l(0)).unwrap()),
        })
    );

    let mut record = open_square().record();
    record.faces[0].same_sense = false;
    let (solid, sheet) = both(&record);
    assert_eq!(solid.validate(tolerance()), free_on_solid(&solid, 0));
    assert_eq!(
        sheet.validate(tolerance()),
        Err(ValidationError {
            fault: Fault::WrongLoopWinding,
            entity: Entity::Loop(sheet.loops().handle(l(0)).unwrap()),
        })
    );
}

// (iii) validate_structure never reads the kind: Ok for the open square, the
// disc and an open box, as solids and as sheets, with an identical result.
#[test]
fn validate_structure_never_reports_a_free_edge() {
    let mut records = vec![
        open_square().record(),
        disc_record(Winding::CounterClockwise),
        disc_record(Winding::Clockwise),
        closed_square_record(),
    ];
    for record in &mut records {
        for kind in [BodyKind::Solid, BodyKind::Sheet] {
            record.kind = kind;
            let body = body(record);
            assert_eq!(body.validate_structure(tolerance()), Ok(()), "{kind:?}");
        }
    }
    let mut open_box = block([2.0, 3.0, 5.0], &world(), tolerance()).unwrap().body;
    let top = top_face(&open_box);
    open_box.remove_face(top).unwrap();
    for kind in [BodyKind::Solid, BodyKind::Sheet] {
        open_box.set_kind(kind);
        assert_eq!(open_box.validate_structure(tolerance()), Ok(()), "{kind:?}");
    }
}

// ------------------------------------------------- kind and closedness

// A closed sheet passes: plan decision 2. So does an empty body, of either
// kind: no halfedge is free.
#[test]
fn a_closed_sheet_and_an_empty_body_pass_as_either_kind() {
    let mut cube = block([2.0, 3.0, 5.0], &world(), tolerance()).unwrap().body;
    assert_eq!(cube.kind(), BodyKind::Solid);
    assert_eq!(cube.validate(tolerance()), Ok(()));
    cube.set_kind(BodyKind::Sheet);
    assert_eq!(cube.validate(tolerance()), Ok(()));

    let mut empty = Body::new(IdSource::new());
    assert_eq!(empty.kind(), BodyKind::Solid);
    assert_eq!(empty.validate(tolerance()), Ok(()));
    empty.set_kind(BodyKind::Sheet);
    assert_eq!(empty.validate(tolerance()), Ok(()));
    assert_eq!(empty.validate_structure(tolerance()), Ok(()));
}

// ---------------------------------------------------------------- toggling

#[test]
fn toggling_the_kind_flips_the_answer_each_time() {
    let mut body = body(&open_square().record());
    let err = free_on_solid(&body, 0);
    assert_eq!(body.kind(), BodyKind::Solid);
    assert_eq!(body.validate(tolerance()), err);
    body.set_kind(BodyKind::Sheet);
    assert_eq!(body.validate(tolerance()), Ok(()));
    body.set_kind(BodyKind::Solid);
    assert_eq!(body.validate(tolerance()), err);
    body.set_kind(BodyKind::Sheet);
    assert_eq!(body.validate(tolerance()), Ok(()));
}

#[test]
fn setting_the_current_kind_changes_nothing() {
    for kind in [BodyKind::Solid, BodyKind::Sheet] {
        let mut body = of_kind(open_square().record(), kind);
        let before = body.record().unwrap();
        body.set_kind(kind);
        assert_eq!(body.kind(), kind);
        assert_eq!(body.record().unwrap(), before);
    }
}

// ----------------------------------------- transitions of a removal

/// The top face of a block: every vertex of its outer loop at the highest z.
fn top_face(body: &Body) -> rcad_topology::Handle<rcad_topology::Face> {
    let high = body
        .vertices()
        .iter()
        .map(|(_, v)| v.position().z)
        .fold(f64::NEG_INFINITY, f64::max);
    let found: Vec<_> = body
        .faces()
        .iter()
        .map(|(face, _)| face)
        .filter(|&face| {
            let cycle = outer_cycle(body, face);
            cycle.iter().all(|&he| {
                let origin = body.halfedges().get(he).unwrap().origin();
                body.vertices().get(origin).unwrap().position().z == high
            })
        })
        .collect();
    assert_eq!(found.len(), 1);
    found[0]
}

fn outer_cycle(
    body: &Body,
    face: rcad_topology::Handle<rcad_topology::Face>,
) -> Vec<rcad_topology::Handle<rcad_topology::HalfEdge>> {
    let outer = body.faces().get(face).unwrap().outer_loop();
    let rcad_topology::LoopBoundary::HalfEdges(first) = body.loops().get(outer).unwrap().boundary()
    else {
        panic!("a loop without edges");
    };
    let mut all = vec![first];
    loop {
        let after = body.halfedges().get(all[all.len() - 1]).unwrap().next();
        if after == first {
            return all;
        }
        assert!(all.len() <= body.halfedges().len());
        all.push(after);
    }
}

// Before, at and after opening. The block passes. With its top removed it
// has four free halfedges and fails on the edge of the first in storage
// order, which is one of the four edges the removal freed; as a sheet it
// passes. Capping with the geometry and sense the top had gives a solid that
// passes again. (B3's counts for the open block: 8 12 5 5 1 1 20 4.)
#[test]
fn a_removal_opens_a_solid_and_a_cap_closes_it() {
    let mut body = block([2.0, 3.0, 5.0], &world(), tolerance()).unwrap().body;
    assert_eq!(body.validate(tolerance()), Ok(()));

    let top = top_face(&body);
    let (surface, sense) = {
        let face = body.faces().get(top).unwrap();
        (
            SurfaceRecord::of(face.surface()).unwrap(),
            face.same_sense(),
        )
    };
    let pcurves: Vec<Curve2Record> = outer_cycle(&body, top)
        .iter()
        .map(|&he| Curve2Record::of(body.halfedges().get(he).unwrap().pcurve().unwrap()).unwrap())
        .collect();

    let boundary = body.remove_face(top).unwrap();
    assert_eq!(body.validate_structure(tolerance()), Ok(()));

    // The first free halfedge in storage order, and the four the removal freed.
    let first_free = body
        .halfedges()
        .iter()
        .find(|(_, he)| he.parent_loop().is_none())
        .map(|(_, he)| he.edge())
        .unwrap();
    let mut freed = HashSet::new();
    let mut he = boundary;
    loop {
        assert!(body.halfedges().get(he).unwrap().parent_loop().is_none());
        freed.insert(body.halfedges().get(he).unwrap().edge());
        he = body.halfedges().get(he).unwrap().next();
        if he == boundary {
            break;
        }
    }
    assert_eq!(freed.len(), 4);
    assert!(freed.contains(&first_free));
    assert_eq!(
        body.validate(tolerance()),
        Err(ValidationError {
            fault: Fault::FreeEdgeOnSolid,
            entity: Entity::Edge(first_free),
        })
    );
    body.set_kind(BodyKind::Sheet);
    assert_eq!(body.validate(tolerance()), Ok(()));
    body.set_kind(BodyKind::Solid);

    let cap = body
        .cap_boundary(
            boundary,
            FaceGeometry {
                surface: surface.build(tolerance()).unwrap(),
                pcurves: pcurves
                    .iter()
                    .map(|p| p.build(tolerance()).unwrap())
                    .collect(),
            },
        )
        .unwrap();
    body.set_face_sense(cap, sense).unwrap();
    assert_eq!(body.kind(), BodyKind::Solid);
    assert_eq!(body.validate(tolerance()), Ok(()));
}

// ---------------------------------------------- loading and the kind

// Loading does not check the kind against the free halfedges: an open solid
// loads. A sheet's kind is loaded, and saved again.
#[test]
fn an_open_solid_loads_and_a_sheet_keeps_its_kind() {
    let record = open_square().record();
    assert_eq!(record.kind, BodyKind::Solid);
    let solid = body(&record);
    assert_eq!(solid.kind(), BodyKind::Solid);
    assert_eq!(solid.record().unwrap().kind, BodyKind::Solid);

    let sheet = of_kind(record, BodyKind::Sheet);
    assert_eq!(sheet.record().unwrap().kind, BodyKind::Sheet);
    let again = body(&sheet.record().unwrap());
    assert_eq!(again.kind(), BodyKind::Sheet);
    assert_eq!(again.validate(tolerance()), Ok(()));
}

// ---------------------------------------------------------------- JSON

#[cfg(feature = "serde")]
mod json {
    use super::*;

    fn text(kind: BodyKind) -> String {
        let mut record = closed_square_record();
        record.kind = kind;
        serde_json::to_string(&record).unwrap()
    }

    /// `text` with `"kind":<value>` added after the last field, `shells`.
    fn after_shells(solid_text: &str, value: &str) -> String {
        assert!(!has_kind_key(solid_text));
        let body = solid_text.strip_suffix('}').unwrap();
        format!("{body},\"kind\":{value}}}")
    }

    fn loaded(text: &str) -> Result<BodyRecord, serde_json::Error> {
        serde_json::from_str(text)
    }

    /// Whether the record's own object has a `kind` key. Curves, p-curves and
    /// surfaces carry a `"kind"` tag of their own, so the text is not searched.
    fn has_kind_key(text: &str) -> bool {
        let value: serde_json::Value = serde_json::from_str(text).unwrap();
        value.as_object().unwrap().contains_key("kind")
    }

    // The key is absent for a solid, so the key absent is a solid, and a solid
    // is never written with it.
    #[test]
    fn json_a_missing_kind_is_a_solid() {
        let solid = text(BodyKind::Solid);
        assert!(!has_kind_key(&solid));
        let record = loaded(&solid).unwrap();
        assert_eq!(record.kind, BodyKind::Solid);
        assert_eq!(record, closed_square_record());
    }

    #[test]
    fn json_a_solid_leaves_the_kind_out() {
        let explicit = loaded(&after_shells(&text(BodyKind::Solid), "\"Solid\"")).unwrap();
        assert_eq!(explicit.kind, BodyKind::Solid);
        // Not re-emitted, and the text is the one without the key.
        assert_eq!(
            serde_json::to_string(&explicit).unwrap(),
            text(BodyKind::Solid)
        );
        // A sheet is written, so a solid is the one left out.
        assert!(text(BodyKind::Sheet).contains("\"kind\":\"Sheet\""));
    }

    // "Sheet" loads, is written back, and sits second: after last_id and
    // before vertices. Order in the text does not matter on the way in.
    #[test]
    fn json_sheet_round_trips_and_sits_second() {
        let sheet = text(BodyKind::Sheet);
        let (last, kind, vertices) = (
            sheet.find("\"last_id\"").unwrap(),
            sheet.find("\"kind\"").unwrap(),
            sheet.find("\"vertices\"").unwrap(),
        );
        assert!(last < kind && kind < vertices);
        assert!(sheet.contains("\"kind\":\"Sheet\",\"vertices\""));
        let record = loaded(&sheet).unwrap();
        assert_eq!(record.kind, BodyKind::Sheet);
        assert_eq!(serde_json::to_string(&record).unwrap(), sheet);
        assert_eq!(body(&record).kind(), BodyKind::Sheet);

        // The key after `shells` instead of after `last_id` loads the same.
        let late = loaded(&after_shells(&text(BodyKind::Solid), "\"Sheet\"")).unwrap();
        assert_eq!(late, record);
    }

    // Anything but the two spellings is a serde error, not a panic.
    #[test]
    fn json_any_other_kind_is_an_error() {
        let solid = text(BodyKind::Solid);
        for bad in [
            "\"sheet\"",
            "\"SHEET\"",
            "\"Wire\"",
            "\"\"",
            "null",
            "0",
            "true",
            "{}",
        ] {
            assert!(loaded(&after_shells(&solid, bad)).is_err(), "{bad}");
        }
    }

    // A repeated key: serde's derived struct reader refuses a field it has
    // already read, whatever the two values are. The error names the field.
    #[test]
    fn json_a_repeated_kind_is_an_error() {
        let sheet = text(BodyKind::Sheet);
        for value in ["\"Sheet\"", "\"Solid\""] {
            let twice = format!("{},\"kind\":{value}}}", sheet.strip_suffix('}').unwrap());
            let error = loaded(&twice).unwrap_err();
            assert!(
                error.to_string().contains("duplicate field `kind`"),
                "{error}"
            );
        }
    }
}
