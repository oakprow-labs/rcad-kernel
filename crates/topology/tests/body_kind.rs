//! Behaviour of the body kind (B4): `Body::kind`, `Body::set_kind`,
//! `BodyRecord::kind`, JSON, and `validate` against the free halfedges of a
//! solid, through the public API only. Written before the code.
//!
//! The tables below were worked out by hand, and every expected value is a
//! number or an ID written down there, never read back from the body under
//! test. Counts are (V, E, F, L, halfedges), and each table satisfies
//! V - E + F + B - (L - F) - 2S = 0, with B the number of free cycles:
//!
//! | body                | V | E | F | L | H | free | B | sum                  |
//! | ------------------- | - | - | - | - | - | ---- | - | -------------------- |
//! | open square         | 4 | 4 | 1 | 1 | 8 | 4    | 1 | 4-4+1+1-0-2 = 0      |
//! | closed square       | 4 | 4 | 2 | 2 | 8 | 0    | 0 | 4-4+2+0-0-2 = 0      |
//! | disc                | 1 | 1 | 1 | 1 | 2 | 1    | 1 | 1-1+1+1-0-2 = 0      |
//!
//! The square is the unit square in z = 0, corners (0,0), (1,0), (1,1), (0,1),
//! halfedges 0..3 anticlockwise on face 0 (sense true), the free cycle 4 7 6 5
//! on its other side. In the closed square that cycle is the outer loop of a
//! second face on the same plane, with sense false: its normal is -z, and
//! 4 7 6 5 runs (1,0) (0,0) (0,1) (1,1), clockwise seen from +z, so
//! anticlockwise about -z. The edge of a twin pair is numbered by its lower
//! halfedge, so the free halfedge 4 is on edge 0 and 7 on edge 3. The disc is
//! one vertex at (1,0,0), one edge on the circle of radius 1 about the origin
//! in z = 0, halfedge 0 on the face going anticlockwise, halfedge 1 free and
//! its own next and prev (probed: it passes `validate_structure` and
//! `validate` with no kind check).
//!
//! The `Table` helper is copied from `free_halfedges.rs`, not shared.

use geometry::{Curve, Curve2, Line, Line2, Point2, Point3, Vector2, Vector3, Winding};
use numeric::Tolerance;
use rcad_topology::{
    Body, BodyKind, BodyRecord, BoundaryRecord, Corner, EdgeGeometry, EdgeRecord, Entity,
    FaceGeometry, FaceRecord, Fault, HalfEdge, HalfEdgeRecord, Handle, IdSource, LoopBoundary,
    LoopRecord, ShellRecord, StableId, TopologyError, ValidationError, VertexRecord,
};
use records::{Curve2Record, CurveRecord, FrameRecord, RangeRecord, SurfaceRecord};
use std::sync::Arc;
use test_bodies::{MAX_MM, TestBody, block, cylinder, half_cylinder, world};

fn tol() -> Tolerance {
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

/// A body written down halfedge by halfedge, with real geometry: vertices at
/// `positions`, a `Line` on each edge, a `Line2` p-curve along each loop
/// halfedge on the plane z = 0 (frame x = (1,0,0), z = (0,0,1), so a point of
/// the plane has uv = (x, y)).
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
    /// Where each vertex is, in z = 0.
    positions: Vec<[f64; 2]>,
    /// Whether each face's sense is true.
    senses: Vec<bool>,
    kind: BodyKind,
}

impl Table {
    fn new(
        positions: &[[f64; 2]],
        origins: &[usize],
        twins: &[usize],
        loops: &[&[usize]],
        free: &[&[usize]],
        shells: &[&[usize]],
        senses: &[bool],
    ) -> Self {
        let own = |lists: &[&[usize]]| lists.iter().map(|c| c.to_vec()).collect();
        Table {
            origins: origins.to_vec(),
            twins: twins.to_vec(),
            loops: own(loops),
            free: own(free),
            shells: own(shells),
            positions: positions.to_vec(),
            senses: senses.to_vec(),
            kind: BodyKind::Solid,
        }
    }

    fn of_kind(&self, kind: BodyKind) -> Self {
        Table {
            kind,
            ..self.clone()
        }
    }

    /// The start and the step of halfedge `i`, in the plane.
    fn run(&self, i: usize) -> ([f64; 2], [f64; 2]) {
        let from = self.positions[self.origins[i]];
        let to = self.positions[self.origins[self.twins[i]]];
        (from, [to[0] - from[0], to[1] - from[1]])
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
        // A p-curve has the parameter of its edge, so on a halfedge against
        // the edge (the higher of a pair) it runs the way the lower one does.
        let pcurve = |i: usize| {
            let (from, step) = self.run(edge_of(i));
            Curve2Record::Line2 {
                origin: Point2::new(from[0], from[1]),
                velocity: Vector2::new(step[0], step[1]),
                domain: RangeRecord {
                    start: 0.0,
                    end: 1.0,
                },
            }
        };
        let side = RangeRecord {
            start: -10.0,
            end: 10.0,
        };
        let mut record = BodyRecord {
            last_id: None,
            kind: self.kind,
            vertices: self
                .positions
                .iter()
                .enumerate()
                .map(|(i, p)| VertexRecord {
                    id: v(i),
                    position: Point3::new(p[0], p[1], 0.0),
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
                    let (from, step) = self.run(i);
                    EdgeRecord {
                        id: e(i),
                        halfedge: h(i),
                        curve: CurveRecord::Line {
                            origin: Point3::new(from[0], from[1], 0.0),
                            direction: Vector3::new(step[0], step[1], 0.0),
                            domain: RangeRecord {
                                start: 0.0,
                                end: 1.0,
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
                    surface: plane(side),
                    same_sense: self.senses[i],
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

/// The plane z = 0 with x = (1,0,0).
fn plane(side: RangeRecord) -> SurfaceRecord {
    SurfaceRecord::Plane {
        frame: FrameRecord {
            origin: Point3::new(0.0, 0.0, 0.0),
            z_axis: Vector3::new(0.0, 0.0, 1.0),
            x_axis: Vector3::new(1.0, 0.0, 0.0),
        },
        u_domain: side,
        v_domain: side,
    }
}

const CORNERS: [[f64; 2]; 4] = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];

/// Four vertices, one face, four free halfedges: `B = 1`.
fn open_square() -> Table {
    Table::new(
        &CORNERS,
        &[0, 1, 2, 3, 1, 2, 3, 0],
        &[4, 5, 6, 7, 0, 1, 2, 3],
        &[&[0, 1, 2, 3]],
        &[&[4, 7, 6, 5]],
        &[&[0]],
        &[true],
    )
}

/// The free cycle of the open square is the outer loop of a second face, with
/// sense false: `B = 0`.
fn closed_square() -> Table {
    Table::new(
        &CORNERS,
        &[0, 1, 2, 3, 1, 2, 3, 0],
        &[4, 5, 6, 7, 0, 1, 2, 3],
        &[&[0, 1, 2, 3], &[4, 7, 6, 5]],
        &[],
        &[&[0, 1]],
        &[true, false],
    )
}

/// One vertex, one edge on the unit circle, one face, one free halfedge.
fn disc() -> BodyRecord {
    let side = RangeRecord {
        start: -10.0,
        end: 10.0,
    };
    let turn = RangeRecord {
        start: 0.0,
        end: std::f64::consts::TAU,
    };
    BodyRecord {
        last_id: Some(s(0)),
        kind: BodyKind::Solid,
        vertices: vec![VertexRecord {
            id: v(0),
            position: Point3::new(1.0, 0.0, 0.0),
            outgoing: Some(h(0)),
            tolerance: None,
        }],
        halfedges: vec![
            HalfEdgeRecord {
                id: h(0),
                origin: v(0),
                twin: h(1),
                next: h(0),
                prev: h(0),
                edge: e(0),
                parent_loop: Some(l(0)),
                pcurve: Some(Curve2Record::Circle2 {
                    centre: Point2::new(0.0, 0.0),
                    start: Vector2::new(1.0, 0.0),
                    winding: Winding::CounterClockwise,
                    domain: turn,
                }),
                collapsed_side: None,
            },
            HalfEdgeRecord {
                id: h(1),
                origin: v(0),
                twin: h(0),
                next: h(1),
                prev: h(1),
                edge: e(0),
                parent_loop: None,
                pcurve: None,
                collapsed_side: None,
            },
        ],
        edges: vec![EdgeRecord {
            id: e(0),
            halfedge: h(0),
            curve: CurveRecord::Circle {
                frame: FrameRecord {
                    origin: Point3::new(0.0, 0.0, 0.0),
                    z_axis: Vector3::new(0.0, 0.0, 1.0),
                    x_axis: Vector3::new(1.0, 0.0, 0.0),
                },
                radius: 1.0,
                domain: turn,
            },
            tolerance: None,
        }],
        loops: vec![LoopRecord {
            id: l(0),
            face: f(0),
            boundary: BoundaryRecord::HalfEdges(h(0)),
        }],
        faces: vec![FaceRecord {
            id: f(0),
            shell: s(0),
            outer: l(0),
            inner: Vec::new(),
            surface: plane(side),
            same_sense: true,
        }],
        shells: vec![ShellRecord {
            id: s(0),
            faces: vec![f(0)],
        }],
        parents: Vec::new(),
    }
}

fn load(record: &BodyRecord) -> Result<Body, rcad_topology::LoadError> {
    Body::from_record(record, IdSource::new(), tol())
}

/// The body, which must load.
fn body(record: &BodyRecord) -> Body {
    match load(record) {
        Ok(body) => body,
        Err(error) => panic!("expected a body, got {error}"),
    }
}

fn empty() -> Body {
    Body::new(IdSource::new())
}

/// The edge with this ID, as an entity.
fn edge(body: &Body, n: usize) -> Entity {
    Entity::Edge(body.edges().handle(e(n)).unwrap())
}

fn free_edge_fault(entity: Entity) -> ValidationError {
    ValidationError {
        fault: Fault::FreeEdgeOnSolid,
        entity,
    }
}

// ---------------------------------------------------------------- test_bodies

fn checked(made: TestBody) -> Body {
    let c = made.facts;
    assert_eq!(made.body.vertices().len(), c.vertices);
    assert_eq!(made.body.faces().len(), c.faces);
    made.body
}

fn small_block() -> Body {
    checked(block([2.0, 3.0, 5.0], &world(), tol()).unwrap())
}

fn small_cylinder() -> Body {
    checked(cylinder(1.0, 2.0, &world(), tol()).unwrap())
}

fn sized_block(size: f64) -> Body {
    checked(block([size; 3], &world(), tol()).unwrap())
}

/// The halfedges of the outer loop of the face, from the one the loop names.
fn outer_cycle(body: &Body, face: Handle<rcad_topology::Face>) -> Vec<Handle<HalfEdge>> {
    let outer = body.faces().get(face).unwrap().outer_loop();
    let LoopBoundary::HalfEdges(first) = body.loops().get(outer).unwrap().boundary() else {
        panic!("a loop with edges");
    };
    cycle(body, first)
}

fn cycle(body: &Body, first: Handle<HalfEdge>) -> Vec<Handle<HalfEdge>> {
    let mut all = vec![first];
    let mut at = body.halfedges().get(first).unwrap().next();
    while at != first {
        all.push(at);
        assert!(all.len() < 100, "a cycle that closes");
        at = body.halfedges().get(at).unwrap().next();
    }
    all
}

/// The face of a block whose corners are all at the greatest z. Exact,
/// because the corners come from the same sizes.
fn top(body: &Body) -> Handle<rcad_topology::Face> {
    let z = |he: Handle<HalfEdge>| {
        let vertex = body.halfedges().get(he).unwrap().origin();
        body.vertices().get(vertex).unwrap().position().z
    };
    let high = body
        .vertices()
        .iter()
        .map(|(_, p)| p.position().z)
        .fold(f64::NEG_INFINITY, f64::max);
    let found: Vec<_> = body
        .faces()
        .iter()
        .map(|(face, _)| face)
        .filter(|&face| outer_cycle(body, face).into_iter().all(|he| z(he) == high))
        .collect();
    assert_eq!(found.len(), 1);
    found[0]
}

/// How many halfedges have no loop.
fn free_count(body: &Body) -> usize {
    body.halfedges()
        .iter()
        .filter(|(_, he)| he.parent_loop().is_none())
        .count()
}

/// The first free halfedge in storage order.
fn first_free(body: &Body) -> Handle<HalfEdge> {
    body.halfedges()
        .iter()
        .find(|(_, he)| he.parent_loop().is_none())
        .map(|(handle, _)| handle)
        .unwrap()
}

/// A face's surface, sense and the p-curves of its outer loop from the
/// halfedge the loop names, as records: what to give `cap_boundary` to put
/// the same face back.
struct Capture {
    surface: SurfaceRecord,
    pcurves: Vec<Curve2Record>,
    sense: bool,
}

impl Capture {
    fn of(body: &Body, face: Handle<rcad_topology::Face>) -> Self {
        let data = body.faces().get(face).unwrap();
        let pcurves = outer_cycle(body, face)
            .iter()
            .map(|&he| {
                let pcurve = body.halfedges().get(he).unwrap().pcurve().unwrap();
                Curve2Record::of(pcurve).unwrap()
            })
            .collect();
        Capture {
            surface: SurfaceRecord::of(data.surface()).unwrap(),
            pcurves,
            sense: data.same_sense(),
        }
    }

    fn geometry(&self) -> FaceGeometry {
        FaceGeometry {
            surface: self.surface.build(tol()).unwrap(),
            pcurves: self
                .pcurves
                .iter()
                .map(|r| r.build(tol()).unwrap())
                .collect(),
        }
    }
}

/// A straight edge with a placeholder p-curve, the same on both sides.
fn edge_between(from: Point3, to: Point3) -> EdgeGeometry {
    let line = Line::between(from, to, tol()).unwrap();
    let pcurve = Line2::new(
        Point2::new(from.x, from.y),
        Vector2::new(1.0, 0.0),
        line.domain(),
    );
    let pcurve: Arc<dyn Curve2 + Send + Sync> = Arc::new(pcurve.unwrap());
    EdgeGeometry {
        curve: Arc::new(line),
        along: pcurve.clone(),
        against: pcurve,
    }
}

/// The bodies every property runs on, with the number of free halfedges
/// written down for each: 4 for the open square, 0 for the closed one, 1 for
/// the disc, 4 for a box without its top, 0 for a block, a cylinder and a half
/// cylinder, 1 for a cylinder without a cap (counts `[2, 3, 2, 2, 1, 1, 5, 1]`
/// in B3's tests).
fn bodies() -> Vec<(&'static str, Body, usize)> {
    let mut open_box = small_block();
    let lid = top(&open_box);
    open_box.remove_face(lid).unwrap();
    let mut open_tube = small_cylinder();
    let cap = open_tube
        .faces()
        .iter()
        .map(|(face, _)| face)
        .find(|&face| outer_cycle(&open_tube, face).len() == 1)
        .unwrap();
    open_tube.remove_face(cap).unwrap();
    vec![
        ("open square", body(&open_square().record()), 4),
        ("closed square", body(&closed_square().record()), 0),
        ("disc", body(&disc()), 1),
        ("open box", open_box, 4),
        ("block", small_block(), 0),
        ("cylinder", small_cylinder(), 0),
        (
            "half cylinder",
            checked(half_cylinder(1.0, 2.0, &world(), tol()).unwrap()),
            0,
        ),
        ("open cylinder", open_tube, 1),
    ]
}

// ---------------------------------------------------------------- the tables

#[test]
fn the_hand_tables_have_the_counts_written_down() {
    let counts = |body: &Body| {
        (
            body.vertices().len(),
            body.edges().len(),
            body.faces().len(),
            body.loops().len(),
            body.halfedges().len(),
            free_count(body),
        )
    };
    assert_eq!(counts(&body(&open_square().record())), (4, 4, 1, 1, 8, 4));
    assert_eq!(counts(&body(&closed_square().record())), (4, 4, 2, 2, 8, 0));
    assert_eq!(counts(&body(&disc())), (1, 1, 1, 1, 2, 1));
    for (name, body, free) in bodies() {
        assert_eq!(free_count(&body), free, "{name}");
    }
}

// ---------------------------------------------------------------- 1. the default

#[test]
fn a_new_body_is_a_solid_and_an_empty_body_validates() {
    assert_eq!(BodyKind::default(), BodyKind::Solid);
    let mut body = empty();
    assert_eq!(body.kind(), BodyKind::Solid);
    assert_eq!(body.validate(tol()), Ok(()));
    assert_eq!(body.validate_structure(tol()), Ok(()));
    body.set_kind(BodyKind::Sheet);
    assert_eq!(body.kind(), BodyKind::Sheet);
    assert_eq!(body.validate(tol()), Ok(()));
    body.set_kind(BodyKind::Solid);
    assert_eq!(body.kind(), BodyKind::Solid);
}

#[test]
fn a_body_made_by_a_builder_or_loaded_from_a_default_record_is_a_solid() {
    assert_eq!(small_block().kind(), BodyKind::Solid);
    assert_eq!(small_cylinder().kind(), BodyKind::Solid);
    assert_eq!(body(&closed_square().record()).kind(), BodyKind::Solid);
}

// ---------------------------------------------------------------- 2. the truth table

#[test]
fn the_truth_table_kind_by_boundary() {
    // Solid, no free halfedge: Ok.
    let closed = closed_square();
    let solid = body(&closed.of_kind(BodyKind::Solid).record());
    assert_eq!(solid.validate_structure(tol()), Ok(()));
    assert_eq!(solid.validate(tol()), Ok(()));

    // Solid, open: the edge numbered 0, which the free halfedge 4 is on.
    let open = open_square();
    let solid = body(&open.of_kind(BodyKind::Solid).record());
    assert_eq!(solid.validate_structure(tol()), Ok(()));
    assert_eq!(solid.validate(tol()), Err(free_edge_fault(edge(&solid, 0))));

    // Sheet, closed: Ok.
    let sheet = body(&closed.of_kind(BodyKind::Sheet).record());
    assert_eq!(sheet.validate_structure(tol()), Ok(()));
    assert_eq!(sheet.validate(tol()), Ok(()));

    // Sheet, open: Ok.
    let sheet = body(&open.of_kind(BodyKind::Sheet).record());
    assert_eq!(sheet.validate_structure(tol()), Ok(()));
    assert_eq!(sheet.validate(tol()), Ok(()));
}

#[test]
fn a_disc_has_one_free_edge_and_is_refused_as_a_solid_only() {
    let mut record = disc();
    let solid = body(&record);
    assert_eq!(solid.validate_structure(tol()), Ok(()));
    assert_eq!(solid.validate(tol()), Err(free_edge_fault(edge(&solid, 0))));
    record.kind = BodyKind::Sheet;
    let sheet = body(&record);
    assert_eq!(sheet.validate_structure(tol()), Ok(()));
    assert_eq!(sheet.validate(tol()), Ok(()));
}

#[test]
fn the_fault_names_an_edge_not_a_halfedge_or_a_face() {
    let solid = body(&open_square().record());
    let error = solid.validate(tol()).unwrap_err();
    assert_eq!(error.fault, Fault::FreeEdgeOnSolid);
    assert!(matches!(error.entity, Entity::Edge(_)));
}

// ---------------------------------------------------------------- 3. independence

#[test]
fn validate_structure_does_not_read_the_kind() {
    for (name, mut body, _) in bodies() {
        body.set_kind(BodyKind::Solid);
        let as_solid = body.validate_structure(tol());
        body.set_kind(BodyKind::Sheet);
        let as_sheet = body.validate_structure(tol());
        assert_eq!(as_solid, as_sheet, "{name}");
        assert_eq!(as_solid, Ok(()), "{name}");
    }
}

#[test]
fn without_a_free_halfedge_validate_gives_one_answer_for_both_kinds() {
    for (name, mut body, free) in bodies() {
        if free != 0 {
            continue;
        }
        body.set_kind(BodyKind::Solid);
        let as_solid = body.validate(tol());
        body.set_kind(BodyKind::Sheet);
        let as_sheet = body.validate(tol());
        assert_eq!(as_solid, as_sheet, "{name}");
        assert_eq!(as_solid, Ok(()), "{name}");
    }
}

#[test]
fn with_a_free_halfedge_a_sheet_is_as_before_and_a_solid_is_refused() {
    for (name, mut body, free) in bodies() {
        if free == 0 {
            continue;
        }
        body.set_kind(BodyKind::Sheet);
        // What validate gave before there was a kind check.
        assert_eq!(body.validate(tol()), Ok(()), "{name}");
        body.set_kind(BodyKind::Solid);
        let first = body.halfedges().get(first_free(&body)).unwrap().edge();
        assert_eq!(
            body.validate(tol()),
            Err(free_edge_fault(Entity::Edge(first))),
            "{name}"
        );
    }
}

// ---------------------------------------------------------------- 4. records

#[test]
fn the_kind_goes_into_a_record_and_comes_back_for_both_kinds_open_and_closed() {
    for kind in [BodyKind::Solid, BodyKind::Sheet] {
        for table in [open_square(), closed_square()] {
            let table = table.of_kind(kind);
            let hand = table.record();
            assert_eq!(hand.kind, kind);
            let loaded = body(&hand);
            assert_eq!(loaded.kind(), hand.kind);
            let saved = loaded.record().unwrap();
            assert_eq!(saved.kind, kind);
            // The hand table is exact in every curve, so it is the identity.
            assert_eq!(saved, hand);
            let again = body(&saved);
            assert_eq!(again.kind(), kind);
            assert_eq!(again.record().unwrap(), saved);
        }
        let mut record = disc();
        record.kind = kind;
        let loaded = body(&record);
        assert_eq!(loaded.kind(), kind);
        let saved = loaded.record().unwrap();
        assert_eq!(saved.kind, kind);
        assert_eq!(body(&saved).record().unwrap(), saved);
    }
}

#[test]
fn a_body_from_test_bodies_saves_and_loads_its_kind() {
    for kind in [BodyKind::Solid, BodyKind::Sheet] {
        let mut made = small_block();
        made.set_kind(kind);
        let saved = made.record().unwrap();
        assert_eq!(saved.kind, kind);
        let loaded = body(&saved);
        assert_eq!(loaded.kind(), kind);
        assert_eq!(loaded.record().unwrap(), saved);
    }
}

#[test]
fn an_open_solid_loads_without_error() {
    let record = open_square().of_kind(BodyKind::Solid).record();
    let loaded = load(&record).expect("an open solid loads");
    assert_eq!(loaded.kind(), BodyKind::Solid);
    assert_eq!(free_count(&loaded), 4);
    // Loading checked the structure, not the kind.
    assert_eq!(loaded.validate_structure(tol()), Ok(()));
    assert!(loaded.validate(tol()).is_err());
    assert!(load(&disc()).is_ok());
}

// ---------------------------------------------------------------- 5. set_kind

#[test]
fn set_kind_changes_nothing_but_the_kind() {
    for mut made in [
        body(&open_square().record()),
        body(&closed_square().record()),
        body(&disc()),
        small_block(),
        small_cylinder(),
    ] {
        let original = made.record().unwrap();
        assert_eq!(original.kind, BodyKind::Solid);
        made.set_kind(BodyKind::Sheet);
        assert_eq!(made.kind(), BodyKind::Sheet);
        let mut expected = original.clone();
        expected.kind = BodyKind::Sheet;
        assert_eq!(made.record().unwrap(), expected);
        made.set_kind(BodyKind::Solid);
        assert_eq!(made.kind(), BodyKind::Solid);
        assert_eq!(made.record().unwrap(), original);
        // Setting the kind it has is no change.
        made.set_kind(BodyKind::Solid);
        assert_eq!(made.record().unwrap(), original);
    }
}

#[test]
fn set_kind_never_refuses_a_solid_with_a_gap() {
    let mut made = body(&open_square().of_kind(BodyKind::Sheet).record());
    made.set_kind(BodyKind::Solid);
    assert_eq!(made.kind(), BodyKind::Solid);
    assert_eq!(free_count(&made), 4);
}

// ---------------------------------------------------------------- 6. operators keep the kind

#[test]
fn the_face_operators_keep_the_kind_on_success_and_on_refusal() {
    for kind in [BodyKind::Solid, BodyKind::Sheet] {
        let mut made = small_block();
        made.set_kind(kind);
        let lid = top(&made);
        let capture = Capture::of(&made, lid);

        let freed = made.remove_face(lid).unwrap();
        assert_eq!(made.kind(), kind);
        // The face is gone: a refusal.
        assert!(made.remove_face(lid).is_err());
        assert_eq!(made.kind(), kind);

        let cap = made.cap_boundary(freed, capture.geometry()).unwrap();
        assert_eq!(made.kind(), kind);
        // The halfedge is on a loop now: a refusal.
        assert_eq!(
            made.cap_boundary(freed, capture.geometry()),
            Err(TopologyError::NotFreeHalfEdge)
        );
        assert_eq!(made.kind(), kind);

        made.set_face_sense(cap, capture.sense).unwrap();
        assert_eq!(made.kind(), kind);

        made.remove_faces(&[cap]).unwrap();
        assert_eq!(made.kind(), kind);
        // The face is gone: a refusal from each.
        assert!(made.remove_faces(&[cap]).is_err());
        assert_eq!(made.kind(), kind);
        assert!(made.set_face_sense(cap, true).is_err());
        assert_eq!(made.kind(), kind);
    }
}

#[test]
fn an_euler_operator_keeps_the_kind_on_success_and_on_refusal() {
    for kind in [BodyKind::Solid, BodyKind::Sheet] {
        let mut made = small_block();
        made.set_kind(kind);
        let at = first_halfedge(&made);
        let from = made
            .vertices()
            .get(made.halfedges().get(at).unwrap().origin())
            .unwrap()
            .position();
        let to = Point3::new(from.x, from.y, from.z + 1.0);
        made.make_edge_vertex(Corner::Before(at), to, edge_between(from, to))
            .unwrap();
        assert_eq!(made.kind(), kind);

        // A position that is not finite is a refusal.
        let bad = Point3::new(f64::NAN, 0.0, 0.0);
        assert_eq!(
            made.make_edge_vertex(Corner::Before(at), bad, edge_between(from, to)),
            Err(TopologyError::NonFinitePosition)
        );
        assert_eq!(made.kind(), kind);
    }
}

fn first_halfedge(body: &Body) -> Handle<HalfEdge> {
    body.halfedges().iter().next().map(|(he, _)| he).unwrap()
}

// ---------------------------------------------------------------- 7. an open box

/// The open box at one size: the checks of the plan, with the edge named
/// being one of the four the removal freed.
fn check_an_open_box(size: f64) {
    let mut made = sized_block(size);
    let lid = top(&made);
    let capture = Capture::of(&made, lid);
    assert!(capture.sense, "the top of a block points out");

    let freed = made.remove_face(lid).unwrap();
    assert_eq!(free_count(&made), 4, "size {size}");
    let cycle_edges: Vec<_> = cycle(&made, freed)
        .into_iter()
        .map(|he| made.halfedges().get(he).unwrap().edge())
        .collect();
    assert_eq!(cycle_edges.len(), 4);

    // As a solid: the edge of the first free halfedge in storage order, which
    // is one of the four the removal freed.
    assert_eq!(made.kind(), BodyKind::Solid);
    let first = made.halfedges().get(first_free(&made)).unwrap().edge();
    assert!(cycle_edges.contains(&first), "size {size}");
    assert_eq!(made.validate_structure(tol()), Ok(()), "size {size}");
    assert_eq!(
        made.validate(tol()),
        Err(free_edge_fault(Entity::Edge(first))),
        "size {size}"
    );

    // As a sheet: Ok.
    made.set_kind(BodyKind::Sheet);
    assert_eq!(made.validate(tol()), Ok(()), "size {size}");

    // Capped again, with the sense it had, it is a solid again.
    let cap = made.cap_boundary(freed, capture.geometry()).unwrap();
    made.set_face_sense(cap, capture.sense).unwrap();
    made.set_kind(BodyKind::Solid);
    assert_eq!(free_count(&made), 0, "size {size}");
    assert_eq!(made.validate(tol()), Ok(()), "size {size}");
}

#[test]
fn an_open_box_is_refused_as_a_solid_accepted_as_a_sheet_and_closed_again_by_a_cap() {
    check_an_open_box(2.0);
}

#[test]
fn the_check_is_topological_at_the_smallest_and_the_largest_size() {
    // The tolerance itself is the smallest size at world(); MAX_MM the largest.
    check_an_open_box(tol().linear());
    check_an_open_box(MAX_MM);
}

#[test]
fn an_open_cylinder_with_one_free_halfedge_is_refused_as_a_solid_only() {
    let (_, mut tube, free) = bodies().remove(7);
    assert_eq!(free, 1);
    let first = tube.halfedges().get(first_free(&tube)).unwrap().edge();
    assert_eq!(
        tube.validate(tol()),
        Err(free_edge_fault(Entity::Edge(first)))
    );
    tube.set_kind(BodyKind::Sheet);
    assert_eq!(tube.validate(tol()), Ok(()));
}

// ---------------------------------------------------------------- 9. display

#[test]
fn the_error_says_a_side_has_no_face_but_the_body_is_a_solid() {
    let solid = body(&open_square().record());
    let error = solid.validate(tol()).unwrap_err();
    let text = error.to_string();
    assert!(
        text.contains("has a side with no face, but the body is a solid"),
        "{text}"
    );
    // The text follows the entity, as every other one does.
    assert!(text.ends_with("has a side with no face, but the body is a solid"));
    assert!(text.starts_with("Edge("), "{text}");
}

// ---------------------------------------------------------------- 8. JSON

#[cfg(feature = "serde")]
mod json {
    use super::*;
    use std::path::PathBuf;

    /// `"last_id":600` is the highest ID of both squares: the shell, s(0).
    const HEAD: &str = r#"{"last_id":600,"#;

    fn text(record: &BodyRecord) -> String {
        serde_json::to_string(record).unwrap()
    }

    /// Whether the record's own object has a `kind` key. Curves, p-curves and
    /// surfaces carry a `"kind"` tag of their own, so the text is not searched.
    fn has_kind_key(text: &str) -> bool {
        let value: serde_json::Value = serde_json::from_str(text).unwrap();
        value.as_object().unwrap().contains_key("kind")
    }

    fn fixtures() -> Vec<(String, String)> {
        let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("examples/data");
        let mut all: Vec<_> = std::fs::read_dir(&dir)
            .unwrap()
            .map(|entry| entry.unwrap().path())
            .filter(|path| path.extension().is_some_and(|x| x == "json"))
            .map(|path| {
                let name = path.file_stem().unwrap().to_string_lossy().into_owned();
                (name, std::fs::read_to_string(&path).unwrap())
            })
            .collect();
        all.sort();
        // The six fixtures there are: square_sheet, square_sheet_split, box,
        // cylinder, two_sided_square, two_sided_square_split.
        assert_eq!(all.len(), 6);
        all
    }

    #[test]
    fn a_solid_has_no_kind_key_and_its_text_is_the_text_without_the_field() {
        for table in [open_square(), closed_square()] {
            let solid = text(&table.of_kind(BodyKind::Solid).record());
            assert!(!has_kind_key(&solid), "{solid}");
            assert!(solid.starts_with(HEAD));
            // The sheet is the same text with the key put in second.
            let sheet = text(&table.of_kind(BodyKind::Sheet).record());
            assert_eq!(sheet.replacen(r#""kind":"Sheet","#, "", 1), solid);
        }
        let solid = text(&disc());
        assert!(!has_kind_key(&solid));
        let mut sheet = disc();
        sheet.kind = BodyKind::Sheet;
        assert_eq!(text(&sheet).replacen(r#""kind":"Sheet","#, "", 1), solid);
    }

    #[test]
    fn every_fixture_loads_with_its_kind_and_is_written_back_byte_for_byte() {
        for (name, original) in fixtures() {
            // The two one-sided squares are sheets; every other file is from
            // before kinds, or is a solid, and has no kind key.
            let (kind, key) = if name.starts_with("square_sheet") {
                (BodyKind::Sheet, true)
            } else {
                (BodyKind::Solid, false)
            };
            let record: BodyRecord = serde_json::from_str(&original).unwrap();
            assert_eq!(record.kind, kind, "{name}");
            assert_eq!(has_kind_key(&original), key, "{name}");
            // The examples write pretty JSON ending in a newline.
            let written = serde_json::to_string_pretty(&record).unwrap() + "\n";
            assert_eq!(written, original, "{name}");
            // And through a body.
            let loaded = body(&record);
            assert_eq!(loaded.kind(), kind, "{name}");
            let saved = serde_json::to_string(&loaded.record().unwrap()).unwrap();
            assert_eq!(has_kind_key(&saved), key, "{name}");
        }
    }

    #[test]
    fn a_sheet_writes_its_kind_second() {
        let sheet = open_square().of_kind(BodyKind::Sheet).record();
        let written = text(&sheet);
        assert!(
            written.starts_with(r#"{"last_id":600,"kind":"Sheet","vertices":["#),
            "{written}"
        );
        let value: serde_json::Value = serde_json::from_str(&written).unwrap();
        assert_eq!(value["kind"], "Sheet");
        let pretty = serde_json::to_string_pretty(&sheet).unwrap();
        assert!(pretty.contains("\"kind\": \"Sheet\""));
    }

    #[test]
    fn a_sheet_round_trips_through_json_and_through_a_body() {
        for table in [open_square(), closed_square()] {
            let sheet = table.of_kind(BodyKind::Sheet).record();
            let read: BodyRecord = serde_json::from_str(&text(&sheet)).unwrap();
            assert_eq!(read, sheet);
            assert_eq!(read.kind, BodyKind::Sheet);
            assert_eq!(body(&read).kind(), BodyKind::Sheet);
            assert_eq!(body(&read).record().unwrap(), sheet);
        }
    }

    #[test]
    fn a_record_without_the_key_loads_as_a_solid() {
        let sheet = text(&open_square().of_kind(BodyKind::Sheet).record());
        let without = sheet.replacen(r#""kind":"Sheet","#, "", 1);
        assert!(!has_kind_key(&without));
        let read: BodyRecord = serde_json::from_str(&without).unwrap();
        assert_eq!(read.kind, BodyKind::Solid);
        assert_eq!(read, open_square().record());
        assert_eq!(body(&read).kind(), BodyKind::Solid);
    }

    #[test]
    fn an_explicit_solid_loads_as_a_solid_and_is_not_written_back() {
        let solid = text(&open_square().record());
        let explicit = solid.replacen(HEAD, r#"{"last_id":600,"kind":"Solid","#, 1);
        assert_ne!(explicit, solid);
        let read: BodyRecord = serde_json::from_str(&explicit).unwrap();
        assert_eq!(read.kind, BodyKind::Solid);
        assert_eq!(text(&read), solid);
    }

    #[test]
    fn any_other_spelling_of_the_kind_is_a_serde_error() {
        let solid = text(&open_square().record());
        for bad in [
            r#""sheet""#,
            r#""Wire""#,
            "null",
            "0",
            r#""""#,
            r#""SHEET""#,
        ] {
            let wrong = solid.replacen(HEAD, &format!(r#"{{"last_id":600,"kind":{bad},"#), 1);
            assert!(
                serde_json::from_str::<BodyRecord>(&wrong).is_err(),
                "kind {bad}"
            );
        }
    }
}
