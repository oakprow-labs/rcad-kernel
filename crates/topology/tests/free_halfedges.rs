//! Free halfedges in records and in `validate_structure`, on records written
//! by hand. Every table below was worked out on paper, and every count in a
//! test is a number written down there, not one read back from the body.

use geometry::{Line, Line2, ParameterRange, Point2, Point3, Vector2, Vector3};
use numeric::Tolerance;
use rcad_topology::{
    Body, BodyKind, BodyRecord, BoundaryRecord, Corner, EdgeGeometry, EdgeRecord, Entity,
    FaceRecord, Fault, HalfEdgeRecord, IdSource, LoadError, LoopRecord, ShellRecord, StableId,
    TopologyError, ValidationError, VertexRecord,
};
use records::{Curve2Record, CurveRecord, FrameRecord, RangeRecord, SurfaceRecord};
use std::sync::Arc;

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

/// Two disjoint squares, one in each of `shells`.
fn two_squares(shells: &[&[usize]]) -> Table {
    Table::new(
        8,
        &[0, 1, 2, 3, 1, 2, 3, 0, 4, 5, 6, 7, 5, 6, 7, 4],
        &[4, 5, 6, 7, 0, 1, 2, 3, 12, 13, 14, 15, 8, 9, 10, 11],
        &[&[0, 1, 2, 3], &[8, 9, 10, 11]],
        &[&[4, 7, 6, 5], &[12, 15, 14, 13]],
        shells,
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

/// The square with two opposite corners joined into vertex 0, where two free
/// halfedges then start. They can be linked as one cycle or as two.
fn folded_square(free: &[&[usize]]) -> Table {
    Table::new(
        3,
        &[0, 1, 0, 2, 1, 0, 2, 0],
        &[4, 5, 6, 7, 0, 1, 2, 3],
        &[&[0, 1, 2, 3]],
        free,
        &[&[0]],
    )
}

/// A rectangle with sides glued as `(1, y) ~ (0, 1 - y)`.
fn mobius() -> Table {
    Table::new(
        2,
        &[0, 1, 0, 1, 1, 1],
        &[4, 3, 5, 1, 0, 2],
        &[&[0, 1, 2, 3]],
        &[&[4, 5]],
        &[&[0]],
    )
}

/// Two triangles in two shells. With `shared` they have a vertex in common
/// (vertex 0), and two free halfedges start there.
fn triangles(shared: bool) -> Table {
    let other = if shared { 0 } else { 5 };
    Table::new(
        if shared { 5 } else { 6 },
        &[0, 1, 2, other, 3, 4, 1, 2, 0, 3, 4, other],
        &[6, 7, 8, 9, 10, 11, 0, 1, 2, 3, 4, 5],
        &[&[0, 1, 2], &[3, 4, 5]],
        &[&[6, 8, 7], &[9, 11, 10]],
        &[&[0], &[1]],
    )
}

fn load(record: &BodyRecord) -> Result<Body, LoadError> {
    Body::from_record(record, IdSource::new(), tolerance())
}

/// The body, which must load.
fn body(table: &Table) -> Body {
    match load(&table.record()) {
        Ok(body) => body,
        Err(error) => panic!("expected a body, got {error}"),
    }
}

/// What `validate_structure` finds wrong with a record. A body that failed to
/// load has no handles, so tests take the handle of an entity from a valid
/// body with the same IDs: handles come from inserting in record order.
fn refused(record: &BodyRecord) -> ValidationError {
    match load(record) {
        Err(LoadError::Invalid(error)) => error,
        Err(error) => panic!("expected an invalid body, got {error}"),
        Ok(_) => panic!("expected an invalid body, got a body"),
    }
}

fn halfedge(like: &Table, i: usize) -> Entity {
    Entity::HalfEdge(body(like).halfedges().handle(h(i)).unwrap())
}

/// The sum of the Euler-Poincare formula, for a shell with these counts and
/// no handles.
fn euler(v: i64, e: i64, f: i64, b: i64, l: i64) -> i64 {
    v - e + f + b - (l - f) - 2
}

/// The counts that were written down, against the body's.
fn assert_counts(body: &Body, v: usize, e: usize, f: usize, l: usize, halfedges: usize) {
    assert_eq!(body.vertices().len(), v, "vertices");
    assert_eq!(body.edges().len(), e, "edges");
    assert_eq!(body.faces().len(), f, "faces");
    assert_eq!(body.loops().len(), l, "loops");
    assert_eq!(body.halfedges().len(), halfedges, "halfedges");
}

/// Which halfedges, by index, have no loop.
fn free_ones(body: &Body, count: usize) -> Vec<usize> {
    (0..count)
        .filter(|&i| {
            let handle = body.halfedges().handle(h(i)).unwrap();
            let halfedge = body.halfedges().get(handle).unwrap();
            // A halfedge has a loop exactly when it has a p-curve.
            assert_eq!(
                halfedge.parent_loop().is_none(),
                halfedge.pcurve().is_none()
            );
            halfedge.parent_loop().is_none()
        })
        .collect()
}

/// Everything a record says except the curves, which come back within a
/// tolerance and are not what these tests are about.
fn assert_same_links(a: &BodyRecord, b: &BodyRecord) {
    assert_eq!(a.vertices, b.vertices);
    assert_eq!(a.halfedges, b.halfedges);
    assert_eq!(a.loops, b.loops);
    assert_eq!(a.shells, b.shells);
    let edges = |r: &BodyRecord| -> Vec<_> { r.edges.iter().map(|e| (e.id, e.halfedge)).collect() };
    assert_eq!(edges(a), edges(b));
    let faces = |r: &BodyRecord| -> Vec<_> {
        r.faces
            .iter()
            .map(|f| (f.id, f.shell, f.outer, f.inner.clone(), f.same_sense))
            .collect()
    };
    assert_eq!(faces(a), faces(b));
}

// What a record may hold.

#[test]
fn a_record_with_a_loop_and_a_pcurve_everywhere_loads_and_saves_back() {
    let table = cube(true);
    let record = table.record();
    let body = body(&table);
    assert_same_links(&body.record().unwrap(), &record);
    assert_counts(&body, 8, 12, 6, 6, 24);
    assert!(free_ones(&body, 24).is_empty());
}

#[test]
fn a_loop_without_a_pcurve_is_refused() {
    for k in [0, 23] {
        let mut record = cube(true).record();
        record.halfedges[k].pcurve = None;
        assert_eq!(
            load(&record).err(),
            Some(LoadError::LoopWithoutPcurve(h(k)))
        );
    }
}

#[test]
fn a_pcurve_without_a_loop_is_refused() {
    for k in [0, 23] {
        let mut record = cube(true).record();
        record.halfedges[k].parent_loop = None;
        assert_eq!(
            load(&record).err(),
            Some(LoadError::PcurveWithoutLoop(h(k)))
        );
    }
}

#[test]
fn a_halfedge_side_is_checked_before_what_follows() {
    let ids = IdSource::new();
    let refuse = |record: &BodyRecord| Body::from_record(record, ids.clone(), tolerance()).err();

    // A loop that nothing has, and no p-curve: not `UnknownId`.
    let mut record = cube(true).record();
    record.halfedges[5].parent_loop = Some(id(9999));
    record.halfedges[5].pcurve = None;
    assert_eq!(refuse(&record), Some(LoadError::LoopWithoutPcurve(h(5))));

    // No loop, and a p-curve that `Line2::new` refuses: not `Geometry`.
    let mut record = cube(true).record();
    record.halfedges[5].parent_loop = None;
    record.halfedges[5].pcurve = Some(Curve2Record::Line2 {
        origin: Point2::new(0.0, 0.0),
        velocity: Vector2::new(0.0, 0.0),
        domain: RangeRecord {
            start: 0.0,
            end: 1.0,
        },
    });
    assert_eq!(refuse(&record), Some(LoadError::PcurveWithoutLoop(h(5))));

    // Two bad halfedges: the first in the record.
    let mut record = cube(true).record();
    record.halfedges[10].pcurve = None;
    record.halfedges[3].pcurve = None;
    assert_eq!(refuse(&record), Some(LoadError::LoopWithoutPcurve(h(3))));

    // And the source is as it was.
    assert_eq!(ids.last(), None);
}

#[cfg(feature = "serde")]
mod json {
    use super::*;
    use serde_json::Value;

    fn halfedge_keys(value: &Value, k: usize) -> Vec<String> {
        let object = value["halfedges"][k].as_object().unwrap();
        let mut keys: Vec<_> = object.keys().cloned().collect();
        keys.sort();
        keys
    }

    #[test]
    fn a_free_halfedge_has_no_loop_or_pcurve_in_json() {
        let record = square().record();
        let text = serde_json::to_string(&record).unwrap();
        let value: Value = serde_json::from_str(&text).unwrap();
        let mut bare = ["edge", "id", "next", "origin", "prev", "twin"].map(String::from);
        bare.sort();
        assert_eq!(halfedge_keys(&value, 4), bare);
        let mut full = bare.to_vec();
        full.extend(["parent_loop", "pcurve"].map(String::from));
        full.sort();
        assert_eq!(halfedge_keys(&value, 0), full);
        let back: BodyRecord = serde_json::from_str(&text).unwrap();
        assert_eq!(back, record);
    }

    #[test]
    fn half_a_side_in_json_is_refused_on_loading() {
        let text = serde_json::to_string(&square().record()).unwrap();
        let broken = |key: &str| -> BodyRecord {
            let mut value: Value = serde_json::from_str(&text).unwrap();
            value["halfedges"][0].as_object_mut().unwrap().remove(key);
            serde_json::from_value(value).unwrap()
        };
        assert_eq!(
            load(&broken("pcurve")).err(),
            Some(LoadError::LoopWithoutPcurve(h(0)))
        );
        assert_eq!(
            load(&broken("parent_loop")).err(),
            Some(LoadError::PcurveWithoutLoop(h(0)))
        );
    }
}

// The rules.

#[test]
fn an_open_square_is_a_valid_body() {
    let table = square();
    let body = body(&table);
    assert_counts(&body, 4, 4, 1, 1, 8);
    assert_eq!(euler(4, 4, 1, 1, 1), 0);
    assert_eq!(free_ones(&body, 8), [4, 5, 6, 7]);
    assert_same_links(&body.record().unwrap(), &table.record());
}

#[test]
fn an_annulus_of_two_faces_has_two_boundaries() {
    let table = annulus();
    let body = body(&table);
    assert_counts(&body, 4, 6, 2, 2, 12);
    assert_eq!(euler(4, 6, 2, 2, 2), 0);
    assert_eq!(free_ones(&body, 12), [8, 9, 10, 11]);
    assert_same_links(&body.record().unwrap(), &table.record());
}

#[test]
fn a_tube_has_two_boundaries_of_one_halfedge_each() {
    let table = tube();
    let body = body(&table);
    assert_counts(&body, 2, 3, 1, 1, 6);
    assert_eq!(euler(2, 3, 1, 2, 1), 0);
    assert_eq!(free_ones(&body, 6), [4, 5]);
    for k in [4, 5] {
        let handle = body.halfedges().handle(h(k)).unwrap();
        let halfedge = body.halfedges().get(handle).unwrap();
        assert_eq!(halfedge.next(), handle);
        assert_eq!(halfedge.prev(), handle);
    }
    assert_same_links(&body.record().unwrap(), &table.record());
}

#[test]
fn a_box_with_a_face_missing_has_one_boundary() {
    let table = cube(false);
    let body = body(&table);
    assert_counts(&body, 8, 12, 5, 5, 24);
    assert_eq!(euler(8, 12, 5, 1, 5), 0);
    assert_eq!(free_ones(&body, 24), [20, 21, 22, 23]);
    assert_same_links(&body.record().unwrap(), &table.record());
    // With its top, the same twelve edges and no boundary.
    assert_eq!(euler(8, 12, 6, 0, 6), 0);
}

// The second square becomes a hole in the first one's face.
#[test]
fn a_plate_with_a_hole_has_two_boundaries() {
    let mut record = two_squares(&[&[0, 1]]).record();
    record.faces.pop();
    record.faces[0].inner = vec![l(1)];
    record.loops[1].face = f(0);
    record.shells[0].faces = vec![f(0)];
    let body = load(&record).unwrap();
    assert_counts(&body, 8, 8, 1, 2, 16);
    assert_eq!(euler(8, 8, 1, 2, 2), 0);
    assert_same_links(&body.record().unwrap(), &record);
}

// One handle takes 2 from the sum.
#[test]
fn a_shell_may_have_a_handle_and_a_boundary() {
    let body = body(&punctured_torus());
    assert_counts(&body, 4, 6, 1, 1, 12);
    assert_eq!(euler(4, 6, 1, 1, 1), -2);
    assert_eq!(free_ones(&body, 12), [8, 9, 10, 11]);
}

#[test]
fn a_vertex_and_an_edge_may_refer_to_their_free_halfedge() {
    let mut record = square().record();
    for (vertex, free) in [(0, 7), (1, 4), (2, 5), (3, 6)] {
        record.vertices[vertex].outgoing = Some(h(free));
    }
    for (edge, free) in [(0, 4), (1, 5), (2, 6), (3, 7)] {
        record.edges[edge].halfedge = h(free);
    }
    let body = load(&record).unwrap();
    assert_same_links(&body.record().unwrap(), &record);
}

#[test]
fn each_shell_counts_its_own_boundaries() {
    let table = two_squares(&[&[0], &[1]]);
    let body = body(&table);
    assert_counts(&body, 8, 8, 2, 2, 16);
    assert_eq!(body.shells().len(), 2);
    // Each shell is a square: `B = 1`, not 2.
    assert_eq!(euler(4, 4, 1, 1, 1), 0);
}

#[test]
fn two_squares_in_one_shell_fail_the_count() {
    let apart = two_squares(&[&[0], &[1]]);
    let shell = Entity::Shell(body(&apart).shells().handle(s(0)).unwrap());
    // V = 8, E = 8, F = 2, L = 2, B = 2 gives 2, which no number of handles
    // makes 0. Twice V + 2F + B is 28, and twice E + L + 2 is 24.
    assert_eq!(euler(8, 8, 2, 2, 2), 2);
    let record = two_squares(&[&[0, 1]]).record();
    let fault = Fault::EulerPoincare;
    assert_eq!(
        refused(&record),
        ValidationError {
            fault,
            entity: shell
        }
    );
}

// The vertex rule, at 0 (the closed box and the other tests of closed
// bodies), 1 (every vertex of the open square) and 2.
#[test]
fn two_free_halfedges_at_a_vertex_are_a_pinched_boundary() {
    let closed = body(&cube(true));
    assert!(free_ones(&closed, 24).is_empty());
    let apart = body(&triangles(false));
    assert_eq!(free_ones(&apart, 12), [6, 7, 8, 9, 10, 11]);

    let at = Entity::Vertex(apart.vertices().handle(v(0)).unwrap());
    let fault = Fault::PinchedBoundary;
    let record = triangles(true).record();
    assert_eq!(refused(&record), ValidationError { fault, entity: at });
}

// With two cycles the count holds (3 - 4 + 1 + 2 - 0 - 2 = 0) and the faces
// and openings round vertex 0 are a single fan, so only the rule about the
// vertex refuses it. With one cycle the sum is -1, which is half a handle.
#[test]
fn a_face_may_not_touch_itself_at_a_vertex() {
    let sound = body(&square());
    assert_eq!(euler(3, 4, 1, 2, 1), 0);
    assert_eq!(
        refused(&folded_square(&[&[4, 5], &[6, 7]]).record()),
        ValidationError {
            fault: Fault::PinchedBoundary,
            entity: Entity::Vertex(sound.vertices().handle(v(0)).unwrap()),
        }
    );
    assert_eq!(euler(3, 4, 1, 1, 1), -1);
    assert_eq!(
        refused(&folded_square(&[&[4, 7, 6, 5]]).record()),
        ValidationError {
            fault: Fault::EulerPoincare,
            entity: Entity::Shell(sound.shells().handle(s(0)).unwrap()),
        }
    );
}

#[test]
fn a_free_halfedge_must_be_followed_by_a_free_halfedge() {
    let mut record = square().record();
    record.halfedges[4].next = h(0);
    let fault = Fault::BoundaryNotClosed;
    let entity = halfedge(&square(), 4);
    assert_eq!(refused(&record), ValidationError { fault, entity });

    // With `prev` to match, and the free halfedges first in the record.
    let mut record = square().record();
    record.halfedges.rotate_left(4);
    let sound = load(&record).unwrap();
    let entity = Entity::HalfEdge(sound.halfedges().handle(h(4)).unwrap());
    record.halfedges[0].next = h(0);
    record.halfedges[4].prev = h(4);
    assert_eq!(refused(&record), ValidationError { fault, entity });
}

#[test]
fn a_free_cycle_must_agree_with_its_prev_links() {
    let mut record = square().record();
    record.halfedges[4].prev = h(6);
    // Reported at the halfedge whose `next` is 4 and is not 4's `prev`.
    let fault = Fault::BoundaryNotClosed;
    let entity = halfedge(&square(), 5);
    assert_eq!(refused(&record), ValidationError { fault, entity });
}

// 4 -> 7 -> 4 closes, and 6 -> 5 -> 4 runs into it.
#[test]
fn a_free_halfedge_must_be_on_the_cycle_it_runs_into() {
    let mut record = square().record();
    record.halfedges[7].next = h(4);
    let fault = Fault::BoundaryNotClosed;
    let entity = halfedge(&square(), 7);
    assert_eq!(refused(&record), ValidationError { fault, entity });
}

// Linked in the order of the loop beside it, which is the wrong way round.
#[test]
fn a_free_cycle_must_run_against_the_loop_beside_it() {
    let mut table = square();
    table.free = vec![vec![4, 5, 6, 7]];
    let fault = Fault::InconsistentWinding;
    let entity = halfedge(&square(), 4);
    assert_eq!(refused(&table.record()), ValidationError { fault, entity });
}

#[test]
fn a_loop_may_not_start_at_or_run_into_a_free_halfedge() {
    let expected = ValidationError {
        fault: Fault::LoopNotClosed,
        entity: halfedge(&square(), 4),
    };
    let mut starts = square().record();
    starts.loops[0].boundary = BoundaryRecord::HalfEdges(h(4));
    assert_eq!(refused(&starts), expected);
    let mut runs = square().record();
    runs.halfedges[0].next = h(4);
    assert_eq!(refused(&runs), expected);
}

#[test]
fn an_edge_with_two_free_sides_is_refused() {
    let mut table = square();
    table.vertices = 6;
    table.origins.extend([4, 5]);
    table.twins.extend([9, 8]);
    table.free.push(vec![8, 9]);
    let fault = Fault::WireEdge;
    let entity = halfedge(&two_squares(&[&[0], &[1]]), 8);
    assert_eq!(refused(&table.record()), ValidationError { fault, entity });
}

// Edge 0 has the free halfedge 8 as a third side, so the wire rule and the
// pairing rule both apply. The wire rule is checked first.
#[test]
fn a_wire_is_reported_before_the_winding_of_its_edge() {
    let mut table = square();
    table.vertices = 6;
    table.origins.extend([4, 5]);
    table.twins.extend([9, 8]);
    table.free.push(vec![8, 9]);
    let mut record = table.record();
    record.halfedges[8].edge = e(0);
    let fault = Fault::WireEdge;
    let entity = halfedge(&two_squares(&[&[0], &[1]]), 8);
    assert_eq!(refused(&record), ValidationError { fault, entity });
}

// Twin reciprocity is checked before the wire rule: halfedge 4 is free and
// its twin is another free halfedge that does not point back.
#[test]
fn a_free_twin_that_does_not_point_back_is_reported_before_a_wire() {
    // The free halfedges come first in storage, so halfedge 4 has handle 0.
    let mut record = square().record();
    record.halfedges.rotate_left(4);
    let sound = load(&record).unwrap();
    record.halfedges[0].twin = h(5);
    let fault = Fault::TwinNotReciprocal;
    let entity = Entity::HalfEdge(sound.halfedges().handle(h(4)).unwrap());
    assert_eq!(refused(&record), ValidationError { fault, entity });
}

#[test]
fn a_mobius_strip_cannot_be_paired() {
    let fault = Fault::InconsistentWinding;
    let entity = halfedge(&square(), 1);
    assert_eq!(
        refused(&mobius().record()),
        ValidationError { fault, entity }
    );
}

#[test]
fn operators_still_refuse_a_free_halfedge_of_a_loaded_body() {
    let table = square();
    let mut body = body(&table);
    let free = body.halfedges().handle(h(4)).unwrap();
    let line = Line::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(1.0, 0.0, 0.0),
        ParameterRange::new(0.0, 1.0).unwrap(),
        tolerance(),
    )
    .unwrap();
    let pcurve = Arc::new(
        Line2::new(
            Point2::new(0.0, 0.0),
            Vector2::new(1.0, 0.0),
            ParameterRange::new(0.0, 1.0).unwrap(),
        )
        .unwrap(),
    );
    let geometry = EdgeGeometry {
        curve: Arc::new(line),
        along: pcurve.clone(),
        against: pcurve,
    };
    let away = Point3::new(9.0, 9.0, 0.0);
    assert_eq!(
        body.make_edge_vertex(Corner::Before(free), away, geometry),
        Err(TopologyError::FreeHalfEdge)
    );
    assert_eq!(
        body.kill_edge_vertex(free),
        Err(TopologyError::FreeHalfEdge)
    );
    assert_same_links(&body.record().unwrap(), &table.record());
}
