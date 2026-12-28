//! What each operator of `Body` does to parent records (P5-6a): an entity that
//! stays keeps its list, one that goes takes its record with it, one that is
//! made has none, and a refused operation changes nothing. No operator writes
//! a list of its own. Copies and `renew_id` are in `parents.rs`.

use geometry::{
    Curve, Frame, Line, Line2, Plane, Point2, Point3, RigidTransform, Surface, Vector2, Vector3,
};
use numeric::Tolerance;
use rcad_topology::{
    Body, BodyRecord, Corner, EdgeGeometry, Entity, HalfEdge, Handle, IdSource, ParentsRecord,
    StableId, TopologyError,
};
use std::collections::BTreeSet;
use std::sync::Arc;
use test_bodies::{block, world};

fn tol() -> Tolerance {
    Tolerance::default()
}

fn id(n: u64) -> StableId {
    StableId::new(n).unwrap()
}

fn sample() -> Body {
    block([2.0, 3.0, 5.0], &world(), tol()).unwrap().body
}

fn entities(body: &Body) -> Vec<(Entity, StableId)> {
    let mut all = Vec::new();
    macro_rules! each {
        ($store:ident, $kind:ident) => {
            for (h, _) in body.$store().iter() {
                all.push((Entity::$kind(h), body.$store().id(h).unwrap()));
            }
        };
    }
    each!(vertices, Vertex);
    each!(halfedges, HalfEdge);
    each!(edges, Edge);
    each!(loops, Loop);
    each!(faces, Face);
    each!(shells, Shell);
    all
}

fn ids(body: &Body) -> BTreeSet<StableId> {
    entities(body).into_iter().map(|(_, id)| id).collect()
}

/// Gives every entity two parents of its own, and returns what was saved.
fn mark(body: &mut Body) -> Vec<ParentsRecord> {
    for (entity, own) in entities(body) {
        let list = [id(2_000_000 + own.get()), id(1_000_000 + own.get())];
        body.set_parents(entity, &list).unwrap();
    }
    body.record().unwrap().parents
}

/// Runs `op` on a body with every entity marked, and checks that the records
/// afterwards are exactly those of the entities that stayed, that `gone`
/// entities went and `made` appeared.
fn follows<R>(
    body: &mut Body,
    gone: usize,
    made: usize,
    op: impl FnOnce(&mut Body) -> Result<R, TopologyError>,
) -> R {
    let marks = mark(body);
    let before = ids(body);
    let result = op(body).unwrap();
    let after = ids(body);
    assert_eq!(before.difference(&after).count(), gone, "entities gone");
    assert_eq!(after.difference(&before).count(), made, "entities made");
    let stayed: Vec<_> = marks
        .into_iter()
        .filter(|record| after.contains(&record.id))
        .collect();
    assert_eq!(body.record().unwrap().parents, stayed);
    result
}

/// The record without the last ID given out, which a failed operation does not
/// give back.
fn entities_saved(body: &Body) -> BodyRecord {
    let mut record = body.record().unwrap();
    record.last_id = None;
    record
}

fn refused<R: std::fmt::Debug>(
    body: &mut Body,
    expected: TopologyError,
    op: impl FnOnce(&mut Body) -> Result<R, TopologyError>,
) {
    mark(body);
    let before = entities_saved(body);
    assert_eq!(op(body).unwrap_err(), expected);
    assert_eq!(entities_saved(body), before);
}

fn twin(body: &Body, h: Handle<HalfEdge>) -> Handle<HalfEdge> {
    body.halfedges().get(h).unwrap().twin()
}

fn height(body: &Body, h: Handle<HalfEdge>) -> f64 {
    let origin = body.halfedges().get(h).unwrap().origin();
    body.vertices().get(origin).unwrap().position().z
}

fn plane() -> Arc<dyn Surface + Send + Sync> {
    let side = geometry::ParameterRange::new(-100.0, 100.0).unwrap();
    let z = Vector3::new(0.0, 0.0, 1.0);
    let x = Vector3::new(1.0, 0.0, 0.0);
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), z, x, tol()).unwrap();
    Arc::new(Plane::new(frame, side, side, tol()).unwrap())
}

const A: Point3 = Point3::new(0.0, 0.0, 0.0);
const B: Point3 = Point3::new(1.0, 0.0, 0.0);
const C: Point3 = Point3::new(1.0, 1.0, 0.0);

/// A straight edge in `z = 0`. Its curves are for the operators only, which
/// check no geometry.
fn segment(from: Point3, to: Point3) -> EdgeGeometry {
    let line = Line::between(from, to, tol()).unwrap();
    let direction = (to - from).normalized().unwrap();
    let pcurve = Arc::new(
        Line2::new(
            Point2::new(from.x, from.y),
            Vector2::new(direction.x, direction.y),
            line.domain(),
        )
        .unwrap(),
    );
    EdgeGeometry {
        curve: Arc::new(line),
        along: pcurve.clone(),
        against: pcurve,
    }
}

/// The first edge of a block, its ends, and geometry for its two halves.
fn split_first_edge(body: &mut Body) -> Result<Handle<HalfEdge>, TopologyError> {
    let (edge, data) = body.edges().iter().next().unwrap();
    let curve = data.curve();
    let domain = curve.domain();
    let [a, b] = [domain.start(), domain.end()].map(|t| curve.evaluate(t).unwrap());
    let middle = a + (b - a) * 0.5;
    body.split_edge_make_vertex(edge, middle, segment_in(a, middle), segment_in(middle, b))
}

/// As [`segment`], for an edge that need not lie in `z = 0`.
fn segment_in(from: Point3, to: Point3) -> EdgeGeometry {
    let line = Line::between(from, to, tol()).unwrap();
    let flat = Point2::new(0.0, 0.0);
    let pcurve = Arc::new(Line2::new(flat, Vector2::new(1.0, 0.0), line.domain()).unwrap());
    EdgeGeometry {
        curve: Arc::new(line),
        along: pcurve.clone(),
        against: pcurve,
    }
}

#[test]
fn splitting_an_edge_drops_its_record_and_the_halves_have_none() {
    let mut body = sample();
    // The edge and its two halfedges go; a vertex, two edges and four
    // halfedges are made.
    follows(&mut body, 3, 7, split_first_edge);
}

#[test]
fn joining_two_edges_drops_their_records_and_the_vertexs() {
    let mut body = sample();
    let second = split_first_edge(&mut body).unwrap();
    let first = body.halfedges().get(second).unwrap().prev();
    let ends = [first, twin(&body, second)].map(|h| {
        let origin = body.halfedges().get(h).unwrap().origin();
        body.vertices().get(origin).unwrap().position()
    });
    follows(&mut body, 7, 3, |body| {
        body.join_edges_kill_vertex(second, segment_in(ends[0], ends[1]))
    });
}

#[test]
fn inverting_keeps_every_record() {
    let mut body = sample();
    follows(&mut body, 0, 0, Body::invert);
}

#[test]
fn moving_keeps_every_record() {
    let mut body = sample();
    let z = Vector3::new(0.0, 0.0, 1.0);
    let x = Vector3::new(0.0, 1.0, 0.0);
    let to = Frame::new(Point3::new(4.0, 5.0, 6.0), z, x, tol()).unwrap();
    follows(&mut body, 0, 0, |body| {
        body.transform(&RigidTransform::new(to), tol())
    });
}

#[test]
fn removing_a_face_and_capping_it_again_gives_the_new_face_none() {
    let mut body = sample();
    let (face, _) = body.faces().iter().next().unwrap();
    let surface = plane();
    let boundary = follows(&mut body, 2, 0, |body| body.remove_face(face));
    let mut pcurves = Vec::new();
    let mut at = boundary;
    loop {
        pcurves.push(segment(A, B).along);
        at = body.halfedges().get(at).unwrap().next();
        if at == boundary {
            break;
        }
    }
    follows(&mut body, 0, 2, |body| {
        body.cap_boundary(boundary, rcad_topology::FaceGeometry { surface, pcurves })
    });
}

/// The faces of a block whose vertices are not all at one height.
fn sides(body: &Body) -> Vec<Handle<rcad_topology::Face>> {
    body.faces()
        .iter()
        .filter(|(_, face)| {
            let outer = body.loops().get(face.outer_loop()).unwrap();
            let rcad_topology::LoopBoundary::HalfEdges(first) = outer.boundary() else {
                return false;
            };
            let second = body.halfedges().get(first).unwrap().next();
            let third = body.halfedges().get(second).unwrap().next();
            height(body, first) != height(body, second)
                || height(body, second) != height(body, third)
        })
        .map(|(handle, _)| handle)
        .collect()
}

/// A block without its four sides: two one-faced shells.
fn two_sheets() -> Body {
    let mut body = sample();
    let sides = sides(&body);
    body.remove_faces(&sides).unwrap();
    body
}

#[test]
fn removing_faces_that_split_the_shell_gives_the_new_shell_none() {
    let mut body = sample();
    let sides = sides(&body);
    assert_eq!(sides.len(), 4);
    // Four faces, four loops, four upright edges and their halfedges go.
    follows(&mut body, 20, 1, |body| body.remove_faces(&sides));
}

#[test]
fn sewing_drops_the_records_of_what_is_merged_away() {
    let mut body = two_sheets();
    let free: Vec<_> = body
        .halfedges()
        .iter()
        .filter(|(_, h)| h.parent_loop().is_none())
        .map(|(handle, _)| handle)
        .collect();
    let low = free.iter().copied().find(|&h| height(&body, h) == 0.0);
    let high = free.iter().copied().find(|&h| height(&body, h) > 0.0);
    let (keep, gone) = (low.unwrap(), high.unwrap());
    let survivors = [keep, twin(&body, keep)].map(|h| body.halfedges().get(h).unwrap().origin());
    // Two halfedges, one edge, two vertices and a shell.
    follows(&mut body, 6, 0, |body| {
        body.sew_edges(keep, gone, survivors, None)
    });
}

#[test]
fn cutting_an_edge_gives_what_is_made_no_record() {
    let mut body = sample();
    let (keep, _) = body.halfedges().iter().next().unwrap();
    follows(&mut body, 0, 3, |body| body.cut_edge(keep));
}

#[test]
fn the_euler_operators_drop_what_they_remove_and_mark_nothing_they_make() {
    let mut body = Body::new(IdSource::new());
    let outer = follows(&mut body, 0, 4, |b| b.make_vertex_face_shell(A, plane()));
    let lone = Corner::LoneVertex(outer);
    let ab = follows(&mut body, 0, 4, |b| {
        b.make_edge_vertex(lone, B, segment(A, B))
    });
    let back = twin(&body, ab);
    let bc = follows(&mut body, 0, 4, |b| {
        b.make_edge_vertex(Corner::Before(back), C, segment(B, C))
    });
    let (from, to) = (Corner::Before(ab), Corner::Before(twin(&body, bc)));
    let ac = follows(&mut body, 0, 5, |b| {
        b.make_edge_face(from, to, segment(A, C), None)
    });
    follows(&mut body, 5, 0, |b| b.kill_edge_face(ac, None));
    follows(&mut body, 4, 0, |b| b.kill_edge_vertex(bc));
    let hole = follows(&mut body, 3, 1, |b| b.kill_edge_make_hole(ab));
    let ab = follows(&mut body, 1, 3, |b| {
        b.make_edge_kill_hole(lone, Corner::LoneVertex(hole), segment(A, B))
    });
    follows(&mut body, 4, 0, |b| b.kill_edge_vertex(ab));
    follows(&mut body, 4, 0, |b| b.kill_vertex_face_shell(outer));
    assert!(body.record().unwrap().parents.is_empty());
}

#[test]
fn turning_a_face_into_a_hole_and_back_drops_only_the_face() {
    let mut body = sample();
    let faces: Vec<_> = body.faces().iter().map(|(face, _)| face).collect();
    let outer = body.faces().get(faces[0]).unwrap().outer_loop();
    let rcad_topology::LoopBoundary::HalfEdges(start) = body.loops().get(outer).unwrap().boundary()
    else {
        panic!("a block's face has edges");
    };
    let into = faces[1];
    follows(&mut body, 1, 0, |b| {
        b.kill_face_make_handle(start, into, None)
    });
    follows(&mut body, 0, 1, |b| b.make_face_kill_handle(start, None));
}

#[test]
fn a_refused_operation_leaves_every_record() {
    let mut body = sample();
    let (edge, _) = body.edges().iter().next().unwrap();
    let (h, _) = body.halfedges().iter().next().unwrap();
    let faces: Vec<_> = body.faces().iter().map(|(f, _)| f).collect();
    let (face, other) = (faces[0], faces[1]);
    let outer = body.faces().get(face).unwrap().outer_loop();
    let nowhere = Point3::new(f64::NAN, 0.0, 0.0);

    refused(&mut body, TopologyError::NonFinitePosition, |b| {
        b.split_edge_make_vertex(edge, nowhere, segment(A, B), segment(B, C))
    });
    refused(&mut body, TopologyError::VertexHasOtherEdges, |b| {
        b.join_edges_kill_vertex(h, segment(A, B))
    });
    refused(&mut body, TopologyError::NotFreeHalfEdge, |b| {
        b.sew_edges(h, h, [b.halfedges().get(h)?.origin(); 2], None)
    });
    refused(&mut body, TopologyError::LoopHasEdges, |b| {
        b.kill_vertex_face_shell(outer)
    });
    refused(&mut body, TopologyError::SameFace, |b| {
        b.kill_face_make_handle(
            h,
            b.loops()
                .get(b.halfedges().get(h)?.parent_loop().unwrap())?
                .face(),
            None,
        )
    });
    refused(&mut body, TopologyError::NotInnerLoop, |b| {
        b.make_face_kill_handle(h, None)
    });
    refused(&mut body, TopologyError::TooFarFromOrigin, |b| {
        let z = Vector3::new(0.0, 0.0, 1.0);
        let x = Vector3::new(1.0, 0.0, 0.0);
        let far = Frame::new(Point3::new(1e300, 0.0, 0.0), z, x, tol()).unwrap();
        b.transform(&RigidTransform::new(far), tol())
    });
    let copy = body.duplicate();
    let shared = body.copy_from(&copy).unwrap_err();
    assert!(matches!(shared, TopologyError::SharedId { .. }));
    refused(&mut body, shared, |b| b.copy_from(&copy));

    let mut open = sample();
    open.remove_face(other).unwrap();
    refused(&mut open, TopologyError::StaleHandle, |b| {
        b.remove_faces(&[face, other])
    });
    let free = open
        .halfedges()
        .iter()
        .find(|(_, h)| h.parent_loop().is_none())
        .map(|(handle, _)| handle)
        .unwrap();
    refused(&mut open, TopologyError::FreeHalfEdge, |b| b.cut_edge(free));
}

/// `body` loaded again with only `left` IDs left to give out.
fn nearly_out_of_ids(body: &Body, left: u64) -> Body {
    let mut record = body.record().unwrap();
    record.last_id = Some(id(u64::MAX - left));
    Body::from_record(&record, IdSource::new(), tol()).unwrap()
}

#[test]
fn an_operation_undone_part_way_leaves_every_record() {
    // One ID: the vertex of the split is made, then taken out again.
    let mut body = nearly_out_of_ids(&sample(), 1);
    refused(&mut body, TopologyError::IdsExhausted, split_first_edge);

    let mut body = nearly_out_of_ids(&sample(), 1);
    let (keep, _) = body.halfedges().iter().next().unwrap();
    refused(&mut body, TopologyError::IdsExhausted, |b| b.cut_edge(keep));

    let mut body = nearly_out_of_ids(&sample(), 0);
    let sides = sides(&body);
    refused(&mut body, TopologyError::IdsExhausted, |b| {
        b.remove_faces(&sides)
    });
}
