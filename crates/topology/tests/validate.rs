//! `Body::validate` on bodies the operators can build. The only fault they
//! allow is in the positions of the vertices; `src/validate.rs` tests the rest.

use geometry::{
    Curve, Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Vector2, Vector3,
};
use numeric::Tolerance;
use rcad_topology::{
    Body, Corner, EdgeGeometry, Entity, Fault, HalfEdge, Handle, IdSource, Loop, LoopBoundary,
    ValidationError, Vertex,
};
use std::sync::Arc;

/// A body with a lone vertex in a shell of its own at each point.
fn scatter(points: &[Point3]) -> (Body, Vec<Handle<Vertex>>) {
    let t = Tolerance::default();
    let (z, x) = (Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0));
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), z, x, t).unwrap();
    let side = ParameterRange::new(-1.0, 1.0).unwrap();
    let plane = Arc::new(Plane::new(frame, side, side, t).unwrap());
    let mut body = Body::new(IdSource::new());
    for &point in points {
        body.make_vertex_face_shell(point, plane.clone()).unwrap();
    }
    let vertices = body.vertices().iter().map(|(h, _)| h).collect();
    (body, vertices)
}

fn not_transitive(vertex: Handle<Vertex>) -> Result<(), ValidationError> {
    let fault = Fault::CoincidenceNotTransitive;
    let entity = Entity::Vertex(vertex);
    Err(ValidationError { fault, entity })
}

#[test]
fn empty_body_is_valid() {
    let body = Body::new(IdSource::new());
    assert_eq!(body.validate_structure(Tolerance::default()), Ok(()));
}

// Coincident means strictly closer than the tolerance. Powers of two, so that
// every distance is exact.
#[test]
fn coincidence_must_be_transitive() {
    let t = Tolerance::new(0.5, 1e-11).unwrap();
    let under = 0.5_f64.next_down();
    for (middle, far, valid) in [
        // All coincident: the ends are just closer than the tolerance.
        (0.25, under, true),
        // Both are coincident with the middle, and at the tolerance apart.
        (0.25, 0.5, false),
        (0.25, 0.5_f64.next_up(), false),
        // One pair is coincident, and the third point is apart from both.
        (0.25, 0.75, true),
        (under, 1.0, true),
        // Evenly spaced at the tolerance, so nothing is coincident.
        (0.5, 1.0, true),
        // Just under, so each neighbour is.
        (under, 2.0 * under, false),
    ] {
        for axis in [
            Vector3::new(1.0, 0.0, 0.0),
            Vector3::new(0.0, 1.0, 0.0),
            Vector3::new(0.0, 0.0, -1.0),
        ] {
            let at = |distance| Point3::new(0.0, 0.0, 0.0) + axis * distance;
            // The fault is at the middle one, wherever it is stored.
            let (a, b, c) = (at(0.0), at(middle), at(far));
            for (order, index) in [([a, b, c], 1), ([b, a, c], 0), ([c, a, b], 2)] {
                let (body, vertices) = scatter(&order);
                let expected = if valid {
                    Ok(())
                } else {
                    not_transitive(vertices[index])
                };
                assert_eq!(body.validate(t), expected, "{middle} {far} {axis:?}");
            }
        }
    }
}

#[test]
fn coincidence_is_checked_across_the_model_size_range() {
    let t = Tolerance::default();
    for offset in [0.0, 1.0, 1e6] {
        for (spacing, valid) in [(0.4e-5, true), (0.9e-5, false), (1.1e-5, true)] {
            let at = |i: f64| Point3::new(offset + i * spacing, offset, -offset);
            let (body, vertices) = scatter(&[at(0.0), at(1.0), at(2.0)]);
            let expected = if valid {
                Ok(())
            } else {
                not_transitive(vertices[1])
            };
            assert_eq!(body.validate(t), expected, "{offset} {spacing}");
        }
    }
}

// Coincidence is strict, so a gap of exactly the tolerance is not coincident,
// and the adjacent floats either side of it are. At large offsets the
// coordinates are rounded, so `offset + tolerance` does not give the gap
// intended. Instead the boundary is found on the stored gap: the largest
// coordinate whose gap (computed as the library computes it) is under the
// tolerance, and the next one up, which is not. Both gaps of the chain are
// searched this way, and every combination is checked against the stored gaps.
#[test]
fn coincidence_boundary_is_the_tolerance_itself() {
    let t = Tolerance::default();
    let linear = t.linear();
    let near = |gap: f64| gap.abs() < linear;
    // The coincident and the not coincident coordinate next to `base`.
    let straddle = |base: f64| {
        let mut below = base + linear;
        while below - base >= linear {
            below = below.next_down();
        }
        while below.next_up() - base < linear {
            below = below.next_up();
        }
        (below, below.next_up())
    };
    for offset in [0.0, 1.0, 1e6] {
        let (near_1, far_1) = straddle(offset);
        assert!(near(near_1 - offset) && !near(far_1 - offset), "{offset}");
        if offset == 0.0 {
            assert_eq!((near_1, far_1), (linear.next_down(), linear));
        }
        for x1 in [near_1, far_1] {
            let (near_2, far_2) = straddle(x1);
            assert!(near(near_2 - x1) && !near(far_2 - x1), "{offset} {x1:e}");
            for x2 in [near_2, far_2] {
                let (x0, at) = (offset, |x: f64| Point3::new(x, offset, -offset));
                let (gap_ab, gap_bc, gap_ac) = (x1 - x0, x2 - x1, x2 - x0);
                // A and B are coincident, and B and C, but A and C are not: the
                // fault is at B. Otherwise nothing is coincident with two others.
                let chained = near(gap_ab) && near(gap_bc) && !near(gap_ac);
                let (body, vertices) = scatter(&[at(x0), at(x1), at(x2)]);
                let expected = if chained {
                    not_transitive(vertices[1])
                } else {
                    Ok(())
                };
                assert_eq!(body.validate(t), expected, "{offset} {x1:e} {x2:e}");
            }
        }
    }
}

// Against the definition, tried on every three vertices.
#[test]
fn random_points_agree_with_checking_every_triple() {
    let t = Tolerance::new(0.5, 1e-11).unwrap();
    let mut state = 1_u64;
    let mut random = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1);
        // Multiples of 1/8 up to 7/8, so that ties are common.
        f64::from(u8::try_from(state >> 61).unwrap()) / 8.0
    };
    let mut invalid = 0;
    for _ in 0..1000 {
        let points: Vec<_> = (0..4)
            .map(|_| Point3::new(random(), random(), random()))
            .collect();
        let near = |a: Point3, b: Point3| (a - b).length() < 0.5;
        let expected = points.iter().all(|&a| {
            points.iter().all(|&b| {
                points
                    .iter()
                    .all(|&c| !near(a, b) || !near(b, c) || near(a, c))
            })
        });
        assert_eq!(scatter(&points).0.validate(t).is_ok(), expected);
        invalid += usize::from(!expected);
    }
    assert!((100..900).contains(&invalid), "{invalid} invalid");
}

// Everything below builds bodies through the Euler operators only. Validation
// does not look at curves, p-curves or surfaces, so the geometry given to each
// operator only has to join the right points.

fn check_valid(body: &Body) {
    assert_eq!(body.validate_structure(Tolerance::default()), Ok(()));
}

/// A plane through the origin, the same for every face.
fn face_plane() -> Arc<Plane> {
    let t = Tolerance::default();
    let (z, x) = (Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0));
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), z, x, t).unwrap();
    let side = ParameterRange::new(-100.0, 100.0).unwrap();
    Arc::new(Plane::new(frame, side, side, t).unwrap())
}

/// A straight edge from `from` to `to`. Its p-curve is a placeholder: the
/// projection of a vertical edge has no direction, and validation does not
/// read p-curves.
fn segment(from: Point3, to: Point3) -> EdgeGeometry {
    let line = Line::between(from, to, Tolerance::default()).unwrap();
    let pcurve = Line2::new(
        Point2::new(from.x, from.y),
        Vector2::new(1.0, 0.0),
        line.domain(),
    );
    let pcurve = Arc::new(pcurve.unwrap());
    EdgeGeometry {
        curve: Arc::new(line),
        along: pcurve.clone(),
        against: pcurve,
    }
}

/// Corner `index` of a unit cube, moved `dx` along x. The cube's edges join
/// corners that differ in one coordinate.
fn corner_point(index: usize, dx: f64) -> Point3 {
    const CORNERS: [[f64; 3]; 8] = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ];
    let [x, y, z] = CORNERS[index];
    Point3::new(x + dx, y, z)
}

fn near(a: Point3, b: Point3) -> bool {
    (a - b).length() < 1e-9
}

fn position(body: &Body, vertex: Handle<Vertex>) -> Point3 {
    body.vertices().get(vertex).unwrap().position()
}

fn origin(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<Vertex> {
    body.halfedges().get(halfedge).unwrap().origin()
}

fn twin(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<HalfEdge> {
    body.halfedges().get(halfedge).unwrap().twin()
}

/// The halfedges from `first` round its loop, following `next`.
fn cycle(body: &Body, first: Handle<HalfEdge>) -> Vec<Handle<HalfEdge>> {
    let mut cycle = vec![first];
    loop {
        let next = body.halfedges().get(cycle[cycle.len() - 1]).unwrap().next();
        if next == first {
            return cycle;
        }
        assert!(cycle.len() < body.halfedges().len(), "loop does not close");
        cycle.push(next);
    }
}

/// The loop that visits exactly the vertices at `points`. A loop may visit a
/// vertex more than once, as one made by a tree of edges does.
fn loop_at(body: &Body, points: &[Point3]) -> Handle<Loop> {
    let matches = |bound: &Loop| {
        let LoopBoundary::HalfEdges(first) = bound.boundary() else {
            return false;
        };
        let at: Vec<Point3> = cycle(body, first)
            .into_iter()
            .map(|h| position(body, origin(body, h)))
            .collect();
        points.iter().all(|&p| at.iter().any(|&q| near(p, q)))
            && at.iter().all(|&q| points.iter().any(|&p| near(p, q)))
    };
    body.loops()
        .iter()
        .find(|(_, bound)| matches(bound))
        .map(|(handle, _)| handle)
        .expect("no loop has these vertices")
}

/// The corner at `point` in `bound`, which must have edges and visit `point`
/// once.
fn corner_at(body: &Body, bound: Handle<Loop>, point: Point3) -> Corner {
    let LoopBoundary::HalfEdges(first) = body.loops().get(bound).unwrap().boundary() else {
        panic!("loop has no edges");
    };
    let halfedge = cycle(body, first)
        .into_iter()
        .find(|&h| near(position(body, origin(body, h)), point))
        .expect("no corner at that point");
    Corner::Before(halfedge)
}

/// Splits the face whose loop is `face` along an edge from `from` to `to`,
/// which are both corners of it.
fn chord(body: &mut Body, after: &mut dyn FnMut(&Body), from: Point3, to: Point3, face: &[Point3]) {
    let bound = loop_at(body, face);
    let (from_corner, to_corner) = (corner_at(body, bound, from), corner_at(body, bound, to));
    body.make_edge_face(from_corner, to_corner, segment(from, to), None)
        .unwrap();
    after(body);
}

/// Builds a unit cube, moved `dx` along x, with the operators only. Calls
/// `after` with the body after each operator.
///
/// A path of seven edges through all eight corners is made first, then its
/// ends are joined into an eight-cycle, which is cut into six quadrilateral
/// faces by four more edges.
fn cube(body: &mut Body, dx: f64, after: &mut dyn FnMut(&Body)) {
    let p = |i: usize| corner_point(i, dx);
    let all: Vec<Point3> = (0..8).map(p).collect();
    let outer = body.make_vertex_face_shell(p(0), face_plane()).unwrap();
    after(&*body);

    let mut corner = Corner::LoneVertex(outer);
    let mut at = 0;
    for next in [1, 2, 3, 7, 6, 5, 4] {
        let made = body
            .make_edge_vertex(corner, p(next), segment(p(at), p(next)))
            .unwrap();
        after(&*body);
        corner = Corner::Before(twin(body, made));
        at = next;
    }

    chord(body, after, p(4), p(0), &all);
    chord(body, after, p(0), p(3), &all);
    let left = [p(0), p(3), p(4), p(5), p(6), p(7)];
    chord(body, after, p(4), p(7), &left);
    chord(body, after, p(1), p(5), &all);
    let back = [p(1), p(2), p(3), p(5), p(6), p(7)];
    chord(body, after, p(2), p(6), &back);
}

/// The edges of a body whose vertices are the cube's corners at `dx`, as
/// pairs of corner indices, smallest first.
fn cube_edges(body: &Body, dx: f64) -> Vec<(usize, usize)> {
    let index = |vertex: Handle<Vertex>| {
        let at = position(body, vertex);
        (0..8).find(|&i| near(at, corner_point(i, dx))).unwrap()
    };
    let mut edges: Vec<_> = body
        .edges()
        .iter()
        .map(|(_, edge)| {
            let along = edge.halfedge();
            let (a, b) = (
                index(origin(body, along)),
                index(origin(body, twin(body, along))),
            );
            (a.min(b), a.max(b))
        })
        .collect();
    edges.sort_unstable();
    edges
}

#[test]
fn cube_validates_with_its_counts() {
    let mut body = Body::new(IdSource::new());
    cube(&mut body, 0.0, &mut |_: &Body| {});
    check_valid(&body);
    assert_eq!(body.vertices().len(), 8);
    assert_eq!(body.edges().len(), 12);
    assert_eq!(body.halfedges().len(), 24);
    assert_eq!(body.faces().len(), 6);
    assert_eq!(body.loops().len(), 6);
    assert_eq!(body.shells().len(), 1);

    let mut expected = vec![
        (0, 1),
        (1, 2),
        (2, 3),
        (0, 3),
        (4, 5),
        (5, 6),
        (6, 7),
        (4, 7),
        (0, 4),
        (1, 5),
        (2, 6),
        (3, 7),
    ];
    expected.sort_unstable();
    assert_eq!(cube_edges(&body, 0.0), expected);
}

#[test]
fn two_cubes_in_one_body_are_two_shells() {
    let mut body = Body::new(IdSource::new());
    cube(&mut body, 0.0, &mut |_: &Body| {});
    cube(&mut body, 3.0, &mut |_: &Body| {});
    check_valid(&body);
    assert_eq!(body.shells().len(), 2);
    assert_eq!(body.vertices().len(), 16);
    assert_eq!(body.edges().len(), 24);
    assert_eq!(body.faces().len(), 12);
}

#[test]
fn every_step_of_building_a_cube_validates() {
    let mut body = Body::new(IdSource::new());
    let mut steps = 0;
    cube(&mut body, 0.0, &mut |state: &Body| {
        assert_eq!(
            state.validate_structure(Tolerance::default()),
            Ok(()),
            "step {steps}"
        );
        steps += 1;
    });
    // One vertex, seven edges, the closing edge and four chords.
    assert_eq!(steps, 13);
}

/// The bottom face of a cube at the origin, and its corner at `index`.
fn bottom_corner(body: &Body, index: usize) -> (Handle<Loop>, Corner) {
    let bottom: Vec<Point3> = (0..4).map(|i| corner_point(i, 0.0)).collect();
    let bound = loop_at(body, &bottom);
    (bound, corner_at(body, bound, corner_point(index, 0.0)))
}

#[test]
fn cube_with_a_point_sized_hole_validates() {
    let mut body = Body::new(IdSource::new());
    cube(&mut body, 0.0, &mut |_: &Body| {});
    let (_, corner) = bottom_corner(&body, 0);
    let spur_end = Point3::new(0.5, 0.5, 0.0);
    let spur = body
        .make_edge_vertex(corner, spur_end, segment(corner_point(0, 0.0), spur_end))
        .unwrap();
    check_valid(&body);

    let hole = body.kill_edge_make_hole(spur).unwrap();
    check_valid(&body);
    let bound = body.loops().get(hole).unwrap();
    let LoopBoundary::Vertex(vertex) = bound.boundary() else {
        panic!("hole is not a lone vertex");
    };
    assert_eq!(position(&body, vertex), spur_end);
    assert_eq!(body.vertices().len(), 9);
    assert_eq!(body.edges().len(), 12);
    assert_eq!(body.faces().len(), 6);
    assert_eq!(body.loops().len(), 7);
    assert_eq!(body.shells().len(), 1);
}

#[test]
fn cube_with_a_tree_shaped_hole_validates() {
    let mut body = Body::new(IdSource::new());
    cube(&mut body, 0.0, &mut |_: &Body| {});
    let (_, corner) = bottom_corner(&body, 0);
    let (p0, p1) = (corner_point(0, 0.0), Point3::new(0.2, 0.2, 0.0));
    let (p2, p3) = (Point3::new(0.4, 0.2, 0.0), Point3::new(0.2, 0.4, 0.0));

    // A spur from the cube's corner, then two edges from its far end.
    let spur = body.make_edge_vertex(corner, p1, segment(p0, p1)).unwrap();
    check_valid(&body);
    let back = twin(&body, spur);
    body.make_edge_vertex(Corner::Before(back), p2, segment(p1, p2))
        .unwrap();
    check_valid(&body);
    body.make_edge_vertex(Corner::Before(back), p3, segment(p1, p3))
        .unwrap();
    check_valid(&body);

    let hole = body.kill_edge_make_hole(spur).unwrap();
    check_valid(&body);
    let LoopBoundary::HalfEdges(first) = body.loops().get(hole).unwrap().boundary() else {
        panic!("hole is a lone vertex");
    };
    assert_eq!(cycle(&body, first).len(), 4);
    assert_eq!(body.vertices().len(), 11);
    assert_eq!(body.edges().len(), 14);
    assert_eq!(body.faces().len(), 6);
    assert_eq!(body.loops().len(), 7);
}
