//! P5-18: where a point is with respect to a face, through the public API on
//! the bodies of test support.

use crate::extrude::{arc, at, line, solid, up};
use crate::extrude_holes::with_holes;
use construct::ProfileCurve;
use geometry::{Cylinder, Frame, Plane, Point3, Vector3};
use numeric::Tolerance;
use rcad_kernel::{LocateError, PointInFace, locate_in_face};
use std::f64::consts::{PI, TAU};
use test_bodies::measure::face_integral;
use test_bodies::{BlindHole, TestBody, block, block_with_blind_hole, cylinder, world};
use topology::{Body, Edge, Face, Handle, IdSource, MeasureOptions, TopologyError, Vertex};

/// A tolerance that is exact in binary, so that a gap can be exactly at it.
fn wide() -> Tolerance {
    Tolerance::new(5.0, 1e-11).unwrap()
}

fn fine() -> Tolerance {
    Tolerance::new(0.25, 1e-11).unwrap()
}

fn just_under(x: f64) -> f64 {
    f64::from_bits(x.to_bits() - 1)
}

fn just_over(x: f64) -> f64 {
    f64::from_bits(x.to_bits() + 1)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// The face on the plane whose coordinate `axis` (0, 1 or 2) is `value`, with
/// its normal along that axis.
fn plane_face(body: &Body, axis: usize, value: f64) -> Handle<Face> {
    body.faces()
        .iter()
        .find(|(_, face)| {
            let Some(plane) = face.surface().as_any().downcast_ref::<Plane>() else {
                return false;
            };
            let o = plane.frame().origin();
            let n = plane.frame().z_axis();
            [[o.x, n.x], [o.y, n.y], [o.z, n.z]][axis][1].abs() > 0.5
                && ([o.x, o.y, o.z][axis] - value).abs() < 1e-9
        })
        .expect("a face of the body")
        .0
}

fn cylinder_face(body: &Body) -> Handle<Face> {
    body.faces()
        .iter()
        .find(|(_, face)| face.surface().as_any().is::<Cylinder>())
        .expect("a cylindrical face")
        .0
}

fn locate(made: &TestBody, face: Handle<Face>, at: Point3, tol: Tolerance) -> PointInFace {
    locate_in_face(&made.body, face, at, tol).unwrap()
}

/// A block of `10 x 6 x 4` and its top face, the rectangle `[0, 10] x [0, 6]`
/// at `z = 4`.
fn slab() -> (TestBody, Handle<Face>) {
    let made = block([10.0, 6.0, 4.0], &world(), Tolerance::default()).unwrap();
    let top = plane_face(&made.body, 2, 4.0);
    (made, top)
}

fn is_edge(r: PointInFace) -> bool {
    matches!(r, PointInFace::OnEdge(_))
}

fn is_vertex(r: PointInFace) -> bool {
    matches!(r, PointInFace::OnVertex(_))
}

/// The distance from `at` to the 3D curve of `edge`, by the same shapes that
/// the edge is made of.
fn on_the_edge(body: &Body, edge: Handle<Edge>, at: Point3, limit: f64) -> bool {
    use geometry::{Circle, Line};
    let curve = body.edges().get(edge).unwrap().curve();
    let any = curve.as_any();
    let tol = Tolerance::new(1e-12, 1e-11).unwrap();
    let distance = if let Some(line) = any.downcast_ref::<Line>() {
        line.nearest_point(at).unwrap().distance
    } else if let Some(circle) = any.downcast_ref::<Circle>() {
        circle.nearest_point(at, tol).unwrap().distance
    } else {
        panic!("a line or a circle")
    };
    distance <= limit
}

fn vertex_at(body: &Body, handle: Handle<Vertex>, at: Point3) -> bool {
    let v = body.vertices().get(handle).unwrap().position();
    (v - at).length() < 1e-9
}

// --- straight-sided faces: inside, outside -----------------------------------

#[test]
fn a_point_in_a_rectangle_is_inside_and_one_beside_it_is_outside() {
    let (made, top) = slab();
    assert_eq!(
        locate(&made, top, p(5.0, 3.0, 4.0), fine()),
        PointInFace::Inside
    );
    assert_eq!(
        locate(&made, top, p(-1.0, 3.0, 4.0), fine()),
        PointInFace::Outside
    );
    assert_eq!(
        locate(&made, top, p(11.0, 3.0, 4.0), fine()),
        PointInFace::Outside
    );
    assert_eq!(
        locate(&made, top, p(5.0, 7.0, 4.0), fine()),
        PointInFace::Outside
    );
    assert_eq!(
        locate(&made, top, p(5.0, -1.0, 4.0), fine()),
        PointInFace::Outside
    );
}

#[test]
fn a_point_off_the_plane_is_outside_unless_within_the_tolerance() {
    let (made, top) = slab();
    assert_eq!(
        locate(&made, top, p(5.0, 3.0, 8.0), fine()),
        PointInFace::Outside
    );
    assert_eq!(
        locate(&made, top, p(5.0, 3.0, 4.2), fine()),
        PointInFace::Inside
    );
    assert_eq!(
        locate(&made, top, p(5.0, 3.0, 3.8), fine()),
        PointInFace::Inside
    );
    // Exactly at the tolerance off the plane is apart; just under is on it.
    assert_eq!(
        locate(&made, top, p(5.0, 3.0, 4.25), fine()),
        PointInFace::Outside
    );
    assert_eq!(
        locate(&made, top, p(5.0, 3.0, just_under(4.25)), fine()),
        PointInFace::Inside
    );
    assert_eq!(
        locate(&made, top, p(5.0, 3.0, just_over(4.25)), fine()),
        PointInFace::Outside
    );
}

#[test]
fn the_answer_does_not_depend_on_the_placement() {
    let moved = Frame::new(
        p(3.0, -2.0, 5.0),
        Vector3::new(1.0, 2.0, 2.0),
        Vector3::new(2.0, 1.0, -2.0),
        Tolerance::default(),
    )
    .unwrap();
    let there = |x: f64, y: f64, z: f64| {
        let f = &moved;
        let (a, b, c) = (f.x_axis(), f.y_axis(), f.z_axis());
        let o = f.origin();
        p(
            o.x + a.x * x + b.x * y + c.x * z,
            o.y + a.y * x + b.y * y + c.y * z,
            o.z + a.z * x + b.z * y + c.z * z,
        )
    };
    let made = block([10.0, 6.0, 4.0], &moved, Tolerance::default()).unwrap();
    let top = made
        .body
        .faces()
        .iter()
        .find(|(_, face)| {
            let v = face.surface().evaluate(
                face.surface().u_domain().start(),
                face.surface().v_domain().start(),
            );
            let n = face.surface().normal(
                face.surface().u_domain().start(),
                face.surface().v_domain().start(),
            );
            match (v, n) {
                (Ok(v), Ok(n)) => {
                    let local = (v - moved.origin()).dot(moved.z_axis());
                    (local - 4.0).abs() < 1e-9 && n.dot(moved.z_axis()).abs() > 0.5
                }
                _ => false,
            }
        })
        .unwrap()
        .0;
    assert_eq!(
        locate(&made, top, there(5.0, 3.0, 4.0), fine()),
        PointInFace::Inside
    );
    assert_eq!(
        locate(&made, top, there(-1.0, 3.0, 4.0), fine()),
        PointInFace::Outside
    );
    assert!(is_edge(locate(&made, top, there(5.0, 0.0, 4.0), fine())));
    assert!(is_vertex(locate(&made, top, there(0.0, 0.0, 4.0), fine())));
}

// --- the tolerance from an edge ------------------------------------------------

#[test]
fn the_tolerance_from_an_edge_is_strict_on_both_sides() {
    let (made, top) = slab();
    let gap = 0.25;
    // Inside the face, at, just under and just over the tolerance from the
    // edge y = 0.
    assert_eq!(
        locate(&made, top, p(5.0, gap, 4.0), fine()),
        PointInFace::Inside
    );
    assert!(is_edge(locate(
        &made,
        top,
        p(5.0, just_under(gap), 4.0),
        fine()
    )));
    assert_eq!(
        locate(&made, top, p(5.0, just_over(gap), 4.0), fine()),
        PointInFace::Inside
    );
    // And outside it.
    assert_eq!(
        locate(&made, top, p(5.0, -gap, 4.0), fine()),
        PointInFace::Outside
    );
    assert!(is_edge(locate(
        &made,
        top,
        p(5.0, -just_under(gap), 4.0),
        fine()
    )));
    assert_eq!(
        locate(&made, top, p(5.0, -just_over(gap), 4.0), fine()),
        PointInFace::Outside
    );
    // The far edge, x = 10, where the gap is the difference from 10 and
    // 9.75 is exact in binary.
    assert!(is_edge(locate(&made, top, p(9.76, 3.0, 4.0), fine())));
    assert_eq!(
        locate(&made, top, p(9.75, 3.0, 4.0), fine()),
        PointInFace::Inside
    );
    assert_eq!(
        locate(&made, top, p(9.74, 3.0, 4.0), fine()),
        PointInFace::Inside
    );
}

#[test]
fn the_edge_returned_is_the_one_the_point_is_on() {
    let (made, top) = slab();
    for (at, ends) in [
        (p(5.0, 0.0, 4.0), [p(0.0, 0.0, 4.0), p(10.0, 0.0, 4.0)]),
        (p(5.0, 6.0, 4.0), [p(0.0, 6.0, 4.0), p(10.0, 6.0, 4.0)]),
        (p(0.0, 3.0, 4.0), [p(0.0, 0.0, 4.0), p(0.0, 6.0, 4.0)]),
        (p(10.0, 3.0, 4.0), [p(10.0, 0.0, 4.0), p(10.0, 6.0, 4.0)]),
    ] {
        let PointInFace::OnEdge(edge) = locate(&made, top, at, fine()) else {
            panic!("{at:?} is on an edge");
        };
        assert!(on_the_edge(&made.body, edge, at, 1e-12));
        for end in ends {
            assert!(on_the_edge(&made.body, edge, end, 1e-12));
        }
    }
}

#[test]
fn an_edge_with_a_stored_tolerance_is_wider_than_the_session() {
    let (mut made, top) = slab();
    let at = p(5.0, -0.4, 4.0);
    assert_eq!(locate(&made, top, at, fine()), PointInFace::Outside);
    let edge = {
        let probe = locate(&made, top, p(5.0, 0.0, 4.0), fine());
        let PointInFace::OnEdge(edge) = probe else {
            panic!("on an edge")
        };
        edge
    };
    made.body.set_edge_tolerance(edge, Some(0.5)).unwrap();
    assert_eq!(locate(&made, top, at, fine()), PointInFace::OnEdge(edge));
    // Exactly the stored value is apart, as the session's is.
    assert_eq!(
        locate(&made, top, p(5.0, -0.5, 4.0), fine()),
        PointInFace::Outside
    );
}

// --- the tolerance from a vertex -------------------------------------------------

#[test]
fn the_tolerance_from_a_vertex_is_strict_and_a_vertex_wins_over_its_edges() {
    let (made, top) = slab();
    // Along an edge from the corner (0, 0): the gap to the vertex is the
    // distance along, and every point is on the edge.
    let at = |along: f64| p(along, 0.0, 4.0);
    assert!(is_edge(locate(&made, top, at(0.25), fine())));
    let PointInFace::OnVertex(v) = locate(&made, top, at(just_under(0.25)), fine()) else {
        panic!("just under the tolerance from the corner is on its vertex");
    };
    assert!(vertex_at(&made.body, v, p(0.0, 0.0, 4.0)));
    assert!(is_edge(locate(&made, top, at(just_over(0.25)), fine())));
}

#[test]
fn outside_a_corner_the_vertex_is_measured_in_a_straight_line() {
    let (made, top) = slab();
    // A 3-4-5 gap is exact in binary at the tolerance 5.
    assert_eq!(
        locate(&made, top, p(-3.0, -4.0, 4.0), wide()),
        PointInFace::Outside
    );
    let PointInFace::OnVertex(v) = locate(&made, top, p(-3.0, -4.0 + 1e-9, 4.0), wide()) else {
        panic!("just under the tolerance from the corner");
    };
    assert!(vertex_at(&made.body, v, p(0.0, 0.0, 4.0)));
    assert_eq!(
        locate(&made, top, p(-3.0, -4.0 - 1e-9, 4.0), wide()),
        PointInFace::Outside
    );
}

#[test]
fn a_vertex_with_a_stored_tolerance_is_wider_than_the_session() {
    let (mut made, top) = slab();
    let PointInFace::OnVertex(corner) = locate(&made, top, p(0.0, 0.0, 4.0), fine()) else {
        panic!("a corner");
    };
    let at = p(-0.4, 0.0, 4.0);
    assert_eq!(locate(&made, top, at, fine()), PointInFace::Outside);
    made.body.set_vertex_tolerance(corner, Some(0.5)).unwrap();
    assert_eq!(
        locate(&made, top, at, fine()),
        PointInFace::OnVertex(corner)
    );
}

// --- a ray through a corner ----------------------------------------------------------

#[test]
fn a_ray_along_an_edge_or_through_a_corner_counts_each_crossing_once() {
    let (made, top) = slab();
    // Level with the bottom edge and with the top edge, beside the face: the
    // ray runs along an edge and through two corners.
    for y in [0.0, 6.0] {
        assert_eq!(
            locate(&made, top, p(-5.0, y, 4.0), wide()),
            PointInFace::Outside
        );
        assert_eq!(
            locate(&made, top, p(15.0, y, 4.0), wide()),
            PointInFace::Outside
        );
    }
}

#[test]
fn a_ray_through_a_vertex_of_a_hole_is_counted_once() {
    // The hole's circle starts at its +x side, a corner of its loop at
    // v = 6, level with its centre.
    let hole = BlindHole {
        centre: [5.0, 6.0],
        radius: 1.5,
        depth: 2.0,
    };
    let made =
        block_with_blind_hole([10.0, 12.0, 6.0], hole, &world(), Tolerance::default()).unwrap();
    let top = plane_face(&made.body, 2, 6.0);
    let tol = Tolerance::default();
    // Left of the hole, level with its centre: one crossing of the outer
    // loop, two of the hole's. Inside the face.
    assert_eq!(
        locate(&made, top, p(1.0, 6.0, 6.0), tol),
        PointInFace::Inside
    );
    // Right of it, level too: one crossing.
    assert_eq!(
        locate(&made, top, p(8.0, 6.0, 6.0), tol),
        PointInFace::Inside
    );
    // In it: the hole is not the face.
    assert_eq!(
        locate(&made, top, p(5.0, 6.0, 6.0), tol),
        PointInFace::Outside
    );
    assert_eq!(
        locate(&made, top, p(6.0, 6.0, 6.0), tol),
        PointInFace::Outside
    );
}

// --- holes and curved sides --------------------------------------------------------------

#[test]
fn a_hole_is_outside_the_face_and_its_rim_is_an_edge() {
    let hole = BlindHole {
        centre: [5.0, 6.0],
        radius: 1.5,
        depth: 2.0,
    };
    let made =
        block_with_blind_hole([10.0, 12.0, 6.0], hole, &world(), Tolerance::default()).unwrap();
    let top = plane_face(&made.body, 2, 6.0);
    let tol = fine();
    assert_eq!(
        locate(&made, top, p(5.0, 6.0, 6.0), tol),
        PointInFace::Outside
    );
    assert_eq!(
        locate(&made, top, p(5.0, 7.0, 6.0), tol),
        PointInFace::Outside
    );
    assert_eq!(
        locate(&made, top, p(5.0, 9.0, 6.0), tol),
        PointInFace::Inside
    );
    assert_eq!(
        locate(&made, top, p(2.0, 2.0, 6.0), tol),
        PointInFace::Inside
    );
    // The rim, and the margin of the tolerance on both sides of it. Curved
    // sides are measured by the shapes' own rounding, so test clear of the
    // exact value.
    let rim = |r: f64, angle: f64| p(5.0 + r * angle.cos(), 6.0 + r * angle.sin(), 6.0);
    for angle in [0.3, 1.7, 3.0, 4.4, 6.0] {
        assert!(is_edge(locate(&made, top, rim(1.5, angle), tol)));
        assert!(is_edge(locate(
            &made,
            top,
            rim(1.5 + 0.25 - 1e-6, angle),
            tol
        )));
        assert_eq!(
            locate(&made, top, rim(1.5 + 0.25 + 1e-6, angle), tol),
            PointInFace::Inside
        );
        assert!(is_edge(locate(
            &made,
            top,
            rim(1.5 - 0.25 + 1e-6, angle),
            tol
        )));
        assert_eq!(
            locate(&made, top, rim(1.5 - 0.25 - 1e-6, angle), tol),
            PointInFace::Outside
        );
    }
    // The outer edge of the face too.
    assert!(is_edge(locate(&made, top, p(0.0, 6.0, 6.0), tol)));
}

#[test]
fn a_disc_is_inside_to_its_rim_and_the_centre_is_not_an_error() {
    let made = cylinder(2.0, 7.0, &world(), Tolerance::default()).unwrap();
    let cap = plane_face(&made.body, 2, 7.0);
    let tol = fine();
    assert_eq!(
        locate(&made, cap, p(0.0, 0.0, 7.0), tol),
        PointInFace::Inside
    );
    assert_eq!(
        locate(&made, cap, p(1.0, 1.0, 7.0), tol),
        PointInFace::Inside
    );
    assert_eq!(
        locate(&made, cap, p(-1.5, 0.5, 7.0), tol),
        PointInFace::Inside
    );
    assert_eq!(
        locate(&made, cap, p(3.0, 0.0, 7.0), tol),
        PointInFace::Outside
    );
    for angle in [0.5, 1.0, 2.5, 4.0, 5.5] {
        let at = |r: f64| p(r * f64::cos(angle), r * f64::sin(angle), 7.0);
        assert!(is_edge(locate(&made, cap, at(2.0), tol)));
        assert!(is_edge(locate(&made, cap, at(2.25 - 1e-6), tol)));
        assert_eq!(
            locate(&made, cap, at(2.25 + 1e-6), tol),
            PointInFace::Outside
        );
        assert!(is_edge(locate(&made, cap, at(1.75 + 1e-6), tol)));
        assert_eq!(
            locate(&made, cap, at(1.75 - 1e-6), tol),
            PointInFace::Inside
        );
    }
}

// --- seams -----------------------------------------------------------------------------------

#[test]
fn a_cylinder_wall_is_a_face_across_its_seam() {
    let made = cylinder(2.0, 7.0, &world(), Tolerance::default()).unwrap();
    let wall = cylinder_face(&made.body);
    let tol = fine();
    let on = |angle: f64, z: f64| p(2.0 * angle.cos(), 2.0 * angle.sin(), z);
    assert_eq!(locate(&made, wall, on(1.0, 3.5), tol), PointInFace::Inside);
    assert_eq!(locate(&made, wall, on(5.0, 3.5), tol), PointInFace::Inside);
    // On either side of the seam at angle 0, a little more than the tolerance
    // from it (arc length is `2 * angle`).
    assert_eq!(locate(&made, wall, on(0.2, 3.5), tol), PointInFace::Inside);
    assert_eq!(
        locate(&made, wall, on(TAU - 0.2, 3.5), tol),
        PointInFace::Inside
    );
    // On the seam, and within the tolerance of it on either side.
    assert!(is_edge(locate(&made, wall, on(0.0, 3.5), tol)));
    assert!(is_edge(locate(&made, wall, on(0.1, 3.5), tol)));
    assert!(is_edge(locate(&made, wall, on(TAU - 0.1, 3.5), tol)));
    // Beyond the rims, and off the wall.
    assert_eq!(locate(&made, wall, on(2.0, 8.0), tol), PointInFace::Outside);
    assert_eq!(
        locate(&made, wall, on(2.0, -1.0), tol),
        PointInFace::Outside
    );
    assert_eq!(
        locate(&made, wall, p(3.0, 0.5, 3.5), tol),
        PointInFace::Outside
    );
    assert_eq!(
        locate(&made, wall, p(1.0, 0.5, 3.5), tol),
        PointInFace::Outside
    );
}

#[test]
fn a_cylinder_wall_has_its_rims_and_corners_where_the_seam_meets_them() {
    let made = cylinder(2.0, 7.0, &world(), Tolerance::default()).unwrap();
    let wall = cylinder_face(&made.body);
    let tol = fine();
    let on = |angle: f64, z: f64| p(2.0 * angle.cos(), 2.0 * angle.sin(), z);
    assert!(is_edge(locate(&made, wall, on(2.0, 7.0), tol)));
    assert!(is_edge(locate(&made, wall, on(2.0, 0.0), tol)));
    assert_eq!(locate(&made, wall, on(2.0, 6.5), tol), PointInFace::Inside);
    assert!(is_edge(locate(
        &made,
        wall,
        on(2.0, 7.0 - 0.25 + 1e-6),
        tol
    )));
    assert_eq!(
        locate(&made, wall, on(2.0, 7.0 - 0.25 - 1e-6), tol),
        PointInFace::Inside
    );
    assert!(is_vertex(locate(&made, wall, p(2.0, 0.0, 7.0), tol)));
    assert!(is_vertex(locate(&made, wall, p(2.0, 0.0, 0.0), tol)));
    // Within the tolerance in space of the axis is not an error.
    assert_eq!(
        locate(&made, wall, p(0.0, 0.0, 3.5), tol),
        PointInFace::Outside
    );
}

#[test]
fn the_wall_of_a_hole_is_a_face_with_a_seam_too() {
    let hole = BlindHole {
        centre: [5.0, 6.0],
        radius: 1.5,
        depth: 2.0,
    };
    let made =
        block_with_blind_hole([10.0, 12.0, 6.0], hole, &world(), Tolerance::default()).unwrap();
    let wall = cylinder_face(&made.body);
    let tol = fine();
    let on = |angle: f64, z: f64| p(5.0 + 1.5 * angle.cos(), 6.0 + 1.5 * angle.sin(), z);
    assert_eq!(locate(&made, wall, on(1.0, 5.0), tol), PointInFace::Inside);
    assert_eq!(
        locate(&made, wall, on(TAU - 0.5, 5.0), tol),
        PointInFace::Inside
    );
    assert!(is_edge(locate(&made, wall, on(0.0, 5.0), tol)));
    assert_eq!(locate(&made, wall, on(1.0, 2.0), tol), PointInFace::Outside);
}

// --- the oracle: the area ---------------------------------------------------------------------------

#[test]
fn the_inside_of_a_face_has_the_area_of_the_face() {
    let hole = BlindHole {
        centre: [5.0, 6.0],
        radius: 1.5,
        depth: 2.0,
    };
    let made =
        block_with_blind_hole([10.0, 12.0, 6.0], hole, &world(), Tolerance::default()).unwrap();
    let top = plane_face(&made.body, 2, 6.0);
    let area = made
        .body
        .face_area(top, &MeasureOptions::default().with_error(1e-9))
        .unwrap()
        .value();
    assert!((area - (120.0 - PI * 2.25)).abs() < 1e-8);
    // Midpoints of a grid of cells: the count of cells inside, times the cell
    // area, is off by at most the perimeter times the cell size.
    let (nx, ny) = (200, 240);
    let (dx, dy) = (10.0 / nx as f64, 12.0 / ny as f64);
    let tol = Tolerance::new(1e-3, 1e-11).unwrap();
    let mut inside = 0;
    for i in 0..nx {
        for j in 0..ny {
            let at = p((i as f64 + 0.5) * dx, (j as f64 + 0.5) * dy, 6.0);
            if locate(&made, top, at, tol) == PointInFace::Inside {
                inside += 1;
            }
        }
    }
    let counted = f64::from(inside) * dx * dy;
    let perimeter = 2.0 * (10.0 + 12.0) + TAU * 1.5;
    assert!(
        (counted - area).abs() <= perimeter * dx.max(dy),
        "counted {counted}, area {area}"
    );
}

#[test]
fn the_area_counted_on_a_face_is_the_area_that_test_support_integrates() {
    // A square under a half disc, with a round hole.
    let outer = vec![
        line(at(-4.0, 0.0), at(4.0, 0.0)),
        line(at(4.0, 0.0), at(4.0, 4.0)),
        ProfileCurve::Circle(arc(at(0.0, 4.0), 4.0, 0.0, PI)),
        line(at(-4.0, 4.0), at(-4.0, 0.0)),
    ];
    let hole = vec![ProfileCurve::Circle(arc(at(0.0, 3.5), 2.0, 0.0, TAU))];
    let made = solid(&with_holes(outer, vec![hole]), up(1.0));
    let body = made.body();
    let top = plane_face(body, 2, 1.0);
    let area = face_integral(body, top, &|_, normal| normal.length()).unwrap();
    // A cell is counted wrongly only if the outline passes through it. A piece
    // of a loop no longer than the side of a cell meets at most four cells, so
    // an outline of this length meets at most `4 * (length / side + loops)`.
    let (cells, side) = (128, 0.0625);
    let (length, loops) = (16.0 + 8.0 * PI, 2.0);
    let bound = 4.0 * side * (length + loops * side);
    let mut inside = 0;
    for i in 0..cells {
        for j in 0..cells {
            let x = -4.0 + (f64::from(i) + 0.5) * side;
            let y = (f64::from(j) + 0.5) * side;
            let found = locate_in_face(body, top, p(x, y, 1.0), Tolerance::default());
            if found.unwrap() == PointInFace::Inside {
                inside += 1;
            }
        }
    }
    let counted = f64::from(inside) * side * side;
    assert!(
        (counted - area).abs() <= bound,
        "counted {counted}, area {area}, bound {bound}"
    );
}

// --- errors --------------------------------------------------------------------------------------------

#[test]
fn a_point_that_is_not_finite_is_an_error() {
    let (made, top) = slab();
    for at in [
        p(f64::NAN, 3.0, 4.0),
        p(5.0, f64::INFINITY, 4.0),
        p(5.0, 3.0, f64::NEG_INFINITY),
    ] {
        assert_eq!(
            locate_in_face(&made.body, top, at, fine()),
            Err(LocateError::NonFinitePoint)
        );
    }
}

#[test]
fn a_face_that_is_not_in_the_body_is_a_stale_handle() {
    let (_, top) = slab();
    let empty = Body::new(IdSource::new());
    assert_eq!(
        locate_in_face(&empty, top, p(5.0, 3.0, 4.0), fine()),
        Err(LocateError::Topology(TopologyError::StaleHandle))
    );
}

// --- the nearer of several ---------------------------------------------------------------------------

#[test]
fn of_two_vertices_within_the_tolerance_the_nearer_is_returned() {
    let (made, top) = slab();
    // At the tolerance 4, (1, 2.5) is 2.7 from the corner (0, 0) and 3.6 from
    // (0, 6): both are within it.
    let found = locate(
        &made,
        top,
        p(1.0, 2.5, 4.0),
        Tolerance::new(4.0, 1e-11).unwrap(),
    );
    let PointInFace::OnVertex(v) = found else {
        panic!("within the tolerance of two vertices, got {found:?}");
    };
    assert!(vertex_at(&made.body, v, p(0.0, 0.0, 4.0)));
}

#[test]
fn of_two_edges_within_the_tolerance_the_nearer_is_returned() {
    let (mut made, top) = slab();
    let edge_of = |made: &TestBody, at: Point3| {
        let PointInFace::OnEdge(e) = locate(made, top, at, fine()) else {
            panic!("on an edge");
        };
        e
    };
    let (bottom, left) = (
        edge_of(&made, p(5.0, 0.0, 4.0)),
        edge_of(&made, p(0.0, 3.0, 4.0)),
    );
    made.body.set_edge_tolerance(bottom, Some(0.5)).unwrap();
    made.body.set_edge_tolerance(left, Some(0.5)).unwrap();
    // 0.4 from the left edge and 0.3 from the bottom one, 0.5 from the corner
    // at the session's tolerance of 0.25, which leaves the vertex out.
    assert_eq!(
        locate(&made, top, p(0.4, 0.3, 4.0), fine()),
        PointInFace::OnEdge(bottom)
    );
    assert_eq!(
        locate(&made, top, p(0.3, 0.4, 4.0), fine()),
        PointInFace::OnEdge(left)
    );
}

// --- a face with no edges ---------------------------------------------------------------------------------

#[test]
fn a_face_whose_only_boundary_is_a_vertex_has_that_vertex_and_nothing_inside() {
    use std::sync::Arc;
    let frame = world();
    let plane = Plane::new(
        frame,
        geometry::ParameterRange::new(-10.0, 10.0).unwrap(),
        geometry::ParameterRange::new(-10.0, 10.0).unwrap(),
        Tolerance::default(),
    )
    .unwrap();
    let mut body = Body::new(IdSource::new());
    let lone = body
        .make_vertex_face_shell(p(1.0, 1.0, 0.0), Arc::new(plane))
        .unwrap();
    let face = body.loops().get(lone).unwrap().face();
    let vertex = match body.loops().get(lone).unwrap().boundary() {
        topology::LoopBoundary::Vertex(v) => v,
        topology::LoopBoundary::HalfEdges(_) => panic!("a lone vertex"),
    };
    let tol = fine();
    assert_eq!(
        locate_in_face(&body, face, p(1.0, 1.1, 0.0), tol),
        Ok(PointInFace::OnVertex(vertex))
    );
    assert_eq!(
        locate_in_face(&body, face, p(1.0, 1.0 + 0.25, 0.0), tol),
        Ok(PointInFace::Outside)
    );
    assert_eq!(
        locate_in_face(&body, face, p(5.0, 5.0, 0.0), tol),
        Ok(PointInFace::Outside)
    );

    // A face on a surface of a kind that is not known is not one that can be
    // asked: here a plane that is not itself a `Plane`.
    struct Foreign(Plane);
    impl geometry::Surface for Foreign {
        fn u_domain(&self) -> geometry::ParameterRange {
            self.0.u_domain()
        }
        fn v_domain(&self) -> geometry::ParameterRange {
            self.0.v_domain()
        }
        fn evaluate(&self, u: f64, v: f64) -> Result<Point3, geometry::GeometryError> {
            self.0.evaluate(u, v)
        }
        fn derivatives(
            &self,
            u: f64,
            v: f64,
            order: usize,
        ) -> Result<geometry::SurfaceDerivatives, geometry::GeometryError> {
            self.0.derivatives(u, v, order)
        }
        fn normal(&self, u: f64, v: f64) -> Result<Vector3, geometry::GeometryError> {
            self.0.normal(u, v)
        }
        fn bounding_box(&self) -> Result<geometry::BoundingBox, geometry::GeometryError> {
            self.0.bounding_box()
        }
        fn as_any(&self) -> &dyn std::any::Any {
            self
        }
        fn moved(
            &self,
            transform: &geometry::RigidTransform,
        ) -> Result<Arc<dyn geometry::Surface + Send + Sync>, geometry::GeometryError> {
            self.0.moved(transform)
        }
    }
    let foreign = Foreign(
        Plane::new(
            frame,
            geometry::ParameterRange::new(-10.0, 10.0).unwrap(),
            geometry::ParameterRange::new(-10.0, 10.0).unwrap(),
            Tolerance::default(),
        )
        .unwrap(),
    );
    let mut body = Body::new(IdSource::new());
    let lone = body
        .make_vertex_face_shell(p(2.0, 0.0, 0.0), Arc::new(foreign))
        .unwrap();
    let face = body.loops().get(lone).unwrap().face();
    assert_eq!(
        locate_in_face(&body, face, p(0.0, 2.0, 0.0), tol),
        Err(LocateError::UnsupportedSurface)
    );
}
