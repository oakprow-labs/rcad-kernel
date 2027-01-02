//! Edges that lie in the plane of a face and share only points with it, and
//! those that share a stretch.

use super::*;
use crate::edge_contacts::touching_contacts;
use crate::face_pairs::faces_by_id;
use crate::locate::boundary_of;
use crate::new_vertices::circles_apart;
use crate::new_vertices::lying::shares_only_points;
use crate::test_lean::{Off, cut_at_a_lean};
use crate::{BooleanOptions, Operation, boolean};
use geometry::{Circle, Curve, Cylinder, Ellipse, ParameterRange, RigidTransform};
use std::f64::consts::{FRAC_1_SQRT_2, PI, TAU};

/// The two bodies as they are, and both moved to each of eight places.
fn everywhere(a: &Body, b: &Body, check: impl Fn(&Body, &Body, &RigidTransform, &str)) {
    let mut places = Placements::new(29, 50.0, tolerance()).unwrap();
    let turned = (0..8).map(|i| (places.general(), format!("turned {i}")));
    for (place, what) in [(upright([0.0; 3]), "level".to_string())]
        .into_iter()
        .chain(turned)
    {
        let moved = RigidTransform::new(place);
        let (mut a, mut b) = pair(a, b);
        a.transform(&moved, tolerance()).unwrap();
        b.transform(&moved, tolerance()).unwrap();
        check(&a, &b, &moved, &what);
    }
}

/// Both orders give one vertex, at `at`.
fn assert_one_vertex(a: &Body, b: &Body, at: [f64; 3]) {
    everywhere(a, b, |a, b, moved, what| {
        let [x, y, z] = at;
        let at = moved.apply_point(p(x, y, z)).unwrap();
        for (a, b) in [(a, b), (b, a)] {
            let vertices =
                new_vertices(a, b, tolerance()).unwrap_or_else(|error| panic!("{what}: {error:?}"));
            assert_eq!(vertices.len(), 1, "{what}: {vertices:?}");
            let off = (vertices[0].position - at).length();
            assert!(off < 2.0 * T, "{what}: {off}");
        }
    });
}

fn assert_edge_on_face(a: &Body, b: &Body) {
    everywhere(a, b, |a, b, _, what| {
        for (a, b) in [(a, b), (b, a)] {
            let fault = refused(a, b);
            assert!(
                matches!(fault, BooleanFault::EdgeOnFace { .. }),
                "{what}: {fault:?}"
            );
        }
    });
}

fn cube() -> Body {
    boxed([0.0; 3], [8.0; 3])
}

/// A block whose corner is at `corner`, its first side along `x` and its
/// second a quarter turn further round the upright axis.
fn level_block(corner: [f64; 3], [x, y]: [f64; 2], size: [f64; 3]) -> Body {
    let [a, b, c] = corner;
    let up = Vector3::new(0.0, 0.0, 1.0);
    let place = frame(p(a, b, c), up, Vector3::new(x, y, 0.0));
    block(size, &place, tolerance()).unwrap().body
}

/// The edge of `body` from y = `from` to y = `to` along the line x = z = 8.
fn along_the_line(shape: &Shape, from: f64, to: f64) -> StableId {
    let found = shape.edges.iter().find(|(_, bound)| {
        let curve = shape.body.edges().get(bound.handle).unwrap().curve();
        let domain = curve.domain();
        let mut ends = [domain.start(), domain.end()].map(|t| curve.evaluate(t).unwrap());
        ends.sort_by(|a, b| a.y.total_cmp(&b.y));
        ends == [p(8.0, from, 8.0), p(8.0, to, 8.0)]
    });
    *found.unwrap().0
}

/// The cube and a box that shares the line x = z = 8 with it from y = 2 to 6.
fn sharing_a_line() -> (Body, Body) {
    pair(&cube(), &boxed([8.0, 2.0, 8.0], [12.0, 6.0, 12.0]))
}

#[test]
fn a_lying_edge_has_a_hit_at_each_of_its_ends() {
    let (a, b) = sharing_a_line();
    let shapes = [Shape::new(&a).unwrap(), Shape::new(&b).unwrap()];
    let (_, lying, ..) = meet(&shapes, tolerance(), &mut Vec::new()).unwrap();
    let edge = along_the_line(&shapes[1], 2.0, 6.0);
    let found: Vec<_> = lying.iter().filter(|l| (l.0, l.1) == (1, edge)).collect();
    assert!(!found.is_empty());
    for &one in found {
        let hits = lying_ends(&shapes, &[one], tolerance()).unwrap();
        let mut at: Vec<_> = hits.iter().map(|hit| hit.at.y).collect();
        at.sort_by(f64::total_cmp);
        assert_eq!(at, [2.0, 6.0]);
    }
}

#[test]
fn edges_that_run_together_pass_nowhere_if_either_of_them_lies() {
    let (a, b) = sharing_a_line();
    let shapes = [Shape::new(&a).unwrap(), Shape::new(&b).unwrap()];
    let (_, _, todo) = meet(&shapes, tolerance(), &mut Vec::new()).unwrap();
    let edges = [
        along_the_line(&shapes[0], 0.0, 8.0),
        along_the_line(&shapes[1], 2.0, 6.0),
    ];
    let face = *shapes[0].faces.keys().next().unwrap();
    let passed = |lying: &[(usize, StableId, StableId)]| {
        let hits = passing(&shapes, &todo, &[], lying, tolerance()).unwrap();
        hits.iter()
            .filter(|hit| (hit.side, hit.edge) == (0, edges[0]))
            .filter(|hit| hit.on_edge.map(|on| on.0) == Some(edges[1]))
            .count()
    };
    assert!(passed(&[]) > 0);
    assert_eq!(passed(&[(0, edges[0], face)]), 0);
    assert_eq!(passed(&[(1, edges[1], face)]), 0);
}

#[test]
fn boxes_that_share_one_corner_have_one_vertex_old_on_both() {
    let (a, b) = pair(&cube(), &boxed([8.0; 3], [12.0; 3]));
    assert_one_vertex(&a, &b, [8.0; 3]);
    assert_eq!(found(&a, &b)[0].old.len(), 2);
}

#[test]
fn a_bar_with_one_corner_on_the_middle_of_a_top_edge_has_one_vertex_there() {
    let s = FRAC_1_SQRT_2;
    let bar = level_block([8.0, 4.0, 8.0], [s, -s], [4.0, 2.0, 2.0]);
    let (a, b) = pair(&cube(), &bar);
    assert_one_vertex(&a, &b, [8.0, 4.0, 8.0]);
}

#[test]
fn a_level_edge_that_passes_a_corner_of_the_top_on_a_diagonal_has_one_vertex_there() {
    // From 2 sqrt 2 before the corner to as far past it.
    let s = FRAC_1_SQRT_2;
    let bar = level_block([6.0, 10.0, 8.0], [s, -s], [4.0 / s, 2.0, 2.0]);
    let (a, b) = pair(&cube(), &bar);
    assert_one_vertex(&a, &b, [8.0; 3]);
}

#[test]
fn a_stretch_as_long_as_the_tolerance_is_refused_and_a_shorter_one_is_a_point() {
    // A block beyond the front of the top, from `over` before the corner at
    // x = 0 to past it. The top edge starts at that corner.
    let cube = boxed([-8.0, 0.0, 0.0], [0.0, 8.0, 8.0]);
    let beyond = |over: f64| {
        let block = level_block([-over, 0.0, 8.0], [0.0, -1.0], [4.0, 4.0, 4.0]);
        pair(&cube, &block)
    };
    for over in [T, 2.0 * T] {
        let (a, b) = beyond(over);
        for (a, b) in [(&a, &b), (&b, &a)] {
            let fault = refused(a, b);
            assert!(
                matches!(fault, BooleanFault::EdgeOnFace { .. }),
                "{over}: {fault:?}"
            );
        }
    }
    // The largest that a coordinate of the box's size can tell from T.
    let (a, b) = beyond((8.0 + T).next_down() - 8.0);
    for (a, b) in [(&a, &b), (&b, &a)] {
        assert_eq!(found(a, b).len(), 1);
    }
}

#[test]
fn a_corner_short_of_an_edge_in_its_plane_touches_it_only_below_the_tolerance() {
    // The top edge is on x = 0, so that the gap is exact.
    let cube = boxed([-8.0, 0.0, 0.0], [0.0, 8.0, 8.0]);
    let s = FRAC_1_SQRT_2;
    let short_by = |gap: f64| {
        let bar = level_block([gap, 4.0, 8.0], [s, -s], [4.0, 2.0, 2.0]);
        pair(&cube, &bar)
    };
    for gap in [0.5 * T, T.next_down()] {
        let (a, b) = short_by(gap);
        for (a, b) in [(&a, &b), (&b, &a)] {
            assert_eq!(found(a, b).len(), 1, "{gap}");
        }
    }
    for gap in [T, T.next_up(), 1.5 * T] {
        let (a, b) = short_by(gap);
        assert!(found(&a, &b).is_empty(), "{gap}");
        assert!(found(&b, &a).is_empty(), "{gap}");
    }
}

#[test]
fn edges_of_a_body_that_stands_on_a_face_are_no_refusal() {
    let s = FRAC_1_SQRT_2;
    for other in [
        boxed([-2.0, 3.0, 8.0], [10.0, 5.0, 10.0]),
        level_block([-2.0, -2.0, 8.0], [s, s], [12.0 / s, 2.0, 2.0]),
        level_block([8.0, 8.0, 8.0], [-s, -s], [4.0, 2.0, 2.0]),
    ] {
        everywhere(&cube(), &other, |a, b, _, what| {
            for (a, b) in [(a, b), (b, a)] {
                let found = new_vertices(a, b, tolerance());
                // By hand, four for each of the three.
                assert_eq!(found.map(|v| v.len()).ok(), Some(4), "{what}");
            }
        });
    }
}

#[test]
fn edges_of_a_body_sunk_flush_are_no_refusal() {
    let s = FRAC_1_SQRT_2;
    for other in [
        boxed([-2.0, 3.0, 6.0], [10.0, 5.0, 8.0]),
        cube(),
        level_block([-2.0, -2.0, 6.0], [s, s], [12.0 / s, 2.0, 2.0]),
        level_block([8.0, 8.0, 6.0], [-s, -s], [4.0, 2.0, 2.0]),
    ] {
        let (a, b) = pair(&cube(), &other);
        for (a, b) in [(&a, &b), (&b, &a)] {
            let found = new_vertices(a, b, tolerance());
            assert!(found.is_ok(), "{found:?}");
        }
    }
}

#[test]
fn edges_that_share_a_stretch_with_a_face_are_still_refused() {
    let s = FRAC_1_SQRT_2;
    // Two tolerances short of flush, and within what each stores.
    let down = 2.0 * T;
    let short = |body: Body| stored(&body, 3.0 * T);
    let others = [
        // Sunk across the top, and the same cube.
        short(boxed([-2.0, 3.0, 6.0], [10.0, 5.0, 8.0 - down])),
        short(boxed([down; 3], [8.0 - down; 3])),
        // Sunk into the top from corner to corner, on its diagonal.
        short(level_block(
            [-2.0, -2.0, 6.0 - down],
            [s, s],
            [12.0 / s, 2.0, 2.0],
        )),
        // Sunk into the top from a corner.
        short(level_block(
            [8.0, 8.0, 6.0 - down],
            [-s, -s],
            [4.0, 2.0, 2.0],
        )),
        // A drum that stands over the top.
        short(round(2.0, 4.0, &upright([4.0, 4.0, 8.0 + down]))),
    ];
    for other in others {
        let (a, b) = pair(&cube(), &other);
        assert_edge_on_face(&a, &b);
    }
}

#[test]
fn a_drum_that_stands_on_the_top_has_one_new_vertex_at_its_seam() {
    let (a, b) = pair(&cube(), &round(2.0, 4.0, &upright([4.0, 4.0, 8.0])));
    for (a, b) in [(&a, &b), (&b, &a)] {
        assert_eq!(found(a, b).len(), 1);
    }
}

#[test]
fn a_box_on_part_of_an_edge_line_only_touches_it_and_is_answered() {
    let (a, b) = pair(&cube(), &boxed([2.0, 8.0, 8.0], [6.0, 12.0, 12.0]));
    for (a, b) in [(&a, &b), (&b, &a)] {
        assert_eq!(found(a, b).len(), 2);
    }
}

/// What `shares_only_points` says of `curve` and the top of the cube
/// `[-8, 0] x [0, 8] x [0, 8]`, which has a corner at `(0, 0, 8)`.
fn only_points(curve: &(dyn Curve + Send + Sync), contacts: &[Point3], reach: f64) -> bool {
    let cube = boxed([-8.0, 0.0, 0.0], [0.0, 8.0, 8.0]);
    let inside = p(-4.0, 4.0, 8.0);
    let top = faces_by_id(&cube)
        .into_iter()
        .find(|&face| {
            locate_in_face(&cube, face, inside, tolerance()).unwrap() != PointInFace::Outside
        })
        .unwrap();
    let bounds: Vec<&Edge> = boundary_of(&cube, top)
        .unwrap()
        .halfedges
        .iter()
        .map(|&h| cube.halfedges().get(h).unwrap().edge())
        .map(|edge| cube.edges().get(edge).unwrap())
        .collect();
    let reach = Tolerance::new(reach, 1e-11).unwrap();
    shares_only_points((&cube, top), curve, &bounds, contacts, tolerance(), reach).unwrap()
}

fn segment(from: Point3, to: Point3) -> Line {
    Line::between(from, to, tolerance()).unwrap()
}

#[test]
fn an_overlap_with_an_edge_of_the_face_is_a_point_only_below_the_tolerance() {
    let corner = p(0.0, 0.0, 8.0);
    for (over, want) in [
        (0.5 * T, true),
        (T.next_down(), true),
        (T, false),
        (2.0 * T, false),
    ] {
        let start = p(-over, 0.0, 8.0);
        let line = segment(start, p(4.0, 0.0, 8.0));
        assert_eq!(only_points(&line, &[start, corner], T), want, "{over}");
    }
}

#[test]
fn a_closed_rim_cut_once_at_its_seam_is_not_taken_for_a_short_piece() {
    // It touches the edge on x = 0 from inside, and starts there.
    let centre = p(-2.0, 4.0, 8.0);
    let z = Vector3::new(0.0, 0.0, 1.0);
    let place = frame(centre, z, Vector3::new(1.0, 0.0, 0.0));
    let turn = ParameterRange::new(0.0, TAU).unwrap();
    let rim = Circle::new(place, 2.0, turn, tolerance()).unwrap();
    assert!(!only_points(&rim, &[p(0.0, 4.0, 8.0)], T));
}

#[test]
fn the_middle_of_a_piece_is_held_to_the_reach_and_not_to_the_tolerance() {
    // From the corner out beside the edge on y = 0: the middle is 4 T off it.
    let corner = p(0.0, 0.0, 8.0);
    let line = segment(corner, p(-16.0 * T, -8.0 * T, 8.0));
    assert!(only_points(&line, &[corner], T));
    assert!(!only_points(&line, &[corner], 8.0 * T));
}

#[test]
fn a_contact_is_explained_only_by_a_meeting_within_the_tolerance() {
    let s = FRAC_1_SQRT_2;
    // Across the corner, `out` from it and away from the face.
    let across = |out: f64| {
        let [x, y] = [out * s, -out * s];
        segment(p(x - 4.0, y - 4.0, 8.0), p(x + 4.0, y + 4.0, 8.0))
    };
    let corner = p(0.0, 0.0, 8.0);
    // Met at the reach and not at the tolerance: across the corner, and an end
    // that stops short of the edge on x = 0.
    assert!(!only_points(&across(2.0 * T), &[corner], 8.0 * T));
    let end = p(2.0 * T, 4.0, 8.0);
    let stops = segment(p(4.0, 4.0, 8.0), end);
    assert!(!only_points(&stops, &[end], 8.0 * T));
    // Met at the corner, with a contact along the line away from the meeting.
    let through = across(0.0);
    assert!(only_points(&through, &[corner], 8.0 * T));
    for gap in [T, 2.0 * T] {
        let contact = p(gap, gap, 8.0);
        assert!(!only_points(&through, &[contact], 8.0 * T), "{gap}");
    }
}

#[test]
fn a_curve_that_cannot_be_intersected_is_not_taken_for_points() {
    let line = segment(p(-4.0, 4.0, 8.0 + 2.0 * T), p(4.0, 4.0, 8.0 + 2.0 * T));
    assert!(!only_points(&line, &[], T));
}

/// Part of a circle of radius `radius` about z, its centre at `centre`, from
/// `from` to `to` radians.
fn circle(centre: [f64; 3], radius: f64, [from, to]: [f64; 2]) -> Circle {
    let [x, y, z] = centre;
    let turn = ParameterRange::new(from, to).unwrap();
    Circle::new(frame_at(p(x, y, z)), radius, turn, tolerance()).unwrap()
}

#[test]
fn circles_are_apart_by_radius_centre_and_tilt() {
    let whole = |centre, radius| circle(centre, radius, [0.0, TAU]);
    let one = whole([0.0; 3], 2.0);
    for (other, apart) in [
        (whole([0.0; 3], 2.0 + T), T),
        (whole([T, 0.0, 0.0], 2.0), T),
        (whole([0.0, 0.0, T], 2.0), T),
        (whole([0.0, T / 2.0, 0.0], 2.0 + T / 2.0), T),
    ] {
        assert_eq!(circles_apart(&one, &other), apart);
        assert_eq!(circles_apart(&other, &one), apart);
    }
    // The tilt counts with the larger radius, and either way up is one.
    let sin = T / 4.0;
    for up in [1.0, -1.0] {
        let normal = Vector3::new(sin, 0.0, up * (1.0 - sin * sin).sqrt());
        let across = Vector3::new(0.0, 1.0, 0.0);
        let place = Frame::new(p(0.0, 0.0, 0.0), normal, across, tolerance()).unwrap();
        let tilted = Circle::new(place, 2.0, ParameterRange::FULL_TURN, tolerance()).unwrap();
        let wider = whole([0.0; 3], 4.0);
        let apart = circles_apart(&wider, &tilted);
        assert!((apart - (2.0 + T)).abs() < 1e-12, "{apart}");
    }
}

#[test]
fn circles_are_one_only_strictly_under_the_reach() {
    let one = circle([0.0; 3], 2.0, [0.0, TAU]);
    for (radius, together) in [
        ((2.0 + T).next_down(), true),
        (2.0 + T, false),
        ((2.0 + T).next_up(), false),
    ] {
        let other = circle([0.0; 3], radius, [0.0, TAU]);
        assert_eq!(run_together(&one, &other, tolerance()), Ok(together));
    }
    for (off, together) in [(T.next_down(), true), (T, false), (T.next_up(), false)] {
        let other = circle([off, 0.0, 0.0], 2.0, [0.0, TAU]);
        assert_eq!(run_together(&one, &other, tolerance()), Ok(together));
    }
}

#[test]
fn arcs_run_together_only_where_they_share_a_stretch() {
    let arc = |from: f64, to: f64| circle([0.0; 3], 2.0, [from * PI, to * PI]);
    let whole = circle([0.0; 3], 2.0, [0.0, TAU]);
    for (one, other, together) in [
        (whole, arc(0.25, 0.5), true),
        (arc(0.0, 1.5), arc(1.0, 2.5), true),
        (arc(0.0, 1.0), arc(0.5, 1.5), true),
        (arc(0.0, 1.0), arc(0.0, 1.0), true),
        // Halves of one circle share both ends, and no stretch.
        (arc(0.0, 1.0), arc(1.0, 2.0), false),
        (arc(0.0, 0.5), arc(0.5, 1.0), false),
        (arc(0.0, 0.5), arc(1.0, 1.5), false),
    ] {
        for (a, b) in [(&one, &other), (&other, &one)] {
            assert_eq!(run_together(a, b, tolerance()), Ok(together), "{a:?} {b:?}");
        }
    }
}

/// What `check_lying` says of the bottom rim of a drum of `radius` that stands
/// at the height `z`, lying in the wall of one of radius 2 from 0 to 4.
fn lying_in_the_wall(radius: f64, z: f64, seam: f64, curved: bool) -> Result<(), NewVertexError> {
    let drum = |radius, z, seam: f64| {
        let up = Vector3::new(0.0, 0.0, 1.0);
        let out = Vector3::new(seam.cos(), seam.sin(), 0.0);
        let base = Frame::new(p(0.0, 0.0, z), up, out, tolerance()).unwrap();
        cylinder(radius, 4.0, &base, tolerance()).unwrap().body
    };
    rim_in_the_wall(&drum(2.0, 0.0, 0.0), &drum(radius, z, seam), z, curved)
}

/// What `check_lying` says of the rim of `high` whose start is at the height
/// `z`, lying in the wall of `low`.
fn rim_in_the_wall(low: &Body, high: &Body, z: f64, curved: bool) -> Result<(), NewVertexError> {
    let at_the_height = |curve: &(dyn Curve + Send + Sync)| {
        let start = curve.evaluate(curve.domain().start()).unwrap();
        curve.as_any().is::<Circle>() && start.z == z
    };
    edge_in_the_wall(low, high, at_the_height, curved)
}

/// What `check_lying` says of the first edge of `high` that is `wanted`, lying
/// in the wall of `low`.
fn edge_in_the_wall(
    low: &Body,
    high: &Body,
    wanted: impl Fn(&(dyn Curve + Send + Sync)) -> bool,
    curved: bool,
) -> Result<(), NewVertexError> {
    let (low, high) = pair(low, high);
    let shapes = [Shape::new(&low).unwrap(), Shape::new(&high).unwrap()];
    let (&face, _) = shapes[0]
        .faces
        .iter()
        .find(|&(_, &face)| {
            let surface = low.faces().get(face).unwrap().surface();
            surface.as_any().is::<Cylinder>()
        })
        .unwrap();
    let (&edge, _) = shapes[1]
        .edges
        .iter()
        .find(|&(_, bound)| wanted(high.edges().get(bound.handle).unwrap().curve()))
        .unwrap();
    check_lying(&shapes, &[], &[(1, edge, face)], tolerance(), curved)
}

#[test]
fn a_rim_lies_in_a_wall_only_along_its_edges() {
    let is_on_face = |found| {
        matches!(
            found,
            Err(NewVertexError::Fault(BooleanFault::EdgeOnFace { .. }))
        )
    };
    assert_eq!(lying_in_the_wall(2.0, 4.0, 0.0, true), Ok(()));
    assert!(is_on_face(lying_in_the_wall(2.0, 4.0, 0.0, false)));
    assert!(is_on_face(lying_in_the_wall(2.0, 2.0, 0.0, false)));
    assert!(is_on_face(lying_in_the_wall(2.0 - T, 4.0, 0.0, true)));
}

// Whether the rim is one with the wall beside it is judged at the contact.
#[test]
fn a_rim_inside_a_wall_is_let_lie_there() {
    for step in 0..16 {
        let seam = f64::from(step) * TAU / 16.0;
        assert_eq!(lying_in_the_wall(2.0, 2.0, seam, true), Ok(()), "{seam}");
    }
}

// A drum cut off at a lean ends in an ellipse, here inside the wall of a whole
// drum of the same radius. In a wall only a circle is let lie.
#[test]
fn an_ellipse_inside_a_wall_is_refused() {
    let up = Vector3::new(0.0, 0.0, 1.0);
    let east = Vector3::new(1.0, 0.0, 0.0);
    let base = Frame::new(p(0.0, 0.0, 0.0), up, east, tolerance()).unwrap();
    let long = cylinder(2.0, 8.0, &base, tolerance()).unwrap().body;
    let normal = Vector3::new(0.0, FRAC_1_SQRT_2, FRAC_1_SQRT_2);
    let along = Vector3::new(0.0, FRAC_1_SQRT_2, -FRAC_1_SQRT_2);
    let corner = p(-10.0, 0.0, 4.0) - along * 10.0;
    let lean = Frame::new(corner, normal, east, tolerance()).unwrap();
    let tool = block([20.0; 3], &lean, tolerance()).unwrap().body;
    let (drum, tool) = pair(&long, &tool);
    let options = BooleanOptions::default().with_tolerance(tolerance());
    let cut = boolean(drum, tool, Operation::Subtraction, options)
        .unwrap()
        .into_body();
    let oval = |curve: &(dyn Curve + Send + Sync)| curve.as_any().is::<Ellipse>();
    let found = edge_in_the_wall(&long, &cut, oval, true);
    assert!(
        matches!(
            found,
            Err(NewVertexError::Fault(BooleanFault::EdgeOnFace { .. }))
        ),
        "{found:?}"
    );
}

// A rim whose radius is off by the tolerance is, by rounding, within it of the
// wall's rim at some points, and is not one circle with it.
#[test]
fn a_rim_lies_along_the_edge_of_a_wall_only_if_the_two_circles_are_one() {
    for step in 0..64 {
        let seam = f64::from(step) * TAU / 64.0;
        assert_eq!(lying_in_the_wall(2.0 - T / 2.0, 4.0, seam, true), Ok(()));
        let found = lying_in_the_wall(2.0 - T, 4.0, seam, true);
        assert!(
            matches!(
                found,
                Err(NewVertexError::Fault(BooleanFault::EdgeOnFace { .. }))
            ),
            "{seam}: {found:?}"
        );
    }
}

/// An arc of radius 2 about z, `steps` twelfths of a half turn long from `from`
/// of them, on a frame that is `turned` of them round from x.
fn stepped_arc(from: u32, steps: u32, turned: u32) -> Circle {
    let step = PI / 12.0;
    let round = f64::from(turned) * step;
    let out = Vector3::new(round.cos(), round.sin(), 0.0);
    let up = Vector3::new(0.0, 0.0, 1.0);
    let place = Frame::new(p(0.0, 0.0, 0.0), up, out, tolerance()).unwrap();
    let start = f64::from(from) * step - round;
    let range = ParameterRange::new(start, start + f64::from(steps) * step).unwrap();
    Circle::new(place, 2.0, range, tolerance()).unwrap()
}

// The angle of the start of an arc can be measured as a whole turn on, by
// rounding, so that the stretch from it is found only going round past it. Which
// frames do that depends on the maths library, so all of them are asked.
#[test]
fn arcs_run_together_wherever_the_start_of_either_is_measured() {
    for [one, other] in [[(22, 12), (2, 12)], [(0, 17), (21, 6)]] {
        for first in 0..24 {
            for second in 0..24 {
                let a = stepped_arc(one.0, one.1, first);
                let b = stepped_arc(other.0, other.1, second);
                for (a, b) in [(&a, &b), (&b, &a)] {
                    let found = run_together(a, b, tolerance());
                    assert_eq!(found, Ok(true), "{one:?} {first}, {other:?} {second}");
                }
            }
        }
    }
}

/// A drum of radius 2 from 0 to 4 with the half of it where y is positive taken
/// away above 2, so that its wall has a step.
fn stepped_drum() -> Body {
    let up = Vector3::new(0.0, 0.0, 1.0);
    let out = Vector3::new(1.0, 0.0, 0.0);
    let base = Frame::new(p(0.0, 0.0, 0.0), up, out, tolerance()).unwrap();
    let corner = Frame::new(p(-4.0, 0.0, 2.0), up, out, tolerance()).unwrap();
    let drum = cylinder(2.0, 4.0, &base, tolerance()).unwrap().body;
    let tool = block([8.0, 4.0, 4.0], &corner, tolerance()).unwrap().body;
    let (drum, tool) = pair(&drum, &tool);
    let options = BooleanOptions::default().with_tolerance(tolerance());
    boolean(drum, tool, Operation::Subtraction, options)
        .unwrap()
        .into_body()
}

/// A drum of radius 2 from 2 to 6, its seam `seam` radians round from x.
fn on_the_step(seam: f64) -> Body {
    let up = Vector3::new(0.0, 0.0, 1.0);
    let out = Vector3::new(seam.cos(), seam.sin(), 0.0);
    let base = Frame::new(p(0.0, 0.0, 2.0), up, out, tolerance()).unwrap();
    cylinder(2.0, 4.0, &base, tolerance()).unwrap().body
}

#[test]
fn a_rim_partly_along_the_edge_of_a_wall_and_partly_inside_it_is_let_lie_there() {
    let low = stepped_drum();
    for eighth in 0..8 {
        let high = on_the_step(f64::from(eighth) * PI / 4.0);
        assert_eq!(rim_in_the_wall(&low, &high, 2.0, true), Ok(()), "{eighth}");
    }
}

#[test]
fn a_rim_partly_along_the_edge_of_a_wall_that_faces_the_same_way_is_taken() {
    let low = stepped_drum();
    for eighth in 0..8 {
        let high = on_the_step(f64::from(eighth) * PI / 4.0);
        let (low, high) = pair(&low, &high);
        for (a, b) in [(&low, &high), (&high, &low)] {
            let found = touching_contacts(a, b, tolerance());
            assert!(found.is_ok(), "{eighth}: {found:?}");
            // 12 pi and 16 pi, which share half of the drum from 2 to 4.
            let (a, b) = pair(a, b);
            let options = BooleanOptions::default().with_tolerance(tolerance());
            let union = boolean(a, b, Operation::Union, options).unwrap();
            let volume = union.body().volume(&Default::default()).unwrap().value();
            assert!((volume - 24.0 * PI).abs() < 1e-6, "{eighth}: {volume}");
        }
    }
}

// Half of the rim at the height of the step is along the wall's edge, and the
// other half is inside the wall.
#[test]
fn a_rim_partly_along_the_edge_of_a_wall_and_partly_inside_it_is_refused() {
    let low = stepped_drum();
    for eighth in 0..8 {
        // Its top is cut at a lean inside the wall that goes on up.
        let high = on_the_step(f64::from(eighth) * PI / 4.0);
        let top = Frame::new(
            p(0.0, 0.0, 3.0),
            Vector3::new(0.0, 0.0, 1.0),
            Vector3::new(1.0, 0.0, 0.0),
            tolerance(),
        )
        .unwrap();
        let cut = cut_at_a_lean(&high, &top, 0.25, Off::Above, 16.0, tolerance());
        let (low, high) = pair(&low, &cut);
        for (a, b) in [(&low, &high), (&high, &low)] {
            let found = touching_contacts(a, b, tolerance());
            assert!(
                matches!(
                    found,
                    Err(NewVertexError::Fault(BooleanFault::EdgeOnFace { .. }))
                ),
                "{eighth}: {found:?}"
            );
            for operation in [
                Operation::Union,
                Operation::Intersection,
                Operation::Subtraction,
            ] {
                let (a, b) = pair(a, b);
                let options = BooleanOptions::default().with_tolerance(tolerance());
                let refused = boolean(a, b, operation, options).unwrap_err();
                let fault = refused.fault();
                assert!(
                    matches!(fault, BooleanFault::EdgeOnFace { .. }),
                    "{eighth} {operation:?}: {fault:?}"
                );
            }
        }
    }
}
