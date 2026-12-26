//! New arcs (docs/plan.md P5-23).
//!
//! The arcs of each pair of bodies are listed by hand, by their ends. The
//! tolerance is `2^-10` mm, so that a test can stand exactly at a limit and one
//! ulp each side.

use super::*;
use crate::new_vertices::{EdgeAt, new_vertices};
use construct::{Profile, ProfileCurve};
use geometry::{Frame, Line, Vector3};
use std::collections::BTreeMap;
use std::f64::consts::{PI, TAU};
use test_bodies::placements::Placements;
use test_bodies::{block, cylinder};
use topology::IdSource;

const T: f64 = 1.0 / 1024.0;

fn tolerance() -> Tolerance {
    Tolerance::new(T, 1e-11).unwrap()
}

fn p([x, y, z]: [f64; 3]) -> Point3 {
    Point3::new(x, y, z)
}

fn frame(origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let v = |[x, y, z]: [f64; 3]| Vector3::new(x, y, z);
    Frame::new(p(origin), v(z), v(x), tolerance()).unwrap()
}

fn upright(origin: [f64; 3]) -> Frame {
    frame(origin, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn boxed(low: [f64; 3], high: [f64; 3]) -> Body {
    let size = [0, 1, 2].map(|k| high[k] - low[k]);
    block(size, &upright(low), tolerance()).unwrap().body
}

fn drum(radius: f64, height: f64, place: &Frame) -> Body {
    cylinder(radius, height, place, tolerance()).unwrap().body
}

/// The two bodies as copies on one ID source, so that they share no ID.
fn pair(a: &Body, b: &Body) -> (Body, Body) {
    let ids = IdSource::new();
    let mut first = Body::new(ids.clone());
    first.copy_from_with_new_ids(a).unwrap();
    let mut second = Body::new(ids);
    second.copy_from_with_new_ids(b).unwrap();
    (first, second)
}

fn cube_pair() -> (Body, Body) {
    pair(&boxed([0.0; 3], [8.0; 3]), &boxed([4.0; 3], [12.0; 3]))
}

fn vertices_of(a: &Body, b: &Body) -> Vec<NewVertex> {
    new_vertices(a, b, tolerance()).unwrap()
}

fn arcs_of(a: &Body, b: &Body, vertices: &[NewVertex]) -> Result<Vec<NewArc>, NewArcError> {
    new_arcs(a, b, vertices, tolerance())
}

fn arcs(a: &Body, b: &Body) -> (Vec<NewVertex>, Vec<NewArc>) {
    let vertices = vertices_of(a, b);
    let arcs = arcs_of(a, b, &vertices).unwrap();
    (vertices, arcs)
}

/// A point in thousandths, whatever the last bits of it are.
fn key(at: Point3) -> [i64; 3] {
    [at.x, at.y, at.z].map(|c| (c * 1000.0).round() as i64)
}

type Listed = Vec<[[i64; 3]; 3]>;

/// The ends of each arc, the lesser first, and its midpoint, in order.
fn listed(arcs: &[NewArc]) -> Listed {
    let mut found: Listed = arcs
        .iter()
        .map(|arc| {
            let at = |t| key(arc.point(t).unwrap());
            let mut ends = [at(arc.from), at(arc.to)];
            ends.sort();
            [ends[0], ends[1], at(0.5 * (arc.from + arc.to))]
        })
        .collect();
    found.sort();
    found
}

/// A straight arc from `a` to `b`.
fn straight(a: [f64; 3], b: [f64; 3]) -> [[i64; 3]; 3] {
    let middle = [0, 1, 2].map(|k| 0.5 * (a[k] + b[k]));
    let mut ends = [key(p(a)), key(p(b))];
    ends.sort();
    [ends[0], ends[1], key(p(middle))]
}

/// An arc from `a` to `b` through `middle`.
fn bent(a: [f64; 3], b: [f64; 3], middle: [f64; 3]) -> [[i64; 3]; 3] {
    let [x, y, _] = straight(a, b);
    [x, y, key(p(middle))]
}

fn sorted(mut arcs: Listed) -> Listed {
    arcs.sort();
    arcs
}

fn assert_ends_are_vertices(vertices: &[NewVertex], arcs: &[NewArc]) {
    for arc in arcs {
        let ends = arc.ends.unwrap();
        for (end, t) in ends.into_iter().zip([arc.from, arc.to]) {
            let gap = arc.point(t).unwrap() - vertices[end].position;
            assert!(gap.length() < T, "{arc:?}");
        }
    }
}

#[test]
fn two_boxes_that_cross_at_a_corner_have_six_arcs_each_once() {
    let (a, b) = cube_pair();
    let (vertices, arcs) = arcs(&a, &b);
    let corners = [
        [8.0, 4.0, 4.0],
        [8.0, 8.0, 4.0],
        [4.0, 8.0, 4.0],
        [4.0, 8.0, 8.0],
        [4.0, 4.0, 8.0],
        [8.0, 4.0, 8.0],
    ];
    let want = (0..6).map(|i| straight(corners[i], corners[(i + 1) % 6]));
    assert_eq!(listed(&arcs), sorted(want.collect()));
    assert_ends_are_vertices(&vertices, &arcs);
    for arc in &arcs {
        assert_eq!(arc.tolerance, None);
        let middle = arc.point(0.5 * (arc.from + arc.to)).unwrap();
        for (body, face) in [&a, &b].into_iter().zip(arc.faces) {
            let place = locate_in_face(body, face, middle, tolerance()).unwrap();
            assert_eq!(place, PointInFace::Inside);
        }
    }
}

#[test]
fn a_bar_through_a_box_has_a_square_of_arcs_at_each_face_it_passes() {
    let (a, b) = pair(
        &boxed([0.0; 3], [8.0; 3]),
        &boxed([2.0, 2.0, -4.0], [6.0, 6.0, 12.0]),
    );
    let (vertices, arcs) = arcs(&a, &b);
    let want = [0.0, 8.0].into_iter().flat_map(|z| {
        let c = [[2.0, 2.0], [6.0, 2.0], [6.0, 6.0], [2.0, 6.0]].map(|[x, y]| [x, y, z]);
        (0..4).map(move |i| straight(c[i], c[(i + 1) % 4]))
    });
    assert_eq!(listed(&arcs), sorted(want.collect()));
    assert_ends_are_vertices(&vertices, &arcs);
}

/// A plate of 8 by 8 by 2 with a square hole from 2 to 6.
fn frame_plate() -> Body {
    let square = |low: f64, high: f64| -> Vec<ProfileCurve> {
        let c = [[low, low], [high, low], [high, high], [low, high]].map(|[x, y]| p([x, y, 0.0]));
        (0..4)
            .map(|i| Line::between(c[i], c[(i + 1) % 4], tolerance()).unwrap())
            .map(ProfileCurve::Line)
            .collect()
    };
    let (outline, hole) = (square(0.0, 8.0), square(2.0, 6.0));
    let profile = Profile::new(outline, vec![hole], tolerance().angular(), tolerance()).unwrap();
    let up = Vector3::new(0.0, 0.0, 2.0);
    let made = crate::extrude_solid(&profile, up, tolerance(), IdSource::new()).unwrap();
    pair(made.body(), made.body()).0
}

#[test]
fn a_line_across_a_hole_is_an_arc_on_each_side_of_it() {
    let (a, b) = pair(&frame_plate(), &boxed([-1.0, 3.0, -1.0], [9.0, 5.0, 3.0]));
    let (vertices, arcs) = arcs(&a, &b);
    let mut want = Vec::new();
    for y in [3.0, 5.0] {
        for z in [0.0, 2.0] {
            want.push(straight([0.0, y, z], [2.0, y, z]));
            want.push(straight([6.0, y, z], [8.0, y, z]));
        }
        for x in [0.0, 2.0, 6.0, 8.0] {
            want.push(straight([x, y, 0.0], [x, y, 2.0]));
        }
    }
    assert_eq!(listed(&arcs), sorted(want));
    assert_ends_are_vertices(&vertices, &arcs);
}

#[test]
fn a_drum_through_a_box_meets_each_face_in_a_whole_circle_from_its_seam() {
    let place = upright([4.0, 4.0, -2.0]);
    let (a, b) = pair(&boxed([0.0; 3], [8.0; 3]), &drum(2.0, 12.0, &place));
    let (vertices, arcs) = arcs(&a, &b);
    let want = [0.0, 8.0].map(|z| bent([6.0, 4.0, z], [6.0, 4.0, z], [2.0, 4.0, z]));
    assert_eq!(listed(&arcs), sorted(want.to_vec()));
    assert_ends_are_vertices(&vertices, &arcs);
    for arc in &arcs {
        let ends = arc.ends.unwrap();
        assert_eq!(ends[0], ends[1]);
        assert!((arc.to - arc.from - TAU).abs() < 1e-9);
    }
}

#[test]
fn a_leaning_drum_through_a_box_meets_each_face_in_a_whole_ellipse() {
    let axis = Vector3::new(0.28, 0.0, 0.96);
    let origin = p([3.0, 4.0, -3.0]);
    let place = frame([3.0, 4.0, -3.0], [0.28, 0.0, 0.96], [0.0, 1.0, 0.0]);
    let (a, b) = pair(&boxed([0.0; 3], [8.0; 3]), &drum(1.0, 16.0, &place));
    let (vertices, arcs) = arcs(&a, &b);
    assert_eq!(arcs.len(), 2);
    assert_ends_are_vertices(&vertices, &arcs);
    for arc in &arcs {
        let ends = arc.ends.unwrap();
        assert_eq!(ends[0], ends[1]);
        assert!((arc.to - arc.from - TAU).abs() < 1e-9);
        for k in 0..8 {
            let t = arc.from + (arc.to - arc.from) * f64::from(k) / 8.0;
            let at = arc.point(t).unwrap();
            let from = at - origin;
            assert!(((from - axis * from.dot(axis)).length() - 1.0).abs() < 1e-9);
            assert!(at.z.abs() < 1e-9 || (at.z - 8.0).abs() < 1e-9, "{at:?}");
        }
    }
}

#[test]
fn a_whole_closed_curve_with_no_vertex_on_it_is_one_arc_with_no_ends() {
    let place = upright([4.0, 4.0, -2.0]);
    let (a, b) = pair(&boxed([0.0; 3], [8.0; 3]), &drum(2.0, 12.0, &place));
    let arcs = arcs_of(&a, &b, &[]).unwrap();
    assert_eq!(arcs.len(), 2);
    for arc in &arcs {
        assert_eq!(arc.ends, None);
        assert!((arc.to - arc.from - TAU).abs() < 1e-9);
    }
}

/// The box of side 8 with a drum of radius 2 on the face at `x`, which its
/// circles cross, with its seam towards `seam`.
fn box_and_drum(x: f64, seam: f64) -> (Body, Body) {
    let place = frame([x, 4.0, -2.0], [0.0, 0.0, 1.0], [seam, 0.0, 0.0]);
    pair(&boxed([0.0; 3], [8.0; 3]), &drum(2.0, 12.0, &place))
}

fn half_in(x: f64, seam: f64) -> Vec<NewArc> {
    let (a, b) = box_and_drum(x, seam);
    let (vertices, found) = arcs(&a, &b);
    assert_ends_are_vertices(&vertices, &found);
    found
}

fn upright_lines(x: f64) -> [[[i64; 3]; 3]; 2] {
    [2.0, 6.0].map(|y| straight([x, y, 0.0], [x, y, 8.0]))
}

#[test]
fn a_circle_cut_at_two_vertices_keeps_the_half_inside_the_box() {
    let found = half_in(8.0, 1.0);
    let mut want = upright_lines(8.0).to_vec();
    for z in [0.0, 8.0] {
        want.push(bent([8.0, 2.0, z], [8.0, 6.0, z], [6.0, 4.0, z]));
    }
    assert_eq!(listed(&found), sorted(want));
}

// The parameters of these circles start at the seam of the drum, where a face
// that they pass has a vertex. Moving it off the seam leaves an arc that runs
// across the start of its curve.
#[test]
fn an_arc_runs_across_the_seam_of_its_curve() {
    let (a, b) = box_and_drum(0.0, 1.0);
    let mut vertices = vertices_of(&a, &b);
    let h = 2.0_f64.sqrt();
    for vertex in &mut vertices {
        if key(vertex.position)[0] == 2000 {
            vertex.position = p([h, 4.0 + h, vertex.position.z]);
        }
    }
    let found = arcs_of(&a, &b, &vertices).unwrap();
    assert_ends_are_vertices(&vertices, &found);
    let mut want = upright_lines(0.0).to_vec();
    let (s, c) = (PI / 8.0).sin_cos();
    for z in [0.0, 8.0] {
        let to = [h, 4.0 + h, z];
        want.push(bent([0.0, 2.0, z], to, [2.0 * c, 4.0 - 2.0 * s, z]));
        want.push(bent(to, [0.0, 6.0, z], [2.0 * s, 4.0 + 2.0 * c, z]));
    }
    assert_eq!(listed(&found), sorted(want));
    let across: Vec<f64> = found
        .iter()
        .filter(|arc| arc.curve.closed && arc.to > TAU)
        .map(|arc| arc.to - arc.from)
        .collect();
    assert_eq!(across.len(), 2);
    for length in across {
        assert!((length - 0.75 * PI).abs() < 1e-9);
    }
}

#[test]
fn a_circle_that_crosses_the_seam_of_a_face_is_cut_there() {
    let found = half_in(8.0, -1.0);
    let mut want = upright_lines(8.0).to_vec();
    let h = 2.0_f64.sqrt();
    for z in [0.0, 8.0] {
        for y in [2.0, 6.0] {
            let middle = [8.0 - h, 4.0 + if y < 4.0 { -h } else { h }, z];
            want.push(bent([8.0, y, z], [6.0, 4.0, z], middle));
        }
    }
    assert_eq!(listed(&found), sorted(want));
}

/// A vertex that lies on the faces of an arc and on nothing else.
fn extra(arc: &NewArc, at: [f64; 3]) -> NewVertex {
    NewVertex {
        position: p(at),
        tolerance: None,
        old: Vec::new(),
        edges: Vec::new(),
        faces: vec![
            (Operand::First, arc.faces[0]),
            (Operand::Second, arc.faces[1]),
        ],
    }
}

/// The cube pair, its vertices, and its arc on `x = 8` and `z = 4`, which runs
/// along `y` from 4 to 8.
fn one_line() -> (Body, Body, Vec<NewVertex>, NewArc) {
    let (a, b) = cube_pair();
    let (vertices, arcs) = arcs(&a, &b);
    let want = straight([8.0, 4.0, 4.0], [8.0, 8.0, 4.0]);
    let arc = arcs
        .into_iter()
        .find(|arc| listed(std::slice::from_ref(arc))[0] == want)
        .unwrap();
    (a, b, vertices, arc)
}

fn on_faces(arcs: &[NewArc], faces: [Handle<Face>; 2]) -> Vec<&NewArc> {
    arcs.iter().filter(|arc| arc.faces == faces).collect()
}

#[test]
fn a_piece_as_long_as_the_tolerance_is_an_arc_and_a_shorter_one_is_not() {
    let (a, b, vertices, line) = one_line();
    let under = (6.0 + T).next_down() - 6.0;
    let over = (6.0 + T).next_up() - 6.0;
    for (length, pieces) in [(under, 2), (T, 3), (over, 3)] {
        let mut all = vertices.clone();
        all.push(extra(&line, [8.0, 6.0, 4.0]));
        all.push(extra(&line, [8.0, 6.0 + length, 4.0]));
        let found = arcs_of(&a, &b, &all).unwrap();
        assert_eq!(on_faces(&found, line.faces).len(), pieces, "{length}");
        assert_eq!(found.len(), 5 + pieces);
    }
}

#[test]
fn a_vertex_cuts_a_curve_only_strictly_within_its_tolerance() {
    let (a, b, vertices, line) = one_line();
    let under = (8.0 + T).next_down() - 8.0;
    let over = (8.0 + T).next_up() - 8.0;
    let cases = [
        (None, under, 2),
        (None, T, 1),
        (None, over, 1),
        (Some(4.0 * T), 2.0 * T, 2),
        (Some(2.0 * T), 2.0 * T, 1),
    ];
    for (stored, off, pieces) in cases {
        let mut all = vertices.clone();
        let mut near = extra(&line, [8.0 + off, 6.0, 4.0]);
        near.tolerance = stored;
        all.push(near);
        let found = arcs_of(&a, &b, &all).unwrap();
        let cut = on_faces(&found, line.faces);
        assert_eq!(cut.len(), pieces, "{stored:?} {off}");
        assert!(cut.iter().all(|arc| arc.tolerance.is_none()));
    }
}

#[test]
fn an_arc_is_loosened_to_reach_a_vertex_that_only_an_edge_puts_on_its_curve() {
    let (mut a, b, vertices, line) = one_line();
    let (edge, _) = a.edges().iter().next().unwrap();
    a.set_edge_tolerance(edge, Some(4.0 * T)).unwrap();
    let mut all = vertices;
    let mut near = extra(&line, [8.0 + 2.0 * T, 6.0, 4.0]);
    near.edges.push(EdgeAt {
        side: Operand::First,
        edge,
        parameter: 0.0,
    });
    all.push(near);
    let found = arcs_of(&a, &b, &all).unwrap();
    let cut = on_faces(&found, line.faces);
    assert_eq!(cut.len(), 2);
    for arc in cut {
        assert_eq!(arc.tolerance, Some((2.0 * T).next_up()));
    }
}

// A piece that a lost vertex leaves either ends where there is none, or has
// its middle where that vertex was, on the boundary of a face.
#[test]
fn an_arc_with_an_end_that_has_no_vertex_is_an_error() {
    let other = boxed([5.0, 3.0, 4.0], [14.0, 10.0, 11.0]);
    let (a, b) = pair(&boxed([0.0; 3], [8.0; 3]), &other);
    let vertices = vertices_of(&a, &b);
    let mut without_end = 0;
    for lost in 0..vertices.len() {
        let mut rest = vertices.clone();
        rest.remove(lost);
        match arcs_of(&a, &b, &rest) {
            Err(NewArcError::EndWithoutVertex { .. }) => without_end += 1,
            Err(NewArcError::MidpointOnBoundary { .. }) => {}
            found => panic!("{lost}: {found:?}"),
        }
    }
    assert!(without_end > 0);
}

fn refused(a: &Body, b: &Body) -> NewArcError {
    let (a, b) = pair(a, b);
    arcs_of(&a, &b, &[]).unwrap_err()
}

#[test]
fn drums_that_cross_and_need_a_fitted_curve_are_an_unsupported_pair() {
    let thick = drum(2.0, 8.0, &upright([0.0, 0.0, -4.0]));
    let across = frame([-4.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let found = refused(&thick, &drum(1.0, 8.0, &across));
    assert!(
        matches!(
            found,
            NewArcError::UnsupportedPair {
                error: IntersectError::UnsupportedSurface,
                ..
            }
        ),
        "{found:?}"
    );
}

#[test]
fn drums_whose_ellipses_cross_are_a_singular_intersection() {
    let first = drum(2.0, 8.0, &upright([0.0, 0.0, -4.0]));
    let across = frame([-4.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let found = refused(&first, &drum(2.0, 8.0, &across));
    assert!(
        matches!(
            found,
            NewArcError::Fault(BooleanFault::SingularIntersection { .. })
        ),
        "{found:?}"
    );
}

#[test]
fn drums_side_by_side_that_touch_are_a_tangent_contact() {
    let side = [0.0, 1.0, 0.0];
    let at = |x: f64| drum(2.0, 8.0, &frame([x, 0.0, 0.0], [0.0, 0.0, 1.0], side));
    for far in [4.0, 4.0 - T / 2.0] {
        let found = refused(&at(0.0), &at(far));
        assert!(
            matches!(
                found,
                NewArcError::Fault(BooleanFault::TangentContact { .. })
            ),
            "{found:?}"
        );
    }
}

#[test]
fn a_midpoint_is_judged_by_both_faces() {
    let on = PointInFace::OnVertex(cube_pair().0.vertices().iter().next().unwrap().0);
    let (inside, outside) = (PointInFace::Inside, PointInFace::Outside);
    assert_eq!(judged(inside, inside), Some(true));
    for (a, b) in [
        (outside, inside),
        (inside, outside),
        (on, outside),
        (outside, on),
    ] {
        assert_eq!(judged(a, b), Some(false));
    }
    for (a, b) in [(on, inside), (inside, on), (on, on)] {
        assert_eq!(judged(a, b), None);
    }
}

#[test]
fn moved_copies_have_the_same_arcs() {
    let mut places = Placements::new(23, 50.0, tolerance()).unwrap();
    for _ in 0..8 {
        let to = places.general();
        let moved =
            |[x, y, z]: [f64; 3]| to.origin() + to.x_axis() * x + to.y_axis() * y + to.z_axis() * z;
        let at = |origin: [f64; 3]| {
            Frame::new(moved(origin), to.z_axis(), to.x_axis(), tolerance()).unwrap()
        };
        let cube = |low| block([8.0; 3], &at(low), tolerance()).unwrap().body;
        for (other, count, half) in [
            (cube([4.0; 3]), 6, false),
            (drum(2.0, 12.0, &at([4.0, 4.0, -2.0])), 2, false),
            (drum(2.0, 12.0, &at([0.0, 4.0, -2.0])), 6, false),
            (drum(2.0, 12.0, &at([8.0, 4.0, -2.0])), 4, true),
        ] {
            let (a, b) = pair(&cube([0.0; 3]), &other);
            let (vertices, found) = arcs(&a, &b);
            assert_eq!(found.len(), count);
            assert_ends_are_vertices(&vertices, &found);
            let mut ends: BTreeMap<usize, usize> = BTreeMap::new();
            for arc in &found {
                for end in arc.ends.unwrap() {
                    *ends.entry(end).or_default() += 1;
                }
                if half && arc.to - arc.from < 4.0 {
                    assert!((arc.to - arc.from - PI).abs() < 1e-9);
                }
            }
            assert!(ends.values().all(|&n| n == 2), "{ends:?}");
        }
    }
}
