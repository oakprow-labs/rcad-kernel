//! New arcs (docs/plan.md P5-23).
//!
//! The arcs of each pair of bodies are listed by hand, by their ends. The
//! tolerance is `2^-10` mm, so that a test can stand exactly at a limit and one
//! ulp each side.

use super::*;
use crate::new_vertices::{EdgeAt, new_vertices};
use construct::{Profile, ProfileCurve};
use geometry::{Cylinder, Frame, Line, Vector3};
use std::collections::BTreeMap;
use std::f64::consts::{PI, TAU};
use test_bodies::placements::Placements;
use test_bodies::{block, cylinder};
use topology::IdSource;

mod labels;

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
    new_arcs(a, b, (vertices, &[]), tolerance())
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

fn rectangle([x0, y0]: [f64; 2], [x1, y1]: [f64; 2], tolerance: Tolerance) -> Vec<ProfileCurve> {
    let c = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]].map(|[x, y]| p([x, y, 0.0]));
    (0..4)
        .map(|i| Line::between(c[i], c[(i + 1) % 4], tolerance).unwrap())
        .map(ProfileCurve::Line)
        .collect()
}

/// A rectangle with holes, extruded from `z = 0` by `height`. The planes of
/// its caps reach twice the tolerance past them.
fn extruded(
    outline: Vec<ProfileCurve>,
    holes: Vec<Vec<ProfileCurve>>,
    height: f64,
    tolerance: Tolerance,
) -> Body {
    let profile = Profile::new(outline, holes, tolerance.angular(), tolerance).unwrap();
    let up = Vector3::new(0.0, 0.0, height);
    let made = crate::extrude_solid(&profile, up, tolerance, IdSource::new()).unwrap();
    pair(made.body(), made.body()).0
}

/// A plate of 8 by 8 by 2 with a square hole from 2 to 6.
fn frame_plate() -> Body {
    let square = |low: f64, high: f64| rectangle([low; 2], [high; 2], tolerance());
    extruded(square(0.0, 8.0), vec![square(2.0, 6.0)], 2.0, tolerance())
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
    // No curve is fitted on a cylinder thinner than the tolerance, so the thin
    // drum is made at a finer one.
    let finer = Tolerance::new(T / 16.0, 1e-11).unwrap();
    let thick = drum(2.0, 8.0, &upright([0.0, 0.0, -4.0]));
    let thin = cylinder(T / 2.0, 8.0, &across(), finer).unwrap().body;
    let found = refused(&thick, &thin);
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

/// The frame of a drum along +x from `x = -4`, with its seam towards +y.
fn across() -> Frame {
    frame([-4.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0])
}

/// The point of an arc's curve or of one of its p-curves is asked for past the
/// end of a closed curve by a whole length less.
fn within(arc: &NewArc, t: f64) -> f64 {
    let domain = arc.curve.curve.domain();
    if t > domain.end() {
        t - domain.length()
    } else {
        t
    }
}

// The drum of radius 2 about z and the drum of radius 1 about x meet where
// x^2 + y^2 = 4 and y^2 + z^2 = 1: two loops, one at each sign of x, each once
// round the thin drum. The seam of the thick one, at y = 0 and x = 2, cuts the
// loop at x > 0 at z = 1 and z = -1. The seam of the thin one, at y = 1 and
// z = 0, cuts both loops at x^2 = 3. So the loop at x > 0 is three open arcs
// and the one at x < 0 is one arc from a vertex round to it.
#[test]
fn drums_that_cross_have_three_arcs_on_one_side_and_one_on_the_other() {
    let thick = drum(2.0, 8.0, &upright([0.0, 0.0, -4.0]));
    let thin = drum(1.0, 8.0, &across());
    let side = 3.0f64.sqrt();
    let corners = [
        [2.0, 0.0, 1.0],
        [2.0, 0.0, -1.0],
        [side, 1.0, 0.0],
        [-side, 1.0, 0.0],
    ];
    // The angles about x, from y towards z, that the arcs at x > 0 run between.
    let quarter = PI / 2.0;
    let wanted = [(0.0, quarter), (quarter, 3.0 * quarter), (-quarter, 0.0)];
    let out = |at: Point3| [at.x.hypot(at.y) - 2.0, at.y.hypot(at.z) - 1.0];

    for (first, second) in [(&thick, &thin), (&thin, &thick)] {
        let (a, b) = pair(first, second);
        let (vertices, arcs) = arcs(&a, &b);
        assert_eq!(vertices.len(), 4);
        for corner in corners {
            let found = vertices
                .iter()
                .filter(|v| (v.position - p(corner)).length() < T);
            assert_eq!(found.count(), 1, "{corner:?}");
        }
        assert_eq!(arcs.len(), 4);
        assert_ends_are_vertices(&vertices, &arcs);

        let mut spans = Vec::new();
        for arc in &arcs {
            let error = arc.curve.error;
            assert!(error < T, "{error}");
            let surfaces = [(&a, arc.faces[0]), (&b, arc.faces[1])]
                .map(|(body, face)| body.faces().get(face).unwrap().surface());
            let pcurves = [&arc.curve.pcurve_first, &arc.curve.pcurve_second];
            let mut turned = 0.0;
            let mut last: Option<f64> = None;
            let mut positive = None;
            for k in 0..=64 {
                let t = arc.from + (arc.to - arc.from) * f64::from(k) / 64.0;
                let at = arc.point(t).unwrap();
                for off in out(at) {
                    assert!(off.abs() <= error + 1e-12, "{off} {error}");
                }
                for (surface, pcurve) in surfaces.iter().zip(pcurves) {
                    let uv = pcurve.evaluate(within(arc, t)).unwrap();
                    let on = surface.evaluate(uv.u.rem_euclid(TAU), uv.v).unwrap();
                    assert!((on - at).length() <= error + 1e-12, "{at:?} {on:?}");
                }
                assert_eq!(*positive.get_or_insert(at.x > 0.0), at.x > 0.0);
                let angle = at.z.atan2(at.y);
                if let Some(before) = last {
                    turned += (angle - before + PI).rem_euclid(TAU) - PI;
                }
                last = Some(angle);
            }
            let ends = arc.ends.unwrap();
            let closed = ends[0] == ends[1];
            let start = arc.point(arc.from).unwrap();
            let start = start.z.atan2(start.y);
            let (low, high) = (start.min(start + turned), start.max(start + turned));
            spans.push((positive.unwrap(), closed, low, high));
        }

        let near = |a: f64, b: f64| ((a - b + PI).rem_euclid(TAU) - PI).abs() < 2.0 * T;
        let behind: Vec<_> = spans.iter().filter(|s| !s.0).collect();
        assert_eq!(behind.len(), 1, "{spans:?}");
        assert!(behind[0].1, "{spans:?}");
        assert!(
            (behind[0].3 - behind[0].2 - TAU).abs() < 2.0 * T,
            "{spans:?}"
        );
        for (from, to) in wanted {
            let found = spans.iter().filter(|&&(positive, closed, low, high)| {
                positive && !closed && near(low, from) && (high - low - (to - from)).abs() < 2.0 * T
            });
            assert_eq!(found.count(), 1, "{from} {to} {spans:?}");
        }
    }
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

/// A number from 0 to 1 that is off every grid, the same on every machine.
fn spread(i: u32) -> f64 {
    (f64::from(i) * 0.618_033_988_749_894_9).fract()
}

/// The six arcs where the far corner of a box from the origin meets the near
/// corner of another.
fn corner_arcs([x, y, z]: [f64; 3], [u, v, w]: [f64; 3]) -> [[[f64; 3]; 2]; 6] {
    let c = [
        [x, v, w],
        [x, y, w],
        [u, y, w],
        [u, y, z],
        [u, v, z],
        [x, v, z],
    ];
    [0, 1, 2, 3, 4, 5].map(|i| [c[i], c[(i + 1) % 6]])
}

/// Each arc is one of the wanted ones, to within `near`, and each is there once.
fn assert_straight(arcs: &[NewArc], want: &[[[f64; 3]; 2]], near: f64) {
    assert_eq!(arcs.len(), want.len());
    for [a, b] in want {
        let (a, b) = (p(*a), p(*b));
        let is = |arc: &&NewArc| {
            let [from, to] = [arc.from, arc.to].map(|t| arc.point(t).unwrap());
            let gap = |x: Point3, y: Point3| (x - y).length();
            gap(from, a).max(gap(to, b)) < near || gap(from, b).max(gap(to, a)) < near
        };
        assert_eq!(arcs.iter().filter(is).count(), 1, "{a:?} {b:?}");
    }
}

#[test]
fn extruded_bodies_off_the_grid_drop_what_their_caps_overhang() {
    let tolerance = Tolerance::new(1e-6, 1e-11).unwrap();
    for (size, shift) in [(8.0, 0.0), (8.0, 50.0), (500.0, 1000.0)] {
        for i in 0..24 {
            let n = |k: u32| spread(6 * i + k + 1);
            let low = [shift + size * 0.1 * n(0), shift + size * 0.1 * n(1)];
            let high = [
                low[0] + size * (0.6 + 0.4 * n(2)),
                low[1] + size * (0.6 + 0.4 * n(3)),
            ];
            let corner = [
                low[0] + size * (0.2 + 0.3 * n(4)),
                low[1] + size * (0.2 + 0.3 * n(5)),
                0.4 * size,
            ];
            let outline = rectangle(low, high, tolerance);
            let a = extruded(outline, Vec::new(), size, tolerance);
            let side = 2.0 * size;
            let b = block([side; 3], &upright(corner), tolerance).unwrap().body;
            let (a, b) = pair(&a, &b);
            let vertices = new_vertices(&a, &b, tolerance).unwrap();
            let found = new_arcs(&a, &b, (&vertices, &[]), tolerance).unwrap();
            let far = [high[0], high[1], size];
            assert_straight(&found, &corner_arcs(far, corner), 1e-6);
        }
    }
}

// The stubs that the caps leave past the last vertex are `2T` long, with their
// middles `T` outside the face: a stored tolerance from `T` puts the middle on
// the edge, and one from `2T` the end too.
#[test]
fn stubs_past_the_last_vertex_are_no_fault_at_any_stored_tolerance() {
    let beside = [
        [0.0, 3.0, 0.0],
        [8.0, 3.0, 0.0],
        [8.0, 3.0, 8.0],
        [0.0, 3.0, 8.0],
    ];
    let beside = [0, 1, 2, 3].map(|i| [beside[i], beside[(i + 1) % 4]]);
    let cases = [
        (
            boxed([4.0; 3], [12.0; 3]),
            corner_arcs([8.0; 3], [4.0; 3]).to_vec(),
        ),
        (boxed([-1.0, 3.0, -1.0], [9.0, 12.0, 9.0]), beside.to_vec()),
    ];
    let around = |x: f64| [x.next_down(), x, x.next_up()];
    let stored = around(T)
        .into_iter()
        .chain(around(2.0 * T))
        .chain([1.5, 3.0, 8.0, 10.0].map(|n| n * T));
    for loose in [None].into_iter().chain(stored.map(Some)) {
        for vertices_too in [false, true] {
            for (other, want) in &cases {
                let outline = rectangle([0.0; 2], [8.0; 2], tolerance());
                let mut a = extruded(outline, Vec::new(), 8.0, tolerance());
                let edges: Vec<_> = a.edges().iter().map(|(h, _)| h).collect();
                for edge in edges {
                    a.set_edge_tolerance(edge, loose).unwrap();
                }
                if vertices_too {
                    let all: Vec<_> = a.vertices().iter().map(|(h, _)| h).collect();
                    for vertex in all {
                        a.set_vertex_tolerance(vertex, loose).unwrap();
                    }
                }
                let (first, second) = pair(&a, other);
                let options = crate::BooleanOptions::default().with_tolerance(tolerance());
                crate::check_operands(first, second, options).unwrap();
                let (a, b) = pair(&a, other);
                let vertices = vertices_of(&a, &b);
                let found = arcs_of(&a, &b, &vertices)
                    .unwrap_or_else(|e| panic!("{loose:?} {vertices_too}: {e:?}"));
                assert_straight(&found, want, T);
                assert!(found.iter().all(|arc| arc.tolerance.is_none()));
            }
        }
    }
}

// Without the vertex at `x = 8` the piece of the line across the plate from the
// hole on has its middle on the outer edge, and a part of it inside.
#[test]
fn a_loose_piece_with_its_middle_on_a_boundary_and_a_part_inside_is_an_error() {
    let (a, b) = pair(&frame_plate(), &boxed([-1.0, 3.0, -1.0], [19.0, 5.0, 3.0]));
    let mut vertices = vertices_of(&a, &b);
    vertices.retain(|v| key(v.position)[0] != 8000);
    let found = arcs_of(&a, &b, &vertices);
    assert!(
        matches!(
            found,
            Err(NewArcError::MidpointOnBoundary { .. } | NewArcError::EndWithoutVertex { .. })
        ),
        "{found:?}"
    );
}

#[test]
fn a_vertex_that_is_not_on_both_faces_cuts_no_curve_of_theirs() {
    let (a, b, vertices, line) = one_line();
    for side in [0, 1] {
        let mut all = vertices.clone();
        let mut other = extra(&line, [8.0, 6.0, 4.0]);
        other.faces = vec![other.faces[side]];
        all.push(other);
        let found = arcs_of(&a, &b, &all).unwrap();
        assert_eq!(on_faces(&found, line.faces).len(), 1);
    }
}

#[test]
fn an_arc_stores_what_the_looser_of_its_two_ends_needs() {
    let (mut a, b, vertices, line) = one_line();
    let (edge, _) = a.edges().iter().next().unwrap();
    a.set_edge_tolerance(edge, Some(4.0 * T)).unwrap();
    for offs in [[2.0, 3.0], [3.0, 2.0]] {
        let mut all = vertices.clone();
        for (off, y) in offs.into_iter().zip([5.0, 7.0]) {
            let mut near = extra(&line, [8.0 + off * T, y, 4.0]);
            near.edges.push(EdgeAt {
                side: Operand::First,
                edge,
                parameter: 0.0,
            });
            all.push(near);
        }
        let found = arcs_of(&a, &b, &all).unwrap();
        let between = on_faces(&found, line.faces)
            .into_iter()
            .find(|arc| key(arc.point(0.5 * (arc.from + arc.to)).unwrap())[1] == 6000)
            .unwrap();
        assert_eq!(between.tolerance, Some((3.0 * T).next_up()));
    }
}

// The bodies that can be built fill the patches of their surfaces, so no point
// of a patch is outside its face: the rule is tested by itself.
#[test]
fn a_crossing_point_outside_a_face_is_no_fault() {
    let [crossing, alone] = [PointKind::Crossing, PointKind::Isolated];
    assert!(!refused_point(crossing, Some(false)));
    assert!(refused_point(crossing, Some(true)));
    assert!(refused_point(crossing, None));
    for places in [Some(false), Some(true), None] {
        assert!(!refused_point(alone, places));
    }
}

// The drum touches the plane of the face `y = 8` at `x = 9`, beside the face.
#[test]
fn a_touching_curve_outside_a_face_is_no_contact() {
    let drum = drum(2.0, 4.0, &upright([9.0, 10.0, 2.0]));
    let (a, b) = pair(&boxed([0.0; 3], [8.0; 3]), &drum);
    let (_, found) = arcs(&a, &b);
    assert!(found.is_empty());
}

// The first pair of faces is on one plane, in the hole of the plate. The drum
// through the plate comes after it.
#[test]
fn faces_on_one_surface_do_not_end_the_search() {
    let mut other = boxed([3.0, 3.0, -1.0], [5.0, 5.0, 2.0]);
    let through = drum(0.5, 4.0, &upright([1.0, 1.0, -1.0]));
    other.copy_from_with_new_ids(&through).unwrap();
    let (a, b) = pair(&frame_plate(), &other);
    let (_, found) = arcs(&a, &b);
    assert_eq!(found.len(), 2);
}

// A face that passes 0.9T under the seam vertex of the drum, at a slope: its
// line on the cap misses that vertex by 3T, and the middle of the piece that
// runs past it is outside. The arc on the side is found, the one on the cap is
// not.
#[test]
fn a_vertex_where_an_odd_number_of_arcs_end_is_an_error() {
    let normal = Vector3::new(0.3, 0.1, 1.0);
    let normal = normal * normal.length().recip();
    let along = Vector3::new(1.0, 0.0, -0.3);
    let along = along * along.length().recip();
    let under = p([2.0, 0.0, 8.0]) - normal * (0.9 * T);
    let origin = under - along * 8.0 - normal.cross(along) * 8.0;
    let place = Frame::new(origin, normal, along, tolerance()).unwrap();
    let other = block([16.0; 3], &place, tolerance()).unwrap().body;
    let (a, b) = pair(&drum(2.0, 8.0, &upright([0.0; 3])), &other);
    let found = arcs_of(&a, &b, &vertices_of(&a, &b));
    assert!(
        matches!(found, Err(NewArcError::OddVertex { .. })),
        "{found:?}"
    );
}

/// The one face of a body that has `at` inside it.
fn face_at(body: &Body, at: [f64; 3]) -> Handle<Face> {
    let found: Vec<_> = body
        .faces()
        .iter()
        .map(|(face, _)| face)
        .filter(|&face| {
            let place = locate_in_face(body, face, p(at), tolerance());
            matches!(place, Ok(PointInFace::Inside))
        })
        .collect();
    assert_eq!(found.len(), 1, "{at:?}");
    found[0]
}

/// A vertex that lies on the two faces and on nothing else.
fn on_both(faces: [Handle<Face>; 2], at: [f64; 3]) -> NewVertex {
    NewVertex {
        position: p(at),
        tolerance: None,
        old: Vec::new(),
        edges: Vec::new(),
        faces: vec![(Operand::First, faces[0]), (Operand::Second, faces[1])],
    }
}

// The box stands on the other, so the line of its bottom and of a side of the
// other runs along the edge of that side. It has a vertex at both ends.
#[test]
fn a_piece_between_two_vertices_with_its_middle_on_a_boundary_is_an_error() {
    let (a, b) = pair(
        &boxed([0.0; 3], [8.0; 3]),
        &boxed([4.0, 4.0, 8.0], [12.0; 3]),
    );
    let faces = [face_at(&a, [8.0, 4.0, 4.0]), face_at(&b, [8.0, 8.0, 8.0])];
    let ends = [4.0, 8.0].map(|y| on_both(faces, [8.0, y, 8.0]));
    let found = arcs_of(&a, &b, &ends);
    assert!(
        matches!(
            found,
            Err(NewArcError::MidpointOnBoundary { at, .. }) if key(at) == key(p([8.0, 6.0, 8.0]))
        ),
        "{found:?}"
    );
}

// Each drum has a cap whose rim is on the side of the other, and no vertex is
// given.
#[test]
fn a_closed_curve_with_its_middle_on_a_boundary_is_an_error() {
    let (a, b) = pair(
        &drum(2.0, 8.0, &upright([0.0; 3])),
        &drum(2.0, 8.0, &upright([0.0, 0.0, 4.0])),
    );
    let found = arcs_of(&a, &b, &[]);
    assert!(
        matches!(found, Err(NewArcError::MidpointOnBoundary { .. })),
        "{found:?}"
    );
}

// With the vertex at one side of the hole lost, the piece from the outer edge to
// the other side has its middle in the hole, and a part of it in the face.
#[test]
fn a_piece_is_judged_at_its_midpoint() {
    let (a, b) = pair(&frame_plate(), &boxed([-1.0, 3.0, -1.0], [19.0, 5.0, 3.0]));
    let faces = [face_at(&a, [1.0, 1.0, 0.0]), face_at(&b, [10.0, 3.0, 1.0])];
    let surfaces = [a.faces().get(faces[0]), b.faces().get(faces[1])].map(|f| f.unwrap().surface());
    let found = intersect_surfaces(surfaces[0], surfaces[1], tolerance()).unwrap();
    let names = [
        EntityRef::face(a.faces().id(faces[0]).unwrap()),
        EntityRef::face(b.faces().id(faces[1]).unwrap()),
    ];
    let line = Pair {
        bodies: [&a, &b],
        faces,
        names,
    };
    for (given, kept) in [([0.0, 6.0, 8.0], [6.0, 8.0]), ([0.0, 2.0, 8.0], [0.0, 2.0])] {
        let vertices = given.map(|x| on_both(faces, [x, 3.0, 0.0]));
        let mut arcs = Vec::new();
        let mut degrees = [0; 3];
        for curve in found.curves() {
            line.arcs(
                (curve, &[], &[]),
                &vertices,
                tolerance(),
                &mut arcs,
                &mut degrees,
            )
            .unwrap();
        }
        let [from, to] = kept.map(|x| [x, 3.0, 0.0]);
        assert_eq!(listed(&arcs), vec![straight(from, to)], "{given:?}");
    }
}

/// The top of the cube and the side at `x = 4` of a box that crosses it, with
/// the curve of the two and the middle of it in both faces.
fn crossing_at_the_top<'a>(a: &'a Body, b: &'a Body) -> (Pair<'a>, IntersectionCurve, [f64; 2]) {
    let face = |body: &Body, axis: fn(Point3) -> f64, at: f64| {
        let mut faces = body.faces().iter();
        let found = faces.find(|(_, face)| {
            let surface = face.surface();
            let plane = surface.as_any().downcast_ref::<Plane>().unwrap();
            let frame = plane.frame();
            axis(frame.origin()) == at && axis(frame.origin() + frame.z_axis()) != at
        });
        found.unwrap().0
    };
    let faces = [face(a, |p| p.z, 8.0), face(b, |p| p.x, 4.0)];
    let pair = Pair {
        bodies: [a, b],
        faces,
        names: [
            EntityRef::face(a.faces().id(faces[0]).unwrap()),
            EntityRef::face(b.faces().id(faces[1]).unwrap()),
        ],
    };
    let surfaces = [a.faces().get(faces[0]), b.faces().get(faces[1])];
    let [one, other] = surfaces.map(|face| face.unwrap().surface());
    let found = intersect_surfaces(one, other, tolerance()).unwrap();
    let curve = found.curves()[0].clone();
    let [from, to] = [6.0, 7.0]
        .map(|y| parameter_on(curve.curve.as_ref(), p([4.0, y, 8.0]), tolerance()).unwrap());
    (pair, curve, [from.min(to), from.max(to)])
}

/// A contact along y that is `off` further in x than the line at `x = 4`.
fn contact_beside(a: &Body, pair: &Pair, off: f64) -> Stretch {
    let ends = [p([4.0 + off, 6.0, 8.0]), p([4.0 + off, 7.0, 8.0])];
    let edge = a.edges().iter().next().unwrap().0;
    let found = (0, a.edges().id(edge).unwrap(), pair.names[1].id);
    Stretch {
        from: 0.0,
        to: 1.0,
        ends,
        found,
    }
}

#[test]
fn a_line_no_further_than_the_guard_band_from_a_contact_is_that_contact() {
    let (a, b) = cube_pair();
    let (pair, curve, [from, to]) = crossing_at_the_top(&a, &b);
    let guard = tolerance().guard_band();
    for off in [0.0, guard] {
        let stretch = contact_beside(&a, &pair, off);
        let middle = point_of(&curve, 0.5 * (from + to)).unwrap();
        assert_eq!(stretch.off(middle), off);
        let found = pair.is_contact(&curve, (from, to), &stretch, tolerance());
        assert!(found.unwrap(), "{off}");
    }
    let stretch = contact_beside(&a, &pair, guard * (1.0 + 1.0 / 1024.0));
    let found = pair.is_contact(&curve, (from, to), &stretch, tolerance());
    assert!(
        matches!(
            found,
            Err(NewArcError::Fault(BooleanFault::EdgeOnFace { .. }))
        ),
        "{found:?}"
    );
}

// A contact on a wall is over the line of the pair that is nearest to it, so one
// that is further off says only that this piece is not the contact.
#[test]
fn a_line_on_a_wall_far_from_a_contact_is_not_refused() {
    let (a, b) = pair(
        &boxed([0.0; 3], [8.0; 3]),
        &drum(2.0, 8.0, &upright([8.0, 4.0, 0.0])),
    );
    let flat = |face: &Face| {
        let surface = face.surface();
        let plane = surface.as_any().downcast_ref::<Plane>()?;
        let frame = plane.frame();
        (frame.origin().x == 8.0 && frame.z_axis().x.abs() == 1.0).then_some(())
    };
    let side = a.faces().iter().find(|(_, face)| flat(face).is_some());
    let wall = b
        .faces()
        .iter()
        .find(|(_, face)| face.surface().as_any().is::<Cylinder>());
    let faces = [side.unwrap().0, wall.unwrap().0];
    let pair = Pair {
        bodies: [&a, &b],
        faces,
        names: [
            EntityRef::face(a.faces().id(faces[0]).unwrap()),
            EntityRef::face(b.faces().id(faces[1]).unwrap()),
        ],
    };
    let surfaces = [a.faces().get(faces[0]), b.faces().get(faces[1])];
    let [one, other] = surfaces.map(|face| face.unwrap().surface());
    let found = intersect_surfaces(one, other, tolerance()).unwrap();
    let curve = found.curves()[0].clone();
    let domain = curve.curve.domain();
    let at = curve.curve.evaluate(domain.start()).unwrap();
    let [from, to] = [2.0, 3.0]
        .map(|z| parameter_on(curve.curve.as_ref(), p([8.0, at.y, z]), tolerance()).unwrap());
    let stretch = contact_beside(&a, &pair, 0.0);
    let range = (from.min(to), from.max(to));
    let found = pair.is_contact(&curve, range, &stretch, tolerance());
    assert!(!found.unwrap());
}

// The contact ends where the curve has no vertex, so what is left of the piece
// past it is judged as any piece is, and is inside both faces.
#[test]
fn a_piece_that_runs_past_a_contact_is_kept_on_the_far_side() {
    let (a, b) = cube_pair();
    let (pair, curve, _) = crossing_at_the_top(&a, &b);
    let vertices = vertices_of(&a, &b);
    let at = |y| parameter_on(curve.curve.as_ref(), p([4.0, y, 8.0]), tolerance()).unwrap();
    // The piece is from y = 4 to 8.
    for covered in [[4.0, 6.0], [6.0, 8.0]] {
        let [one, other] = covered.map(at);
        let mut stretch = contact_beside(&a, &pair, 0.0);
        (stretch.from, stretch.to) = (one.min(other), one.max(other));
        let mut arcs = Vec::new();
        let found = pair.arcs(
            (&curve, &[stretch], &[]),
            &vertices,
            tolerance(),
            &mut arcs,
            &mut vec![0; vertices.len()],
        );
        let Err(NewArcError::EndWithoutVertex { at, .. }) = found else {
            panic!("{covered:?}: {found:?}");
        };
        assert_eq!(key(at), key(p([4.0, 6.0, 8.0])), "{covered:?}");
    }
}

// A piece is a rim's where its middle is on the edge, within the guard band of
// it, and between the ends of the contact, both limits included.
#[test]
fn a_piece_is_on_a_rim_only_within_the_guard_band_and_the_ends_of_the_contact() {
    let place = geometry::Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        geometry::Vector3::new(0.0, 0.0, 1.0),
        geometry::Vector3::new(1.0, 0.0, 0.0),
        tolerance(),
    )
    .unwrap();
    let turn = geometry::ParameterRange::FULL_TURN;
    let rim = geometry::Circle::new(place, 2.0, turn, tolerance()).unwrap();
    let on = |range, out: f64| {
        let at = Point3::new(2.0 + out, 0.0, 0.0);
        is_rim(&[(&rim, range)], at, tolerance()).unwrap()
    };
    let band = tolerance().guard_band();
    assert!(on([0.0, 1.0], 0.0));
    assert!(on([0.0, 1.0], band));
    assert!(!on([0.0, 1.0], band * 1.001));
    assert!(!on([0.001, 1.0], 0.0));
    assert!(!on([1.0, 6.0], 0.0));
}

// The foot of a point past an end of an arc is clamped to that end, which puts
// it between the ends of a contact that stops there. A piece shorter than the
// tolerance is none, so the middle of a real arc is half of it past or more.
#[test]
fn a_piece_whose_middle_is_half_the_tolerance_past_an_end_is_not_on_the_rim() {
    let place = geometry::Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        geometry::Vector3::new(0.0, 0.0, 1.0),
        geometry::Vector3::new(1.0, 0.0, 0.0),
        tolerance(),
    )
    .unwrap();
    let arc = geometry::ParameterRange::new(0.0, 1.0).unwrap();
    let rim = geometry::Circle::new(place, 2.0, arc, tolerance()).unwrap();
    let on = |past: f64| {
        let at = Point3::new(2.0, -past, 0.0);
        is_rim(&[(&rim, [0.0, 1.0])], at, tolerance()).unwrap()
    };
    assert!(on(0.0));
    assert!(on(0.499 * T));
    assert!(!on(0.5 * T));
    assert!(!on(0.501 * T));
    assert!(!on(90.0 * T));
}
