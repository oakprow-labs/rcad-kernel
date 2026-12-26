//! Faces with holes that a chain touches.
//!
//! Most are drawn on the top, `z = 8`, of a cube of 8 with square holes right
//! through it. The areas are written down by hand, or counted in unit squares.

use super::*;
use crate::locate_solid::{PointInSolid, locate_in_solid};
use geometry::{Curve2, Curve2Derivatives, Ellipse, Plane};
use nurbs::NurbsCurve;
use test_bodies::placements::Rng;

/// The corners of a rectangle on `z = 0`.
fn rectangle([a, b]: [[f64; 2]; 2]) -> Vec<[f64; 2]> {
    vec![a, [b[0], a[1]], b, [a[0], b[1]]]
}

fn polygon(to: &Frame, corners: &[[f64; 2]]) -> Vec<ProfileCurve> {
    let at = |i: usize| {
        let [x, y] = corners[i % corners.len()];
        to.origin() + to.x_axis() * x + to.y_axis() * y
    };
    (0..corners.len())
        .map(|i| Line::between(at(i), at(i + 1), tolerance()).unwrap())
        .map(ProfileCurve::Line)
        .collect()
}

/// A circle with its start on the right.
fn round(to: &Frame, [x, y]: [f64; 2], radius: f64) -> Vec<ProfileCurve> {
    let place = frame(to, [x, y, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let turn = ParameterRange::FULL_TURN;
    let circle = Circle::new(place, radius, turn, tolerance()).unwrap();
    vec![ProfileCurve::Circle(circle)]
}

/// What `outline` and `holes`, drawn on `z = 0` of `to`, sweep up to `height`.
fn plate(
    to: &Frame,
    outline: Vec<ProfileCurve>,
    holes: Vec<Vec<ProfileCurve>>,
    height: f64,
) -> Body {
    let profile = Profile::new(outline, holes, tolerance().angular(), tolerance()).unwrap();
    let up = to.z_axis() * height;
    let made = crate::extrude_solid(&profile, up, tolerance(), IdSource::new()).unwrap();
    made.body().duplicate()
}

/// The cube of 8 from the origin with these rectangles cut out from top to bottom.
fn pierced(holes: &[[[f64; 2]; 2]]) -> Body {
    let holes = holes.iter().map(|&h| polygon(&world(), &rectangle(h)));
    let outline = polygon(&world(), &rectangle([[0.0; 2], [8.0; 2]]));
    plate(&world(), outline, holes.collect(), 8.0)
}

fn inside_out(body: &Body) -> Body {
    let mut turned = body.duplicate();
    turned.invert().unwrap();
    turned
}

/// Straight strokes on the top of `body`, which is not cut out at (0.5, 0.25).
fn on_top(body: &Body, at: &[[f64; 2]], pairs: &[[usize; 2]]) -> Drawn {
    Drawn::on(body, [0.5, 0.25], at, straight(at, pairs))
}

/// These strokes in several orders, in each with several sets of them turned
/// round, on the body as it is and inside out.
fn split_many_ways(body: &Body, at: &[[f64; 2]], pairs: &[[usize; 2]], want: &[f64]) {
    let turned = inside_out(body);
    let orders = orders(pairs.len());
    let step = orders.len().div_ceil(8);
    for (i, order) in orders.iter().step_by(step).enumerate() {
        for ways in 0..4 {
            let ways = [i, !i, 5 * i + 1, 3 * i + 2][ways];
            let pairs: Vec<_> = order
                .iter()
                .map(|&k| {
                    let [a, b] = pairs[k];
                    if ways >> k & 1 == 0 { [a, b] } else { [b, a] }
                })
                .collect();
            for body in [body, &turned] {
                assert_areas(&[on_top(body, at, &pairs).areas()], &[want]);
            }
        }
    }
}

const MIDDLE: [[f64; 2]; 2] = [[3.0, 3.0], [5.0, 5.0]];

#[test]
fn two_chains_between_the_same_two_loops_part_the_face() {
    let body = pierced(&[MIDDLE]);
    let across = [[0.0, 4.0], [3.0, 4.0], [5.0, 4.0], [8.0, 4.0]];
    split_many_ways(&body, &across, &[[0, 1], [2, 3]], &[30.0, 30.0]);
    // Both on one side of the hole, and one of them with a bend.
    let beside = [[0.0, 3.5], [3.0, 3.5], [0.0, 4.5], [3.0, 4.5], [1.0, 5.5]];
    let pairs = [[0, 1], [2, 4], [4, 3]];
    split_many_ways(&body, &beside, &pairs, &[4.5, 55.5]);
}

#[test]
fn one_chain_between_two_loops_joins_them_and_does_not_part_the_face() {
    let drawn = on_top(&pierced(&[MIDDLE]), &[[0.0, 4.0], [3.0, 4.0]], &[[0, 1]]);
    let found = drawn.refused();
    assert!(
        matches!(found, SplitFaceError::LooseChain { .. }),
        "{found:?}"
    );

    // The body as it is then: one face as before, with one loop.
    for from in [[0, 1], [1, 0]] {
        let drawn = on_top(&pierced(&[MIDDLE]), &[[0.0, 4.0], [3.0, 4.0]], &[from]);
        let mut work = Work {
            body: drawn.cut.body.duplicate(),
            side: 0,
            edges: &drawn.edges,
            new: &drawn.vertices,
            vertices: drawn.cut.vertices.clone(),
            arcs: vec![None],
            tolerance: tolerance(),
        };
        let top = drawn.edges[0].faces[0];
        let before = work.body.faces().len();
        let id = work.body.faces().id(top).unwrap();
        assert_eq!(work.split(id, top, vec![0]).unwrap_err(), found);
        let body = &work.body;
        assert_eq!(body.faces().len(), before);
        let face = body.faces().get(top).unwrap();
        assert!(face.inner_loops().is_empty());
        // The four corners of each loop, the two ends, and the chain twice.
        assert_eq!(work.around(face.outer_loop()).unwrap().len(), 12);
        assert!((area(body, top) - 60.0).abs() < 1e-9);
        assert_eq!(body.validate(tolerance()), Ok(()));
        assert_eq!(body.validate_geometry(tolerance()), Ok(()));
        // The edge runs the way its curve does.
        let made = body.halfedges().get(work.arcs[0].unwrap()).unwrap();
        assert_eq!(Some(made.origin()), work.vertices[from[0]]);
    }
}

#[test]
fn a_chain_that_touches_a_hole_at_one_vertex_parts_the_face() {
    let at = [[0.0, 1.0], [3.0, 3.0], [0.0, 6.0]];
    let body = pierced(&[MIDDLE]);
    split_many_ways(&body, &at, &[[0, 1], [1, 2]], &[7.5, 52.5]);
    // The same with the hole on the other side of the chain.
    let at = [[8.0, 0.0], [3.0, 3.0], [0.0, 8.0]];
    split_many_ways(&body, &at, &[[0, 1], [1, 2]], &[24.0, 36.0]);
}

#[test]
fn a_chain_from_a_hole_back_to_it_parts_the_face_beside_it_or_round_it() {
    let body = pierced(&[MIDDLE]);
    let beside = [[3.0, 4.0], [1.0, 4.0], [1.0, 2.0], [4.0, 2.0], [4.0, 3.0]];
    let pairs = [[0, 1], [1, 2], [2, 3], [3, 4]];
    split_many_ways(&body, &beside, &pairs, &[5.0, 55.0]);
    let round = [
        [3.0, 4.5],
        [2.0, 4.5],
        [2.0, 6.0],
        [6.0, 6.0],
        [6.0, 2.0],
        [2.0, 2.0],
        [2.0, 3.5],
        [3.0, 3.5],
    ];
    let pairs = [[0, 1], [1, 2], [2, 3], [3, 4], [4, 5], [5, 6], [6, 7]];
    let step = |k: usize| pairs.map(|[a, b]| if k == 0 { [a, b] } else { [b, a] });
    for body in [&body, &inside_out(&body)] {
        for k in 0..2 {
            let mut pairs = step(k);
            for _ in 0..pairs.len() {
                pairs.rotate_left(1);
                let found = on_top(body, &round, &pairs).areas();
                assert_areas(&[found], &[&[11.0, 49.0]]);
            }
        }
    }
}

const TWO: [[[f64; 2]; 2]; 2] = [[[1.0, 3.0], [3.0, 5.0]], [[5.0, 3.0], [7.0, 5.0]]];

#[test]
fn chains_that_join_several_holes_part_the_face() {
    let body = pierced(&TWO);
    let all = [
        [0.0, 4.0],
        [1.0, 4.0],
        [3.0, 4.0],
        [5.0, 4.0],
        [7.0, 4.0],
        [8.0, 4.0],
    ];
    split_many_ways(&body, &all, &[[0, 1], [2, 3], [4, 5]], &[28.0, 28.0]);
    // Only the holes: what is left has one hole, made of the two.
    let between = [[3.0, 3.5], [5.0, 3.5], [3.0, 4.5], [5.0, 4.5]];
    split_many_ways(&body, &between, &[[0, 1], [2, 3]], &[2.0, 54.0]);
}

fn has_holes(found: &SplitFaceError) -> bool {
    matches!(found, SplitFaceError::FaceHasHoles { .. })
}

#[test]
fn a_hole_that_is_on_no_chain_of_the_pieces_is_an_error() {
    // Each piece ends nearer than the tolerance to a hole that is on no chain
    // of it.
    let body = pierced(&TWO);
    let near = 5.0 + 0.5 * T;
    // The chain misses both; one; and one that is on another chain.
    let miss = on_top(&body, &[[0.0, near], [8.0, near]], &[[0, 1]]).refused();
    let at = [
        [0.0, 4.0],
        [1.0, 4.0],
        [3.0, 5.0],
        [8.0, near],
        [5.0, 4.0],
        [4.0, 3.0 - 0.5 * T],
        [0.5, 3.0 - 0.5 * T],
        [0.5, 2.0],
        [6.0, 2.0],
        [6.0, 3.0],
    ];
    let one = on_top(&body, &at, &[[0, 1], [2, 3]]).refused();
    let own = [[4, 5], [5, 6], [6, 7], [7, 8], [8, 9]];
    let beside = on_top(&body, &at, &own).refused();
    let both = [&[[0, 1], [2, 3]][..], &own].concat();
    let both = on_top(&body, &at, &both).refused();
    for found in [miss, one, beside, both] {
        assert!(has_holes(&found), "{found:?}");
    }
    // The one hole is on a chain of its own, and the outer loop on another.
    let low = 2.0 - 0.5 * T;
    let at = [
        [0.0, low],
        [8.0, low],
        [3.0, 4.0],
        [2.0, 4.0],
        [2.0, 2.0],
        [4.0, 2.0],
        [4.0, 3.0],
    ];
    let pairs = [[0, 1], [2, 3], [3, 4], [4, 5], [5, 6]];
    let apart = on_top(&pierced(&[MIDDLE]), &at, &pairs).refused();
    assert!(has_holes(&apart), "{apart:?}");
}

#[test]
fn a_loose_end_on_a_hole_is_an_error() {
    let at = [[0.0, 4.0], [3.0, 4.0], [5.0, 4.0], [8.0, 4.0], [4.0, 5.0]];
    let at = [&at[..], &[[4.0, 7.0]]].concat();
    let pairs = [[0, 1], [2, 3], [4, 5]];
    let found = on_top(&pierced(&[MIDDLE]), &at, &pairs).refused();
    assert!(
        matches!(found, SplitFaceError::LooseChain { .. }),
        "{found:?}"
    );
}

/// An arc of radius 2 from the corner (5, 5) of the hole, at `angle` to the edge
/// from there to (5, 3), and a line on from its end to the edge `x = 8`. Another
/// line joins the hole to the edge `x = 0`.
fn bent_off_a_hole(angle: f64) -> Drawn {
    let (sin, cos) = angle.sin_cos();
    let centre = p([5.0 + 2.0 * cos, 5.0 + 2.0 * sin, 8.0]);
    let (up, start) = (v([0.0, 0.0, 1.0]), v([-cos, -sin, 0.0]));
    let place = Frame::new(centre, up, start, tolerance()).unwrap();
    let quarter = ParameterRange::new(0.0, FRAC_PI_2).unwrap();
    let arc = Circle::new(place, 2.0, quarter, tolerance()).unwrap();
    let end = arc.evaluate(FRAC_PI_2).unwrap();
    let at = [
        [5.0, 5.0],
        [end.x, end.y],
        [8.0, end.y],
        [3.0, 3.0],
        [0.0, 3.0],
    ];
    let mut strokes: Vec<Stroke> = vec![(Arc::new(arc), [0, 1])];
    strokes.extend(straight(&at, &[[1, 2], [3, 4]]));
    Drawn::on(&pierced(&[MIDDLE]), [0.5, 0.25], &at, strokes)
}

/// The angle in space between the arc and the edge, as it is measured.
fn measured(drawn: &Drawn) -> f64 {
    let arc = &drawn.edges[0];
    let face = drawn.cut.body.faces().get(arc.faces[0]).unwrap();
    let surface = face.surface();
    let edge = Line::between(p([5.0, 5.0, 8.0]), p([5.0, 3.0, 8.0]), tolerance()).unwrap();
    let on = closed_form_pcurve(&edge, surface, tolerance()).unwrap();
    let ways = [
        (arc.curve.as_ref() as &dyn Curve, arc.pcurves[0].as_ref()),
        (&edge, on.as_ref()),
    ];
    let [[a, b], [c, d]] = ways.map(|(curve, pcurve)| {
        let found = Direction::leaving(curve, pcurve, surface, true, tolerance());
        found.unwrap().0.touching
    });
    (a * d - b * c).abs().atan2(a * c + b * d)
}

#[test]
fn a_curve_off_the_corner_of_a_hole_is_a_contact_only_under_the_angular_tolerance() {
    let at = |angle: f64, angular: f64| {
        let mut drawn = bent_off_a_hole(angle);
        drawn.tolerance = Tolerance::new(T, angular).unwrap();
        drawn
    };
    for angle in [1e-9, 1.0 / 1024.0, 0.1] {
        let exact = measured(&bent_off_a_hole(angle));
        assert!((exact - angle).abs() < 1e-12);
        let found = at(angle, exact.next_up()).refused();
        assert!(is_tangent(&found), "{found:?}");
        for angular in [exact, exact.next_down()] {
            assert_eq!(at(angle, angular).areas().len(), 2);
        }
    }
    // On the other side of the edge is the hole.
    let out = at(-1e-3, 0.9e-3).refused();
    assert!(
        matches!(out, SplitFaceError::NoCorner { found: 0, .. }),
        "{out:?}"
    );
    // Below the arc and the lines: 3 by 8, 2 by 3, and 3 by 3 with a quarter
    // of a disc less than a square of 2 on top.
    let below = 9.0 + 6.0 + 9.0 + 4.0 - PI;
    assert_areas(&[at(1e-10, 1e-11).areas()], &[&[below, 60.0 - below]]);
}

/// Every piece of a face that was split is all inside the other operand or all
/// outside, at each of a grid of places on it, and the two sides of an arc
/// differ in that. `locate_in_solid` is not part of what is tested.
fn assert_parted(case: &Case, side: usize, after: &SplitFaces) {
    let body = &after.body;
    let other = &case.bodies[1 - side];
    let mut sides = BTreeMap::new();
    let mut is_inside = |face: Handle<Face>| {
        let id = body.faces().id(face).unwrap();
        *sides.entry(id).or_insert_with(|| {
            let surface = body.faces().get(face).unwrap().surface();
            let (u, w) = (surface.u_domain(), surface.v_domain());
            let step =
                |d: ParameterRange, i: u32| d.start() + d.length() * (f64::from(i) + 0.37) / 12.0;
            let mut found = Vec::new();
            for (i, j) in (0..12).flat_map(|i| (0..12).map(move |j| (i, j))) {
                let at = surface.evaluate(step(u, i), step(w, j)).unwrap();
                if locate_in_face(body, face, at, tolerance()) == Ok(PointInFace::Inside) {
                    found.push(locate_in_solid(other, at, tolerance()).unwrap());
                }
            }
            assert!(!found.is_empty());
            assert!(found.iter().all(|&place| place == found[0]), "{found:?}");
            match found[0] {
                PointInSolid::Inside => true,
                PointInSolid::Outside => false,
                on => panic!("{on:?}"),
            }
        })
    };
    for &arc in &after.arcs {
        let one = body.halfedges().get(arc).unwrap();
        let two = body.halfedges().get(one.twin()).unwrap();
        let faces = [one, two].map(|h| h.parent_loop().unwrap());
        let [one, two] = faces.map(|bound| body.loops().get(bound).unwrap().face());
        assert_ne!(is_inside(one), is_inside(two));
    }
}

fn eight_square(to: &Frame) -> Vec<ProfileCurve> {
    polygon(to, &rectangle([[0.0; 2], [8.0; 2]]))
}

/// The part of a disc of `radius` beyond a line `off` from its centre.
fn beyond(radius: f64, off: f64) -> f64 {
    radius * radius * (off / radius).acos() - off * (radius * radius - off * off).sqrt()
}

fn sorted<const N: usize>(mut areas: [f64; N]) -> [f64; N] {
    areas.sort_by(f64::total_cmp);
    areas
}

// The plane is a quarter of the hole's width from its middle.
#[test]
fn a_plane_through_a_hole_and_the_outer_edge_cuts_both_ends_and_the_wall() {
    for to in places().into_iter().take(2) {
        let body = plate(
            &to,
            eight_square(&to),
            vec![round(&to, [4.0, 4.0], 2.0)],
            2.0,
        );
        let case = Case::new(&body, &boxed(&to, [-1.0, 3.0, -1.0], [9.0; 3]));
        let less = 24.0 - beyond(2.0, 1.0);
        let end: &[f64] = &[less, 64.0 - 4.0 * PI - less];
        let wall: &[f64] = &[2.0 * PI / 3.0, 8.0 * PI / 3.0, 14.0 * PI / 3.0];
        let after = assert_split(&case, 0, &[wall, &[6.0, 10.0], &[6.0, 10.0], end, end]);
        assert_parted(&case, 0, &after);
    }
}

#[test]
fn a_plane_through_two_holes_cuts_the_ends_in_two() {
    let to = world();
    let outline = polygon(&to, &rectangle([[0.0; 2], [16.0, 8.0]]));
    let holes = [[4.0, 4.0], [11.0, 4.5]].map(|at| round(&to, at, 2.0));
    let body = plate(&to, outline, holes.to_vec(), 1.0);
    let case = Case::new(&body, &boxed(&to, [-1.0, 3.0, -1.0], [17.0, 9.0, 9.0]));
    let less = 48.0 - beyond(2.0, 1.0) - beyond(2.0, 1.5);
    let (after, found) = split_and_measure(&case, 0);
    let ends: Vec<_> = found.into_iter().filter(|areas| areas[0] > 20.0).collect();
    let end: &[f64] = &[less, 128.0 - 8.0 * PI - less];
    assert_areas(&ends, &[end, end]);
    assert_parted(&case, 0, &after);

    // This one misses the first hole by less than its rim stores.
    let near = boxed(&to, [6.0 + 2.0 * T, -1.0, -1.0], [17.0, 9.0, 9.0]);
    let mut case = Case::new(&body, &near);
    loosen_rims(&mut case.cut[0].body, 3.0 * T);
    let before = record(&case.cut[0].body);
    let found = case.split(0).map(|_| ()).unwrap_err();
    assert!(has_holes(&found), "{found:?}");
    assert_eq!(record(&case.cut[0].body), before);
}

#[test]
fn a_tube_cut_along_has_its_ends_cut_from_circle_to_circle() {
    for to in places().into_iter().take(2) {
        let body = plate(
            &to,
            round(&to, [0.0; 2], 4.0),
            vec![round(&to, [0.0; 2], 2.0)],
            3.0,
        );
        let case = Case::new(&body, &boxed(&to, [1.0, -5.0, -1.0], [9.0, 5.0, 9.0]));
        let less = beyond(4.0, 1.0) - beyond(2.0, 1.0);
        // The seams are at the middle of the part beyond the plane.
        let wall = |radius: f64| {
            let half = 3.0 * radius * (1.0 / radius).acos();
            sorted([half, half, 3.0 * radius * TAU - 2.0 * half])
        };
        let end: &[f64] = &[less, 12.0 * PI - less];
        let after = assert_split(&case, 0, &[&wall(2.0), end, end, &wall(4.0)]);
        assert_parted(&case, 0, &after);
    }
}

// The outer loop of the ends has no arc on it: a corner of the box is inside
// the hole, and one is in the plate.
#[test]
fn a_box_over_the_edge_of_a_hole_makes_the_hole_larger() {
    for to in places().into_iter().take(2) {
        let body = plate(
            &to,
            eight_square(&to),
            vec![round(&to, [4.0, 4.0], 2.0)],
            2.0,
        );
        let case = Case::new(&body, &boxed(&to, [5.0, 3.0, -1.0], [7.0, 5.0, 3.0]));
        let less = 6.0 - 3.0_f64.sqrt() - 2.0 * PI / 3.0;
        let end: &[f64] = &[less, 64.0 - 4.0 * PI - less];
        let wall: &[f64] = &[2.0 * PI / 3.0, 2.0 * PI / 3.0, 20.0 * PI / 3.0];
        let after = assert_split(&case, 0, &[wall, end, end]);
        assert_parted(&case, 0, &after);
        let long = 2.0 * (3.0 - 3.0_f64.sqrt());
        let after = split_and_measure(&case, 1);
        let mut all: Vec<_> = after.1.concat();
        all.sort_by(f64::total_cmp);
        let want = sorted([long, long, 8.0 - long, 8.0 - long, 4.0, 2.0, 2.0]);
        assert_areas(&[all], &[&want]);
        assert_parted(&case, 1, &after.0);
    }
}

/// The part of an ellipse beyond a line across its first half-axis, `a`, which
/// is `off` from its centre.
fn beyond_on(a: f64, b: f64, off: f64) -> f64 {
    b / a * beyond(a, off)
}

/// The three kinds of shape of a curve that is not straight.
#[derive(Debug, Clone, Copy)]
enum Kind {
    Circle,
    Ellipse,
    Spline,
}

/// The top of a cube with a round hole of radius 1 in its middle, and an arc
/// round the right of the hole that starts and ends on it, on the left of its
/// middle. Its centre is (5, 4). It runs anticlockwise, or clockwise.
fn round_the_right(kind: Kind, anticlockwise: bool, turned: bool) -> (Drawn, f64) {
    let hole = round(&world(), [4.0, 4.0], 1.0);
    let mut body = plate(&world(), eight_square(&world()), vec![hole], 8.0);
    if turned {
        body = inside_out(&body);
    }
    let side = if anticlockwise { -1.0 } else { 1.0 };
    let at = [[3.72, 4.0 + side * 0.96], [3.72, 4.0 - side * 0.96]];
    let (a, b): (f64, f64) = match kind {
        Kind::Ellipse => (2.0, 0.96 / (1.0_f64 - 0.64 * 0.64).sqrt()),
        _ => (1.6, 1.6),
    };
    let place = frame(
        &world(),
        [5.0, 4.0, 8.0],
        [0.0, 0.0, -side],
        [1.0, 0.0, 0.0],
    );
    let half = (-1.28 / a).acos();
    let range = ParameterRange::new(TAU - half, TAU + half).unwrap();
    let circle = Circle::new(place, a, range, tolerance()).unwrap();
    let curve: Arc<dyn Curve + Send + Sync> = match kind {
        Kind::Ellipse => Arc::new(Ellipse::new(place, a, b, range, tolerance()).unwrap()),
        _ => Arc::new(circle),
    };
    let mut drawn = Drawn::on(&body, [0.5, 0.25], &at, vec![(curve, [0, 1])]);
    if matches!(kind, Kind::Spline) {
        let edge = &mut drawn.edges[0];
        let face = drawn.cut.body.faces().get(edge.faces[0]).unwrap();
        let plane = face.surface().as_any().downcast_ref::<Plane>().unwrap();
        let made = NurbsCurve::from_circle_on_plane(&circle, plane.frame(), tolerance());
        let (curve, on) = made.unwrap();
        let on: Arc<dyn Curve2 + Send + Sync> = Arc::new(on);
        edge.curve = Arc::new(curve);
        edge.pcurves = [on.clone(), on];
    }
    (drawn, beyond_on(a, b, -1.28) - beyond(1.0, -0.28))
}

// The corners of the new piece alone, without the bulges of its edges, would go
// round the other way.
#[test]
fn an_arc_from_a_round_hole_back_to_it_goes_round_the_new_piece() {
    for kind in [Kind::Circle, Kind::Ellipse, Kind::Spline] {
        for anticlockwise in [false, true] {
            for turned in [false, true] {
                let (drawn, piece) = round_the_right(kind, anticlockwise, turned);
                assert_areas(&[drawn.areas()], &[&[piece, 64.0 - PI - piece]]);
            }
        }
    }
}

// The new piece is a tolerance and a half wide, and the lines are nearly one to
// the right of their vertices. So its signed area is negative, by less than what
// the tolerance allows, and that of the hole is far more so.
#[test]
fn a_sliver_beside_a_hole_is_a_piece_though_its_area_is_lost_in_the_tolerance() {
    let at = [[3.0, 3.5], [3.0 - 1.5 * T, 4.0], [3.0, 4.5]];
    let off = at.map(|[x, y]| [x + 0.9 * T, y]);
    for pairs in [[[0, 1], [1, 2]], [[2, 1], [1, 0]]] {
        let strokes = straight(&off, &pairs);
        let drawn = Drawn::on(&pierced(&[MIDDLE]), [0.5, 0.25], &at, strokes);
        let made = drawn.try_split().unwrap_or_else(|e| panic!("{e:?}"));
        let name = drawn.edges[0].names[0].id;
        let faces = made.body.faces();
        let pieces = faces
            .iter()
            .filter(|&(face, _)| made.body.parents(Entity::Face(face)).unwrap() == [name]);
        let mut found: Vec<_> = pieces
            .map(|(face, f)| (area(&made.body, face), f.inner_loops().len()))
            .collect();
        found.sort_by(|a, b| a.0.total_cmp(&b.0));
        assert_eq!(found.len(), 2);
        assert!((-T..0.0).contains(&found[0].0), "{found:?}");
        assert!((found[1].0 - 60.0).abs() < T, "{found:?}");
        assert_eq!([found[0].1, found[1].1], [0, 1]);
    }
}

/// A straight p-curve that is not known as one.
struct Unknown(Line2);

impl Curve2 for Unknown {
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn domain(&self) -> ParameterRange {
        self.0.domain()
    }

    fn evaluate(&self, t: f64) -> Result<Point2, GeometryError> {
        self.0.evaluate(t)
    }

    fn derivatives(&self, t: f64, order: usize) -> Result<Curve2Derivatives, GeometryError> {
        self.0.derivatives(t, order)
    }

    fn restricted(
        &self,
        range: ParameterRange,
    ) -> Result<Arc<dyn Curve2 + Send + Sync>, GeometryError> {
        self.0.restricted(range)
    }
}

#[test]
fn a_p_curve_of_an_unknown_kind_does_not_tell_what_is_left_of_a_hole() {
    let at = [[3.0, 4.0], [1.0, 1.0], [4.0, 3.0]];
    let mut drawn = on_top(&pierced(&[MIDDLE]), &at, &[[0, 1], [1, 2]]);
    let on = drawn.edges[0].pcurves[0].as_any().downcast_ref::<Line2>();
    let on: Arc<dyn Curve2 + Send + Sync> = Arc::new(Unknown(*on.unwrap()));
    drawn.edges[0].pcurves = [on.clone(), on];
    let found = drawn.refused();
    assert!(
        matches!(found, SplitFaceError::SidesUnclear { .. }),
        "{found:?}"
    );
}

/// What a drawing in unit squares should give: the areas of the pieces, and
/// what there is to do beside joining loops.
#[derive(Debug, PartialEq)]
enum Want {
    Areas(Vec<f64>),
    /// A chain that touches no loop of the face.
    NotOnBoundary,
    /// A loop that is on no chain with the one that is split.
    HasHoles(Vec<f64>),
}

const N: usize = 8;

/// The top in unit squares: `None` in a hole, else which side of the arcs the
/// square is on.
type Squares = [[Option<bool>; N]; N];

/// The place in `groups` that `i` belongs to.
fn root(groups: &[usize], mut i: usize) -> usize {
    while groups[i] != i {
        i = groups[i];
    }
    i
}

fn unite(groups: &mut [usize], a: usize, b: usize) {
    let (a, b) = (root(groups, a), root(groups, b));
    groups[a] = b;
}

/// The unit edges between squares on different sides, by their ends.
fn arcs_of(squares: &Squares) -> Vec<[[usize; 2]; 2]> {
    let mut arcs = Vec::new();
    let differ = |a: Option<bool>, b: Option<bool>| a.is_some() && b.is_some() && a != b;
    for x in 0..N {
        for y in 0..N {
            if x > 0 && differ(squares[x - 1][y], squares[x][y]) {
                arcs.push([[x, y], [x, y + 1]]);
            }
            if y > 0 && differ(squares[x][y - 1], squares[x][y]) {
                arcs.push([[x, y], [x + 1, y]]);
            }
        }
    }
    arcs
}

/// Counts the squares of each piece, and finds which loops the arcs join.
fn wanted(squares: &Squares, holes: &[[usize; 4]], arcs: &[[[usize; 2]; 2]]) -> Want {
    let mut pieces: Vec<usize> = (0..N * N).collect();
    let mut loops: Vec<usize> = (0..(N + 1) * (N + 1)).collect();
    for x in 0..N {
        for y in 0..N {
            if x > 0 && squares[x - 1][y] == squares[x][y] {
                unite(&mut pieces, (x - 1) * N + y, x * N + y);
            }
            if y > 0 && squares[x][y - 1] == squares[x][y] {
                unite(&mut pieces, x * N + y - 1, x * N + y);
            }
        }
    }
    let point = |[x, y]: [usize; 2]| x * (N + 1) + y;
    for &[a, b, c, d] in [[0, 0, N, N]].iter().chain(holes) {
        for (x, y) in (a..=c).flat_map(|x| (b..=d).map(move |y| (x, y))) {
            if x == a || x == c || y == b || y == d {
                unite(&mut loops, point([x, y]), point([a, b]));
            }
        }
    }
    for &[a, b] in arcs {
        unite(&mut loops, point(a), point(b));
    }
    let outer = root(&loops, 0);
    let mut bounds: Vec<_> = holes
        .iter()
        .map(|h| root(&loops, point([h[0], h[1]])))
        .chain([outer])
        .collect();
    bounds.sort_unstable();
    bounds.dedup();
    let mut on: Vec<_> = arcs.iter().map(|a| root(&loops, point(a[0]))).collect();
    if on.iter().any(|arc| !bounds.contains(arc)) {
        return Want::NotOnBoundary;
    }
    on.retain(|&arc| arc == outer);
    let has_holes = bounds.len() > 2 || (bounds.len() == 2 && !on.is_empty());
    let mut count = BTreeMap::new();
    for (i, square) in squares.iter().flatten().enumerate() {
        if square.is_some() {
            *count.entry(root(&pieces, i)).or_insert(0.0) += 1.0;
        }
    }
    let mut areas: Vec<f64> = count.into_values().collect();
    areas.sort_by(f64::total_cmp);
    if has_holes {
        Want::HasHoles(areas)
    } else {
        Want::Areas(areas)
    }
}

#[test]
fn chains_along_a_grid_give_the_pieces_that_counting_squares_gives() {
    let layouts: [&[[usize; 4]]; 4] = [
        &[[3, 3, 5, 5]],
        &[[1, 3, 3, 5], [5, 2, 7, 4]],
        &[[2, 1, 3, 6]],
        &[[1, 1, 2, 2], [4, 1, 7, 3], [2, 4, 5, 6]],
    ];
    let mut random = Rng::new(25);
    let mut pick = |n: usize| random.below(n as u64) as usize;
    let mut seen = [0; 3];
    for i in 0..240 {
        let holes = layouts[i % layouts.len()];
        let mut squares = [[Some(false); N]; N];
        for _ in 0..1 + pick(3) {
            let (x, y) = (pick(N), pick(N));
            let (w, h) = (1 + pick(5), 1 + pick(5));
            for row in squares.iter_mut().skip(x).take(w) {
                for square in row.iter_mut().skip(y).take(h) {
                    *square = square.map(|side| !side);
                }
            }
        }
        for &[a, b, c, d] in holes {
            for row in &mut squares[a..c] {
                row[b..d].fill(None);
            }
        }
        let mut arcs = arcs_of(&squares);
        if arcs.is_empty() {
            continue;
        }
        for k in (1..arcs.len()).rev() {
            arcs.swap(k, pick(k + 1));
        }
        let mut at: Vec<_> = arcs.concat();
        at.sort_unstable();
        at.dedup();
        let pairs: Vec<_> = arcs
            .iter()
            .map(|arc| {
                let [a, b] = arc.map(|end| at.iter().position(|&p| p == end).unwrap());
                if pick(2) == 0 { [a, b] } else { [b, a] }
            })
            .collect();
        let at: Vec<_> = at.iter().map(|p| p.map(|x| x as f64)).collect();
        let cut_out = holes.iter().map(|h| h.map(|x| x as f64));
        let cut_out: Vec<_> = cut_out.map(|[a, b, c, d]| [[a, b], [c, d]]).collect();
        let mut body = pierced(&cut_out);
        if pick(2) == 0 {
            body = inside_out(&body);
        }
        let drawn = on_top(&body, &at, &pairs);
        let found = drawn.try_split();
        let (kind, areas) = match wanted(&squares, holes, &arcs) {
            Want::Areas(areas) => (0, areas),
            Want::HasHoles(areas) => (2, areas),
            Want::NotOnBoundary => {
                let found = found.map(|_| ()).unwrap_err();
                assert!(matches!(found, SplitFaceError::NotOnBoundary { .. }), "{i}");
                seen[1] += 1;
                continue;
            }
        };
        assert!(found.is_ok(), "{i}: {:?}", found.map(|_| ()));
        let found: Vec<_> = drawn.areas().iter().map(|a| a.round()).collect();
        assert_eq!(found, areas, "{i}");
        seen[kind] += 1;
    }
    assert!(seen.iter().all(|&n| n >= 10), "{seen:?}");
}

mod placed;
