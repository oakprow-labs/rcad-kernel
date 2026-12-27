//! Split edges (docs/plan.md P5-24).
//!
//! The tolerance is `2^-10` mm, and the edges cut at it run along an axis from
//! the origin, so that a cut stands exactly at it from an end.

use super::*;
use crate::new_vertices::{EdgeAt, new_vertices};
use crate::{extrude_sheet, loft_solid, revolve_solid};
use construct::{LoftSection, Profile, ProfileCurve};
use fit::{FitTolerance, PcurveLimits, fit_pcurve};
use geometry::{
    Circle, Curve, Curve2, Ellipse, Frame, Line, ParameterRange, Plane, Point2, Point3, Vector3,
    closed_form_pcurve,
};
use nurbs::{KnotVector, NurbsCurve, NurbsCurve2};
use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;
use test_bodies::{block, cylinder};
use topology::{Corner, EdgeGeometry, IdSource, MeasureOptions};

const T: f64 = 1.0 / 1024.0;

fn tolerance() -> Tolerance {
    Tolerance::new(T, 1e-11).unwrap()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn upright(origin: Point3) -> Frame {
    let (z, x) = (Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0));
    Frame::new(origin, z, x, tolerance()).unwrap()
}

fn cube(low: [f64; 3]) -> Body {
    let frame = upright(p(low[0], low[1], low[2]));
    block([8.0; 3], &frame, tolerance()).unwrap().body
}

fn drum(at: Point3) -> Body {
    cylinder(2.0, 12.0, &upright(at), tolerance()).unwrap().body
}

/// The edges by ID, so that a choice of one does not depend on storage.
fn edges(body: &Body) -> Vec<Handle<Edge>> {
    let mut found: Vec<_> = body.edges().iter().map(|(h, _)| h).collect();
    found.sort_by_key(|&h| body.edges().id(h).unwrap());
    found
}

fn ends(body: &Body, edge: Handle<Edge>) -> [Point3; 2] {
    let curve = body.edges().get(edge).unwrap().curve();
    let domain = curve.domain();
    [domain.start(), domain.end()].map(|t| curve.evaluate(t).unwrap())
}

/// The edge that runs from one of these points to the other.
fn edge_between(body: &Body, a: Point3, b: Point3) -> Handle<Edge> {
    edges(body)
        .into_iter()
        .find(|&e| ends(body, e) == [a, b] || ends(body, e) == [b, a])
        .unwrap()
}

/// A new vertex that cuts `edge` at `parameter`.
fn at(body: &Body, edge: Handle<Edge>, parameter: f64) -> NewVertex {
    let curve = body.edges().get(edge).unwrap().curve();
    NewVertex {
        position: curve.evaluate(parameter).unwrap(),
        tolerance: None,
        old: vec![],
        edges: vec![EdgeAt {
            side: Operand::First,
            edge,
            parameter,
        }],
        faces: vec![],
    }
}

/// A new vertex a fraction of the way along `edge`.
fn part_way(body: &Body, edge: Handle<Edge>, fraction: f64) -> NewVertex {
    let domain = body.edges().get(edge).unwrap().curve().domain();
    at(body, edge, domain.start() + fraction * domain.length())
}

fn split(body: &Body, vertices: &[NewVertex]) -> SplitEdges {
    split_edges(body, Operand::First, vertices, tolerance()).unwrap()
}

/// The entities and their shapes, without the last ID the source has given
/// out: a refused cut does not give back the IDs it took.
fn record(body: &Body) -> String {
    let mut record = serde_json::to_value(body.record().unwrap()).unwrap();
    record.as_object_mut().unwrap().remove("last_id").unwrap();
    record.to_string()
}

fn counts(body: &Body) -> [usize; 3] {
    [
        body.vertices().len(),
        body.edges().len(),
        body.faces().len(),
    ]
}

fn assert_good(body: &Body, what: &str) {
    assert_eq!(body.validate(tolerance()), Ok(()), "{what}");
    assert_eq!(body.validate_geometry(tolerance()), Ok(()), "{what}");
}

/// Cuts `edge` once and checks what every good cut must give.
fn assert_cut(body: &Body, edge: Handle<Edge>, vertex: NewVertex, what: &str) -> Body {
    let [v, e, f] = counts(body);
    let cut = split(body, std::slice::from_ref(&vertex));
    assert_good(&cut.body, what);
    assert_eq!(counts(&cut.body), [v + 1, e + 1, f], "{what}");
    let made = cut.vertices[0].unwrap();
    let made = cut.body.vertices().get(made).unwrap();
    assert_eq!(made.position(), vertex.position, "{what}");
    let parent = body.edges().id(edge).unwrap();
    let pieces: Vec<_> = cut
        .body
        .edges()
        .iter()
        .filter(|&(h, _)| cut.body.parents(Entity::Edge(h)).unwrap() == [parent])
        .collect();
    assert_eq!(pieces.len(), 2, "{what}");
    // The pieces share the parameter of the edge, p-curves with it.
    let domain = body.edges().get(edge).unwrap().curve().domain();
    let mut ranges: Vec<_> = pieces.iter().map(|(_, e)| e.curve().domain()).collect();
    ranges.sort_by(|a, b| a.start().total_cmp(&b.start()));
    let t = vertex.edges[0].parameter;
    assert_eq!(
        ranges,
        [
            ParameterRange::new(domain.start(), t).unwrap(),
            ParameterRange::new(t, domain.end()).unwrap()
        ],
        "{what}"
    );
    cut.body
}

fn refused(body: &Body, vertices: &[NewVertex]) -> SplitError {
    let before = record(body);
    let error = split_edges(body, Operand::First, vertices, tolerance())
        .map(|_| ())
        .unwrap_err();
    assert_eq!(record(body), before);
    error
}

fn line_of(body: &Body) -> Handle<Edge> {
    edge_between(body, p(0.0, 0.0, 0.0), p(8.0, 0.0, 0.0))
}

#[test]
fn a_piece_names_the_edge_that_was_cut_and_not_what_that_edge_came_from() {
    let mut body = cube([0.0; 3]);
    let edge = line_of(&body);
    let [older, other] = [900, 901].map(|n| StableId::new(n).unwrap());
    let elsewhere = edges(&body).into_iter().find(|&e| e != edge).unwrap();
    body.set_parents(Entity::Edge(edge), &[older]).unwrap();
    body.set_parents(Entity::Edge(elsewhere), &[other]).unwrap();
    let parent = body.edges().id(edge).unwrap();

    let cut = split(&body, &[part_way(&body, edge, 0.5)]);

    let mut found: Vec<_> = (cut.body.edges().iter())
        .map(|(h, _)| cut.body.parents(Entity::Edge(h)).unwrap().to_vec())
        .filter(|parents| !parents.is_empty())
        .collect();
    found.sort();
    let mut want = vec![vec![parent], vec![parent], vec![other]];
    want.sort();
    assert_eq!(found, want);
}

#[test]
fn a_cut_gives_two_pieces_on_the_edges_own_parameter() {
    let body = cube([0.0; 3]);
    for edge in edges(&body) {
        let cut = assert_cut(&body, edge, part_way(&body, edge, 0.25), "cube");
        let volume = cut.volume(&MeasureOptions::default()).unwrap().value();
        assert!((volume - 512.0).abs() < 1e-9, "{volume}");
    }
}

#[test]
fn several_cuts_in_any_order_give_the_same_body() {
    let places = [0.75, 0.25, 0.5];
    let made = |order: [usize; 4]| {
        let body = cube([0.0; 3]);
        let edge = line_of(&body);
        let other = edge_between(&body, p(0.0, 0.0, 0.0), p(0.0, 0.0, 8.0));
        let mut cuts: Vec<_> = places.map(|f| part_way(&body, edge, f)).to_vec();
        cuts.push(part_way(&body, other, 0.5));
        let shuffled: Vec<_> = order.map(|i| cuts[i].clone()).to_vec();
        let cut = split(&body, &shuffled);
        assert_good(&cut.body, "cuts");
        assert_eq!(counts(&cut.body), [12, 16, 6]);
        for (vertex, given) in cut.vertices.iter().zip(&shuffled) {
            let vertex = cut.body.vertices().get(vertex.unwrap()).unwrap();
            assert_eq!(vertex.position(), given.position);
        }
        let parent = body.edges().id(edge).unwrap();
        let pieces = cut
            .body
            .edges()
            .iter()
            .filter(|&(h, _)| cut.body.parents(Entity::Edge(h)).unwrap() == [parent]);
        assert_eq!(pieces.count(), 4);
        record(&cut.body)
    };
    let first = made([0, 1, 2, 3]);
    for order in [[3, 2, 1, 0], [1, 2, 3, 0], [2, 0, 3, 1]] {
        assert_eq!(made(order), first, "{order:?}");
    }
}

#[test]
fn a_cut_at_an_existing_vertex_does_nothing() {
    let body = cube([0.0; 3]);
    let edge = line_of(&body);
    let domain = body.edges().get(edge).unwrap().curve().domain();
    for t in [domain.start(), domain.end()] {
        let cut = split(&body, &[at(&body, edge, t)]);
        assert_eq!(record(&cut.body), record(&body));
        let vertex = cut.body.vertices().get(cut.vertices[0].unwrap()).unwrap();
        assert_eq!(vertex.position(), at(&body, edge, t).position);
    }
}

#[test]
fn a_cut_is_at_an_end_only_strictly_within_the_tolerance_of_it() {
    let body = cube([0.0; 3]);
    let edge = line_of(&body);
    let domain = body.edges().get(edge).unwrap().curve().domain();
    assert_eq!(domain.length(), 8.0);
    for (from, towards) in [(domain.start(), 1.0), (domain.end(), -1.0)] {
        let cut_at = |far: f64| at(&body, edge, from + towards * far);
        let under = split(&body, &[cut_at(T - T / 1024.0)]);
        assert_eq!(record(&under.body), record(&body), "{from}");
        for far in [T, T + T / 1024.0] {
            assert_cut(&body, edge, cut_at(far), "at or over");
        }
    }
}

#[test]
fn two_cuts_within_the_tolerance_of_each_other_are_one_vertex() {
    let body = cube([0.0; 3]);
    let edge = line_of(&body);
    let domain = body.edges().get(edge).unwrap().curve().domain();
    let cuts = |apart: f64| {
        let middle = domain.start() + 4.0;
        [at(&body, edge, middle), at(&body, edge, middle + apart)]
    };
    let one = split(&body, &cuts(T - T / 1024.0));
    assert_eq!(counts(&one.body), [9, 13, 6]);
    assert_eq!(one.vertices[0], one.vertices[1]);
    for apart in [T, T + T / 1024.0] {
        let two = split(&body, &cuts(apart));
        assert_good(&two.body, "apart");
        assert_eq!(counts(&two.body), [10, 14, 6], "{apart}");
    }
}

#[test]
fn a_stored_tolerance_of_the_cut_or_of_the_end_widens_the_end() {
    let mut body = cube([0.0; 3]);
    let edge = line_of(&body);
    let start = body.edges().get(edge).unwrap().curve().domain().start();
    let mut cut = at(&body, edge, start + 4.0 * T);
    assert_eq!(counts(&split(&body, &[cut.clone()]).body), [9, 13, 6]);
    cut.tolerance = Some(5.0 * T);
    assert_eq!(counts(&split(&body, &[cut.clone()]).body), [8, 12, 6]);
    cut.tolerance = None;
    let (corner, _) = body
        .vertices()
        .iter()
        .find(|(_, v)| v.position() == p(0.0, 0.0, 0.0))
        .unwrap();
    body.set_vertex_tolerance(corner, Some(5.0 * T)).unwrap();
    let body_cut = split(&body, &[cut]);
    assert_eq!(counts(&body_cut.body), [8, 12, 6]);
}

#[test]
fn the_new_vertex_takes_the_stored_tolerance_and_the_pieces_keep_the_edges() {
    let mut body = cube([0.0; 3]);
    let edge = line_of(&body);
    body.set_edge_tolerance(edge, Some(2.0 * T)).unwrap();
    let mut cut = part_way(&body, edge, 0.5);
    cut.tolerance = Some(3.0 * T);
    let made = split(&body, &[cut]);
    let vertex = made.vertices[0].unwrap();
    let vertex = made.body.vertices().get(vertex).unwrap();
    assert_eq!(vertex.tolerance(), Some(3.0 * T));
    let kept = made
        .body
        .edges()
        .iter()
        .filter(|(_, e)| e.tolerance() == Some(2.0 * T));
    assert_eq!(kept.count(), 2);
    assert_good(&made.body, "loose");
}

#[test]
fn a_seam_and_a_closed_edge_are_cut() {
    let body = drum(p(0.0, 0.0, 0.0));
    let all = edges(&body);
    assert_eq!(all.len(), 3);
    for edge in all {
        let once = assert_cut(&body, edge, part_way(&body, edge, 0.5), "drum");
        let twice = split(&body, &[0.75, 0.25].map(|f| part_way(&body, edge, f)));
        assert_good(&twice.body, "twice");
        assert_eq!(counts(&twice.body), [4, 5, 3]);
        for cut in [&once, &twice.body] {
            let volume = cut.volume(&MeasureOptions::default()).unwrap().value();
            assert!((volume - 48.0 * std::f64::consts::PI).abs() < 1e-9);
        }
    }
}

#[test]
fn a_cut_beside_the_seam_of_a_closed_edge_is_at_its_vertex() {
    let body = drum(p(0.0, 0.0, 0.0));
    let rim = edges(&body)
        .into_iter()
        .find(|&e| {
            // Closed: both halfedges start at one vertex.
            let out = body
                .halfedges()
                .get(body.edges().get(e).unwrap().halfedge());
            let out = out.unwrap();
            out.origin() == body.halfedges().get(out.twin()).unwrap().origin()
        })
        .unwrap();
    let domain = body.edges().get(rim).unwrap().curve().domain();
    // The radius is 2, so an angle of `a` is a chord of just under `2 a`.
    for t in [domain.start() + T / 4.0, domain.end() - T / 4.0] {
        let cut = split(&body, &[at(&body, rim, t)]);
        assert_eq!(record(&cut.body), record(&body), "{t}");
    }
    for t in [domain.start() + T, domain.end() - T] {
        assert_cut(&body, rim, at(&body, rim, t), "over");
    }
}

fn line(from: Point3, to: Point3) -> ProfileCurve {
    ProfileCurve::Line(Line::between(from, to, tolerance()).unwrap())
}

fn revolved(curves: Vec<ProfileCurve>) -> Body {
    let profile = Profile::new(curves, vec![], tolerance().angular(), tolerance()).unwrap();
    let (origin, up) = (p(0.0, 0.0, 0.0), Vector3::new(0.0, 1.0, 0.0));
    let made = revolve_solid(&profile, origin, up, TAU, tolerance(), IdSource::new()).unwrap();
    made.body().duplicate()
}

/// A ball of radius 3: one face, a spline seam and a pole at each end.
fn ball() -> Body {
    let (x, z) = (Vector3::new(1.0, 0.0, 0.0), Vector3::new(0.0, 0.0, 1.0));
    let frame = Frame::new(p(0.0, 0.0, 0.0), z, x, tolerance()).unwrap();
    let half = ParameterRange::new(-FRAC_PI_2, FRAC_PI_2).unwrap();
    let half = Circle::new(frame, 3.0, half, tolerance()).unwrap();
    let half = ProfileCurve::Spline(NurbsCurve::from_circle(&half).unwrap());
    revolved(vec![half, line(p(0.0, 3.0, 0.0), p(0.0, -3.0, 0.0))])
}

/// Half a ball on a flat base: one pole.
fn dome() -> Body {
    let (x, z) = (Vector3::new(1.0, 0.0, 0.0), Vector3::new(0.0, 0.0, 1.0));
    let centre = p(0.0, 0.0, 0.0);
    let frame = Frame::new(centre, z, x, tolerance()).unwrap();
    let quarter = ParameterRange::new(0.0, FRAC_PI_2).unwrap();
    let quarter = Circle::new(frame, 3.0, quarter, tolerance()).unwrap();
    let quarter = ProfileCurve::Spline(NurbsCurve::from_circle(&quarter).unwrap());
    let (rim, top) = (p(3.0, 0.0, 0.0), p(0.0, 3.0, 0.0));
    revolved(vec![line(centre, rim), quarter, line(top, centre)])
}

/// A smooth loft through two squares, and on to a point if `apex`: spline sides.
fn lofted(apex: bool) -> Body {
    let fine = Tolerance::default();
    let square = |half: f64, z: f64| {
        let corners = [(-half, -half), (half, -half), (half, half), (-half, half)];
        let corners = corners.map(|(x, y)| p(x, y, z));
        let side = |i: usize| {
            let line = Line::between(corners[i], corners[(i + 1) % 4], fine).unwrap();
            NurbsCurve::from_line(&line).unwrap()
        };
        LoftSection::curves((0..4).map(side).collect())
    };
    let last = if apex {
        LoftSection::point(p(0.0, 0.0, 6.0))
    } else {
        square(1.0, 6.0)
    };
    let sections = [square(1.0, 0.0), square(2.0, 3.0), last];
    let made = loft_solid(&sections, Default::default(), fine, IdSource::new()).unwrap();
    made.body().duplicate()
}

#[test]
fn every_edge_with_a_pole_at_an_end_or_of_a_spline_is_cut() {
    let bodies = [
        ("ball", ball()),
        ("dome", dome()),
        ("loft", lofted(false)),
        ("loft to a point", lofted(true)),
    ];
    for (name, body) in bodies {
        assert_good(&body, name);
        let volume = |body: &Body| body.volume(&MeasureOptions::default()).unwrap().value();
        for edge in edges(&body) {
            let cut = assert_cut(&body, edge, part_way(&body, edge, 0.375), name);
            assert!((volume(&cut) - volume(&body)).abs() < 1e-8, "{name}");
            let twice = [0.625, 0.125].map(|f| part_way(&body, edge, f));
            assert_good(&split(&body, &twice).body, name);
        }
    }
}

/// A flat sheet of two faces, between a quarter of an ellipse with a fitted
/// p-curve and its chord.
fn fitted() -> Body {
    let flat = upright(p(0.0, 0.0, 0.0));
    let quarter = ParameterRange::new(0.0, FRAC_PI_2).unwrap();
    let curve = Ellipse::new(flat, 2.5, 2.0, quarter, tolerance()).unwrap();
    let wide = ParameterRange::new(-4.0, 4.0).unwrap();
    let surface = Plane::new(flat, wide, wide, tolerance()).unwrap();
    let limits = PcurveLimits::new(FitTolerance::new(1e-7).unwrap());
    let fit = fit_pcurve(&curve, &surface, None, limits).unwrap();

    let mut body = Body::new(IdSource::new());
    body.set_kind(topology::BodyKind::Sheet);
    let [start, end] = [0.0, FRAC_PI_2].map(|t| curve.evaluate(t).unwrap());
    let face = body
        .make_vertex_face_shell(start, Arc::new(surface))
        .unwrap();
    let pcurve: Arc<dyn Curve2 + Send + Sync> = Arc::new(fit.curve);
    let geometry = EdgeGeometry {
        curve: Arc::new(curve),
        along: pcurve.clone(),
        against: pcurve,
    };
    let made = body
        .make_edge_vertex(Corner::LoneVertex(face), end, geometry)
        .unwrap();
    let back = body.halfedges().get(made).unwrap().twin();
    let chord = Line::between(end, start, tolerance()).unwrap();
    let flat_chord = closed_form_pcurve(&chord, &surface, tolerance()).unwrap();
    let geometry = EdgeGeometry {
        curve: Arc::new(chord),
        along: flat_chord.clone(),
        against: flat_chord,
    };
    let closing = body
        .make_edge_face(Corner::Before(back), Corner::Before(made), geometry, None)
        .unwrap();
    let other = body.halfedges().get(closing).unwrap().twin();
    let other = body.halfedges().get(other).unwrap().parent_loop().unwrap();
    let other = body.loops().get(other).unwrap().face();
    body.set_face_sense(other, false).unwrap();
    let edge = body.halfedges().get(made).unwrap().edge();
    body.set_edge_tolerance(edge, Some(fit.bound.next_up()))
        .unwrap();
    body
}

#[test]
fn an_edge_with_a_fitted_pcurve_is_cut() {
    let body = fitted();
    assert_good(&body, "before");
    for edge in edges(&body) {
        assert_cut(&body, edge, part_way(&body, edge, 0.3), "fitted");
    }
}

#[test]
fn a_free_edge_of_a_sheet_is_cut() {
    let corners = [p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0), p(4.0, 4.0, 0.0)];
    let curves = (0..3)
        .map(|i| line(corners[i], corners[(i + 1) % 3]))
        .collect();
    let profile = Profile::new(curves, vec![], tolerance().angular(), tolerance()).unwrap();
    let up = Vector3::new(0.0, 0.0, 2.0);
    let made = extrude_sheet(&profile, up, tolerance(), IdSource::new()).unwrap();
    let body = made.body();
    for edge in edges(body) {
        assert_cut(body, edge, part_way(body, edge, 0.5), "sheet");
    }
}

/// Splits both operands at the new vertices of a boolean of the two.
fn split_both(first: &Body, second: &Body) -> [SplitEdges; 2] {
    let found = new_vertices(first, second, tolerance()).unwrap();
    [(Operand::First, first), (Operand::Second, second)].map(|(side, body)| {
        let cut = split_edges(body, side, &found, tolerance()).unwrap();
        assert_good(&cut.body, "operand");
        for (new, made) in found.iter().zip(&cut.vertices) {
            let on_edge =
                new.edges.iter().any(|e| e.side == side) || new.old.iter().any(|&(s, _)| s == side);
            assert_eq!(made.is_some(), on_edge);
            if let Some(made) = made {
                let made = cut.body.vertices().get(*made).unwrap();
                assert_eq!(made.position(), new.position);
            }
        }
        cut
    })
}

fn pair(a: &Body, b: &Body) -> (Body, Body) {
    let ids = IdSource::new();
    let mut first = Body::new(ids.clone());
    first.copy_from_with_new_ids(a).unwrap();
    let mut second = Body::new(ids);
    second.copy_from_with_new_ids(b).unwrap();
    (first, second)
}

#[test]
fn crossing_boxes_have_three_edges_cut_each() {
    let (a, b) = pair(&cube([0.0; 3]), &cube([4.0; 3]));
    for cut in split_both(&a, &b) {
        assert_eq!(counts(&cut.body), [11, 15, 6]);
        assert_eq!(cut.vertices.iter().flatten().count(), 3);
    }
}

#[test]
fn a_drum_through_a_box_has_its_seam_cut_twice() {
    let (a, b) = pair(&cube([0.0; 3]), &drum(p(4.0, 4.0, -2.0)));
    let [first, second] = split_both(&a, &b);
    assert_eq!(record(&first.body), record(&a));
    assert_eq!(counts(&second.body), [4, 5, 3]);
}

#[test]
fn a_drum_through_a_side_of_a_box_has_its_rims_cut_twice() {
    // The axis is 1 inside the side at x = 0, and both rims are in the box's
    // height, so each rim crosses that side twice.
    let low = cylinder(2.0, 4.0, &upright(p(1.0, 4.0, 2.0)), tolerance());
    let (a, b) = pair(&cube([0.0; 3]), &low.unwrap().body);
    let [_, second] = split_both(&a, &b);
    assert_eq!(counts(&second.body), [6, 7, 3]);
}

#[test]
fn a_position_off_the_edge_at_its_parameter_is_refused() {
    let body = cube([0.0; 3]);
    let edge = line_of(&body);
    let id = body.edges().id(edge).unwrap();
    let good = part_way(&body, edge, 0.25);
    let off = |far: f64| {
        let mut cut = part_way(&body, edge, 0.5);
        cut.position.y += far;
        cut
    };
    assert_eq!(
        counts(&split(&body, &[off(T - T / 1024.0)]).body),
        [9, 13, 6]
    );
    for far in [T, T + T / 1024.0, f64::NAN] {
        let error = refused(&body, &[good.clone(), off(far)]);
        assert_eq!(error, SplitError::OffEdge { edge: id }, "{far}");
    }
    let mut outside = part_way(&body, edge, 0.5);
    outside.edges[0].parameter = 100.0;
    assert_eq!(refused(&body, &[outside]), SplitError::OffEdge { edge: id });
}

#[test]
fn a_second_vertex_on_one_side_is_refused() {
    let body = cube([0.0; 3]);
    let edge = line_of(&body);
    let other = edge_between(&body, p(0.0, 0.0, 0.0), p(0.0, 0.0, 8.0));
    let mut twice = part_way(&body, edge, 0.5);
    twice.edges.extend(part_way(&body, other, 0.5).edges);
    // Both edges are loose enough to have the one position.
    let mut loose = body.duplicate();
    for edge in [edge, other] {
        loose.set_edge_tolerance(edge, Some(6.0)).unwrap();
    }
    assert!(matches!(
        refused(&loose, &[twice]),
        SplitError::SecondVertex { .. }
    ));

    let (corner, _) = body.vertices().iter().next().unwrap();
    let mut taken = part_way(&body, edge, 0.5);
    taken.old = vec![(Operand::First, corner)];
    let id = body.edges().id(edge).unwrap();
    assert_eq!(
        refused(&body, &[taken]),
        SplitError::SecondVertex { edge: id }
    );
}

#[test]
fn two_vertices_at_one_parameter_cut_the_same_in_either_order() {
    let body = cube([0.0; 3]);
    let edge = line_of(&body);
    let near = part_way(&body, edge, 0.5);
    let mut beside = near.clone();
    beside.position.y += T / 2.0;
    for cuts in [[near.clone(), beside.clone()], [beside, near.clone()]] {
        let made = split(&body, &cuts);
        assert_eq!(made.vertices[0], made.vertices[1]);
        let vertex = made.vertices[0].unwrap();
        let vertex = made.body.vertices().get(vertex).unwrap();
        assert_eq!(vertex.position(), near.position);
    }
}

#[test]
fn of_two_vertices_at_one_point_the_looser_is_made_in_either_order() {
    let body = cube([0.0; 3]);
    let near = part_way(&body, line_of(&body), 0.5);
    for (tighter, looser) in [(None, Some(3.0 * T)), (Some(2.0 * T), Some(3.0 * T))] {
        let [a, b] = [tighter, looser].map(|tolerance| NewVertex {
            tolerance,
            ..near.clone()
        });
        for cuts in [[a.clone(), b.clone()], [b, a]] {
            let made = split(&body, &cuts);
            assert_eq!(made.vertices[0], made.vertices[1]);
            let vertex = made.vertices[0].unwrap();
            let vertex = made.body.vertices().get(vertex).unwrap();
            assert_eq!(vertex.tolerance(), looser);
        }
    }
}

#[test]
fn a_vertex_at_an_end_of_one_edge_and_inside_another_is_refused() {
    let mut body = cube([0.0; 3]);
    let edge = line_of(&body);
    let upright = edge_between(&body, p(0.0, 0.0, 0.0), p(0.0, 0.0, 8.0));
    // Loose enough to have the top of the upright edge on it.
    body.set_edge_tolerance(edge, Some(10.0)).unwrap();
    let domain = body.edges().get(upright).unwrap().curve().domain();
    let [start, end] = ends(&body, upright);
    let top = if start.z > end.z {
        domain.start()
    } else {
        domain.end()
    };
    let mut cut = at(&body, upright, top);
    cut.edges.extend(part_way(&body, edge, 0.5).edges);
    assert!(matches!(
        refused(&body, &[cut]),
        SplitError::SecondVertex { .. }
    ));
}

#[test]
fn an_edge_that_comes_back_through_its_end_is_refused_there() {
    let points = [[0.0, 0.0], [1.0, 0.0], [0.0, 0.0], [0.0, 1.0]];
    let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap();
    let curve = points.map(|[x, y]| p(x, y, 0.0)).to_vec();
    let curve = NurbsCurve::new(knots(), curve, vec![1.0; 4]).unwrap();
    let pcurve = points.map(|[x, y]| Point2::new(x, y)).to_vec();
    let pcurve = NurbsCurve2::new(knots(), pcurve, vec![1.0; 4]).unwrap();
    let pcurve: Arc<dyn Curve2 + Send + Sync> = Arc::new(pcurve);
    let wide = ParameterRange::new(-2.0, 2.0).unwrap();
    let plane = Plane::new(upright(p(0.0, 0.0, 0.0)), wide, wide, tolerance()).unwrap();

    let mut body = Body::new(IdSource::new());
    let face = body
        .make_vertex_face_shell(p(0.0, 0.0, 0.0), Arc::new(plane))
        .unwrap();
    let geometry = EdgeGeometry {
        curve: Arc::new(curve),
        along: pcurve.clone(),
        against: pcurve,
    };
    body.make_edge_vertex(Corner::LoneVertex(face), p(0.0, 1.0, 0.0), geometry)
        .unwrap();
    let edge = edges(&body)[0];
    let id = body.edges().id(edge).unwrap();
    assert_eq!(
        refused(&body, &[at(&body, edge, 2.0)]),
        SplitError::ThroughEnd { edge: id }
    );
}
