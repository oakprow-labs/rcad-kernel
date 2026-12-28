//! The save and load round trip (docs/plan.md P5-31), for the end-to-end
//! tests of phase 5: call [`round_trip`] on every result.
//!
//! "Saved" is the JSON of a `BodyRecord`. The loaded body must pass
//! `validate()` and the geometric check, and be the same body as the original
//! by the rule of `test_bodies::same`, with its volume and area.

use crate::extrude::{arc, arch, at, disc, line, polygon, profile, rectangle, sheet, solid, up};
use crate::extrude_holes::{plate, round, with_holes};
use crate::loft::{Section, build, circle, row, square};
use crate::loft_point::{apex, ending_at};
use crate::sweep::{carried, options, ring, s_bend};
use construct::{Profile, ProfileCurve};
use geometry::{Cone, Cylinder, Frame, Plane, Point3, Sphere, Torus, Vector3};
use numeric::Tolerance;
use nurbs::{NurbsCurve, NurbsSurface};
use rcad_kernel::{LayeredBody, LoftBodyOptions, revolve_solid, sweep_solid};
use std::collections::BTreeMap;
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use test_bodies::same::{
    close, compare, compare_edges, compare_faces, compare_halfedges, compare_measures,
    compare_shapes, compare_vertices,
};
use test_bodies::{BlindHole, block, block_with_blind_hole, cylinder, half_cylinder};
use topology::{Body, BodyKind, BodyRecord, Entity, Face, Handle, IdSource};

/// Saves `body`, loads it back and checks that nothing was lost. Panics with
/// the first difference. Returns the loaded body.
pub fn round_trip(body: &Body, tolerance: Tolerance) -> Body {
    let loaded = round_trip_unmeasured(body, tolerance);
    if let Err(difference) = compare_measures(body, &loaded) {
        panic!("the round trip failed: {difference}");
    }
    loaded
}

/// [`round_trip`] without the volume and area, for bodies that the independent
/// measure takes too long on.
pub fn round_trip_unmeasured(body: &Body, tolerance: Tolerance) -> Body {
    let saved = serde_json::to_string(&body.record().expect("the body can be saved"))
        .expect("a record can be written");
    let record: BodyRecord = serde_json::from_str(&saved).expect("a saved body can be read");
    let loaded = Body::from_record(&record, IdSource::new(), tolerance).expect("it loads");
    loaded
        .validate(tolerance)
        .expect("the loaded body is valid");
    loaded
        .validate_geometry(tolerance)
        .expect("the loaded geometry fits");
    if let Err(difference) = compare_shapes(body, &loaded, tolerance) {
        panic!("the round trip failed: {difference}");
    }
    loaded
}

fn tolerance() -> Tolerance {
    Tolerance::default()
}

fn tilted() -> Frame {
    Frame::new(
        Point3::new(1e3, -30.0, 12.5),
        Vector3::new(1.0, 2.0, 3.0),
        Vector3::new(3.0, 0.0, -1.0),
        tolerance(),
    )
    .expect("a frame")
}

fn sized_block(x: f64) -> Body {
    block([x, 20.0, 30.0], &test_bodies::world(), tolerance())
        .expect("a block")
        .body
}

fn sized_cylinder(radius: f64) -> Body {
    cylinder(radius, 9.0, &test_bodies::world(), tolerance())
        .expect("a cylinder")
        .body
}

fn first_vertex(body: &Body) -> Handle<topology::Vertex> {
    body.vertices().iter().next().expect("a vertex").0
}

fn first_edge(body: &Body) -> Handle<topology::Edge> {
    body.edges().iter().next().expect("an edge").0
}

fn first_face(body: &Body) -> Handle<Face> {
    body.faces().iter().next().expect("a face").0
}

#[test]
fn every_test_body_survives_the_round_trip() {
    let hole = BlindHole {
        centre: [5.0, 6.0],
        radius: 2.0,
        depth: 4.0,
    };
    for frame in [test_bodies::world(), tilted()] {
        let t = tolerance();
        let bodies = [
            block([10.0, 20.0, 30.0], &frame, t).unwrap(),
            cylinder(4.0, 9.0, &frame, t).unwrap(),
            half_cylinder(4.0, 9.0, &frame, t).unwrap(),
            block_with_blind_hole([10.0, 12.0, 8.0], hole, &frame, t).unwrap(),
        ];
        for test in bodies {
            let loaded = round_trip(&test.body, t);
            assert_eq!(loaded.vertices().len(), test.facts.vertices);
            assert_eq!(loaded.edges().len(), test.facts.edges);
            assert_eq!(loaded.faces().len(), test.facts.faces);
            assert_eq!(loaded.loops().len(), test.facts.loops);
        }
    }
}

// What the intersection of two bodies apart gives.
#[test]
fn an_empty_body_survives_the_round_trip() {
    let loaded = round_trip(&Body::new(IdSource::new()), tolerance());
    assert!(loaded.faces().is_empty());
}

#[test]
fn tolerances_and_parents_survive_the_round_trip() {
    let mut body = sized_block(10.0);
    let (vertex, edge, face) = (first_vertex(&body), first_edge(&body), first_face(&body));
    let parent = body.faces().id(face).unwrap();
    body.set_vertex_tolerance(vertex, Some(2e-6)).unwrap();
    body.set_edge_tolerance(edge, Some(2e-6)).unwrap();
    body.set_parents(Entity::Edge(edge), &[parent]).unwrap();
    let loaded = round_trip(&body, tolerance());
    assert_eq!(compare(&body, &loaded, tolerance()), Ok(()));
}

#[test]
fn each_lost_property_is_reported() {
    let original = sized_block(10.0);
    let differs = |change: &dyn Fn(&mut Body), what: &str| {
        let mut other = sized_block(10.0);
        change(&mut other);
        let difference = compare(&original, &other, tolerance()).unwrap_err();
        assert!(difference.contains(what), "{what}: {difference}");
    };
    differs(&|b| b.set_kind(BodyKind::Sheet), "body kind");
    differs(
        &|b| b.set_vertex_tolerance(first_vertex(b), Some(2e-6)).unwrap(),
        "tolerance of vertex",
    );
    differs(
        &|b| b.set_edge_tolerance(first_edge(b), Some(2e-6)).unwrap(),
        "tolerance of edge",
    );
    differs(
        &|b| {
            let face = first_face(b);
            let parent = b.faces().id(face).unwrap();
            b.set_parents(Entity::Face(face), &[parent]).unwrap();
        },
        "parents of a face",
    );
    differs(
        &|b| b.set_face_sense(first_face(b), false).unwrap(),
        "sense of face",
    );
    differs(
        &|b| {
            b.renew_id(Entity::Vertex(first_vertex(b))).unwrap();
        },
        "is missing",
    );
    let difference = compare(&original, &sized_cylinder(4.0), tolerance()).unwrap_err();
    assert!(difference.contains("vertex count"), "{difference}");
}

#[test]
fn moved_geometry_is_reported_by_each_sampled_check() {
    let (a, b) = (sized_cylinder(4.0), sized_cylinder(4.5));
    let t = tolerance();
    for (result, what) in [
        (compare_vertices(&a, &b, t), "position of vertex"),
        (compare_halfedges(&a, &b, t), "p-curve of halfedge"),
        (compare_edges(&a, &b, t), "curve of edge"),
        (compare_faces(&a, &b, t), "surface of face"),
        (compare_measures(&a, &b), "area"),
    ] {
        let difference = result.unwrap_err();
        assert!(difference.contains(what), "{what}: {difference}");
    }
}

#[test]
fn points_a_tolerance_apart_differ() {
    let t = Tolerance::new(1.0 / 131_072.0, 1e-11).unwrap();
    let from = Point3::new(1.0, 0.0, 0.0);
    let at = |gap: f64| Point3::new(1.0 + gap, 0.0, 0.0);
    assert!(close(from, at(t.linear() / 2.0), t));
    assert!(!close(from, at(t.linear()), t));
    assert!(!close(from, at(t.linear() * 2.0), t));
}

/// How many faces of each kind of surface the body has, so that a case is the
/// body it says it is.
fn surfaces(body: &Body) -> BTreeMap<&'static str, usize> {
    let mut found = BTreeMap::new();
    for (_, face) in body.faces().iter() {
        let any = face.surface().as_any();
        let kind = [
            ("plane", any.is::<Plane>()),
            ("cylinder", any.is::<Cylinder>()),
            ("cone", any.is::<Cone>()),
            ("sphere", any.is::<Sphere>()),
            ("torus", any.is::<Torus>()),
            ("spline", any.is::<NurbsSurface>()),
        ]
        .into_iter()
        .find_map(|(kind, is)| is.then_some(kind))
        .expect("a known surface");
        *found.entry(kind).or_insert(0) += 1;
    }
    found
}

/// Saves, loads and compares a body with these surfaces.
fn saved_and_loaded(built: &LayeredBody, kind: BodyKind, faces: &[(&str, usize)]) -> Body {
    let loaded = round_trip(built.body(), tolerance());
    assert_eq!(loaded.kind(), kind);
    assert_eq!(surfaces(&loaded), faces.iter().copied().collect());
    loaded
}

#[test]
fn an_extruded_box_and_cylinder_are_saved_and_loaded() {
    let block = solid(&profile(rectangle().curves), up(5.0));
    saved_and_loaded(&block, BodyKind::Solid, &[("plane", 6)]);
    let cylinder = solid(&profile(disc().curves), up(5.0));
    saved_and_loaded(&cylinder, BodyKind::Solid, &[("cylinder", 1), ("plane", 2)]);
}

/// Half a disc of radius 2 as a rational spline, on its diameter.
fn half_disc() -> Profile {
    let half = NurbsCurve::from_circle(&arc(at(0.0, 0.0), 2.0, 0.0, PI)).expect("a spline");
    assert!(half.weights().iter().any(|&weight| weight != 1.0));
    let diameter = line(at(-2.0, 0.0), at(2.0, 0.0));
    profile(vec![ProfileCurve::Spline(half), diameter])
}

#[test]
fn extruded_spline_profiles_are_saved_and_loaded() {
    let rational = solid(&half_disc(), up(5.0));
    saved_and_loaded(&rational, BodyKind::Solid, &[("plane", 3), ("spline", 1)]);
    let parabola = solid(&profile(arch().curves), up(5.0));
    saved_and_loaded(&parabola, BodyKind::Solid, &[("plane", 3), ("spline", 1)]);
}

#[test]
fn an_extrusion_with_a_hole_is_saved_and_loaded() {
    let holed = with_holes(plate().curves, vec![round(1.0, 0.5, 2.0).curves]);
    let built = solid(&holed, up(5.0));
    let loaded = saved_and_loaded(&built, BodyKind::Solid, &[("cylinder", 1), ("plane", 6)]);
    let holes = loaded.faces().iter().map(|(_, f)| f.inner_loops().len());
    assert_eq!(holes.sum::<usize>(), 2);
}

#[test]
fn a_sheet_is_saved_and_loaded() {
    let built = sheet(&half_disc(), up(5.0));
    saved_and_loaded(&built, BodyKind::Sheet, &[("plane", 1), ("spline", 1)]);
}

/// The profile turned about the y axis.
fn turned(curves: Vec<ProfileCurve>, angle: f64) -> LayeredBody {
    let along = Vector3::new(0.0, 1.0, 0.0);
    revolve_solid(
        &profile(curves),
        at(0.0, 0.0),
        along,
        angle,
        tolerance(),
        IdSource::new(),
    )
    .expect("it turns")
}

/// 2 to 3 mm from the y axis, 1 mm high.
fn section() -> Vec<ProfileCurve> {
    polygon(&[at(2.0, 0.0), at(3.0, 0.0), at(3.0, 1.0), at(2.0, 1.0)])
}

#[test]
fn a_part_turn_and_a_washer_are_saved_and_loaded() {
    let part = turned(section(), 2.0);
    saved_and_loaded(&part, BodyKind::Solid, &[("cylinder", 2), ("plane", 4)]);
    let washer = turned(section(), TAU);
    saved_and_loaded(&washer, BodyKind::Solid, &[("cylinder", 2), ("plane", 2)]);
}

#[test]
fn a_turned_sphere_is_saved_and_loaded() {
    let half = arc(at(0.0, 0.0), 2.0, -FRAC_PI_2, FRAC_PI_2);
    let axis = line(at(0.0, 2.0), at(0.0, -2.0));
    let ball = turned(vec![ProfileCurve::Circle(half), axis], TAU);
    saved_and_loaded(&ball, BodyKind::Solid, &[("sphere", 1)]);
}

#[test]
fn a_turned_cone_is_saved_and_loaded() {
    let corners = [at(0.0, 0.0), at(3.0, 0.0), at(0.0, 4.0)];
    let cone = turned(polygon(&corners), TAU);
    saved_and_loaded(&cone, BodyKind::Solid, &[("cone", 1), ("plane", 1)]);
}

#[test]
fn a_turned_domed_cylinder_is_saved_and_loaded() {
    let dome = arc(at(0.0, 3.0), 2.0, 0.0, FRAC_PI_2);
    let curves = vec![
        line(at(0.0, 0.0), at(2.0, 0.0)),
        line(at(2.0, 0.0), at(2.0, 3.0)),
        ProfileCurve::Circle(dome),
        line(at(0.0, 5.0), at(0.0, 0.0)),
    ];
    saved_and_loaded(
        &turned(curves, TAU),
        BodyKind::Solid,
        &[("cylinder", 1), ("plane", 1), ("sphere", 1)],
    );
}

fn lofted(sections: &[construct::LoftSection], options: &LoftBodyOptions) -> LayeredBody {
    build(sections, options, BodyKind::Solid, tolerance()).expect("they loft")
}

#[test]
fn a_ruled_loft_is_saved_and_loaded() {
    let sections = row(&[square(4.0, 0.0), square(2.0, 3.0)]);
    let built = lofted(&sections, &LoftBodyOptions::ruled());
    saved_and_loaded(&built, BodyKind::Solid, &[("plane", 2), ("spline", 4)]);
}

#[test]
fn a_smooth_loft_is_saved_and_loaded() {
    let sections: [Section; 3] = [circle(2.0, 0.0), circle(3.0, 3.0), circle(1.0, 6.0)];
    let built = lofted(&row(&sections), &LoftBodyOptions::default());
    saved_and_loaded(&built, BodyKind::Solid, &[("plane", 2), ("spline", 1)]);
}

#[test]
fn a_loft_with_a_sharp_section_is_saved_and_loaded() {
    let mut sections = row(&[square(2.0, 0.0), square(4.0, 3.0), square(2.0, 6.0)]);
    sections[1] = sections[1].clone().sharp();
    let built = lofted(&sections, &LoftBodyOptions::default());
    saved_and_loaded(&built, BodyKind::Solid, &[("plane", 2), ("spline", 8)]);
}

#[test]
fn a_loft_ending_at_a_point_is_saved_and_loaded() {
    let sections = ending_at(&[square(4.0, 0.0), square(3.0, 2.0)], apex(0.0, 0.0, 5.0));
    let built = lofted(&sections, &LoftBodyOptions::default());
    let loaded = saved_and_loaded(&built, BodyKind::Solid, &[("plane", 1), ("spline", 4)]);
    let marked = loaded.halfedges().iter();
    let marked = marked.filter(|(_, h)| h.collapsed_side().is_some());
    assert_eq!(marked.count(), 4);
}

#[test]
fn a_sweep_is_saved_and_loaded() {
    let tube = profile(ring(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(1.0, 0.0, 0.0),
        1.0,
    ));
    let built = sweep_solid(
        &tube,
        &s_bend(),
        options(carried(), 1e-2),
        tolerance(),
        IdSource::new(),
    )
    .expect("it sweeps");
    saved_and_loaded(&built, BodyKind::Solid, &[("plane", 2), ("spline", 1)]);
}
