//! Extruded solids and sheets (P4-22): the box and the cylinder of
//! `test-bodies`, volumes against areas worked by hand, and which face, edge
//! and vertex comes from which curve of the profile.

use crate::layered::made;
use construct::{Profile, ProfileCurve, ProfileEdge};
use geometry::{
    Circle, Curve, Cylinder, Frame, Line, ParameterRange, Plane, Point3, RigidTransform, Vector3,
};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, NurbsSurface};
use rcad_kernel::{Inventory, Kind, LayeredBody, LayeredRole, extrude_sheet, extrude_solid};
use std::collections::BTreeSet;
use std::f64::consts::{PI, TAU};
use test_bodies::placements::Placements;
use test_bodies::{TestBody, block, cylinder, measure, world};
use topology::{Body, BodyKind, Entities, Face, HalfEdge, Handle, IdSource, StableId};

/// Curves on z = 0 that go anticlockwise seen from above.
pub struct Outline {
    pub name: &'static str,
    pub curves: Vec<ProfileCurve>,
    /// Worked by hand.
    pub area: f64,
}

pub fn at(x: f64, y: f64) -> Point3 {
    Point3::new(x, y, 0.0)
}

pub fn up(height: f64) -> Vector3 {
    Vector3::new(0.0, 0.0, height)
}

pub fn polygon(corners: &[Point3]) -> Vec<ProfileCurve> {
    let next = corners.iter().cycle().skip(1);
    corners
        .iter()
        .zip(next)
        .map(|(&from, &to)| line(from, to))
        .collect()
}

pub fn line(from: Point3, to: Point3) -> ProfileCurve {
    ProfileCurve::Line(Line::between(from, to, Tolerance::default()).unwrap())
}

pub fn arc(centre: Point3, radius: f64, from: f64, to: f64) -> Circle {
    let x = Vector3::new(1.0, 0.0, 0.0);
    let frame = Frame::new(centre, up(1.0), x, Tolerance::default()).unwrap();
    let turn = ParameterRange::new(from, to).unwrap();
    Circle::new(frame, radius, turn, Tolerance::default()).unwrap()
}

/// A parabola through the first and last pole.
pub fn parabola(poles: [Point3; 3]) -> ProfileCurve {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    ProfileCurve::Spline(NurbsCurve::new(knots, poles.to_vec(), vec![1.0; 3]).unwrap())
}

pub fn rectangle() -> Outline {
    Outline {
        name: "rectangle",
        curves: polygon(&[at(0.0, 0.0), at(4.0, 0.0), at(4.0, 3.0), at(0.0, 3.0)]),
        area: 12.0,
    }
}

pub fn disc() -> Outline {
    Outline {
        name: "disc",
        curves: vec![ProfileCurve::Circle(arc(at(0.0, 0.0), 2.0, 0.0, TAU))],
        area: 4.0 * PI,
    }
}

/// Two thirds of the triangle of its poles, whose area is 12.
pub fn arch() -> Outline {
    Outline {
        name: "arch",
        curves: vec![
            line(at(0.0, 0.0), at(4.0, 0.0)),
            parabola([at(4.0, 0.0), at(2.0, 6.0), at(0.0, 0.0)]),
        ],
        area: 8.0,
    }
}

/// An ellipse of radii 3 and 2 as one closed spline.
fn ellipse() -> Outline {
    let circle = NurbsCurve::from_circle(&arc(at(0.0, 0.0), 1.0, 0.0, TAU)).unwrap();
    let points = circle.control_points().iter();
    let points = points.map(|p| at(3.0 * p.x + 1.0, 2.0 * p.y));
    let curve = NurbsCurve::new(
        circle.knots().clone(),
        points.collect(),
        circle.weights().to_vec(),
    );
    Outline {
        name: "ellipse",
        curves: vec![ProfileCurve::Spline(curve.unwrap())],
        area: 6.0 * PI,
    }
}

/// A 4 by 2 rectangle with a half disc at each end.
fn slot() -> Outline {
    Outline {
        name: "slot",
        curves: vec![
            line(at(-2.0, -1.0), at(2.0, -1.0)),
            ProfileCurve::Circle(arc(at(2.0, 0.0), 1.0, -PI / 2.0, PI / 2.0)),
            line(at(2.0, 1.0), at(-2.0, 1.0)),
            ProfileCurve::Circle(arc(at(-2.0, 0.0), 1.0, PI / 2.0, 1.5 * PI)),
        ],
        area: 8.0 + PI,
    }
}

/// The rectangle with a half disc cut out of its top. The arc goes clockwise.
fn notch() -> Outline {
    let (down, x) = (up(-1.0), Vector3::new(1.0, 0.0, 0.0));
    let frame = Frame::new(at(2.0, 3.0), down, x, Tolerance::default()).unwrap();
    let turn = ParameterRange::new(0.0, PI).unwrap();
    let bite = Circle::new(frame, 1.0, turn, Tolerance::default()).unwrap();
    let mut curves = rectangle().curves;
    let end = curves.pop().unwrap();
    curves[2] = line(at(4.0, 3.0), at(3.0, 3.0));
    curves.push(ProfileCurve::Circle(bite));
    curves.push(line(at(1.0, 3.0), at(0.0, 3.0)));
    curves.push(end);
    Outline {
        name: "notch",
        curves,
        area: 12.0 - PI / 2.0,
    }
}

/// A rectangle without a quarter, with a corner that turns the other way.
fn l_shape() -> Outline {
    let corners = [
        [0.0, 0.0],
        [4.0, 0.0],
        [4.0, 1.0],
        [1.0, 1.0],
        [1.0, 3.0],
        [0.0, 3.0],
    ];
    Outline {
        name: "L",
        curves: polygon(&corners.map(|[x, y]| at(x, y))),
        area: 6.0,
    }
}

pub fn outlines() -> Vec<Outline> {
    vec![
        rectangle(),
        disc(),
        arch(),
        ellipse(),
        slot(),
        notch(),
        l_shape(),
    ]
}

/// Along the normal and against it, straight and at an angle.
pub fn vectors() -> [Vector3; 5] {
    [
        up(5.0),
        up(-5.0),
        Vector3::new(1.0, -2.0, 2.5),
        Vector3::new(-3.0, 0.5, -1.5),
        Vector3::new(0.0, 40.0, 0.25),
    ]
}

pub fn profile(curves: Vec<ProfileCurve>) -> Profile {
    let tolerance = Tolerance::default();
    Profile::new(curves, Vec::new(), tolerance.angular(), tolerance).unwrap()
}

pub fn solid(profile: &Profile, vector: Vector3) -> LayeredBody {
    extrude_solid(profile, vector, Tolerance::default(), IdSource::new()).unwrap()
}

pub fn sheet(profile: &Profile, vector: Vector3) -> LayeredBody {
    extrude_sheet(profile, vector, Tolerance::default(), IdSource::new()).unwrap()
}

/// Vertices, edges, faces, loops and shells.
pub fn counts(body: &Body) -> [usize; 5] {
    [
        body.vertices().len(),
        body.edges().len(),
        body.faces().len(),
        body.loops().len(),
        body.shells().len(),
    ]
}

pub fn assert_close(a: f64, b: f64, what: &str) {
    assert!((a - b).abs() <= 1e-9 * b.abs(), "{what}: {a} {b}");
}

/// The volume integrated over the faces by the test bodies' own measure.
pub fn assert_volume(built: &LayeredBody, expected: f64, what: &str) {
    assert_close(measure::volume(built.body()).unwrap(), expected, what);
}

pub fn assert_at(a: Point3, b: Point3, what: &str) {
    assert!((a - b).length() < 1e-8, "{what}: {a:?} {b:?}");
}

pub fn ends(curve: &dyn Curve) -> [Point3; 2] {
    let domain = curve.domain();
    [domain.start(), domain.end()].map(|t| curve.evaluate(t).unwrap())
}

pub fn middle(curve: &dyn Curve) -> f64 {
    (curve.domain().start() + curve.domain().end()) / 2.0
}

pub fn get<T>(entities: &Entities<T>, id: StableId) -> &T {
    entities.get(entities.handle(id).unwrap()).unwrap()
}

pub fn face(built: &LayeredBody, role: LayeredRole, index: Option<usize>) -> Handle<Face> {
    let id = made(built, Kind::Face, role, index).id;
    built.body().faces().handle(id).unwrap()
}

pub fn edge_id(built: &LayeredBody, role: LayeredRole, i: usize) -> StableId {
    made(built, Kind::Edge, role, Some(i)).id
}

fn halfedges_round(body: &Body, face: Handle<Face>) -> impl Iterator<Item = &HalfEdge> {
    let on_face = move |bound| body.loops().get(bound).unwrap().face() == face;
    let halfedges = body.halfedges().iter().map(|(_, halfedge)| halfedge);
    halfedges.filter(move |h| h.parent_loop().is_some_and(on_face))
}

pub fn edges_round(body: &Body, face: Handle<Face>) -> BTreeSet<StableId> {
    let edge = |h: &HalfEdge| body.edges().id(h.edge()).unwrap();
    halfedges_round(body, face).map(edge).collect()
}

/// The normal out of a face at the middle of one of its edges.
pub fn normal_at(body: &Body, face: Handle<Face>, edge: StableId) -> Vector3 {
    let halfedge = halfedges_round(body, face)
        .find(|h| body.edges().id(h.edge()) == Ok(edge))
        .unwrap();
    let uv = halfedge.pcurve().unwrap();
    let uv = uv
        .evaluate(middle(get(body.edges(), edge).curve()))
        .unwrap();
    let face = body.faces().get(face).unwrap();
    let normal = face.surface().normal(uv.u, uv.v).unwrap();
    if face.same_sense() {
        normal
    } else {
        normal * -1.0
    }
}

/// The edges of the outer loop and then of each hole, each with the position of
/// the one after it in its loop.
pub fn edges_in_turn(profile: &Profile) -> Vec<(&ProfileEdge, usize)> {
    let mut edges = Vec::new();
    for bound in std::iter::once(profile.outer()).chain(profile.holes()) {
        let (first, n) = (edges.len(), bound.edges().len());
        let next = (1..=n).map(|i| first + i % n);
        edges.extend(bound.edges().iter().zip(next));
    }
    edges
}

/// How a profile gets from the start of a body to its end.
pub struct Move<'a> {
    pub point: &'a dyn Fn(Point3) -> Point3,
    pub vector: &'a dyn Fn(Vector3) -> Vector3,
    /// The way it sets off.
    pub forward: Vector3,
}

/// Everything that a solid and a sheet share: what each entity was made from,
/// where it is, which way each side faces, and the checks of `topology`.
fn check_sides(profile: &Profile, to: &Move, built: &LayeredBody, what: &str) {
    let body = built.body();
    let edges = edges_in_turn(profile);
    let n = edges.len();
    let inventory = Inventory::of(body);
    built.report().check(&[], &inventory, n).unwrap();
    body.validate(Tolerance::default()).unwrap();
    body.validate_geometry(Tolerance::default()).unwrap();

    let ring = |ring, i| edge_id(built, LayeredRole::RingEdge { ring }, i);
    let upright = |i| edge_id(built, LayeredRole::Upright { layer: 0 }, i);
    for (i, &(edge, next)) in edges.iter().enumerate() {
        let start = ends(edge.curve())[0];
        for (k, position) in [start, (to.point)(start)].into_iter().enumerate() {
            let id = made(
                built,
                Kind::Vertex,
                LayeredRole::RingVertex { ring: k },
                Some(i),
            )
            .id;
            assert_at(get(body.vertices(), id).position(), position, what);
        }
        let rise = ends(get(body.edges(), upright(i)).curve());
        assert_at(rise[0], start, what);
        assert_at(rise[1], (to.point)(start), what);

        let [near, far] = [0, 1].map(|k| get(body.edges(), ring(k, i)).curve());
        assert_eq!(near.domain(), far.domain());
        assert_eq!(near.domain(), edge.curve().domain());
        for t in [near.domain().start(), middle(near), near.domain().end()] {
            let p = near.evaluate(t).unwrap();
            assert_at(far.evaluate(t).unwrap(), (to.point)(p), what);
        }
        for (a, b) in ends(near).into_iter().zip(ends(edge.curve())) {
            assert_at(a, b, what);
        }

        let side = face(built, LayeredRole::Side { layer: 0 }, Some(i));
        let round = [ring(0, i), upright(next), ring(1, i), upright(i)];
        assert_eq!(edges_round(body, side), round.into());
        // The outer loop goes anticlockwise about the profile's normal, and a
        // hole clockwise, so out is on the right of both.
        let along = near.derivatives(middle(near), 1).unwrap().get(1).unwrap();
        let out = along.cross(profile.frame().z_axis());
        for (k, out) in [out, (to.vector)(out)].into_iter().enumerate() {
            assert!(
                normal_at(body, side, ring(k, i)).dot(out) > 0.0,
                "{what} {i}"
            );
        }
    }
}

pub fn check_solid(profile: &Profile, vector: Vector3, what: &str) -> LayeredBody {
    let built = solid(profile, vector);
    check_capped(
        profile,
        &straight_along(vector, &|p| p + vector),
        &built,
        what,
    );
    built
}

fn straight_along<'a>(vector: Vector3, point: &'a dyn Fn(Point3) -> Point3) -> Move<'a> {
    Move {
        point,
        vector: &|v| v,
        forward: vector,
    }
}

/// A solid with a cap at each end.
pub fn check_capped(profile: &Profile, to: &Move, built: &LayeredBody, what: &str) {
    let body = built.body();
    let (n, holes) = (edges_in_turn(profile).len(), profile.holes().len());
    assert_eq!(body.kind(), BodyKind::Solid);
    let loops = n + 2 + 2 * holes;
    assert_eq!(counts(body), [2 * n, 3 * n, n + 2, loops, 1], "{what}");
    check_sides(profile, to, built, what);
    let normal = profile.frame().z_axis();
    let ways = [
        (to.forward * -1.0, normal),
        ((to.vector)(to.forward), (to.vector)(normal)),
    ];
    for (k, role) in [LayeredRole::StartCap, LayeredRole::EndCap]
        .into_iter()
        .enumerate()
    {
        let cap = face(built, role, None);
        let ring = |i| edge_id(built, LayeredRole::RingEdge { ring: k }, i);
        assert_eq!(edges_round(body, cap), (0..n).map(ring).collect());
        let normal = normal_at(body, cap, ring(0));
        let (out, square) = ways[k];
        assert!(normal.dot(out) > 0.0, "{what} {role:?}");
        assert!(normal.cross(square).length() < 1e-12);
    }
}

/// An open shell for each loop of the profile, with a free halfedge at both ends
/// of each side, and no caps.
pub fn check_sheet(profile: &Profile, vector: Vector3, what: &str) -> LayeredBody {
    let built = sheet(profile, vector);
    let body = built.body();
    let (n, holes) = (edges_in_turn(profile).len(), profile.holes().len());
    assert_eq!(body.kind(), BodyKind::Sheet);
    assert_eq!(counts(body), [2 * n, 3 * n, n, n, 1 + holes], "{what}");
    check_sides(
        profile,
        &straight_along(vector, &|p| p + vector),
        &built,
        what,
    );
    let free = body.halfedges().iter();
    let free = free.filter(|(_, h)| h.parent_loop().is_none());
    let mut free: Vec<_> = free
        .map(|(_, h)| body.edges().id(h.edge()).unwrap())
        .collect();
    free.sort();
    let ring = |ring| (0..n).map(move |i| (ring, i));
    let rings = ring(0).chain(ring(1));
    let mut rings: Vec<_> = rings
        .map(|(ring, i)| edge_id(&built, LayeredRole::RingEdge { ring }, i))
        .collect();
    rings.sort();
    assert_eq!(free, rings, "{what}");
    built
}

/// The volume is the area times the height between the caps, which is not the
/// length of a vector at an angle.
#[test]
fn every_outline_goes_every_way_as_a_solid() {
    for outline in outlines() {
        let profile = profile(outline.curves);
        for vector in vectors() {
            let what = format!("{} {vector:?}", outline.name);
            let built = check_solid(&profile, vector, &what);
            assert_volume(&built, outline.area * vector.z.abs(), &what);
        }
    }
}

#[test]
fn every_outline_goes_every_way_as_a_sheet() {
    for outline in outlines() {
        let profile = profile(outline.curves);
        for vector in vectors() {
            let what = format!("{} {vector:?}", outline.name);
            check_sheet(&profile, vector, &what);
        }
    }
}

type Key = [u64; 3];

/// A point as something that can be ordered. Adding 0 makes -0 the same as 0.
fn key(p: Point3) -> Key {
    [p.x, p.y, p.z].map(|c| (c + 0.0).to_bits())
}

fn positions(body: &Body) -> BTreeSet<Key> {
    let vertices = body.vertices().iter();
    vertices.map(|(_, v)| key(v.position())).collect()
}

/// For a face on a plane: its corners and the normal out of it.
fn flat_faces(body: &Body) -> Vec<(BTreeSet<Key>, Vector3)> {
    let faces = body.faces().iter();
    let faces = faces.filter(|(_, face)| face.surface().as_any().is::<Plane>());
    faces
        .map(|(handle, _)| {
            let corner = |h: &HalfEdge| body.vertices().get(h.origin()).unwrap().position();
            let corners = halfedges_round(body, handle).map(corner).map(key);
            let edge = *edges_round(body, handle).first().unwrap();
            (corners.collect(), normal_at(body, handle, edge))
        })
        .collect()
}

/// The same corners, the same flat faces that face the same way, and the facts
/// of the test body.
pub fn assert_same(ours: &Body, theirs: &TestBody) {
    let facts = &theirs.facts;
    let expected = [facts.vertices, facts.edges, facts.faces, facts.loops, 1];
    assert_eq!(counts(ours), expected);
    assert_eq!(positions(ours), positions(&theirs.body));
    let (ours_flat, theirs_flat) = (flat_faces(ours), flat_faces(&theirs.body));
    assert_eq!(ours_flat.len(), theirs_flat.len());
    for (corners, normal) in &ours_flat {
        let same =
            |(c, n): &&(BTreeSet<Key>, Vector3)| c == corners && (*n - *normal).length() < 1e-12;
        assert_eq!(theirs_flat.iter().filter(same).count(), 1, "{normal:?}");
    }
    assert_close(measure::volume(ours).unwrap(), facts.volume, "volume");
    assert_close(measure::area(ours).unwrap(), facts.area, "area");
}

#[test]
fn a_rectangle_makes_the_test_box() {
    let expected = block([4.0, 3.0, 5.0], &world(), Tolerance::default()).unwrap();
    let built = solid(&profile(rectangle().curves), up(5.0));
    assert_eq!(flat_faces(built.body()).len(), 6);
    assert_same(built.body(), &expected);

    // Down from the top gives the same box.
    let corners = [[0.0, 0.0], [4.0, 0.0], [4.0, 3.0], [0.0, 3.0]];
    let top = polygon(&corners.map(|[x, y]| Point3::new(x, y, 5.0)));
    assert_same(solid(&profile(top), up(-5.0)).body(), &expected);
}

pub fn cylinders(body: &Body) -> Vec<Cylinder> {
    let faces = body.faces().iter();
    faces
        .filter_map(|(_, face)| face.surface().as_any().downcast_ref::<Cylinder>())
        .copied()
        .collect()
}

#[test]
fn a_circle_makes_the_test_cylinder() {
    let expected = cylinder(2.0, 5.0, &world(), Tolerance::default()).unwrap();
    let built = solid(&profile(disc().curves), up(5.0));
    assert_same(built.body(), &expected);
    assert_eq!(cylinders(built.body()), cylinders(&expected.body));
    assert_eq!(cylinders(built.body()).len(), 1);
}

/// Each segment of the profile, pushed straight and at an angle.
#[test]
fn the_kind_of_a_side_follows_the_type_of_its_curve() {
    let profile = profile(slot().curves);
    for (vector, round) in [(up(3.0), true), (up(-3.0), true), (vectors()[2], false)] {
        let built = solid(&profile, vector);
        let body = built.body();
        for (i, edge) in profile.outer().edges().iter().enumerate() {
            let side = face(&built, LayeredRole::Side { layer: 0 }, Some(i));
            let surface = body.faces().get(side).unwrap().surface().as_any();
            let near = edge_id(&built, LayeredRole::RingEdge { ring: 0 }, i);
            let curve = get(body.edges(), near).curve().as_any();
            match edge {
                ProfileEdge::Circle { .. } if round => {
                    assert!(surface.is::<Cylinder>() && curve.is::<Circle>());
                }
                // The circle, its two p-curves and the side change type together.
                ProfileEdge::Circle { .. } => {
                    assert!(surface.is::<NurbsSurface>() && curve.is::<NurbsCurve>());
                }
                _ => assert!(surface.is::<Plane>() && curve.is::<Line>()),
            }
        }
    }
}

/// A spline cut at its corners gives a side for each piece, and the profile
/// says which curve each came from.
#[test]
fn a_creased_curve_gives_a_side_for_each_piece() {
    let corners = [[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0], [0.0, 0.0]];
    let knots = vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0];
    let points = corners.map(|[x, y]| at(x, y)).to_vec();
    let square = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, vec![1.0; 5]);
    let profile = profile(vec![ProfileCurve::Spline(square.unwrap())]);
    assert_eq!(profile.outer().sources(), [0; 4]);
    for vector in vectors() {
        let built = check_solid(&profile, vector, "square spline");
        assert_volume(&built, 4.0 * vector.z.abs(), "square spline");
    }
}

/// A clockwise outline is turned round by the profile, and its entries are
/// those of the profile and not of the caller's list.
#[test]
fn a_clockwise_outline_makes_the_same_solid() {
    let mut corners = [at(0.0, 0.0), at(4.0, 0.0), at(4.0, 3.0), at(0.0, 3.0)];
    corners.reverse();
    let profile = profile(polygon(&corners));
    assert!(profile.outer().reversed());
    for vector in vectors() {
        let built = check_solid(&profile, vector, "clockwise");
        assert_volume(&built, 12.0 * vector.z.abs(), "clockwise");
        check_sheet(&profile, vector, "clockwise");
    }
}

pub fn placed(curve: &ProfileCurve, to: &RigidTransform) -> ProfileCurve {
    let curve: &dyn Curve = match curve {
        ProfileCurve::Line(curve) => curve,
        ProfileCurve::Circle(curve) => curve,
        ProfileCurve::Spline(curve) => curve,
    };
    let moved = curve.moved(to).unwrap();
    let moved = moved.as_any();
    if let Some(&line) = moved.downcast_ref::<Line>() {
        ProfileCurve::Line(line)
    } else if let Some(&circle) = moved.downcast_ref::<Circle>() {
        ProfileCurve::Circle(circle)
    } else {
        ProfileCurve::Spline(moved.downcast_ref::<NurbsCurve>().unwrap().clone())
    }
}

/// The outlines turned any way and moved, each with its placement. Some of the
/// profiles have their normal turned over, since it is always the one whose
/// largest component is positive.
pub fn placed_outlines(mut places: Placements) -> Vec<(RigidTransform, Outline, Profile)> {
    let mut placed_outlines = Vec::new();
    let mut turned_over = 0;
    for _ in 0..3 {
        let to = RigidTransform::new(places.general());
        for outline in outlines() {
            let curves = outline.curves.iter().map(|curve| placed(curve, &to));
            let profile = profile(curves.collect());
            let normal = to.apply_vector(up(1.0)).unwrap();
            turned_over += usize::from(normal.dot(profile.frame().z_axis()) < 0.0);
            placed_outlines.push((to, outline, profile));
        }
    }
    assert!(
        (1..placed_outlines.len()).contains(&turned_over),
        "{turned_over}"
    );
    placed_outlines
}

/// Up to 90 mm from the origin. The flattest vector is left out: the
/// independent measure takes a minute on some of its bodies.
#[test]
fn outlines_turned_any_way() {
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    for (to, outline, profile) in placed_outlines(Placements::new(22, 10.0, fine).unwrap()) {
        for vector in &vectors()[..4] {
            let along = to.apply_vector(*vector).unwrap();
            let what = format!("{} {vector:?} at {to:?}", outline.name);
            let built = check_solid(&profile, along, &what);
            assert_volume(&built, outline.area * vector.z.abs(), &what);
            check_sheet(&profile, along, &what);
        }
    }
}

/// Up to 1 km from the origin, where a coordinate is good to about 1e-10 mm.
#[test]
fn outlines_far_from_the_origin() {
    let places = Placements::new(25, 100.0, Tolerance::default()).unwrap();
    for (to, outline, profile) in placed_outlines(places) {
        for vector in vectors() {
            let along = to.apply_vector(vector).unwrap();
            let what = format!("{} {vector:?} at {to:?}", outline.name);
            check_solid(&profile, along, &what);
            check_sheet(&profile, along, &what);
        }
    }
}
