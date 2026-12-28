//! Lofted and ruled solids and sheets (P4-28): volumes against closed forms,
//! what each entity was made from and where it is, and the same body whichever
//! way the sections are given.

use crate::extrude::{
    assert_at, assert_close, assert_volume, counts, edge_id, edges_round, ends, face, get, middle,
    normal_at,
};
use crate::layered::made;
use crate::round_trip::round_trip;
use construct::{
    LineUpOptions, LoftOptions, LoftSection, MatchPoint, MatchPoints, split_sections_at,
};
use fit::Parameterization;
use geometry::{Circle, Frame, ParameterRange, Point3, RigidTransform, Vector3};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, NurbsSurface};
use rcad_kernel::{
    Inventory, Kind, LayeredBody, LayeredRole, LoftBodyOptions, LoftError, loft_sheet, loft_solid,
};
use std::f64::consts::{PI, TAU};
use test_bodies::placements::{Placements, Rng};
use test_bodies::{block, measure, world};
use topology::{Body, BodyKind, BodyRecord, IdSource, MeasureOptions, StableId};

/// One curve per segment, end to start.
pub type Section = Vec<NurbsCurve>;

pub const KINDS: [BodyKind; 2] = [BodyKind::Solid, BodyKind::Sheet];

pub fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

pub fn spline(degree: usize, poles: Vec<Point3>) -> NurbsCurve {
    let inner = (1..poles.len() - degree).map(|knot| knot as f64);
    let last = (poles.len() - degree) as f64;
    let mut knots = vec![0.0; degree + 1];
    knots.extend(inner);
    knots.extend(vec![last; degree + 1]);
    let weights = vec![1.0; poles.len()];
    NurbsCurve::new(KnotVector::new(degree, knots).unwrap(), poles, weights).unwrap()
}

pub fn polygon(corners: &[Point3]) -> Section {
    let next = corners.iter().cycle().skip(1);
    let pairs = corners.iter().zip(next);
    pairs.map(|(&a, &b)| spline(1, vec![a, b])).collect()
}

fn rectangle(a: f64, b: f64, z: f64) -> Section {
    let corners = [[-0.5, -0.5], [0.5, -0.5], [0.5, 0.5], [-0.5, 0.5]];
    polygon(&corners.map(|[x, y]| p(x * a, y * b, z)))
}

pub fn square(side: f64, z: f64) -> Section {
    rectangle(side, side, z)
}

fn arc(radius: f64, z: f64, turn: f64) -> NurbsCurve {
    let tolerance = Tolerance::default();
    let (up, x) = (Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0));
    let frame = Frame::new(p(0.0, 0.0, z), up, x, tolerance).unwrap();
    let turn = ParameterRange::new(0.0, turn).unwrap();
    NurbsCurve::from_circle(&Circle::new(frame, radius, turn, tolerance).unwrap()).unwrap()
}

pub fn circle(radius: f64, z: f64) -> Section {
    vec![arc(radius, z, TAU)]
}

/// Two segments.
pub fn half_disc(radius: f64, z: f64) -> Section {
    let flat = vec![p(-radius, 0.0, z), p(radius, 0.0, z)];
    vec![arc(radius, z, PI), spline(1, flat)]
}

/// Three segments.
fn quarter_disc(radius: f64, z: f64) -> Section {
    let [a, b, c] = [p(0.0, radius, z), p(0.0, 0.0, z), p(radius, 0.0, z)];
    vec![
        arc(radius, z, PI / 2.0),
        spline(1, vec![a, b]),
        spline(1, vec![b, c]),
    ]
}

/// Each control point moved and the weights kept, which is exact for an affine
/// map.
pub fn mapped(section: &Section, to: impl Fn(Point3) -> Point3) -> Section {
    let curve = |curve: &NurbsCurve| {
        let points = curve.control_points().iter().map(|&p| to(p)).collect();
        NurbsCurve::new(curve.knots().clone(), points, curve.weights().to_vec()).unwrap()
    };
    section.iter().map(curve).collect()
}

/// Turned about the z axis.
pub fn turned(section: &Section, angle: f64) -> Section {
    let (sin, cos) = angle.sin_cos();
    mapped(section, |q| {
        p(q.x * cos - q.y * sin, q.x * sin + q.y * cos, q.z)
    })
}

/// The other way round, from the same start.
pub fn backwards(section: &Section) -> Section {
    let segments = section.iter().rev();
    segments.map(|curve| curve.reversed().unwrap()).collect()
}

pub fn row(sections: &[Section]) -> Vec<LoftSection> {
    sections.iter().cloned().map(LoftSection::curves).collect()
}

pub fn build(
    sections: &[LoftSection],
    options: &LoftBodyOptions,
    kind: BodyKind,
    tolerance: Tolerance,
) -> Result<LayeredBody, LoftError> {
    let options = options.clone();
    match kind {
        BodyKind::Sheet => loft_sheet(sections, options, tolerance, IdSource::new()),
        _ => loft_solid(sections, options, tolerance, IdSource::new()),
    }
}

struct Case {
    name: &'static str,
    sections: Vec<Section>,
    ruled: bool,
    /// Worked by hand.
    volume: f64,
    /// How far off the volume may be on top of its own error, for rounded input.
    slack: f64,
}

impl Case {
    fn options(&self) -> LoftBodyOptions {
        if self.ruled {
            LoftBodyOptions::ruled()
        } else {
            LoftBodyOptions::default()
        }
    }

    /// The same case with other sections, built and checked.
    fn check(&self, sections: &[Section], kind: BodyKind, what: &str) -> LayeredBody {
        self.check_lined_up(sections, sections, kind, what)
    }

    /// Built from the sections `given`, which line up as `sections`.
    fn check_lined_up(
        &self,
        given: &[Section],
        sections: &[Section],
        kind: BodyKind,
        what: &str,
    ) -> LayeredBody {
        let what = format!("{} {kind:?} {what}", self.name);
        let built = build(&row(given), &self.options(), kind, Tolerance::default());
        let built = built.unwrap_or_else(|error| panic!("{what}: {error}"));
        // All the sections of a ruled loft have edges, and the ends of a smooth
        // one.
        let last = self.sections.len() - 1;
        let rings = sections.iter().enumerate();
        let rings = rings.filter(|&(k, _)| self.ruled || k == 0 || k == last);
        let rings: Vec<_> = rings.map(|(_, section)| section.clone()).collect();
        check(&built, &rings, kind, &what);
        if kind == BodyKind::Solid {
            check_volume(&built, self.volume, self.slack, &what);
        }
        built
    }
}

/// Between two areas `a` and `b` of the same shape.
fn frustum(a: f64, b: f64, height: f64) -> f64 {
    height / 3.0 * (a + b + (a * b).sqrt())
}

fn case(name: &'static str, sections: Vec<Section>, ruled: bool, volume: f64) -> Case {
    Case {
        name,
        sections,
        ruled,
        volume,
        slack: 4.0 * f64::EPSILON * volume,
    }
}

/// Smooth, or between two sections, where smooth and ruled are the same.
fn smooth_cases() -> Vec<Case> {
    let quarter = |radius: f64| PI * radius * radius / 4.0;
    let leaning = |z: f64| mapped(&square(2.0, 0.0), |q| p(q.x + z, q.y - z, z));
    let slanted = mapped(&square(2.0, 0.0), |q| p(q.x, q.y, 5.0 + q.x - 0.5 * q.y));
    vec![
        case(
            "prism",
            vec![square(4.0, 0.0), square(4.0, 5.0)],
            false,
            80.0,
        ),
        case(
            "frustum",
            vec![square(4.0, 0.0), square(2.0, 3.0)],
            false,
            28.0,
        ),
        case(
            "cone",
            vec![circle(2.0, 0.0), circle(1.0, 3.0)],
            false,
            7.0 * PI,
        ),
        case(
            "two segments",
            vec![half_disc(2.0, 0.0), half_disc(1.0, 3.0)],
            false,
            3.5 * PI,
        ),
        case(
            "three segments",
            vec![quarter_disc(1.0, 0.0), quarter_disc(3.0, 2.0)],
            false,
            frustum(quarter(1.0), quarter(3.0), 2.0),
        ),
        // The sides of the cross-section are 2 + 2 v and 2 - v.
        case(
            "square to rectangle",
            vec![square(2.0, 0.0), rectangle(4.0, 1.0, 3.0)],
            false,
            13.0,
        ),
        // Straight up from an area of 4, to a plane that is 5 up in the middle.
        case("slanted end", vec![square(2.0, 0.0), slanted], false, 20.0),
        // The square is mapped by (1 - v) + v R, whose determinant is
        // (1 - v)^2 + 2 v (1 - v) cos + v^2.
        case(
            "twist",
            vec![square(2.0, 0.0), turned(&square(2.0, 3.0), PI / 8.0)],
            false,
            4.0 * (2.0 + (PI / 8.0).cos()),
        ),
        // The radius is 2 - 4 v + 4 v^2 and the height 6 v.
        case(
            "waist",
            vec![circle(2.0, 0.0), circle(1.0, 3.0), circle(2.0, 6.0)],
            false,
            56.0 * PI / 5.0,
        ),
        case(
            "cone of three circles",
            vec![circle(3.0, 0.0), circle(2.0, 1.0), circle(1.0, 2.0)],
            false,
            26.0 * PI / 3.0,
        ),
        case(
            "leaning prism of four squares",
            [0.0, 1.0, 2.0, 3.0].map(leaning).to_vec(),
            false,
            12.0,
        ),
    ]
}

/// Of three and more sections, with a crease at each inner one.
fn ruled_cases() -> Vec<Case> {
    vec![
        case(
            "ruled squares",
            vec![square(2.0, 0.0), square(4.0, 3.0), square(2.0, 6.0)],
            true,
            56.0,
        ),
        case(
            "ruled circles",
            vec![circle(2.0, 0.0), circle(1.0, 3.0), circle(2.0, 6.0)],
            true,
            14.0 * PI,
        ),
        case(
            "four ruled half discs",
            vec![
                half_disc(1.0, 0.0),
                half_disc(2.0, 1.0),
                half_disc(2.0, 3.0),
                half_disc(1.0, 4.0),
            ],
            true,
            PI / 2.0 * (7.0 / 3.0 + 8.0 + 7.0 / 3.0),
        ),
    ]
}

fn cases() -> impl Iterator<Item = Case> {
    smooth_cases().into_iter().chain(ruled_cases())
}

/// Where each segment starts.
fn corners(section: &Section) -> Vec<Point3> {
    let start = |curve: &NurbsCurve| curve.control_points()[0];
    section.iter().map(start).collect()
}

fn free_edges(body: &Body) -> usize {
    let halfedges = body.halfedges().iter();
    let free = halfedges.filter(|(_, halfedge)| halfedge.parent_loop().is_none());
    free.count()
}

/// Everything that a solid and a sheet share: the counts, what each entity was
/// made from and where it is, and the checks of `topology`. `rings` are the
/// sections that have edges, lined up.
pub fn check(built: &LayeredBody, rings: &[Section], kind: BodyKind, what: &str) {
    let body = built.body();
    let (n, m) = (rings[0].len(), rings.len() - 1);
    let caps = if kind == BodyKind::Solid { 2 } else { 0 };
    let faces = n * m + caps;
    assert_eq!(body.kind(), kind);
    let expected = [n * (m + 1), n * (2 * m + 1), faces, faces, 1];
    assert_eq!(counts(body), expected, "{what}");
    assert_eq!(free_edges(body), if caps == 0 { 2 * n } else { 0 });
    let inventory = Inventory::of(body);
    built.report().check(&[], &inventory, n).unwrap();
    body.validate(Tolerance::default()).unwrap();
    body.validate_geometry(Tolerance::default()).unwrap();

    let ring_edge = |ring, i| edge_id(built, LayeredRole::RingEdge { ring }, i % n);
    let upright = |layer, i| edge_id(built, LayeredRole::Upright { layer }, i % n);
    let runs = |edge: StableId, from: Point3, to: Point3| {
        let [start, end] = ends(get(body.edges(), edge).curve());
        assert_at(start, from, what);
        assert_at(end, to, what);
    };
    let rings: Vec<_> = rings.iter().map(corners).collect();
    for (ring, corners) in rings.iter().enumerate() {
        for i in 0..n {
            let role = LayeredRole::RingVertex { ring };
            let vertex = made(built, Kind::Vertex, role, Some(i)).id;
            assert_at(get(body.vertices(), vertex).position(), corners[i], what);
            runs(ring_edge(ring, i), corners[i], corners[(i + 1) % n]);
        }
    }
    for layer in 0..m {
        for i in 0..n {
            runs(upright(layer, i), rings[layer][i], rings[layer + 1][i]);
            let side = face(built, LayeredRole::Side { layer }, Some(i));
            let round = [
                ring_edge(layer, i),
                upright(layer, i + 1),
                ring_edge(layer + 1, i),
                upright(layer, i),
            ];
            assert_eq!(edges_round(body, side), round.into(), "{what}");
            let surface = body.faces().get(side).unwrap().surface();
            assert!(surface.as_any().is::<NurbsSurface>());
        }
    }
    if kind == BodyKind::Solid {
        for (role, ring) in [(LayeredRole::StartCap, 0), (LayeredRole::EndCap, m)] {
            let round = (0..n).map(|i| ring_edge(ring, i)).collect();
            assert_eq!(edges_round(body, face(built, role, None)), round, "{what}");
        }
    }
}

/// The volume within the error that it comes with. It is negative for a solid
/// whose normals point in.
fn check_volume(built: &LayeredBody, expected: f64, slack: f64, what: &str) {
    let volume = built.body().volume(&MeasureOptions::default()).unwrap();
    assert!(
        (volume.value() - expected).abs() <= volume.error() + slack,
        "{what}: {volume:?} {expected}"
    );
}

/// The normals out of the sides, at the middle of each edge of a ring.
fn side_normals(built: &LayeredBody, layers: usize) -> Vec<Vector3> {
    let segments = built.body().vertices().len() / (layers + 1);
    let mut normals = Vec::new();
    for layer in 0..layers {
        for i in 0..segments {
            let side = face(built, LayeredRole::Side { layer }, Some(i));
            for ring in [layer, layer + 1] {
                let edge = edge_id(built, LayeredRole::RingEdge { ring }, i);
                normals.push(normal_at(built.body(), side, edge));
            }
        }
    }
    normals
}

/// Saved and loaded again. The area of a full turn takes the independent measure
/// of [`round_trip`] too long, so a body with one segment is held to its record.
pub fn check_saved(built: &LayeredBody, segments: usize) {
    let (body, tolerance) = (built.body(), Tolerance::default());
    if segments > 1 {
        round_trip(body, tolerance);
        return;
    }
    let record = body.record().unwrap();
    let saved = serde_json::to_string(&record).unwrap();
    let saved: BodyRecord = serde_json::from_str(&saved).unwrap();
    let loaded = Body::from_record(&saved, IdSource::new(), tolerance).unwrap();
    loaded.validate(tolerance).unwrap();
    loaded.validate_geometry(tolerance).unwrap();
    assert_eq!(loaded.record().unwrap(), record);
}

#[test]
fn every_solid_has_the_volume_worked_by_hand() {
    for case in cases() {
        let built = case.check(&case.sections, BodyKind::Solid, "");
        assert_volume(&built, case.volume, case.name);
        check_saved(&built, case.sections[0].len());
    }
}

#[test]
fn every_sheet_is_open_at_both_ends() {
    for case in cases() {
        let built = case.check(&case.sections, BodyKind::Sheet, "");
        check_saved(&built, case.sections[0].len());
    }
}

/// From either end, and with the sections round either way: the normals still
/// point out of the solid, and the front of a sheet is the solid's outside.
#[test]
fn normals_point_out_whichever_way_the_sections_go() {
    for case in cases() {
        let forward = case.sections.clone();
        let back: Vec<_> = forward.iter().rev().cloned().collect();
        let other_way = |sections: &[Section]| sections.iter().map(backwards).collect();
        for sections in [other_way(&forward), other_way(&back), forward, back] {
            let solid = case.check(&sections, BodyKind::Solid, "turned");
            let sheet = case.check(&sections, BodyKind::Sheet, "turned");
            let layers = if case.ruled { sections.len() - 1 } else { 1 };
            let normals = side_normals(&solid, layers);
            assert_eq!(normals, side_normals(&sheet, layers), "{}", case.name);
        }
    }
}

/// Looked at from (0.1, 0.1), which every first section goes round.
#[test]
fn the_front_of_a_sheet_is_its_outside() {
    for case in cases() {
        let other_way = case.sections.iter().map(backwards).collect();
        for sections in [case.sections.clone(), other_way] {
            let built = case.check(&sections, BodyKind::Sheet, "from inside");
            let body = built.body();
            for i in 0..sections[0].len() {
                let edge = edge_id(&built, LayeredRole::RingEdge { ring: 0 }, i);
                let curve = get(body.edges(), edge).curve();
                let out = curve.evaluate(middle(curve)).unwrap() - p(0.1, 0.1, 0.0);
                let side = face(&built, LayeredRole::Side { layer: 0 }, Some(i));
                assert!(normal_at(body, side, edge).dot(out) > 0.0, "{}", case.name);
            }
        }
    }
}

type Key = [u64; 3];

/// The corners of a face in order of size, and the normal out of it. Adding 0
/// makes -0 the same as 0.
fn flat_faces(body: &Body) -> Vec<(Vec<Key>, Vector3)> {
    let faces = body.faces().iter();
    let mut faces: Vec<_> = faces
        .map(|(handle, _)| {
            let edges = edges_round(body, handle);
            let normal = normal_at(body, handle, *edges.first().unwrap());
            let ends = edges
                .iter()
                .flat_map(|&edge| ends(get(body.edges(), edge).curve()));
            let mut corners: Vec<_> = ends
                .map(|q| [q.x, q.y, q.z].map(|c| (c + 0.0).to_bits()))
                .collect();
            corners.sort_unstable();
            corners.dedup();
            (corners, normal)
        })
        .collect();
    faces.sort_by(|a, b| a.0.cmp(&b.0));
    faces
}

#[test]
fn equal_squares_make_the_test_box() {
    let expected = block([4.0, 4.0, 5.0], &world(), Tolerance::default()).unwrap();
    let foot = |z: f64| mapped(&square(4.0, z), |q| p(q.x + 2.0, q.y + 2.0, q.z));
    for heights in [vec![0.0, 5.0], vec![5.0, 0.0], vec![0.0, 1.25, 2.5, 5.0]] {
        let sections: Vec<_> = heights.iter().map(|&z| foot(z)).collect();
        let sections = row(&sections);
        let options = LoftBodyOptions::default();
        let built = build(&sections, &options, BodyKind::Solid, Tolerance::default()).unwrap();
        assert_eq!(counts(built.body()), counts(&expected.body));
        let (ours, theirs) = (flat_faces(built.body()), flat_faces(&expected.body));
        for (ours, theirs) in ours.iter().zip(&theirs) {
            assert_eq!(ours.0, theirs.0);
            assert!((ours.1 - theirs.1).length() < 1e-12, "{ours:?} {theirs:?}");
        }
        let area = measure::area(built.body()).unwrap();
        assert_close(area, expected.facts.area, "area");
        assert_volume(&built, expected.facts.volume, "volume");
    }
}

#[test]
fn three_circles_make_one_side_with_a_seam() {
    let sections = row(&[circle(2.0, 0.0), circle(1.0, 3.0), circle(2.0, 6.0)]);
    for kind in KINDS {
        let options = LoftBodyOptions::default();
        let built = build(&sections, &options, kind, Tolerance::default()).unwrap();
        let body = built.body();
        let faces = body.faces().iter();
        let splines = faces.filter(|(_, face)| face.surface().as_any().is::<NurbsSurface>());
        assert_eq!(splines.count(), 1);
        let seam = edge_id(&built, LayeredRole::Upright { layer: 0 }, 0);
        let side = face(&built, LayeredRole::Side { layer: 0 }, Some(0));
        let halfedges = body.halfedges().iter().map(|(_, halfedge)| halfedge);
        let on_seam = halfedges
            .filter(|h| body.edges().id(h.edge()) == Ok(seam))
            .filter(|h| {
                let bound = body.loops().get(h.parent_loop().unwrap());
                bound.unwrap().face() == side
            });
        assert_eq!(on_seam.count(), 2);
        // The seam passes through the middle circle's start.
        let seam = get(body.edges(), seam).curve();
        assert_at(
            seam.evaluate(middle(seam)).unwrap(),
            p(1.0, 0.0, 3.0),
            "seam",
        );
    }
}

/// The same three sections have a crease at the middle one when ruled, and none
/// when smooth. Degree 1 is the other way to ask for it.
#[test]
fn a_ruled_loft_has_a_layer_for_each_pair_of_sections() {
    let [a, b, c] = [square(2.0, 0.0), square(4.0, 3.0), square(2.0, 6.0)];
    let sections = [a.clone(), b, c.clone()];
    let smooth = LoftBodyOptions::default();
    let ruled = LoftBodyOptions::ruled();
    let by_degree = LoftBodyOptions::default().with_fit(LoftOptions::default().with_degree(1));
    assert_eq!(ruled, by_degree);
    for kind in KINDS {
        let build = |options| build(&row(&sections), options, kind, Tolerance::default()).unwrap();
        check(&build(&smooth), &[a.clone(), c.clone()], kind, "smooth");
        check(&build(&ruled), &sections, kind, "ruled");
    }
}

/// Half way by count and not by distance, the side of the cross-section is
/// 2 + 8 v - 8 v^2 and the height 3 v + 2 v^2.
#[test]
fn the_sections_can_be_spaced_another_way() {
    let sections = [square(2.0, 0.0), square(4.0, 2.0), square(2.0, 5.0)];
    let ends = [sections[0].clone(), sections[2].clone()];
    let evenly = LoftOptions::default().with_parameterization(Parameterization::UNIFORM);
    let evenly = LoftBodyOptions::default().with_fit(evenly);
    let build = |options| {
        let solid = BodyKind::Solid;
        build(&row(&sections), &options, solid, Tolerance::default()).unwrap()
    };
    let even = build(evenly);
    check(&even, &ends, BodyKind::Solid, "evenly");
    check_volume(&even, 172.0 / 3.0, 1e-13, "evenly");
    let by_distance = build(LoftBodyOptions::default());
    let volume = by_distance.body().volume(&MeasureOptions::default());
    assert!((volume.unwrap().value() - 172.0 / 3.0).abs() > 0.1);
}

/// Edge `i` of the body belongs to segment `i` of the first section, whatever
/// order the others are in.
#[test]
fn later_sections_are_lined_up_with_the_first() {
    let sections = [square(4.0, 0.0), square(3.0, 2.0), square(2.0, 5.0)];
    let mut shifted = sections.clone();
    shifted[1].rotate_left(3);
    shifted[2] = backwards(&shifted[2]);
    shifted[2].rotate_left(1);
    for (options, rings) in [
        (LoftBodyOptions::default(), vec![0, 2]),
        (LoftBodyOptions::ruled(), vec![0, 1, 2]),
    ] {
        let layers = rings.len() - 1;
        let rings: Vec<_> = rings.into_iter().map(|k| sections[k].clone()).collect();
        for kind in KINDS {
            let build = |sections: &[Section]| {
                build(&row(sections), &options, kind, Tolerance::default()).unwrap()
            };
            let (given, plain) = (build(&shifted), build(&sections));
            check(&given, &rings, kind, "shifted");
            assert_eq!(side_normals(&given, layers), side_normals(&plain, layers));
        }
    }
}

/// Their arcs meet at the same places, so the start of one is a joint of the
/// next.
#[test]
fn circles_that_start_whole_quarters_apart() {
    for case in cases().filter(|case| case.sections[0].len() == 1) {
        let slack = 1e-14 * case.volume;
        let case = Case { slack, ..case };
        for quarters in 1..4 {
            let turn = f64::from(quarters) * PI / 2.0;
            let given = case.sections.iter().enumerate();
            let given = given.map(|(k, section)| turned(section, k as f64 * turn));
            let given: Vec<_> = given.collect();
            for kind in KINDS {
                let what = format!("{quarters} quarters apart");
                case.check_lined_up(&given, &case.sections, kind, &what);
            }
        }
    }
}

/// Turned by a quarter as given, the columns run from corner to corner. Lined up,
/// the square meets itself.
#[test]
fn sections_can_be_taken_as_they_are_given() {
    let mut far = square(2.0, 3.0);
    far.rotate_left(1);
    let sections = [square(2.0, 0.0), far];
    let lined_up = LoftBodyOptions::default();
    let as_given = LineUpOptions::default().with_as_given(true);
    let as_given = LoftBodyOptions::default().with_line_up(as_given);
    let build = |options| {
        build(
            &row(&sections),
            &options,
            BodyKind::Solid,
            Tolerance::default(),
        )
        .unwrap()
    };
    check_volume(&build(lined_up), 12.0, 1e-14, "lined up");
    let twisted = build(as_given);
    check(&twisted, &sections, BodyKind::Solid, "as given");
    check_volume(&twisted, 8.0, 1e-14, "as given");
}

/// Sections with different numbers of segments are cut at matching points first.
/// The body between the circle and the square has no simple closed form, so its
/// volume is held against the independent measure.
#[test]
fn a_circle_cut_into_four_lofts_to_a_square() {
    let round = turned(&circle(2.0, 0.0), -0.75 * PI);
    let sections = [round, square(2.0, 3.0)];
    let circle = &sections[0][0];
    let quarters = [0.0, 0.25, 0.5, 0.75].map(|part| {
        let domain = circle.domain();
        let at = domain.start() + part * (domain.end() - domain.start());
        MatchPoint::new(0, at)
    });
    let joints = [0, 1, 2, 3].map(|k| MatchPoint::new(k, sections[1][k].domain().start()));
    let points = [quarters, joints].map(|points| MatchPoints::new(points.to_vec()));
    let cut = split_sections_at(&sections, &points, Tolerance::default()).unwrap();
    for kind in KINDS {
        let options = LoftBodyOptions::default();
        let built = build(&row(&cut), &options, kind, Tolerance::default()).unwrap();
        check(&built, &cut, kind, "circle to square");
        if kind == BodyKind::Solid {
            let volume = built.body().volume(&MeasureOptions::default()).unwrap();
            assert_volume(&built, volume.value(), "circle to square");
            // Between the frustums of the inner and the outer square.
            assert!(frustum(8.0, 4.0, 3.0) < volume.value());
            assert!(volume.value() < frustum(16.0, 4.0, 3.0));
        }
    }
}

/// Between two polygons in level planes the area of the cross-section is of degree
/// 2 in the height, so Simpson's rule gives the volume.
#[test]
fn ruled_polygons_have_the_volume_of_a_prismatoid() {
    let mut rng = Rng::new(428);
    for round in 0..60 {
        let (corners, count) = (3 + rng.below(5) as usize, 2 + rng.below(3) as usize);
        let (mut outlines, mut heights): (Vec<Vec<Point3>>, Vec<f64>) = (Vec::new(), vec![0.0]);
        for k in 0..count {
            let (x, y) = (rng.unit() * 3.0, rng.unit() * 3.0);
            let corner = |i: usize| {
                let turn = TAU * (i as f64 + 0.4 * rng.unit()) / corners as f64;
                let radius = 1.0 + 2.0 * rng.unit();
                p(x + radius * turn.cos(), y + radius * turn.sin(), heights[k])
            };
            outlines.push((0..corners).map(corner).collect());
            heights.push(heights[k] + 0.5 + rng.unit() * 4.0);
        }
        let area = |outline: &[Point3]| {
            let next = outline.iter().cycle().skip(1);
            let pairs = outline.iter().zip(next);
            pairs.map(|(a, b)| a.x * b.y - b.x * a.y).sum::<f64>() / 2.0
        };
        let layers = outlines.windows(2).zip(heights.windows(2));
        let layers = layers.map(|(pair, heights)| {
            let between = pair[0].iter().zip(&pair[1]);
            let middle: Vec<_> = between.map(|(&a, &b)| a + (b - a) * 0.5).collect();
            let areas = area(&pair[0]) + 4.0 * area(&middle) + area(&pair[1]);
            (heights[1] - heights[0]) / 6.0 * areas
        });
        let volume = layers.sum();
        let sections = outlines.iter().map(|outline| polygon(outline)).collect();
        let slack = 1e-13 * volume;
        let case = Case {
            slack,
            ..case("random polygons", sections, true, volume)
        };
        for kind in KINDS {
            case.check(&case.sections, kind, &format!("round {round}"));
        }
    }
}

fn placed_cases(mut places: Placements, slack: f64, what: &str) {
    for _ in 0..3 {
        let to = RigidTransform::new(places.general());
        for case in cases() {
            let case = Case { slack, ..case };
            let placed = |section: &Section| mapped(section, |q| to.apply_point(q).unwrap());
            let sections: Vec<_> = case.sections.iter().map(placed).collect();
            for kind in KINDS {
                case.check(&sections, kind, &format!("{what} {to:?}"));
            }
        }
    }
}

/// Up to 90 mm from the origin.
#[test]
fn lofts_turned_any_way() {
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    placed_cases(Placements::new(28, 10.0, fine).unwrap(), 1e-10, "turned");
}

/// Up to 1 km from the origin, where a coordinate is good to about 1e-10 mm. The
/// area of a cap with an outline of 25 mm is then good to 25 times that in mm², and
/// its share of the volume is a third of its distance from the origin times that.
#[test]
fn lofts_far_from_the_origin() {
    let places = Placements::new(29, 100.0, Tolerance::default()).unwrap();
    placed_cases(places, 1e-3, "far");
}
