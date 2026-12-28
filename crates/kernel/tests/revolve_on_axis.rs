//! Revolved solids of a profile with edges on the axis (P4-24). On a part turn
//! the two caps share those edges, and on a full turn nothing is left of them.

use crate::extrude::{
    assert_at, assert_close, assert_same, assert_volume, counts, cylinders, edges_round, ends, get,
    middle, normal_at, placed, profile,
};
use crate::revolve::{ANGLES, Axis, Section, starting_at, upright};
use construct::Profile;
use geometry::{Circle, Curve, Cylinder, Frame, Plane, Point3, RigidTransform, Vector3};
use numeric::Tolerance;
use rcad_kernel::{Entry, Inventory, Kind, LayeredBody, LayeredRole};
use std::collections::BTreeSet;
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use test_bodies::placements::{Placements, Rng};
use test_bodies::{cylinder, measure};
use topology::{BodyKind, Face, HalfEdge, Handle, MeasureOptions, StableId};

/// Edge 3 is on the axis.
pub fn rod() -> Section {
    Section {
        name: "rod",
        corners: vec![[0.0, 0.0], [3.0, 0.0], [3.0, 2.0], [0.0, 2.0]],
        moment: 6.0 * 1.5,
    }
}

/// A foot 1 high out to 3, and a shaft of radius 1 on it.
fn shaft() -> Section {
    Section {
        name: "shaft",
        corners: vec![
            [0.0, 0.0],
            [3.0, 0.0],
            [3.0, 1.0],
            [1.0, 1.0],
            [1.0, 4.0],
            [0.0, 4.0],
        ],
        moment: 3.0 * 1.5 + 3.0 * 0.5,
    }
}

/// A hole of radius 1 from the top, 2 deep in a rod 3 high.
fn blind_bore() -> Section {
    Section {
        name: "blind bore",
        corners: vec![
            [0.0, 0.0],
            [3.0, 0.0],
            [3.0, 3.0],
            [1.0, 3.0],
            [1.0, 1.0],
            [0.0, 1.0],
        ],
        moment: 9.0 * 1.5 - 2.0 * 0.5,
    }
}

/// A rod 3 high with a groove 1 deep round its middle.
fn grooved_rod() -> Section {
    Section {
        name: "grooved rod",
        corners: vec![
            [0.0, 0.0],
            [3.0, 0.0],
            [3.0, 1.0],
            [2.0, 1.0],
            [2.0, 2.0],
            [3.0, 2.0],
            [3.0, 3.0],
            [0.0, 3.0],
        ],
        moment: 9.0 * 1.5 - 2.5,
    }
}

/// The rod with a corner more in its base, its wall and its edge on the axis.
fn split_rod() -> Section {
    Section {
        name: "split rod",
        corners: vec![
            [0.0, 0.5],
            [0.0, 0.0],
            [1.0, 0.0],
            [3.0, 0.0],
            [3.0, 0.5],
            [3.0, 2.0],
            [0.0, 2.0],
        ],
        ..rod()
    }
}

/// A wall with an arm to the axis at each end, so with two edges on the axis
/// that do not meet: 7 and 3.
pub fn two_arms() -> Section {
    Section {
        name: "two arms",
        corners: vec![
            [0.0, 0.0],
            [3.0, 0.0],
            [3.0, 3.0],
            [0.0, 3.0],
            [0.0, 2.0],
            [1.0, 2.0],
            [1.0, 1.0],
            [0.0, 1.0],
        ],
        moment: 9.0 * 1.5 - 0.5,
    }
}

/// With one edge on the axis, or more in a row.
pub fn sections() -> Vec<Section> {
    vec![rod(), shaft(), blind_bore(), grooved_rod(), split_rod()]
}

/// An edge of a profile, as a test sees it.
struct Side {
    start: Point3,
    end: Point3,
    /// Whether each end is on the axis.
    on_axis: [bool; 2],
    /// Along the axis, and not across it.
    along: bool,
    /// Out of the profile, in its plane.
    out: Vector3,
}

impl Side {
    /// Whether the edge as a whole is on the axis.
    fn still(&self) -> bool {
        self.on_axis == [true, true]
    }
}

fn sides_of(axis: &Axis, profile: &Profile) -> Vec<Side> {
    let near = |p: Point3| (p - axis.origin).cross(axis.direction).length() < 1e-5;
    let edges = profile.outer().edges().iter();
    let sides = edges.map(|edge| {
        let [start, end] = ends(edge.curve());
        let way = (end - start).normalized().unwrap();
        Side {
            start,
            end,
            on_axis: [near(start), near(end)],
            along: way.dot(axis.direction).abs() > 0.5,
            // The outer loop goes anticlockwise about the profile's normal.
            out: way.cross(profile.frame().z_axis()),
        }
    });
    sides.collect()
}

/// The entity made for `role` and entry `index` of the request, if there is one.
pub fn named(
    built: &LayeredBody,
    kind: Kind,
    role: LayeredRole,
    index: Option<usize>,
) -> Option<StableId> {
    let expected = Entry::Made {
        role,
        from: BTreeSet::new(),
        request: index.into_iter().collect(),
    };
    let entries = built.report().entries();
    let mut found = entries.filter(|(entity, entry)| entity.kind == kind && **entry == expected);
    let first = found.next().map(|(entity, _)| entity.id);
    assert!(found.next().is_none(), "{kind:?} {role:?} {index:?}");
    first
}

pub fn face_named(built: &LayeredBody, role: LayeredRole, index: Option<usize>) -> Handle<Face> {
    let id = named(built, Kind::Face, role, index).unwrap();
    built.body().faces().handle(id).unwrap()
}

pub fn check_valid(built: &LayeredBody, edges: usize) {
    check_valid_with(built, edges, 0);
}

/// [`check_valid`] for a solid with as many markers as `poles`.
pub fn check_valid_with(built: &LayeredBody, edges: usize, poles: usize) {
    let body = built.body();
    assert_eq!(body.kind(), BodyKind::Solid);
    body.validate(Tolerance::default()).unwrap();
    body.validate_geometry(Tolerance::default()).unwrap();
    let inventory = Inventory::of(body);
    built.report().check(&[], &inventory, edges).unwrap();
    let marked = body.halfedges().iter();
    let marked = marked.filter(|(_, h)| h.collapsed_side().is_some());
    assert_eq!(marked.count(), poles);
}

/// The surface that side `i` is on.
fn check_kind(built: &LayeredBody, face: Handle<Face>, side: &Side) {
    let surface = built.body().faces().get(face).unwrap().surface().as_any();
    assert_eq!(surface.is::<Cylinder>(), side.along);
    assert_eq!(surface.is::<Plane>(), !side.along);
}

fn check_ends(built: &LayeredBody, edge: StableId, expected: [Point3; 2], what: &str) {
    let found = ends(get(built.body().edges(), edge).curve());
    for (a, b) in found.into_iter().zip(expected) {
        assert_at(a, b, what);
    }
}

const START: LayeredRole = LayeredRole::RingEdge { ring: 0 };
const END: LayeredRole = LayeredRole::RingEdge { ring: 1 };
const ROUND: LayeredRole = LayeredRole::Upright { layer: 0 };
const SIDE: LayeredRole = LayeredRole::Side { layer: 0 };

/// A part turn, against the profile's own points turned by Rodrigues' formula.
/// What is on the axis is there once, under the names of the start.
fn check_part(axis: &Axis, profile: &Profile, angle: f64, what: &str) -> LayeredBody {
    let built = axis.solid(profile, angle);
    let body = built.body();
    let sides = sides_of(axis, profile);
    let n = sides.len();
    let still = sides.iter().filter(|side| side.still()).count();
    let on_axis = sides.iter().filter(|side| side.on_axis[0]).count();
    let faces = n - still + 2;
    let expected = [2 * n - on_axis, 3 * n - still - on_axis, faces, faces, 1];
    assert_eq!(counts(body), expected, "{what}");
    check_valid(&built, n);

    let edge = |role, i: usize| named(&built, Kind::Edge, role, Some(i % n));
    let mut round_end = BTreeSet::new();
    for (i, side) in sides.iter().enumerate() {
        let [start, end] = [side.start, side.end].map(|p| axis.turn(p, angle));
        let position = |ring| {
            let role = LayeredRole::RingVertex { ring };
            let id = named(&built, Kind::Vertex, role, Some(i))?;
            Some(get(body.vertices(), id).position())
        };
        assert_at(position(0).unwrap(), side.start, what);
        assert_eq!(position(1).is_none(), side.on_axis[0], "{what}");
        if let Some(position) = position(1) {
            assert_at(position, start, what);
        }

        let near = edge(START, i).unwrap();
        check_ends(&built, near, [side.start, side.end], what);
        let up = edge(ROUND, i);
        assert_eq!(up.is_none(), side.on_axis[0], "{what}");
        if let Some(up) = up {
            check_ends(&built, up, [side.start, start], what);
        }
        let far = edge(END, i);
        assert_eq!(far.is_none(), side.still(), "{what}");
        round_end.insert(far.unwrap_or(near));
        let Some(far) = far else {
            assert_eq!(named(&built, Kind::Face, SIDE, Some(i)), None);
            continue;
        };
        check_ends(&built, far, [start, end], what);

        let face = face_named(&built, SIDE, Some(i));
        check_kind(&built, face, side);
        let round = [near, far].into_iter().chain(up).chain(edge(ROUND, i + 1));
        assert_eq!(edges_round(body, face), round.collect(), "{what}");
        for (edge, out) in [(near, side.out), (far, axis.turned(side.out, angle))] {
            let normal = normal_at(body, face, edge);
            assert!((normal - out).length() < 1e-9, "{what} {i}");
        }
    }

    let forward = axis.direction.cross(axis.out);
    let start = face_named(&built, LayeredRole::StartCap, None);
    let round_start = (0..n).map(|i| edge(START, i).unwrap()).collect();
    assert_eq!(edges_round(body, start), round_start);
    let end = face_named(&built, LayeredRole::EndCap, None);
    assert_eq!(edges_round(body, end), round_end);
    let caps = [
        (start, round_start, forward * -1.0),
        (end, round_end, axis.turned(forward, angle)),
    ];
    for (cap, round, out) in caps {
        for edge in round {
            assert!((normal_at(body, cap, edge) - out).length() < 1e-9, "{what}");
        }
    }
    built
}

/// Worked by hand: the rod's section turned from +x to -z.
#[test]
fn a_rectangle_on_the_axis_turned_a_quarter() {
    let axis = upright();
    let profile = axis.profile(&rod().corners);
    let built = check_part(&axis, &profile, FRAC_PI_2, "quarter rod");
    // 4 corners and 2 more where the outer ones end up; 4 edges, 3 more at the
    // end and 2 arcs; 2 caps and 3 sides.
    assert_eq!(counts(built.body()), [6, 9, 5, 5, 1]);
    let sides = |i| {
        let face = face_named(&built, SIDE, Some(i));
        edges_round(built.body(), face).len()
    };
    // Two sectors and the wall.
    assert_eq!([sides(0), sides(1), sides(2)], [3, 4, 3]);

    // A quarter of the rod of radius 3.
    assert_volume(&built, 18.0 * PI / 4.0, "volume");
    // Two caps of 6, two quarter discs and a quarter of the wall 2 high.
    let area = 12.0 + 2.0 * (9.0 * PI / 4.0) + 2.0 * 3.0 * FRAC_PI_2;
    assert_close(measure::area(built.body()).unwrap(), area, "area");
}

/// The volume is checked by the test bodies' own measure and by the kernel's.
#[test]
fn every_section_on_the_axis_by_every_angle() {
    for section in sections().into_iter().chain([two_arms()]) {
        for axis in [upright(), upright().reversed()] {
            let mut backwards = section.corners.clone();
            backwards.reverse();
            for corners in [&section.corners, &backwards] {
                let profile = axis.profile(corners);
                for angle in ANGLES {
                    let what = format!("{} {axis:?} {angle}", section.name);
                    let built = check_part(&axis, &profile, angle, &what);
                    let volume = built.body().volume(&MeasureOptions::default()).unwrap();
                    assert_close(volume.value(), angle * section.moment, &what);
                }
                let built = axis.solid(&profile, 4.0);
                assert_volume(&built, 4.0 * section.moment, section.name);
            }
        }
    }
}

/// Every section, placed, with its lines starting at any parameter and every
/// other one turned about the reversed axis.
pub fn each_placed(
    mut places: Placements,
    sections: &[Section],
    check: impl Fn(&Axis, &Profile, &Section, &str),
) {
    let mut random = Rng::new(24);
    for turn in 0..6 {
        let to = RigidTransform::new(places.general());
        let axis = if turn % 2 == 0 {
            upright()
        } else {
            upright().reversed()
        };
        for section in sections {
            let outline = axis.outline(&section.corners).into_iter();
            let outline = outline.map(|curve| {
                let curve = placed(&curve, &to);
                starting_at(&curve, 20.0 * random.unit() - 10.0)
            });
            let profile = profile(outline.collect());
            let what = format!("{} at {to:?}", section.name);
            check(&axis.moved(&to), &profile, section, &what);
        }
    }
}

/// Up to 90 mm from the origin, and then up to 1 km, where a coordinate is good
/// to about 1e-10 mm.
#[test]
fn sections_on_the_axis_turned_any_way() {
    let mut all = sections();
    all.push(two_arms());
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    let near = Placements::new(24, 10.0, fine).unwrap();
    each_placed(near, &all, |axis, profile, section, what| {
        for angle in [0.5, 3.0, 5.5] {
            let built = check_part(axis, profile, angle, what);
            let volume = built.body().volume(&MeasureOptions::default()).unwrap();
            assert_close(volume.value(), angle * section.moment, what);
        }
    });
    let far = Placements::new(27, 100.0, Tolerance::default()).unwrap();
    each_placed(far, &all, |axis, profile, _, what| {
        for angle in [0.5, 5.5] {
            check_part(axis, profile, angle, what);
        }
    });
}

/// A full turn. The edges on the axis are gone, and what is left has the names
/// that a part turn gives it at the start.
pub fn check_full(axis: &Axis, profile: &Profile, what: &str) -> LayeredBody {
    let built = axis.solid(profile, TAU);
    let body = built.body();
    let sides = sides_of(axis, profile);
    let n = sides.len();
    let faces = sides.iter().filter(|side| !side.still()).count();
    let circles = sides.iter().filter(|side| !side.on_axis[0]).count();
    let walls = sides.iter().filter(|side| side.along && !side.still());
    let rings = sides
        .iter()
        .filter(|side| !side.along && side.on_axis == [false; 2]);
    let expected = [
        circles,
        circles + walls.count(),
        faces,
        faces + rings.count(),
        1,
    ];
    assert_eq!(counts(body), expected, "{what}");
    check_valid(&built, n);

    let edge = |role, i: usize| named(&built, Kind::Edge, role, Some(i % n));
    for (i, side) in sides.iter().enumerate() {
        let vertex = LayeredRole::RingVertex { ring: 0 };
        let vertex = named(&built, Kind::Vertex, vertex, Some(i));
        let circle = edge(ROUND, i);
        assert_eq!(vertex.is_none(), side.on_axis[0], "{what}");
        assert_eq!(circle.is_none(), side.on_axis[0], "{what}");
        if let (Some(vertex), Some(circle)) = (vertex, circle) {
            assert_at(get(body.vertices(), vertex).position(), side.start, what);
            let circle: &Circle = get(body.edges(), circle)
                .curve()
                .as_any()
                .downcast_ref()
                .unwrap();
            for angle in [0.0, 1.0, PI, 5.0, TAU] {
                let expected = axis.turn(side.start, angle);
                assert_at(circle.evaluate(angle).unwrap(), expected, what);
            }
        }
        let seam = edge(START, i);
        assert_eq!(seam.is_some(), side.along && !side.still(), "{what}");
        if let Some(seam) = seam {
            check_ends(&built, seam, [side.start, side.end], what);
        }
        if side.still() {
            assert_eq!(named(&built, Kind::Face, SIDE, Some(i)), None);
            continue;
        }

        let face = face_named(&built, SIDE, Some(i));
        check_kind(&built, face, side);
        let circles: Vec<_> = circle.into_iter().chain(edge(ROUND, i + 1)).collect();
        let round = circles.iter().copied().chain(seam);
        assert_eq!(edges_round(body, face), round.collect(), "{what}");
        for circle in circles {
            let half_way = middle(get(body.edges(), circle).curve());
            let normal = normal_at(body, face, circle);
            let out = axis.turned(side.out, half_way);
            assert!((normal - out).length() < 1e-9, "{what} {i}");
        }
        // The hole of a flat ring is the smaller circle.
        let face = body.faces().get(face).unwrap();
        for &hole in face.inner_loops() {
            let on_hole = |h: &&HalfEdge| h.parent_loop() == Some(hole);
            let mut halfedges = body.halfedges().iter().map(|(_, h)| h);
            let origin = halfedges.find(on_hole).unwrap().origin();
            let radius = |p: Point3| (p - axis.origin).cross(axis.direction).length();
            let hole = radius(body.vertices().get(origin).unwrap().position());
            let smaller = radius(side.start).min(radius(side.end));
            assert_close(hole, smaller, what);
        }
    }
    built
}

/// A rectangle on the axis is the cylinder of the test bodies, stood on the same
/// axis: the same corners, surfaces and counts, and the same seam.
#[test]
fn a_rectangle_on_the_axis_makes_the_test_cylinder() {
    let axis = upright();
    let tolerance = Tolerance::default();
    let placement = Frame::new(axis.origin, axis.direction, axis.out, tolerance).unwrap();
    let expected = cylinder(3.0, 2.0, &placement, tolerance).unwrap();
    let built = check_full(&axis, &axis.profile(&rod().corners), "cylinder");
    assert_eq!(counts(built.body()), [2, 3, 3, 3, 1]);
    assert_same(built.body(), &expected);
    assert_eq!(cylinders(built.body()), cylinders(&expected.body));
    assert_eq!(cylinders(built.body()).len(), 1);
}

/// Worked by hand: a bore has a flat ring round it and a disc at its bottom.
#[test]
fn a_blind_bore_turned_all_the_way() {
    let axis = upright();
    let built = check_full(&axis, &axis.profile(&blind_bore().corners), "blind bore");
    // Circles at 4 corners and the seams of 2 walls; the base, the wall, the
    // ring, which has 2 loops, the bore and its bottom.
    assert_eq!(counts(built.body()), [4, 6, 5, 6, 1]);
    // A rod of radius 3 and height 3, less the bore of radius 1 and depth 2.
    assert_volume(&built, 27.0 * PI - 2.0 * PI, "volume");
    // The base, which the ring and the bottom of the bore add up to as well, the
    // wall 3 high and that of the bore.
    let area = 2.0 * 9.0 * PI + 6.0 * PI * 3.0 + 2.0 * PI * 2.0;
    assert_close(measure::area(built.body()).unwrap(), area, "area");
}

#[test]
fn every_section_on_the_axis_all_the_way() {
    for section in sections() {
        for axis in [upright(), upright().reversed()] {
            let mut backwards = section.corners.clone();
            backwards.reverse();
            for corners in [&section.corners, &backwards] {
                let what = format!("{} {axis:?}", section.name);
                let built = check_full(&axis, &axis.profile(corners), &what);
                assert_volume(&built, TAU * section.moment, &what);
                let volume = built.body().volume(&MeasureOptions::default()).unwrap();
                assert_close(volume.value(), TAU * section.moment, &what);
            }
        }
    }
}

#[test]
fn full_turns_on_the_axis_placed_any_way() {
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    let near = Placements::new(24, 10.0, fine).unwrap();
    each_placed(near, &sections(), |axis, profile, section, what| {
        let built = check_full(axis, profile, what);
        let volume = built.body().volume(&MeasureOptions::default()).unwrap();
        assert_close(volume.value(), TAU * section.moment, what);
    });
    let far = Placements::new(27, 100.0, Tolerance::default()).unwrap();
    each_placed(far, &sections(), |axis, profile, _, what| {
        check_full(axis, profile, what);
    });
}
