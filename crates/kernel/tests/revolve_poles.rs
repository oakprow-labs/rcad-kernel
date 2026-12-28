//! Full turns of a profile with spline sides that reach the axis (P4-26): the sphere
//! and the dome of docs/plan.md, and others with one pole or two. Volumes are by hand
//! and by Pappus's theorem, and areas by an integral along the profile.

use crate::extrude::{
    arc, assert_at, assert_close, at, counts, edges_round, ends, get, line, middle, normal_at,
    placed, profile,
};
use crate::extrude_holes::genus;
use crate::revolve::{Axis, upright};
use crate::revolve_on_axis::{check_valid_with, face_named, named};
use crate::revolve_ring::{assert_area, assert_volume_and_error, swept_area};
use crate::round_trip::round_trip_unmeasured;
use construct::{Profile, ProfileCurve, ProfileEdge};
use geometry::{Circle, Cylinder, Plane, Point3, RigidTransform, Vector3};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, NurbsSurface};
use rcad_kernel::{Kind, LayeredBody, LayeredRole};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use test_bodies::measure;
use test_bodies::placements::Placements;
use topology::{Body, Face, MeasureOptions};

const SIDE: LayeredRole = LayeredRole::Side { layer: 0 };
const SEAM: LayeredRole = LayeredRole::RingEdge { ring: 0 };
const ROUND: LayeredRole = LayeredRole::Upright { layer: 0 };
const CORNER: LayeredRole = LayeredRole::RingVertex { ring: 0 };

/// A profile on +x with its last edge down the y axis.
pub struct Outline {
    pub name: &'static str,
    pub curves: Vec<ProfileCurve>,
    /// The area times the distance of its centre from the axis, by hand.
    pub moment: f64,
}

/// A polynomial spline of one piece.
pub fn bezier(poles: &[[f64; 2]]) -> ProfileCurve {
    let degree = poles.len() - 1;
    let knots = [0.0, 1.0].map(|end| vec![end; degree + 1]).concat();
    let points = poles.iter().map(|&[x, y]| at(x, y)).collect();
    let knots = KnotVector::new(degree, knots).unwrap();
    ProfileCurve::Spline(NurbsCurve::new(knots, points, vec![1.0; degree + 1]).unwrap())
}

fn straight(from: [f64; 2], to: [f64; 2]) -> ProfileCurve {
    line(at(from[0], from[1]), at(to[0], to[1]))
}

/// The arc of an ellipse about the origin, from one angle to another, as a spline.
fn ellipse(across: f64, up: f64, from: f64, to: f64) -> ProfileCurve {
    let circle = NurbsCurve::from_circle(&arc(at(0.0, 0.0), 1.0, from, to)).unwrap();
    let points = circle.control_points().iter();
    let points = points.map(|p| at(across * p.x, up * p.y)).collect();
    let (knots, weights) = (circle.knots().clone(), circle.weights().to_vec());
    ProfileCurve::Spline(NurbsCurve::new(knots, points, weights).unwrap())
}

/// Half an ellipse, which has a pole at each end.
fn ball(name: &'static str, across: f64, up: f64) -> Outline {
    Outline {
        name,
        curves: vec![
            ellipse(across, up, -FRAC_PI_2, FRAC_PI_2),
            straight([0.0, up], [0.0, -up]),
        ],
        moment: 2.0 * across * across * up / 3.0,
    }
}

pub fn sphere() -> Outline {
    ball("sphere", 2.0, 2.0)
}

/// A quarter of an ellipse on a flat base.
pub fn dome() -> Outline {
    let (across, up) = (3.0, 2.0);
    Outline {
        name: "dome",
        curves: vec![
            straight([0.0, 0.0], [across, 0.0]),
            ellipse(across, up, 0.0, FRAC_PI_2),
            straight([0.0, up], [0.0, 0.0]),
        ],
        moment: across * across * up / 3.0,
    }
}

/// `y = x^2 / 3` under a flat lid, so the pole is where the first edge starts.
fn bowl() -> Outline {
    Outline {
        name: "bowl",
        curves: vec![
            bezier(&[[0.0, 0.0], [1.5, 0.0], [3.0, 3.0]]),
            straight([3.0, 3.0], [0.0, 3.0]),
            straight([0.0, 3.0], [0.0, 0.0]),
        ],
        moment: 6.75,
    }
}

/// A slanted line given as a spline: its end is at an angle to the axis.
fn cone() -> Outline {
    Outline {
        name: "cone",
        curves: vec![
            straight([0.0, 0.0], [3.0, 0.0]),
            bezier(&[[3.0, 0.0], [0.0, 4.0]]),
            straight([0.0, 4.0], [0.0, 0.0]),
        ],
        moment: 6.0,
    }
}

/// Two parabolas that meet at their widest, so there is one circle and two poles.
pub fn bead() -> Outline {
    Outline {
        name: "bead",
        curves: vec![
            bezier(&[[0.0, 0.0], [1.0, 0.0], [2.0, 1.0]]),
            bezier(&[[2.0, 1.0], [1.0, 2.0], [0.0, 2.0]]),
            straight([0.0, 2.0], [0.0, 0.0]),
        ],
        moment: 2.0,
    }
}

/// The lower half of the bead, a flat ring in from its edge, and `x = 1 - t^2`,
/// `y = 1 + 2 t - t^2` up to the axis.
fn mushroom() -> Outline {
    Outline {
        name: "mushroom",
        curves: vec![
            bezier(&[[0.0, 0.0], [1.0, 0.0], [2.0, 1.0]]),
            straight([2.0, 1.0], [1.0, 1.0]),
            bezier(&[[1.0, 1.0], [1.0, 2.0], [0.0, 2.0]]),
            straight([0.0, 2.0], [0.0, 0.0]),
        ],
        moment: 1.0 + 11.0 / 30.0,
    }
}

/// Three splines on one another above a flat base.
fn bottle() -> Outline {
    Outline {
        name: "bottle",
        curves: vec![
            straight([0.0, 0.0], [2.0, 0.0]),
            bezier(&[[2.0, 0.0], [3.0, 1.0], [2.0, 2.0]]),
            bezier(&[[2.0, 2.0], [1.0, 3.0], [2.0, 4.0]]),
            bezier(&[[2.0, 4.0], [2.0, 6.0], [0.0, 6.0]]),
            straight([0.0, 6.0], [0.0, 0.0]),
        ],
        moment: 11.2,
    }
}

/// `x = 3 (1 - t)^2` comes to its tip along the axis: the solid ends in a needle.
pub fn spire() -> Outline {
    Outline {
        name: "spire",
        curves: vec![
            straight([0.0, 0.0], [3.0, 0.0]),
            bezier(&[[3.0, 0.0], [0.0, 1.0], [0.0, 3.0]]),
            straight([0.0, 3.0], [0.0, 0.0]),
        ],
        moment: 2.1,
    }
}

/// A rod 3 high with `x = 2 (1 - t)^2` cut out of its top, which comes to the axis
/// along it from the other side. Its wall is a cylinder between two planes.
fn pit() -> Outline {
    Outline {
        name: "pit",
        curves: vec![
            straight([0.0, 0.0], [3.0, 0.0]),
            straight([3.0, 0.0], [3.0, 3.0]),
            straight([3.0, 3.0], [2.0, 3.0]),
            bezier(&[[2.0, 3.0], [0.0, 3.0], [0.0, 1.0]]),
            straight([0.0, 1.0], [0.0, 0.0]),
        ],
        moment: 13.5 - 4.0 / 15.0,
    }
}

pub fn outlines() -> Vec<Outline> {
    vec![
        sphere(),
        ball("egg", 1.0, 3.0),
        dome(),
        bowl(),
        cone(),
        bead(),
        mushroom(),
        bottle(),
        spire(),
        pit(),
    ]
}

pub fn backwards(curves: &[ProfileCurve]) -> Vec<ProfileCurve> {
    let reversed = |curve: &ProfileCurve| match curve {
        ProfileCurve::Line(curve) => {
            let [start, end] = ends(curve);
            line(end, start)
        }
        ProfileCurve::Spline(curve) => ProfileCurve::Spline(curve.reversed().unwrap()),
        ProfileCurve::Circle(_) => unreachable!("no outline has a circle"),
    };
    curves.iter().rev().map(reversed).collect()
}

/// What an edge of the profile becomes.
#[derive(Clone, Copy, PartialEq)]
enum Side {
    Nothing,
    Flat,
    Wall,
    Spline,
}

/// The distance from the axis of every point near it.
const NEAR: f64 = 1e-5;

fn side_of(axis: &Axis, edge: &ProfileEdge) -> Side {
    let ProfileEdge::Line { curve, .. } = edge else {
        return Side::Spline;
    };
    if ends(curve).iter().all(|&p| axis.place(p).1 < NEAR) {
        Side::Nothing
    } else if curve.direction().dot(axis.direction).abs() > 0.5 {
        Side::Wall
    } else {
        Side::Flat
    }
}

/// Everything that a full turn has of each corner and edge of the profile, where it
/// is and which way it faces.
pub fn check_poles(axis: &Axis, profile: &Profile, what: &str) -> LayeredBody {
    let built = axis.solid(profile, TAU);
    let body = built.body();
    let edges = profile.outer().edges();
    let n = edges.len();
    let sides: Vec<_> = edges.iter().map(|edge| side_of(axis, edge)).collect();
    let start = |i: usize| ends(edges[i].curve())[0];
    let (before, after) = (|i: usize| (i + n - 1) % n, |i: usize| (i + 1) % n);
    let on_axis = |corner: usize| axis.place(start(corner)).1 < NEAR;
    let by_spline =
        |corner: usize| sides[corner] == Side::Spline || sides[before(corner)] == Side::Spline;

    let count = |is: &dyn Fn(usize) -> bool| (0..n).filter(|&i| is(i)).count();
    let circles = count(&|i| !on_axis(i));
    let poles = count(&|i| on_axis(i) && by_spline(i));
    let seams = count(&|i| [Side::Wall, Side::Spline].contains(&sides[i]));
    let faces = count(&|i| sides[i] != Side::Nothing);
    let holes = count(&|i| sides[i] == Side::Flat && !on_axis(i) && !on_axis(after(i)));
    let expected = [circles + poles, circles + seams, faces, faces + holes, 1];
    assert_eq!(counts(body), expected, "{what}");
    assert_eq!(genus(body), 0, "{what}");
    check_valid_with(&built, n, poles);
    check_markers(axis, &built, what);

    let edge = |role, i| named(&built, Kind::Edge, role, Some(i));
    for i in 0..n {
        let vertex = named(&built, Kind::Vertex, CORNER, Some(i));
        assert_eq!(vertex.is_some(), !on_axis(i) || by_spline(i), "{what} {i}");
        if let Some(vertex) = vertex {
            assert_at(get(body.vertices(), vertex).position(), start(i), what);
        }
        let circle = edge(ROUND, i);
        assert_eq!(circle.is_some(), !on_axis(i), "{what} {i}");
        if let Some(circle) = circle {
            let circle = get(body.edges(), circle).curve();
            assert_eq!(circle.as_any().is::<NurbsCurve>(), by_spline(i), "{what}");
            assert_eq!(circle.as_any().is::<Circle>(), !by_spline(i), "{what}");
            for angle in [0.0, FRAC_PI_2, PI, 1.5 * PI, TAU] {
                let expected = axis.turn(start(i), angle);
                assert_at(circle.evaluate(angle).unwrap(), expected, what);
            }
        }
    }
    for (i, side) in sides.iter().enumerate() {
        check_side(axis, profile, &built, (i, *side), what);
    }
    built
}

/// Side `i`: its kind, the edges round it, its seam, and its normals.
fn check_side(
    axis: &Axis,
    profile: &Profile,
    built: &LayeredBody,
    (i, side): (usize, Side),
    what: &str,
) {
    let body = built.body();
    let edge = |role, i| named(built, Kind::Edge, role, Some(i));
    let seam = edge(SEAM, i);
    let seamed = [Side::Wall, Side::Spline].contains(&side);
    assert_eq!(seam.is_some(), seamed, "{what} {i}");
    if side == Side::Nothing {
        assert_eq!(named(built, Kind::Face, SIDE, Some(i)), None);
        return;
    }
    let edges = profile.outer().edges();
    let circles = [edge(ROUND, i), edge(ROUND, (i + 1) % edges.len())];
    let face = face_named(built, SIDE, Some(i));
    let round = circles.into_iter().flatten().chain(seam);
    assert_eq!(edges_round(body, face), round.collect(), "{what} {i}");
    let surface = body.faces().get(face).unwrap().surface();
    let kind = surface.as_any();
    let kinds = [
        (kind.is::<Plane>(), Side::Flat),
        (kind.is::<Cylinder>(), Side::Wall),
        (kind.is::<NurbsSurface>(), Side::Spline),
    ];
    assert!(kinds.iter().all(|&(is, of)| is == (side == of)), "{what}");

    let curve = edges[i].curve();
    let domain = curve.domain();
    // The outer loop goes anticlockwise about the profile's normal.
    let out = |t: f64| {
        let along = curve.derivatives(t, 1).unwrap().get(1).unwrap();
        along.cross(profile.frame().z_axis()).normalized().unwrap()
    };
    if let Some(seam) = seam {
        let on_seam = get(body.edges(), seam).curve();
        assert_eq!(on_seam.domain(), domain);
        let normal = normal_at(body, face, seam);
        assert!((normal - out(middle(curve))).length() < 1e-7, "{what} {i}");
        for k in 0..=8 {
            let t = domain.start() + domain.length() * f64::from(k) / 8.0;
            let point = curve.evaluate(t).unwrap();
            assert_at(on_seam.evaluate(t).unwrap(), point, what);
            if side != Side::Spline {
                continue;
            }
            for angle in [0.0, FRAC_PI_2, PI, 1.5 * PI, TAU] {
                let there = surface.evaluate(angle, t).unwrap();
                assert_at(there, axis.turn(point, angle), what);
            }
            for u in [0.3, 2.0, 5.9] {
                let (height, radius) = axis.place(surface.evaluate(u, t).unwrap());
                let expected = axis.place(point);
                assert!((height - expected.0).abs() < 1e-8, "{what}");
                assert!((radius - expected.1).abs() < 1e-8, "{what}");
            }
        }
    }
    for (circle, t) in circles.into_iter().zip([domain.start(), domain.end()]) {
        let Some(circle) = circle else { continue };
        let expected = axis.turned(out(t), PI);
        let normal = normal_at(body, face, circle);
        assert!((normal - expected).length() < 1e-7, "{what} {i}");
    }
}

/// Each marker is where its side reaches the axis, goes all the way round, and starts
/// where the halfedge before it ends.
pub fn check_markers(axis: &Axis, built: &LayeredBody, what: &str) {
    let body = built.body();
    for (_, halfedge) in body.halfedges().iter() {
        let Some(marker) = halfedge.collapsed_side() else {
            continue;
        };
        let pole = body.vertices().get(halfedge.origin()).unwrap().position();
        assert!(axis.place(pole).1 < 1e-8, "{what}");
        let bound = body.loops().get(halfedge.parent_loop().unwrap()).unwrap();
        let surface = body.faces().get(bound.face()).unwrap().surface();
        let (path, round) = (marker.pcurve(), surface.u_domain());
        assert_eq!(path.domain(), round);
        for k in 0..=16 {
            let u = (round.start() + round.length() * f64::from(k) / 16.0).min(round.end());
            let uv = path.evaluate(u).unwrap();
            assert_eq!(uv.u, u);
            assert_at(surface.evaluate(uv.u, uv.v).unwrap(), pole, what);
        }
    }
}

/// The volume by the test bodies' own measure, from a point off the axis.
/// `measure::volume` measures from a vertex. A pole can be the only one, and from a
/// point on the axis it takes a side for linear in the angle and does not finish.
pub fn assert_flux(body: &Body, exact: f64, what: &str) {
    let from = Point3::new(0.3, 0.2, 0.7);
    let out = |(handle, face): (_, &Face)| {
        let sense = if face.same_sense() { 1.0 } else { -1.0 };
        let field = |p: Point3, normal: Vector3| sense * (p - from).dot(normal);
        measure::face_integral(body, handle, &field).unwrap()
    };
    let flux: f64 = body.faces().iter().map(out).sum();
    assert_close(flux / 3.0, exact, what);
}

/// Worked by hand: a ball of radius 2 about the origin.
#[test]
fn a_half_circle_as_a_spline_makes_a_sphere() {
    let axis = upright();
    let profile = profile(sphere().curves);
    let built = check_poles(&axis, &profile, "sphere");
    let body = built.body();
    assert_eq!(counts(body), [2, 1, 1, 1, 1]);
    let marked = body.halfedges().iter();
    let marked = marked.filter(|(_, h)| h.collapsed_side().is_some());
    assert_eq!(marked.count(), 2);

    let (_, face) = body.faces().iter().next().unwrap();
    let surface = face.surface();
    let share = |range: geometry::ParameterRange, k: u32| {
        (range.start() + range.length() * f64::from(k) / 23.0).min(range.end())
    };
    for (i, j) in (0..=23).flat_map(|i| (0..=23).map(move |j| (i, j))) {
        let (u, v) = (share(surface.u_domain(), i), share(surface.v_domain(), j));
        let arm = surface.evaluate(u, v).unwrap() - at(0.0, 0.0);
        assert!((arm.length() - 2.0).abs() < 1e-12, "{arm:?}");
    }
    let seam = named(&built, Kind::Edge, SEAM, Some(0)).unwrap();
    for end in ends(get(body.edges(), seam).curve()) {
        assert_eq!((end.x, end.z), (0.0, 0.0));
    }

    assert_flux(body, 32.0 * PI / 3.0, "sphere");
    assert_volume_and_error(body, 32.0 * PI / 3.0, "sphere");
    assert_area(body, 16.0 * PI, "sphere");
    // A quarter of its size or more from the surface, since near it the measure would
    // need the markers.
    let inside = |x, y, z| measure::contains(body, &Point3::new(x, y, z)).unwrap();
    assert!(inside(0.3, 0.2, -0.4) && !inside(3.0, 2.5, 1.0) && !inside(0.5, 3.5, 0.4));
}

/// Worked by hand: half a ball of radius 3 on a disc.
#[test]
fn a_spline_dome_on_a_flat_base() {
    let axis = upright();
    let curves = vec![
        straight([0.0, 0.0], [3.0, 0.0]),
        ellipse(3.0, 3.0, 0.0, FRAC_PI_2),
        straight([0.0, 3.0], [0.0, 0.0]),
    ];
    let built = check_poles(&axis, &profile(curves), "dome");
    // The pole and the corner of the rim; the rim and the seam.
    assert_eq!(counts(built.body()), [2, 2, 2, 2, 1]);
    assert_volume_and_error(built.body(), 18.0 * PI, "dome");
    assert_area(built.body(), 27.0 * PI, "dome");
}

/// Both ways round and about the axis both ways, with the volume by the test bodies'
/// own measure and by the kernel's.
#[test]
fn every_outline_with_poles_all_the_way() {
    let mut reversed = [0, 0];
    for outline in outlines() {
        for curves in [outline.curves.clone(), backwards(&outline.curves)] {
            for axis in [upright(), upright().reversed()] {
                let profile = profile(curves.clone());
                reversed[usize::from(profile.outer().reversed())] += 1;
                let what = format!("{} {axis:?}", outline.name);
                let built = check_poles(&axis, &profile, &what);
                let volume = TAU * outline.moment;
                assert_flux(built.body(), volume, &what);
                assert_volume_and_error(built.body(), volume, &what);
                assert_area(built.body(), swept_area(&profile), &what);
            }
        }
    }
    assert!(reversed[0] > 0 && reversed[1] > 0, "{reversed:?}");
}

/// Worked by hand: a cone of radius 3 and height 4 has a side 5 long.
#[test]
fn the_area_of_a_cone_from_a_straight_spline() {
    let built = check_poles(&upright(), &profile(cone().curves), "cone");
    assert_area(built.body(), 9.0 * PI + 15.0 * PI, "cone");
}

/// Up to 90 mm from the origin, and then up to 1 km, where a coordinate is good to
/// about 1e-10 mm.
#[test]
fn outlines_with_poles_placed_any_way() {
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    for (seed, reach, tolerance, near) in [
        (24, 10.0, fine, true),
        (27, 100.0, Tolerance::default(), false),
    ] {
        let mut places = Placements::new(seed, reach, tolerance).unwrap();
        for turn in 0..6 {
            let to = RigidTransform::new(places.general());
            let axis = [upright(), upright().reversed()][turn % 2].moved(&to);
            for outline in outlines() {
                let what = format!("{} at {to:?}", outline.name);
                let curves = outline.curves.iter().map(|curve| placed(curve, &to));
                // Rounding alone is a crease where the quarters of an ellipse meet.
                let crease = if near { tolerance.angular() } else { 1e-6 };
                let profile =
                    Profile::new(curves.collect(), vec![], crease, Tolerance::default()).unwrap();
                let built = check_poles(&axis, &profile, &what);
                if near {
                    let volume = built.body().volume(&MeasureOptions::default()).unwrap();
                    assert_close(volume.value(), TAU * outline.moment, &what);
                }
            }
        }
    }
}

#[test]
fn bodies_with_poles_are_saved_and_loaded() {
    let axis = upright().reversed();
    for outline in outlines() {
        let built = axis.solid(&profile(outline.curves), TAU);
        let loaded = round_trip_unmeasured(built.body(), Tolerance::default());
        let markers = |body: &Body| {
            let marked = body.halfedges().iter();
            let marked = marked.filter_map(|(h, halfedge)| {
                let marker = halfedge.collapsed_side()?;
                Some((body.halfedges().id(h).unwrap(), marker.is_reversed()))
            });
            marked.collect::<Vec<_>>()
        };
        assert_eq!(markers(built.body()), markers(&loaded));
        assert_volume_and_error(&loaded, TAU * outline.moment, outline.name);
    }
}

/// A spline that lies along the axis sweeps nothing, as a line there does.
#[test]
fn a_spline_along_the_axis_is_gone() {
    let mut curves = sphere().curves;
    curves[1] = bezier(&[[0.0, 2.0], [0.0, 1.0], [0.0, -2.0]]);
    let built = upright().solid(&profile(curves), TAU);
    assert_eq!(counts(built.body()), [2, 1, 1, 1, 1]);
    assert_volume_and_error(built.body(), 32.0 * PI / 3.0, "sphere");
}
