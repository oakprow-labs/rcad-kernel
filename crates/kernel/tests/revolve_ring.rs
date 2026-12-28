//! Rings (P4-25): a full turn of a profile clear of the axis. Counts and genus by
//! hand, volumes and areas by Pappus's two theorems, and which face, edge and vertex
//! comes from which edge of the profile.

use crate::extrude::{
    arc, assert_at, assert_close, assert_volume, at, counts, cylinders, edge_id, edges_round, ends,
    face, get, normal_at, placed, profile,
};
use crate::extrude_holes::{assert_measured, genus};
use crate::layered::made;
use crate::revolve::{Axis, Section, sections, upright, washer};
use crate::revolve_on_axis::{check_full, check_valid, each_placed};
use crate::round_trip::{round_trip, round_trip_unmeasured};
use construct::{Profile, ProfileCurve};
use geometry::{Curve, Frame, Plane, Point3, RigidTransform, Vector3};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, NurbsSurface};
use rcad_kernel::{Kind, LayeredBody, LayeredRole};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use test_bodies::measure;
use test_bodies::placements::Placements;
use topology::{Body, MeasureOptions};

const SIDE: LayeredRole = LayeredRole::Side { layer: 0 };
const SEAM: LayeredRole = LayeredRole::RingEdge { ring: 0 };
const ROUND: LayeredRole = LayeredRole::Upright { layer: 0 };

pub fn assert_volume_and_error(body: &Body, exact: f64, what: &str) {
    let measured = body.volume(&MeasureOptions::default()).unwrap();
    assert_measured(measured, exact, what);
}

pub fn assert_area(body: &Body, exact: f64, what: &str) {
    let measured = body.area(&MeasureOptions::default()).unwrap();
    assert_measured(measured, exact, what);
}

/// The closed forms of a body moved to a tilted place, as it is and inverted.
pub fn assert_moved_and_inverted(body: &Body, [volume, area]: [f64; 2], what: &str) {
    let tolerance = Tolerance::default();
    let up = Vector3::new(1.0, 2.0, 2.0);
    let along = Vector3::new(2.0, 1.0, -2.0);
    let frame = Frame::new(Point3::new(3.0, -2.0, 5.0), up, along, tolerance).unwrap();
    let mut body = body.duplicate();
    body.transform(&RigidTransform::new(frame), tolerance)
        .unwrap();
    for sign in [1.0, -1.0] {
        assert_volume_and_error(&body, sign * volume, what);
        assert_area(&body, area, what);
        body.invert().unwrap();
    }
}

/// Worked by hand: the washer from radius 1 to 3, 2 high.
#[test]
fn a_washer() {
    let axis = upright();
    let profile = axis.profile(&washer().corners);
    let built = check_full(&axis, &profile, "washer");
    let body = built.body();
    // A circle and a vertex for each corner, and the seams of the two walls. The
    // two flat faces have two loops each.
    assert_eq!(counts(body), [4, 6, 4, 6, 1]);
    assert_eq!(genus(body), 1);
    let on = |i| body.faces().get(face(&built, SIDE, Some(i))).unwrap();
    let flat = [0, 2].map(|i| on(i).surface().as_any().is::<Plane>());
    assert_eq!(flat, [true; 2]);
    let radii: Vec<_> = cylinders(body).iter().map(|c| c.radius()).collect();
    assert_eq!(radii.len(), 2);
    assert!(radii.contains(&1.0) && radii.contains(&3.0), "{radii:?}");
    // The inner wall faces the axis.
    assert_eq!([1, 3].map(|i| on(i).same_sense()), [true, false]);

    assert_volume_and_error(body, 16.0 * PI, "washer");
    // Two flat rings of 8 pi, and walls of 12 pi and 4 pi.
    assert_area(body, 32.0 * PI, "washer");
}

/// The hole is outside the solid, and the section is inside.
#[test]
fn a_washer_has_a_hole() {
    let axis = upright();
    let built = axis.solid(&axis.profile(&washer().corners), TAU);
    let inside = |x, y, z| measure::contains(built.body(), &Point3::new(x, y, z)).unwrap();
    assert!(inside(2.0, 1.0, 0.0) && inside(-1.5, 0.5, 1.5));
    assert!(!inside(0.0, 1.0, 0.0) && !inside(0.5, 1.0, -0.5) && !inside(2.0, 2.5, 0.0));
}

/// Each edge goes round at the distance of its middle, by Pappus's first theorem.
fn area(section: &Section) -> f64 {
    let next = section.corners.iter().cycle().skip(1);
    let edges = section.corners.iter().zip(next);
    let swept = edges.map(|(a, b)| (b[0] - a[0]).hypot(b[1] - a[1]) * (a[0] + b[0]) / 2.0);
    TAU * swept.sum::<f64>()
}

/// Both ways round and about the axis both ways.
#[test]
fn every_section_clear_of_the_axis_all_the_way() {
    for section in sections() {
        for axis in [upright(), upright().reversed()] {
            let mut backwards = section.corners.clone();
            backwards.reverse();
            for corners in [&section.corners, &backwards] {
                let what = format!("{} {axis:?}", section.name);
                let built = check_full(&axis, &axis.profile(corners), &what);
                assert_eq!(genus(built.body()), 1, "{what}");
                let volume = TAU * section.moment;
                assert_volume(&built, volume, &what);
                assert_volume_and_error(built.body(), volume, &what);
                assert_area(built.body(), area(&section), &what);
            }
        }
    }
}

/// About a tilted axis, up to 90 mm from the origin, and up to 1 km, where a
/// coordinate is good to about 1e-10 mm.
#[test]
fn rings_placed_any_way() {
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    let near = Placements::new(24, 10.0, fine).unwrap();
    each_placed(near, &sections(), |axis, profile, section, what| {
        let built = check_full(axis, profile, what);
        assert_eq!(genus(built.body()), 1, "{what}");
        let volume = built.body().volume(&MeasureOptions::default()).unwrap();
        assert_close(volume.value(), TAU * section.moment, what);
    });
    let far = Placements::new(27, 100.0, Tolerance::default()).unwrap();
    each_placed(far, &sections(), |axis, profile, _, what| {
        let built = check_full(axis, profile, what);
        assert_eq!(genus(built.body()), 1, "{what}");
    });
}

#[test]
fn rings_are_saved_and_loaded() {
    let axis = upright().reversed();
    for section in sections() {
        let built = axis.solid(&axis.profile(&section.corners), TAU);
        let loaded = round_trip(built.body(), Tolerance::default());
        assert_eq!(genus(&loaded), 1);
    }
    for section in closed_splines() {
        let built = axis.solid(&profile(vec![section.curve]), TAU);
        let loaded = round_trip_unmeasured(built.body(), Tolerance::default());
        assert_eq!(genus(&loaded), 1);
        assert_volume_and_error(&loaded, TAU * section.moment, section.name);
    }
}

/// A profile of one closed spline.
pub struct Closed {
    pub name: &'static str,
    pub curve: ProfileCurve,
    /// As for [`Section`].
    pub moment: f64,
}

/// An ellipse, `middle` from the axis and centred 1 up.
fn ellipse(middle: f64, across: f64, up: f64) -> Closed {
    let circle = NurbsCurve::from_circle(&arc(at(0.0, 0.0), 1.0, 0.0, TAU)).unwrap();
    let points = circle.control_points().iter();
    let points = points.map(|p| at(middle + across * p.x, 1.0 + up * p.y));
    let (knots, weights) = (circle.knots().clone(), circle.weights().to_vec());
    let curve = NurbsCurve::new(knots, points.collect(), weights).unwrap();
    Closed {
        name: "ellipse",
        curve: ProfileCurve::Spline(curve),
        moment: PI * (across * up).abs() * middle,
    }
}

/// A cubic from its tip, `tip` from the axis, and back. Its two middle poles are
/// `reach` further out, so its corner points at the axis, or away from it for a
/// negative `reach`.
pub fn teardrop(tip: f64, reach: f64) -> Closed {
    let half = 1.5;
    let [low, high] = [-half, half].map(|y| at(tip + reach, y));
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let poles = vec![at(tip, 0.0), low, high, at(tip, 0.0)];
    let curve = NurbsCurve::new(knots, poles, vec![1.0; 4]).unwrap();
    // With s = t - t^2 it is x = tip + 3 reach s and y = 3 half (2t - 1) s, whose
    // area and moment are integrals of s, s^2 and s^3: 1/6, 1/30 and 1/140.
    let area = 3.0 * reach * half / 10.0;
    let moment = tip * area + 9.0 * reach * reach * half / 70.0;
    Closed {
        name: "teardrop",
        curve: ProfileCurve::Spline(curve),
        moment: moment.abs(),
    }
}

/// The third goes clockwise as it is given.
pub fn closed_splines() -> Vec<Closed> {
    vec![
        ellipse(3.0, 1.0, 1.0),
        ellipse(3.0, 2.0, 0.5),
        ellipse(3.0, -1.0, 2.0),
        teardrop(1.0, 4.0),
        teardrop(5.0, -4.0),
    ]
}

/// The integral over the parameter of each edge of the profile, in turn, of `f`, of the
/// point and the derivative there. By three Gauss points on each of `pieces` equal
/// parts, which is exact for a polynomial of degree 5.
pub fn integral_along(profile: &Profile, pieces: u32, f: impl Fn(Point3, Vector3) -> f64) -> f64 {
    let edges = profile.outer().edges().iter();
    edges
        .map(|edge| integral_along_one(edge.curve(), pieces, &f))
        .sum()
}

fn integral_along_one(edge: &dyn Curve, pieces: u32, f: impl Fn(Point3, Vector3) -> f64) -> f64 {
    let (start, length) = (edge.domain().start(), edge.domain().length());
    let piece = length / f64::from(pieces);
    let far = 0.6_f64.sqrt() / 2.0;
    let points = [(-far, 5.0 / 18.0), (0.0, 8.0 / 18.0), (far, 5.0 / 18.0)];
    let points = (0..pieces).flat_map(|k| points.map(|(x, w)| (f64::from(k) + 0.5 + x, w)));
    let parts = points.map(|(at, weight)| {
        let t = start + piece * at;
        let along = edge.derivatives(t, 1).unwrap().get(1).unwrap();
        weight * piece * f(edge.evaluate(t).unwrap(), along)
    });
    parts.sum()
}

/// What `profile` sweeps about the y axis: `TAU` times the integral of the distance
/// from it over the length. With 1000 parts only rounding is left of the error.
pub fn swept_area(profile: &Profile) -> f64 {
    TAU * integral_along(profile, 1000, |point, along| point.x * along.length())
}

/// A ring with one face, that has the profile for its seam, and the circle of the
/// one corner.
fn check_spline_ring(axis: &Axis, profile: &Profile, what: &str) -> LayeredBody {
    let built = axis.solid(profile, TAU);
    let body = built.body();
    assert_eq!(counts(body), [1, 2, 1, 1, 1], "{what}");
    assert_eq!(genus(body), 1);
    check_valid(&built, 1);

    let edge = profile.outer().edges()[0].curve();
    let start = ends(edge)[0];
    let vertex = made(
        &built,
        Kind::Vertex,
        LayeredRole::RingVertex { ring: 0 },
        Some(0),
    );
    assert_at(get(body.vertices(), vertex.id).position(), start, what);
    let (seam, circle) = (edge_id(&built, SEAM, 0), edge_id(&built, ROUND, 0));
    let curve = |id| get(body.edges(), id).curve();
    assert!(curve(circle).as_any().is::<NurbsCurve>());
    let side = face(&built, SIDE, Some(0));
    assert_eq!(edges_round(body, side), [seam, circle].into());
    let surface = body.faces().get(side).unwrap().surface();
    assert!(surface.as_any().is::<NurbsSurface>());

    let domain = edge.domain();
    assert_eq!(curve(seam).domain(), domain);
    // The surface has the angle for its parameter at each quarter turn, and stays
    // on the circles in between.
    let quarters = [0.0, FRAC_PI_2, PI, 1.5 * PI, TAU];
    for angle in quarters {
        assert_at(
            curve(circle).evaluate(angle).unwrap(),
            axis.turn(start, angle),
            what,
        );
    }
    for k in 0..=8 {
        let t = domain.start() + domain.length() * f64::from(k) / 8.0;
        let t = t.min(domain.end());
        let point = edge.evaluate(t).unwrap();
        assert_at(curve(seam).evaluate(t).unwrap(), point, what);
        for angle in quarters {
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

    // The outer loop goes anticlockwise about the profile's normal.
    let out = |t: f64| {
        let along = edge.derivatives(t, 1).unwrap().get(1).unwrap();
        along.cross(profile.frame().z_axis()).normalized().unwrap()
    };
    let middle = (domain.start() + domain.end()) / 2.0;
    let normal = normal_at(body, side, seam);
    assert!((normal - out(middle)).length() < 1e-8, "{what}");
    let opposite = axis.turned(out(domain.start()), PI);
    let normal = normal_at(body, side, circle);
    let ends = [opposite, axis.turned(out(domain.end()), PI)];
    let near = ends.map(|out| (normal - out).length());
    assert!(near[0].min(near[1]) < 1e-8, "{what} {near:?}");
    built
}

/// Worked by hand: a circle of radius 1, 3 from the axis, given as a spline.
#[test]
fn a_circle_as_a_spline_makes_a_torus() {
    let axis = upright();
    let profile = profile(vec![ellipse(3.0, 1.0, 1.0).curve]);
    assert_eq!(profile.outer().edges().len(), 1);
    let built = check_spline_ring(&axis, &profile, "torus");
    let body = built.body();
    assert_volume(&built, 6.0 * PI * PI, "torus");
    assert_volume_and_error(body, 6.0 * PI * PI, "torus");
    assert_area(body, 12.0 * PI * PI, "torus");
    // The torus's own equation.
    let side = face(&built, SIDE, Some(0));
    let surface = body.faces().get(side).unwrap().surface();
    let [u, v] = [surface.u_domain(), surface.v_domain()];
    let share = |range: geometry::ParameterRange, k: u32| {
        (range.start() + range.length() * f64::from(k) / 13.0).min(range.end())
    };
    for (i, j) in (0..=13).flat_map(|i| (0..=13).map(move |j| (i, j))) {
        let p = surface.evaluate(share(u, i), share(v, j)).unwrap();
        let across = p.x.hypot(p.z) - 3.0;
        assert!((across.hypot(p.y - 1.0) - 1.0).abs() < 1e-12, "{p:?}");
    }
}

#[test]
fn every_closed_spline_all_the_way() {
    let mut reversed = [0, 0];
    for section in closed_splines() {
        for axis in [upright(), upright().reversed()] {
            let profile = profile(vec![section.curve.clone()]);
            reversed[usize::from(profile.outer().reversed())] += 1;
            let what = format!("{} {axis:?}", section.name);
            let built = check_spline_ring(&axis, &profile, &what);
            let volume = TAU * section.moment;
            assert_volume(&built, volume, &what);
            assert_volume_and_error(built.body(), volume, &what);
            assert_area(built.body(), swept_area(&profile), &what);
        }
    }
    assert!(reversed[0] > 0 && reversed[1] > 0, "{reversed:?}");
}

#[test]
fn rings_of_splines_placed_any_way() {
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    for (seed, reach, tolerance, near) in [
        (24, 10.0, fine, true),
        (27, 100.0, Tolerance::default(), false),
    ] {
        let mut places = Placements::new(seed, reach, tolerance).unwrap();
        for turn in 0..6 {
            let to = RigidTransform::new(places.general());
            let axis = [upright(), upright().reversed()][turn % 2].moved(&to);
            for section in closed_splines() {
                let what = format!("{} at {to:?}", section.name);
                // Rounding far from the origin is a crease in the ellipses, where their
                // quarters meet, to the angular tolerance.
                let crease = if near { tolerance.angular() } else { 1e-6 };
                let curves = vec![placed(&section.curve, &to)];
                let profile = Profile::new(curves, vec![], crease, Tolerance::default());
                let profile = profile.unwrap();
                let built = check_spline_ring(&axis, &profile, &what);
                if near {
                    let volume = built.body().volume(&MeasureOptions::default()).unwrap();
                    assert_close(volume.value(), TAU * section.moment, &what);
                }
            }
        }
    }
}
