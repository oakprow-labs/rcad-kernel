//! Spline sides in part turns, and in full turns of several edges clear of the axis
//! (P4-26). Volumes by Pappus's theorem, and areas by an integral along the profile.

use crate::extrude::{assert_at, at, counts, ends, get, line, placed, profile};
use crate::extrude_holes::genus;
use crate::revolve::{Axis, upright};
use crate::revolve_boundaries::{assert_touches, construct_error, refused, revolve};
use crate::revolve_on_axis::{check_valid_with, face_named, named};
use crate::revolve_poles::{assert_flux, backwards, bezier, check_markers, outlines, sphere};
use crate::revolve_rims::{assert_rims, cylinder_radii};
use crate::revolve_ring::{
    assert_area, assert_volume_and_error, closed_splines, swept_area, teardrop,
};
use crate::round_trip::round_trip_unmeasured;
use construct::{ConstructError, Profile, ProfileCurve, ProfileEdge};
use fit::FitError;
use geometry::{GeometryError, ParameterRange, RigidTransform};
use numeric::Tolerance;
use nurbs::{NurbsCurve, NurbsSurface};
use rcad_kernel::{Kind, LayeredBody, LayeredRole, RevolveError};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use test_bodies::placements::Placements;
use topology::{GeometricError, MisfitKind};

const SIDE: LayeredRole = LayeredRole::Side { layer: 0 };
const START: LayeredRole = LayeredRole::RingEdge { ring: 0 };
const END: LayeredRole = LayeredRole::RingEdge { ring: 1 };
const ROUND: LayeredRole = LayeredRole::Upright { layer: 0 };
const CORNER: LayeredRole = LayeredRole::RingVertex { ring: 0 };
const FAR_CORNER: LayeredRole = LayeredRole::RingVertex { ring: 1 };

/// The distance from the axis of every point near it.
const NEAR: f64 = 1e-5;

const ANGLES: [f64; 5] = [0.3, FRAC_PI_2, PI, 4.5, TAU - 0.01];

/// A profile clear of the axis, and its area times the distance of its centre from it.
struct Ring {
    name: &'static str,
    curves: Vec<ProfileCurve>,
    moment: f64,
}

fn segment(from: [f64; 2], to: [f64; 2]) -> ProfileCurve {
    line(at(from[0], from[1]), at(to[0], to[1]))
}

fn rings() -> Vec<Ring> {
    // Two parabolas, each of which takes 2/3 of its chord of 4 times its height of 1.
    let lens = Ring {
        name: "lens",
        curves: vec![
            bezier(&[[1.0, 0.0], [3.0, -2.0], [5.0, 0.0]]),
            bezier(&[[5.0, 0.0], [3.0, 2.0], [1.0, 0.0]]),
        ],
        moment: 16.0,
    };
    // A washer whose outer wall bulges by 1/2: splines between two flats, and a
    // cylinder that only the flats meet.
    let bulged = Ring {
        name: "bulged washer",
        curves: vec![
            segment([1.0, 0.0], [3.0, 0.0]),
            bezier(&[[3.0, 0.0], [4.0, 1.0], [3.0, 2.0]]),
            segment([3.0, 2.0], [1.0, 2.0]),
            segment([1.0, 2.0], [1.0, 0.0]),
        ],
        moment: 8.0 + 2.0 / 3.0 * 3.2,
    };
    // A flat side and one parabola over it.
    let arch = Ring {
        name: "arch",
        curves: vec![
            segment([1.0, 0.0], [5.0, 0.0]),
            bezier(&[[5.0, 0.0], [3.0, 2.0], [1.0, 0.0]]),
        ],
        moment: 8.0,
    };
    let mut rings = vec![lens, bulged, arch];
    rings.extend(closed_splines().into_iter().map(|closed| Ring {
        name: closed.name,
        curves: vec![closed.curve],
        moment: closed.moment,
    }));
    rings
}

/// Profiles that meet the axis at points alone, which only a part turn takes.
fn wedges() -> Vec<Ring> {
    vec![
        // Two parabolas from the axis to (3, 0).
        Ring {
            name: "leaf",
            curves: vec![
                bezier(&[[0.0, 0.0], [1.5, -2.0], [3.0, 0.0]]),
                bezier(&[[3.0, 0.0], [1.5, 2.0], [0.0, 0.0]]),
            ],
            moment: 6.0,
        },
        // A flat side from the axis, and a parabola back to it.
        Ring {
            name: "fan",
            curves: vec![
                segment([0.0, 0.0], [3.0, 0.0]),
                bezier(&[[3.0, 0.0], [1.5, 2.0], [0.0, 0.0]]),
            ],
            moment: 3.0,
        },
        // Two parabolas from pole to pole, one outside the other.
        Ring {
            name: "shell",
            curves: vec![
                bezier(&[[0.0, 0.0], [4.0, 2.0], [0.0, 4.0]]),
                bezier(&[[0.0, 4.0], [2.0, 2.0], [0.0, 0.0]]),
            ],
            moment: 3.2,
        },
        // One closed spline with its tip on the axis.
        Ring {
            name: "drop",
            curves: vec![teardrop(0.0, 4.0).curve],
            moment: teardrop(0.0, 4.0).moment,
        },
    ]
}

/// A full turn of a ring: a circle and a seam for each corner and edge, a face for each
/// edge, and genus 1.
pub fn check_ring(axis: &Axis, profile: &Profile, what: &str) -> LayeredBody {
    let built = axis.solid(profile, TAU);
    let body = built.body();
    let edges = profile.outer().edges();
    let n = edges.len();
    let flat = |edge: &ProfileEdge| match edge {
        ProfileEdge::Line { curve, .. } => curve.direction().dot(axis.direction).abs() < 0.5,
        _ => false,
    };
    let holes = edges.iter().filter(|edge| flat(edge)).count();
    assert_eq!(counts(body), [n, 2 * n - holes, n, n + holes, 1], "{what}");
    assert_eq!(genus(body), 1, "{what}");
    check_valid_with(&built, n, 0);
    for (i, edge) in edges.iter().enumerate() {
        let start = ends(edge.curve())[0];
        let vertex = named(&built, Kind::Vertex, CORNER, Some(i)).unwrap();
        assert_at(get(body.vertices(), vertex).position(), start, what);
        let circle = named(&built, Kind::Edge, ROUND, Some(i)).unwrap();
        let circle = get(body.edges(), circle).curve();
        let before = &edges[(i + n - 1) % n];
        let by_spline = [before, edge]
            .iter()
            .any(|edge| matches!(edge, ProfileEdge::Spline { .. }));
        assert_eq!(circle.as_any().is::<NurbsCurve>(), by_spline, "{what} {i}");
    }
    built
}

/// What a part turn has of each corner and edge of the profile, and where it is.
pub fn check_part(axis: &Axis, profile: &Profile, angle: f64, what: &str) -> LayeredBody {
    let built = axis.solid(profile, angle);
    let body = built.body();
    let edges = profile.outer().edges();
    let n = edges.len();
    let start = |i: usize| ends(edges[i].curve())[0];
    let on_axis = |corner: usize| axis.place(start(corner % n)).1 < NEAR;
    let is_spline = |i: usize| matches!(edges[i], ProfileEdge::Spline { .. });
    let still = |i: usize| match &edges[i] {
        ProfileEdge::Line { .. } => on_axis(i) && on_axis(i + 1),
        ProfileEdge::Spline { curve, .. } => {
            let points = curve.control_points().iter();
            points.into_iter().all(|&p| axis.place(p).1 < NEAR)
        }
        ProfileEdge::Circle { .. } => false,
    };
    let count = |is: &dyn Fn(usize) -> bool| (0..n).filter(|&i| is(i)).count();
    let (stills, off) = (count(&still), count(&|i| !on_axis(i)));
    let poles: usize = (0..n)
        .filter(|&i| is_spline(i) && !still(i))
        .map(|i| usize::from(on_axis(i)) + usize::from(on_axis(i + 1)))
        .sum();
    let faces = n - stills + 2;
    let expected = [n + off, stills + 2 * (n - stills) + off, faces, faces, 1];
    assert_eq!(counts(body), expected, "{what}");
    assert_eq!(genus(body), 0, "{what}");
    check_valid_with(&built, n, poles);
    check_markers(axis, &built, what);

    for (i, edge) in edges.iter().enumerate() {
        let vertex = named(&built, Kind::Vertex, CORNER, Some(i)).unwrap();
        // A corner near the axis is put on it.
        let near = get(body.vertices(), vertex).position();
        if on_axis(i) {
            assert!(axis.place(near).1 < 1e-8, "{what} {i}");
            assert!((near - start(i)).length() < NEAR, "{what} {i}");
        } else {
            assert_at(near, start(i), what);
        }
        let far = named(&built, Kind::Vertex, FAR_CORNER, Some(i));
        assert_eq!(far.is_some(), !on_axis(i), "{what} {i}");
        let turned = axis.turn(start(i), angle);
        if let Some(far) = far {
            assert_at(get(body.vertices(), far).position(), turned, what);
        }
        let arc = named(&built, Kind::Edge, ROUND, Some(i));
        assert_eq!(arc.is_some(), !on_axis(i), "{what} {i}");
        if let Some(arc) = arc {
            let arc = get(body.edges(), arc).curve();
            let by_spline = [(i + n - 1) % n, i]
                .iter()
                .any(|&e| is_spline(e) && !still(e));
            assert_eq!(arc.as_any().is::<NurbsCurve>(), by_spline, "{what} {i}");
            assert_at(ends(arc)[0], start(i), what);
            assert_at(ends(arc)[1], turned, what);
            let range = arc.domain();
            let middle = arc.evaluate((range.start() + range.end()) / 2.0).unwrap();
            assert_at(middle, axis.turn(start(i), angle / 2.0), what);
        }
        assert!(
            named(&built, Kind::Edge, START, Some(i)).is_some(),
            "{what}"
        );
        let end = named(&built, Kind::Edge, END, Some(i));
        assert_eq!(end.is_some(), !still(i), "{what} {i}");
        let side = named(&built, Kind::Face, SIDE, Some(i));
        assert_eq!(side.is_some(), !still(i), "{what} {i}");
        if side.is_some() && is_spline(i) {
            let face = face_named(&built, SIDE, Some(i));
            let surface = body.faces().get(face).unwrap().surface();
            assert!(surface.as_any().is::<NurbsSurface>(), "{what} {i}");
            // The curve at the start of the turn is the profile's edge, with an end
            // near the axis put on it.
            let near = named(&built, Kind::Edge, START, Some(i)).unwrap();
            let near = get(body.edges(), near).curve();
            for point in ends(near).into_iter().zip(ends(edge.curve())) {
                assert!((point.0 - point.1).length() < NEAR, "{what} {i}");
            }
            check_swept_by(axis, surface.as_any(), near, angle, what);
        }
    }
    built
}

/// The surface is `edge` at the start of the turn, the turned edge at its end, and
/// keeps each point's height and distance from the axis between.
fn check_swept_by(
    axis: &Axis,
    surface: &dyn std::any::Any,
    edge: &dyn geometry::Curve,
    angle: f64,
    what: &str,
) {
    use geometry::Surface;
    let surface: &NurbsSurface = surface.downcast_ref().unwrap();
    let share = |range: ParameterRange, k: u32| {
        (range.start() + range.length() * f64::from(k) / 8.0).min(range.end())
    };
    for k in 0..=8 {
        let v = share(edge.domain(), k);
        let point = edge.evaluate(v).unwrap();
        for i in 0..=8 {
            let there = surface.evaluate(share(surface.u_domain(), i), v).unwrap();
            let (height, radius) = axis.place(there);
            let (h, r) = axis.place(point);
            assert!((height - h).abs() < 1e-8, "{what}");
            assert!((radius - r).abs() < 1e-8, "{what}");
        }
        let u = surface.u_domain();
        assert_at(surface.evaluate(u.start(), v).unwrap(), point, what);
        let turned = axis.turn(point, angle);
        assert_at(surface.evaluate(u.end(), v).unwrap(), turned, what);
    }
}

/// Volume and area of `angle` of a turn, by Pappus's theorem. Two caps have the
/// profile's area each.
fn assert_part_measures(
    built: &LayeredBody,
    profile: &Profile,
    moment: f64,
    angle: f64,
    what: &str,
) {
    let body = built.body();
    let area = angle / TAU * swept_area(profile) + 2.0 * profile.outer().area().abs();
    assert_volume_and_error(body, angle * moment, what);
    assert_area(body, area, what);
}

/// A part of a ball: |p - centre| = R on its side, two markers, three edges.
#[test]
fn a_half_circle_as_a_spline_makes_a_part_of_a_sphere() {
    let axis = upright();
    let profile = profile(sphere().curves);
    for angle in ANGLES {
        let built = check_part(&axis, &profile, angle, "sphere");
        let body = built.body();
        assert_eq!(counts(body), [2, 3, 3, 3, 1]);
        let (_, face) = body
            .faces()
            .iter()
            .find(|(_, face)| face.surface().as_any().is::<NurbsSurface>())
            .unwrap();
        let surface = face.surface();
        let [u, v] = [surface.u_domain(), surface.v_domain()];
        let share = |range: ParameterRange, k: u32| {
            (range.start() + range.length() * f64::from(k) / 23.0).min(range.end())
        };
        for (i, j) in (0..=23).flat_map(|i| (0..=23).map(move |j| (i, j))) {
            let p = surface.evaluate(share(u, i), share(v, j)).unwrap();
            assert!(((p - at(0.0, 0.0)).length() - 2.0).abs() < 1e-12, "{p:?}");
        }
        assert_flux(body, angle * 16.0 / 3.0, "sphere");
        assert_part_measures(&built, &profile, 16.0 / 3.0, angle, "sphere");
    }
}

/// Both ways round and about the axis both ways.
#[test]
fn every_outline_with_poles_part_of_the_way() {
    for outline in outlines() {
        for curves in [outline.curves.clone(), backwards(&outline.curves)] {
            for axis in [upright(), upright().reversed()] {
                let profile = profile(curves.clone());
                for angle in [0.3, 4.5] {
                    let what = format!("{} {axis:?} {angle}", outline.name);
                    let built = check_part(&axis, &profile, angle, &what);
                    assert_flux(built.body(), angle * outline.moment, &what);
                    assert_part_measures(&built, &profile, outline.moment, angle, &what);
                }
            }
        }
    }
}

#[test]
fn every_ring_and_wedge_part_of_the_way() {
    for ring in rings().into_iter().chain(wedges()) {
        for curves in [ring.curves.clone(), backwards(&ring.curves)] {
            for axis in [upright(), upright().reversed()] {
                let profile = profile(curves.clone());
                for angle in ANGLES {
                    let what = format!("{} {axis:?} {angle}", ring.name);
                    let built = check_part(&axis, &profile, angle, &what);
                    assert_part_measures(&built, &profile, ring.moment, angle, &what);
                }
            }
        }
    }
}

#[test]
fn every_ring_with_spline_sides_all_the_way() {
    for ring in rings() {
        for curves in [ring.curves.clone(), backwards(&ring.curves)] {
            for axis in [upright(), upright().reversed()] {
                let profile = profile(curves.clone());
                let what = format!("{} {axis:?}", ring.name);
                let built = check_ring(&axis, &profile, &what);
                assert_volume_and_error(built.body(), TAU * ring.moment, &what);
                assert_area(built.body(), swept_area(&profile), &what);
            }
        }
    }
}

/// Up to 90 mm from the origin, and then up to 1 km.
#[test]
fn spline_sides_placed_any_way() {
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    for (seed, reach, tolerance, crease) in [
        (24, 10.0, fine, fine.angular()),
        (27, 100.0, Tolerance::default(), 1e-6),
    ] {
        let mut places = Placements::new(seed, reach, tolerance).unwrap();
        for turn in 0..4 {
            let to = RigidTransform::new(places.general());
            let axis = [upright(), upright().reversed()][turn % 2].moved(&to);
            let shapes = rings().into_iter().map(|ring| (ring, true));
            let shapes = shapes.chain(wedges().into_iter().map(|wedge| (wedge, false)));
            for (shape, clear) in shapes {
                let what = format!("{} at {to:?}", shape.name);
                let curves = shape.curves.iter().map(|curve| placed(curve, &to));
                let profile =
                    Profile::new(curves.collect(), vec![], crease, Tolerance::default()).unwrap();
                check_part(&axis, &profile, 2.0, &what);
                if clear {
                    check_ring(&axis, &profile, &what);
                }
            }
        }
    }
}

#[test]
fn bodies_with_spline_sides_are_saved_and_loaded() {
    let axis = upright().reversed();
    for ring in rings().into_iter().chain(wedges()) {
        let built = axis.solid(&profile(ring.curves), 2.0);
        let loaded = round_trip_unmeasured(built.body(), Tolerance::default());
        assert_volume_and_error(&loaded, 2.0 * ring.moment, ring.name);
    }
    for ring in rings() {
        let built = axis.solid(&profile(ring.curves), TAU);
        let loaded = round_trip_unmeasured(built.body(), Tolerance::default());
        assert_volume_and_error(&loaded, TAU * ring.moment, ring.name);
    }
}

/// From pole to pole, with the ends `near` from the axis.
fn round_side(near: f64) -> Profile {
    profile(vec![
        bezier(&[[near, -1.0], [2.0, -1.0], [2.0, 1.0], [near, 1.0]]),
        line(at(near, 1.0), at(near, -1.0)),
    ])
}

/// In a part turn too an end `<` the linear tolerance from the axis is a pole. At the
/// tolerance the edge beside it sweeps a cylinder.
#[test]
fn a_part_turn_of_a_profile_end_as_far_from_the_axis_as_the_linear_tolerance() {
    let limit = Tolerance::default().linear();
    for near in [0.0, limit / 2.0, limit.next_down(), -0.9 * limit] {
        let built = revolve(&round_side(near), 2.0, Tolerance::default()).unwrap();
        assert_eq!(counts(built.body()), [2, 3, 3, 3, 1], "{near}");
        for (_, vertex) in built.body().vertices().iter() {
            let p = vertex.position();
            assert_eq!((p.x, p.z), (0.0, 0.0));
        }
    }
    for near in [limit, limit.next_up()] {
        // Built since P4-26a, with a thin cylinder beside the spline side.
        let built = revolve(&round_side(near), 2.0, Tolerance::default()).unwrap();
        let checked = built.body().validate_geometry(Tolerance::default());
        checked.unwrap();
        assert_eq!(counts(built.body()), [4, 6, 4, 4, 1], "{near}");
        assert_eq!(cylinder_radii(built.body()), [near]);
        assert_rims(built.body(), 2.0, 2, 2.0, "thin wall");
    }
    let crosses = construct_error(ConstructError::ProfileCrossesAxis);
    assert_eq!(refused(&round_side(-limit), 2.0), crosses);
}

/// A ring corner `<` the linear tolerance from the axis pinches a full turn. A part
/// turn is built either side of that.
#[test]
fn a_corner_between_splines_as_far_from_the_axis_as_the_linear_tolerance() {
    let limit = Tolerance::default().linear();
    let lens = |x: f64| {
        profile(vec![
            bezier(&[[x, 0.0], [3.0, -2.0], [5.0, 0.0]]),
            bezier(&[[5.0, 0.0], [3.0, 2.0], [x, 0.0]]),
        ])
    };
    for x in [0.0, limit / 2.0, limit.next_down()] {
        assert_touches(&refused(&lens(x), TAU), 0);
        check_part(&upright(), &lens(x), 2.0, "on");
    }
    for x in [limit, limit.next_up()] {
        check_ring(&upright(), &lens(x), "off");
        check_part(&upright(), &lens(x), 2.0, "off");
    }
}

#[test]
fn a_part_turn_of_splines_at_the_ends_of_its_range() {
    let profile = profile(vec![teardrop(1.0, 4.0).curve]);
    let error = refused(&profile, TAU.next_down());
    assert!(
        matches!(error, RevolveError::CapsTooClose { corner: 0, .. }),
        "{error:?}"
    );
    let domain = ParameterRange::new(0.0, TAU.next_up()).unwrap();
    let exceeds = construct_error(GeometryError::ExceedsFullTurn { domain });
    assert_eq!(refused(&profile, TAU.next_up()), exceeds);
    for angle in [0.0, -1.0] {
        let invalid = construct_error(ConstructError::InvalidAngle { angle });
        assert_eq!(refused(&profile, angle), invalid);
    }
}

/// Refused until P4-26a, on a part turn as on a full one.
#[test]
fn a_spline_beside_a_cylinder_is_refused_in_a_part_turn_and_in_a_ring() {
    let beside = profile(vec![
        segment([1.0, 0.0], [3.0, 0.0]),
        segment([3.0, 0.0], [3.0, 2.0]),
        bezier(&[[3.0, 2.0], [2.0, 3.0], [1.0, 2.0]]),
        segment([1.0, 2.0], [1.0, 0.0]),
    ]);
    // The rectangle's 8, and the parabola's area of 2/3 about x = 2.
    let moment = 8.0 + 4.0 / 3.0;
    for (angle, expected) in [(1.0, [8, 12, 6, 6, 1]), (TAU, [4, 7, 4, 5, 1])] {
        let built = upright().solid(&beside, angle);
        let what = format!("beside {angle}");
        assert_eq!(counts(built.body()), expected, "{what}");
        assert_eq!(genus(built.body()), usize::from(angle == TAU), "{what}");
        built
            .body()
            .validate_geometry(Tolerance::default())
            .unwrap();
        assert_rims(built.body(), angle, 2, 3.0, &what);
        assert_flux(built.body(), angle * moment, &what);
    }
}

/// A flat base, and a parabola from its rim that ends `end` from the axis, where the
/// line on the axis starts `start` from it.
fn gapped_dome(end: f64, start: f64) -> Vec<ProfileCurve> {
    vec![
        segment([0.0, 0.0], [3.0, 0.0]),
        bezier(&[[3.0, 0.0], [3.0, 2.0], [end, 2.0]]),
        segment([start, 2.0], [0.0, 0.0]),
    ]
}

/// The end of the spline goes on to the axis, and its p-curve on the caps with it, so
/// that rounding cannot take the two p-curves of a cap the tolerance apart.
#[test]
fn a_part_turn_with_a_pole_one_ulp_inside_the_linear_tolerance() {
    let under = Tolerance::default().linear().next_down();
    // x = 3(1 - t^2) and y = 2t(2 - t), and the integral of x^2 / 2 over y.
    let moment = 33.0 / 5.0;
    for (end, start) in [
        (under, 0.0),
        (under, under / 2.0),
        (under, under),
        (-under, 0.0),
        (-under, -under),
    ] {
        let profile = profile(gapped_dome(end, start));
        for angle in ANGLES {
            let what = format!("{end:e} {start:e} {angle}");
            let built = check_part(&upright(), &profile, angle, &what);
            assert_eq!(counts(built.body()), [4, 6, 4, 4, 1], "{what}");
            assert_flux(built.body(), angle * moment, &what);
        }
    }
}

/// A spline that ends the linear tolerance or more from the axis has no pole, also
/// when the next line starts nearer, across a gap. A part turn is then an error.
#[test]
fn a_part_turn_across_a_gap_from_a_spline_to_a_line_beside_the_axis() {
    let limit = Tolerance::default().linear();
    let near = limit / 2.0;
    let loose = Tolerance::new(1e-2, 1e-11).unwrap();
    let square = |end: f64, start: f64| {
        vec![
            bezier(&[[3.0, 0.0], [3.0, 1.0], [end, 1.0]]),
            segment([start, 1.0], [2.0, 1.0]),
            bezier(&[[2.0, 1.0], [2.0, 3.0], [3.0, 0.0]]),
        ]
    };
    let made = |curves, tolerance: Tolerance| {
        Profile::new(curves, vec![], tolerance.angular(), tolerance).unwrap()
    };
    let on_axis = |error: RevolveError| {
        let expected = matches!(
            error,
            RevolveError::Side {
                segment: 2,
                error: ConstructError::ProfileOnAxis,
                ..
            }
        );
        assert!(expected, "{error:?}");
    };
    // Turned a little, the corner comes back within the tolerance of where it was.
    let error = refused(&profile(gapped_dome(limit, near)), 0.3);
    assert!(
        matches!(error, RevolveError::CapsTooClose { corner: 2, .. }),
        "{error:?}"
    );
    for angle in [2.0, PI, 4.5] {
        for end in [limit, limit.next_up(), 1.4 * limit] {
            on_axis(refused(&profile(gapped_dome(end, near)), angle));
            let error = refused(&profile(square(end, near)), angle);
            let short = matches!(
                error,
                RevolveError::Side {
                    segment: 1,
                    error: ConstructError::Geometry(GeometryError::ExtentBelowTolerance {
                        extent
                    }),
                    ..
                } if extent == near
            );
            assert!(short, "{error:?}");
        }

        // A profile made with a looser tolerance has wider gaps.
        on_axis(refused(&made(gapped_dome(5e-3, 0.0), loose), angle));
        let error = refused(&made(gapped_dome(5e-3, 1e-3), loose), angle);
        // The line is a cone, and the gap to it is more than an edge may hold.
        let too_far = matches!(
            error,
            RevolveError::Side {
                segment: 1,
                error: ConstructError::Fit(FitError::PcurveBoundNotMet { .. }),
                ..
            }
        );
        assert!(too_far, "{error:?}");
        let error = refused(&made(square(5e-3, 0.0), loose), angle);
        let no_circle = matches!(
            error,
            RevolveError::Side {
                segment: 1,
                error: ConstructError::Geometry(GeometryError::InvalidDirection),
                ..
            }
        );
        assert!(no_circle, "{error:?}");
        let error = refused(&made(square(5e-3, 1e-3), loose), angle);
        let off = matches!(
            error,
            RevolveError::Invalid { error: GeometricError::Misfit(misfit), .. }
                if misfit.kind == MisfitKind::VertexOffCurve
        );
        assert!(off, "{error:?}");
    }
}
