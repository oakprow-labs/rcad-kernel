//! An arc revolved gives a `Sphere` when its centre is on the axis and a `Torus`
//! otherwise (P4-27). Oracles: the equation of each surface worked out here, the arc's
//! own points turned by Rodrigues' formula in this file, and the spline surface of
//! P4-8 for the same arc.

use geometry::{
    Circle, Curve, Frame, GeometryError, ParameterRange, Point3, Sphere, Surface, Torus, Vector3,
};
use numeric::Tolerance;
use nurbs::{AngleMap, NurbsCurve};
use rcad_construct::{ConstructError, Revolution, RevolvedSurface, revolve_circle, revolve_spline};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);
const Z: Vector3 = Vector3::new(0.0, 0.0, 1.0);

fn tol() -> Tolerance {
    Tolerance::default()
}

fn limit() -> f64 {
    tol().linear()
}

/// The arc about `(rho, height)` in the plane `y = 0` from one latitude to another:
/// its point at latitude `v` is `radius (cos v, sin v)` from the centre.
fn arc_in(centre: Point3, radius: f64, from: f64, to: f64) -> Circle {
    let x = Vector3::new(1.0, 0.0, 0.0);
    let (normal, domain) = if from < to {
        (Vector3::new(0.0, -1.0, 0.0), (from, to))
    } else {
        (Vector3::new(0.0, 1.0, 0.0), (-from, -to))
    };
    let frame = Frame::new(centre, normal, x, tol()).unwrap();
    let domain = ParameterRange::new(domain.0, domain.1).unwrap();
    Circle::new(frame, radius, domain, tol()).unwrap()
}

fn arc([rho, height]: [f64; 2], radius: f64, from: f64, to: f64) -> Circle {
    arc_in(Point3::new(rho, 0.0, height), radius, from, to)
}

fn turn(circle: &Circle, angle: f64) -> Result<Revolution, ConstructError> {
    revolve_circle(circle, ORIGIN, Z, angle, tol())
}

fn sphere_of(made: &Revolution) -> &Sphere {
    let surface = made.surface.as_surface().as_any().downcast_ref();
    surface.unwrap_or_else(|| panic!("not a sphere: {:?}", made.surface))
}

fn torus_of(made: &Revolution) -> &Torus {
    let surface = made.surface.as_surface().as_any().downcast_ref();
    surface.unwrap_or_else(|| panic!("not a torus: {:?}", made.surface))
}

fn is_sphere(made: &Revolution) -> bool {
    made.surface.as_surface().as_any().is::<Sphere>()
}

fn spaced(domain: ParameterRange, pieces: u32) -> impl Iterator<Item = f64> {
    let at = move |k| domain.start() + domain.length() * f64::from(k) / f64::from(pieces);
    (0..=pieces).map(move |k| at(k).min(domain.end()))
}

/// Rodrigues' formula about the unit vector `z` through `origin`.
fn turned(p: Point3, origin: Point3, z: Vector3, angle: f64) -> Point3 {
    let r = p - origin;
    let (sin, cos) = angle.sin_cos();
    origin + r * cos + z.cross(r) * sin + z * (z.dot(r) * (1.0 - cos))
}

/// The largest distance between a point of the arc and where the map puts it.
fn miss(circle: &Circle, made: &Revolution, origin: Point3, z: Vector3, angle: f64) -> f64 {
    let mut most = 0.0_f64;
    for t in spaced(circle.domain(), 24) {
        let p = circle.evaluate(t).unwrap();
        for theta in [0.0, 0.4 * angle, angle] {
            let (u, v) = made.map.apply(t, theta).unwrap();
            assert_eq!(u, theta);
            let found = made.surface.as_surface().evaluate(u, v).unwrap();
            most = most.max((found - turned(p, origin, z, theta)).length());
        }
    }
    most
}

/// Latitudes of arcs about a centre on the axis, both ways, with and without a pole.
const LATITUDES: [[f64; 2]; 6] = [
    [-FRAC_PI_2, FRAC_PI_2],
    [FRAC_PI_2, -FRAC_PI_2],
    [0.0, FRAC_PI_2],
    [-0.3, -FRAC_PI_2],
    [-0.5, 1.2],
    [1.5, 0.7],
];

#[test]
fn an_arc_about_a_centre_on_the_axis_turns_into_a_sphere() {
    for [from, to] in LATITUDES {
        for radius in [1e-3, 2.0, 5e4] {
            let circle = arc([0.0, 1.5], radius, from, to);
            for angle in [1.0, PI, TAU] {
                let what = format!("{from} {to} {radius} {angle}");
                let made = turn(&circle, angle).unwrap();
                let sphere = sphere_of(&made);
                assert_eq!(sphere.radius(), radius, "{what}");
                assert_eq!(sphere.frame().origin(), Point3::new(0.0, 0.0, 1.5));
                assert_eq!(sphere.frame().z_axis(), Z, "{what}");
                let turn = ParameterRange::new(0.0, angle).unwrap();
                assert_eq!(sphere.u_domain(), turn, "{what}");
                assert_eq!(made.deviation, 0.0, "{what}");
                assert_eq!(made.collapsed.v_start, from.abs() == FRAC_PI_2, "{what}");
                assert_eq!(made.collapsed.v_end, to.abs() == FRAC_PI_2, "{what}");
                for (t, end) in [(circle.domain().start(), from), (circle.domain().end(), to)] {
                    let (_, v) = made.map.apply(t, 0.0).unwrap();
                    assert!((v - end).abs() < 1e-14, "{what}: {v}");
                }
                let off = miss(&circle, &made, ORIGIN, Z, angle);
                assert!(off < 1e-14 * (radius + 100.0), "{what}: {off:e}");
                for u in spaced(sphere.u_domain(), 8) {
                    for v in spaced(sphere.v_domain(), 8) {
                        let p = sphere.evaluate(u, v).unwrap();
                        let found = p.x.hypot(p.y).hypot(p.z - 1.5);
                        let error = 1e-14 * (radius + 100.0);
                        assert!((found - radius).abs() < error, "{what}: {found}");
                    }
                }
            }
        }
    }
}

/// Ring and tube radii with the latitudes of an arc: a whole circle, one across the
/// inner part, and arcs on the outer part, where the tube may reach or pass the ring.
const TUBES: [([f64; 2], [f64; 2]); 7] = [
    ([5.0, 2.0], [0.0, TAU]),
    ([5.0, 2.0], [2.0, 4.5]),
    ([5.0, 2.0], [4.5, 2.0]),
    ([2.0, 2.0], [-1.5, 1.5]),
    ([2.0, 2.0], [FRAC_PI_2, -0.4]),
    ([1.0, 4.0], [-1.0, 1.8]),
    ([1e-3, 4.0], [1.0, 0.0]),
];

#[test]
fn an_arc_about_a_centre_off_the_axis_turns_into_a_torus() {
    for ([ring, tube], [from, to]) in TUBES {
        let circle = arc([ring, -3.0], tube, from, to);
        for angle in [1.0, PI, TAU] {
            let what = format!("{ring} {tube} {from} {to} {angle}");
            let made = turn(&circle, angle).unwrap();
            let torus = torus_of(&made);
            assert_eq!([torus.major_radius(), torus.minor_radius()], [ring, tube]);
            assert_eq!(torus.frame().origin(), Point3::new(0.0, 0.0, -3.0));
            assert_eq!(torus.frame().z_axis(), Z, "{what}");
            assert_eq!(torus.v_domain().length(), (to - from).abs(), "{what}");
            assert_eq!(made.deviation, 0.0, "{what}");
            assert!(!made.collapsed.v_start && !made.collapsed.v_end, "{what}");
            let off = miss(&circle, &made, ORIGIN, Z, angle);
            assert!(off < 1e-13, "{what}: {off:e}");
            for u in spaced(torus.u_domain(), 8) {
                for v in spaced(torus.v_domain(), 8) {
                    let p = torus.evaluate(u, v).unwrap();
                    let found = (p.x.hypot(p.y) - ring).hypot(p.z + 3.0);
                    assert!((found - tube).abs() < 1e-13, "{what}: {found}");
                }
            }
        }
    }
}

#[test]
fn the_surface_is_the_point_set_of_the_spline_that_the_arc_turns_into() {
    let balls = LATITUDES.map(|ends| ([0.0, 2.0], ends));
    for ([ring, radius], [from, to]) in balls.into_iter().chain(TUBES) {
        let circle = arc([ring, 1.0], radius, from, to);
        let curve = NurbsCurve::from_circle(&circle).unwrap();
        let angles = AngleMap::from_circle(&circle);
        let oracle = revolve_spline(&curve, ORIGIN, Z, TAU, tol()).unwrap();
        let surface = oracle.surface.as_surface();
        let made = turn(&circle, TAU).unwrap();
        assert_eq!(is_sphere(&made), ring == 0.0);
        assert_eq!(made.collapsed, oracle.collapsed);
        for u in spaced(surface.u_domain(), 16) {
            for w in spaced(surface.v_domain(), 16) {
                let p = surface.evaluate(u, w).unwrap();
                let theta = p.y.atan2(p.x).rem_euclid(TAU);
                let t = angles.angle_at(w).unwrap();
                let (u, v) = made.map.apply(t, theta).unwrap();
                let found = made.surface.as_surface().evaluate(u, v).unwrap();
                assert!((found - p).length() < 1e-12, "{ring} {radius} {from} {to}");
            }
        }
    }
}

/// A centre less than the linear tolerance from the axis is on it (`<`). At the
/// tolerance the arc is a torus, whose ring radius may be that small.
#[test]
fn a_centre_as_far_from_the_axis_as_the_linear_tolerance() {
    for (centre, ball) in [
        (limit().next_down(), true),
        (-limit().next_down(), true),
        (limit() / 2.0, true),
        (limit(), false),
        (limit().next_up(), false),
    ] {
        for [from, to] in [[-1.0, 1.0], [1.2, -0.3]] {
            let circle = arc([centre, 0.0], 2.0, from, to);
            let made = turn(&circle, TAU).unwrap();
            assert_eq!(is_sphere(&made), ball, "{centre:e}");
            if ball {
                // Through both ends, the sphere is furthest off at the arc's middle.
                let (middle, half) = ((from + to) / 2.0, (from - to).abs() / 2.0);
                let expected = centre.abs() / middle.cos() * (1.0 - half.cos());
                assert!((made.deviation - expected).abs() < 1e-5 * limit());
            } else {
                assert_eq!(torus_of(&made).major_radius(), centre);
                assert_eq!(made.deviation, 0.0);
            }
            let off = miss(&circle, &made, ORIGIN, Z, TAU);
            assert!(off <= made.deviation + 1e-14, "{centre:e}: {off:e}");
        }
    }
}

/// A centre at the linear tolerance or more past the axis leaves the arc on the inner
/// part of its torus.
#[test]
fn a_centre_as_far_past_the_axis_as_the_linear_tolerance() {
    for centre in [-limit(), -limit().next_up(), -1.0] {
        let error = turn(&arc([centre, 0.0], 2.0, -1.0, 1.0), TAU).unwrap_err();
        assert_reaches_axis(&error);
    }
}

/// A bulged side, 3 from the axis at its ends and 4 at its belly, about a centre 1 past
/// the axis. The error's distance is that of the whole tube, not of the arc. The spline
/// of the same arc is turned.
#[test]
fn a_barrel_about_a_centre_past_the_axis_is_refused_however_far_the_arc_is() {
    let up = 0.8_f64.acos();
    let barrel = arc([-1.0, 0.0], 5.0, -up, up);
    let error = turn(&barrel, TAU).unwrap_err();
    let ConstructError::Geometry(GeometryError::TorusReachesAxis { distance }) = error else {
        panic!("{error:?}");
    };
    assert!((distance + 4.0).abs() < 1e-14, "{distance}");
    let spline = NurbsCurve::from_circle(&barrel).unwrap();
    let made = revolve_spline(&spline, ORIGIN, Z, TAU, tol()).unwrap();
    assert!(matches!(made.surface, RevolvedSurface::Spline(_)));
    for t in spaced(spline.domain(), 8) {
        let p = spline.evaluate(t).unwrap();
        assert!((p.x + 1.0).hypot(p.z) - 5.0 < 1e-14 && p.x > 3.0 - 1e-14);
    }
}

#[track_caller]
fn assert_reaches_axis(error: &ConstructError) {
    let reaches = matches!(
        error,
        ConstructError::Geometry(GeometryError::TorusReachesAxis { distance }) if *distance <= limit()
    );
    assert!(reaches, "{error:?}");
}

/// With the centre moved to the axis the sphere still goes through both ends of the
/// arc, so that it meets what is next to the arc in a profile.
#[test]
fn a_sphere_about_a_moved_centre_goes_through_the_ends_of_the_arc() {
    for centre in [-9e-6, 1e-7, 9e-6] {
        for [from, to] in [[-1.0, 1.0], [1.3, 0.2], [0.0, 1.5], [1.5, 1.56]] {
            for radius in [0.01, 2.0, 1e3] {
                let circle = arc([centre, 0.5], radius, from, to);
                let made = turn(&circle, 2.0).unwrap();
                let sphere = sphere_of(&made);
                let what = format!("{centre:e} {from} {to} {radius}");
                assert_eq!(sphere.frame().origin().x, 0.0, "{what}");
                assert!(made.deviation <= centre.abs(), "{what}");
                for t in [circle.domain().start(), circle.domain().end()] {
                    let (_, v) = made.map.apply(t, 0.0).unwrap();
                    let found = sphere.evaluate(0.0, v).unwrap();
                    let off = (found - circle.evaluate(t).unwrap()).length();
                    assert!(off < 1e-15 * (radius + 10.0), "{what}: {off:e}");
                }
                let off = miss(&circle, &made, ORIGIN, Z, 2.0);
                assert!(off <= centre.abs() + 1e-12, "{what}: {off:e}");
            }
        }
    }
}

/// From pole to pole there is no end to go through: the sphere has the arc's radius.
#[test]
fn a_half_circle_about_a_moved_centre_keeps_its_radius() {
    for centre in [
        -limit() * (1.0 - 1e-9),
        limit() / 2.0,
        limit() * (1.0 - 1e-9),
    ] {
        for [from, to] in [[-FRAC_PI_2, FRAC_PI_2], [FRAC_PI_2, -FRAC_PI_2]] {
            let circle = arc([centre, 7.0], 2.0, from, to);
            let made = turn(&circle, TAU).unwrap();
            let sphere = sphere_of(&made);
            assert_eq!(sphere.radius(), 2.0);
            assert!(made.collapsed.v_start && made.collapsed.v_end);
            assert!((made.deviation - centre.abs()).abs() < 1e-15, "{centre:e}");
            let off = miss(&circle, &made, ORIGIN, Z, TAU);
            assert!(off <= made.deviation + 1e-14, "{centre:e}: {off:e}");
        }
    }
}

/// An end less than the linear tolerance from the axis is a pole (`<`), whether the
/// arc stops short of it or goes past.
#[test]
fn an_end_as_far_from_the_axis_as_the_linear_tolerance() {
    let radius = 2.0;
    let short = |distance: f64| (distance / radius).acos();
    for (end, pole) in [
        (short(limit() * (1.0 - 1e-6)), true),
        (short(limit() * (1.0 + 1e-6)), false),
        (short(-limit() * (1.0 - 1e-6)), true),
        (short(limit() / 2.0), true),
    ] {
        for [from, to] in [[0.0, end], [end, 0.0], [0.0, -end]] {
            let circle = arc([0.0, 0.0], radius, from, to);
            let made = turn(&circle, 1.0).unwrap();
            let ends = [made.collapsed.v_start, made.collapsed.v_end];
            assert_eq!(ends, [from, to].map(|v| v != 0.0 && pole), "{from} {to}");
            let sphere = sphere_of(&made);
            assert_eq!(sphere.radius(), radius);
            let v = sphere.v_domain();
            let reaches = v.start() == -FRAC_PI_2 || v.end() == FRAC_PI_2;
            assert_eq!(reaches, pole, "{from} {to}");
            let expected = if pole {
                2.0 * radius * ((end - FRAC_PI_2) / 2.0).sin().abs()
            } else {
                0.0
            };
            assert!((made.deviation - expected).abs() < 1e-14, "{from} {to}");
            let off = miss(&circle, &made, ORIGIN, Z, 1.0);
            assert!(off <= made.deviation + 1e-14, "{from} {to}: {off:e}");
        }
    }
    let past = arc([0.0, 0.0], radius, 0.0, short(-limit() * (1.0 + 1e-6)));
    let error = turn(&past, 1.0).unwrap_err();
    assert_eq!(error, ConstructError::ProfileCrossesAxis);
}

/// An end a little past the axis is the linear tolerance or more from it by being out of
/// the profile's plane as well. It goes on to the pole all the same.
#[test]
fn an_end_past_the_axis_and_out_of_the_plane_goes_on_to_the_pole() {
    let (radius, past, out) = (2.0, 0.5 * limit(), 0.9 * limit());
    let lean = Vector3::new(0.0, out / radius, 1.0).normalized().unwrap();
    let x = Vector3::new(1.0, 0.0, 0.0);
    let frame = Frame::new(ORIGIN, x.cross(lean), x, tol()).unwrap();
    let domain = ParameterRange::new(0.0, (-past / radius).acos()).unwrap();
    let circle = Circle::new(frame, radius, domain, tol()).unwrap();
    let end = circle.evaluate(domain.end()).unwrap();
    assert!(end.x < 0.0 && end.x.hypot(end.y) > limit(), "{end:?}");
    let made = turn(&circle, 1.0).unwrap();
    assert!(!made.collapsed.v_start && made.collapsed.v_end);
    assert_eq!(sphere_of(&made).v_domain().end(), FRAC_PI_2);
    let off = miss(&circle, &made, ORIGIN, Z, 1.0);
    assert!(off <= 1.1 * made.deviation, "{off:e} {:e}", made.deviation);
}

/// A tube as wide as the ring, or wider, on the outer part is a torus. One that gets
/// to the linear tolerance from the axis, or nearer, is refused (`<=`).
#[test]
fn a_tube_as_wide_as_its_ring() {
    let ends = |ring: f64, distance: f64| ((distance - ring) / 2.0).max(-1.0).acos();
    for ring in [2.0_f64, 2.0_f64.next_down(), 2.0_f64.next_up(), 1.0, 0.1] {
        let to = |distance| turn(&arc([ring, 0.0], 2.0, 0.0, ends(ring, distance)), PI);
        for distance in [limit() * (1.0 + 1e-6), 0.01] {
            let made = to(distance).unwrap();
            let torus = torus_of(&made);
            assert_eq!([torus.major_radius(), torus.minor_radius()], [ring, 2.0]);
        }
        for distance in [limit() * (1.0 - 1e-6), 0.0] {
            assert_reaches_axis(&to(distance).unwrap_err());
        }
    }
    // The whole circle has the inner part too.
    assert_reaches_axis(&turn(&arc([2.0, 0.0], 2.0, 0.0, TAU), PI).unwrap_err());
    for (gap, clear) in [(1.0 - 1e-6, false), (1.0 + 1e-6, true)] {
        let made = turn(&arc([2.0 + gap * limit(), 0.0], 2.0, 0.0, TAU), PI);
        assert_eq!(made.is_ok(), clear, "{gap}");
        if let Err(error) = made {
            assert_reaches_axis(&error);
        }
    }
}

/// An axis out of the arc's plane, or leaning across it, by less than the linear
/// tolerance: the arc is judged in that plane, and `deviation` says how far out it is.
#[test]
fn an_arc_a_little_out_of_the_axis_plane_is_judged_in_the_profiles_plane() {
    for (ring, radius, [from, to]) in [
        (0.0, 2.0, [-FRAC_PI_2, FRAC_PI_2]),
        (0.0, 2.0, [1.2, -0.4]),
        (0.0, 0.01, [-0.3, FRAC_PI_2]),
        (3.0, 2.0, [0.0, TAU]),
        (3.0, 0.02, [4.0, 2.0]),
        (1.0, 2.0, [-1.5, 1.5]),
    ] {
        for (offset, lean) in [(4e-6, 0.0), (9.9e-6, 0.0), (0.0, 1e-6), (2e-6, -1.5e-6)] {
            let circle = arc_in(Point3::new(ring, 0.0, 0.0), radius, from, to);
            let origin = Point3::new(0.0, offset, 0.0);
            let z = Vector3::new(0.0, lean, 1.0).normalized().unwrap();
            let what = format!("{ring} {radius} {from} {to} {offset} {lean}");
            let made = revolve_circle(&circle, origin, z, TAU, tol())
                .unwrap_or_else(|error| panic!("{what}: {error}"));
            assert_eq!(is_sphere(&made), ring == 0.0, "{what}");
            assert!(made.deviation < limit(), "{what}: {:e}", made.deviation);
            assert!(made.deviation > 0.0, "{what}");
            let off = miss(&circle, &made, origin, z, TAU);
            assert!(off <= made.deviation + 1e-11, "{what}: {off:e}");
        }
    }
    // The plane goes through the axis and the point farthest from it, so it is the poles
    // that are out of it.
    let circle = arc([0.0, 0.0], 2.0, -FRAC_PI_2, FRAC_PI_2);
    let at = |share: f64| {
        let origin = Point3::new(0.0, share * limit(), 0.0);
        revolve_circle(&circle, origin, Z, 1.0, tol())
    };
    assert!(at(1.0 - 1e-6).unwrap().deviation < limit());
    let refused = Err(ConstructError::ProfileNotInAxisPlane);
    assert_eq!(at(1.0 + 1e-6), refused);
}

/// A very small circle can be tilted far out of the plane and still be within the
/// tolerance of it. There it is narrower than itself, and `deviation` counts that.
#[test]
fn a_small_tilted_circle_is_as_far_off_as_the_deviation_says() {
    let (radius, tilt) = (1.2e-5, 0.6_f64);
    // Tilted about its radius, and started so that a corner of its control polygon is on
    // that radius, and in the plane: it is the one farthest from the axis.
    let normal = Vector3::new(0.0, tilt.cos(), tilt.sin());
    let radial = Vector3::new(1.0, 0.0, 0.0);
    let start = radial + normal.cross(radial);
    let frame = Frame::new(Point3::new(1.0, 0.0, 0.0), normal, start, tol()).unwrap();
    let circle = Circle::new(frame, radius, ParameterRange::FULL_TURN, tol()).unwrap();
    let made = turn(&circle, 1.0).unwrap();
    torus_of(&made);
    let across = radius * tilt.sin();
    let expected = across.hypot(radius * (1.0 - tilt.cos()));
    assert!((made.deviation - expected).abs() < 1e-3 * across);
    // The map also slides a point of it along the torus.
    let off = miss(&circle, &made, ORIGIN, Z, 1.0);
    assert!(off <= 1.1 * made.deviation, "{off:e}");
}

/// xorshift64: the same numbers on every run.
struct Rng(u64);

impl Rng {
    fn between(&mut self, low: f64, high: f64) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        low + (high - low) * ((self.0 >> 11) as f64 / (1_u64 << 53) as f64)
    }
}

/// The point nearest to another of the arc of `radius` about `centre` between two
/// latitudes, in the arc's plane.
fn nearest([rho, height]: [f64; 2], centre: [f64; 2], radius: f64, ends: [f64; 2]) -> [f64; 2] {
    let (x, y) = (rho - centre[0], height - centre[1]);
    let on_arc = |v: f64| [centre[0] + radius * v.cos(), centre[1] + radius * v.sin()];
    let latitude = y.atan2(x);
    if latitude >= ends[0].min(ends[1]) && latitude <= ends[0].max(ends[1]) {
        return on_arc(latitude);
    }
    let [a, b] = ends.map(on_arc);
    let to = |p: [f64; 2]| (rho - p[0]).hypot(height - p[1]);
    if to(a) < to(b) { a } else { b }
}

/// Centres on both sides of the axis and out of its plane by up to the tolerance, and
/// arcs that end up to that short of the axis or past it: no point of the surface is
/// further from the arc than the surface says.
#[test]
fn a_moved_arc_is_as_far_off_as_the_deviation_says() {
    let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
    let mut spheres = 0;
    for case in 0..4000 {
        let radius = 10.0_f64.powf(rng.between(-3.0, 3.0));
        let slack = [0.0, limit()][case % 2] / radius;
        let half = FRAC_PI_2 + rng.between(-slack, slack);
        let from = [-half, rng.between(-1.5, 0.0)][case / 2 % 2];
        let to = [half, rng.between(0.1, 1.5)][case / 4 % 2];
        let ring = rng.between(-1.0, 1.0) * limit();
        let across = rng.between(-0.9, 0.9) * limit();
        let height = rng.between(-5.0, 5.0);
        let ends = [[from, to], [to, from]][case / 8 % 2];
        let circle = arc_in(Point3::new(ring, across, height), radius, ends[0], ends[1]);
        let Ok(made) = turn(&circle, 1.0) else {
            continue;
        };
        spheres += usize::from(is_sphere(&made));
        let surface = made.surface.as_surface();
        for v in spaced(surface.v_domain(), 32) {
            let p = surface.evaluate(0.0, v).unwrap();
            let rho = p.x.hypot(p.y);
            let near = nearest([rho, p.z], [ring, height], radius, ends);
            // Turned, a point of the arc is as far from the axis as it is itself.
            let off = (rho - near[0].hypot(across)).hypot(p.z - near[1]);
            let error = 1e-6 * limit() + 1e-14 * (radius + 10.0);
            assert!(
                off <= made.deviation + error,
                "{case}: {off:e} {:e}",
                made.deviation
            );
        }
        let off = miss(&circle, &made, ORIGIN, Z, 1.0);
        assert!(off < 1.5 * made.deviation + 1e-12, "{case}: {off:e}");
    }
    assert!(spheres > 2000, "{spheres}");
}

/// About a tilted axis a kilometre out, both ways round it.
#[test]
fn an_arc_about_a_tilted_axis_far_from_the_origin() {
    let origin = Point3::new(1e6, -2e6, 5e5);
    let z = Vector3::new(1.0, 2.0, 3.0).normalized().unwrap();
    let out = Vector3::new(3.0, 0.0, -1.0).normalized().unwrap();
    for (ring, radius, domain) in [(0.0, 3.0, (0.0, PI)), (7.0, 3.0, (-1.0, 2.0))] {
        let centre = origin + out * ring + z * 4.0;
        for normal in [z.cross(out), out.cross(z)] {
            let frame = Frame::new(centre, normal, z, tol()).unwrap();
            // From the axis's own direction outwards, or back in from it.
            let outwards = normal.cross(z).dot(out) > 0.0;
            let (from, to) = if outwards || ring > 0.0 {
                domain
            } else {
                (-domain.1, -domain.0)
            };
            let domain = ParameterRange::new(from, to).unwrap();
            let circle = Circle::new(frame, radius, domain, tol()).unwrap();
            for axis in [z, z * -1.0] {
                let made = revolve_circle(&circle, origin, axis, TAU, tol()).unwrap();
                assert_eq!(is_sphere(&made), ring == 0.0);
                assert_eq!(made.deviation, 0.0);
                let off = miss(&circle, &made, origin, axis, TAU);
                assert!(off < 1e-8, "{off:e}");
            }
        }
    }
}

/// The map takes a `t` on the arc only, and gives the ends of the surface for its ends.
#[test]
fn the_map_takes_the_ends_of_the_arc_to_the_ends_of_the_surface() {
    for (ring, [from, to]) in [
        (0.0, [-FRAC_PI_2, FRAC_PI_4]),
        (5.0, [0.1, 0.1 + TAU]),
        (5.0, [3.0, -1.0]),
    ] {
        let circle = arc([ring, 0.0], 2.0, from, to);
        let made = turn(&circle, 1.0).unwrap();
        let v = made.surface.as_surface().v_domain();
        let (start, end) = (circle.domain().start(), circle.domain().end());
        let ends = [start, end].map(|t| made.map.apply(t, 1.0).unwrap().1);
        assert_eq!(
            [ends[0].min(ends[1]), ends[0].max(ends[1])],
            [v.start(), v.end()]
        );
        assert_eq!(ends[0] < ends[1], from < to);
        for t in [start.next_down(), end.next_up(), f64::NAN] {
            let refused = made.map.apply(t, 1.0);
            assert!(matches!(
                refused,
                Err(ConstructError::Geometry(GeometryError::ParameterOutOfDomain { domain, .. }))
                    if domain == circle.domain()
            ));
        }
    }
}
