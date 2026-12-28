//! A spline profile revolved gives a spline surface with `u` round the axis
//! (the turn spline's own parameter, P4-1's `AngleMap`) and `v` along the
//! profile. Oracles: Rodrigues' rotation written in this file, the profile's
//! own points, the half circle and torus equations, and the turn circle's
//! spline from `NurbsCurve::from_circle`.

use geometry::{Circle, Frame, GeometryError, ParameterRange, Point3, Surface, Vector3};
use numeric::Tolerance;
use nurbs::{AngleMap, KnotVector, NurbsCurve, NurbsSurface};
use rcad_construct::{ConstructError, Revolution, RevolvedSurface, revolve_spline};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

type V3 = [f64; 3];

const LINEAR: f64 = 1e-5;

fn tol() -> Tolerance {
    Tolerance::default()
}

fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn scale(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}

fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}

fn unit(a: V3) -> V3 {
    scale(a, 1.0 / norm(a))
}

fn pt(p: Point3) -> V3 {
    [p.x, p.y, p.z]
}

fn point(a: V3) -> Point3 {
    Point3::new(a[0], a[1], a[2])
}

fn vector(a: V3) -> Vector3 {
    Vector3::new(a[0], a[1], a[2])
}

/// `n + 1` values from `start` to `end`, both ends exact.
fn spaced(start: f64, end: f64, n: usize) -> Vec<f64> {
    (0..=n)
        .map(|i| {
            if i == n {
                end
            } else {
                start + (end - start) * i as f64 / n as f64
            }
        })
        .collect()
}

/// Rodrigues' rotation of `p` by `theta` (right hand) about the line through
/// `origin` along the unit vector `axis`. Written here, not taken from the
/// library: it is the oracle.
fn rotate(p: V3, origin: V3, axis: V3, theta: f64) -> V3 {
    let r = sub(p, origin);
    let (s, c) = theta.sin_cos();
    let k = dot(axis, r);
    add(
        origin,
        add(
            add(scale(r, c), scale(cross(axis, r), s)),
            scale(axis, k * (1.0 - c)),
        ),
    )
}

/// The reflection of `p` in the plane through `origin` with unit normal `n`.
fn mirror(p: V3, origin: V3, n: V3) -> V3 {
    sub(p, scale(n, 2.0 * dot(sub(p, origin), n)))
}

#[track_caller]
fn assert_close(actual: V3, expected: V3, error: f64, what: &str) {
    let d = norm(sub(actual, expected));
    assert!(
        d <= error,
        "{what}: {actual:?} is {d:e} from {expected:?}, over {error:e}"
    );
}

#[track_caller]
fn assert_near(actual: f64, expected: f64, error: f64, what: &str) {
    assert!(
        (actual - expected).abs() <= error,
        "{what}: {actual:e} is not {expected:e} within {error:e}"
    );
}

/// xorshift64: the same numbers on every run.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }

    fn between(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.next()
    }
}

/// A rigid motion: a turn about a unit axis through the origin, then a shift.
#[derive(Clone, Copy)]
struct Placement {
    axis: V3,
    turn: f64,
    shift: V3,
}

impl Placement {
    fn point(&self, p: V3) -> V3 {
        add(rotate(p, [0.0; 3], self.axis, self.turn), self.shift)
    }

    fn vector(&self, v: V3) -> V3 {
        rotate(v, [0.0; 3], self.axis, self.turn)
    }
}

fn placements() -> Vec<Placement> {
    vec![
        Placement {
            axis: [0.0, 0.0, 1.0],
            turn: 0.0,
            shift: [0.0; 3],
        },
        Placement {
            axis: unit([1.0, 2.0, 3.0]),
            turn: 0.9,
            shift: [3.0, -2.0, 5.5],
        },
        Placement {
            axis: unit([-1.0, 0.5, 0.2]),
            turn: 2.6,
            shift: [-10.0, 4.0, 0.3],
        },
        Placement {
            axis: [1.0, 0.0, 0.0],
            turn: FRAC_PI_2,
            shift: [0.0; 3],
        },
    ]
}

/// The axis of a placed set-up: it passes through `along` on the base z axis,
/// and the direction handed over is not a unit vector (its length is ignored).
struct World {
    origin: V3,
    direction: V3,
    z: V3,
}

fn world(pl: &Placement, along: f64) -> World {
    let z = unit(pl.vector([0.0, 0.0, 1.0]));
    World {
        origin: pl.point([0.0, 0.0, along]),
        direction: scale(z, 2.5),
        z,
    }
}

const ANGLES: [f64; 8] = [0.1, 0.9, FRAC_PI_2, 1.7, PI, 4.0, 5.5, TAU];

/// Every point of the revolution at `(t, theta)` is the profile's point at `t`
/// turned by `theta` about the axis, within `1e-12 (1 + size)` and the
/// deviation it reports. `t` runs over a dense grid of `domain`, far finer than
/// the knots; `theta` over `[0, angle]`, both ends included.
#[track_caller]
fn assert_turned_profile(
    rev: &Revolution,
    profile: &dyn Fn(f64) -> V3,
    domain: (f64, f64),
    w: &World,
    angle: f64,
    size: f64,
) {
    let surface = rev.surface.as_surface();
    let error = 1e-12 * (1.0 + size) + rev.deviation;
    for t in spaced(domain.0, domain.1, 120) {
        for theta in spaced(0.0, angle, 24) {
            let (u, v) = rev
                .map
                .apply(t, theta)
                .unwrap_or_else(|e| panic!("apply({t}, {theta}) failed: {e:?}"));
            let got = surface.evaluate(u, v).unwrap_or_else(|e| {
                panic!("evaluate({u}, {v}) for t = {t}, theta = {theta}: {e:?}")
            });
            let expected = rotate(profile(t), w.origin, w.z, theta);
            assert_close(
                pt(got),
                expected,
                error,
                &format!("t = {t}, theta = {theta}, angle = {angle}"),
            );
        }
    }
}

fn curve(degree: usize, knots: Vec<f64>, points: &[V3], weights: &[f64]) -> NurbsCurve {
    NurbsCurve::new(
        KnotVector::new(degree, knots).unwrap(),
        points.iter().map(|&q| point(q)).collect(),
        weights.to_vec(),
    )
    .unwrap()
}

/// A rational cubic in the plane `y = 0`, to the right of the z axis, with an
/// interior knot and a domain that does not start at 0.
const BASE_POINTS: [V3; 5] = [
    [1.0, 0.0, 0.5],
    [2.5, 0.0, 1.0],
    [1.8, 0.0, 2.5],
    [3.2, 0.0, 3.0],
    [2.0, 0.0, 4.5],
];
const BASE_WEIGHTS: [f64; 5] = [1.0, 0.7, 1.6, 0.9, 1.2];
const BASE_KNOTS: [f64; 9] = [2.0, 2.0, 2.0, 2.0, 3.5, 5.0, 5.0, 5.0, 5.0];

fn base_profile() -> NurbsCurve {
    curve(3, BASE_KNOTS.to_vec(), &BASE_POINTS, &BASE_WEIGHTS)
}

/// The same curve moved by `pl`: control points moved, knots and weights kept.
fn placed(profile: &NurbsCurve, pl: &Placement) -> NurbsCurve {
    let points: Vec<V3> = profile
        .control_points()
        .iter()
        .map(|&q| pl.point(pt(q)))
        .collect();
    NurbsCurve::new(
        profile.knots().clone(),
        points.iter().map(|&q| point(q)).collect(),
        profile.weights().to_vec(),
    )
    .unwrap()
}

/// The farthest a control point is from the axis origin: the size errors are
/// measured against.
fn size_of(profile: &NurbsCurve, w: &World) -> f64 {
    profile
        .control_points()
        .iter()
        .map(|&q| norm(sub(pt(q), w.origin)))
        .fold(0.0, f64::max)
}

fn revolve(profile: &NurbsCurve, w: &World, angle: f64) -> Revolution {
    revolve_spline(profile, point(w.origin), vector(w.direction), angle, tol())
        .unwrap_or_else(|e| panic!("revolve_spline({angle}) failed: {e:?}"))
}

#[track_caller]
fn surface_of(rev: &Revolution) -> &NurbsSurface {
    match &rev.surface {
        RevolvedSurface::Spline(s) => s,
        other => panic!("expected a spline surface, got {other:?}"),
    }
}

fn turn_circle(angle: f64) -> Circle {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tol(),
    )
    .unwrap();
    Circle::new(frame, 1.0, ParameterRange::new(0.0, angle).unwrap(), tol()).unwrap()
}

fn turn_spline(angle: f64) -> NurbsCurve {
    NurbsCurve::from_circle(&turn_circle(angle)).unwrap()
}

fn on_profile(profile: &NurbsCurve) -> impl Fn(f64) -> V3 + '_ {
    move |t| pt(profile.point_at(t).unwrap())
}

fn domain_of(profile: &NurbsCurve) -> (f64, f64) {
    (profile.domain().start(), profile.domain().end())
}

fn bits(points: &[Point3]) -> Vec<[u64; 3]> {
    points
        .iter()
        .map(|q| [q.x.to_bits(), q.y.to_bits(), q.z.to_bits()])
        .collect()
}

fn bits_of(values: &[f64]) -> Vec<u64> {
    values.iter().map(|x| x.to_bits()).collect()
}

fn next_up(x: f64) -> f64 {
    f64::from_bits(x.to_bits() + 1)
}

// ---------------------------------------------------------------------------
// The main oracle: the profile turned by the angle.
// ---------------------------------------------------------------------------

#[test]
fn every_point_is_the_profile_turned_by_the_angle() {
    let base = base_profile();
    for pl in placements() {
        let profile = placed(&base, &pl);
        let w = world(&pl, -0.7);
        let size = size_of(&profile, &w);
        for angle in ANGLES {
            let rev = revolve(&profile, &w, angle);
            assert!(matches!(rev.surface, RevolvedSurface::Spline(_)));
            assert_eq!(rev.deviation, 0.0);
            assert_turned_profile(
                &rev,
                &on_profile(&profile),
                domain_of(&profile),
                &w,
                angle,
                size,
            );
        }
    }
}

#[test]
fn the_axis_length_and_origin_along_the_axis_do_not_matter_beyond_rounding() {
    let base = base_profile();
    let pl = placements()[1];
    let profile = placed(&base, &pl);
    let w = world(&pl, -0.7);
    let size = size_of(&profile, &w);
    let reference = revolve(&profile, &w, 2.0);
    for (along, length) in [(0.0, 1.0), (7.3, 0.01), (-40.0, 300.0), (1e3, 1.0)] {
        let z = w.z;
        let moved = World {
            origin: add(w.origin, scale(z, along)),
            direction: scale(z, length),
            z,
        };
        let rev = revolve(&profile, &moved, 2.0);
        let error = 1e-12 * (1.0 + size + along.abs());
        let (a, b) = (surface_of(&reference), surface_of(&rev));
        assert_eq!(a.u_knots(), b.u_knots());
        assert_eq!(a.v_knots(), b.v_knots());
        assert_eq!(rev.collapsed, reference.collapsed);
        for u in spaced(a.u_domain().start(), a.u_domain().end(), 12) {
            for v in spaced(a.v_domain().start(), a.v_domain().end(), 12) {
                assert_close(
                    pt(b.evaluate(u, v).unwrap()),
                    pt(a.evaluate(u, v).unwrap()),
                    error,
                    &format!("along = {along}, (u, v) = ({u}, {v})"),
                );
            }
        }
    }
}

#[test]
fn an_offset_from_the_profile_plane_under_the_tolerance_is_revolved_as_given() {
    // Each control point is 4e-6 mm out of the plane y = 0, a different way.
    // Nothing is projected: the point set is the turned curve as it stands.
    let offsets = [4e-6, -3e-6, 2e-6, -4e-6, 1e-6];
    let points: Vec<V3> = BASE_POINTS
        .iter()
        .zip(offsets)
        .map(|(q, e)| [q[0], e, q[2]])
        .collect();
    let profile = curve(3, BASE_KNOTS.to_vec(), &points, &BASE_WEIGHTS);
    let w = world(&placements()[0], 0.0);
    for angle in [1.0, TAU] {
        let rev = revolve(&profile, &w, angle);
        assert_turned_profile(
            &rev,
            &on_profile(&profile),
            domain_of(&profile),
            &w,
            angle,
            5.0,
        );
        let surface = surface_of(&rev);
        let nv = profile.control_points().len();
        assert_eq!(
            bits(&surface.control_points()[..nv]),
            bits(profile.control_points())
        );
    }
}

// ---------------------------------------------------------------------------
// Point-set check: radius and height from the profile, angle from the map.
// ---------------------------------------------------------------------------

#[test]
fn radius_and_height_are_the_profiles_at_v_and_the_angle_is_the_angle_maps_at_u() {
    let base = base_profile();
    for pl in placements() {
        let profile = placed(&base, &pl);
        let w = world(&pl, 1.1);
        let size = size_of(&profile, &w);
        let error = 1e-12 * (1.0 + size);
        for angle in ANGLES {
            let rev = revolve(&profile, &w, angle);
            let surface = surface_of(&rev);
            let map = AngleMap::from_circle(&turn_circle(angle));
            assert_eq!(surface.u_domain().start(), 0.0);
            assert_eq!(surface.u_domain().end(), angle);
            assert_eq!(surface.v_domain(), profile.domain());
            let radial = |q: V3| {
                let h = dot(sub(q, w.origin), w.z);
                (norm(sub(sub(q, w.origin), scale(w.z, h))), h)
            };
            for u in spaced(0.0, angle, 20) {
                let psi = map.angle_at(u).unwrap();
                for v in spaced(profile.domain().start(), profile.domain().end(), 20) {
                    let p = pt(surface.evaluate(u, v).unwrap());
                    let q = pt(profile.point_at(v).unwrap());
                    let ((rp, hp), (rq, hq)) = (radial(p), radial(q));
                    assert_near(rp, rq, error, &format!("radius at ({u}, {v})"));
                    assert_near(hp, hq, error, &format!("height at ({u}, {v})"));
                    // The angle, as the point the profile reaches at psi.
                    assert_close(
                        p,
                        rotate(q, w.origin, w.z, psi),
                        error,
                        &format!("angle {psi} at ({u}, {v}), turn {angle}"),
                    );
                }
            }
        }
    }
}

#[test]
fn the_map_is_the_angle_maps_parameter_and_the_profiles_own() {
    let profile = base_profile();
    let w = world(&placements()[1], 0.0);
    let profile = placed(&profile, &placements()[1]);
    for angle in ANGLES {
        let rev = revolve(&profile, &w, angle);
        let map = AngleMap::from_circle(&turn_circle(angle));
        for theta in spaced(0.0, angle, 17) {
            for t in [2.0, 2.75, 3.5, 4.1, 5.0, -100.0, 1e9] {
                // `t` is not checked, and passes through to `v`.
                assert_eq!(
                    rev.map.apply(t, theta).unwrap(),
                    (map.parameter_at(theta).unwrap(), t),
                    "theta = {theta}, t = {t}, angle = {angle}"
                );
            }
        }
        assert_eq!(rev.map.apply(3.0, 0.0).unwrap().0, 0.0);
        assert_eq!(rev.map.apply(3.0, angle).unwrap().0, angle);
    }
}

#[test]
fn the_map_refuses_an_angle_outside_the_turn() {
    let profile = base_profile();
    let w = world(&placements()[0], 0.0);
    let rev = revolve(&profile, &w, 2.0);
    for bad in [-1e-3, 2.0 + 1e-3, 3.0, -2.0, 1e9] {
        match rev.map.apply(3.0, bad) {
            Err(ConstructError::Geometry(GeometryError::ParameterOutOfDomain {
                parameter,
                domain,
            })) => {
                assert_eq!(parameter, bad);
                assert_eq!((domain.start(), domain.end()), (0.0, 2.0));
            }
            other => panic!("angle {bad}: expected ParameterOutOfDomain, got {other:?}"),
        }
    }
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(
            matches!(
                rev.map.apply(3.0, bad),
                Err(ConstructError::Geometry(
                    GeometryError::ParameterOutOfDomain { .. }
                ))
            ),
            "angle {bad}"
        );
    }
    assert!(rev.map.apply(3.0, 0.0).is_ok());
    assert!(rev.map.apply(3.0, 2.0).is_ok());
}

// ---------------------------------------------------------------------------
// The net: knots, weights, rows.
// ---------------------------------------------------------------------------

#[test]
fn u_knots_are_the_turn_circles_bit_for_bit_and_v_knots_the_profiles() {
    let profile = base_profile();
    let w = world(&placements()[0], 0.0);
    // Both sides of every change in the number of arcs (quarter turns, `<=`).
    let mut angles = ANGLES.to_vec();
    for k in 1..4 {
        let quarter = k as f64 * FRAC_PI_2;
        angles.extend([quarter, next_up(quarter), quarter - 1e-9, quarter + 1e-9]);
    }
    for angle in angles {
        let rev = revolve(&profile, &w, angle);
        let surface = surface_of(&rev);
        let turn = turn_spline(angle);
        assert_eq!(
            bits_of(surface.u_knots().as_slice()),
            bits_of(turn.knots().as_slice()),
            "angle = {angle:?}"
        );
        assert_eq!(surface.u_degree(), 2);
        assert_eq!(surface.v_degree(), profile.degree());
        assert_eq!(
            bits_of(surface.v_knots().as_slice()),
            bits_of(profile.knots().as_slice())
        );
    }
}

#[test]
fn weights_are_the_turn_weights_times_the_profile_weights() {
    let profile = base_profile();
    let w = world(&placements()[0], 0.0);
    let nv = profile.control_points().len();
    for angle in ANGLES {
        let rev = revolve(&profile, &w, angle);
        let surface = surface_of(&rev);
        let turn = turn_spline(angle);
        assert_eq!(
            surface.control_points().len(),
            turn.control_points().len() * nv
        );
        for (i, wc) in turn.weights().iter().enumerate() {
            for (j, wj) in profile.weights().iter().enumerate() {
                assert_eq!(
                    surface.weights()[i * nv + j].to_bits(),
                    (wc * wj).to_bits(),
                    "angle = {angle}, row {i}, column {j}"
                );
            }
        }
    }
}

#[test]
fn row_zero_is_the_profiles_control_points_bit_for_bit_and_the_net_is_the_turned_rows() {
    let base = base_profile();
    for pl in placements() {
        let profile = placed(&base, &pl);
        let w = world(&pl, -0.7);
        let size = size_of(&profile, &w);
        let nv = profile.control_points().len();
        for angle in ANGLES {
            let rev = revolve(&profile, &w, angle);
            let surface = surface_of(&rev);
            assert_eq!(
                bits(&surface.control_points()[..nv]),
                bits(profile.control_points()),
                "angle = {angle}"
            );
            // Q_ij = foot_j + cx_i a_j + cy_i (z x a_j), with (cx_i, cy_i)
            // the turn circle's unit control points.
            let turn = turn_spline(angle);
            for (i, c) in turn.control_points().iter().enumerate() {
                for j in 0..nv {
                    let q = pt(profile.control_points()[j]);
                    let foot = add(w.origin, scale(w.z, dot(sub(q, w.origin), w.z)));
                    let a = sub(q, foot);
                    let expected = add(foot, add(scale(a, c.x), scale(cross(w.z, a), c.y)));
                    assert_close(
                        pt(surface.control_points()[i * nv + j]),
                        expected,
                        1e-12 * (1.0 + size),
                        &format!("angle = {angle}, row {i}, column {j}"),
                    );
                }
            }
            // The row at u = 0 is the profile, as a curve too.
            let first = surface.curve_at_u(surface.u_domain().start()).unwrap();
            let last = surface.curve_at_u(surface.u_domain().end()).unwrap();
            for t in spaced(profile.domain().start(), profile.domain().end(), 50) {
                assert_close(
                    pt(first.point_at(t).unwrap()),
                    pt(profile.point_at(t).unwrap()),
                    1e-12 * (1.0 + size),
                    &format!("curve_at_u(start) at {t}"),
                );
                assert_close(
                    pt(last.point_at(t).unwrap()),
                    rotate(pt(profile.point_at(t).unwrap()), w.origin, w.z, angle),
                    1e-12 * (1.0 + size),
                    &format!("curve_at_u(end) at {t}, angle {angle}"),
                );
            }
        }
    }
}

#[test]
fn a_full_turn_closes_to_rounding() {
    let base = base_profile();
    for pl in placements() {
        let profile = placed(&base, &pl);
        let w = world(&pl, 2.0);
        let size = size_of(&profile, &w);
        let rev = revolve(&profile, &w, TAU);
        let surface = surface_of(&rev);
        let nv = profile.control_points().len();
        let rows = surface.control_points().len() / nv;
        let error = 1e-12 * (1.0 + size);
        for j in 0..nv {
            assert_close(
                pt(surface.control_points()[(rows - 1) * nv + j]),
                pt(surface.control_points()[j]),
                error,
                &format!("last row against first, column {j}"),
            );
        }
        for v in spaced(profile.domain().start(), profile.domain().end(), 40) {
            assert_close(
                pt(surface.evaluate(surface.u_domain().end(), v).unwrap()),
                pt(surface.evaluate(surface.u_domain().start(), v).unwrap()),
                error,
                &format!("the seam at v = {v}"),
            );
        }
    }
}

// ---------------------------------------------------------------------------
// Collapsed sides, and shapes with a known equation.
// ---------------------------------------------------------------------------

/// A half circle in the plane y = 0 with its centre on the z axis at height 2,
/// from the axis at height 2 + r to the axis at height 2 - r.
fn half_circle(pl: &Placement, r: f64) -> (NurbsCurve, [f64; 3]) {
    let centre = pl.point([0.0, 0.0, 2.0]);
    let frame = Frame::new(
        point(centre),
        vector(pl.vector([0.0, 1.0, 0.0])),
        vector(pl.vector([0.0, 0.0, 1.0])),
        tol(),
    )
    .unwrap();
    let circle = Circle::new(frame, r, ParameterRange::new(0.0, PI).unwrap(), tol()).unwrap();
    (NurbsCurve::from_circle(&circle).unwrap(), centre)
}

#[test]
fn a_half_circle_about_a_centre_on_the_axis_is_a_sphere_with_both_ends_collapsed() {
    for pl in placements() {
        let w = world(&pl, 0.0);
        for r in [0.5, 3.0, 40.0] {
            let (profile, centre) = half_circle(&pl, r);
            for angle in ANGLES {
                let rev = revolve(&profile, &w, angle);
                assert_eq!(
                    (rev.collapsed.v_start, rev.collapsed.v_end),
                    (true, true),
                    "r = {r}, angle = {angle}"
                );
                let surface = surface_of(&rev);
                for u in spaced(0.0, angle, 40) {
                    for v in spaced(surface.v_domain().start(), surface.v_domain().end(), 40) {
                        let p = pt(surface.evaluate(u, v).unwrap());
                        assert_near(
                            norm(sub(p, centre)),
                            r,
                            1e-12 * (1.0 + r + 2.0),
                            &format!("r = {r}, angle = {angle}, (u, v) = ({u}, {v})"),
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn a_circle_away_from_the_axis_is_a_torus_with_nothing_collapsed() {
    let (rho_c, r, h_c) = (5.0, 2.0, 1.5);
    for pl in placements() {
        let w = world(&pl, 0.0);
        let frame = Frame::new(
            point(pl.point([rho_c, 0.0, h_c])),
            vector(pl.vector([0.0, 1.0, 0.0])),
            vector(pl.vector([0.0, 0.0, 1.0])),
            tol(),
        )
        .unwrap();
        let circle = Circle::new(frame, r, ParameterRange::FULL_TURN, tol()).unwrap();
        let profile = NurbsCurve::from_circle(&circle).unwrap();
        for angle in ANGLES {
            let rev = revolve(&profile, &w, angle);
            assert_eq!((rev.collapsed.v_start, rev.collapsed.v_end), (false, false));
            let surface = surface_of(&rev);
            for u in spaced(0.0, angle, 30) {
                for v in spaced(0.0, TAU, 30) {
                    let p = sub(pt(surface.evaluate(u, v).unwrap()), w.origin);
                    let height = dot(p, w.z);
                    let radial = norm(sub(p, scale(w.z, height)));
                    assert_near(
                        ((radial - rho_c).powi(2) + (height - h_c).powi(2)).sqrt(),
                        r,
                        1e-11,
                        &format!("torus at ({u}, {v}), angle {angle}"),
                    );
                }
            }
        }
    }
}

#[test]
fn only_an_end_on_the_axis_is_collapsed() {
    let w = world(&placements()[0], 0.0);
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let with_ends = |first_x: f64, last_x: f64| {
        curve(
            2,
            knots.clone(),
            &[[first_x, 0.0, 0.0], [2.0, 0.0, 1.0], [last_x, 0.0, 2.0]],
            &[1.0, 1.0, 1.0],
        )
    };
    // (x of the first control point, x of the last, expected flags). An end
    // well inside the tolerance is collapsed, one well outside is not.
    for (first_x, last_x, expected) in [
        (0.0, 3.0, (true, false)),
        (3.0, 0.0, (false, true)),
        (0.0, 0.0, (true, true)),
        (0.5 * LINEAR, 3.0, (true, false)),
        (3.0, 0.5 * LINEAR, (false, true)),
        (2.0 * LINEAR, 3.0, (false, false)),
        (3.0, 2.0 * LINEAR, (false, false)),
        (1.0, 3.0, (false, false)),
    ] {
        let profile = with_ends(first_x, last_x);
        let rev = revolve(&profile, &w, 1.5);
        assert_eq!(
            (rev.collapsed.v_start, rev.collapsed.v_end),
            expected,
            "ends at x = {first_x:e} and {last_x:e}"
        );
        // Not snapped onto the axis: the u = 0 row stays the profile.
        let surface = surface_of(&rev);
        assert_eq!(
            bits(&surface.control_points()[..3]),
            bits(profile.control_points())
        );
        assert_eq!(rev.deviation, 0.0);
    }
}

// ---------------------------------------------------------------------------
// Properties.
// ---------------------------------------------------------------------------

#[test]
fn a_rigid_motion_of_profile_and_axis_moves_every_point_of_the_surface() {
    let base = base_profile();
    let w0 = world(&placements()[0], -0.7);
    let reference_profile = placed(&base, &placements()[0]);
    for angle in [0.9, PI, TAU] {
        let reference = revolve(&reference_profile, &w0, angle);
        let a = surface_of(&reference);
        for pl in &placements()[1..] {
            let profile = placed(&base, pl);
            let w = world(pl, -0.7);
            let rev = revolve(&profile, &w, angle);
            let b = surface_of(&rev);
            assert_eq!(rev.collapsed, reference.collapsed);
            assert_eq!(a.u_knots(), b.u_knots());
            assert_eq!(a.v_knots(), b.v_knots());
            let error = 1e-12 * (1.0 + size_of(&profile, &w));
            for u in spaced(0.0, angle, 20) {
                for v in spaced(2.0, 5.0, 20) {
                    assert_close(
                        pt(b.evaluate(u, v).unwrap()),
                        pl.point(pt(a.evaluate(u, v).unwrap())),
                        error,
                        &format!("angle = {angle}, (u, v) = ({u}, {v})"),
                    );
                }
            }
        }
    }
}

#[test]
fn a_turn_about_the_reversed_axis_is_the_mirror_image_in_the_profile_plane() {
    let base = base_profile();
    for pl in placements() {
        let profile = placed(&base, &pl);
        let w = world(&pl, 0.4);
        let reversed = World {
            origin: w.origin,
            direction: scale(w.direction, -1.0),
            z: scale(w.z, -1.0),
        };
        // The profile plane holds the axis and the base x direction; its
        // normal is the base y direction.
        let normal = unit(pl.vector([0.0, 1.0, 0.0]));
        let size = size_of(&profile, &w);
        for angle in ANGLES {
            let forward = revolve(&profile, &w, angle);
            let backward = revolve(&profile, &reversed, angle);
            assert_eq!(backward.collapsed, forward.collapsed);
            // Turning about -z is turning the other way about z: the oracle.
            assert_turned_profile(
                &backward,
                &on_profile(&profile),
                domain_of(&profile),
                &reversed,
                angle,
                size,
            );
            let (f, b) = (surface_of(&forward), surface_of(&backward));
            for u in spaced(0.0, angle, 16) {
                for v in spaced(2.0, 5.0, 16) {
                    assert_close(
                        pt(b.evaluate(u, v).unwrap()),
                        mirror(pt(f.evaluate(u, v).unwrap()), w.origin, normal),
                        1e-12 * (1.0 + size),
                        &format!("angle = {angle}, (u, v) = ({u}, {v})"),
                    );
                }
            }
        }
    }
}

#[test]
fn a_turn_split_in_two_covers_the_same_points_as_the_two_turns() {
    let base = base_profile();
    for pl in placements() {
        let profile = placed(&base, &pl);
        let w = world(&pl, 0.4);
        let size = size_of(&profile, &w);
        let error = 1e-12 * (1.0 + size);
        for (a, b) in [(1.3, 2.1), (FRAC_PI_2, FRAC_PI_2), (2.0, 4.0), (0.2, 0.3)] {
            let total = a + b;
            // The second turn starts from the profile turned by `a`.
            let moved_points: Vec<V3> = profile
                .control_points()
                .iter()
                .map(|&q| rotate(pt(q), w.origin, w.z, a))
                .collect();
            let moved = NurbsCurve::new(
                profile.knots().clone(),
                moved_points.iter().map(|&q| point(q)).collect(),
                profile.weights().to_vec(),
            )
            .unwrap();
            let whole = revolve(&profile, &w, total);
            let first = revolve(&profile, &w, a);
            let second = revolve(&moved, &w, b);
            let (whole_map, first_map, second_map) = (
                AngleMap::from_circle(&turn_circle(total)),
                AngleMap::from_circle(&turn_circle(a)),
                AngleMap::from_circle(&turn_circle(b)),
            );
            let (sw, s1, s2) = (surface_of(&whole), surface_of(&first), surface_of(&second));
            // Every point of the pieces is a point of the whole, at the
            // same v and the angle the piece's u stands for.
            for v in spaced(2.0, 5.0, 14) {
                for u in spaced(0.0, a, 14) {
                    let psi = first_map.angle_at(u).unwrap();
                    let u_whole = whole_map.parameter_at(psi).unwrap();
                    assert_close(
                        pt(sw.evaluate(u_whole, v).unwrap()),
                        pt(s1.evaluate(u, v).unwrap()),
                        error,
                        &format!("first turn, (a, b) = ({a}, {b}), (u, v) = ({u}, {v})"),
                    );
                }
                for u in spaced(0.0, b, 14) {
                    let psi = (a + second_map.angle_at(u).unwrap()).min(total);
                    let u_whole = whole_map.parameter_at(psi).unwrap();
                    assert_close(
                        pt(sw.evaluate(u_whole, v).unwrap()),
                        pt(s2.evaluate(u, v).unwrap()),
                        error,
                        &format!("second turn, (a, b) = ({a}, {b}), (u, v) = ({u}, {v})"),
                    );
                }
            }
            // And the whole is covered by them: its points at angles up to
            // `a` are on the first, the rest on the second.
            for t in spaced(2.0, 5.0, 10) {
                for theta in spaced(0.0, total, 30) {
                    let (u, v) = whole.map.apply(t, theta).unwrap();
                    let p = pt(sw.evaluate(u, v).unwrap());
                    let (piece, local) = if theta <= a {
                        (&first, theta)
                    } else {
                        (&second, (theta - a).min(b))
                    };
                    let (pu, pv) = piece.map.apply(t, local).unwrap();
                    assert_close(
                        pt(piece.surface.as_surface().evaluate(pu, pv).unwrap()),
                        p,
                        error,
                        &format!("whole at (t, theta) = ({t}, {theta}), (a, b) = ({a}, {b})"),
                    );
                }
            }
        }
    }
}

#[test]
fn profiles_from_a_millimetre_thousandth_to_a_hundred_metres_from_the_axis() {
    for s in [1e-3, 1e-2, 1.0, 1e2, 1e5] {
        let points: Vec<V3> = BASE_POINTS.iter().map(|&q| scale(q, s)).collect();
        let profile = curve(3, BASE_KNOTS.to_vec(), &points, &BASE_WEIGHTS);
        for pl in placements() {
            // Moves of the profile are in units of s, so everything is
            // relative; the axis origin is far along the axis too.
            let pl = Placement {
                shift: scale(pl.shift, s),
                ..pl
            };
            let profile = placed(&profile, &pl);
            let w = world(&pl, -40.0 * s);
            let size = size_of(&profile, &w);
            for angle in [0.4, 2.0, PI, TAU] {
                let rev = revolve(&profile, &w, angle);
                let surface = surface_of(&rev);
                assert_turned_profile(
                    &rev,
                    &on_profile(&profile),
                    domain_of(&profile),
                    &w,
                    angle,
                    size,
                );
                // Row zero is still the profile, bit for bit, at every scale.
                assert_eq!(
                    bits(&surface.control_points()[..5]),
                    bits(profile.control_points()),
                    "s = {s}"
                );
            }
        }
    }
}

fn random_profile(rng: &mut Rng) -> NurbsCurve {
    let n = 3 + (rng.next() * 5.0) as usize;
    let max_degree = (n - 1).min(3);
    let degree = (1 + (rng.next() * max_degree as f64) as usize).min(max_degree);
    let (t0, t1) = {
        let a = rng.between(-3.0, 3.0);
        (a, a + rng.between(0.5, 6.0))
    };
    let interior = n - degree - 1;
    let mut knots = vec![t0; degree + 1];
    for k in 1..=interior {
        let share = (k as f64 + rng.between(-0.4, 0.4)) / (interior + 1) as f64;
        knots.push(t0 + (t1 - t0) * share);
    }
    knots.extend(vec![t1; degree + 1]);
    let points: Vec<V3> = (0..n)
        .map(|_| [rng.between(0.3, 6.0), 0.0, rng.between(-5.0, 5.0)])
        .collect();
    let weights: Vec<f64> = (0..n).map(|_| rng.between(0.2, 3.0)).collect();
    curve(degree, knots, &points, &weights)
}

#[test]
fn random_weighted_splines_from_a_fixed_seed() {
    let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
    for case in 0..60 {
        let profile = random_profile(&mut rng);
        let pl = Placement {
            axis: unit([
                rng.between(-1.0, 1.0),
                rng.between(-1.0, 1.0),
                rng.between(-1.0, 1.0) + 0.1,
            ]),
            turn: rng.between(0.0, TAU),
            shift: [
                rng.between(-20.0, 20.0),
                rng.between(-20.0, 20.0),
                rng.between(-20.0, 20.0),
            ],
        };
        let profile = placed(&profile, &pl);
        let w = World {
            origin: pl.point([0.0, 0.0, rng.between(-8.0, 8.0)]),
            direction: scale(unit(pl.vector([0.0, 0.0, 1.0])), rng.between(0.3, 7.0)),
            z: unit(pl.vector([0.0, 0.0, 1.0])),
        };
        let angle = [rng.between(0.05, TAU), TAU, FRAC_PI_2, PI][case % 4];
        let rev = revolve(&profile, &w, angle);
        let surface = surface_of(&rev);
        let nv = profile.control_points().len();
        let size = size_of(&profile, &w);
        assert_turned_profile(
            &rev,
            &on_profile(&profile),
            domain_of(&profile),
            &w,
            angle,
            size,
        );
        assert_eq!(
            bits(&surface.control_points()[..nv]),
            bits(profile.control_points()),
            "case {case}"
        );
        let turn = turn_spline(angle);
        assert_eq!(
            bits_of(surface.u_knots().as_slice()),
            bits_of(turn.knots().as_slice()),
            "case {case}"
        );
        for (i, wc) in turn.weights().iter().enumerate() {
            for (j, wj) in profile.weights().iter().enumerate() {
                assert_eq!(
                    surface.weights()[i * nv + j].to_bits(),
                    (wc * wj).to_bits(),
                    "case {case}"
                );
            }
        }
    }
}
