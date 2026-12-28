//! A line revolved gives a `Cylinder` when it is parallel to the axis, a
//! `Plane` when it is perpendicular to it, and a `Cone` otherwise. Oracles:
//! Rodrigues' rotation written in this file, the cone equation, the swept
//! sector's bounding box worked out here, and the line's own points.

use geometry::{
    Circle, Cone, Curve, Frame, GeometryError, Line, ParameterRange, Point3, Surface, Vector3,
};
use numeric::Tolerance;
use nurbs::{AngleMap, NurbsCurve};
use rcad_construct::{ConstructError, Revolution, RevolvedSurface, revolve_line, revolve_spline};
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

fn vec3(v: Vector3) -> V3 {
    [v.x, v.y, v.z]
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

#[derive(Clone, Copy, PartialEq, Debug)]
enum Kind {
    Cylinder,
    Plane,
    Cone,
}

/// A line in the plane `y = 0`, about the z axis through the origin.
#[derive(Clone, Copy)]
struct Case {
    name: &'static str,
    kind: Kind,
    origin: V3,
    direction: V3,
    domain: (f64, f64),
}

const SQRT_13: f64 = 3.605_551_275_463_989_4;

fn cases() -> Vec<Case> {
    let c = |name, kind, origin, direction: V3, domain| Case {
        name,
        kind,
        origin,
        direction: unit(direction),
        domain,
    };
    vec![
        c(
            "cylinder up",
            Kind::Cylinder,
            [2.0, 0.0, 1.0],
            [0.0, 0.0, 1.0],
            (0.5, 4.5),
        ),
        c(
            "cylinder against the axis",
            Kind::Cylinder,
            [2.0, 0.0, 6.0],
            [0.0, 0.0, -1.0],
            (0.5, 4.5),
        ),
        c(
            "plane outwards",
            Kind::Plane,
            [1.5, 0.0, 2.0],
            [1.0, 0.0, 0.0],
            (0.0, 3.5),
        ),
        c(
            "plane inwards",
            Kind::Plane,
            [6.0, 0.0, 2.0],
            [-1.0, 0.0, 0.0],
            (1.0, 3.0),
        ),
        c(
            "plane from the axis",
            Kind::Plane,
            [0.0, 0.0, 2.0],
            [1.0, 0.0, 0.0],
            (0.0, 3.0),
        ),
        c(
            "plane to the axis",
            Kind::Plane,
            [4.0, 0.0, 2.0],
            [-1.0, 0.0, 0.0],
            (0.0, 4.0),
        ),
        c(
            "cone from its apex",
            Kind::Cone,
            [0.0, 0.0, 1.0],
            [3.0, 0.0, 4.0],
            (0.0, 5.0),
        ),
        c(
            "cone to its apex",
            Kind::Cone,
            [3.0, 0.0, 5.0],
            [-3.0, 0.0, -4.0],
            (0.0, 5.0),
        ),
        c(
            "frustum widening up",
            Kind::Cone,
            [2.0, 0.0, 0.0],
            [2.0, 0.0, 3.0],
            (2.0, 2.0 + SQRT_13),
        ),
        c(
            "frustum widening down",
            Kind::Cone,
            [1.0, 0.0, 5.0],
            [1.0, 0.0, -2.0],
            (0.0, 3.0),
        ),
    ]
}

fn make_line(case: &Case, pl: &Placement) -> Line {
    Line::new(
        point(pl.point(case.origin)),
        vector(pl.vector(case.direction)),
        ParameterRange::new(case.domain.0, case.domain.1).unwrap(),
        tol(),
    )
    .unwrap()
}

fn on_line(line: &Line) -> impl Fn(f64) -> V3 + '_ {
    move |t| pt(line.evaluate(t).unwrap())
}

fn domain_of(line: &Line) -> (f64, f64) {
    (line.domain().start(), line.domain().end())
}

fn size_of(line: &Line, w: &World) -> f64 {
    let (a, b) = domain_of(line);
    [a, b]
        .into_iter()
        .map(|t| norm(sub(pt(line.evaluate(t).unwrap()), w.origin)))
        .fold(0.0, f64::max)
}

fn revolve(line: &Line, w: &World, angle: f64) -> Revolution {
    revolve_line(line, point(w.origin), vector(w.direction), angle, tol())
        .unwrap_or_else(|e| panic!("revolve_line({angle}) failed: {e:?}"))
}

fn kind_of(rev: &Revolution) -> Kind {
    match rev.surface {
        RevolvedSurface::Cylinder(_) => Kind::Cylinder,
        RevolvedSurface::Plane(_) => Kind::Plane,
        RevolvedSurface::Cone(_) => Kind::Cone,
        ref other => panic!("a line turned into {other:?}"),
    }
}

#[track_caller]
fn cone_of(rev: &Revolution) -> &Cone {
    match &rev.surface {
        RevolvedSurface::Cone(cone) => cone,
        other => panic!("expected a Cone, got {other:?}"),
    }
}

/// The surface's point for the profile's point at `t` turned by `theta`.
fn at(rev: &Revolution, t: f64, theta: f64) -> V3 {
    let (u, v) = rev.map.apply(t, theta).unwrap();
    pt(rev.surface.as_surface().evaluate(u, v).unwrap())
}

fn radial_of(q: V3, w: &World) -> (V3, f64) {
    let h = dot(sub(q, w.origin), w.z);
    (sub(sub(q, w.origin), scale(w.z, h)), h)
}

fn bits_of(values: &[f64]) -> Vec<u64> {
    values.iter().map(|x| x.to_bits()).collect()
}

fn turn_spline(angle: f64) -> NurbsCurve {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tol(),
    )
    .unwrap();
    let circle = Circle::new(frame, 1.0, ParameterRange::new(0.0, angle).unwrap(), tol()).unwrap();
    NurbsCurve::from_circle(&circle).unwrap()
}

fn angle_map(angle: f64) -> AngleMap {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tol(),
    )
    .unwrap();
    AngleMap::from_circle(
        &Circle::new(frame, 1.0, ParameterRange::new(0.0, angle).unwrap(), tol()).unwrap(),
    )
}

// ---------------------------------------------------------------------------
// The main oracle, and the kind of surface.
// ---------------------------------------------------------------------------

#[test]
fn the_kind_follows_the_angle_to_the_axis() {
    for case in cases() {
        for pl in placements() {
            let line = make_line(&case, &pl);
            let w = world(&pl, -0.7);
            let rev = revolve(&line, &w, 2.0);
            assert_eq!(kind_of(&rev), case.kind, "{}", case.name);
            // A line exactly parallel or perpendicular has no deviation. A
            // turned one has the rounding of the turn, far under the tolerance.
            if pl.turn == 0.0 || case.kind == Kind::Cone {
                assert_eq!(rev.deviation, 0.0, "{}", case.name);
            } else {
                assert!(rev.deviation < 1e-13, "{}: {:e}", case.name, rev.deviation);
            }
        }
    }
}

#[test]
fn every_point_is_the_line_turned_by_the_angle() {
    for case in cases() {
        for pl in placements() {
            let line = make_line(&case, &pl);
            let w = world(&pl, -0.7);
            let size = size_of(&line, &w);
            for angle in ANGLES {
                let rev = revolve(&line, &w, angle);
                assert_turned_profile(&rev, &on_line(&line), domain_of(&line), &w, angle, size);
            }
        }
    }
}

#[test]
fn a_line_within_the_angular_tolerance_is_revolved_with_the_deviation_it_took() {
    let eps = 1e-12; // under the default angular tolerance, 1e-11 rad
    let cylinder = Case {
        name: "tilted cylinder",
        kind: Kind::Cylinder,
        origin: [2.0, 0.0, 1.0],
        direction: unit([eps, 0.0, 1.0]),
        domain: (0.5, 7.5),
    };
    let plane = Case {
        name: "tilted plane",
        kind: Kind::Plane,
        origin: [1.5, 0.0, 2.0],
        direction: unit([1.0, 0.0, eps]),
        domain: (0.0, 5.0),
    };
    for pl in placements() {
        let w = world(&pl, 0.3);
        for case in [cylinder, plane] {
            let line = make_line(&case, &pl);
            let d = vec3(line.direction());
            let length = line.domain().length();
            let expected = if case.kind == Kind::Cylinder {
                length * norm(cross(d, w.z))
            } else {
                length * dot(d, w.z).abs()
            };
            for angle in [1.0, TAU] {
                let rev = revolve(&line, &w, angle);
                assert_eq!(kind_of(&rev), case.kind, "{}", case.name);
                assert!(rev.deviation > 0.0 && rev.deviation < 1e-10);
                assert_near(rev.deviation, expected, 1e-2 * expected + 1e-15, case.name);
                assert_turned_profile(&rev, &on_line(&line), domain_of(&line), &w, angle, 10.0);
            }
        }
    }
}

#[test]
fn a_line_a_little_past_the_angular_tolerance_is_a_cone_not_a_cylinder_or_plane() {
    let w = world(&placements()[0], 0.0);
    for eps in [1e-9, 1e-6, 1e-3] {
        for (origin, direction) in [
            ([2.0, 0.0, 1.0], [eps, 0.0, 1.0]),
            ([2.0, 0.0, 6.0], [eps, 0.0, -1.0]),
            ([1.5, 0.0, 2.0], [1.0, 0.0, eps]),
            ([6.0, 0.0, 2.0], [-1.0, 0.0, eps]),
        ] {
            let line = Line::new(
                point(origin),
                vector(direction),
                ParameterRange::new(0.0, 3.0).unwrap(),
                tol(),
            )
            .unwrap();
            let rev = revolve(&line, &w, 2.0);
            assert_eq!(kind_of(&rev), Kind::Cone, "eps = {eps}");
            assert_eq!(rev.deviation, 0.0);
            assert_turned_profile(&rev, &on_line(&line), domain_of(&line), &w, 2.0, 8.0);
        }
    }
}

// ---------------------------------------------------------------------------
// Cylinder.
// ---------------------------------------------------------------------------

#[test]
fn a_cylinder_has_the_starts_radius_the_axis_for_z_and_v_along_the_axis() {
    for case in cases().into_iter().filter(|c| c.kind == Kind::Cylinder) {
        for pl in placements() {
            let line = make_line(&case, &pl);
            let w = world(&pl, -0.7);
            // About the axis and about the reversed axis: z is the axis
            // either way, never flipped to follow the line.
            for sign in [1.0, -1.0] {
                let axis = World {
                    origin: w.origin,
                    direction: scale(w.direction, sign),
                    z: scale(w.z, sign),
                };
                let size = size_of(&line, &axis);
                let d = vec3(line.direction());
                let dz = dot(d, axis.z);
                let t0 = line.domain().start();
                let length = line.domain().length();
                let start = pt(line.evaluate(t0).unwrap());
                let (a, _) = radial_of(start, &axis);
                for angle in [0.7, PI, TAU] {
                    let rev = revolve(&line, &axis, angle);
                    let RevolvedSurface::Cylinder(cylinder) = &rev.surface else {
                        panic!("{}: expected a Cylinder", case.name);
                    };
                    let error = 1e-12 * (1.0 + size);
                    assert_near(cylinder.radius(), norm(a), error, "radius");
                    let f = cylinder.frame();
                    assert_close(vec3(f.z_axis()), axis.z, 8.0 * f64::EPSILON, "frame z");
                    assert_close(vec3(f.x_axis()), unit(a), 1e-12, "frame x");
                    let foot = add(
                        axis.origin,
                        scale(axis.z, dot(sub(start, axis.origin), axis.z)),
                    );
                    assert_close(pt(f.origin()), foot, error, "frame origin");
                    assert_eq!(cylinder.u_domain().start(), 0.0);
                    assert_eq!(cylinder.u_domain().end(), angle);
                    // v runs from 0 to (d.z) L, whichever way round.
                    let (lo, hi) = (cylinder.v_domain().start(), cylinder.v_domain().end());
                    assert_near(lo, (dz * length).min(0.0), error, "v start");
                    assert_near(hi, (dz * length).max(0.0), error, "v end");
                    assert_eq!((rev.collapsed.v_start, rev.collapsed.v_end), (false, false));
                    for t in spaced(t0, line.domain().end(), 9) {
                        for theta in spaced(0.0, angle, 9) {
                            let (u, v) = rev.map.apply(t, theta).unwrap();
                            assert_near(u, theta, 4.0 * f64::EPSILON * (1.0 + theta), "u");
                            assert_near(v, dz * (t - t0), error, &format!("v at t = {t}"));
                        }
                    }
                    assert_turned_profile(
                        &rev,
                        &on_line(&line),
                        domain_of(&line),
                        &axis,
                        angle,
                        size,
                    );
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Plane.
// ---------------------------------------------------------------------------

/// The bounding box of the annular sector between radii `rho_s` and `rho_e`
/// (both at least 0) and angles `0` to `angle`: corners, and the axes' crossings
/// strictly inside the turn at the outer radius. As `(u range, v range)`.
fn sector_box(rho_s: f64, rho_e: f64, angle: f64) -> ((f64, f64), (f64, f64)) {
    let mut points = vec![];
    for rho in [rho_s, rho_e] {
        for theta in [0.0, angle] {
            points.push((rho * theta.cos(), rho * theta.sin()));
        }
    }
    let outer = rho_s.max(rho_e);
    let mut k = 1usize;
    while (k as f64) * FRAC_PI_2 < angle {
        let (c, s) = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)][k % 4];
        points.push((outer * c, outer * s));
        k += 1;
    }
    let fold = |pick: fn(&(f64, f64)) -> f64| {
        points
            .iter()
            .map(pick)
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                (lo.min(x), hi.max(x))
            })
    };
    (fold(|q| q.0), fold(|q| q.1))
}

#[test]
fn a_plane_has_the_swept_sectors_box_widened_by_the_linear_tolerance() {
    for case in cases().into_iter().filter(|c| c.kind == Kind::Plane) {
        for pl in placements() {
            let line = make_line(&case, &pl);
            let w = world(&pl, -0.7);
            let size = size_of(&line, &w);
            let error = 1e-12 * (1.0 + size);
            let (t0, t1) = domain_of(&line);
            let (start, end) = (
                pt(line.evaluate(t0).unwrap()),
                pt(line.evaluate(t1).unwrap()),
            );
            let (a_start, h_start) = radial_of(start, &w);
            let (a_end, _) = radial_of(end, &w);
            // x is the radial direction of the end farther from the axis,
            // the start on a tie; the origin is the start's foot.
            let far = if norm(a_end) > norm(a_start) {
                a_end
            } else {
                a_start
            };
            let x = unit(far);
            let y = cross(w.z, x);
            let foot = add(w.origin, scale(w.z, h_start));
            let rho = |t: f64| dot(sub(pt(line.evaluate(t).unwrap()), foot), x);
            for angle in [0.3, FRAC_PI_2, 2.0, 3.0, PI, 3.5, 4.8, 5.0, TAU] {
                let rev = revolve(&line, &w, angle);
                let RevolvedSurface::Plane(plane) = &rev.surface else {
                    panic!("{}: expected a Plane", case.name);
                };
                let f = plane.frame();
                assert_close(pt(f.origin()), foot, error, "frame origin");
                assert_close(vec3(f.z_axis()), w.z, 8.0 * f64::EPSILON, "frame z");
                assert_close(vec3(f.x_axis()), x, 1e-12, "frame x");
                assert_close(vec3(f.y_axis()), y, 1e-12, "frame y");
                let ((u0, u1), (v0, v1)) = sector_box(rho(t0), rho(t1), angle);
                let what = format!("{}, angle {angle}", case.name);
                assert_near(
                    plane.u_domain().start(),
                    u0 - LINEAR,
                    error,
                    &format!("u start, {what}"),
                );
                assert_near(
                    plane.u_domain().end(),
                    u1 + LINEAR,
                    error,
                    &format!("u end, {what}"),
                );
                assert_near(
                    plane.v_domain().start(),
                    v0 - LINEAR,
                    error,
                    &format!("v start, {what}"),
                );
                assert_near(
                    plane.v_domain().end(),
                    v1 + LINEAR,
                    error,
                    &format!("v end, {what}"),
                );
                assert_eq!((rev.collapsed.v_start, rev.collapsed.v_end), (false, false));
                assert!(rev.deviation < 1e-13);
                // The map is polar, and every swept point is inside the domain.
                for t in spaced(t0, t1, 24) {
                    for theta in spaced(0.0, angle, 24) {
                        let (u, v) = rev.map.apply(t, theta).unwrap();
                        let r = rho(t);
                        assert_near(u, r * theta.cos(), error, &format!("u, {what}"));
                        assert_near(v, r * theta.sin(), error, &format!("v, {what}"));
                        assert!(
                            u >= plane.u_domain().start() && u <= plane.u_domain().end(),
                            "u = {u} outside {:?}, {what}",
                            plane.u_domain()
                        );
                        assert!(
                            v >= plane.v_domain().start() && v <= plane.v_domain().end(),
                            "v = {v} outside {:?}, {what}",
                            plane.v_domain()
                        );
                    }
                }
                assert_turned_profile(&rev, &on_line(&line), domain_of(&line), &w, angle, size);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Cone.
// ---------------------------------------------------------------------------

#[test]
fn a_cone_satisfies_the_cone_equation_and_collapses_only_at_the_apex() {
    for case in cases().into_iter().filter(|c| c.kind == Kind::Cone) {
        for pl in placements() {
            let line = make_line(&case, &pl);
            let w = world(&pl, -0.7);
            let size = size_of(&line, &w);
            let (t0, t1) = domain_of(&line);
            let (start, end) = (
                pt(line.evaluate(t0).unwrap()),
                pt(line.evaluate(t1).unwrap()),
            );
            let ((a_s, h_s), (a_e, h_e)) = (radial_of(start, &w), radial_of(end, &w));
            let (rho_s, rho_e) = (norm(a_s), norm(a_e));
            // rho = rho_s + slope (h - h_s); the apex is where it is 0.
            let slope = (rho_e - rho_s) / (h_e - h_s);
            let tan_beta = slope.abs();
            let apex = h_s - rho_s / slope;
            let expected_collapsed = (rho_s < LINEAR, rho_e < LINEAR);
            for angle in ANGLES {
                let rev = revolve(&line, &w, angle);
                assert_eq!(
                    (rev.collapsed.v_start, rev.collapsed.v_end),
                    expected_collapsed,
                    "{}, angle {angle}",
                    case.name
                );
                assert_eq!(rev.deviation, 0.0);
                let surface = cone_of(&rev);
                let (u_range, v_range) = (surface.u_domain(), surface.v_domain());
                assert_near(u_range.length(), angle, 1e-15, case.name);
                for u in spaced(u_range.start(), u_range.end(), 30) {
                    for v in spaced(v_range.start(), v_range.end(), 30) {
                        let p = pt(surface.evaluate(u, v).unwrap());
                        let (a, h) = radial_of(p, &w);
                        assert_near(
                            norm(a),
                            (h - apex).abs() * tan_beta,
                            1e-11 * (1.0 + size),
                            &format!("{}: cone equation at ({u}, {v}), angle {angle}", case.name),
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn a_cone_is_the_turn_spline_by_the_line_spline_with_v_the_lines_parameter() {
    for case in cases().into_iter().filter(|c| c.kind == Kind::Cone) {
        let pl = placements()[1];
        let line = make_line(&case, &pl);
        let w = world(&pl, 0.0);
        let along = NurbsCurve::from_line(&line).unwrap();
        for angle in ANGLES {
            // The spline surface of the same line is the oracle: the cone is
            // the same points.
            let rev =
                revolve_spline(&along, point(w.origin), vector(w.direction), angle, tol()).unwrap();
            let RevolvedSurface::Spline(surface) = &rev.surface else {
                panic!("expected a spline surface");
            };
            let made = revolve(&line, &w, angle);
            let size = size_of(&line, &w);
            let turn = turn_spline(angle);
            assert_eq!(
                bits_of(surface.u_knots().as_slice()),
                bits_of(turn.knots().as_slice())
            );
            assert_eq!(
                bits_of(surface.v_knots().as_slice()),
                bits_of(along.knots().as_slice())
            );
            assert_eq!(surface.v_domain().start(), line.domain().start());
            assert_eq!(surface.v_domain().end(), line.domain().end());
            let map = angle_map(angle);
            let nv = along.control_points().len();
            for (i, wc) in turn.weights().iter().enumerate() {
                for (j, wj) in along.weights().iter().enumerate() {
                    assert_eq!(surface.weights()[i * nv + j].to_bits(), (wc * wj).to_bits());
                }
            }
            for theta in spaced(0.0, angle, 9) {
                for t in spaced(line.domain().start(), line.domain().end(), 5) {
                    assert_eq!(
                        rev.map.apply(t, theta).unwrap(),
                        (map.parameter_at(theta).unwrap(), t)
                    );
                    let there = surface.evaluate(map.parameter_at(theta).unwrap(), t);
                    let what = "the cone and the spline";
                    assert_close(
                        at(&made, t, theta),
                        pt(there.unwrap()),
                        1e-11 * (1.0 + size),
                        what,
                    );
                }
            }
            // Row zero is the line's own control points, bit for bit.
            for (q, e) in surface.control_points()[..nv]
                .iter()
                .zip(along.control_points())
            {
                assert_eq!(
                    [q.x.to_bits(), q.y.to_bits(), q.z.to_bits()],
                    [e.x.to_bits(), e.y.to_bits(), e.z.to_bits()]
                );
            }
        }
    }
}

#[test]
fn the_map_refuses_an_angle_outside_the_turn_for_every_kind() {
    for case in cases() {
        let pl = placements()[0];
        let line = make_line(&case, &pl);
        let w = world(&pl, 0.0);
        let rev = revolve(&line, &w, 2.0);
        for bad in [-1e-3, 2.0 + 1e-3, 5.0, f64::NAN, f64::INFINITY] {
            match rev.map.apply(case.domain.0, bad) {
                Err(ConstructError::Geometry(GeometryError::ParameterOutOfDomain {
                    parameter,
                    domain,
                })) => {
                    assert!(parameter == bad || (parameter.is_nan() && bad.is_nan()));
                    assert_eq!((domain.start(), domain.end()), (0.0, 2.0));
                }
                other => panic!("{}: angle {bad}: got {other:?}", case.name),
            }
        }
        assert!(rev.map.apply(case.domain.0, 0.0).is_ok());
        assert!(rev.map.apply(case.domain.0, 2.0).is_ok());
        // `t` is not checked.
        assert!(rev.map.apply(1e9, 1.0).is_ok());
    }
}

// ---------------------------------------------------------------------------
// Properties.
// ---------------------------------------------------------------------------

#[test]
fn a_rigid_motion_of_profile_and_axis_moves_every_point_of_the_surface() {
    for case in cases() {
        let reference_pl = placements()[0];
        let line0 = make_line(&case, &reference_pl);
        let w0 = world(&reference_pl, -0.7);
        for angle in [0.9, PI, TAU] {
            let reference = revolve(&line0, &w0, angle);
            for pl in &placements()[1..] {
                let line = make_line(&case, pl);
                let w = world(pl, -0.7);
                let rev = revolve(&line, &w, angle);
                assert_eq!(kind_of(&rev), kind_of(&reference));
                assert_eq!(rev.collapsed, reference.collapsed);
                let error = 1e-12 * (1.0 + size_of(&line, &w)) + 2.0 * rev.deviation;
                for t in spaced(case.domain.0, case.domain.1, 10) {
                    for theta in spaced(0.0, angle, 10) {
                        assert_close(
                            at(&rev, t, theta),
                            pl.point(at(&reference, t, theta)),
                            error,
                            &format!("{}, t = {t}, theta = {theta}", case.name),
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn moving_the_axis_origin_along_the_axis_changes_nothing_beyond_rounding() {
    for case in cases() {
        let pl = placements()[1];
        let line = make_line(&case, &pl);
        let w = world(&pl, -0.7);
        let size = size_of(&line, &w);
        let reference = revolve(&line, &w, 2.5);
        for (along, length) in [(0.0, 1.0), (7.3, 0.01), (-40.0, 300.0)] {
            let moved = World {
                origin: add(w.origin, scale(w.z, along)),
                direction: scale(w.z, length),
                z: w.z,
            };
            let rev = revolve(&line, &moved, 2.5);
            assert_eq!(kind_of(&rev), kind_of(&reference));
            assert_eq!(rev.collapsed, reference.collapsed);
            let error = 1e-12 * (1.0 + size + along.abs());
            for t in spaced(case.domain.0, case.domain.1, 10) {
                for theta in spaced(0.0, 2.5, 10) {
                    assert_close(
                        at(&rev, t, theta),
                        at(&reference, t, theta),
                        error,
                        &format!("{}, along = {along}, t = {t}, theta = {theta}", case.name),
                    );
                }
            }
        }
    }
}

#[test]
fn a_turn_about_the_reversed_axis_is_the_mirror_image_in_the_profile_plane() {
    for case in cases() {
        for pl in placements() {
            let line = make_line(&case, &pl);
            let w = world(&pl, 0.4);
            let reversed = World {
                origin: w.origin,
                direction: scale(w.direction, -1.0),
                z: scale(w.z, -1.0),
            };
            let normal = unit(pl.vector([0.0, 1.0, 0.0]));
            let size = size_of(&line, &w);
            for angle in ANGLES {
                let forward = revolve(&line, &w, angle);
                let backward = revolve(&line, &reversed, angle);
                assert_eq!(kind_of(&backward), kind_of(&forward), "{}", case.name);
                assert_eq!(backward.collapsed, forward.collapsed);
                assert_turned_profile(
                    &backward,
                    &on_line(&line),
                    domain_of(&line),
                    &reversed,
                    angle,
                    size,
                );
                for t in spaced(case.domain.0, case.domain.1, 8) {
                    for theta in spaced(0.0, angle, 8) {
                        assert_close(
                            at(&backward, t, theta),
                            mirror(at(&forward, t, theta), w.origin, normal),
                            1e-12 * (1.0 + size),
                            &format!("{}, t = {t}, theta = {theta}", case.name),
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn a_turn_split_in_two_covers_the_same_points_as_the_two_turns() {
    for case in cases() {
        for pl in placements() {
            let line = make_line(&case, &pl);
            let w = world(&pl, 0.4);
            let size = size_of(&line, &w);
            for (a, b) in [(1.3, 2.1), (FRAC_PI_2, FRAC_PI_2), (2.0, 4.0)] {
                // The second turn starts from the line turned by `a`.
                let turned = Line::new(
                    point(rotate(pt(line.origin()), w.origin, w.z, a)),
                    vector(rotate(vec3(line.direction()), [0.0; 3], w.z, a)),
                    line.domain(),
                    tol(),
                )
                .unwrap();
                let whole = revolve(&line, &w, a + b);
                let first = revolve(&line, &w, a);
                let second = revolve(&turned, &w, b);
                let error =
                    1e-12 * (1.0 + size) + whole.deviation + first.deviation + second.deviation;
                for t in spaced(case.domain.0, case.domain.1, 8) {
                    for theta in spaced(0.0, a + b, 30) {
                        let (piece, local) = if theta <= a {
                            (&first, theta)
                        } else {
                            (&second, (theta - a).min(b))
                        };
                        assert_close(
                            at(piece, t, local),
                            at(&whole, t, theta),
                            error,
                            &format!(
                                "{}, (a, b) = ({a}, {b}), t = {t}, theta = {theta}",
                                case.name
                            ),
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn lines_a_thousandth_of_a_millimetre_to_a_hundred_metres_from_the_axis() {
    for s in [1e-3, 1e-2, 1.0, 1e2, 1e5] {
        for case in cases() {
            let scaled = Case {
                origin: scale(case.origin, s),
                domain: (case.domain.0 * s, case.domain.1 * s),
                ..case
            };
            for pl in placements() {
                let pl = Placement {
                    shift: scale(pl.shift, s),
                    ..pl
                };
                let line = make_line(&scaled, &pl);
                let w = world(&pl, -40.0 * s);
                let size = size_of(&line, &w);
                for angle in [0.4, 2.0, PI, TAU] {
                    let rev = revolve(&line, &w, angle);
                    assert_eq!(kind_of(&rev), case.kind, "{}, s = {s}", case.name);
                    assert_turned_profile(&rev, &on_line(&line), domain_of(&line), &w, angle, size);
                }
            }
        }
    }
}

#[test]
fn random_lines_from_a_fixed_seed() {
    let mut rng = Rng(0xD1B5_4A32_D192_ED03);
    for case in 0..90 {
        let d0 = rng.between(-2.0, 2.0);
        let (kind, origin, direction, length) = match case % 3 {
            0 => {
                let sign = if rng.next() < 0.5 { 1.0 } else { -1.0 };
                (
                    Kind::Cylinder,
                    [rng.between(0.3, 6.0), 0.0, rng.between(-5.0, 5.0)],
                    [0.0, 0.0, sign],
                    rng.between(0.5, 6.0),
                )
            }
            1 => {
                let start = rng.between(0.3, 7.0);
                let end = rng.between(0.0, 7.0);
                let sign = if end >= start { 1.0 } else { -1.0 };
                (
                    Kind::Plane,
                    [start, 0.0, rng.between(-5.0, 5.0)],
                    [sign, 0.0, 0.0],
                    (end - start).abs().max(0.3),
                )
            }
            _ => {
                let (rs, re) = (rng.between(0.2, 5.0), rng.between(0.2, 5.0));
                let (hs, he) = (rng.between(-4.0, 0.0), rng.between(0.5, 4.5));
                let d = unit([re - rs, 0.0, he - hs]);
                (Kind::Cone, [rs, 0.0, hs], d, norm([re - rs, 0.0, he - hs]))
            }
        };
        let direction = unit(direction);
        let c = Case {
            name: "random",
            kind,
            origin: sub(origin, scale(direction, d0)),
            direction,
            domain: (d0, d0 + length),
        };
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
        let line = make_line(&c, &pl);
        let w = World {
            origin: pl.point([0.0, 0.0, rng.between(-8.0, 8.0)]),
            direction: scale(unit(pl.vector([0.0, 0.0, 1.0])), rng.between(0.3, 7.0)),
            z: unit(pl.vector([0.0, 0.0, 1.0])),
        };
        let angle = [rng.between(0.05, TAU), TAU, FRAC_PI_2, PI][case % 4];
        let rev = revolve(&line, &w, angle);
        assert_eq!(kind_of(&rev), kind, "case {case}");
        assert_turned_profile(
            &rev,
            &on_line(&line),
            domain_of(&line),
            &w,
            angle,
            size_of(&line, &w),
        );
    }
}
