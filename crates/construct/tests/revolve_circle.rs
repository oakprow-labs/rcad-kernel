//! A circle revolved is a `Sphere` or a `Torus`. The spline surface of the circle's
//! spline is the same point set: there `u` goes round the axis by the turn spline's
//! parameter, `v` along the circle by the circle spline's parameter, which
//! `AngleMap::from_circle(profile)` relates to the circle's angle. Oracles:
//! Rodrigues' rotation written in this file, the torus equation, the circle's own
//! points and `NurbsCurve::from_circle`.

use geometry::{Circle, Curve, Frame, GeometryError, ParameterRange, Point3, Surface, Vector3};
use numeric::Tolerance;
use nurbs::{AngleMap, NurbsCurve, NurbsSurface};
use rcad_construct::{ConstructError, Revolution, RevolvedSurface, revolve_circle, revolve_spline};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

type V3 = [f64; 3];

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

/// A circle in the plane `y = 0`, which holds the z axis: its point at angle
/// `phi` is `centre + radius (cos phi z + sin phi x)`, so its distance from the
/// axis is `centre.x + radius sin phi`.
#[derive(Clone, Copy)]
struct Case {
    name: &'static str,
    centre: V3,
    radius: f64,
    domain: (f64, f64),
    /// The ends on the axis, as `(v_start, v_end)`.
    collapsed: (bool, bool),
}

fn cases() -> Vec<Case> {
    let c = |name, centre, radius, domain, collapsed| Case {
        name,
        centre,
        radius,
        domain,
        collapsed,
    };
    vec![
        c(
            "full torus",
            [5.0, 0.0, 1.5],
            2.0,
            (0.0, TAU),
            (false, false),
        ),
        c(
            "torus arc",
            [4.0, 0.0, -1.0],
            1.5,
            (1.0, 4.5),
            (false, false),
        ),
        c(
            "torus arc from a negative angle",
            [3.0, 0.0, 0.5],
            1.0,
            (-1.0, 2.0),
            (false, false),
        ),
        c(
            "half circle on the axis",
            [0.0, 0.0, 2.0],
            3.0,
            (0.0, PI),
            (true, true),
        ),
        c(
            "quarter from the pole",
            [0.0, 0.0, -1.0],
            2.5,
            (0.0, FRAC_PI_2),
            (true, false),
        ),
        c(
            "quarter to the pole",
            [0.0, 0.0, -1.0],
            2.5,
            (FRAC_PI_2, PI),
            (false, true),
        ),
        c(
            "arc passing 0.05 mm from the axis",
            [1.05, 0.0, 0.0],
            1.0,
            (3.0 * FRAC_PI_2 - 0.5, 3.0 * FRAC_PI_2 + 0.5),
            (false, false),
        ),
    ]
}

fn make_circle(case: &Case, pl: &Placement) -> Circle {
    let frame = Frame::new(
        point(pl.point(case.centre)),
        vector(pl.vector([0.0, 1.0, 0.0])),
        vector(pl.vector([0.0, 0.0, 1.0])),
        tol(),
    )
    .unwrap();
    Circle::new(
        frame,
        case.radius,
        ParameterRange::new(case.domain.0, case.domain.1).unwrap(),
        tol(),
    )
    .unwrap()
}

fn on_circle(circle: &Circle) -> impl Fn(f64) -> V3 + '_ {
    move |t| pt(circle.evaluate(t).unwrap())
}

fn domain_of(circle: &Circle) -> (f64, f64) {
    (circle.domain().start(), circle.domain().end())
}

fn size_of(circle: &Circle, w: &World) -> f64 {
    norm(sub(pt(circle.frame().origin()), w.origin)) + circle.radius()
}

fn revolve(circle: &Circle, w: &World, angle: f64) -> Revolution {
    revolve_circle(circle, point(w.origin), vector(w.direction), angle, tol())
        .unwrap_or_else(|e| panic!("revolve_circle({angle}) failed: {e:?}"))
}

/// The spline surface of the same circle, or `None` for an arc whose corner is past
/// the axis, which is refused as a spline.
fn revolve_as_spline(circle: &Circle, w: &World, angle: f64) -> Option<Revolution> {
    let spline = NurbsCurve::from_circle(circle).unwrap();
    let made = revolve_spline(&spline, point(w.origin), vector(w.direction), angle, tol());
    match made {
        Err(ConstructError::ProfileCrossesAxis) => None,
        made => Some(made.unwrap()),
    }
}

/// The circle revolved, and its spline revolved where that is not refused.
fn both(circle: &Circle, w: &World, angle: f64) -> Vec<Revolution> {
    let made = revolve(circle, w, angle);
    [Some(made), revolve_as_spline(circle, w, angle)]
        .into_iter()
        .flatten()
        .collect()
}

/// A sphere if its centre is on the axis, and a torus otherwise.
#[track_caller]
fn assert_kind(rev: &Revolution, case: &Case) {
    let expected = if case.centre[0] == 0.0 {
        matches!(rev.surface, RevolvedSurface::Sphere(_))
    } else {
        matches!(rev.surface, RevolvedSurface::Torus(_))
    };
    assert!(expected, "{}: {:?}", case.name, rev.surface);
}

#[track_caller]
fn surface_of(rev: &Revolution) -> &NurbsSurface {
    match &rev.surface {
        RevolvedSurface::Spline(s) => s,
        other => panic!("expected a spline surface, got {other:?}"),
    }
}

fn at(rev: &Revolution, t: f64, theta: f64) -> V3 {
    let (u, v) = rev.map.apply(t, theta).unwrap();
    pt(rev.surface.as_surface().evaluate(u, v).unwrap())
}

fn radial_of(q: V3, w: &World) -> (V3, f64) {
    let h = dot(sub(q, w.origin), w.z);
    (sub(sub(q, w.origin), scale(w.z, h)), h)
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

fn bits(points: &[Point3]) -> Vec<[u64; 3]> {
    points
        .iter()
        .map(|q| [q.x.to_bits(), q.y.to_bits(), q.z.to_bits()])
        .collect()
}

fn bits_of(values: &[f64]) -> Vec<u64> {
    values.iter().map(|x| x.to_bits()).collect()
}

// ---------------------------------------------------------------------------
// The main oracle.
// ---------------------------------------------------------------------------

#[test]
fn every_point_is_the_circle_turned_by_the_angle() {
    for case in cases() {
        for pl in placements() {
            let circle = make_circle(&case, &pl);
            let w = world(&pl, -0.7);
            let size = size_of(&circle, &w);
            for angle in ANGLES {
                let rev = revolve(&circle, &w, angle);
                assert_kind(&rev, &case);
                assert_eq!(rev.deviation, 0.0);
                assert_turned_profile(
                    &rev,
                    &on_circle(&circle),
                    domain_of(&circle),
                    &w,
                    angle,
                    size,
                );
            }
        }
    }
}

#[test]
fn the_surface_is_a_torus_or_sphere_with_the_circles_ring_as_its_core() {
    for case in cases() {
        for pl in placements() {
            let circle = make_circle(&case, &pl);
            let w = world(&pl, 1.3);
            let size = size_of(&circle, &w);
            let (ring, h_ring) = radial_of(pt(circle.frame().origin()), &w);
            let rho_c = norm(ring);
            for rev in ANGLES.iter().flat_map(|&angle| both(&circle, &w, angle)) {
                let surface = rev.surface.as_surface();
                let angle = surface.u_domain().end();
                for u in spaced(0.0, angle, 24) {
                    for v in spaced(surface.v_domain().start(), surface.v_domain().end(), 24) {
                        let (a, h) = radial_of(pt(surface.evaluate(u, v).unwrap()), &w);
                        assert_near(
                            ((norm(a) - rho_c).powi(2) + (h - h_ring).powi(2)).sqrt(),
                            case.radius,
                            1e-11 * (1.0 + size),
                            &format!("{} at ({u}, {v}), angle {angle}", case.name),
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn a_half_circle_with_its_centre_on_the_axis_is_a_sphere() {
    let case = cases()[3];
    for pl in placements() {
        let circle = make_circle(&case, &pl);
        let w = world(&pl, 0.0);
        let centre = pt(circle.frame().origin());
        assert_kind(&revolve(&circle, &w, TAU), &case);
        for rev in ANGLES.iter().flat_map(|&angle| both(&circle, &w, angle)) {
            assert_eq!((rev.collapsed.v_start, rev.collapsed.v_end), (true, true));
            let surface = rev.surface.as_surface();
            let angle = surface.u_domain().end();
            for u in spaced(0.0, angle, 40) {
                for v in spaced(surface.v_domain().start(), surface.v_domain().end(), 40) {
                    assert_near(
                        norm(sub(pt(surface.evaluate(u, v).unwrap()), centre)),
                        3.0,
                        1e-12 * 8.0,
                        &format!("angle {angle}, (u, v) = ({u}, {v})"),
                    );
                }
            }
        }
    }
}

#[test]
fn the_ends_on_the_axis_are_the_collapsed_sides() {
    for case in cases() {
        for pl in placements() {
            let circle = make_circle(&case, &pl);
            let w = world(&pl, 0.0);
            for angle in [0.5, PI, TAU] {
                for rev in both(&circle, &w, angle) {
                    assert_eq!(
                        (rev.collapsed.v_start, rev.collapsed.v_end),
                        case.collapsed,
                        "{}, angle {angle}",
                        case.name
                    );
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// v is the circle spline's parameter.
// ---------------------------------------------------------------------------

#[test]
fn v_is_the_circle_splines_parameter_and_the_angle_map_relates_it_to_the_angle() {
    for case in cases() {
        for pl in placements() {
            let circle = make_circle(&case, &pl);
            let w = world(&pl, -0.7);
            let size = size_of(&circle, &w);
            let spline = NurbsCurve::from_circle(&circle).unwrap();
            let map = AngleMap::from_circle(&circle);
            for angle in [0.9, PI, TAU] {
                let made = revolve(&circle, &w, angle);
                let Some(rev) = revolve_as_spline(&circle, &w, angle) else {
                    continue;
                };
                let surface = surface_of(&rev);
                let turn_map = AngleMap::from_circle(&turn_circle(angle));
                assert_eq!(surface.v_domain(), spline.domain());
                assert_eq!(
                    bits_of(surface.v_knots().as_slice()),
                    bits_of(spline.knots().as_slice())
                );
                assert_eq!(surface.v_degree(), spline.degree());
                // Row zero is the circle's spline, bit for bit.
                let nv = spline.control_points().len();
                assert_eq!(
                    bits(&surface.control_points()[..nv]),
                    bits(spline.control_points())
                );
                let first = surface.curve_at_u(0.0).unwrap();
                for t in spaced(circle.domain().start(), circle.domain().end(), 40) {
                    // The circle's angle `t` is at the spline's parameter `v`.
                    let v = map.parameter_at(t).unwrap();
                    let (mu, mv) = rev.map.apply(v, 0.0).unwrap();
                    assert_eq!(mu, 0.0);
                    assert_near(mv, v, 4.0 * f64::EPSILON * (1.0 + v.abs()), "v of apply");
                    for theta in spaced(0.0, angle, 4) {
                        assert_close(
                            at(&made, t, theta),
                            at(&rev, v, theta),
                            1e-12 * (1.0 + size),
                            "the circle and its spline",
                        );
                    }
                    assert_close(
                        pt(first.point_at(v).unwrap()),
                        pt(circle.evaluate(t).unwrap()),
                        1e-12 * (1.0 + size),
                        &format!("{}: u = 0 row at angle {t}", case.name),
                    );
                    assert_close(
                        pt(circle.evaluate(map.angle_at(v).unwrap()).unwrap()),
                        pt(spline.point_at(v).unwrap()),
                        1e-12 * (1.0 + size),
                        &format!("{}: circle at the angle of v = {v}", case.name),
                    );
                }
                for theta in spaced(0.0, angle, 12) {
                    let (mu, _) = rev.map.apply(circle.domain().start(), theta).unwrap();
                    assert_eq!(mu, turn_map.parameter_at(theta).unwrap());
                    let (mu, _) = made.map.apply(circle.domain().start(), theta).unwrap();
                    assert_eq!(mu, theta);
                }
            }
        }
    }
}

#[test]
fn the_net_is_the_turn_spline_by_the_circle_spline() {
    for case in cases() {
        let pl = placements()[1];
        let circle = make_circle(&case, &pl);
        let w = world(&pl, 0.0);
        let spline = NurbsCurve::from_circle(&circle).unwrap();
        let nv = spline.control_points().len();
        for angle in ANGLES {
            let Some(rev) = revolve_as_spline(&circle, &w, angle) else {
                continue;
            };
            let surface = surface_of(&rev);
            let turn = NurbsCurve::from_circle(&turn_circle(angle)).unwrap();
            assert_eq!(
                bits_of(surface.u_knots().as_slice()),
                bits_of(turn.knots().as_slice()),
                "{}, angle {angle:?}",
                case.name
            );
            assert_eq!(surface.u_degree(), 2);
            assert_eq!(
                surface.control_points().len(),
                turn.control_points().len() * nv
            );
            for (i, wc) in turn.weights().iter().enumerate() {
                for (j, wj) in spline.weights().iter().enumerate() {
                    assert_eq!(
                        surface.weights()[i * nv + j].to_bits(),
                        (wc * wj).to_bits(),
                        "{}, row {i}, column {j}",
                        case.name
                    );
                }
            }
        }
    }
}

#[test]
fn a_full_turn_closes_to_rounding() {
    for case in cases() {
        for pl in placements() {
            let circle = make_circle(&case, &pl);
            let w = world(&pl, 0.0);
            let size = size_of(&circle, &w);
            for rev in both(&circle, &w, TAU) {
                let surface = rev.surface.as_surface();
                for v in spaced(surface.v_domain().start(), surface.v_domain().end(), 40) {
                    assert_close(
                        pt(surface.evaluate(TAU, v).unwrap()),
                        pt(surface.evaluate(0.0, v).unwrap()),
                        1e-12 * (1.0 + size),
                        &format!("{}: the seam at v = {v}", case.name),
                    );
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Crossing the axis: the circle is tested exactly, not by its control points.
// ---------------------------------------------------------------------------

#[test]
fn an_arc_whose_interior_crosses_the_axis_is_refused_though_both_ends_are_clear() {
    // Centre 0.9 mm from the axis, radius 1: the nearest point is 0.1 mm past
    // the axis, in the middle of the arc; the ends are 0.0224 mm and more clear.
    let case = Case {
        name: "crossing arc",
        centre: [0.9, 0.0, 0.0],
        radius: 1.0,
        domain: (3.0 * FRAC_PI_2 - 0.5, 3.0 * FRAC_PI_2 + 0.5),
        collapsed: (false, false),
    };
    for pl in placements() {
        let circle = make_circle(&case, &pl);
        let w = world(&pl, 0.0);
        assert!(matches!(
            revolve_circle(&circle, point(w.origin), vector(w.direction), 1.0, tol()),
            Err(ConstructError::ProfileCrossesAxis)
        ));
    }
}

#[test]
fn a_whole_circle_round_the_axis_is_refused() {
    let case = Case {
        name: "circle round the axis",
        centre: [0.5, 0.0, 0.0],
        radius: 1.0,
        domain: (0.0, TAU),
        collapsed: (false, false),
    };
    let pl = placements()[1];
    let circle = make_circle(&case, &pl);
    let w = world(&pl, 0.0);
    assert!(matches!(
        revolve_circle(&circle, point(w.origin), vector(w.direction), 1.0, tol()),
        Err(ConstructError::ProfileCrossesAxis)
    ));
}

#[test]
fn an_arc_close_to_the_axis_that_the_circle_clears_is_accepted_though_its_spline_is_refused() {
    // The nearest point of the arc is 0.05 mm from the axis, but the corner of
    // its control polygon is 0.09 mm past it. The circle is tested on the arc;
    // a spline is tested on its control points (docs/enhancements.md).
    let case = cases()[6];
    for pl in placements() {
        let circle = make_circle(&case, &pl);
        let w = world(&pl, 0.0);
        let rev = revolve(&circle, &w, 1.2);
        assert_eq!((rev.collapsed.v_start, rev.collapsed.v_end), (false, false));
        let spline = NurbsCurve::from_circle(&circle).unwrap();
        assert!(matches!(
            rcad_construct::revolve_spline(
                &spline,
                point(w.origin),
                vector(w.direction),
                1.2,
                tol()
            ),
            Err(ConstructError::ProfileCrossesAxis)
        ));
    }
}

#[test]
fn a_circle_in_a_plane_that_misses_the_axis_is_refused() {
    let frame = Frame::new(
        Point3::new(5.0, 3.0, 0.0),
        Vector3::new(0.0, 1.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        tol(),
    )
    .unwrap();
    let circle = Circle::new(frame, 1.0, ParameterRange::FULL_TURN, tol()).unwrap();
    assert!(matches!(
        revolve_circle(
            &circle,
            Point3::new(0.0, 0.0, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
            1.0,
            tol()
        ),
        Err(ConstructError::ProfileNotInAxisPlane)
    ));
}

#[test]
fn the_map_refuses_an_angle_outside_the_turn() {
    let case = cases()[0];
    let pl = placements()[0];
    let circle = make_circle(&case, &pl);
    let w = world(&pl, 0.0);
    let rev = revolve(&circle, &w, 2.0);
    for bad in [-1e-3, 2.0 + 1e-3, 5.0, f64::NAN, f64::INFINITY] {
        match rev.map.apply(1.0, bad) {
            Err(ConstructError::Geometry(GeometryError::ParameterOutOfDomain {
                parameter,
                domain,
            })) => {
                assert!(parameter == bad || (parameter.is_nan() && bad.is_nan()));
                assert_eq!((domain.start(), domain.end()), (0.0, 2.0));
            }
            other => panic!("angle {bad}: got {other:?}"),
        }
    }
    assert!(rev.map.apply(1.0, 0.0).is_ok());
    assert!(rev.map.apply(1.0, 2.0).is_ok());
}

#[test]
fn the_map_refuses_a_circle_angle_outside_the_circles_domain_and_takes_both_ends() {
    // Unlike a line or a spline, a circle's `t` is its angle, and it must lie on
    // the arc. The case's angle is 0 along the axis and grows outwards, so the
    // torus's `v` is a quarter turn less it.
    let case = cases()[0];
    let pl = placements()[0];
    let circle = make_circle(&case, &pl);
    let w = world(&pl, 0.0);
    let rev = revolve(&circle, &w, 2.0);
    let (start, end) = domain_of(&circle);
    for t in [start.next_down(), end.next_up(), f64::NAN] {
        match rev.map.apply(t, 1.0) {
            Err(ConstructError::Geometry(GeometryError::ParameterOutOfDomain {
                parameter,
                domain,
            })) => {
                assert!(parameter == t || (parameter.is_nan() && t.is_nan()));
                assert_eq!((domain.start(), domain.end()), (start, end));
            }
            other => panic!("t {t}: got {other:?}"),
        }
    }
    for t in [start, end] {
        let (u, v) = rev.map.apply(t, 0.0).unwrap();
        assert_eq!(u, 0.0);
        assert_near(v, FRAC_PI_2 - t, 1e-14, "v");
    }
}

// ---------------------------------------------------------------------------
// Properties.
// ---------------------------------------------------------------------------

/// The same (u, v) on a moved surface: the parameters do not depend on where the
/// thing is, but for rounding of the latitudes of a sphere and a torus.
#[track_caller]
fn assert_same_at_each_parameter(
    a: &dyn Surface,
    b: &dyn Surface,
    to: impl Fn(V3) -> V3,
    error: f64,
    name: &str,
) {
    let (ends, there) = (a.v_domain(), b.v_domain());
    assert_near(there.start(), ends.start(), 1e-13, name);
    assert_near(there.end(), ends.end(), 1e-13, name);
    for u in spaced(a.u_domain().start(), a.u_domain().end(), 12) {
        for v in spaced(ends.start(), ends.end(), 12) {
            let moved = v.clamp(there.start(), there.end());
            assert_close(
                pt(b.evaluate(u, moved).unwrap()),
                to(pt(a.evaluate(u, v).unwrap())),
                error,
                &format!("{name}, (u, v) = ({u}, {v})"),
            );
        }
    }
}

#[test]
fn a_rigid_motion_of_profile_and_axis_moves_every_point_of_the_surface() {
    for case in cases() {
        let reference_pl = placements()[0];
        let c0 = make_circle(&case, &reference_pl);
        let w0 = world(&reference_pl, -0.7);
        for angle in [0.9, PI, TAU] {
            let references = both(&c0, &w0, angle);
            for pl in &placements()[1..] {
                let circle = make_circle(&case, pl);
                let w = world(pl, -0.7);
                let revs = both(&circle, &w, angle);
                assert_eq!(revs.len(), references.len());
                for (reference, rev) in references.iter().zip(&revs) {
                    assert_eq!(rev.collapsed, reference.collapsed);
                    if let RevolvedSurface::Spline(a) = &reference.surface {
                        assert_eq!(a.u_knots(), surface_of(rev).u_knots());
                        assert_eq!(a.v_knots(), surface_of(rev).v_knots());
                    }
                    let error = 1e-12 * (1.0 + size_of(&circle, &w));
                    assert_same_at_each_parameter(
                        reference.surface.as_surface(),
                        rev.surface.as_surface(),
                        |p| pl.point(p),
                        error,
                        case.name,
                    );
                }
            }
        }
    }
}

#[test]
fn moving_the_axis_origin_along_the_axis_changes_nothing_beyond_rounding() {
    for case in cases() {
        let pl = placements()[1];
        let circle = make_circle(&case, &pl);
        let w = world(&pl, -0.7);
        let size = size_of(&circle, &w);
        let references = both(&circle, &w, 2.5);
        for (along, length) in [(0.0, 1.0), (7.3, 0.01), (-40.0, 300.0)] {
            let moved = World {
                origin: add(w.origin, scale(w.z, along)),
                direction: scale(w.z, length),
                z: w.z,
            };
            let revs = both(&circle, &moved, 2.5);
            assert_eq!(revs.len(), references.len());
            for (reference, rev) in references.iter().zip(&revs) {
                assert_eq!(rev.collapsed, reference.collapsed);
                assert_same_at_each_parameter(
                    reference.surface.as_surface(),
                    rev.surface.as_surface(),
                    |p| p,
                    1e-12 * (1.0 + size + along.abs()),
                    &format!("{}, along = {along}", case.name),
                );
            }
        }
    }
}

#[test]
fn a_turn_about_the_reversed_axis_is_the_mirror_image_in_the_profile_plane() {
    for case in cases() {
        for pl in placements() {
            let circle = make_circle(&case, &pl);
            let w = world(&pl, 0.4);
            let reversed = World {
                origin: w.origin,
                direction: scale(w.direction, -1.0),
                z: scale(w.z, -1.0),
            };
            let normal = unit(pl.vector([0.0, 1.0, 0.0]));
            let size = size_of(&circle, &w);
            for angle in ANGLES {
                let forward = revolve(&circle, &w, angle);
                let backward = revolve(&circle, &reversed, angle);
                assert_eq!(backward.collapsed, forward.collapsed);
                assert_turned_profile(
                    &backward,
                    &on_circle(&circle),
                    domain_of(&circle),
                    &reversed,
                    angle,
                    size,
                );
                // `v` is an angle towards the axis's direction, so the same point of
                // the circle is at another `v` about the reversed axis.
                for t in spaced(circle.domain().start(), circle.domain().end(), 10) {
                    for theta in spaced(0.0, angle, 10) {
                        assert_close(
                            at(&backward, t, theta),
                            mirror(at(&forward, t, theta), w.origin, normal),
                            1e-12 * (1.0 + size),
                            &format!("{}, t = {t}, theta = {theta}", case.name),
                        );
                    }
                }
                let splines = [&w, &reversed].map(|w| revolve_as_spline(&circle, w, angle));
                let [Some(forward), Some(backward)] = splines else {
                    continue;
                };
                let (f, b) = (surface_of(&forward), surface_of(&backward));
                for u in spaced(0.0, angle, 10) {
                    for v in spaced(f.v_domain().start(), f.v_domain().end(), 10) {
                        assert_close(
                            pt(b.evaluate(u, v).unwrap()),
                            mirror(pt(f.evaluate(u, v).unwrap()), w.origin, normal),
                            1e-12 * (1.0 + size),
                            &format!("{}, (u, v) = ({u}, {v})", case.name),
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
            let circle = make_circle(&case, &pl);
            let w = world(&pl, 0.4);
            let size = size_of(&circle, &w);
            let error = 1e-12 * (1.0 + size);
            for (a, b) in [(1.3, 2.1), (FRAC_PI_2, FRAC_PI_2), (2.0, 4.0)] {
                // The second turn starts from the circle turned by `a`.
                let turned_frame = Frame::new(
                    point(rotate(pt(circle.frame().origin()), w.origin, w.z, a)),
                    vector(rotate(vec3(circle.frame().z_axis()), [0.0; 3], w.z, a)),
                    vector(rotate(vec3(circle.frame().x_axis()), [0.0; 3], w.z, a)),
                    tol(),
                )
                .unwrap();
                let turned =
                    Circle::new(turned_frame, circle.radius(), circle.domain(), tol()).unwrap();
                let whole = revolve(&circle, &w, a + b);
                let first = revolve(&circle, &w, a);
                let second = revolve(&turned, &w, b);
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
fn circles_a_thousandth_of_a_millimetre_to_a_hundred_metres_from_the_axis() {
    for s in [1e-3, 1e-2, 1.0, 1e2, 1e5] {
        for case in cases() {
            let scaled = Case {
                centre: scale(case.centre, s),
                radius: case.radius * s,
                ..case
            };
            for pl in placements() {
                let pl = Placement {
                    shift: scale(pl.shift, s),
                    ..pl
                };
                let circle = make_circle(&scaled, &pl);
                let w = world(&pl, -40.0 * s);
                let size = size_of(&circle, &w);
                for angle in [0.4, 2.0, PI, TAU] {
                    let rev = revolve(&circle, &w, angle);
                    assert_eq!(
                        (rev.collapsed.v_start, rev.collapsed.v_end),
                        case.collapsed,
                        "{}, s = {s}",
                        case.name
                    );
                    assert_turned_profile(
                        &rev,
                        &on_circle(&circle),
                        domain_of(&circle),
                        &w,
                        angle,
                        size,
                    );
                }
            }
        }
    }
}

#[test]
fn random_circles_from_a_fixed_seed() {
    let mut rng = Rng(0xA24B_AED4_963E_E407);
    for case in 0..60 {
        let radius = rng.between(0.2, 3.0);
        let (centre_rho, domain) = if case % 3 == 0 {
            // A sphere: the centre on the axis, a part of the half circle.
            let start = rng.between(0.0, 2.5);
            (0.0, (start, rng.between(start + 0.3, PI)))
        } else {
            let start = rng.between(-3.0, 3.0);
            (
                radius * 1.05 + rng.between(0.1, 6.0),
                (start, start + rng.between(0.3, TAU)),
            )
        };
        let c = Case {
            name: "random",
            centre: [centre_rho, 0.0, rng.between(-5.0, 5.0)],
            radius,
            domain,
            collapsed: (false, false),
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
        let circle = make_circle(&c, &pl);
        let w = World {
            origin: pl.point([0.0, 0.0, rng.between(-8.0, 8.0)]),
            direction: scale(unit(pl.vector([0.0, 0.0, 1.0])), rng.between(0.3, 7.0)),
            z: unit(pl.vector([0.0, 0.0, 1.0])),
        };
        let angle = [rng.between(0.05, TAU), TAU, FRAC_PI_2, PI][case % 4];
        let rev = revolve(&circle, &w, angle);
        assert_turned_profile(
            &rev,
            &on_circle(&circle),
            domain_of(&circle),
            &w,
            angle,
            size_of(&circle, &w),
        );
        assert_kind(&rev, &c);
        let spline = NurbsCurve::from_circle(&circle).unwrap();
        let Some(rev) = revolve_as_spline(&circle, &w, angle) else {
            continue;
        };
        let surface = surface_of(&rev);
        assert_eq!(
            bits(&surface.control_points()[..spline.control_points().len()]),
            bits(spline.control_points()),
            "case {case}"
        );
    }
}

// ---------------------------------------------------------------------------
// The side of the axis is the arc's, not its control polygon's. An arc of one
// spline segment has its corner control point further from the axis than any
// point of the arc; when the arc bows towards the axis that corner lies on the
// far side of it. Axis `z` through the origin, circle in the plane `y = 0`
// with `x` along `+x`, so a point's signed radius on the arc's side is its `x`.
// ---------------------------------------------------------------------------

/// The arc of the circle about `(cx, 0, 0)` of radius `r` in the plane `y = 0`
/// that runs `half` either side of angle `pi`, the point nearest the axis.
fn bowed_arc(cx: f64, r: f64, half: f64, tolerance: Tolerance) -> Circle {
    let frame = Frame::new(
        Point3::new(cx, 0.0, 0.0),
        Vector3::new(0.0, 1.0, 0.0),
        Vector3::new(1.0, 0.0, 0.0),
        tolerance,
    )
    .unwrap();
    let domain = ParameterRange::new(PI - half, PI + half).unwrap();
    Circle::new(frame, r, domain, tolerance).unwrap()
}

fn revolve_about_z(circle: &Circle, tolerance: Tolerance) -> Result<Revolution, ConstructError> {
    revolve_circle(
        circle,
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        1.0,
        tolerance,
    )
}

#[test]
fn an_arc_clear_of_the_axis_is_accepted_though_its_corner_is_past_it() {
    // Nearest point 0.05 from the axis; the corner is at x = 1.05 - 1/cos(0.78),
    // about -0.36, and further from the axis than either end (about 0.34).
    let arc = bowed_arc(1.05, 1.0, 0.78, tol());
    let corner = NurbsCurve::from_circle(&arc).unwrap().control_points()[1];
    assert!(corner.x < -0.3, "the corner is past the axis: {corner:?}");
    assert!(revolve_about_z(&arc, tol()).is_ok());
}

/// It does not cross the axis, but its torus reaches it.
#[track_caller]
fn assert_reaches_the_axis(result: &Result<Revolution, ConstructError>, distance: f64) {
    match result {
        Err(ConstructError::Geometry(GeometryError::TorusReachesAxis { distance: found })) => {
            assert_near(*found, distance, 1e-15, "the distance from the axis");
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn an_arc_whose_interior_is_within_the_tolerance_past_the_axis_is_accepted() {
    // Nearest point 0.999e-5 past the axis, inside the arc, default tolerance.
    // The test for crossing the axis accepts it, but a torus that reaches its
    // axis is an error (docs/plan.md, P4-27), where the spline surface was not.
    let arc = bowed_arc(1.0 - 0.999e-5, 1.0, 0.7, tol());
    assert_reaches_the_axis(&revolve_about_z(&arc, tol()), -0.999e-5);
}

#[test]
fn an_interior_nearest_point_at_minus_the_tolerance_crosses_and_just_above_does_not() {
    // A power-of-two tolerance makes `cx - 1` exact: the nearest point, at the
    // angle pi inside the arc, is at x = cx - 1. `<=` crosses.
    let linear = 2f64.powi(-16);
    let tolerance = Tolerance::new(linear, tol().angular()).unwrap();
    let at = 1.0 - linear;
    assert_eq!(at - 1.0, -linear);
    let above = f64::from_bits(at.to_bits() + 1);
    let below = f64::from_bits(at.to_bits() - 1);
    assert!(above - 1.0 > -linear && below - 1.0 < -linear);

    // Just above minus the tolerance it does not cross, but its torus reaches the
    // axis.
    let just_above = revolve_about_z(&bowed_arc(above, 1.0, 0.7, tolerance), tolerance);
    assert_reaches_the_axis(&just_above, above - 1.0);
    assert!(matches!(
        revolve_about_z(&bowed_arc(at, 1.0, 0.7, tolerance), tolerance),
        Err(ConstructError::ProfileCrossesAxis)
    ));
    assert!(matches!(
        revolve_about_z(&bowed_arc(below, 1.0, 0.7, tolerance), tolerance),
        Err(ConstructError::ProfileCrossesAxis)
    ));
}

#[test]
fn an_arc_bowed_past_the_axis_is_still_refused() {
    // Nearest point 0.05 past the axis; both ends are about 0.19 clear of it.
    let arc = bowed_arc(0.95, 1.0, 0.7, tol());
    assert!(matches!(
        revolve_about_z(&arc, tol()),
        Err(ConstructError::ProfileCrossesAxis)
    ));
}
