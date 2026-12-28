//! `closed_form_pcurve` on spheres. The oracle is the one the plan names: the
//! surface at the p-curve equals the curve at many parameters, each side
//! evaluated by its own code. Where a meridian's p-curve passes a pole by the
//! slack the function allows, and `Sphere::evaluate` refuses, the surface is
//! the sphere's formula written out here instead.

use numeric::Tolerance;
use rcad_geometry::{
    Circle, Curve, Curve2, Frame, Line2, ParameterRange, Point3, Sphere, Surface, Vector2, Vector3,
    closed_form_pcurve,
};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

type Pcurve = Arc<dyn Curve2 + Send + Sync>;

const SAMPLES: u32 = 64;

fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

fn frame(origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(origin[0], origin[1], origin[2]),
        Vector3::new(z[0], z[1], z[2]),
        Vector3::new(x[0], x[1], x[2]),
        Tolerance::default(),
    )
    .unwrap()
}

fn world() -> Frame {
    frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// A frame aligned with no model axis, away from the origin.
fn tilted() -> Frame {
    frame([10.0, -20.0, 30.0], [1.0, 2.0, 3.0], [1.0, 0.0, 0.0])
}

/// Another skew frame, turned the other way.
fn skewed() -> Frame {
    frame([-3.0, 7.0, 0.5], [-0.3, 0.8, -0.2], [0.0, 0.0, 1.0])
}

fn frames() -> [Frame; 3] {
    [world(), tilted(), skewed()]
}

/// The unit vector from the axis towards the surface at `u`.
fn radial(f: &Frame, u: f64) -> Vector3 {
    let (sin, cos) = u.sin_cos();
    f.x_axis() * cos + f.y_axis() * sin
}

/// The sphere's formula, written out with no code of the crate's, for any
/// `v`.
fn on_sphere(f: &Frame, radius: f64, u: f64, v: f64) -> Point3 {
    let (sin, cos) = v.sin_cos();
    f.origin() + radial(f, u) * (radius * cos) + f.z_axis() * (radius * sin)
}

fn sphere(f: Frame, radius: f64, u: ParameterRange) -> Sphere {
    Sphere::new(
        f,
        radius,
        u,
        range(-FRAC_PI_2, FRAC_PI_2),
        Tolerance::default(),
    )
    .unwrap()
}

/// The circle of latitude `v` on the sphere of `radius` about `f`, starting
/// at longitude `u0`, turning counter-clockwise about `f`'s z axis if `turn`
/// is `1.0` and clockwise if `-1.0`.
fn latitude(f: &Frame, radius: f64, v: f64, u0: f64, turn: f64, domain: ParameterRange) -> Circle {
    let (sin, cos) = v.sin_cos();
    let centre = f.origin() + f.z_axis() * (radius * sin);
    let x = radial(f, u0);
    let circle_frame = Frame::new(centre, f.z_axis() * turn, x, Tolerance::default()).unwrap();
    Circle::new(circle_frame, radius * cos, domain, Tolerance::default()).unwrap()
}

/// The meridian at longitude `u`, starting at latitude `v0` and heading
/// north if `s` is `1.0` and south if `-1.0`, over `domain`.
fn meridian(f: &Frame, radius: f64, u: f64, v0: f64, s: f64, domain: ParameterRange) -> Circle {
    let e = radial(f, u);
    let (sin, cos) = v0.sin_cos();
    let x = e * cos + f.z_axis() * sin;
    let normal = e.cross(f.z_axis()) * s;
    let circle_frame = Frame::new(f.origin(), normal, x, Tolerance::default()).unwrap();
    Circle::new(circle_frame, radius, domain, Tolerance::default()).unwrap()
}

fn pcurve(curve: &dyn Curve, surface: &dyn Surface) -> Pcurve {
    closed_form_pcurve(curve, surface, Tolerance::default()).expect("a closed form")
}

fn as_line(p: &Pcurve) -> Line2 {
    *p.as_any().downcast_ref::<Line2>().expect("a Line2")
}

fn parameters(domain: ParameterRange) -> impl Iterator<Item = f64> {
    let (a, b) = (domain.start(), domain.end());
    (0..=SAMPLES).map(move |i| {
        let s = f64::from(i) / f64::from(SAMPLES);
        if i == SAMPLES { b } else { a + (b - a) * s }
    })
}

/// The `u` range the p-curve covers.
fn u_span(p: &dyn Curve2) -> ParameterRange {
    let d = p.domain();
    let (a, b) = (
        p.evaluate(d.start()).unwrap().u,
        p.evaluate(d.end()).unwrap().u,
    );
    if a == b {
        range(a - 0.5, a + 0.5)
    } else {
        range(a.min(b), a.max(b))
    }
}

/// The p-curve shares the curve's domain, and the sphere at it is the curve
/// at every sampled parameter, to `limit`. The sphere is evaluated by its own
/// code wherever its domain holds the point, and by the formula past a pole.
fn assert_on_sphere(curve: &dyn Curve, f: &Frame, radius: f64, p: &dyn Curve2, limit: f64) {
    assert_eq!(p.domain(), curve.domain());
    let surface = sphere(*f, radius, u_span(p));
    for t in parameters(curve.domain()) {
        let uv = p.evaluate(t).unwrap();
        let on_surface = if uv.v.abs() <= FRAC_PI_2 {
            surface.evaluate(uv.u, uv.v).unwrap()
        } else {
            on_sphere(f, radius, uv.u, uv.v)
        };
        let on_curve = curve.evaluate(t).unwrap();
        let gap = (on_surface - on_curve).length();
        assert!(gap <= limit, "t = {t}: {on_surface:?} vs {on_curve:?}");
    }
}

/// The difference of two angles, brought into `[-π, π]`.
fn turn_apart(a: f64, b: f64) -> f64 {
    let d = (a - b).rem_euclid(TAU);
    if d > PI { d - TAU } else { d }
}

fn any_sphere(f: Frame, radius: f64) -> Sphere {
    sphere(f, radius, range(-PI, PI))
}

const LATITUDES: [f64; 7] = [
    0.0,
    0.4,
    -0.9,
    1.2,
    -1.4,
    FRAC_PI_2 - 1e-4,
    -FRAC_PI_2 + 1e-4,
];

#[test]
fn a_circle_of_latitude_is_a_line2_along_u_at_its_latitude() {
    for f in frames() {
        for radius in [3.0, 250.0] {
            for v in LATITUDES {
                for u0 in [0.0, 0.7, -2.0, PI - 1e-9] {
                    for turn in [1.0, -1.0] {
                        for domain in [ParameterRange::FULL_TURN, range(-1.0, 2.0), range(0.5, 4.0)]
                        {
                            let circle = latitude(&f, radius, v, u0, turn, domain);
                            let surface = any_sphere(f, radius);
                            let p = pcurve(&circle, &surface);
                            let l = as_line(&p);
                            assert_eq!(l.velocity(), Vector2::new(turn, 0.0));
                            assert!((l.origin().v - v).abs() <= 1e-12, "{v}: {:?}", l.origin());
                            assert!(l.origin().u > -PI && l.origin().u <= PI);
                            assert!(turn_apart(l.origin().u, u0).abs() <= 1e-12, "{u0}");
                            assert_on_sphere(&circle, &f, radius, p.as_ref(), radius * 1e-14);
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn a_closed_circle_of_latitude_spans_exactly_one_turn() {
    for f in frames() {
        for v in LATITUDES {
            for u0 in [0.0, 0.3, -2.9, 3.0] {
                for turn in [1.0, -1.0] {
                    let circle = latitude(&f, 5.0, v, u0, turn, ParameterRange::FULL_TURN);
                    let p = pcurve(&circle, &any_sphere(f, 5.0));
                    let (a, b) = (p.evaluate(0.0).unwrap(), p.evaluate(TAU).unwrap());
                    assert_eq!((b.u - a.u) * turn, TAU);
                    assert_eq!(a.v, b.v);
                }
            }
        }
    }
}

#[test]
fn the_equator_is_at_latitude_exactly_zero() {
    for turn in [1.0, -1.0] {
        let circle = latitude(&world(), 2.0, 0.0, 0.0, turn, ParameterRange::FULL_TURN);
        let p = pcurve(&circle, &any_sphere(world(), 2.0));
        let l = as_line(&p);
        assert_eq!(l.origin(), rcad_geometry::Point2::new(0.0, 0.0));
        assert!(l.origin().u.is_sign_positive() && l.origin().v.is_sign_positive());
    }
    // Centred at negative zeros, the height above the centre is `-0`.
    let centre = frame([-0.0, -0.0, -0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let circle = Circle::new(centre, 2.0, ParameterRange::FULL_TURN, Tolerance::default()).unwrap();
    let p = pcurve(&circle, &any_sphere(world(), 2.0));
    assert_eq!(as_line(&p).origin().v.to_bits(), 0.0_f64.to_bits());
}

#[test]
fn a_meridian_is_a_line2_along_v() {
    for f in frames() {
        for radius in [3.0, 250.0] {
            for u in [0.0, 0.7, -2.0, 3.0] {
                for v0 in [0.0, 0.5, -1.2] {
                    for s in [1.0, -1.0] {
                        // Arcs that stay on the half at `u`, from the start.
                        let reach = if s > 0.0 {
                            FRAC_PI_2 - v0
                        } else {
                            FRAC_PI_2 + v0
                        };
                        for domain in [range(0.0, reach * 0.9), range(-0.2, reach - 0.01)] {
                            let circle = meridian(&f, radius, u, v0, s, domain);
                            let p = pcurve(&circle, &any_sphere(f, radius));
                            let l = as_line(&p);
                            assert_eq!(l.velocity(), Vector2::new(0.0, s));
                            assert!(l.origin().u > -PI && l.origin().u <= PI);
                            assert!(turn_apart(l.origin().u, u).abs() <= 1e-12, "{u}");
                            assert!((l.origin().v - v0).abs() <= 1e-12, "{v0}");
                            assert_on_sphere(&circle, &f, radius, p.as_ref(), radius * 1e-14);
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn a_meridian_arc_on_the_far_half_is_at_the_opposite_longitude() {
    for f in frames() {
        for u in [0.0, 0.7, -2.0, 3.0] {
            for s in [1.0, -1.0] {
                // From the equator, over the pole and down the other side.
                let circle = meridian(&f, 4.0, u, 0.0, s, range(1.7, 3.0));
                let p = pcurve(&circle, &any_sphere(f, 4.0));
                let l = as_line(&p);
                assert_eq!(l.velocity(), Vector2::new(0.0, -s));
                assert!(l.origin().u > -PI && l.origin().u <= PI);
                assert!(turn_apart(l.origin().u, u + PI).abs() <= 1e-12, "{u}");
                assert_on_sphere(&circle, &f, 4.0, p.as_ref(), 4e-14);
            }
        }
    }
}

#[test]
fn a_meridian_whose_domain_is_turns_away_is_shifted_into_the_latitudes() {
    for f in frames() {
        for s in [1.0, -1.0] {
            for turns in [-2.0, 1.0, 3.0] {
                let start = turns * TAU;
                let circle = meridian(&f, 4.0, 1.0, 0.3, s, range(start, start + 0.8));
                let p = pcurve(&circle, &any_sphere(f, 4.0));
                let l = as_line(&p);
                assert_eq!(l.velocity(), Vector2::new(0.0, s));
                let v_mid = p.evaluate(start + 0.4).unwrap().v;
                assert!(v_mid.abs() < FRAC_PI_2, "{v_mid}");
                assert_on_sphere(&circle, &f, 4.0, p.as_ref(), 4e-14);
            }
        }
    }
}

#[test]
fn an_aligned_meridian_from_the_equator_to_a_pole_is_exact() {
    let f = world();
    for s in [1.0, -1.0] {
        let circle = meridian(&f, 2.0, 0.0, 0.0, s, range(0.0, FRAC_PI_2));
        let surface = any_sphere(f, 2.0);
        let p = pcurve(&circle, &surface);
        let l = as_line(&p);
        assert_eq!(l.origin(), rcad_geometry::Point2::new(0.0, 0.0));
        assert!(l.origin().u.is_sign_positive() && l.origin().v.is_sign_positive());
        let end = p.evaluate(FRAC_PI_2).unwrap();
        assert_eq!(end.v, s * FRAC_PI_2);
        assert!(surface.evaluate(end.u, end.v).is_ok());
        assert_on_sphere(&circle, &f, 2.0, p.as_ref(), 2e-15 * 4.0);
    }
}

#[test]
fn an_aligned_meridian_from_a_pole_is_exact() {
    let f = world();
    for s in [1.0, -1.0] {
        // From the pole the arc heads away from it, down the meridian at 0.
        let v0 = -s * FRAC_PI_2;
        let circle = meridian(&f, 2.0, 0.0, v0, s, range(0.0, 1.0));
        let p = pcurve(&circle, &any_sphere(f, 2.0));
        let l = as_line(&p);
        assert_eq!(l.velocity(), Vector2::new(0.0, s));
        assert_eq!(l.origin().v, v0);
        assert_eq!(l.origin().u, 0.0);
        assert_on_sphere(&circle, &f, 2.0, p.as_ref(), 2e-15 * 4.0);
    }
}

#[test]
fn a_meridian_at_half_a_turn_has_u_pi_and_not_minus_pi() {
    // The far half of a meridian at `u = 0` is at `u = π`, which `atan2` may
    // give as `-π` for a negative zero.
    let f = world();
    for s in [1.0, -1.0] {
        let circle = meridian(&f, 2.0, 0.0, 0.0, s, range(2.0, 3.0));
        let p = pcurve(&circle, &any_sphere(f, 2.0));
        assert_eq!(as_line(&p).origin().u, PI);
    }
}

#[test]
fn a_far_half_at_minus_pi_is_given_as_pi() {
    // The far half's longitude is `atan2(-0.0, -1.0)`, which is `-π`.
    let f = frame([0.0, 0.0, 0.0], [-0.0, -1.0, -0.0], [1.0, 0.0, 0.0]);
    let circle = Circle::new(f, 2.0, range(2.0, 3.0), Tolerance::default()).unwrap();
    let p = pcurve(&circle, &any_sphere(world(), 2.0));
    assert_eq!(as_line(&p).origin().u, PI);
    assert_on_sphere(&circle, &world(), 2.0, p.as_ref(), 1e-14);
}

#[test]
fn a_meridian_given_with_negative_zeros_has_positive_zeros() {
    let f = world();
    for (z, x) in [
        ([0.0, -1.0, 0.0], [1.0, -0.0, -0.0]),
        ([-0.0, 1.0, -0.0], [1.0, 0.0, -0.0]),
    ] {
        let circle_frame = frame([0.0, 0.0, 0.0], z, x);
        let circle =
            Circle::new(circle_frame, 2.0, range(-0.5, 0.5), Tolerance::default()).unwrap();
        let p = pcurve(&circle, &any_sphere(f, 2.0));
        let l = as_line(&p);
        assert_eq!(l.origin().u.to_bits(), 0.0_f64.to_bits(), "{z:?}");
        assert_eq!(l.origin().v.to_bits(), 0.0_f64.to_bits(), "{z:?}");
        assert_on_sphere(&circle, &f, 2.0, p.as_ref(), 1e-14);
    }
}
