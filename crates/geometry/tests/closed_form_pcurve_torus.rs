//! `closed_form_pcurve` on tori. The oracle is the one the plan names: the
//! surface at the p-curve equals the curve at many parameters, each side
//! evaluated by its own code. The torus is built for each sample over a small
//! patch round the p-curve's point, since `Torus::evaluate` checks its
//! domains.

use numeric::Tolerance;
use rcad_geometry::{
    Circle, Curve, Curve2, Frame, Line2, ParameterRange, Point2, Point3, Surface, Torus, Vector2,
    Vector3, closed_form_pcurve,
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

/// The (major, minor) radii tried: a thin ring, a fat one, and a large one.
const RADII: [(f64, f64); 3] = [(5.0, 2.0), (3.0, 2.9), (250.0, 40.0)];

/// The unit vector from the axis towards the tube's centre at `u`.
fn radial(f: &Frame, u: f64) -> Vector3 {
    let (sin, cos) = u.sin_cos();
    f.x_axis() * cos + f.y_axis() * sin
}

fn torus(f: Frame, major: f64, minor: f64, u: ParameterRange, v: ParameterRange) -> Torus {
    Torus::new(f, major, minor, u, v, Tolerance::default()).unwrap()
}

fn whole(f: Frame, major: f64, minor: f64) -> Torus {
    torus(f, major, minor, range(-PI, PI), ParameterRange::FULL_TURN)
}

/// The parallel at `v` on the torus about `f`, starting at `u0`, turning
/// counter-clockwise about `f`'s z axis if `turn` is `1.0` and clockwise if
/// `-1.0`.
fn parallel(
    f: &Frame,
    (major, minor): (f64, f64),
    v: f64,
    u0: f64,
    turn: f64,
    domain: ParameterRange,
) -> Circle {
    let (sin, cos) = v.sin_cos();
    let centre = f.origin() + f.z_axis() * (minor * sin);
    let circle_frame = Frame::new(
        centre,
        f.z_axis() * turn,
        radial(f, u0),
        Tolerance::default(),
    )
    .unwrap();
    Circle::new(
        circle_frame,
        major + minor * cos,
        domain,
        Tolerance::default(),
    )
    .unwrap()
}

/// The tube circle at `u`, starting at `v0` and turning towards `+v` if `s`
/// is `1.0` and `-v` if `-1.0`, over `domain`.
fn tube_circle(
    f: &Frame,
    (major, minor): (f64, f64),
    u: f64,
    v0: f64,
    s: f64,
    domain: ParameterRange,
) -> Circle {
    let e = radial(f, u);
    let (sin, cos) = v0.sin_cos();
    let x = e * cos + f.z_axis() * sin;
    let normal = e.cross(f.z_axis()) * s;
    let circle_frame = Frame::new(f.origin() + e * major, normal, x, Tolerance::default()).unwrap();
    Circle::new(circle_frame, minor, domain, Tolerance::default()).unwrap()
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

/// The p-curve shares the curve's domain, and the torus at it, by its own
/// `evaluate` over a patch round each point, is the curve at every sampled
/// parameter, to `limit`.
fn assert_on_torus(curve: &dyn Curve, f: &Frame, radii: (f64, f64), p: &dyn Curve2, limit: f64) {
    assert_eq!(p.domain(), curve.domain());
    for t in parameters(curve.domain()) {
        let uv = p.evaluate(t).unwrap();
        let patch = torus(
            *f,
            radii.0,
            radii.1,
            range(uv.u - 0.1, uv.u + 0.1),
            range(uv.v - 0.1, uv.v + 0.1),
        );
        let on_surface = patch.evaluate(uv.u, uv.v).unwrap();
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

fn limit((major, minor): (f64, f64)) -> f64 {
    (major + minor) * 2e-14
}

/// Outer and inner equators, top and bottom circles, and others round the
/// tube.
const PARALLELS: [f64; 8] = [0.0, PI, FRAC_PI_2, -FRAC_PI_2, 0.7, -2.3, 2.9, -PI + 1e-9];

#[test]
fn a_parallel_is_a_line2_along_u_at_its_v() {
    for f in frames() {
        for radii in RADII {
            for v in PARALLELS {
                for u0 in [0.0, 0.7, -2.0, PI - 1e-9] {
                    for turn in [1.0, -1.0] {
                        for domain in [ParameterRange::FULL_TURN, range(-1.0, 2.0), range(0.5, 4.0)]
                        {
                            let circle = parallel(&f, radii, v, u0, turn, domain);
                            let p = pcurve(&circle, &whole(f, radii.0, radii.1));
                            let l = as_line(&p);
                            assert_eq!(l.velocity(), Vector2::new(turn, 0.0));
                            let (u, pv) = (l.origin().u, l.origin().v);
                            assert!(pv > -PI && pv <= PI, "{v}: {pv}");
                            assert!(turn_apart(pv, v).abs() <= 1e-12, "{v}: {pv}");
                            assert!(u > -PI && u <= PI);
                            assert!(turn_apart(u, u0).abs() <= 1e-12, "{u0}");
                            assert_on_torus(&circle, &f, radii, p.as_ref(), limit(radii));
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn a_closed_parallel_spans_exactly_one_turn() {
    for f in frames() {
        for v in PARALLELS {
            for u0 in [0.0, 0.3, -2.9, 3.0] {
                for turn in [1.0, -1.0] {
                    let circle = parallel(&f, (5.0, 2.0), v, u0, turn, ParameterRange::FULL_TURN);
                    let p = pcurve(&circle, &whole(f, 5.0, 2.0));
                    let (a, b) = (p.evaluate(0.0).unwrap(), p.evaluate(TAU).unwrap());
                    assert_eq!((b.u - a.u) * turn, TAU);
                    assert_eq!(a.v, b.v);
                }
            }
        }
    }
}

/// A parallel about the world's z axis centred at `height`, of `radius`.
fn world_parallel(centre: [f64; 3], radius: f64, turn: f64) -> Circle {
    let f = frame(centre, [0.0, 0.0, turn], [1.0, 0.0, 0.0]);
    Circle::new(f, radius, ParameterRange::FULL_TURN, Tolerance::default()).unwrap()
}

#[test]
fn aligned_parallels_are_at_exactly_their_v() {
    let surface = whole(world(), 5.0, 2.0);
    for turn in [1.0, -1.0] {
        // (centre, radius, v): the outer and inner equators, the top and the
        // bottom.
        for (centre, radius, v) in [
            ([0.0, 0.0, 0.0], 7.0, 0.0),
            ([0.0, 0.0, 0.0], 3.0, PI),
            ([0.0, 0.0, 2.0], 5.0, FRAC_PI_2),
            ([0.0, 0.0, -2.0], 5.0, -FRAC_PI_2),
        ] {
            let circle = world_parallel(centre, radius, turn);
            let p = pcurve(&circle, &surface);
            let l = as_line(&p);
            assert_eq!(l.origin(), Point2::new(0.0, v), "{radius}, {centre:?}");
            assert!(l.origin().u.is_sign_positive());
            assert_on_torus(&circle, &world(), (5.0, 2.0), p.as_ref(), 1e-14);
        }
    }
}

#[test]
fn equators_centred_at_negative_zeros_are_at_plus_zero_and_pi() {
    let surface = whole(world(), 5.0, 2.0);
    for turn in [1.0, -1.0] {
        let outer = world_parallel([-0.0, -0.0, -0.0], 7.0, turn);
        let v = as_line(&pcurve(&outer, &surface)).origin().v;
        assert_eq!(v.to_bits(), 0.0_f64.to_bits());
        // The height is `-0` and `atan2(-0, -2)` is `-π`.
        let inner = world_parallel([-0.0, -0.0, -0.0], 3.0, turn);
        assert_eq!(as_line(&pcurve(&inner, &surface)).origin().v, PI);
    }
}

#[test]
fn a_parallel_on_a_torus_whose_tube_is_wider_than_its_ring() {
    // G7 accepts a minor radius above the major on the outer part, here
    // `v` in `[-1.2, 1.2]`, where the distance from the axis is at least
    // `1 + 2 cos(1.2)`, about `1.72`.
    let radii = (1.0, 2.0);
    for f in frames() {
        let surface = torus(f, 1.0, 2.0, range(-PI, PI), range(-1.2, 1.2));
        for v in [0.0, 0.3, -0.8, 1.1] {
            for turn in [1.0, -1.0] {
                let circle = parallel(&f, radii, v, 0.4, turn, ParameterRange::FULL_TURN);
                let p = pcurve(&circle, &surface);
                let l = as_line(&p);
                assert_eq!(l.velocity(), Vector2::new(turn, 0.0));
                assert!((l.origin().v - v).abs() <= 1e-12, "{v}");
                assert_on_torus(&circle, &f, radii, p.as_ref(), limit(radii));
            }
        }
    }
}

/// Starts round the tube, the inner equator and the top included.
const TUBE_STARTS: [f64; 6] = [0.0, 0.5, -1.2, 2.5, PI, FRAC_PI_2];

#[test]
fn a_tube_circle_is_a_line2_along_v_at_its_u() {
    for f in frames() {
        for radii in RADII {
            for u in [0.0, 0.7, -2.0, 3.0] {
                for v0 in TUBE_STARTS {
                    for s in [1.0, -1.0] {
                        for domain in [range(0.0, 1.0), range(-0.2, 2.0), ParameterRange::FULL_TURN]
                        {
                            let circle = tube_circle(&f, radii, u, v0, s, domain);
                            let p = pcurve(&circle, &whole(f, radii.0, radii.1));
                            let l = as_line(&p);
                            assert_eq!(l.velocity(), Vector2::new(0.0, s));
                            assert!(l.origin().u > -PI && l.origin().u <= PI);
                            assert!(turn_apart(l.origin().u, u).abs() <= 1e-12, "{u}");
                            assert!(turn_apart(l.origin().v, v0).abs() <= 1e-12, "{v0}");
                            let middle = domain.start() + domain.length() / 2.0;
                            let v_mid = p.evaluate(middle).unwrap().v;
                            assert!(v_mid.abs() <= PI, "{v_mid}");
                            assert_on_torus(&circle, &f, radii, p.as_ref(), limit(radii));
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn a_tube_circle_on_a_torus_whose_tube_is_wider_than_its_ring() {
    let radii = (1.0, 2.0);
    for f in frames() {
        let surface = torus(f, 1.0, 2.0, range(-PI, PI), range(-1.2, 1.2));
        for u in [0.0, 1.5, -2.5] {
            for s in [1.0, -1.0] {
                let circle = tube_circle(&f, radii, u, -s, s, range(0.0, 2.0));
                let p = pcurve(&circle, &surface);
                let l = as_line(&p);
                assert_eq!(l.velocity(), Vector2::new(0.0, s));
                assert!((l.origin().v + s).abs() <= 1e-12);
                assert_on_torus(&circle, &f, radii, p.as_ref(), limit(radii));
            }
        }
    }
}

#[test]
fn an_aligned_closed_tube_circle_is_exact_and_not_shifted() {
    let radii = (5.0, 2.0);
    for s in [1.0, -1.0] {
        // From the outer equator, the middle of the domain is half a turn
        // away, at `v = ±π`: no shift.
        let circle = tube_circle(&world(), radii, 0.0, 0.0, s, ParameterRange::FULL_TURN);
        let p = pcurve(&circle, &whole(world(), 5.0, 2.0));
        assert_eq!(as_line(&p).origin(), Point2::new(0.0, 0.0));
        assert!(as_line(&p).origin().v.is_sign_positive());
        assert_eq!(p.evaluate(TAU).unwrap().v, s * TAU);
        assert_on_torus(&circle, &world(), radii, p.as_ref(), 1e-13);
    }
}

#[test]
fn an_aligned_closed_tube_circle_from_the_inner_equator_is_exact() {
    let radii = (5.0, 2.0);
    let surface = whole(world(), 5.0, 2.0);
    let inward = |s: f64| {
        let f = frame([5.0, 0.0, 0.0], [0.0, -s, 0.0], [-1.0, 0.0, 0.0]);
        Circle::new(f, 2.0, ParameterRange::FULL_TURN, Tolerance::default()).unwrap()
    };
    // Turning towards `+v` the middle is at `2π`, shifted to `0`; turning
    // towards `-v` it is at `0` already.
    for (s, start, end) in [(1.0, -PI, PI), (-1.0, PI, -PI)] {
        let circle = inward(s);
        let p = pcurve(&circle, &surface);
        let l = as_line(&p);
        assert_eq!(l.velocity(), Vector2::new(0.0, s));
        assert_eq!(l.origin(), Point2::new(0.0, start));
        assert_eq!(p.evaluate(TAU).unwrap().v, end);
        assert_on_torus(&circle, &world(), radii, p.as_ref(), 1e-13);
    }
}

#[test]
fn an_aligned_tube_circle_from_the_top_starts_at_exactly_half_pi() {
    let surface = whole(world(), 5.0, 2.0);
    for s in [1.0, -1.0] {
        let f = frame([5.0, 0.0, 0.0], [0.0, -s, 0.0], [0.0, 0.0, 1.0]);
        let circle = Circle::new(f, 2.0, range(0.0, 1.0), Tolerance::default()).unwrap();
        let p = pcurve(&circle, &surface);
        assert_eq!(as_line(&p).origin(), Point2::new(0.0, FRAC_PI_2));
        assert_eq!(as_line(&p).velocity(), Vector2::new(0.0, s));
        assert_on_torus(&circle, &world(), (5.0, 2.0), p.as_ref(), 1e-14);
    }
}

#[test]
fn a_tube_circle_whose_domain_is_turns_away_is_shifted_round_the_tube() {
    for f in frames() {
        for s in [1.0, -1.0] {
            for turns in [-2.0, 1.0, 3.0] {
                let start = turns * TAU;
                let circle = tube_circle(&f, (5.0, 2.0), 1.0, 0.3, s, range(start, start + 0.8));
                let p = pcurve(&circle, &whole(f, 5.0, 2.0));
                let l = as_line(&p);
                assert_eq!(l.velocity(), Vector2::new(0.0, s));
                let v_mid = p.evaluate(start + 0.4).unwrap().v;
                assert!(v_mid.abs() <= PI, "{v_mid}");
                assert!(turn_apart(v_mid, 0.3 + s * 0.4).abs() <= 1e-12);
                assert_on_torus(&circle, &f, (5.0, 2.0), p.as_ref(), 1e-13);
            }
        }
    }
}

#[test]
fn a_tube_circle_at_half_a_turn_has_u_pi_and_not_minus_pi() {
    let surface = whole(world(), 5.0, 2.0);
    for s in [1.0, -1.0] {
        for (centre, z) in [
            ([-5.0, 0.0, 0.0], [0.0, s, 0.0]),
            ([-5.0, -0.0, -0.0], [-0.0, s, -0.0]),
            ([-5.0, -0.0, 0.0], [0.0, s, -0.0]),
            ([-5.0, 0.0, -0.0], [-0.0, s, 0.0]),
        ] {
            let f = frame(centre, z, [-1.0, -0.0, -0.0]);
            let circle = Circle::new(f, 2.0, range(-0.5, 0.5), Tolerance::default()).unwrap();
            let p = pcurve(&circle, &surface);
            let l = as_line(&p);
            assert_eq!(l.origin().u, PI, "{centre:?} {z:?}");
            assert_eq!(l.velocity(), Vector2::new(0.0, s));
            assert_on_torus(&circle, &world(), (5.0, 2.0), p.as_ref(), 1e-14);
        }
    }
}

#[test]
fn a_tube_circle_given_with_negative_zeros_has_positive_zeros() {
    let surface = whole(world(), 5.0, 2.0);
    for (centre, z, x) in [
        ([5.0, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, -0.0, -0.0]),
        ([5.0, -0.0, -0.0], [-0.0, 1.0, -0.0], [1.0, 0.0, -0.0]),
        ([5.0, -0.0, 0.0], [0.0, -1.0, -0.0], [1.0, -0.0, 0.0]),
        ([5.0, 0.0, -0.0], [-0.0, 1.0, 0.0], [1.0, -0.0, -0.0]),
    ] {
        let f = frame(centre, z, x);
        let circle = Circle::new(f, 2.0, range(-0.5, 0.5), Tolerance::default()).unwrap();
        let p = pcurve(&circle, &surface);
        let l = as_line(&p);
        assert_eq!(
            l.origin().u.to_bits(),
            0.0_f64.to_bits(),
            "{centre:?} {z:?}"
        );
        assert_eq!(
            l.origin().v.to_bits(),
            0.0_f64.to_bits(),
            "{centre:?} {z:?}"
        );
        assert_on_torus(&circle, &world(), (5.0, 2.0), p.as_ref(), 1e-14);
    }
}

/// `0.0` or `-0.0`, by bit `i` of `bits`.
fn zero(bits: u32, i: u32) -> f64 {
    if bits >> i & 1 == 1 { -0.0 } else { 0.0 }
}

#[test]
fn a_tube_circle_s_start_from_negative_zeros_is_pi_or_plus_zero() {
    // Every sign of every zero in the torus's axis and the circle's frame.
    // Some make the start's height `-0`, where `atan2` gives `-π` from the
    // inner equator and `-0` from the outer.
    for bits in 0..1 << 8 {
        let z = [zero(bits, 0), zero(bits, 1), 1.0];
        let axis = frame([0.0, 0.0, 0.0], z, [1.0, zero(bits, 2), zero(bits, 3)]);
        let surface = whole(axis, 5.0, 2.0);
        for s in [1.0, -1.0] {
            let normal = [zero(bits, 4), -s, zero(bits, 5)];
            for (x, v) in [(-1.0, PI), (1.0, 0.0)] {
                let x = [x, zero(bits, 6), zero(bits, 7)];
                let f = frame([5.0, 0.0, 0.0], normal, x);
                let circle = Circle::new(f, 2.0, range(-0.5, 0.5), Tolerance::default()).unwrap();
                let p = pcurve(&circle, &surface);
                let start = as_line(&p).origin().v;
                assert_eq!(start.to_bits(), v.to_bits(), "{bits:#b} {s} {x:?}");
                assert_on_torus(&circle, &axis, (5.0, 2.0), p.as_ref(), 1e-14);
            }
        }
    }
}
