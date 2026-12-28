//! `closed_form_pcurve` on cones. The oracle is the one the plan names: the
//! surface at the p-curve equals the curve at many parameters, each side
//! evaluated by its own code. Past the apex, where `Cone::evaluate` refuses,
//! the surface is the cone's formula written out here instead.

use numeric::Tolerance;
use rcad_geometry::{
    Circle, Cone, Curve, Curve2, Frame, Line, Line2, ParameterRange, Point3, Surface, Vector2,
    Vector3, closed_form_pcurve,
};
use std::f64::consts::{PI, TAU};
use std::sync::Arc;

type Pcurve = Arc<dyn Curve2 + Send + Sync>;

const SAMPLES: u32 = 64;

const HALF_ANGLES: [f64; 4] = [0.1, 0.5, 1.0, 1.4];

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

/// `f`'s frame turned by `angle` about its own z axis and moved to `origin`
/// in its own coordinates.
fn turned(f: &Frame, angle: f64, origin: [f64; 3]) -> Frame {
    let (sin, cos) = angle.sin_cos();
    let at = f.origin() + f.x_axis() * origin[0] + f.y_axis() * origin[1] + f.z_axis() * origin[2];
    let x = f.x_axis() * cos + f.y_axis() * sin;
    Frame::new(at, f.z_axis(), x, Tolerance::default()).unwrap()
}

/// `f` with its z axis reversed, keeping its x axis.
fn flipped(f: &Frame) -> Frame {
    Frame::new(
        f.origin(),
        f.z_axis() * -1.0,
        f.x_axis(),
        Tolerance::default(),
    )
    .unwrap()
}

/// Where the apex is: `v = -radius / tan(half_angle)`.
fn apex(radius: f64, half_angle: f64) -> f64 {
    -radius / half_angle.tan()
}

/// The unit vector from the axis towards the surface at `u`.
fn radial(f: &Frame, u: f64) -> Vector3 {
    let (sin, cos) = u.sin_cos();
    f.x_axis() * cos + f.y_axis() * sin
}

/// The cone's formula, written out with no code of the crate's, for any `v`,
/// past the apex included.
fn on_cone(f: &Frame, radius: f64, half_angle: f64, u: f64, v: f64) -> Point3 {
    let r = radius + v * half_angle.tan();
    f.origin() + radial(f, u) * r + f.z_axis() * v
}

/// The ruling at `u` through the point at `v0`, rising along the axis if
/// `rise` is `1.0` and falling if `-1.0`, over `domain`.
fn ruling(
    f: &Frame,
    radius: f64,
    half_angle: f64,
    u: f64,
    v0: f64,
    rise: f64,
    domain: ParameterRange,
) -> Line {
    let (sin, cos) = half_angle.sin_cos();
    let direction = (radial(f, u) * sin + f.z_axis() * cos) * rise;
    let origin = on_cone(f, radius, half_angle, u, v0);
    Line::new(origin, direction, domain, Tolerance::default()).unwrap()
}

fn cone(f: Frame, radius: f64, half_angle: f64, u: ParameterRange, v: ParameterRange) -> Cone {
    Cone::new(f, radius, half_angle, u, v, Tolerance::default()).unwrap()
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

/// The p-curve shares the curve's domain, and the surface at it is the curve
/// at every sampled parameter, to `limit`.
fn assert_on_surface(curve: &dyn Curve, surface: &dyn Surface, p: &dyn Curve2, limit: f64) {
    assert_eq!(p.domain(), curve.domain());
    for t in parameters(curve.domain()) {
        let uv = p.evaluate(t).unwrap();
        let on_surface = surface.evaluate(uv.u, uv.v).unwrap();
        let on_curve = curve.evaluate(t).unwrap();
        let gap = (on_surface - on_curve).length();
        assert!(gap <= limit, "t = {t}: {on_surface:?} vs {on_curve:?}");
    }
}

/// As [`assert_on_surface`], with the cone's formula for the surface, which
/// holds on both sides of the apex.
fn assert_on_formula(
    curve: &dyn Curve,
    f: &Frame,
    radius: f64,
    half_angle: f64,
    p: &dyn Curve2,
    limit: f64,
) {
    assert_eq!(p.domain(), curve.domain());
    for t in parameters(curve.domain()) {
        let uv = p.evaluate(t).unwrap();
        let on_surface = on_cone(f, radius, half_angle, uv.u, uv.v);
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

/// A cone whose `v` domain holds `[low, high]` with a margin, without
/// passing the apex.
fn cone_holding(f: Frame, radius: f64, half_angle: f64, low: f64, high: f64) -> Cone {
    // An apex found by division may be a little above the true one, which
    // the cone accepts, a nanometre past.
    let start = (low - 1.0).max(apex(radius, half_angle) - 1e-9);
    cone(
        f,
        radius,
        half_angle,
        range(-PI, PI),
        range(start, high + 1.0),
    )
}

#[test]
fn a_ruling_of_a_cone_is_a_line2_along_v() {
    for f in [world(), tilted(), skewed(), flipped(&tilted())] {
        for half_angle in HALF_ANGLES {
            // The apex at the frame's origin, and away from it.
            for radius in [0.0, 2.0] {
                let low = apex(radius, half_angle);
                // Along the surface, the part of the ruling on this side of
                // the apex, starting just after it.
                let reach = 4.0;
                let cos = half_angle.cos();
                let v0 = low + reach * cos / 2.0;
                for u in [0.0, 0.7, -2.0, 3.0, PI - 1e-9, -PI + 1e-9] {
                    for rise in [1.0, -1.0] {
                        let half = reach / 2.0 * 0.95;
                        let line = ruling(&f, radius, half_angle, u, v0, rise, range(-half, half));
                        let p = pcurve(&line, &cone_holding(f, radius, half_angle, low, v0 + 3.0));
                        let l = as_line(&p);
                        assert_eq!(l.velocity().u, 0.0);
                        assert!((l.velocity().v - rise * cos).abs() <= 1e-15);
                        assert!(l.origin().u > -PI && l.origin().u <= PI);
                        assert!(turn_apart(l.origin().u, u).abs() <= 1e-12, "{u}");
                        let surface = cone_holding(f, radius, half_angle, low, v0 + 3.0);
                        assert_on_surface(&line, &surface, p.as_ref(), 1e-12 * 50.0);
                    }
                }
            }
        }
    }
}

/// Both signs of `v`: a cone whose apex is far below its frame's origin,
/// with rulings running from below `v = 0` to above it.
#[test]
fn a_ruling_across_v_zero_is_a_line2() {
    for f in [tilted(), skewed()] {
        for half_angle in HALF_ANGLES {
            let radius = 5.0;
            let low = apex(radius, half_angle);
            let cos = half_angle.cos();
            // From halfway to the apex below v = 0 to as far above it.
            let span = -low / 2.0 / cos;
            for u in [0.3, -1.2, 2.9] {
                let line = ruling(&f, radius, half_angle, u, 0.0, 1.0, range(-span, span));
                let surface = cone_holding(f, radius, half_angle, low, -low);
                let p = pcurve(&line, &surface);
                let l = as_line(&p);
                assert!(l.evaluate(-span).unwrap().v < 0.0);
                assert!(l.evaluate(span).unwrap().v > 0.0);
                assert!(turn_apart(l.origin().u, u).abs() <= 1e-12);
                let size = 1.0 + span.abs() + 40.0;
                assert_on_surface(&line, &surface, p.as_ref(), 1e-13 * size);
            }
        }
    }
}

/// A ruling that starts at the apex: there its point is on the axis and
/// has no angle, so `u` comes from the other end.
#[test]
fn a_ruling_that_starts_or_ends_at_the_apex_takes_u_from_the_other_end() {
    for f in [world(), tilted(), skewed()] {
        for half_angle in HALF_ANGLES {
            for radius in [0.0, 2.0] {
                let low = apex(radius, half_angle);
                let cos = half_angle.cos();
                for u in [1.1, -2.6, 0.0, PI - 1e-9] {
                    // From the apex out, and from out in to the apex.
                    let out = ruling(&f, radius, half_angle, u, low, 1.0, range(0.0, 5.0));
                    let v_far = low + 5.0 * cos;
                    let back = ruling(&f, radius, half_angle, u, v_far, -1.0, range(0.0, 5.0));
                    for line in [out, back] {
                        let surface = cone_holding(f, radius, half_angle, low, v_far);
                        let p = pcurve(&line, &surface);
                        let l = as_line(&p);
                        assert!(turn_apart(l.origin().u, u).abs() <= 1e-12, "{u}");
                        assert_on_surface(&line, &surface, p.as_ref(), 1e-12 * 50.0);
                    }
                }
            }
        }
    }
}

/// A line through the apex onto the other side of the cone. Past the apex
/// the radius `r(v)` is negative, so the formula puts the point half a turn
/// from `u`: the p-curve is still one `Line2`, with the `u` of the part on
/// the cone's own side, whichever end is farther from the axis.
#[test]
fn a_ruling_through_the_apex_keeps_the_u_of_the_cone_s_own_side() {
    for f in [world(), tilted(), skewed()] {
        for half_angle in HALF_ANGLES {
            for radius in [0.0, 2.0] {
                let low = apex(radius, half_angle);
                for u in [0.4, -2.2, 3.0] {
                    // Mostly past the apex, mostly before it, and evenly.
                    for (before, past) in [(1.0, 6.0), (6.0, 1.0), (3.0, 3.0)] {
                        for rise in [1.0, -1.0] {
                            let domain = if rise > 0.0 {
                                range(-past, before)
                            } else {
                                range(-before, past)
                            };
                            let line = ruling(&f, radius, half_angle, u, low, rise, domain);
                            let surface = cone_holding(f, radius, half_angle, low, low + 10.0);
                            let p = pcurve(&line, &surface);
                            let l = as_line(&p);
                            assert!(
                                turn_apart(l.origin().u, u).abs() <= 1e-12,
                                "{u} {before} {past} {rise}: {}",
                                l.origin().u
                            );
                            assert_on_formula(
                                &line,
                                &f,
                                radius,
                                half_angle,
                                p.as_ref(),
                                1e-12 * 50.0,
                            );
                        }
                    }
                }
            }
        }
    }
}

/// Here `atan2` is given a negative zero for the far end's angle, and the
/// result is `+0`, not `-0`, so that a domain starts at `0.0`.
#[test]
fn a_ruling_whose_angle_comes_out_as_negative_zero_has_u_plus_zero() {
    // z along model x, x axis along model -z: the y axis is (-0, 1, 0).
    let f = frame([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]);
    let half_angle = PI / 4.0;
    let line = Line::new(
        Point3::new(0.0, -0.0, 0.0),
        Vector3::new(1.0, -0.0, -1.0),
        range(0.0, 3.0),
        Tolerance::default(),
    )
    .unwrap();
    let surface = cone(f, 0.0, half_angle, range(-PI, PI), range(0.0, 3.0));
    let p = pcurve(&line, &surface);
    let u = as_line(&p).origin().u;
    assert_eq!(u, 0.0);
    assert!(u.is_sign_positive());
    assert_on_surface(&line, &surface, p.as_ref(), 1e-12 * 20.0);
}

/// Here `atan2` is given a negative zero and a negative x, and would say
/// `-π`. A ruling's `u` is in `(-π, π]`, so it is `π`.
#[test]
fn a_ruling_on_the_far_side_of_the_axis_has_u_pi_not_minus_pi() {
    // z along model x, x axis along model z: the y axis is (0, -1, 0).
    let f = frame([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let half_angle: f64 = 0.5;
    let radius = 1.0;
    // From (-0, 0, -1), at v = 0 and u = π, towards the apex.
    let towards = Vector3::new(-1.0 / half_angle.tan(), 0.0, 1.0);
    let line = Line::new(
        Point3::new(-0.0, 0.0, -1.0),
        towards,
        range(0.0, 1.0),
        Tolerance::default(),
    )
    .unwrap();
    let surface = cone(f, radius, half_angle, range(0.0, TAU), range(-1.5, 1.0));
    let p = pcurve(&line, &surface);
    let l = as_line(&p);
    assert_eq!(l.origin().u, PI);
    assert_on_surface(&line, &surface, p.as_ref(), 1e-12 * 20.0);
}

/// A cone whose `u` domain is exactly the range the line `p` covers, and
/// whose `v` domain is `v`.
fn cone_round(
    f: Frame,
    radius: f64,
    half_angle: f64,
    p: &Line2,
    domain: ParameterRange,
    v: ParameterRange,
) -> Cone {
    let (a, b) = (
        p.evaluate(domain.start()).unwrap().u,
        p.evaluate(domain.end()).unwrap().u,
    );
    let u = if a < b { range(a, b) } else { range(b, a) };
    cone(f, radius, half_angle, u, v)
}

#[test]
fn a_circle_about_a_cone_s_axis_is_a_line2_along_u() {
    for axis in [world(), tilted(), skewed()] {
        for half_angle in HALF_ANGLES {
            for radius in [0.0, 2.0] {
                let low = apex(radius, half_angle);
                // Below v = 0 where the apex allows it, and above.
                for v in [low / 2.0, low + 0.5, 0.75, 3.0] {
                    let r = radius + v * half_angle.tan();
                    if r < 0.1 {
                        continue;
                    }
                    for angle in [0.0, 0.4, -1.9, 3.0] {
                        let section = turned(&axis, angle, [0.0, 0.0, v]);
                        for (f, turn) in [(section, 1.0), (flipped(&section), -1.0)] {
                            for domain in
                                [ParameterRange::FULL_TURN, range(-1.0, 2.0), range(1.5, 4.0)]
                            {
                                let circle =
                                    Circle::new(f, r, domain, Tolerance::default()).unwrap();
                                let wide = cone_holding(axis, radius, half_angle, low, v);
                                let p = pcurve(&circle, &wide);
                                let l = as_line(&p);
                                assert_eq!(l.velocity(), Vector2::new(turn, 0.0));
                                assert!(turn_apart(l.origin().u, angle).abs() <= 1e-12);
                                assert!((l.origin().v - v).abs() <= 1e-12 * 40.0);
                                let vs = range(low.max(v - 1.0), v + 1.0);
                                let surface = cone_round(axis, radius, half_angle, &l, domain, vs);
                                assert_on_surface(&circle, &surface, p.as_ref(), 1e-12 * 50.0);
                            }
                        }
                    }
                }
            }
        }
    }
}

/// A circle whose start is on the cone's `u = 0`: its angle is exactly `+0`,
/// even in a skew frame whose axes are perpendicular only to rounding.
#[test]
fn a_circle_starting_on_the_cone_s_u_zero_starts_at_exactly_zero() {
    for axis in [world(), tilted(), skewed()] {
        for v in [-0.5, 0.0, 2.0] {
            let section = turned(&axis, 0.0, [0.0, 0.0, v]);
            let r = 1.0 + v * 0.5_f64.tan();
            for f in [section, flipped(&section)] {
                let circle = Circle::new(f, r, range(0.0, TAU), Tolerance::default()).unwrap();
                let surface = cone(axis, 1.0, 0.5, range(-PI, PI), range(-1.0, 3.0));
                let u = as_line(&pcurve(&circle, &surface)).origin().u;
                assert_eq!(u, 0.0);
                assert!(u.is_sign_positive());
            }
        }
    }
}

/// As on a cylinder, the start angle is on a grid of 2^-47 rad, so a closed
/// circle's p-curve spans exactly one turn, and a cone whose `u` domain is
/// that turn holds both its ends.
#[test]
fn a_closed_circle_on_a_cone_spans_exactly_one_turn() {
    let axis = frame([1.0, 2.0, 3.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let grid = 2f64.powi(47);
    let (radius, half_angle): (f64, f64) = (1.0, 0.6);
    for k in 0..200 {
        let angle = f64::from(k) * 0.031 - 3.1;
        let section = turned(&axis, angle, [0.0, 0.0, 2.0]);
        let r = radius + 2.0 * half_angle.tan();
        for (f, turn) in [(section, 1.0), (flipped(&section), -1.0)] {
            for start in [0.0, 0.25, -1.5, 2.0] {
                let domain = range(start, start + TAU);
                let circle = Circle::new(f, r, domain, Tolerance::default()).unwrap();
                let wide = cone(axis, radius, half_angle, range(-PI, PI), range(0.0, 4.0));
                let p = pcurve(&circle, &wide);
                let l = as_line(&p);
                let u0 = l.origin().u;
                assert_eq!((u0 * grid).fract(), 0.0, "{angle}");
                assert!((u0 - angle).abs() <= 1e-13, "{angle}");
                let (a, b) = (
                    l.evaluate(domain.start()).unwrap().u,
                    l.evaluate(domain.end()).unwrap().u,
                );
                assert_eq!(b - a, turn * TAU, "{angle} {start}");
                let u = if turn > 0.0 {
                    range(a, a + TAU)
                } else {
                    range(b, b + TAU)
                };
                let surface = cone(axis, radius, half_angle, u, range(0.0, 4.0));
                assert_on_surface(&circle, &surface, p.as_ref(), 1e-12 * 20.0);
            }
        }
    }
}

/// A circle about the axis past the apex lies on the formula's other side,
/// where `r(v)` is negative: its p-curve's `u` is half a turn from its own
/// start's angle, and still turns as its axis faces.
#[test]
fn a_circle_past_the_apex_is_half_a_turn_round() {
    for axis in [world(), tilted()] {
        let (radius, half_angle) = (2.0, 0.7);
        let low = apex(radius, half_angle);
        let v = low - 1.5;
        let r = -(radius + v * half_angle.tan());
        for angle in [0.0, 1.0, -2.5] {
            let section = turned(&axis, angle, [0.0, 0.0, v]);
            for (f, turn) in [(section, 1.0), (flipped(&section), -1.0)] {
                let circle = Circle::new(f, r, range(-1.0, 2.0), Tolerance::default()).unwrap();
                let surface = cone(axis, radius, half_angle, range(-PI, PI), range(low, 1.0));
                let p = pcurve(&circle, &surface);
                let l = as_line(&p);
                assert_eq!(l.velocity(), Vector2::new(turn, 0.0));
                assert!(turn_apart(l.origin().u, angle + PI).abs() <= 1e-12);
                assert_on_formula(&circle, &axis, radius, half_angle, p.as_ref(), 1e-12 * 50.0);
            }
        }
    }
}
