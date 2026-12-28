//! Boundary tests for `Surface::moved` on `Plane`, `Cylinder` and `Cone` (G1,
//! part 3): overflow at and one step past `f64::MAX`, the ends of both
//! domains, the derivative orders at and past `MAX_DERIVATIVE_ORDER`, the
//! cone's undefined normal at its stored threshold, and the precision bounds
//! at the top of the stated range and just over it.
//!
//! The moved surface has the same type, domains and parameters as the
//! original, so every answer at a boundary of the parameters is the
//! original's, to the bit, and is checked against a literal as well.
//!
//! Overflow constants, derived in exact arithmetic (Python `fractions`):
//! `MAX / 2 + MAX / 2 = MAX` exactly; `next_up(MAX / 2) + MAX / 2` is
//! `MAX + 2^970 = 2^1024 - 2^970`, halfway between `MAX` and `2^1024`, and
//! ties go to the even mantissa, which is `2^1024 = inf`. `2^970` is half an
//! ulp of `MAX`.
//!
//! The cone's undefined normal is `radius_at(v) <= linear` (`<=`: a radius
//! exactly at the stored linear tolerance is undefined). The move copies
//! `linear`, and `radius_at` depends on no position, so the answer at every
//! `(u, v)` is unchanged by any move. Tests pin that at the radius exactly
//! equal to `linear`, and at the two doubles of `v` on either side of the
//! edge.
//!
//! `InvalidDirection` from the rebuild of a moved frame is unreachable for a
//! valid `Frame` (rotated unit vectors are unit to within rounding); the only
//! error a move returns is the unit variant `Overflow`, with no index.
//!
//! Error bounds use `<=`.

use numeric::Tolerance;
use rcad_geometry::{
    Cone, Cylinder, Frame, GeometryError, MAX_DERIVATIVE_ORDER, ParameterRange, Plane, Point3,
    RigidTransform, Surface, Vector3,
};
use std::sync::Arc;

const EPS: f64 = f64::EPSILON;
const MAX: f64 = f64::MAX;

type Moved = Arc<dyn Surface + Send + Sync>;

/// `2^970`, half an ulp of `f64::MAX`.
fn half_ulp_of_max() -> f64 {
    f64::from_bits((1023u64 + 970) << 52)
}

fn tol() -> Tolerance {
    Tolerance::default()
}

fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

fn frame(origin: [f64; 3], z: [f64; 3], x_hint: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(origin[0], origin[1], origin[2]),
        Vector3::new(z[0], z[1], z[2]),
        Vector3::new(x_hint[0], x_hint[1], x_hint[2]),
        tol(),
    )
    .unwrap()
}

/// Axes exactly `e_x, e_y, e_z`.
fn axis_frame(origin: [f64; 3]) -> Frame {
    frame(origin, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn tilted_frame(origin: [f64; 3]) -> Frame {
    frame(origin, [1.0, 2.0, 3.0], [-3.0, 1.0, 0.5])
}

fn translation(t: [f64; 3]) -> RigidTransform {
    RigidTransform::new(axis_frame(t))
}

/// `X = (0, 1, 0)`, `Y = (-1, 0, 0)`, `Z = (0, 0, 1)`, all exact.
fn quarter_turn(t: [f64; 3]) -> RigidTransform {
    RigidTransform::new(frame(t, [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]))
}

fn tilted(t: [f64; 3]) -> RigidTransform {
    RigidTransform::new(tilted_frame(t))
}

fn at(axis: usize, value: f64) -> [f64; 3] {
    let mut c = [0.0; 3];
    c[axis] = value;
    c
}

fn coords(p: Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

fn length(c: [f64; 3]) -> f64 {
    Vector3::new(c[0], c[1], c[2]).length()
}

fn distance(a: Point3, b: Point3) -> f64 {
    (a - b).length()
}

fn up(x: f64) -> f64 {
    x.next_up()
}

fn down(x: f64) -> f64 {
    x.next_down()
}

fn moved(surface: &dyn Surface, t: &RigidTransform) -> Moved {
    surface
        .moved(t)
        .unwrap_or_else(|e| panic!("moved failed with {e:?}"))
}

fn overflows(surface: &dyn Surface, t: &RigidTransform) {
    assert_eq!(surface.moved(t).err(), Some(GeometryError::Overflow));
}

fn plane(f: Frame, u: ParameterRange, v: ParameterRange) -> Plane {
    Plane::new(f, u, v, tol()).unwrap()
}

fn cylinder(f: Frame, radius: f64, u: ParameterRange, v: ParameterRange) -> Cylinder {
    Cylinder::new(f, radius, u, v, tol()).unwrap()
}

fn cone(f: Frame, radius: f64, half_angle: f64, u: ParameterRange, v: ParameterRange) -> Cone {
    Cone::new(f, radius, half_angle, u, v, tol()).unwrap()
}

/// The origin of the frame of a moved plane, cylinder or cone.
fn frame_origin(m: &Moved) -> [f64; 3] {
    let any = m.as_any();
    if let Some(p) = any.downcast_ref::<Plane>() {
        coords(p.frame().origin())
    } else if let Some(c) = any.downcast_ref::<Cylinder>() {
        coords(c.frame().origin())
    } else {
        coords(
            any.downcast_ref::<Cone>()
                .expect("a Plane, Cylinder or Cone")
                .frame()
                .origin(),
        )
    }
}

fn as_cone(m: &Moved) -> &Cone {
    m.as_any().downcast_ref::<Cone>().expect("a Cone")
}

/// A plane, a cylinder and a cone, each with its frame origin at `origin`
/// and axes exactly `e_x, e_y, e_z`.
fn shapes_at(origin: [f64; 3]) -> Vec<(&'static str, Box<dyn Surface>)> {
    let u = range(0.5, 4.0);
    let v = range(-1.0, 1.5);
    vec![
        (
            "plane",
            Box::new(plane(axis_frame(origin), range(-1.0, 2.0), v)),
        ),
        (
            "cylinder",
            Box::new(cylinder(axis_frame(origin), 2.0, u, v)),
        ),
        ("cone", Box::new(cone(axis_frame(origin), 1.0, 0.3, u, v))),
    ]
}

// ---- overflow pair: Plane, Cylinder, Cone ----

#[test]
fn frame_origin_max_half_plus_max_half_is_exactly_max_one_ulp_more_overflows() {
    for axis in 0..3 {
        for sign in [1.0, -1.0] {
            let half = sign * (MAX / 2.0);
            let over = sign * (MAX / 2.0).next_up();
            for ((name, original), (_, past)) in shapes_at(at(axis, half))
                .iter()
                .zip(shapes_at(at(axis, over)))
            {
                let m = moved(&**original, &translation(at(axis, half)));
                assert_eq!(frame_origin(&m), at(axis, sign * MAX), "{name} axis {axis}");
                assert_eq!(m.u_domain(), original.u_domain());
                assert_eq!(m.v_domain(), original.v_domain());

                // One ulp more in the move, or in the shape's own origin.
                overflows(&**original, &translation(at(axis, over)));
                overflows(&*past, &translation(at(axis, half)));
            }
        }
    }
}

#[test]
fn moved_frames_at_the_edge_keep_exact_axes_and_other_fields() {
    let half = MAX / 2.0;
    let original = cylinder(
        axis_frame([half, 0.0, 0.0]),
        2.0,
        range(0.5, 4.0),
        range(-1.0, 1.5),
    );
    let m = moved(&original, &translation([half, 0.0, 0.0]));
    let c = m.as_any().downcast_ref::<Cylinder>().unwrap();
    assert_eq!(c.radius(), 2.0);
    assert_eq!(c.frame().x_axis(), Vector3::new(1.0, 0.0, 0.0));
    assert_eq!(c.frame().y_axis(), Vector3::new(0.0, 1.0, 0.0));
    assert_eq!(c.frame().z_axis(), Vector3::new(0.0, 0.0, 1.0));

    let original = cone(
        axis_frame([half, 0.0, 0.0]),
        1.0,
        0.3,
        range(0.5, 4.0),
        range(-1.0, 1.5),
    );
    let m = moved(&original, &translation([half, 0.0, 0.0]));
    let c = as_cone(&m);
    assert_eq!(c.radius(), original.radius());
    assert_eq!(c.half_angle(), original.half_angle());
    assert_eq!(c.frame().z_axis(), Vector3::new(0.0, 0.0, 1.0));
}

#[test]
fn a_tie_at_half_an_ulp_of_max_overflows_and_one_ulp_below_it_does_not() {
    // `MAX + 2^970` rounds to infinity; `MAX + next_down(2^970)` rounds to MAX.
    let tie = half_ulp_of_max();
    for (name, original) in shapes_at([MAX, 0.0, 0.0]) {
        overflows(&*original, &translation([tie, 0.0, 0.0]));
        let m = moved(&*original, &translation([down(tie), 0.0, 0.0]));
        assert_eq!(frame_origin(&m), [MAX, 0.0, 0.0], "{name}");
    }
}

#[test]
fn overflow_pair_through_a_rotation_on_each_shape() {
    // Quarter turn: (x, 0, 0) goes to (0, x, 0). The frame origin at
    // x = MAX/2 plus the move's translation y = MAX/2 gives (0, MAX, 0).
    let half = MAX / 2.0;
    let over = (MAX / 2.0).next_up();
    for ((name, original), (_, past)) in shapes_at([half, 0.0, 0.0])
        .iter()
        .zip(shapes_at([over, 0.0, 0.0]))
    {
        let m = moved(&**original, &quarter_turn([0.0, half, 0.0]));
        assert_eq!(frame_origin(&m), [0.0, MAX, 0.0], "{name}");
        overflows(&**original, &quarter_turn([0.0, over, 0.0]));
        overflows(&*past, &quarter_turn([0.0, half, 0.0]));
    }
}

#[test]
fn the_overflow_error_does_not_say_which_coordinate_failed() {
    let half = MAX / 2.0;
    let over = (MAX / 2.0).next_up();
    let p = plane(
        axis_frame([half, half, half]),
        range(0.0, 1.0),
        range(0.0, 1.0),
    );
    assert_eq!(
        p.moved(&translation([over, 0.0, 0.0])).err(),
        Some(GeometryError::Overflow)
    );
    assert_eq!(
        p.moved(&translation([over, over, over])).err(),
        Some(GeometryError::Overflow)
    );
}

// ---- domain ends ----

fn surfaces() -> Vec<(&'static str, Box<dyn Surface>)> {
    let f = tilted_frame([1.0, 2.0, 3.0]);
    vec![
        (
            "plane",
            Box::new(plane(f, range(-1.0, 2.0), range(0.5, 3.0))),
        ),
        (
            "cylinder, arc",
            Box::new(cylinder(f, 2.0, range(0.25, 5.0), range(-1.0, 1.5))),
        ),
        (
            "cylinder, full turn",
            Box::new(cylinder(
                axis_frame([0.0; 3]),
                2.0,
                ParameterRange::FULL_TURN,
                range(0.0, 3.0),
            )),
        ),
        (
            "cone, arc",
            Box::new(cone(f, 1.0, 0.3, range(0.25, 5.0), range(-0.5, 2.0))),
        ),
        (
            "cone, full turn",
            Box::new(cone(
                axis_frame([0.0; 3]),
                1.0,
                0.3,
                ParameterRange::FULL_TURN,
                range(0.0, 2.0),
            )),
        ),
    ]
}

fn transforms() -> Vec<(&'static str, RigidTransform)> {
    vec![
        ("identity", RigidTransform::IDENTITY),
        ("translation", translation([1e3, -2e3, 5e2])),
        ("quarter turn", quarter_turn([0.0; 3])),
        ("tilted", tilted([10.0, 20.0, 30.0])),
        ("tilted far", tilted([1e6, 0.0, 0.0])),
    ]
}

fn mid(r: ParameterRange) -> f64 {
    r.start() + r.length() / 2.0
}

#[test]
fn evaluate_and_normal_at_every_corner_of_the_domain_succeed() {
    for (name, s) in surfaces() {
        for (tname, t) in transforms() {
            let m = moved(&*s, &t);
            assert_eq!(m.u_domain(), s.u_domain(), "{name} / {tname}");
            assert_eq!(m.v_domain(), s.v_domain(), "{name} / {tname}");
            let (ud, vd) = (s.u_domain(), s.v_domain());
            for u in [ud.start(), ud.end()] {
                for v in [vd.start(), vd.end()] {
                    assert!(s.evaluate(u, v).is_ok());
                    assert!(m.evaluate(u, v).is_ok(), "{name} / {tname} at ({u}, {v})");
                    assert_eq!(m.normal(u, v).is_ok(), s.normal(u, v).is_ok());
                    assert!(m.normal(u, v).is_ok());
                }
            }
        }
    }
}

#[test]
fn evaluate_and_normal_one_step_outside_either_domain_fail_as_the_original() {
    for (name, s) in surfaces() {
        for (tname, t) in transforms() {
            let m = moved(&*s, &t);
            let (ud, vd) = (s.u_domain(), s.v_domain());
            let (um, vm) = (mid(ud), mid(vd));
            let cases = [
                (down(ud.start()), vm),
                (up(ud.end()), vm),
                (um, down(vd.start())),
                (um, up(vd.end())),
            ];
            for (u, v) in cases {
                let expected = s.evaluate(u, v).err();
                assert!(
                    matches!(expected, Some(GeometryError::ParameterOutOfDomain { .. })),
                    "{name}: {expected:?}"
                );
                assert_eq!(m.evaluate(u, v).err(), expected, "{name} / {tname}");
                assert_eq!(
                    m.normal(u, v).err(),
                    s.normal(u, v).err(),
                    "{name} / {tname}"
                );
                assert_eq!(
                    m.derivatives(u, v, 2).err(),
                    s.derivatives(u, v, 2).err(),
                    "{name} / {tname}"
                );
            }
        }
    }
}

#[test]
fn the_out_of_domain_error_names_the_parameter_and_the_domain_it_missed() {
    // Pins the literal, not only the equality with the original.
    for (name, s) in surfaces() {
        let m = moved(&*s, &tilted([1.0, 2.0, 3.0]));
        let (ud, vd) = (s.u_domain(), s.v_domain());
        let u = down(ud.start());
        let v = up(vd.end());
        let (um, vm) = (mid(ud), mid(vd));
        // The surface checks the parameters in its own order; with both
        // outside it is the original's order that counts. One at a time:
        assert_eq!(
            m.evaluate(u, vm).err(),
            Some(GeometryError::ParameterOutOfDomain {
                parameter: u,
                domain: ud
            }),
            "{name}"
        );
        assert_eq!(
            m.evaluate(um, v).err(),
            Some(GeometryError::ParameterOutOfDomain {
                parameter: v,
                domain: vd
            }),
            "{name}"
        );
        // Both outside: the original's choice.
        assert_eq!(m.evaluate(u, v).err(), s.evaluate(u, v).err(), "{name}");
    }
}

#[test]
fn a_nan_parameter_is_out_of_the_domain_before_and_after() {
    for (name, s) in surfaces() {
        let m = moved(&*s, &tilted([1.0, 2.0, 3.0]));
        let (um, vm) = (mid(s.u_domain()), mid(s.v_domain()));
        for (u, v) in [(f64::NAN, vm), (um, f64::NAN)] {
            for r in [s.evaluate(u, v), m.evaluate(u, v)] {
                assert!(
                    matches!(r, Err(GeometryError::ParameterOutOfDomain { .. })),
                    "{name}"
                );
            }
        }
    }
}

// ---- derivative orders ----

#[test]
fn derivatives_at_order_0_2_and_max_answer_as_the_original_does() {
    for (name, s) in surfaces() {
        for (tname, t) in transforms() {
            let m = moved(&*s, &t);
            let (ud, vd) = (s.u_domain(), s.v_domain());
            for u in [ud.start(), mid(ud), ud.end()] {
                for v in [vd.start(), mid(vd), vd.end()] {
                    for order in [0, 2, MAX_DERIVATIVE_ORDER] {
                        let original = s.derivatives(u, v, order);
                        let got = m.derivatives(u, v, order);
                        assert!(original.is_ok(), "{name} order {order}");
                        let got = got.unwrap_or_else(|e| panic!("{name}/{tname}: {e:?}"));
                        assert_eq!(got.point(), m.evaluate(u, v).unwrap());
                        // Every partial of total order up to `order`, none
                        // above it, and none of total order zero.
                        for total in 1..=order {
                            for j in 0..=total {
                                assert!(got.get(total - j, j).is_some(), "{name} {total}");
                            }
                        }
                        assert!(got.get(0, 0).is_none());
                        assert!(got.get(order + 1, 0).is_none());
                        assert!(got.get(0, order + 1).is_none());
                    }
                }
            }
        }
    }
}

#[test]
fn derivatives_one_past_the_maximum_order_fail_as_the_original_does() {
    let past = MAX_DERIVATIVE_ORDER + 1;
    let expected = GeometryError::UnsupportedDerivativeOrder {
        requested: past,
        max: MAX_DERIVATIVE_ORDER,
    };
    for (name, s) in surfaces() {
        for (tname, t) in transforms() {
            let m = moved(&*s, &t);
            let (ud, vd) = (s.u_domain(), s.v_domain());
            for (u, v) in [
                (ud.start(), vd.start()),
                (ud.end(), vd.end()),
                (mid(ud), mid(vd)),
            ] {
                assert_eq!(s.derivatives(u, v, past).err(), Some(expected));
                assert_eq!(
                    m.derivatives(u, v, past).err(),
                    Some(expected),
                    "{name}/{tname}"
                );
            }
            assert_eq!(
                m.derivatives(ud.start(), vd.start(), usize::MAX).err(),
                s.derivatives(ud.start(), vd.start(), usize::MAX).err()
            );
        }
    }
}

// ---- the cone's undefined normal ----

/// `2^-69`, one ulp of the default linear tolerance.
fn two_to_minus_69() -> f64 {
    f64::from_bits((1023u64 - 69) << 52)
}

/// A cone with its section radius exactly the default linear tolerance at
/// `v = 0`, so `radius_at(0.0) == linear`.
fn cone_at_the_threshold(f: Frame) -> Cone {
    let linear = tol().linear();
    cone(
        f,
        linear,
        std::f64::consts::FRAC_PI_4,
        range(0.5, 3.0),
        range(-1e-6, 1.0),
    )
}

#[test]
fn the_normal_is_undefined_at_a_radius_exactly_equal_to_linear() {
    // `r <= linear`: equality counts as undefined (not `<`). Just above it
    // the normal is defined, just below it is not. The ulps of `linear` are
    // 2^-69 (1e-5 lies in [2^-17, 2^-16)), so `v = +-2^-69` moves the radius
    // by one ulp: `v * tan(pi/4)` is a hair under 2^-69, which rounds to it.
    let linear = tol().linear();
    let step = two_to_minus_69();
    let original = cone_at_the_threshold(axis_frame([0.0; 3]));
    assert_eq!(original.radius_at(0.0).unwrap(), linear);
    assert_eq!(original.radius_at(step).unwrap(), up(linear));
    assert_eq!(original.radius_at(-step).unwrap(), down(linear));
    let u = 1.0;
    let sample = |s: &dyn Surface, v: f64| s.normal(u, v).err();

    for (tname, t) in transforms() {
        let m = moved(&original, &t);
        let c = as_cone(&m);
        // `radius_at` is position free: the same bits.
        for v in [-step, 0.0, step] {
            assert_eq!(c.radius_at(v).unwrap(), original.radius_at(v).unwrap());
        }
        // Equal to linear: undefined, in the original and after the move.
        let at = Some(GeometryError::UndefinedNormal { u, v: 0.0 });
        assert_eq!(sample(&original, 0.0), at);
        assert_eq!(sample(&*m, 0.0), at, "{tname}");
        // One ulp below: undefined.
        let below = Some(GeometryError::UndefinedNormal { u, v: -step });
        assert_eq!(sample(&original, -step), below);
        assert_eq!(sample(&*m, -step), below, "{tname}");
        // One ulp above: defined.
        assert!(original.normal(u, step).is_ok());
        assert!(m.normal(u, step).is_ok(), "{tname}");
    }
}

#[test]
fn the_undefined_normal_edge_in_v_is_the_same_two_doubles_before_and_after() {
    // A cone with its apex at v = 0: the radius is `v * tan(half_angle)`.
    // The first `v` whose radius exceeds `linear` is found by bisection on the
    // bit pattern; the double below it is undefined (`<=`), the double itself
    // defined.
    let linear = tol().linear();
    let original = cone(
        axis_frame([0.0; 3]),
        0.0,
        0.5,
        range(0.0, 3.0),
        range(0.0, 2.0),
    );
    let defined = |v: f64| original.radius_at(v).unwrap() > linear;
    let (mut lo, mut hi) = (0.0f64.to_bits(), 1.0f64.to_bits());
    assert!(!defined(f64::from_bits(lo)) && defined(f64::from_bits(hi)));
    while hi - lo > 1 {
        let m = lo + (hi - lo) / 2;
        if defined(f64::from_bits(m)) {
            hi = m;
        } else {
            lo = m;
        }
    }
    let (v_out, v_in) = (f64::from_bits(hi), f64::from_bits(lo));
    assert!(original.radius_at(v_out).unwrap() > linear);
    assert!(original.radius_at(v_in).unwrap() <= linear);
    let u = 1.0;

    for (tname, t) in transforms() {
        let m = moved(&original, &t);
        // Just inside the undefined region, just outside it, and the apex.
        for v in [0.0, v_in] {
            let expected = Some(GeometryError::UndefinedNormal { u, v });
            assert_eq!(original.normal(u, v).err(), expected);
            assert_eq!(m.normal(u, v).err(), expected, "{tname} v={v:e}");
        }
        assert!(original.normal(u, v_out).is_ok());
        assert!(m.normal(u, v_out).is_ok(), "{tname}");
        // The other side of the apex is not in this domain; far from it the
        // normal is defined everywhere.
        assert!(m.normal(u, 2.0).is_ok());
    }
}

#[test]
fn the_normal_threshold_does_not_depend_on_where_the_cone_is() {
    // The same edge for a cone 1e6 mm out, moved back by 1e6: `linear` is a
    // length of the surface, not a position.
    let linear = tol().linear();
    let step = two_to_minus_69();
    let original = cone_at_the_threshold(axis_frame([1e6, 0.0, 0.0]));
    let m = moved(&original, &translation([-1e6, 0.0, 0.0]));
    assert!(m.normal(1.0, 0.0).is_err());
    assert!(m.normal(1.0, -step).is_err());
    assert!(m.normal(1.0, step).is_ok());
    assert_eq!(as_cone(&m).radius_at(0.0).unwrap(), linear);
}

// ---- precision at the top of the stated range, and just over it ----

/// `|t.origin| + |shape origin| + terms`.
fn m_surface(t: &RigidTransform, shape_origin: [f64; 3], terms: f64) -> f64 {
    length(coords(t.frame().origin())) + length(shape_origin) + terms
}

/// The error of `moved.evaluate(u, v)` against
/// `t.apply_point(original.evaluate(u, v))` at the corners and the middle,
/// against `32 eps M` (`<=`), and 1e-7 mm when `claim_1e7`. `terms_at` gives
/// the shape's parameter terms of `M`.
fn check_precision(
    original: &dyn Surface,
    t: &RigidTransform,
    shape_origin: [f64; 3],
    terms_at: &dyn Fn(f64, f64) -> f64,
    claim_1e7: bool,
) {
    let m = moved(original, t);
    let (ud, vd) = (original.u_domain(), original.v_domain());
    for u in [ud.start(), mid(ud), ud.end()] {
        for v in [vd.start(), mid(vd), vd.end()] {
            let expected = t.apply_point(original.evaluate(u, v).unwrap()).unwrap();
            let got = m.evaluate(u, v).unwrap();
            let err = distance(got, expected);
            let bound = 32.0 * EPS * m_surface(t, shape_origin, terms_at(u, v));
            assert!(err <= bound, "({u}, {v}): {err:e} > {bound:e}");
            if claim_1e7 {
                assert!(err <= 1e-7, "({u}, {v}): {err:e} > 1e-7");
            }
        }
    }
}

fn check_all_shapes(place: [f64; 3], t: &RigidTransform, claim_1e7: bool) {
    let f = tilted_frame(place);
    // Parameter terms of M: `|u| + |v|` for a plane, `radius + |v|` for a
    // cylinder, `2 r(v) + |v|` for a cone.
    let p = plane(f, range(-1e3, 1e3), range(-1e3, 1e3));
    check_surface(&p, t, place, &|u, v| u.abs() + v.abs(), claim_1e7);
    let c = cylinder(f, 1e3, ParameterRange::FULL_TURN, range(-1e3, 1e3));
    check_surface(&c, t, place, &|_, v| 1e3 + v.abs(), claim_1e7);
    let k = cone(f, 1e3, 0.3, ParameterRange::FULL_TURN, range(-1e3, 1e3));
    let slope = 0.3f64.tan();
    check_surface(
        &k,
        t,
        place,
        &|_, v| 2.0 * (1e3 + v * slope).abs() + v.abs(),
        claim_1e7,
    );
}

fn check_surface(
    s: &dyn Surface,
    t: &RigidTransform,
    place: [f64; 3],
    terms_at: &dyn Fn(f64, f64) -> f64,
    claim_1e7: bool,
) {
    check_precision(s, t, place, terms_at, claim_1e7);
}

#[test]
fn moved_surfaces_meet_the_precision_bound_at_the_top_of_the_range() {
    for place in [[0.0; 3], [1e6, 0.0, 0.0]] {
        for move_by in [[1e6, 0.0, 0.0], [-1e6, 0.0, 0.0], [0.0, 1e6, 0.0]] {
            check_all_shapes(place, &tilted(move_by), true);
        }
    }
}

#[test]
fn moved_surfaces_meet_the_ulp_bound_just_over_the_top_of_the_range() {
    // 1e6 + one ulp, and 2e6: past the stated range, still within 32 eps M.
    for by in [1e6f64.next_up(), 2e6] {
        for place in [[0.0; 3], [1e6, 0.0, 0.0]] {
            for move_by in [[by, 0.0, 0.0], [-by, 0.0, 0.0]] {
                check_all_shapes(place, &tilted(move_by), false);
            }
        }
    }
}

#[test]
fn a_shape_far_out_moved_back_to_the_origin_is_exact_for_integer_data() {
    // Axis-aligned, integer origin and translation: every stored number is an
    // integer below 2^53, so there is no rounding and `==` holds.
    let place = [1e6, 0.0, 0.0];
    let t = translation([-1e6, 0.0, 0.0]);
    let original = plane(axis_frame(place), range(0.0, 10.0), range(0.0, 10.0));
    let m = moved(&original, &t);
    assert_eq!(frame_origin(&m), [0.0, 0.0, 0.0]);
    assert_eq!(coords(m.evaluate(10.0, 10.0).unwrap()), [10.0, 10.0, 0.0]);
    check_precision(&original, &t, place, &|u, v| u.abs() + v.abs(), true);
}
