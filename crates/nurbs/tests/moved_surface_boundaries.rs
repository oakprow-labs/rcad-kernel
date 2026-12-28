//! Boundary tests for `Surface::moved` on `NurbsSurface` (G1, part 3): a
//! control point at the overflow edge, breaks at repeated knots, the ends of
//! both domains, the derivative orders at and past `MAX_DERIVATIVE_ORDER`,
//! the normal where an edge collapses or where the partials are nearly
//! parallel, and the precision bounds at the top of the stated range and just
//! over it.
//!
//! A NURBS surface moves by moving its control points and keeping its knots
//! and weights, so the moved surface has the same degrees, knots, weights,
//! domains and breaks to the bit.
//!
//! Overflow constants, derived in exact arithmetic (Python `fractions`):
//! `MAX / 2 + MAX / 2 = MAX` exactly; `next_up(MAX / 2) + MAX / 2` is
//! `MAX + 2^970 = 2^1024 - 2^970`, halfway between `MAX` and `2^1024`, and
//! ties go to the even mantissa, which is `2^1024 = inf`. `2^970` is half an
//! ulp of `MAX`.
//!
//! The error is always the unit variant `GeometryError::Overflow`: it names no
//! control point, so which index overflows first cannot be seen. `NurbsError`
//! never arises, and `InvalidDirection` from the rebuild of a moved frame is
//! unreachable for a valid `Frame`, so neither is tested.
//!
//! The normal is undefined where `S_u` or `S_v` is exactly zero, and where the
//! sine of the angle between the unit partials is at most `16 eps` (`<=`).
//!
//! - A collapsed edge: its control points are equal, so after a move they are
//!   equal again (the same inputs, the same arithmetic) and the partial along
//!   it is exactly zero. The answer on the edge is unchanged by any move.
//! - Near parallel partials: `S_u = (1, 0, 0)`, `S_v = (1, s, 0)` with
//!   `s = 16 eps` give unit-vector cross product of length exactly `16 eps`
//!   (the squares in the length rounds to 1), so the sine is at the threshold
//!   and the normal is undefined; one ulp of `s` above it, defined; one below,
//!   undefined. A cube rotation without translation only permutes and negates
//!   components, so the same three answers hold bit for bit. For a tilted
//!   rotation, or any translation, the control points are rounded, which moves
//!   the sine by a few `eps` (a translation of `t` by `eps t`), so there the
//!   answer is only claimed away from the threshold, at `2 eps` and `64 eps`,
//!   and with no translation.
//!
//! Precision bounds use the spec's `T_0 = |t.origin| + max|P_i|` and, for a
//! first partial, `D_1 T_0` with `D_1 = 2 p / delta` for the smallest non-zero
//! knot span `delta` of that parameter (equal weights). Every comparison is
//! `<=`.

use geometry::{
    Frame, GeometryError, MAX_DERIVATIVE_ORDER, Point3, RigidTransform, Side, Surface, Vector3,
};
use numeric::Tolerance;
use rcad_nurbs::{KnotVector, NurbsSurface};
use std::sync::Arc;

const EPS: f64 = f64::EPSILON;
const MAX: f64 = f64::MAX;

type Moved = Arc<dyn Surface + Send + Sync>;

/// `2^970`, half an ulp of `f64::MAX`.
fn half_ulp_of_max() -> f64 {
    f64::from_bits((1023u64 + 970) << 52)
}

fn frame(origin: [f64; 3], z: [f64; 3], x_hint: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(origin[0], origin[1], origin[2]),
        Vector3::new(z[0], z[1], z[2]),
        Vector3::new(x_hint[0], x_hint[1], x_hint[2]),
        Tolerance::default(),
    )
    .unwrap()
}

fn translation(t: [f64; 3]) -> RigidTransform {
    RigidTransform::new(frame(t, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]))
}

/// `X = (0, 1, 0)`, `Y = (-1, 0, 0)`, `Z = (0, 0, 1)`, all exact.
fn quarter_turn(t: [f64; 3]) -> RigidTransform {
    RigidTransform::new(frame(t, [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]))
}

fn tilted(t: [f64; 3]) -> RigidTransform {
    RigidTransform::new(frame(t, [1.0, 2.0, 3.0], [-3.0, 1.0, 0.5]))
}

/// All 24 rotations that permute and negate the axes (no mirror), with no
/// translation. The axes are exact, so every moved number is a signed copy of
/// one input number plus zeros.
fn cube_rotations() -> Vec<RigidTransform> {
    let unit = |i: usize, sign: f64| {
        let mut c = [0.0; 3];
        c[i] = sign;
        c
    };
    let mut all = Vec::new();
    for zi in 0..3 {
        for zs in [1.0, -1.0] {
            for xi in (0..3).filter(|&i| i != zi) {
                for xs in [1.0, -1.0] {
                    all.push(RigidTransform::new(frame(
                        [0.0; 3],
                        unit(zi, zs),
                        unit(xi, xs),
                    )));
                }
            }
        }
    }
    assert_eq!(all.len(), 24);
    all
}

fn at(axis: usize, value: f64) -> [f64; 3] {
    let mut c = [0.0; 3];
    c[axis] = value;
    c
}

fn p(c: [f64; 3]) -> Point3 {
    Point3::new(c[0], c[1], c[2])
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

fn knots(degree: usize, k: &[f64]) -> KnotVector {
    KnotVector::new(degree, k.to_vec()).unwrap()
}

fn moved(surface: &dyn Surface, t: &RigidTransform) -> Moved {
    surface
        .moved(t)
        .unwrap_or_else(|e| panic!("moved failed with {e:?}"))
}

fn overflows(surface: &dyn Surface, t: &RigidTransform) {
    assert_eq!(surface.moved(t).err(), Some(GeometryError::Overflow));
}

fn as_nurbs(s: &Moved) -> &NurbsSurface {
    s.as_any()
        .downcast_ref::<NurbsSurface>()
        .expect("a NurbsSurface")
}

/// A bilinear patch on `[0, 1]^2`: points in the order `(0,0), (0,1), (1,0),
/// (1,1)`, i.e. index `i * 2 + j` for `u` index `i`, `v` index `j`.
fn bilinear(points: [[f64; 3]; 4]) -> NurbsSurface {
    NurbsSurface::new(
        knots(1, &[0.0, 0.0, 1.0, 1.0]),
        knots(1, &[0.0, 0.0, 1.0, 1.0]),
        points.map(p).to_vec(),
        vec![1.0; 4],
    )
    .unwrap()
}

/// Linear in `u` (2 points), quadratic Bezier in `v` (3 points): six control
/// points, index `i * 3 + j`.
fn two_by_three(points: [[f64; 3]; 6], weights: [f64; 6]) -> NurbsSurface {
    NurbsSurface::new(
        knots(1, &[0.0, 0.0, 1.0, 1.0]),
        knots(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        points.map(p).to_vec(),
        weights.to_vec(),
    )
    .unwrap()
}

/// Six points at the origin but for `points[index]`, at `value` on `axis`.
fn net_with_one_at(index: usize, axis: usize, value: f64) -> NurbsSurface {
    let mut points = [[0.0; 3]; 6];
    points[index] = at(axis, value);
    two_by_three(points, [1.0; 6])
}

// ---- a control point at the overflow edge ----

#[test]
fn a_control_point_at_max_half_moves_to_exactly_max_at_every_index_and_axis() {
    for index in 0..6 {
        for axis in 0..3 {
            for sign in [1.0, -1.0] {
                let half = sign * (MAX / 2.0);
                let original = net_with_one_at(index, axis, half);
                let m = moved(&original, &translation(at(axis, half)));
                let n = as_nurbs(&m);
                for (i, q) in n.control_points().iter().enumerate() {
                    let expected = if i == index { sign * MAX } else { half };
                    assert_eq!(coords(*q), at(axis, expected), "index {index} point {i}");
                }
                assert_eq!(n.weights(), original.weights());
                assert_eq!(n.u_knots().as_slice(), original.u_knots().as_slice());
                assert_eq!(n.v_knots().as_slice(), original.v_knots().as_slice());
                assert_eq!(n.u_degree(), original.u_degree());
                assert_eq!(n.v_degree(), original.v_degree());
            }
        }
    }
}

#[test]
fn a_control_point_one_ulp_past_max_half_overflows_at_every_index() {
    for index in 0..6 {
        for axis in 0..3 {
            for sign in [1.0, -1.0] {
                let half = sign * (MAX / 2.0);
                let over = sign * (MAX / 2.0).next_up();
                overflows(
                    &net_with_one_at(index, axis, over),
                    &translation(at(axis, half)),
                );
                overflows(
                    &net_with_one_at(index, axis, half),
                    &translation(at(axis, over)),
                );
            }
        }
    }
}

#[test]
fn which_control_point_overflows_first_is_not_reported() {
    let half = MAX / 2.0;
    let over = (MAX / 2.0).next_up();
    let t = translation([half, 0.0, 0.0]);
    for past in [
        [false, true, false, false, false, true],
        [false, false, false, false, false, true],
        [false, true, false, false, false, false],
        [true; 6],
    ] {
        let mut points = [[0.0; 3]; 6];
        for (i, &is_past) in past.iter().enumerate() {
            points[i][0] = if is_past { over } else { half };
        }
        let original = two_by_three(points, [1.0; 6]);
        assert_eq!(original.moved(&t).err(), Some(GeometryError::Overflow));
    }
}

#[test]
fn a_control_point_tie_at_half_an_ulp_of_max_overflows_and_one_ulp_below_does_not() {
    let tie = half_ulp_of_max();
    let original = net_with_one_at(4, 2, MAX);
    overflows(&original, &translation([0.0, 0.0, tie]));
    let m = moved(&original, &translation([0.0, 0.0, down(tie)]));
    let points = as_nurbs(&m).control_points();
    assert_eq!(points[4].z, MAX);
    assert_eq!(points[0].z, down(tie));
}

#[test]
fn a_control_point_overflow_through_a_rotation() {
    // Quarter turn: (x, 0, 0) goes to (0, x, 0).
    let half = MAX / 2.0;
    let over = (MAX / 2.0).next_up();
    let original = net_with_one_at(3, 0, half);
    let m = moved(&original, &quarter_turn([0.0, half, 0.0]));
    assert_eq!(coords(as_nurbs(&m).control_points()[3]), [0.0, MAX, 0.0]);
    overflows(&original, &quarter_turn([0.0, over, 0.0]));
    overflows(
        &net_with_one_at(3, 0, over),
        &quarter_turn([0.0, half, 0.0]),
    );
}

#[test]
fn a_rational_surface_keeps_its_weights_to_the_bit_at_the_edge() {
    let half = MAX / 2.0;
    let weights = [1.0, 2.5, 0.125, 1e-3, 4.0, 1.0];
    let mut points = [[0.0; 3]; 6];
    points[0] = [half, 0.0, 0.0];
    let original = two_by_three(points, weights);
    let m = moved(&original, &translation([half, 0.0, 0.0]));
    let n = as_nurbs(&m);
    assert_eq!(n.weights(), &weights);
    assert_eq!(coords(n.control_points()[0]), [MAX, 0.0, 0.0]);
}

// ---- breaks at repeated knots ----

/// A 5 by 5 net, quadratic in both parameters. `u` knots `0, 0, 0, 1, 1, 2, 2,
/// 2` (a double knot at 1: `C^0` there), `v` knots `0, 0, 0, 0.5, 0.5, 1, 1,
/// 1` (a double knot at 0.5). Points up to about 1e3 from the origin. Control
/// point `(i, j)` is at index `i * 5 + j`.
fn repeated_knot_surface(rational: bool) -> NurbsSurface {
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for i in 0..5u32 {
        for j in 0..5u32 {
            let x = 200.0 * f64::from(i) + f64::from((3 * i + j) % 5) * 7.0;
            let y = 150.0 * f64::from(j) + f64::from((2 * i + 3 * j) % 4) * 11.0;
            let z = f64::from((i * i + 2 * j) % 6) * 90.0 - 200.0;
            points.push(p([x, y, z]));
            let of = [1.0, 2.0, 0.5, 1.5, 0.75];
            weights.push(if rational {
                of[((i + 2 * j) % 5) as usize]
            } else {
                1.0
            });
        }
    }
    NurbsSurface::new(
        knots(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]),
        knots(2, &[0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]),
        points,
        weights,
    )
    .unwrap()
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

#[test]
fn breaks_at_repeated_knots_are_unchanged() {
    for rational in [false, true] {
        let original = repeated_knot_surface(rational);
        assert_eq!(original.u_breaks(), vec![1.0]);
        assert_eq!(original.v_breaks(), vec![0.5]);
        for (name, t) in transforms() {
            let m = moved(&original, &t);
            assert_eq!(m.u_breaks(), original.u_breaks(), "{name}");
            assert_eq!(m.v_breaks(), original.v_breaks(), "{name}");
            assert_eq!(m.u_breaks(), vec![1.0]);
            assert_eq!(m.v_breaks(), vec![0.5]);
            let n = as_nurbs(&m);
            assert_eq!(n.u_knots().as_slice(), original.u_knots().as_slice());
            assert_eq!(n.v_knots().as_slice(), original.v_knots().as_slice());
            assert_eq!(n.weights(), original.weights());
            assert_eq!(m.u_domain(), original.u_domain());
            assert_eq!(m.v_domain(), original.v_domain());
        }
    }
}

#[test]
fn a_break_stays_a_kink() {
    // The one-sided `S_u` differ across the double knot u = 1, before and
    // after the move; the surface itself is continuous there.
    let original = repeated_knot_surface(true);
    let m = moved(&original, &tilted([1e3, 0.0, 0.0]));
    for s in [&original as &dyn Surface, &*m] {
        for v in [0.25, 0.75] {
            let before = s
                .derivatives_from(1.0, v, 1, Side::Before, Side::After)
                .unwrap();
            let after = s
                .derivatives_from(1.0, v, 1, Side::After, Side::After)
                .unwrap();
            assert_ne!(before.get(1, 0), after.get(1, 0));
            assert!(distance(before.point(), after.point()) <= 1e-9);
        }
    }
}

// ---- domain ends ----

fn surfaces() -> Vec<(&'static str, NurbsSurface)> {
    let shifted = NurbsSurface::new(
        knots(2, &[-2.0, -2.0, -2.0, 0.5, 3.0, 3.0, 3.0]),
        knots(1, &[1.0, 1.0, 4.0, 4.0]),
        [
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 1.0],
            [1.0, 0.0, 2.0],
            [1.0, 1.0, 0.0],
            [2.0, 0.0, 1.0],
            [2.0, 1.0, 3.0],
            [3.0, 0.0, 0.0],
            [3.0, 1.0, 2.0],
        ]
        .map(p)
        .to_vec(),
        vec![1.0, 2.0, 1.0, 0.5, 1.0, 1.5, 1.0, 1.0],
    )
    .unwrap();
    vec![
        (
            "bilinear",
            bilinear([[0.0; 3], [0.0, 1.0, 1.0], [1.0, 0.0, 2.0], [1.0, 1.0, 0.0]]),
        ),
        ("repeated knots", repeated_knot_surface(true)),
        ("shifted domain", shifted),
    ]
}

fn mid(r: geometry::ParameterRange) -> f64 {
    r.start() + r.length() / 2.0
}

#[test]
fn evaluate_and_normal_at_every_corner_of_the_domain_succeed() {
    for (name, s) in surfaces() {
        for (tname, t) in transforms() {
            let m = moved(&s, &t);
            assert_eq!(m.u_domain(), s.u_domain(), "{name} / {tname}");
            assert_eq!(m.v_domain(), s.v_domain(), "{name} / {tname}");
            let (ud, vd) = (s.u_domain(), s.v_domain());
            for u in [ud.start(), ud.end()] {
                for v in [vd.start(), vd.end()] {
                    assert!(s.evaluate(u, v).is_ok());
                    assert!(m.evaluate(u, v).is_ok(), "{name} / {tname} at ({u}, {v})");
                    assert_eq!(m.normal(u, v).is_ok(), s.normal(u, v).is_ok());
                }
            }
        }
    }
}

#[test]
fn evaluate_one_step_outside_either_domain_fails_as_the_original_does() {
    for (name, s) in surfaces() {
        for (tname, t) in transforms() {
            let m = moved(&s, &t);
            let (ud, vd) = (s.u_domain(), s.v_domain());
            let (um, vm) = (mid(ud), mid(vd));
            for (u, v, parameter, domain) in [
                (down(ud.start()), vm, down(ud.start()), ud),
                (up(ud.end()), vm, up(ud.end()), ud),
                (um, down(vd.start()), down(vd.start()), vd),
                (um, up(vd.end()), up(vd.end()), vd),
            ] {
                let expected = GeometryError::ParameterOutOfDomain { parameter, domain };
                assert_eq!(s.evaluate(u, v).err(), Some(expected));
                assert_eq!(m.evaluate(u, v).err(), Some(expected), "{name} / {tname}");
                assert_eq!(m.normal(u, v).err(), s.normal(u, v).err());
                assert_eq!(m.derivatives(u, v, 2).err(), s.derivatives(u, v, 2).err());
            }
            // Both outside: the original's choice of which to report.
            let (u, v) = (down(ud.start()), up(vd.end()));
            assert!(s.evaluate(u, v).is_err());
            assert_eq!(m.evaluate(u, v).err(), s.evaluate(u, v).err());
        }
    }
}

#[test]
fn one_sided_derivatives_at_the_ends_fail_or_succeed_as_the_original_does() {
    // `Before` at a start and `After` at an end leave the domain, in either
    // parameter.
    for (name, s) in surfaces() {
        let m = moved(&s, &tilted([1.0, 2.0, 3.0]));
        let (ud, vd) = (s.u_domain(), s.v_domain());
        let (um, vm) = (mid(ud), mid(vd));
        let sides = [Side::Before, Side::After];
        let cases = [
            (ud.start(), vm),
            (ud.end(), vm),
            (um, vd.start()),
            (um, vd.end()),
            (ud.start(), vd.start()),
            (ud.end(), vd.end()),
        ];
        for (u, v) in cases {
            for us in sides {
                for vs in sides {
                    let original = s.derivatives_from(u, v, 1, us, vs);
                    let got = m.derivatives_from(u, v, 1, us, vs);
                    assert_eq!(
                        original.is_ok(),
                        got.is_ok(),
                        "{name} ({u}, {v}) {us:?} {vs:?}"
                    );
                    if let (Err(a), Err(b)) = (original, got) {
                        assert_eq!(a, b);
                    }
                }
            }
        }
        // Spelled out for one: Before at the start of u.
        assert_eq!(
            m.derivatives_from(ud.start(), vm, 1, Side::Before, Side::After)
                .err(),
            Some(GeometryError::SideOutOfDomain {
                parameter: ud.start(),
                side: Side::Before
            }),
            "{name}"
        );
        assert!(
            m.derivatives_from(ud.start(), vm, 1, Side::After, Side::After)
                .is_ok()
        );
        assert!(
            m.derivatives_from(ud.end(), vm, 1, Side::Before, Side::After)
                .is_ok()
        );
    }
}

#[test]
fn derivatives_at_order_0_2_and_max_answer_as_the_original_does() {
    for (name, s) in surfaces() {
        for (tname, t) in transforms() {
            let m = moved(&s, &t);
            let (ud, vd) = (s.u_domain(), s.v_domain());
            for u in [ud.start(), mid(ud), ud.end()] {
                for v in [vd.start(), mid(vd), vd.end()] {
                    for order in [0, 2, MAX_DERIVATIVE_ORDER] {
                        let original = s.derivatives(u, v, order);
                        let got = m.derivatives(u, v, order);
                        assert_eq!(
                            original.is_ok(),
                            got.is_ok(),
                            "{name}/{tname} order {order} at ({u}, {v}): {:?} vs {:?}",
                            original.as_ref().err(),
                            got.as_ref().err()
                        );
                        match (original, got) {
                            (Ok(_), Ok(got)) => {
                                for total in 1..=order {
                                    for j in 0..=total {
                                        assert!(got.get(total - j, j).is_some());
                                    }
                                }
                                assert!(got.get(0, 0).is_none());
                                assert!(got.get(order + 1, 0).is_none());
                            }
                            (Err(a), Err(b)) => assert_eq!(a, b),
                            _ => unreachable!(),
                        }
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
            let m = moved(&s, &t);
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
        }
    }
}

// ---- degenerate normals: a collapsed edge ----

/// `S(u, v) = u (1, v, 0)`: the edge `u = 0` is one point (the control points
/// `(0, 0)` and `(0, 1)` are equal), so `S_v = u (0, 1, 0)` is exactly zero
/// there. `S_u = (1, v, 0)`.
fn collapsed_edge() -> NurbsSurface {
    bilinear([
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
    ])
}

#[test]
fn the_normal_on_a_collapsed_edge_is_undefined_before_and_after() {
    let original = collapsed_edge();
    for v in [0.0, 0.25, 0.5, 1.0] {
        let expected = Some(GeometryError::UndefinedNormal { u: 0.0, v });
        assert_eq!(original.normal(0.0, v).err(), expected);
        for (name, t) in transforms() {
            let m = moved(&original, &t);
            assert_eq!(m.normal(0.0, v).err(), expected, "{name} v={v}");
        }
        for t in cube_rotations() {
            assert_eq!(moved(&original, &t).normal(0.0, v).err(), expected);
        }
    }
}

#[test]
fn the_normal_just_off_a_collapsed_edge_is_defined_before_and_after() {
    // `S_v = u (0, 1, 0)`: tiny but not zero, and its direction is all that
    // `normal` uses. 1e-200 is a normal (not subnormal) `f64`, so the moved
    // partial keeps its direction.
    let original = collapsed_edge();
    for u in [1e-200, 1e-100, 1e-3, 1.0] {
        let n = original.normal(u, 0.5).unwrap();
        assert_eq!(n, Vector3::new(0.0, 0.0, 1.0), "u={u:e}");
        for (name, t) in transforms() {
            let m = moved(&original, &t);
            let got = m
                .normal(u, 0.5)
                .unwrap_or_else(|e| panic!("{name} u={u:e}: {e:?}"));
            let expected = t.apply_vector(n).unwrap();
            // Sense kept, and within the rounding of the control points:
            // `eps |t|` is 1e-10 for the largest translation here.
            assert!(got.dot(expected) > 0.0, "{name} u={u:e}");
            assert!((got - expected).length() <= 1e-9, "{name} u={u:e}");
        }
    }
}

#[test]
fn a_cube_rotation_keeps_the_normal_of_a_collapsed_edge_exactly_in_step() {
    let original = collapsed_edge();
    for t in cube_rotations() {
        let m = moved(&original, &t);
        for u in [1e-200, 0.5, 1.0] {
            let expected = t.apply_vector(original.normal(u, 0.5).unwrap()).unwrap();
            assert_eq!(m.normal(u, 0.5).unwrap(), expected, "u={u:e}");
        }
    }
}

// ---- degenerate normals: nearly parallel partials ----

/// `S_u = (1, 0, 0)`, `S_v = (1, s, 0)`, both constant: the sine of the angle
/// between the partials is `s` up to a relative `eps`.
fn nearly_parallel(s: f64) -> NurbsSurface {
    bilinear([
        [0.0, 0.0, 0.0],
        [1.0, s, 0.0],
        [1.0, 0.0, 0.0],
        [2.0, s, 0.0],
    ])
}

#[test]
fn the_sine_threshold_16_eps_is_undefined_at_and_below_and_defined_above() {
    // `<=`: a sine exactly at 16 eps is undefined.
    let threshold = 16.0 * EPS;
    let at = nearly_parallel(threshold);
    let below = nearly_parallel(down(threshold));
    let above = nearly_parallel(up(threshold));
    let undefined = |s: &dyn Surface| {
        matches!(
            s.normal(0.5, 0.5),
            Err(GeometryError::UndefinedNormal { u: 0.5, v: 0.5 })
        )
    };
    assert!(undefined(&below));
    assert!(undefined(&at));
    assert!(!undefined(&above));
    // A cube rotation permutes and negates components: the sine is the same
    // double, so the same three answers.
    for t in cube_rotations() {
        let m_below = moved(&below, &t);
        let m_at = moved(&at, &t);
        let m_above = moved(&above, &t);
        assert!(undefined(&*m_below));
        assert!(undefined(&*m_at));
        assert!(!undefined(&*m_above));
    }
}

#[test]
fn well_inside_and_well_outside_the_sine_threshold_under_a_tilted_rotation() {
    // No translation: the rounding of the rotated control points moves the sine
    // by a few eps, so 2 eps (8 times under) and 64 eps (4 times over) stay on
    // their sides. A translation would add `eps |t|` and is not claimed.
    let near = nearly_parallel(2.0 * EPS);
    let far = nearly_parallel(64.0 * EPS);
    for t in [
        tilted([0.0; 3]),
        quarter_turn([0.0; 3]),
        RigidTransform::IDENTITY,
    ] {
        assert!(moved(&near, &t).normal(0.5, 0.5).is_err());
        assert!(moved(&far, &t).normal(0.5, 0.5).is_ok());
    }
    assert!(near.normal(0.5, 0.5).is_err());
    assert!(far.normal(0.5, 0.5).is_ok());
}

// ---- precision at the top of the stated range, and just over it ----

fn max_point_magnitude(s: &NurbsSurface) -> f64 {
    s.control_points()
        .iter()
        .map(|q| length(coords(*q)))
        .fold(0.0, f64::max)
}

/// `D_1 = 2 p / delta`, `delta` the smallest non-zero span of `knots`.
fn d_1(knots: &KnotVector) -> f64 {
    let delta = knots
        .as_slice()
        .windows(2)
        .map(|w| w[1] - w[0])
        .filter(|&s| s > 0.0)
        .fold(f64::INFINITY, f64::min);
    2.0 * knots.degree() as f64 / delta
}

fn check_surface_precision(s: &NurbsSurface, t: &RigidTransform, claim_1e7: bool) {
    let m = moved(s, t);
    let (ud, vd) = (s.u_domain(), s.v_domain());
    let t0 = length(coords(t.frame().origin())) + max_point_magnitude(s);
    for u in [ud.start(), mid(ud), ud.end()] {
        for v in [vd.start(), mid(vd), vd.end()] {
            let expected = t.apply_point(s.evaluate(u, v).unwrap()).unwrap();
            let err = distance(m.evaluate(u, v).unwrap(), expected);
            let bound = 32.0 * EPS * t0;
            assert!(err <= bound, "({u}, {v}): {err:e} > {bound:e}");
            if claim_1e7 {
                assert!(err <= 1e-7, "({u}, {v}): {err:e} > 1e-7");
            }
            let original = s.derivatives(u, v, 1).unwrap();
            let got = m.derivatives(u, v, 1).unwrap();
            for ((i, j), d) in [((1, 0), d_1(s.u_knots())), ((0, 1), d_1(s.v_knots()))] {
                let expected = t.apply_vector(original.get(i, j).unwrap()).unwrap();
                let err = (got.get(i, j).unwrap() - expected).length();
                let bound = 32.0 * EPS * d * t0;
                assert!(err <= bound, "S_{i}{j} at ({u}, {v}): {err:e} > {bound:e}");
            }
        }
    }
}

/// `repeated_knot_surface` (polynomial), its points moved by `place`.
fn placed(place: [f64; 3]) -> NurbsSurface {
    let base = repeated_knot_surface(false);
    let points = base
        .control_points()
        .iter()
        .map(|q| p([q.x + place[0], q.y + place[1], q.z + place[2]]))
        .collect();
    NurbsSurface::new(
        base.u_knots().clone(),
        base.v_knots().clone(),
        points,
        base.weights().to_vec(),
    )
    .unwrap()
}

#[test]
fn moved_nurbs_surfaces_meet_the_precision_bound_at_the_top_of_the_range() {
    for place in [[0.0; 3], [1e6, 0.0, 0.0]] {
        for move_by in [[1e6, 0.0, 0.0], [-1e6, 0.0, 0.0], [0.0, 1e6, 0.0]] {
            check_surface_precision(&placed(place), &tilted(move_by), true);
        }
    }
}

#[test]
fn moved_nurbs_surfaces_meet_the_ulp_bound_just_over_the_top_of_the_range() {
    // 1e6 + one ulp, and 2e6: past the stated range, still within the bound.
    for by in [1e6f64.next_up(), 2e6] {
        for place in [[0.0; 3], [1e6, 0.0, 0.0]] {
            for move_by in [[by, 0.0, 0.0], [-by, 0.0, 0.0]] {
                check_surface_precision(&placed(place), &tilted(move_by), false);
            }
        }
    }
}

#[test]
fn a_surface_far_out_moved_back_to_the_origin_is_exact_for_integer_data() {
    let far = 1e6;
    let original = bilinear([
        [far, 0.0, 0.0],
        [far, 3.0, 0.0],
        [far + 2.0, 0.0, 1.0],
        [far + 2.0, 3.0, 1.0],
    ]);
    let m = moved(&original, &translation([-far, 0.0, 0.0]));
    let points: Vec<[f64; 3]> = as_nurbs(&m)
        .control_points()
        .iter()
        .map(|q| coords(*q))
        .collect();
    assert_eq!(
        points,
        vec![
            [0.0, 0.0, 0.0],
            [0.0, 3.0, 0.0],
            [2.0, 0.0, 1.0],
            [2.0, 3.0, 1.0]
        ]
    );
}
