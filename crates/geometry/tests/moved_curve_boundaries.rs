//! Boundary tests for `Curve::moved` on `Line`, `Circle` and `Ellipse` (G1,
//! part 2): overflow at and one step past `f64::MAX`, the ends of the
//! domain, the derivative orders at and past `MAX_DERIVATIVE_ORDER`, and the
//! precision bounds at the top of the stated range and just over it.
//!
//! The moved curve has the same type, domain and parameter as the original,
//! so every answer at a boundary of the parameter (`ParameterOutOfDomain`,
//! `UnsupportedDerivativeOrder`) is the original's, to the bit, and is checked
//! against a literal as well as against the original.
//!
//! Overflow constants, derived in exact arithmetic (Python `fractions`):
//! `MAX / 2 + MAX / 2 = MAX` exactly; `next_up(MAX / 2) + MAX / 2` is
//! `MAX + 2^970 = 2^1024 - 2^970`, halfway between `MAX` and `2^1024`, and
//! ties go to the even mantissa, which is `2^1024 = inf`. `2^970` is half an
//! ulp of `MAX`: the smallest addend that overflows `MAX`.
//!
//! `InvalidDirection` from the rebuild of a moved frame (or of a moved line's
//! direction) is unreachable for a valid `Frame` or `Line`: rotated unit
//! vectors are unit to within rounding, so no test reaches it. The only error
//! a move returns is the unit variant `Overflow`, which carries no index and
//! no coordinate.
//!
//! Error bounds use `<=`.

use numeric::Tolerance;
use rcad_geometry::{
    Circle, Curve, Ellipse, Frame, GeometryError, Line, MAX_DERIVATIVE_ORDER, ParameterRange,
    Point3, RigidTransform, Vector3,
};
use std::f64::consts::TAU;
use std::sync::Arc;

const EPS: f64 = f64::EPSILON;
const MAX: f64 = f64::MAX;

type Moved = Arc<dyn Curve + Send + Sync>;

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

fn translation(t: [f64; 3]) -> RigidTransform {
    RigidTransform::new(axis_frame(t))
}

/// `X = (0, 1, 0)`, `Y = (-1, 0, 0)`, `Z = (0, 0, 1)`, all exact.
fn quarter_turn(t: [f64; 3]) -> RigidTransform {
    RigidTransform::new(frame(t, [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]))
}

/// No axis-aligned axis.
fn tilted(t: [f64; 3]) -> RigidTransform {
    RigidTransform::new(frame(t, [1.0, 2.0, 3.0], [-3.0, 1.0, 0.5]))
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

fn moved(curve: &dyn Curve, t: &RigidTransform) -> Moved {
    curve
        .moved(t)
        .unwrap_or_else(|e| panic!("moved failed with {e:?}"))
}

fn overflows(curve: &dyn Curve, t: &RigidTransform) {
    assert_eq!(curve.moved(t).err(), Some(GeometryError::Overflow));
}

fn line(origin: [f64; 3], direction: [f64; 3], domain: ParameterRange) -> Line {
    Line::new(
        Point3::new(origin[0], origin[1], origin[2]),
        Vector3::new(direction[0], direction[1], direction[2]),
        domain,
        tol(),
    )
    .unwrap()
}

fn circle(f: Frame, radius: f64, domain: ParameterRange) -> Circle {
    Circle::new(f, radius, domain, tol()).unwrap()
}

fn ellipse(f: Frame, a: f64, b: f64, domain: ParameterRange) -> Ellipse {
    Ellipse::new(f, a, b, domain, tol()).unwrap()
}

fn as_line(c: &Moved) -> &Line {
    c.as_any().downcast_ref::<Line>().expect("a Line")
}

fn as_circle(c: &Moved) -> &Circle {
    c.as_any().downcast_ref::<Circle>().expect("a Circle")
}

fn as_ellipse(c: &Moved) -> &Ellipse {
    c.as_any().downcast_ref::<Ellipse>().expect("an Ellipse")
}

// ---- overflow pair: Line, Circle, Ellipse ----

#[test]
fn line_origin_max_half_plus_max_half_is_exactly_max_one_ulp_more_overflows() {
    // Direction along x: its rotation by the identity and its renormalisation
    // are exact, so it can be compared with `==`.
    for axis in 0..3 {
        for sign in [1.0, -1.0] {
            let half = sign * (MAX / 2.0);
            let over = sign * (MAX / 2.0).next_up();
            let domain = range(-2.0, 3.0);
            let original = line(at(axis, half), [1.0, 0.0, 0.0], domain);

            let m = moved(&original, &translation(at(axis, half)));
            let l = as_line(&m);
            assert_eq!(coords(l.origin()), at(axis, sign * MAX), "axis {axis}");
            assert_eq!(l.direction(), Vector3::new(1.0, 0.0, 0.0));
            assert_eq!(m.domain(), domain);

            overflows(&original, &translation(at(axis, over)));
            // One ulp more on the origin instead, moved by exactly MAX / 2.
            let original = line(at(axis, over), [1.0, 0.0, 0.0], domain);
            overflows(&original, &translation(at(axis, half)));
        }
    }
}

#[test]
fn circle_centre_max_half_plus_max_half_is_exactly_max_one_ulp_more_overflows() {
    for axis in 0..3 {
        for sign in [1.0, -1.0] {
            let half = sign * (MAX / 2.0);
            let over = sign * (MAX / 2.0).next_up();
            let domain = range(0.25, 5.0);
            let original = circle(axis_frame(at(axis, half)), 2.5, domain);

            let m = moved(&original, &translation(at(axis, half)));
            let c = as_circle(&m);
            assert_eq!(coords(c.frame().origin()), at(axis, sign * MAX));
            assert_eq!(c.frame().x_axis(), Vector3::new(1.0, 0.0, 0.0));
            assert_eq!(c.frame().y_axis(), Vector3::new(0.0, 1.0, 0.0));
            assert_eq!(c.frame().z_axis(), Vector3::new(0.0, 0.0, 1.0));
            assert_eq!(c.radius(), 2.5);
            assert_eq!(m.domain(), domain);

            overflows(&original, &translation(at(axis, over)));
            let original = circle(axis_frame(at(axis, over)), 2.5, domain);
            overflows(&original, &translation(at(axis, half)));
        }
    }
}

#[test]
fn ellipse_centre_max_half_plus_max_half_is_exactly_max_one_ulp_more_overflows() {
    for axis in 0..3 {
        for sign in [1.0, -1.0] {
            let half = sign * (MAX / 2.0);
            let over = sign * (MAX / 2.0).next_up();
            let domain = range(1.0, 5.0);
            let original = ellipse(axis_frame(at(axis, half)), 4.0, 2.0, domain);

            let m = moved(&original, &translation(at(axis, half)));
            let e = as_ellipse(&m);
            assert_eq!(coords(e.frame().origin()), at(axis, sign * MAX));
            assert_eq!(e.frame().x_axis(), Vector3::new(1.0, 0.0, 0.0));
            assert_eq!((e.x_radius(), e.y_radius()), (4.0, 2.0));
            assert_eq!(m.domain(), domain);

            overflows(&original, &translation(at(axis, over)));
            let original = ellipse(axis_frame(at(axis, over)), 4.0, 2.0, domain);
            overflows(&original, &translation(at(axis, half)));
        }
    }
}

#[test]
fn a_tie_at_half_an_ulp_of_max_overflows_and_one_ulp_below_it_does_not() {
    // `MAX + 2^970` rounds to infinity; `MAX + next_down(2^970)` rounds to MAX.
    let tie = half_ulp_of_max();
    let domain = range(0.0, 1.0);
    let line_at_max = line([MAX, 0.0, 0.0], [0.0, 1.0, 0.0], domain);
    let circle_at_max = circle(axis_frame([MAX, 0.0, 0.0]), 1.0, ParameterRange::FULL_TURN);
    let ellipse_at_max = ellipse(
        axis_frame([MAX, 0.0, 0.0]),
        2.0,
        1.0,
        ParameterRange::FULL_TURN,
    );
    let curves: [&dyn Curve; 3] = [&line_at_max, &circle_at_max, &ellipse_at_max];
    for c in curves {
        overflows(c, &translation([tie, 0.0, 0.0]));
        let m = c.moved(&translation([down(tie), 0.0, 0.0])).unwrap();
        let origin = if let Some(l) = m.as_any().downcast_ref::<Line>() {
            l.origin()
        } else if let Some(c) = m.as_any().downcast_ref::<Circle>() {
            c.frame().origin()
        } else {
            as_ellipse(&m).frame().origin()
        };
        assert_eq!(coords(origin), [MAX, 0.0, 0.0]);
    }
}

#[test]
fn overflow_pair_through_a_rotation_on_each_shape() {
    // Quarter turn: (x, 0, 0) goes to (0, x, 0). The shape's origin sits at
    // x = MAX/2 and the move's own translation at y = MAX/2, so the moved
    // origin is (0, MAX/2 + MAX/2, 0) = (0, MAX, 0); one ulp more overflows.
    let half = MAX / 2.0;
    let over = (MAX / 2.0).next_up();
    let at_x = |v: f64| [v, 0.0, 0.0];
    let domain = range(0.0, 1.0);

    let l = line(at_x(half), [0.0, 0.0, 1.0], domain);
    let c = circle(axis_frame(at_x(half)), 1.0, domain);
    let e = ellipse(axis_frame(at_x(half)), 2.0, 1.0, domain);
    let shapes: [&dyn Curve; 3] = [&l, &c, &e];
    for shape in shapes {
        let m = moved(shape, &quarter_turn([0.0, half, 0.0]));
        let origin = if let Some(l) = m.as_any().downcast_ref::<Line>() {
            l.origin()
        } else if let Some(c) = m.as_any().downcast_ref::<Circle>() {
            c.frame().origin()
        } else {
            as_ellipse(&m).frame().origin()
        };
        assert_eq!(coords(origin), [0.0, MAX, 0.0]);
        overflows(shape, &quarter_turn([0.0, over, 0.0]));
    }
    // And the shape's own coordinate one ulp more, the move at MAX/2.
    let l = line(at_x(over), [0.0, 0.0, 1.0], domain);
    overflows(&l, &quarter_turn([0.0, half, 0.0]));
    let c = circle(axis_frame(at_x(over)), 1.0, domain);
    overflows(&c, &quarter_turn([0.0, half, 0.0]));
    let e = ellipse(axis_frame(at_x(over)), 2.0, 1.0, domain);
    overflows(&e, &quarter_turn([0.0, half, 0.0]));
}

#[test]
fn the_overflow_error_does_not_say_which_coordinate_failed() {
    // Two coordinates past the edge at once, and one: the same unit variant.
    let half = MAX / 2.0;
    let over = (MAX / 2.0).next_up();
    let l = line([half, half, half], [0.0, 0.0, 1.0], range(0.0, 1.0));
    let one = translation([over, 0.0, 0.0]);
    let all = translation([over, over, over]);
    assert_eq!(l.moved(&one).err(), Some(GeometryError::Overflow));
    assert_eq!(l.moved(&all).err(), Some(GeometryError::Overflow));
}

// ---- domain ends ----

/// The shapes with their parameter domains, non-zero starts included.
fn curves() -> Vec<(&'static str, Box<dyn Curve>)> {
    vec![
        (
            "line",
            Box::new(line([1.0, 2.0, 3.0], [1.0, 2.0, 2.0], range(-2.0, 3.0))),
        ),
        (
            "line from zero",
            Box::new(line([0.0; 3], [0.0, 0.0, 1.0], range(0.0, 5.0))),
        ),
        (
            "circle, full turn",
            Box::new(circle(
                frame([1.0, 2.0, 3.0], [1.0, 2.0, 3.0], [-3.0, 1.0, 0.5]),
                2.5,
                ParameterRange::FULL_TURN,
            )),
        ),
        (
            "circle, arc",
            Box::new(circle(axis_frame([0.0; 3]), 2.5, range(0.25, 5.0))),
        ),
        (
            "ellipse, full turn",
            Box::new(ellipse(
                frame([1.0, 2.0, 3.0], [1.0, 2.0, 3.0], [-3.0, 1.0, 0.5]),
                4.0,
                2.0,
                ParameterRange::FULL_TURN,
            )),
        ),
        (
            "ellipse, arc",
            Box::new(ellipse(axis_frame([0.0; 3]), 4.0, 2.0, range(-1.0, 1.0))),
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

#[test]
fn evaluate_at_the_start_and_end_of_the_domain_succeeds() {
    for (name, c) in curves() {
        for (tname, t) in transforms() {
            let m = moved(&*c, &t);
            let d = c.domain();
            assert_eq!(m.domain(), d, "{name} / {tname}");
            for u in [d.start(), d.end()] {
                assert!(c.evaluate(u).is_ok());
                assert!(m.evaluate(u).is_ok(), "{name} / {tname} at {u}");
            }
        }
    }
}

#[test]
fn evaluate_one_step_outside_the_domain_fails_as_the_original_does() {
    for (name, c) in curves() {
        for (tname, t) in transforms() {
            let m = moved(&*c, &t);
            let d = c.domain();
            for u in [down(d.start()), up(d.end())] {
                let expected = GeometryError::ParameterOutOfDomain {
                    parameter: u,
                    domain: d,
                };
                assert_eq!(c.evaluate(u).err(), Some(expected));
                assert_eq!(m.evaluate(u).err(), Some(expected), "{name} / {tname}");
            }
        }
    }
}

#[test]
fn the_domain_test_is_closed_at_both_ends_and_open_beyond() {
    // `start..=end`: both ends in, the next double on either side out. The
    // midpoint and the ends of a full turn too.
    let full = circle(axis_frame([0.0; 3]), 1.0, ParameterRange::FULL_TURN);
    let m = moved(&full, &tilted([5.0, 5.0, 5.0]));
    assert!(m.evaluate(0.0).is_ok());
    assert!(m.evaluate(TAU).is_ok());
    assert!(m.evaluate(down(0.0)).is_err());
    assert!(m.evaluate(up(TAU)).is_err());
    assert!(m.evaluate(down(TAU)).is_ok());
    assert!(m.evaluate(up(0.0)).is_ok());
}

#[test]
fn a_nan_parameter_is_out_of_the_domain_before_and_after() {
    for (name, c) in curves() {
        let m = moved(&*c, &tilted([1.0, 2.0, 3.0]));
        assert!(
            matches!(
                c.evaluate(f64::NAN),
                Err(GeometryError::ParameterOutOfDomain { .. })
            ),
            "{name}"
        );
        assert!(
            matches!(
                m.evaluate(f64::NAN),
                Err(GeometryError::ParameterOutOfDomain { .. })
            ),
            "{name}"
        );
    }
}

// ---- derivative orders ----

#[test]
fn derivatives_at_order_0_2_and_max_answer_as_the_original_does() {
    for (name, c) in curves() {
        for (tname, t) in transforms() {
            let m = moved(&*c, &t);
            let d = c.domain();
            let mid = d.start() + d.length() / 2.0;
            for u in [d.start(), mid, d.end()] {
                for order in [0, 2, MAX_DERIVATIVE_ORDER] {
                    let original = c.derivatives(u, order);
                    let got = m.derivatives(u, order);
                    assert!(original.is_ok(), "{name} order {order}");
                    let got = got.unwrap_or_else(|e| panic!("{name}/{tname}: {e:?}"));
                    let original = original.unwrap();
                    // The same point as `evaluate`, and every requested
                    // order present, none beyond it.
                    assert_eq!(got.point(), m.evaluate(u).unwrap());
                    for k in 1..=order {
                        assert!(got.get(k).is_some(), "{name} order {k}");
                        assert!(original.get(k).is_some());
                    }
                    assert!(got.get(order + 1).is_none());
                    assert!(got.get(0).is_none());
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
    for (name, c) in curves() {
        for (tname, t) in transforms() {
            let m = moved(&*c, &t);
            let d = c.domain();
            for u in [d.start(), d.end()] {
                assert_eq!(c.derivatives(u, past).err(), Some(expected));
                assert_eq!(
                    m.derivatives(u, past).err(),
                    Some(expected),
                    "{name}/{tname}"
                );
            }
            // Much larger orders fail the same way, without allocating them.
            assert_eq!(
                m.derivatives(d.start(), usize::MAX).err(),
                c.derivatives(d.start(), usize::MAX).err()
            );
        }
    }
}

#[test]
fn derivatives_outside_the_domain_fail_before_the_order_is_looked_at() {
    // Out of the domain *and* past the order: whichever error the original
    // gives first, the moved curve gives.
    let past = MAX_DERIVATIVE_ORDER + 1;
    for (name, c) in curves() {
        let m = moved(&*c, &tilted([1.0, 2.0, 3.0]));
        let d = c.domain();
        for u in [down(d.start()), up(d.end())] {
            for order in [0, 2, MAX_DERIVATIVE_ORDER, past] {
                let original = c.derivatives(u, order).err();
                assert!(original.is_some(), "{name}");
                assert_eq!(
                    m.derivatives(u, order).err(),
                    original,
                    "{name} order {order}"
                );
            }
        }
    }
}

// ---- precision at the top of the stated range, and just over it ----

/// `M` of the spec: `|t.origin|` plus the magnitudes of the terms that make
/// the shape's point: its origin (or centre) and the parameter terms.
/// `terms` is that second part, passed by the caller.
fn m_curve(t: &RigidTransform, shape_origin: [f64; 3], terms: f64) -> f64 {
    length(coords(t.frame().origin())) + length(shape_origin) + terms
}

/// For a shape at `place`, moved by `t`, the error of `moved.evaluate(u)`
/// against `t.apply_point(original.evaluate(u))` at the ends and middle of
/// the domain, checked against `32 eps M` (`<=`), and against 1e-7 mm when
/// `claim_1e7`.
fn check_precision(
    original: &dyn Curve,
    t: &RigidTransform,
    shape_origin: [f64; 3],
    terms_at: &dyn Fn(f64) -> f64,
    claim_1e7: bool,
) {
    let m = moved(original, t);
    let d = original.domain();
    let mid = d.start() + d.length() / 2.0;
    for u in [d.start(), mid, d.end()] {
        let expected = t.apply_point(original.evaluate(u).unwrap()).unwrap();
        let got = m.evaluate(u).unwrap();
        let err = distance(got, expected);
        let bound = 32.0 * EPS * m_curve(t, shape_origin, terms_at(u));
        assert!(err <= bound, "u={u}: {err:e} > {bound:e}");
        if claim_1e7 {
            assert!(err <= 1e-7, "u={u}: {err:e} > 1e-7");
        }
    }
}

#[test]
fn moved_curves_meet_the_precision_bound_at_the_top_of_the_range() {
    // Shapes at the world origin and 1e6 mm out; moves of 1e6 mm, out and
    // back, with a tilted rotation. M's parameter terms: `|u|` for a line, the
    // radius for a circle, `a + b` for an ellipse.
    let far = [1e6, 0.0, 0.0];
    for place in [[0.0; 3], far] {
        for move_by in [[1e6, 0.0, 0.0], [-1e6, 0.0, 0.0], [0.0, 1e6, 0.0]] {
            let t = tilted(move_by);
            let l = line(place, [1.0, 2.0, 2.0], range(-1e3, 1e3));
            check_precision(&l, &t, place, &|u| u.abs(), true);
            let c = circle(axis_frame(place), 1e3, ParameterRange::FULL_TURN);
            check_precision(&c, &t, place, &|_| 1e3, true);
            let e = ellipse(axis_frame(place), 1e3, 5e2, ParameterRange::FULL_TURN);
            check_precision(&e, &t, place, &|_| 1.5e3, true);
        }
    }
}

#[test]
fn moved_curves_meet_the_ulp_bound_just_over_the_top_of_the_range() {
    // 1e6 + one ulp, and 2e6: past the stated range, still within 32 eps M.
    // The 1e-7 claim is not made here.
    for by in [1e6f64.next_up(), 2e6] {
        for place in [[0.0; 3], [1e6, 0.0, 0.0]] {
            for move_by in [[by, 0.0, 0.0], [-by, 0.0, 0.0]] {
                let t = tilted(move_by);
                let l = line(place, [1.0, 2.0, 2.0], range(-1e3, 1e3));
                check_precision(&l, &t, place, &|u| u.abs(), false);
                let c = circle(axis_frame(place), 1e3, ParameterRange::FULL_TURN);
                check_precision(&c, &t, place, &|_| 1e3, false);
                let e = ellipse(axis_frame(place), 1e3, 5e2, ParameterRange::FULL_TURN);
                check_precision(&e, &t, place, &|_| 1.5e3, false);
            }
        }
    }
}

#[test]
fn a_shape_far_out_moved_back_to_the_origin_keeps_the_bound() {
    // Shape at 1e6, move by -1e6 (identity rotation): the result is near the
    // origin but M is still 2e6 + terms, since the cancellation loses the
    // low digits of the stored 1e6.
    let place = [1e6, 0.0, 0.0];
    let t = translation([-1e6, 0.0, 0.0]);
    let l = line(place, [0.0, 1.0, 0.0], range(0.0, 10.0));
    check_precision(&l, &t, place, &|u| u.abs(), true);
    let m = moved(&l, &t);
    // Exact: integers, no rounding anywhere.
    assert_eq!(coords(as_line(&m).origin()), [0.0, 0.0, 0.0]);
    assert_eq!(coords(m.evaluate(10.0).unwrap()), [0.0, 10.0, 0.0]);
}

#[test]
fn a_line_near_max_moves_when_only_a_partial_sum_passes_max() {
    // The half turn about `(1, 1, 1)` takes `(m, m, m)` to itself. Two terms
    // of `2/3 m` in each component add past `MAX` before the `-1/3 m` one, but
    // the moved origin is finite, so the move succeeds.
    let m = 0.9 * MAX;
    let t = RigidTransform::new(frame([0.0; 3], [2.0, 2.0, -1.0], [-1.0, 2.0, 2.0]));
    let original = line([m; 3], [1.0, 0.0, 0.0], range(0.0, 1.0));
    let moved_line = moved(&original, &t);
    let got = coords(as_line(&moved_line).origin());
    let bound = (32.0 * EPS * 3.0) * m;
    for (k, g) in got.iter().enumerate() {
        assert!((g - m).abs() <= bound, "origin[{k}] = {g:e}");
    }
    // A translation of `m` on top cannot fit.
    let far = RigidTransform::new(frame([m; 3], [2.0, 2.0, -1.0], [-1.0, 2.0, 2.0]));
    overflows(&original, &far);
}
