use super::curve2::{Flat, check_pcurve};
use super::{assert_turn_limit, range, tilted_frame};
use numeric::Tolerance;
use rcad_geometry::{
    Circle, Circle2, Curve, Curve2, Ellipse, Ellipse2, GeometryError, ParameterRange, Plane,
    Point2, Point3, Surface, Vector2, Vector3, Winding,
};
use shape_checks::{ROUNDING, check_curve};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

const FULL: ParameterRange = ParameterRange::FULL_TURN;
const EPS: f64 = f64::EPSILON;

fn t() -> Tolerance {
    Tolerance::default()
}

fn v(u: f64, v: f64) -> Vector2 {
    Vector2::new(u, v)
}

fn centre() -> Point2 {
    Point2::new(3.0, 4.0)
}

fn ellipse2(centre: Point2, start: Vector2, quarter: Vector2, domain: ParameterRange) -> Ellipse2 {
    Ellipse2::new(centre, start, quarter, domain, t()).unwrap()
}

/// Two vectors, and the same two swapped.
fn pairs() -> [(Vector2, Vector2); 2] {
    let (a, b) = (v(1.2, -1.6), v(0.5, 3.0));
    [(a, b), (b, a)]
}

// The contract every curve meets, through a lift to z = 0.
#[test]
fn meets_the_curve_contract() {
    for (start, quarter) in pairs() {
        for domain in [FULL, range(-4.0, -1.0)] {
            // 0.0048 * (2 + 3.05) is 0.025.
            check_curve(&Flat(ellipse2(centre(), start, quarter, domain)), 5, 0.04);
        }
    }
}

// The point at t = 0 is centre + start, and a quarter turn later
// centre + quarter, whether or not the vectors are perpendicular.
#[test]
fn the_vectors_are_the_points_at_zero_and_a_quarter_turn() {
    for (start, quarter) in pairs() {
        let e = ellipse2(centre(), start, quarter, FULL);
        assert_eq!(
            e.evaluate(0.0),
            Ok(Point2::new(3.0 + start.u, 4.0 + start.v))
        );
        for (t, vector, sign) in [(FRAC_PI_2, quarter, 1.0), (PI, start, -1.0)] {
            let actual = e.evaluate(t).unwrap();
            let expected = Point2::new(3.0 + sign * vector.u, 4.0 + sign * vector.v);
            assert!((actual.u - expected.u).abs() < ROUNDING, "{t}: {actual:?}");
            assert!((actual.v - expected.v).abs() < ROUNDING, "{t}: {actual:?}");
        }
        assert_eq!(e.derivatives(0.0, 1).unwrap().get(1), Some(quarter));
        assert_eq!(e.centre(), centre());
        assert_eq!((e.start(), e.quarter()), (start, quarter));
        assert_eq!(e.domain(), FULL);
    }
}

// Writing p - centre = alpha * start + beta * quarter, every point has
// alpha^2 + beta^2 = 1. The division by the cross product is what magnifies
// rounding when the vectors are nearly parallel.
#[test]
fn points_satisfy_the_implicit_equation() {
    let cases = [
        pairs()[0],
        pairs()[1],
        (v(1.0, 0.0), v(1.0, 1e-3)),
        (v(1e3, 1.0), v(-1e-3, 1.0)),
    ];
    for (start, quarter) in cases {
        let e = ellipse2(centre(), start, quarter, FULL);
        let det = start.u * quarter.v - start.v * quarter.u;
        let longest = start.length().max(quarter.length()).max(1.0);
        let centre_size = centre().u.hypot(centre().v);
        let bound = 64.0 * EPS * (1.0 + centre_size) * longest * longest / det.abs();
        for i in 0..=64 {
            let p = e.evaluate(TAU * f64::from(i) / 64.0).unwrap();
            let (du, dv) = (p.u - centre().u, p.v - centre().v);
            let alpha = (du * quarter.v - dv * quarter.u) / det;
            let beta = (start.u * dv - start.v * du) / det;
            let residual = alpha * alpha + beta * beta - 1.0;
            assert!(
                residual.abs() <= bound,
                "{start:?} {quarter:?} {i}: {residual:e}"
            );
        }
    }
}

// With quarter the quarter turn of start, it is a circle, and gives a
// `Circle2`'s numbers to the last bit.
#[test]
fn a_perpendicular_pair_gives_exactly_a_circles_derivatives() {
    let start = v(1.2, -1.6);
    for (winding, quarter) in [
        (Winding::CounterClockwise, v(-start.v, start.u)),
        (Winding::Clockwise, v(start.v, -start.u)),
    ] {
        let circle = Circle2::new(centre(), start, winding, FULL).unwrap();
        let e = ellipse2(centre(), start, quarter, FULL);
        for i in 0..=64 {
            let t = TAU * f64::from(i) / 64.0;
            assert_eq!(
                e.derivatives(t, 5),
                circle.derivatives(t, 5),
                "{winding:?} {t}"
            );
        }
    }
}

// The p-curve of an ellipse on a plane: S(p(t)) = C(t), with two
// derivatives. `start` and `quarter` are the ellipse's axes written in the
// plane's (u, v), times the radii.
#[test]
fn the_pcurve_of_an_ellipse_on_a_plane() {
    let f = tilted_frame();
    let cases = [((3.0, 2.0), 20.0), ((2.0, 3.0), 20.0), ((5e5, 1e3), 1e6)];
    for ((a, b), half) in cases {
        let side = range(-half, half);
        let plane = Plane::new(f, side, side, t()).unwrap();
        let origin = plane.evaluate(1.0, 2.0).unwrap();
        // The x axis turned by 0.7 rad from the plane's.
        let hint = f.x_axis() * 0.7_f64.cos() + f.y_axis() * 0.7_f64.sin();
        for facing in [1.0, -1.0] {
            let frame = rcad_geometry::Frame::new(origin, f.z_axis() * facing, hint, t()).unwrap();
            let (x, y) = (frame.x_axis(), frame.y_axis());
            let start = v(a * x.dot(f.x_axis()), a * x.dot(f.y_axis()));
            let quarter = v(b * y.dot(f.x_axis()), b * y.dot(f.y_axis()));
            for domain in [FULL, range(1.0, 4.0)] {
                let edge = Ellipse::new(frame, a, b, domain, t()).unwrap();
                let pcurve = ellipse2(Point2::new(1.0, 2.0), start, quarter, domain);
                check_pcurve(&plane, &pcurve, &edge);
            }
        }
    }
}

// A circle seen through the shear x = u + v / 2, y = 2 v is an ellipse
// whose vectors are not perpendicular. Solving for u and v at the circle's
// points at 0 and a quarter turn gives start = (2, 0), quarter = (-0.5, 1).
#[test]
fn a_circle_through_a_shear() {
    let flat = rcad_geometry::Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        t(),
    )
    .unwrap();
    let circle = Circle::new(flat, 2.0, FULL, t()).unwrap();
    let e = ellipse2(Point2::new(0.0, 0.0), v(2.0, 0.0), v(-0.5, 1.0), FULL);
    for i in 0..=64 {
        let t = TAU * f64::from(i) / 64.0;
        let p = e.evaluate(t).unwrap();
        let (x, y) = (p.u + 0.5 * p.v, 2.0 * p.v);
        let on = circle.evaluate(t).unwrap();
        assert!(
            (x - on.x).abs() <= 1e-12 && (y - on.y).abs() <= 1e-12,
            "{t}"
        );
    }
}

#[test]
fn rejects_unusable_input() {
    let r = range(0.0, 1.0);
    let (x, y) = (v(1.0, 0.0), v(0.0, 1.0));
    let build = |c, s, q| Ellipse2::new(c, s, q, r, t()).map(|_| ());
    assert_eq!(build(Point2::new(0.0, 0.0), x, y), Ok(()));
    let zero = v(0.0, 0.0);
    for (s, q) in [(zero, y), (x, zero), (zero, zero)] {
        assert_eq!(
            build(Point2::new(0.0, 0.0), s, q),
            Err(GeometryError::InvalidDirection)
        );
    }
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for (a, b) in [(bad, 0.0), (0.0, bad), (bad, 1.0), (1.0, bad)] {
            assert_eq!(
                build(Point2::new(a, b), x, y),
                Err(GeometryError::NonFinitePoint),
                "centre {a} {b}"
            );
            let invalid = Err(GeometryError::InvalidDirection);
            assert_eq!(
                build(Point2::new(0.0, 0.0), v(a, b), y),
                invalid,
                "start {a} {b}"
            );
            assert_eq!(
                build(Point2::new(0.0, 0.0), x, v(a, b)),
                invalid,
                "quarter {a} {b}"
            );
        }
    }
    // No tolerance applies to the length of a vector.
    let tiny = 5e-324;
    assert_eq!(
        build(Point2::new(0.0, 0.0), v(tiny, 0.0), v(0.0, tiny)),
        Ok(())
    );

    // Order: the centre, then the vectors, then the domain, then parallel.
    let nan = f64::NAN;
    let over = range(0.0, TAU.next_up());
    let past = range(0.0, ParameterRange::MAX_ANGLE.next_up());
    let new = |c, s, q, d| Ellipse2::new(c, s, q, d, t());
    assert_eq!(
        new(Point2::new(nan, 0.0), zero, y, over),
        Err(GeometryError::NonFinitePoint)
    );
    assert_eq!(
        new(Point2::new(0.0, 0.0), zero, y, over),
        Err(GeometryError::InvalidDirection)
    );
    assert_eq!(
        new(Point2::new(0.0, 0.0), x, x, over),
        Err(GeometryError::ExceedsFullTurn { domain: over })
    );
    assert_eq!(
        new(Point2::new(0.0, 0.0), x, x, past),
        Err(GeometryError::AngleOutOfRange { domain: past })
    );
    assert_eq!(
        new(Point2::new(0.0, 0.0), x, x, r),
        Err(GeometryError::ParallelAxes)
    );
}

// The angle between the vectors is refused when strictly less than the
// angular tolerance from 0 or pi.
#[test]
fn parallel_is_judged_at_the_angular_tolerance() {
    let build = |angular: f64, start: Vector2, quarter: Vector2| {
        let tolerance = Tolerance::new(1e-5, angular).unwrap();
        Ellipse2::new(Point2::new(0.0, 0.0), start, quarter, FULL, tolerance).map(|_| ())
    };
    let x = v(1.0, 0.0);
    for angular in [1e-11, 2.0_f64.powi(-40)] {
        // It is the angle that counts, whatever the lengths: a power of two
        // scales a vector without rounding.
        let (big, small) = (2.0_f64.powi(600), 2.0_f64.powi(-600));
        for (j, k) in [(1.0, 1.0), (big, small), (small, big), (small, small)] {
            for sign in [1.0, -1.0] {
                let at = |q: f64| build(angular, v(j, 0.0), v(k, sign * q * k));
                let what = format!("{angular} {sign} {j} {k}");
                let parallel = Err(GeometryError::ParallelAxes);
                assert_eq!(at(angular.next_down()), parallel, "{what}");
                assert_eq!(at(angular), Ok(()), "{what}");
                assert_eq!(at(angular.next_up()), Ok(()), "{what}");
            }
        }
    }
    // Near pi, 2^-51 is the spacing of floats, so nothing finer tells apart.
    let angular = 2.0_f64.powi(-40);
    let step = 2.0_f64.powi(-51);
    for sign in [1.0, -1.0] {
        let at = |q: f64| build(angular, x, v(-1.0, sign * q));
        assert_eq!(
            at(angular - step),
            Err(GeometryError::ParallelAxes),
            "{sign}"
        );
        assert_eq!(at(angular), Ok(()), "{sign}");
        assert_eq!(at(angular + step), Ok(()), "{sign}");
    }
}

// It is the angle between the vectors that is compared, not its sine: with an
// angular tolerance of 0.5, 0.51 rad apart is allowed though the sine, 0.488,
// is less than 0.5. The same holds near pi.
#[test]
fn a_coarse_tolerance_is_compared_with_the_angle_not_its_sine() {
    let tolerance = Tolerance::new(1e-5, 0.5).unwrap();
    let build = |angle: f64| {
        let quarter = v(angle.cos(), angle.sin());
        Ellipse2::new(Point2::new(0.0, 0.0), v(1.0, 0.0), quarter, FULL, tolerance).map(|_| ())
    };
    for angle in [0.51, PI - 0.51, -0.51, 0.51 - PI] {
        assert_eq!(build(angle), Ok(()), "{angle}");
    }
    for angle in [0.49, PI - 0.49, -0.49, 0.49 - PI] {
        assert_eq!(build(angle), Err(GeometryError::ParallelAxes), "{angle}");
    }
}

// Exactly parallel vectors are refused however fine the tolerance.
#[test]
fn exactly_parallel_vectors_are_refused_at_any_tolerance() {
    let tolerance = Tolerance::new(1e-5, f64::MIN_POSITIVE).unwrap();
    for start in [v(0.1, 0.3), v(1.0, 7.0), v(1e200, -1e199)] {
        for k in [1.0, -1.0, 2.0, -0.5] {
            let quarter = v(start.u * k, start.v * k);
            let result = Ellipse2::new(Point2::new(0.0, 0.0), start, quarter, FULL, tolerance);
            assert_eq!(
                result.err(),
                Some(GeometryError::ParallelAxes),
                "{start:?} {k}"
            );
        }
    }
}

#[test]
fn covers_at_most_one_turn() {
    assert_turn_limit(|domain| {
        Ellipse2::new(Point2::new(0.0, 0.0), v(1.0, 0.0), v(0.0, 1.0), domain, t()).map(|_| ())
    });
}

// A p-curve is a `Curve2`, found through `as_any`.
#[test]
fn is_found_through_as_any() {
    let e = ellipse2(centre(), v(1.0, 0.0), v(0.0, 2.0), FULL);
    let curve: &dyn Curve2 = &e;
    assert_eq!(curve.as_any().downcast_ref::<Ellipse2>(), Some(&e));
}
