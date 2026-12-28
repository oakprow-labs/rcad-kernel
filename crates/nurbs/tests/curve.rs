//! Behavioural tests for `NurbsCurve`: construction checks, and evaluation
//! against closed-form oracles.

use geometry::Point3;
use rcad_nurbs::{KnotVector, NurbsCurve, NurbsError};

fn knots(degree: usize, k: &[f64]) -> KnotVector {
    KnotVector::new(degree, k.to_vec()).unwrap()
}

fn close(a: Point3, b: Point3, tol: f64) -> bool {
    (a.x - b.x).abs() <= tol && (a.y - b.y).abs() <= tol && (a.z - b.z).abs() <= tol
}

fn line_curve(weights: Vec<f64>) -> Result<NurbsCurve, NurbsError> {
    NurbsCurve::new(
        knots(1, &[0.0, 0.0, 1.0, 1.0]),
        vec![Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 4.0, 6.0)],
        weights,
    )
}

// ---- construction ----

#[test]
fn construction_checks_counts() {
    let k = knots(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
    let p = |n: usize| vec![Point3::new(0.0, 0.0, 0.0); n];
    assert!(NurbsCurve::new(k.clone(), p(3), vec![1.0; 3]).is_ok());
    assert!(matches!(
        NurbsCurve::new(k.clone(), p(2), vec![1.0; 3]),
        Err(NurbsError::ControlPointCountMismatch {
            expected: 3,
            found: 2
        })
    ));
    assert!(matches!(
        NurbsCurve::new(k.clone(), p(4), vec![1.0; 4]),
        Err(NurbsError::ControlPointCountMismatch {
            expected: 3,
            found: 4
        })
    ));
    assert!(matches!(
        NurbsCurve::new(k.clone(), p(3), vec![1.0; 2]),
        Err(NurbsError::WeightCountMismatch {
            expected: 3,
            found: 2
        })
    ));
    assert!(matches!(
        NurbsCurve::new(k, p(3), vec![1.0; 4]),
        Err(NurbsError::WeightCountMismatch {
            expected: 3,
            found: 4
        })
    ));
}

#[test]
fn weights_must_be_strictly_positive_and_finite() {
    // The smallest positive normal and subnormal values are positive: accepted.
    assert!(line_curve(vec![1.0, f64::MIN_POSITIVE]).is_ok());
    assert!(line_curve(vec![f64::MIN_POSITIVE / 2.0, 1.0]).is_ok());
    // Zero, negative zero, and anything below are refused.
    for bad in [0.0, -0.0, -f64::MIN_POSITIVE, -1.0, f64::NAN, f64::INFINITY] {
        let err = line_curve(vec![1.0, bad]).unwrap_err();
        assert!(
            matches!(err, NurbsError::InvalidWeight { index: 1, .. }),
            "{bad}: {err:?}"
        );
    }
}

#[test]
fn control_points_must_be_finite() {
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let err = NurbsCurve::new(
            knots(1, &[0.0, 0.0, 1.0, 1.0]),
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, bad, 0.0)],
            vec![1.0, 1.0],
        )
        .unwrap_err();
        assert!(
            matches!(err, NurbsError::NonFinitePoint { index: 1 }),
            "{err:?}"
        );
    }
}

#[test]
fn accessors_return_what_was_given_exactly() {
    let pts = vec![Point3::new(0.1, 0.2, 0.3), Point3::new(1e-300, -7.5, 1e300)];
    let c = NurbsCurve::new(knots(1, &[0.0, 0.0, 1.0, 1.0]), pts.clone(), vec![0.3, 7.0]).unwrap();
    assert_eq!(c.control_points(), pts.as_slice());
    assert_eq!(c.weights(), &[0.3, 7.0]);
    assert_eq!(c.degree(), 1);
    assert_eq!(c.knots().as_slice(), &[0.0, 0.0, 1.0, 1.0]);
    assert_eq!((c.domain().start(), c.domain().end()), (0.0, 1.0));
}

// ---- evaluation: domain and range ----

#[test]
fn evaluation_outside_the_domain_is_an_error() {
    let c = line_curve(vec![1.0, 1.0]).unwrap();
    assert!(c.point_at(0.0).is_ok());
    assert!(c.point_at(1.0).is_ok());
    for u in [0.0f64.next_down(), 1.0f64.next_up(), f64::NAN] {
        assert!(
            matches!(c.point_at(u), Err(NurbsError::ParameterOutOfDomain { .. })),
            "{u}"
        );
    }
}

#[test]
fn extreme_coordinates_do_not_overflow_in_the_middle() {
    // Weighted sums would overflow here; the affine form does not.
    let big = f64::MAX;
    let c = NurbsCurve::new(
        knots(1, &[0.0, 0.0, 1.0, 1.0]),
        vec![Point3::new(-big, 0.0, 0.0), Point3::new(big, 0.0, 0.0)],
        vec![1.0, 1.0],
    )
    .unwrap();
    assert_eq!(c.point_at(0.5).unwrap().x, 0.0);
    assert_eq!(c.point_at(0.0).unwrap().x, -big);
    assert_eq!(c.point_at(1.0).unwrap().x, big);
}

#[test]
fn the_smallest_weights_give_the_same_curve_as_any_equal_weights() {
    // Equal weights are a uniform scale: the curve is the line, even when
    // the weights' sum is below the smallest subnormal's resolution.
    let tiny = f64::from_bits(1); // the smallest positive subnormal
    let c = line_curve(vec![tiny, tiny]).unwrap();
    assert!(close(
        c.point_at(0.5).unwrap(),
        Point3::new(1.0, 2.0, 3.0),
        1e-15
    ));
    assert!(close(
        c.point_at(0.25).unwrap(),
        Point3::new(0.5, 1.0, 1.5),
        1e-15
    ));
    // The ends are unaffected.
    assert_eq!(c.point_at(0.0).unwrap(), Point3::new(0.0, 0.0, 0.0));
    assert_eq!(c.point_at(1.0).unwrap(), Point3::new(2.0, 4.0, 6.0));
}

// ---- evaluation at knots ----

#[test]
fn the_ends_return_the_end_control_points_exactly() {
    let pts = vec![
        Point3::new(0.1, 0.7, -0.3),
        Point3::new(5.0, 1.0, 2.0),
        Point3::new(-2.0, 4.0, 1.0),
        Point3::new(0.3, 0.2, 0.1),
    ];
    let c = NurbsCurve::new(
        knots(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]),
        pts.clone(),
        vec![0.3, 7.0, 0.11, 2.9],
    )
    .unwrap();
    assert_eq!(c.point_at(0.0).unwrap(), pts[0]);
    assert_eq!(c.point_at(1.0).unwrap(), pts[3]);
}

#[test]
fn an_interior_knot_of_multiplicity_degree_returns_a_control_point() {
    let pts = vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 2.0, 0.0),
        Point3::new(2.0, -1.0, 1.0),
        Point3::new(3.0, 0.5, 2.0),
        Point3::new(4.0, 4.0, 3.0),
    ];
    // Knot 2 has multiplicity 2 = degree: control point 2.
    let c = NurbsCurve::new(
        knots(2, &[0.0, 0.0, 0.0, 2.0, 2.0, 5.0, 5.0, 5.0]),
        pts.clone(),
        vec![1.0, 2.0, 0.5, 3.0, 1.0],
    )
    .unwrap();
    assert_eq!(c.point_at(2.0).unwrap(), pts[2]);
}

#[test]
fn evaluation_at_a_knot_is_continuous_with_both_sides() {
    // A knot is evaluated in the span to its right (the last knot, in the
    // span to its left). The value must still match the limit from the left.
    let k = knots(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0, 3.0]);
    let n = k.control_point_count();
    let pts: Vec<Point3> = (0..n)
        .map(|i| Point3::new(i as f64, ((i * i) % 7) as f64, (i as f64).sin()))
        .collect();
    let c = NurbsCurve::new(k, pts, (0..n).map(|i| 1.0 + i as f64 * 0.3).collect()).unwrap();
    for knot in [1.0, 2.0, 3.0] {
        let at = c.point_at(knot).unwrap();
        let below = c.point_at(knot.next_down()).unwrap();
        assert!(close(at, below, 1e-12), "knot {knot}: {at:?} vs {below:?}");
        if knot < 3.0 {
            let above = c.point_at(knot.next_up()).unwrap();
            assert!(close(at, above, 1e-12), "knot {knot}");
        }
    }
}

// ---- oracle: polynomials in closed form ----

#[test]
fn cubic_bezier_matches_its_power_form() {
    // x = t, y = t^3, z = t^2, as Bezier control values.
    let pts = vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0 / 3.0, 0.0, 0.0),
        Point3::new(2.0 / 3.0, 0.0, 1.0 / 3.0),
        Point3::new(1.0, 1.0, 1.0),
    ];
    let c = NurbsCurve::new(
        knots(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]),
        pts,
        vec![1.0; 4],
    )
    .unwrap();
    for i in 0..=40 {
        let t = f64::from(i) / 40.0;
        let expect = Point3::new(t, t * t * t, t * t);
        assert!(close(c.point_at(t).unwrap(), expect, 1e-15), "t = {t}");
    }
}

/// With any knots, the control values (a + b) / 2 reproduce u and a * b
/// reproduces u^2 (a, b the two interior knots the control point sits on:
/// the blossom of u^2 is a * b). So the curve (u, u^2, 3u - 1) is exact.
#[test]
fn quadratic_b_spline_reproduces_polynomials_on_any_knots() {
    for kv in [
        vec![0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 3.0, 4.0, 4.0, 4.0],
        vec![-2.0, -2.0, -2.0, -1.5, 0.25, 0.25, 7.0, 7.0, 7.0],
    ] {
        let k = knots(2, &kv);
        let n = k.control_point_count();
        let pts: Vec<Point3> = (0..n)
            .map(|i| {
                let (a, b) = (kv[i + 1], kv[i + 2]);
                Point3::new((a + b) / 2.0, a * b, 3.0 * (a + b) / 2.0 - 1.0)
            })
            .collect();
        // Equal weights of any size do not change a rational curve.
        for w in [1.0, 2.5] {
            let c = NurbsCurve::new(k.clone(), pts.clone(), vec![w; n]).unwrap();
            let d = c.domain();
            for i in 0..=60 {
                let u = d.start() + d.length() * f64::from(i) / 60.0;
                let expect = Point3::new(u, u * u, 3.0 * u - 1.0);
                let tol = 1e-13 * (1.0 + u * u);
                assert!(close(c.point_at(u).unwrap(), expect, tol), "w {w} u {u}");
            }
        }
    }
}

#[test]
fn linear_spline_is_piecewise_linear_through_its_points() {
    let k = knots(1, &[0.0, 0.0, 1.0, 3.0, 3.0]);
    let pts = vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 2.0, 0.0),
        Point3::new(5.0, 2.0, 4.0),
    ];
    let c = NurbsCurve::new(k, pts, vec![1.0; 3]).unwrap();
    assert_eq!(c.point_at(0.5).unwrap(), Point3::new(0.5, 1.0, 0.0));
    assert_eq!(c.point_at(2.0).unwrap(), Point3::new(3.0, 2.0, 2.0));
    assert_eq!(c.point_at(1.0).unwrap(), Point3::new(1.0, 2.0, 0.0));
}

#[test]
fn a_larger_weight_pulls_the_curve_towards_its_point() {
    let plain = line_curve(vec![1.0, 1.0]).unwrap().point_at(0.5).unwrap();
    assert_eq!(plain, Point3::new(1.0, 2.0, 3.0));
    // C(1/2) = (w0 P0 + w1 P1) / (w0 + w1) for a line.
    let pulled = line_curve(vec![1.0, 3.0]).unwrap().point_at(0.5).unwrap();
    assert!(close(pulled, Point3::new(1.5, 3.0, 4.5), 1e-15));
}

// ---- oracle: the exact rational arc ----

/// A quadratic with control points (1, 0), (1, tan(phi/2)), (cos phi,
/// sin phi) and weights 1, cos(phi/2), 1 traces the unit arc of angle phi
/// from (1, 0), for phi < pi (drafts/phase-3.md). With the plane as complex
/// numbers, c = e^(i phi/2) - 1, z(t) = 1 + c t, C(t) = z / conj(z) =
/// z^2 / |z|^2 on [0, 1].
fn arc(phi: f64) -> NurbsCurve {
    NurbsCurve::new(
        knots(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        vec![
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, (phi / 2.0).tan(), 0.0),
            Point3::new(phi.cos(), phi.sin(), 0.0),
        ],
        vec![1.0, (phi / 2.0).cos(), 1.0],
    )
    .unwrap()
}

fn arc_oracle(phi: f64, t: f64) -> (f64, f64) {
    let (cr, ci) = ((phi / 2.0).cos() - 1.0, (phi / 2.0).sin());
    let (zr, zi) = (1.0 + cr * t, ci * t);
    let norm = zr * zr + zi * zi;
    ((zr * zr - zi * zi) / norm, 2.0 * zr * zi / norm)
}

#[test]
fn rational_arc_matches_the_complex_closed_form() {
    for phi in [0.1, 0.5, std::f64::consts::FRAC_PI_2, 1.0, 2.0, 3.0, 3.13] {
        let c = arc(phi);
        for i in 0..=50 {
            let t = f64::from(i) / 50.0;
            let p = c.point_at(t).unwrap();
            let (x, y) = arc_oracle(phi, t);
            let err = (p.x - x).abs().max((p.y - y).abs());
            // Near pi the middle weight, cos(phi/2), is about 1/1000 and the
            // middle control point is far away, so the curve is worse
            // conditioned: the error measured at 3.13 is about 1e-14.
            let tol = if phi > 3.1 { 1e-13 } else { 1e-14 };
            assert!(err < tol, "phi {phi} t {t}: {err:e}");
            assert_eq!(p.z, 0.0);
        }
    }
}

#[test]
fn rational_arc_stays_on_the_unit_circle_and_ends_at_the_angle() {
    for phi in [0.3, 1.0, 2.0, 3.0] {
        let c = arc(phi);
        for i in 0..=50 {
            let p = c.point_at(f64::from(i) / 50.0).unwrap();
            assert!((p.x.hypot(p.y) - 1.0).abs() < 1e-15, "phi {phi}");
        }
        let end = c.point_at(1.0).unwrap();
        assert_eq!((end.x, end.y), (phi.cos(), phi.sin()));
        assert_eq!(c.point_at(0.0).unwrap(), Point3::new(1.0, 0.0, 0.0));
    }
}

#[test]
fn rational_arc_midpoint_is_at_half_the_angle() {
    // By symmetry the midpoint is at angle phi / 2.
    for phi in [0.5, 2.0, 3.0] {
        let m = arc(phi).point_at(0.5).unwrap();
        assert!((m.x - (phi / 2.0).cos()).abs() < 1e-15);
        assert!((m.y - (phi / 2.0).sin()).abs() < 1e-15);
    }
}
