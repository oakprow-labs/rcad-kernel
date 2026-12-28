//! The unit normal, where it is undefined, and the kernel's own rule for a
//! degenerate point, `checked_normal`.

use super::fixtures::*;
use geometry::{GeometryError, NormalScale, Point3, Side, Surface, Vector3, normal_is_undefined};
use rcad_nurbs::NurbsSurface;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_8, SQRT_2};

const EPS: f64 = f64::EPSILON;
const UNIT: (f64, f64) = (0.0, 1.0);
const QUARTERS: (f64, f64) = (FRAC_PI_2, FRAC_PI_2);
const UP: Vector3 = Vector3::new(0.0, 0.0, 1.0);

fn undefined(u: f64, v: f64) -> Result<Vector3, GeometryError> {
    Err(GeometryError::UndefinedNormal { u, v })
}

fn unit(x: f64, y: f64, z: f64) -> Vector3 {
    Vector3::new(x, y, z).normalized().unwrap()
}

/// A surface of one piece over the unit square, with control points
/// `f(i, j)`.
fn patch(
    (p, q): (usize, usize),
    weights: &[f64],
    f: impl Fn(usize, usize) -> (f64, f64, f64),
) -> NurbsSurface {
    let points = (0..(p + 1) * (q + 1))
        .map(|k| f(k / (q + 1), k % (q + 1)))
        .map(|(x, y, z)| Point3::new(x, y, z))
        .collect();
    NurbsSurface::new(piece(p, UNIT), piece(q, UNIT), points, weights.to_vec()).unwrap()
}

#[test]
fn the_normal_of_a_sphere_points_out() {
    for case in sphere_cases() {
        let s = case.surface();
        for ((u, v), (t, w)) in case.samples() {
            if case.phi.1 == FRAC_PI_2 && w == 1.0 {
                continue;
            }
            let Complex(x, y) = arc_point(case.phi.0, t);
            let Complex(c, z) = arc_point(case.phi.1, w);
            let off = (s.normal(u, v).unwrap() - Vector3::new(c * x, c * y, z)).length();
            assert!(off <= 5e-15, "{case:?} at ({u}, {v}): {off:e}");
        }
    }
}

#[test]
fn the_normals_of_a_plane_and_a_saddle() {
    let s = reciprocal();
    for k in 0..17 * 17 {
        let (u, v) = (grid(UNIT, k / 17, 16), grid(UNIT, k % 17, 16));
        let off = (s.normal(u, v).unwrap() - unit(1.0, 1.0, 1.0)).length();
        assert!(off <= 2e-15, "({u}, {v}): {off:e}");
    }
    for (p, q) in SADDLE_DEGREES {
        let s = saddle(p, q);
        for (u, v) in saddle_samples() {
            let off = (s.normal(u, v).unwrap() - unit(-v, -u, 1.0)).length();
            assert!(off <= 1e-14, "{p}, {q} at ({u}, {v}): {off:e}");
        }
    }
}

// The profile's speed at its end is `r sqrt(2)`, so at `v = 1 - d` the radius
// of the circle of latitude is `r sqrt(2) d`, to first order.
#[test]
fn a_pole_has_no_normal_and_beside_it_there_is_one() {
    for r in [1.0, 1e3, 1.0 / 3.0] {
        for shift in [Vector3::ZERO, Vector3::new(123.456, -789.1, 1e4 / 3.0)] {
            let centred = arcs(r, QUARTERS, UNIT, UNIT);
            let points = centred.control_points().iter().map(|&p| p + shift);
            let s = NurbsSurface::new(
                centred.u_knots().clone(),
                centred.v_knots().clone(),
                points.collect(),
                centred.weights().to_vec(),
            )
            .unwrap();
            for k in 0..=64 {
                let u = grid(UNIT, k, 64);
                let d = s.derivatives(u, 1.0, 3).unwrap();
                for i in 1..=3 {
                    assert_eq!(d.get(i, 0), Some(Vector3::ZERO), "r {r}, u {u}, order {i}");
                }
                assert_eq!(s.normal(u, 1.0), undefined(u, 1.0));
                let Complex(x, y) = arc_point(FRAC_PI_2, u);
                for v in [1.0_f64.next_down(), 1.0 - 1e-14, 1.0 - 1e-12] {
                    let a = (1.0 - v) * SQRT_2;
                    let off = (s.normal(u, v).unwrap() - Vector3::new(a * x, a * y, 1.0)).length();
                    assert!(off <= 1e-15, "r {r}, {shift:?} at ({u}, {v}): {off:e}");
                }
            }
        }
    }
}

#[test]
fn a_side_of_equal_points_has_no_normal() {
    let weights = [1.0, 2.0, 1.3, 0.5, 1.0, 3.0, 1.0, 1.0, 2.0];
    for along_u in [true, false] {
        for (at, end) in [(0, 0.0), (2, 1.0)] {
            let s = patch((2, 2), &weights, |i, j| {
                if at == if along_u { j } else { i } {
                    (1e4 / 3.0, -1.0 / 3.0, 7.7)
                } else {
                    let (i, j) = (i as f64, j as f64);
                    (1.1 * i, 0.7 * j, 0.3 * i * j)
                }
            });
            for k in 0..=100 {
                let t = grid(UNIT, k, 100);
                let (u, v) = if along_u { (t, end) } else { (end, t) };
                let d = s.derivatives(u, v, 6).unwrap();
                for n in 1..=6 {
                    let (i, j) = if along_u { (n, 0) } else { (0, n) };
                    assert_eq!(d.get(i, j), Some(Vector3::ZERO), "({i}, {j}), ({u}, {v})");
                }
                assert_eq!(s.normal(u, v), undefined(u, v));
            }
        }
    }
}

// At (0, 0) the partials are `(z, 0, 0)` and `(z, s z, 0)`, without rounding, so
// the sine of their angle is `s`.
#[test]
fn partials_with_a_sine_up_to_16_eps_have_no_normal() {
    let limit = 16.0 * EPS;
    for z in [1.0, 1e4] {
        let normal = |s: f64| {
            patch((1, 1), &[1.0; 4], |i, j| {
                (z * (i + j) as f64, s * z * j as f64, 0.0)
            })
            .normal(0.0, 0.0)
        };
        assert_eq!(normal(limit.next_down()), undefined(0.0, 0.0), "{z}");
        assert_eq!(normal(limit), undefined(0.0, 0.0), "{z}");
        assert_eq!(normal(limit.next_up()), Ok(UP), "{z}");
    }
}

#[test]
fn a_net_on_one_line_has_no_normal() {
    for weights in [[1.0; 9], [1.0, 2.0, 1.0, 0.5, 1.0, 3.0, 1.0, 1.0, 2.0]] {
        let s = patch((2, 2), &weights, |i, j| {
            let t = (i + j) as f64;
            (t, 2.0 * t, 3.0 * t)
        });
        for k in 0..17 * 17 {
            let (u, v) = (grid(UNIT, k / 17, 16), grid(UNIT, k % 17, 16));
            assert_eq!(s.normal(u, v), undefined(u, v), "{weights:?}");
        }
    }
}

#[test]
fn the_size_of_the_partials_does_not_matter() {
    for side in [1e-300, 1e-170, 1e170, 1e300] {
        let s = patch((1, 1), &[1.0; 4], |i, j| {
            (side * i as f64, side * j as f64, 0.0)
        });
        assert_eq!(s.normal(0.3, 0.7), Ok(UP), "{side:e}");
    }
}

// `(u, u v, 0)` over `[0, 8]` by `[0, 1]`: `|S_u x S_v| = u`. With a face size
// of 4, largest partials 2 and 8 and a tolerance of 1, the rule calls it
// degenerate up to 1 / 4 * 2 * 8 = 4.
#[test]
fn the_rule_for_a_degenerate_point_holds_at_its_threshold() {
    let s = NurbsSurface::new(
        piece(1, (0.0, 8.0)),
        piece(1, UNIT),
        [(0.0, 0.0), (0.0, 0.0), (8.0, 0.0), (8.0, 8.0)]
            .map(|(x, y)| Point3::new(x, y, 0.0))
            .to_vec(),
        vec![1.0; 4],
    )
    .unwrap();
    let scale = NormalScale::new(4.0, 2.0, 8.0).unwrap();
    let checked = |u| s.checked_normal(u, 0.5, &scale, 1.0);
    assert_eq!(
        checked(4.0_f64.next_down()),
        undefined(4.0_f64.next_down(), 0.5)
    );
    assert_eq!(checked(4.0), undefined(4.0, 0.5));
    assert_eq!(checked(4.0_f64.next_up()), Ok(UP));
    // `normal` has no tolerance, and needs none here.
    assert_eq!(s.normal(1e-9, 0.5), Ok(UP));
    assert_eq!(s.normal(0.0, 0.5), undefined(0.0, 0.5));
}

// The largest speed `m` of a quarter arc is at its middle. At `v = 1 - d` and
// `u = 0.5` the cross product is `(sqrt(2) d m) (1000 sqrt(2))` to first
// order, and the rule's bound is `1e-5 / 1000 * m * m`, so they meet at
// `d = m 1e-8 / 2000 = 2 (sqrt(2) - 1) 1e-8`.
#[test]
fn the_rule_near_a_pole_is_where_arithmetic_puts_it() {
    let s = arcs(1000.0, QUARTERS, UNIT, UNIT);
    let m = 1000.0 * SQRT_2 / FRAC_PI_8.cos().powi(2);
    let scale = NormalScale::new(1000.0, m, m).unwrap();
    let checked = |v| s.checked_normal(0.5, v, &scale, 1e-5);
    let d = 2.0 * (SQRT_2 - 1.0) * 1e-8;
    let (nearer, further) = (1.0 - d * (1.0 - 1e-6), 1.0 - d * (1.0 + 1e-6));
    assert_eq!(checked(nearer), undefined(0.5, nearer));
    assert_eq!(checked(1.0), undefined(0.5, 1.0));
    assert!((checked(further).unwrap() - UP).length() < 2e-8);

    // Sampling finds the same two maxima, which are on its grid. At size and
    // tolerance 1 the bound is their product, and neither can be over `m`.
    let sampled = NormalScale::from_samples(&s, 1.0, s.u_domain(), s.v_domain(), 65).unwrap();
    assert!(normal_is_undefined(m * m * (1.0 - 1e-12), &sampled, 1.0));
    assert!(!normal_is_undefined(m * m * (1.0 + 1e-12), &sampled, 1.0));
}

#[test]
fn a_normal_outside_the_domain_is_a_domain_error() {
    let s = arcs(1.0, QUARTERS, UNIT, UNIT);
    let scale = NormalScale::new(1.0, 2.0, 2.0).unwrap();
    let (past, before) = (1.0_f64.next_up(), 0.0_f64.next_down());
    for (u, v, bad) in [(past, 0.5, past), (before, 1.0, before), (0.5, past, past)] {
        let want = Err(GeometryError::ParameterOutOfDomain {
            parameter: bad,
            domain: s.u_domain(),
        });
        assert_eq!(s.normal(u, v), want);
        assert_eq!(s.checked_normal(u, v, &scale, 1e-5), want);
    }
}

// Degree 1 in both: the normal jumps at both knots.
#[test]
fn on_a_break_the_normal_is_from_after_it() {
    let bent = knots(1, &[0.0, 0.0, 1.0, 2.0, 2.0]);
    let points = (0..9)
        .map(|k| (f64::from(k / 3), f64::from(k % 3)))
        .map(|(i, j)| Point3::new(i, j, (i - 1.0).max(0.0) + 2.0 * (j - 1.0).max(0.0)))
        .collect();
    let s = NurbsSurface::new(bent.clone(), bent, points, vec![1.0; 9]).unwrap();
    for (u, v, want) in [
        (0.5, 0.5, unit(0.0, 0.0, 1.0)),
        (1.0, 0.5, unit(-1.0, 0.0, 1.0)),
        (0.5, 1.0, unit(0.0, -2.0, 1.0)),
        (1.0, 1.0, unit(-1.0, -2.0, 1.0)),
        (2.0, 2.0, unit(-1.0, -2.0, 1.0)),
    ] {
        assert!(
            (s.normal(u, v).unwrap() - want).length() <= 1e-15,
            "({u}, {v})"
        );
    }
    let before = s.derivatives_from(1.0, 1.0, 1, Side::Before, Side::Before);
    assert_eq!(before.unwrap().get(1, 0), Some(Vector3::new(1.0, 0.0, 0.0)));
}
