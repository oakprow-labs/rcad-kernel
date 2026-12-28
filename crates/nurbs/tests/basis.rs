//! Behavioural tests for basis-function values: partition of unity,
//! closed-form cases, and agreement with de Boor evaluation.

use geometry::Point3;
use rcad_nurbs::{BasisValues, KnotVector, NurbsCurve, NurbsError};

fn sample_knots() -> Vec<KnotVector> {
    vec![
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 3.0, 3.5, 6.0, 6.0]).unwrap(),
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 3.0, 4.0, 4.0, 4.0]).unwrap(),
        KnotVector::new(
            3,
            vec![-1.0, -1.0, -1.0, -1.0, -0.5, 0.0, 0.25, 2.0, 2.0, 2.0, 2.0],
        )
        .unwrap(),
        KnotVector::new(
            5,
            vec![
                0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.1, 0.5, 0.5, 0.5, 0.9, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            ],
        )
        .unwrap(),
        KnotVector::new(25, [vec![0.0; 26], vec![2.0; 26]].concat()).unwrap(),
    ]
}

/// Parameters across a domain, including both ends and every knot.
fn samples(k: &KnotVector) -> Vec<f64> {
    let d = k.domain();
    let mut out: Vec<f64> = k.as_slice().to_vec();
    for i in 0..=97 {
        out.push(d.start() + d.length() * f64::from(i) / 97.0);
    }
    out
}

#[test]
fn values_sum_to_one_and_are_not_negative() {
    for k in sample_knots() {
        for u in samples(&k) {
            let basis = k.basis_functions(u).unwrap();
            assert_eq!(basis.values.len(), k.degree() + 1);
            let sum: f64 = basis.values.iter().sum();
            assert!(
                (sum - 1.0).abs() < 1e-14,
                "degree {} u {u}: {sum}",
                k.degree()
            );
            assert!(basis.values.iter().all(|&v| v >= 0.0), "u {u}");
        }
    }
}

#[test]
fn first_index_is_span_minus_degree() {
    for k in sample_knots() {
        for u in samples(&k) {
            let basis = k.basis_functions(u).unwrap();
            assert_eq!(basis.span, k.find_span(u).unwrap());
            assert_eq!(basis.first(), basis.span - k.degree());
            assert!(basis.first() + basis.values.len() <= k.control_point_count());
        }
    }
}

#[test]
fn bezier_knots_give_the_bernstein_polynomials() {
    let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    for i in 0..=20 {
        let u = f64::from(i) / 20.0;
        let v = k.basis_functions(u).unwrap().values;
        let s = 1.0 - u;
        let expect = [s * s * s, 3.0 * u * s * s, 3.0 * u * u * s, u * u * u];
        for (a, b) in v.iter().zip(expect) {
            assert!((a - b).abs() < 1e-15, "u {u}: {a} vs {b}");
        }
    }
}

#[test]
fn degree_one_gives_hat_functions() {
    let k = KnotVector::new(1, vec![0.0, 0.0, 2.0, 5.0, 5.0]).unwrap();
    let v = k.basis_functions(1.0).unwrap();
    assert_eq!(v.first(), 0);
    assert_eq!(v.values, vec![0.5, 0.5]);
    let v = k.basis_functions(3.5).unwrap();
    assert_eq!(v.first(), 1);
    assert_eq!(v.values, vec![0.5, 0.5]);
}

#[test]
fn ends_select_the_end_control_points() {
    let k = sample_knots().remove(1);
    let start = k.basis_functions(0.0).unwrap();
    assert_eq!((start.first(), start.values), (0, vec![1.0, 0.0, 0.0]));
    let end = k.basis_functions(4.0).unwrap();
    assert_eq!((end.first(), end.values), (4, vec![0.0, 0.0, 1.0]));
}

fn coefficient(b: &BasisValues, index: usize) -> f64 {
    index
        .checked_sub(b.first())
        .and_then(|i| b.values.get(i))
        .copied()
        .unwrap_or(0.0)
}

#[test]
fn a_knot_of_multiplicity_degree_selects_one_control_point() {
    // Knot 2 has multiplicity 2 = degree, so the curve passes through
    // control point 3 there.
    let k = sample_knots().remove(1);
    let b = k.basis_functions(2.0).unwrap();
    assert_eq!((b.first(), b.values.clone()), (3, vec![1.0, 0.0, 0.0]));
    // Just below, the span before is used; the full coefficient lists agree
    // to rounding, since the basis functions are continuous at the knot.
    let below = k.basis_functions(2.0f64.next_down()).unwrap();
    assert_eq!(below.span, 3);
    for i in 0..7 {
        let (a, c) = (coefficient(&b, i), coefficient(&below, i));
        assert!((a - c).abs() < 1e-15, "function {i}: {a} vs {c}");
    }
}

#[test]
fn outside_the_domain_is_an_error() {
    let k = sample_knots().remove(1);
    assert!(matches!(
        k.basis_functions(4.0f64.next_up()),
        Err(NurbsError::ParameterOutOfDomain { .. })
    ));
    assert!(matches!(
        k.basis_functions(f64::NAN),
        Err(NurbsError::ParameterOutOfDomain { .. })
    ));
}

// ---- agreement with de Boor ----

/// Control data with arbitrary-looking values, one point per control index.
fn data(n: usize) -> (Vec<Point3>, Vec<f64>) {
    let points = (0..n)
        .map(|i| {
            let t = i as f64;
            Point3::new(
                t.sin() * 3.0 + t,
                (t * 1.7).cos() - 0.25 * t * t,
                0.5 * t - (t * 0.3).sin(),
            )
        })
        .collect();
    let weights = (0..n).map(|i| 0.4 + (i % 4) as f64 * 0.9).collect();
    (points, weights)
}

#[test]
fn basis_sum_agrees_with_de_boor_non_rational() {
    for k in sample_knots() {
        let (points, _) = data(k.control_point_count());
        let curve = NurbsCurve::new(k.clone(), points.clone(), vec![1.0; points.len()]).unwrap();
        for u in samples(&k) {
            let b = k.basis_functions(u).unwrap();
            let (mut x, mut y, mut z) = (0.0, 0.0, 0.0);
            for (j, n) in b.values.iter().enumerate() {
                let p = points[b.first() + j];
                x += n * p.x;
                y += n * p.y;
                z += n * p.z;
            }
            let c = curve.point_at(u).unwrap();
            let scale = 1.0 + c.x.abs() + c.y.abs() + c.z.abs();
            assert!(
                (c.x - x).abs() + (c.y - y).abs() + (c.z - z).abs() < 1e-13 * scale,
                "degree {} u {u}",
                k.degree()
            );
        }
    }
}

#[test]
fn rational_basis_sum_agrees_with_de_boor() {
    for k in sample_knots() {
        let (points, weights) = data(k.control_point_count());
        let curve = NurbsCurve::new(k.clone(), points.clone(), weights.clone()).unwrap();
        for u in samples(&k) {
            let b = k.basis_functions(u).unwrap();
            let (mut x, mut y, mut z, mut w) = (0.0, 0.0, 0.0, 0.0);
            for (j, n) in b.values.iter().enumerate() {
                let i = b.first() + j;
                let nw = n * weights[i];
                x += nw * points[i].x;
                y += nw * points[i].y;
                z += nw * points[i].z;
                w += nw;
            }
            let c = curve.point_at(u).unwrap();
            let scale = 1.0 + c.x.abs() + c.y.abs() + c.z.abs();
            assert!(
                (c.x - x / w).abs() + (c.y - y / w).abs() + (c.z - z / w).abs() < 1e-13 * scale,
                "degree {} u {u}",
                k.degree()
            );
        }
    }
}
