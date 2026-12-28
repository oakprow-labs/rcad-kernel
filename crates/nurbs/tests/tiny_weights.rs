//! `point_at` for weights anywhere in the positive finite range: subnormal,
//! near `f64::MAX`, and very uneven. A uniform scale of the weights does not
//! change a rational curve, so the oracle is the Bernstein form with the
//! stored weights divided by their largest, which is exact enough in `f64`.
//! The curve must be right and end parameters must give control points
//! bit for bit.

use geometry::{Point2, Point3};
use rcad_nurbs::{KnotVector, NurbsCurve, NurbsCurve2};

const SUB: f64 = 5e-324;

fn bezier2_knots() -> KnotVector {
    KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap()
}

const PTS: [(f64, f64, f64); 3] = [(0.0, 0.0, 0.0), (1.0, 1.0, 0.0), (2.0, 0.0, 0.0)];

fn pts3() -> Vec<Point3> {
    PTS.iter().map(|&(x, y, z)| Point3::new(x, y, z)).collect()
}

fn pts2() -> Vec<Point2> {
    PTS.iter().map(|&(x, y, _)| Point2::new(x, y)).collect()
}

/// The rational quadratic Bezier at `u`, from the largest-scaled weights.
fn oracle(weights: &[f64], u: f64) -> (f64, f64) {
    // A weight that divides to 0 can leave the sum 0 exactly at an end.
    if u == 0.0 || u == 1.0 {
        return if u == 0.0 { (0.0, 0.0) } else { (2.0, 0.0) };
    }
    let max = weights.iter().cloned().fold(0.0, f64::max);
    let w: Vec<f64> = weights.iter().map(|w| w / max).collect();
    let b = [(1.0 - u) * (1.0 - u), 2.0 * u * (1.0 - u), u * u];
    let mut sum = 0.0;
    let (mut x, mut y) = (0.0, 0.0);
    for i in 0..3 {
        let c = b[i] * w[i];
        sum += c;
        x += c * PTS[i].0;
        y += c * PTS[i].1;
    }
    (x / sum, y / sum)
}

fn weight_sets() -> Vec<[f64; 3]> {
    vec![
        [SUB; 3],
        [f64::MIN_POSITIVE; 3],
        [f64::MIN_POSITIVE / 2.0; 3],
        [1e-200; 3],
        [f64::MAX; 3],
        [SUB, 2.0 * SUB, 3.0 * SUB],
        [3.0 * SUB, SUB, 2.0 * SUB],
        [1e-310, 1e-300, 1e-310],
        [1.0, 1e-300, 1.0],
        [f64::MAX, 1.0, f64::MAX],
        [f64::MAX, SUB, f64::MAX],
        [1.0, SUB, SUB],
        [SUB, SUB, 1.0],
        [f64::MAX, SUB, SUB],
        [SUB, f64::MAX, SUB],
        [SUB, 1e-300, f64::MAX],
        [1e-160, 1.0, 1e160],
        [1e-120, 1.0, 1e120],
    ]
}

#[test]
fn the_reported_repro_gives_the_parabola() {
    let c = NurbsCurve::new(bezier2_knots(), pts3(), vec![SUB; 3]).unwrap();
    let at = |u: f64| c.point_at(u).unwrap();
    for (u, expected) in [
        (0.25, (0.5, 0.375)),
        (0.5, (1.0, 0.5)),
        (0.75, (1.5, 0.375)),
    ] {
        let p = at(u);
        assert!((p.x - expected.0).abs() < 1e-15, "x at {u}: {}", p.x);
        assert!((p.y - expected.1).abs() < 1e-15, "y at {u}: {}", p.y);
        assert_eq!(p.z, 0.0);
    }
}

#[test]
fn points_match_the_oracle_for_extreme_weights() {
    for w in weight_sets() {
        let c3 = NurbsCurve::new(bezier2_knots(), pts3(), w.to_vec()).unwrap();
        let c2 = NurbsCurve2::new(bezier2_knots(), pts2(), w.to_vec()).unwrap();
        for i in 0..=40 {
            let u = f64::from(i) / 40.0;
            let (ex, ey) = oracle(&w, u);
            let p = c3
                .point_at(u)
                .unwrap_or_else(|e| panic!("{w:?} at {u}: {e:?}"));
            assert!((p.x - ex).abs() <= 1e-13, "{w:?} u={u} x {} vs {ex}", p.x);
            assert!((p.y - ey).abs() <= 1e-13, "{w:?} u={u} y {} vs {ey}", p.y);
            let q = c2.point_at(u).unwrap();
            assert_eq!((q.u, q.v), (p.x, p.y), "2D and 3D agree for {w:?} at {u}");
        }
    }
}

#[test]
fn end_parameters_give_the_end_points_exactly() {
    for w in weight_sets() {
        let c3 = NurbsCurve::new(bezier2_knots(), pts3(), w.to_vec()).unwrap();
        let c2 = NurbsCurve2::new(bezier2_knots(), pts2(), w.to_vec()).unwrap();
        assert_eq!(c3.point_at(0.0).unwrap(), Point3::new(0.0, 0.0, 0.0));
        assert_eq!(c3.point_at(1.0).unwrap(), Point3::new(2.0, 0.0, 0.0));
        assert_eq!(c2.point_at(0.0).unwrap(), Point2::new(0.0, 0.0));
        assert_eq!(c2.point_at(1.0).unwrap(), Point2::new(2.0, 0.0));
    }
}

#[test]
fn a_uniform_scale_of_the_weights_changes_nothing_visible() {
    // Degree 3 on two spans, so the span search and several steps are used.
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let points: Vec<Point3> = [(0.0, 0.0), (1.0, 2.0), (3.0, -1.0), (4.0, 1.0), (6.0, 0.0)]
        .iter()
        .map(|&(x, y)| Point3::new(x, y, x - y))
        .collect();
    let base = [1.0, 2.5, 0.7, 1.8, 1.1];
    let reference = NurbsCurve::new(knots.clone(), points.clone(), base.to_vec()).unwrap();
    for scale in [1e-312, 1e-310, 1e-300, 1e-250, 1e250, 1e300] {
        // The subnormal scales round the stored weights (by up to 5e-324),
        // so the curve differs from the reference by that rounding only.
        let w: Vec<f64> = base.iter().map(|b| b * scale).collect();
        let tol = if scale < 1e-300 { 1e-9 } else { 1e-13 };
        let c = NurbsCurve::new(knots.clone(), points.clone(), w).unwrap();
        for i in 0..=50 {
            let u = f64::from(i) / 50.0;
            let (a, b) = (c.point_at(u).unwrap(), reference.point_at(u).unwrap());
            assert!(
                (a.x - b.x).abs() <= tol && (a.y - b.y).abs() <= tol,
                "scale {scale} u={u}: {a:?} vs {b:?}"
            );
        }
        assert_eq!(c.point_at(0.0).unwrap(), points[0]);
        assert_eq!(c.point_at(1.0).unwrap(), points[4]);
    }
}

#[test]
fn ordinary_weights_keep_the_closed_form() {
    // Weights 1, 1/sqrt(2), 1 give the quarter circle; ordinary weights are
    // unchanged by the extreme-weight handling.
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let c = NurbsCurve::new(
        bezier2_knots(),
        vec![
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ],
        vec![1.0, w, 1.0],
    )
    .unwrap();
    for i in 0..=20 {
        let u = f64::from(i) / 20.0;
        let p = c.point_at(u).unwrap();
        assert!(
            (p.x.hypot(p.y) - 1.0).abs() < 1e-15,
            "off the circle at {u}"
        );
    }
}
