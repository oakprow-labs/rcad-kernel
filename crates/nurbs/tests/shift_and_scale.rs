//! Two things that must not change a curve's answers: moving all its control
//! points together, and scaling all its weights together. Each is an exact
//! oracle, the same curve before the change.

use geometry::{Curve, Point3};
use rcad_nurbs::{KnotVector, NurbsCurve};

const XS: [f64; 4] = [0.0, 1.0, 3.0, 4.0];
const YS: [f64; 4] = [0.0, 2.0, -1.0, 1.0];

fn cubic(shift: f64, weights: [f64; 4]) -> NurbsCurve {
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let points = XS
        .iter()
        .zip(YS)
        .map(|(x, y)| Point3::new(x + shift, y + shift, shift))
        .collect();
    NurbsCurve::new(knots, points, weights.to_vec()).unwrap()
}

/// The coordinates are whole numbers, so the shift is exact, and derivatives
/// taken relative to a control point don't see it at all.
#[test]
fn derivatives_do_not_lose_digits_far_from_the_origin() {
    let weights = [1.0, 5.0, 0.2, 3.0];
    let near = cubic(0.0, weights);
    let far = cubic(1_073_741_824.0, weights);
    for i in 0..=20 {
        let u = f64::from(i) / 20.0;
        let a = near.derivatives(u, 3).unwrap();
        let b = far.derivatives(u, 3).unwrap();
        for k in 1..=3 {
            let (a, b) = (a.get(k).unwrap(), b.get(k).unwrap());
            let error = (a - b).length();
            assert!(
                error <= 1e-12 * (1.0 + a.length()),
                "order {k} at {u}: off by {error:e}"
            );
        }
    }
}

/// Weights under 2^-500 with a parameter close to a knot: a product of the two
/// is subnormal unless the weights are handled as wide numbers. The limit is
/// relative, since the point is close to the first control point, at 0.
#[test]
fn small_weights_keep_their_digits_close_to_a_knot() {
    let weights = [1.0, 3.0, 0.5, 2.0];
    let plain = cubic(0.0, weights);
    for scale in [1e-200, 1e-280, 1e-295, 1e-300] {
        let scaled = cubic(0.0, weights.map(|w| w * scale));
        for u in [1e-20, 1e-15, 1e-10, 1e-5] {
            let want = plain.point_at(u).unwrap().x;
            let got = scaled.point_at(u).unwrap().x;
            assert!(
                (got / want - 1.0).abs() < 1e-14,
                "weights times {scale:e} at {u:e}: {got:e}, not {want:e}"
            );
        }
    }
}
