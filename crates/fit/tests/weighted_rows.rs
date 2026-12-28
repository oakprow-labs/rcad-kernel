//! Rows of four numbers as a loft uses them: one control point of every
//! section, with its weight, interpolated across the sections. The fit does
//! not know that the fourth number is a weight.

use crate::support;

use nurbs::KnotVector;
use rcad_fit::{interpolate_control_points, interpolation_knots};
use std::f64::consts::FRAC_1_SQRT_2;
use support::{Random, column_bits, naive_spline};

/// The quarter circle of radius 1 as a rational Bezier quadratic.
const ARC: [([f64; 2], f64); 3] = [
    ([1.0, 0.0], 1.0),
    ([1.0, 1.0], FRAC_1_SQRT_2),
    ([0.0, 1.0], 1.0),
];

const SECTIONS: [f64; 4] = [0.0, 0.3, 0.6, 1.0];

/// Control point `i` of the arc at height `v` with radius `1 + v^2`, times
/// its weight.
fn section_row(i: usize, v: f64) -> [f64; 4] {
    let ([x, y], w) = ARC[i];
    let r = 1.0 + v * v;
    [w * r * x, w * r * y, w * v, w]
}

/// Interpolates the three rows across the sections, and checks what must
/// hold whatever the derivatives: the ends and the weights.
fn loft(knots: &KnotVector, with_derivatives: bool) -> [Vec<[f64; 4]>; 3] {
    std::array::from_fn(|i| {
        let rows = SECTIONS.map(|v| section_row(i, v));
        // Of the weighted coordinates: the radius changes by 2 v, the height
        // by 1, the weight not at all.
        let derivative = |v: f64| {
            let ([x, y], w) = ARC[i];
            [w * 2.0 * v * x, w * 2.0 * v * y, w, 0.0]
        };
        let (start, end) = ([derivative(0.0)], [derivative(1.0)]);
        let count = usize::from(with_derivatives);
        let c = interpolate_control_points(knots, &SECTIONS, &rows, &start[..count], &end[..count])
            .unwrap();
        for d in 0..4 {
            assert_eq!(c[0][d].to_bits(), rows[0][d].to_bits());
            assert_eq!(c[c.len() - 1][d].to_bits(), rows[3][d].to_bits());
        }
        assert!(c.iter().all(|c| c[3].to_bits() == ARC[i].1.to_bits()));
        c
    })
}

/// The surface must be `x^2 + y^2 = (1 + v^2)^2` at height `z = v`.
fn assert_is_the_surface(knots: &KnotVector, rows: &[Vec<[f64; 4]>; 3]) {
    for i in 0..=50 {
        let v = f64::from(i) / 50.0;
        let across: Vec<[f64; 4]> = rows
            .iter()
            .map(|c| naive_spline(knots.as_slice(), 3, c, v))
            .collect();
        for j in 0..=20 {
            let u = f64::from(j) / 20.0;
            let bernstein = [(1.0 - u) * (1.0 - u), 2.0 * u * (1.0 - u), u * u];
            let mut h = [0.0; 4];
            for (b, a) in bernstein.iter().zip(&across) {
                for d in 0..4 {
                    h[d] += b * a[d];
                }
            }
            let (x, y, z) = (h[0] / h[3], h[1] / h[3], h[2] / h[3]);
            assert!((x.hypot(y) - (1.0 + v * v)).abs() <= 1e-14, "{u} {v}");
            assert!((z - v).abs() <= 1e-14, "{u} {v}");
        }
    }
}

#[test]
fn sections_of_a_surface_of_revolution_give_it_back() {
    let knots = interpolation_knots(3, &SECTIONS, 0, 0).unwrap();
    assert_is_the_surface(&knots, &loft(&knots, false));
}

#[test]
fn end_derivatives_are_those_of_the_weighted_coordinates() {
    let knots = interpolation_knots(3, &SECTIONS, 1, 1).unwrap();
    assert_is_the_surface(&knots, &loft(&knots, true));
}

#[test]
fn a_row_two_segments_share_comes_out_the_same() {
    let mut random = Random::new(0x37);
    let knots = interpolation_knots(3, &SECTIONS, 0, 0).unwrap();
    let mut row = || -> Vec<[f64; 4]> {
        (0..4)
            .map(|_| std::array::from_fn(|_| random.between(0.1, 2.0)))
            .collect()
    };
    let shared = row();
    let first = [row(), row(), shared.clone()];
    let second = [shared, row(), row()];
    let fit = |segment: [Vec<[f64; 4]>; 3]| {
        segment.map(|rows| interpolate_control_points(&knots, &SECTIONS, &rows, &[], &[]).unwrap())
    };
    let (first, second) = (fit(first), fit(second));
    assert_eq!(first[2].len(), 4);
    for d in 0..4 {
        assert_eq!(column_bits(&first[2], d), column_bits(&second[0], d));
    }
}

#[test]
fn weights_that_dip_below_zero_are_returned_as_they_are() {
    // The Bezier points through y0..y3 at thirds have
    // c1 = (-5 y0 + 18 y1 - 9 y2 + 2 y3) / 6, and c2 is its mirror image:
    // (-5 + 0.018 - 0.009 + 2) / 6 = -0.4985.
    let t = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0];
    let knots = interpolation_knots(3, &t, 0, 0).unwrap();
    let rows = [1.0, 1e-3, 1e-3, 1.0].map(|w| [w, 2.0 * w, 3.0 * w, w]);
    let c = interpolate_control_points(&knots, &t, &rows, &[], &[]).unwrap();
    assert_eq!(c.len(), 4);
    for (c, w) in c.iter().zip([1.0, -0.4985, -0.4985, 1.0]) {
        assert!((c[3] - w).abs() <= 1e-14, "{}", c[3]);
    }
}
