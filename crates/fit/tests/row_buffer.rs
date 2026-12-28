//! `add_row` works in a buffer as wide as the band: on the stack up to 26, on
//! the heap above. These tests stand on both sides of that width, against a
//! Givens rotation of the whole row, written out directly.

use rcad_fit::BandedLeastSquares;

/// Rows of `width` values, some of them 0, on every `first` column in turn.
fn rows(columns: usize, width: usize) -> Vec<(usize, Vec<f64>, [f64; 2])> {
    let mut rows = Vec::new();
    for first in 0..=columns - width {
        for k in 0..3 {
            let values = (0..width)
                .map(|t| {
                    if (t + k) % 7 == 3 {
                        0.0
                    } else {
                        1.0 / (1 + (first * 31 + k * 17 + t * 5) % 23) as f64
                    }
                })
                .collect();
            let at = (first + k) as f64;
            rows.push((first, values, [at * 0.5 - 1.0, 1.0 / (1.0 + at)]));
        }
    }
    rows
}

/// The solution by Givens rotations on a dense matrix: rows in turn, each
/// against the pivots from its first column.
fn direct(columns: usize, width: usize, rows: &[(usize, Vec<f64>, [f64; 2])]) -> Vec<[f64; 2]> {
    let mut r = vec![vec![0.0f64; columns]; columns];
    let mut qtb = vec![[0.0f64; 2]; columns];
    for (first, values, rhs) in rows {
        let mut x = vec![0.0; columns];
        x[*first..first + width].copy_from_slice(values);
        let mut y = *rhs;
        for j in *first..(first + width).min(columns) {
            if x[j] == 0.0 {
                continue;
            }
            let norm = r[j][j].hypot(x[j]);
            let (c, s) = (r[j][j] / norm, x[j] / norm);
            r[j][j] = norm;
            for t in j + 1..(j + width).min(columns) {
                (r[j][t], x[t]) = (c * r[j][t] + s * x[t], c * x[t] - s * r[j][t]);
            }
            for k in 0..2 {
                (qtb[j][k], y[k]) = (c * qtb[j][k] + s * y[k], c * y[k] - s * qtb[j][k]);
            }
        }
    }
    let mut out = vec![[0.0; 2]; columns];
    for j in (0..columns).rev() {
        let mut sum = qtb[j];
        for t in j + 1..(j + width).min(columns) {
            for k in 0..2 {
                sum[k] -= r[j][t] * out[t][k];
            }
        }
        out[j] = sum.map(|v| v / r[j][j]);
    }
    out
}

#[test]
fn a_band_on_either_side_of_the_stack_buffer_gives_the_direct_solution() {
    for width in [1, 4, 25, 26, 27, 40] {
        let columns = width + 20;
        let rows = rows(columns, width);
        let mut system = BandedLeastSquares::<2>::new(columns, width).unwrap();
        for (first, values, rhs) in &rows {
            system.add_row(*first, values, *rhs).unwrap();
        }
        let solution = system.solve().unwrap().coefficients;
        for (j, (got, want)) in solution
            .iter()
            .zip(direct(columns, width, &rows))
            .enumerate()
        {
            assert_eq!(
                got.map(f64::to_bits),
                want.map(f64::to_bits),
                "width {width} column {j}: {got:?} {want:?}"
            );
        }
    }
}
