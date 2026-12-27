use crate::FitError;

/// The smallest accepted ratio of the smallest `|R_ii|` to the largest in
/// [`BandedLeastSquares::solve`]. A ratio strictly below it is
/// [`FitError::RankDeficient`] (naming the first column among tied smallest
/// diagonals); a ratio exactly at it is accepted.
///
/// Just over it the answer is accepted, but the rounding of the data can move a
/// coefficient far. One example is a spline of degree 2 with a knot at 1/2 and
/// data at 0, 1/2, `1/2 + 4e-13` and 1, whose ratio is 1.1e-12. There one unit in
/// the last place of a value of 3 comes to about 3e-4 in a coefficient.
pub const RANK_RATIO_MIN: f64 = 1e-12;

/// The widest band whose rows are rotated in a buffer on the stack.
const STACK_BAND: usize = 26;

/// A banded linear least-squares problem `min |A x - b|`, solved by Givens
/// QR, with `K` right-hand sides solved together (one per coordinate).
///
/// Each row of `A` holds at most `bandwidth` non-zero values in consecutive
/// columns, starting at its first column, and rows arrive in order of their
/// first column, as the rows of a B-spline fit do when the data parameters
/// increase. Each row is rotated into the triangular factor `R` as it is
/// added (Givens rotations as in Golub and Van Loan, *Matrix Computations*,
/// chapter 5; the row-by-row banded scheme is the sequential accumulation
/// described by Lawson and Hanson, *Solving Least Squares Problems*), so
/// memory is `columns * bandwidth` whatever the number of rows, and each row
/// costs `O(bandwidth^2)`.
///
/// Normal equations are not used: they square the condition number, and on
/// nearly singular data lose accuracy without saying so.
#[derive(Debug, Clone, PartialEq)]
pub struct BandedLeastSquares<const K: usize> {
    columns: usize,
    bandwidth: usize,
    /// `R`, row by row: entry `t` of row `j` is column `j + t`.
    r: Vec<f64>,
    /// `Q^T b`, the rotated right-hand sides of the first `columns` rows.
    qtb: Vec<[f64; K]>,
    rows: usize,
    last_first: Option<usize>,
}

/// The solution of a [`BandedLeastSquares`] problem.
#[derive(Debug, Clone, PartialEq)]
pub struct Solution<const K: usize> {
    /// One entry per column of `A`, each with `K` values, one per
    /// right-hand side.
    pub coefficients: Vec<[f64; K]>,
    /// The smallest `|R_ii|` over the largest, at least
    /// [`RANK_RATIO_MIN`]. It does not change when `A` is scaled.
    pub rank_ratio: f64,
}

impl<const K: usize> BandedLeastSquares<K> {
    /// An empty system with `columns` unknowns and rows of at most
    /// `bandwidth` values. Both must be at least 1 ([`FitError::InvalidShape`]),
    /// and `columns * bandwidth` values must fit in memory
    /// ([`FitError::ShapeTooLarge`], whether the size overflows or the
    /// allocation is refused).
    pub fn new(columns: usize, bandwidth: usize) -> Result<Self, FitError> {
        if columns == 0 || bandwidth == 0 {
            return Err(FitError::InvalidShape { columns, bandwidth });
        }
        let too_large = FitError::ShapeTooLarge { columns, bandwidth };
        let len = columns.checked_mul(bandwidth).ok_or(too_large)?;
        let mut r: Vec<f64> = Vec::new();
        r.try_reserve_exact(len).map_err(|_| too_large)?;
        r.resize(len, 0.0);
        let mut qtb: Vec<[f64; K]> = Vec::new();
        qtb.try_reserve_exact(columns).map_err(|_| too_large)?;
        qtb.resize(columns, [0.0; K]);
        Ok(Self {
            columns,
            bandwidth,
            r,
            qtb,
            rows: 0,
            last_first: None,
        })
    }

    /// How many rows have been added.
    pub fn rows(&self) -> usize {
        self.rows
    }

    /// Adds the row whose non-zero values `values` start at column `first`,
    /// with right-hand sides `rhs`, and rotates it into `R`.
    ///
    /// Fails, leaving the system unchanged, if `values` is empty or longer
    /// than the bandwidth, reaches past the last column, starts before the
    /// previous row's first column, or holds a value that is not finite.
    pub fn add_row(&mut self, first: usize, values: &[f64], rhs: [f64; K]) -> Result<(), FitError> {
        let row = self.rows;
        let width = values.len();
        let bandwidth = self.bandwidth;
        if width == 0 || width > bandwidth {
            return Err(FitError::InvalidRowWidth {
                row,
                width,
                bandwidth,
            });
        }
        if first
            .checked_add(width)
            .is_none_or(|end| end > self.columns)
        {
            return Err(FitError::RowOutOfBounds {
                row,
                first,
                width,
                columns: self.columns,
            });
        }
        if let Some(previous) = self.last_first
            && first < previous
        {
            return Err(FitError::RowsOutOfOrder {
                row,
                first,
                previous,
            });
        }
        if !values.iter().chain(rhs.iter()).all(|v| v.is_finite()) {
            return Err(FitError::NonFiniteRow { row });
        }

        // `x[t]` is the new row's value in column `j + t` while it is
        // rotated against row `j` of `R`. Because rows arrive in order of
        // their first column, no earlier row reaches past column
        // `first + bandwidth - 1`, so neither does `R` there, and the new
        // row is fully absorbed after `bandwidth` steps.
        let mut on_stack = [0.0; STACK_BAND];
        let mut on_heap;
        let x: &mut [f64] = if bandwidth <= STACK_BAND {
            &mut on_stack[..bandwidth]
        } else {
            on_heap = vec![0.0; bandwidth];
            &mut on_heap
        };
        x[..width].copy_from_slice(values);
        let mut y = rhs;
        let end = first.saturating_add(bandwidth).min(self.columns);
        for j in first..end {
            let b = x[0];
            if b != 0.0 {
                let rj = &mut self.r[j * bandwidth..(j + 1) * bandwidth];
                let a = rj[0];
                // A Givens rotation that zeroes `b` against `a`; `hypot`
                // keeps the norm from overflowing or underflowing early.
                let norm = a.hypot(b);
                let (c, s) = (a / norm, b / norm);
                rj[0] = norm;
                // What is left of the row moves down a place as it is
                // rotated, to start at column `j + 1`.
                for t in 1..bandwidth {
                    let (rv, xv) = (rj[t], x[t]);
                    rj[t] = c * rv + s * xv;
                    x[t - 1] = c * xv - s * rv;
                }
                let qj = &mut self.qtb[j];
                for k in 0..K {
                    let (qv, yv) = (qj[k], y[k]);
                    qj[k] = c * qv + s * yv;
                    y[k] = c * yv - s * qv;
                }
            } else {
                // Move to the next column: drop the zero.
                x.copy_within(1.., 0);
            }
            x[bandwidth - 1] = 0.0;
        }
        self.rows = self.rows.saturating_add(1);
        self.last_first = Some(first);
        Ok(())
    }

    /// Checks the rank, then solves `R x = Q^T b` by back substitution.
    ///
    /// Fails with [`FitError::RankDeficient`] when the smallest `|R_ii|`
    /// over the largest is below [`RANK_RATIO_MIN`] (also when fewer rows
    /// than columns, or a column with no data, leave a zero on the
    /// diagonal), and with [`FitError::Overflow`] if `R` or the solution is
    /// not finite.
    pub fn solve(&self) -> Result<Solution<K>, FitError> {
        let n = self.columns;
        let w = self.bandwidth;
        if !self.r.iter().all(|v| v.is_finite())
            || !self.qtb.iter().flatten().all(|v| v.is_finite())
        {
            return Err(FitError::Overflow);
        }
        // The diagonal of `R` is never negative: each rotation sets it to a
        // norm, and an untouched row leaves it 0.
        let mut max = 0.0f64;
        let mut min = f64::INFINITY;
        let mut column = 0;
        for j in 0..n {
            let d = self.r[j * w];
            max = max.max(d);
            if d < min {
                min = d;
                column = j;
            }
        }
        let ratio = if max > 0.0 { min / max } else { 0.0 };
        if ratio < RANK_RATIO_MIN {
            return Err(FitError::RankDeficient { ratio, column });
        }
        let mut coefficients = vec![[0.0; K]; n];
        for j in (0..n).rev() {
            let rj = &self.r[j * w..(j + 1) * w];
            let mut sum = self.qtb[j];
            for t in 1..w.min(n - j) {
                for k in 0..K {
                    sum[k] -= rj[t] * coefficients[j + t][k];
                }
            }
            for k in 0..K {
                coefficients[j][k] = sum[k] / rj[0];
            }
        }
        if !coefficients.iter().flatten().all(|v| v.is_finite()) {
            return Err(FitError::Overflow);
        }
        Ok(Solution {
            coefficients,
            rank_ratio: ratio,
        })
    }
}
