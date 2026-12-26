//! Polynomials on an interval, given by their coefficients in the Bernstein
//! basis. A polynomial has at most as many roots inside the interval as its
//! coefficients have sign changes, and the two counts differ by an even
//! number: no change means no root, and one change exactly one.
//!
//! Roots are counted with multiplicity: B. Mourrain, F. Rouillier and M.-F.
//! Roy, "The Bernstein basis and real root isolation", MSRI Publications 52,
//! 2005, propositions 2.4 (the count) and 2.8 (the hull) and corollary 2.11
//! (halving).

/// How often `largest` halves a polynomial at the most. A few dozen are enough
/// unless the values are flat to within what is asked, where its bound is as
/// good as it gets.
const HALVINGS: usize = 1000;

/// An upper bound on the larger of `floor` and the polynomial on its interval,
/// over it by at most `within`: no value is over the largest coefficient, and
/// halving brings the coefficients down to the values. NaN for a coefficient
/// that is not a number.
pub(crate) fn largest(coefficients: &[f64], floor: f64, within: f64) -> f64 {
    if coefficients.iter().any(|c| c.is_nan()) {
        return f64::NAN;
    }
    let ends = |c: &[f64]| c[0].max(c[c.len() - 1]);
    // A value that is taken somewhere, or the floor, and the bound so far.
    let mut reached = floor.max(ends(coefficients));
    let mut bound = reached;
    let mut waiting = vec![coefficients.to_vec()];
    let mut left = HALVINGS;
    while let Some(part) = waiting.pop() {
        let most = part.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        if most <= reached + within || left == 0 {
            bound = bound.max(most);
            continue;
        }
        left -= 1;
        let (first, second) = halve(&part);
        reached = reached.max(second[0]);
        waiting.extend([first, second]);
    }
    bound
}

/// The coefficients on the first and the second half of the interval, by de
/// Casteljau's algorithm. The last of the first is the first of the second.
pub(super) fn halve(coefficients: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let mut row = coefficients.to_vec();
    let mut first = Vec::with_capacity(row.len());
    let mut second = Vec::with_capacity(row.len());
    while let (Some(&start), Some(&end)) = (row.first(), row.last()) {
        first.push(start);
        second.push(end);
        row = row.windows(2).map(|p| 0.5 * p[0] + 0.5 * p[1]).collect();
    }
    second.reverse();
    (first, second)
}

/// The coefficients on the interval that starts earlier, by the share `by` of
/// its length, and ends where it did.
pub(super) fn extend(coefficients: &[f64], by: f64) -> Vec<f64> {
    let mut row = coefficients.to_vec();
    let mut extended = Vec::with_capacity(row.len());
    while let Some(&end) = row.last() {
        extended.push(end);
        row = row.windows(2).map(|p| p[0] + by * (p[0] - p[1])).collect();
    }
    extended.reverse();
    extended
}

/// The coefficients of the product of two polynomials.
pub(crate) fn product(a: &[f64], b: &[f64]) -> Vec<f64> {
    let (m, n) = (a.len() - 1, b.len() - 1);
    let (of_a, of_b, of_both) = (binomials(m), binomials(n), binomials(m + n));
    let coefficient = |k: usize| {
        let pairs = (k.saturating_sub(n)..=k.min(m)).map(|i| (i, k - i));
        let terms = pairs.map(|(i, j)| of_a[i] * of_b[j] / of_both[k] * a[i] * b[j]);
        terms.sum()
    };
    (0..=m + n).map(coefficient).collect()
}

/// `n` choose `k` for each `k` from 0 to `n`. They are exact, and so is the
/// product of two of them in `product`, for polynomials up to degree 25.
pub(super) fn binomials(n: usize) -> Vec<f64> {
    let mut all = vec![1.0];
    for k in 0..n {
        all.push(all[k] * (n - k) as f64 / (k + 1) as f64);
    }
    all
}

/// How often the sign changes along `ends[0]`, `inner` and `ends[1]`. An
/// exact zero has no sign and is passed over.
pub(super) fn sign_changes(ends: [f64; 2], inner: &[f64]) -> usize {
    let [start, end] = ends;
    let all = [start]
        .into_iter()
        .chain(inner.iter().copied())
        .chain([end]);
    let signs: Vec<bool> = all.filter(|&c| c != 0.0).map(|c| c > 0.0).collect();
    signs.windows(2).filter(|pair| pair[0] != pair[1]).count()
}

#[cfg(test)]
mod tests {
    use super::{extend, halve, largest, product, sign_changes};

    #[test]
    fn halving_gives_the_exact_coefficients_of_each_half() {
        assert_eq!(halve(&[3.0]), (vec![3.0], vec![3.0]));
        assert_eq!(halve(&[1.0, 2.0]), (vec![1.0, 1.5], vec![1.5, 2.0]));
        let (first, second) = halve(&[8.0, 0.0, -8.0, 16.0]);
        assert_eq!(first, [8.0, 4.0, 0.0, 0.0]);
        assert_eq!(second, [0.0, 0.0, 4.0, 16.0]);
    }

    #[test]
    fn halving_the_largest_numbers_does_not_overflow() {
        let (first, second) = halve(&[f64::MAX, f64::MAX]);
        assert_eq!((first, second), (vec![f64::MAX; 2], vec![f64::MAX; 2]));
    }

    #[test]
    fn extending_undoes_a_halving() {
        let whole = [8.0, 0.0, -8.0, 16.0];
        let (_, second) = halve(&whole);
        assert_eq!(extend(&second, 1.0), whole);
        assert_eq!(extend(&whole, 0.0), whole);
        assert_eq!(extend(&[3.0], 5.0), [3.0]);
    }

    #[test]
    fn a_product_of_powers_is_a_power() {
        // The coefficients of `t^k` at degree `n`, in integers.
        let choose = |n: u128, k: u128| (0..k).fold(1, |all, j| all * (n - j) / (j + 1));
        let power = |k: u128, n: u128| -> Vec<f64> {
            let of = |i| {
                if i < k {
                    0.0
                } else {
                    choose(i, k) as f64 / choose(n, k) as f64
                }
            };
            (0..=n).map(of).collect()
        };
        for (m, n) in [(1, 1), (1, 2), (3, 2), (7, 7), (25, 1), (25, 25)] {
            for (j, k) in [(0, 0), (0, 1), (1, 1), (m, 0), (m, n)] {
                let found = product(&power(j, m), &power(k, n));
                let exact = power(j + k, m + n);
                assert_eq!(found.len(), exact.len());
                for (a, b) in found.iter().zip(&exact) {
                    let rounding = (m.min(n) + 4) as f64 * 0.5 * f64::EPSILON;
                    assert!((a - b).abs() <= rounding * b, "{a} for {b}");
                }
            }
        }
    }

    #[test]
    fn a_product_has_the_exact_coefficients() {
        assert_eq!(product(&[3.0], &[2.0]), [6.0]);
        assert_eq!(product(&[1.0, -1.0], &[1.0, -1.0]), [1.0, -1.0, 1.0]);
        assert_eq!(product(&[2.0], &[1.0, 0.5, 4.0]), [2.0, 1.0, 8.0]);
        let (line, cubic) = ([2.0, 6.0], [4.0, 8.0, 0.0, 4.0]);
        assert_eq!(product(&line, &cubic), [8.0, 18.0, 24.0, 2.0, 24.0]);
        assert_eq!(product(&cubic, &line), [8.0, 18.0, 24.0, 2.0, 24.0]);
    }

    #[test]
    fn the_largest_value_is_bounded_from_above_and_closely() {
        // `2 t (1 - t)` is at most 0.5, though a coefficient is 1.
        let found = largest(&[0.0, 1.0, 0.0], f64::NEG_INFINITY, 1e-9);
        assert!((0.5..=0.5 + 1e-9).contains(&found), "{found}");
        // No halving lands on the largest of `3 t^2 (1 - t)`, 4/9 at 2/3, so
        // that a close bound takes many.
        let found = largest(&[0.0, 0.0, 1.0, 0.0], f64::NEG_INFINITY, 1e-9);
        let most = 4.0 / 9.0;
        assert!((most - 1e-12..=most + 2e-9).contains(&found), "{found}");
        // An end is the largest value as it stands.
        assert_eq!(largest(&[0.0, 1.0, 2.0], f64::NEG_INFINITY, 1e-9), 2.0);
        assert_eq!(largest(&[-3.0], f64::NEG_INFINITY, 1e-9), -3.0);
        // Nothing under the floor is looked into.
        assert_eq!(largest(&[0.0, 1.0, 0.0], 1.0, 1e-9), 1.0);
        assert_eq!(largest(&[-4.0, -1.0, -4.0], 0.0, 1e-9), 0.0);
    }

    #[test]
    fn a_coefficient_that_is_not_a_number_is_no_bound() {
        assert!(largest(&[0.0, f64::NAN, 0.0], 0.0, 1e-9).is_nan());
        assert_eq!(
            largest(&[0.0, f64::INFINITY, 0.0], 0.0, 1e-9),
            f64::INFINITY
        );
    }

    #[test]
    fn sign_changes_pass_over_exact_zeros() {
        assert_eq!(sign_changes([1.0, 1.0], &[]), 0);
        assert_eq!(sign_changes([1.0, -1.0], &[]), 1);
        assert_eq!(sign_changes([1.0, 1.0], &[-1.0]), 2);
        assert_eq!(sign_changes([1.0, 1.0], &[0.0]), 0);
        assert_eq!(sign_changes([1.0, -1.0], &[0.0, -0.0]), 1);
        assert_eq!(sign_changes([1.0, 1.0], &[0.0, -1.0, 0.0, 1.0, -1.0]), 4);
        assert_eq!(sign_changes([0.0, 1.0], &[-1.0]), 1);
        assert_eq!(sign_changes([0.0, 0.0], &[-1.0, -2.0]), 0);
    }
}
