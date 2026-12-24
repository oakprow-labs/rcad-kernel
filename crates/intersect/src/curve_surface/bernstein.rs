//! Polynomials on an interval, given by their coefficients in the Bernstein
//! basis. A polynomial has at most as many roots inside the interval as its
//! coefficients have sign changes, and the two counts differ by an even
//! number: no change means no root, and one change exactly one.
//!
//! Roots are counted with multiplicity: B. Mourrain, F. Rouillier and M.-F.
//! Roy, "The Bernstein basis and real root isolation", MSRI Publications 52,
//! 2005, propositions 2.4 (the count) and 2.8 (the hull) and corollary 2.11
//! (halving).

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
    use super::{extend, halve, sign_changes};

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
