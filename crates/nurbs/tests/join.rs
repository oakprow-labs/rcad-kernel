//! Joining two curves end to start.
//!
//! The oracles are knots, points and weights worked out by hand, each piece
//! at its mapped parameters, and the join cut again where it was made. Gaps
//! are exact: the lengths are sums of squares of numbers whose squares are
//! exact, so the tolerance can be put exactly at, just under and just over
//! the gap.

use geometry::{Point2, Point3};
use numeric::Tolerance;
use rcad_nurbs::{KnotVector, MAX_KNOT, NurbsCurve, NurbsCurve2, NurbsError};

const POINT: f64 = 1e-13;

fn tolerance(linear: f64) -> Tolerance {
    Tolerance::new(linear, 1e-11).unwrap()
}

fn curve(degree: usize, knots: &[f64], p: &[[f64; 3]], weights: &[f64]) -> NurbsCurve {
    let knots = KnotVector::new(degree, knots.to_vec()).unwrap();
    let points = p.iter().map(|&[x, y, z]| Point3::new(x, y, z)).collect();
    NurbsCurve::new(knots, points, weights.to_vec()).unwrap()
}

fn next_up(x: f64) -> f64 {
    f64::from_bits(x.to_bits() + 1)
}

fn next_down(x: f64) -> f64 {
    f64::from_bits(x.to_bits() - 1)
}

fn distance(a: Point3, b: Point3) -> f64 {
    (a - b).length()
}

/// From (0,0,0) to (1,0,0) over `[0, 1]`.
fn first_line() -> NurbsCurve {
    curve(
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
        &[1.0, 1.0],
    )
}

/// From `(x, 0, 0)` to `(x, 2, 0)` over `[5, 7]`.
fn second_line(x: f64) -> NurbsCurve {
    curve(
        1,
        &[5.0, 5.0, 7.0, 7.0],
        &[[x, 0.0, 0.0], [x, 2.0, 0.0]],
        &[1.0, 1.0],
    )
}

#[test]
fn two_lines_join_as_worked_out_by_hand() {
    let j = first_line()
        .join(&second_line(1.0), tolerance(1e-7))
        .unwrap();
    // The second is moved from 5 to 1 and keeps its length 2.
    assert_eq!(j.knots().as_slice(), &[0.0, 0.0, 1.0, 3.0, 3.0]);
    assert_eq!(
        j.control_points(),
        &[
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 2.0, 0.0)
        ]
    );
    assert_eq!(j.weights(), &[1.0, 1.0, 1.0]);
    assert_eq!(j.domain().start(), 0.0);
    assert_eq!(j.domain().end(), 3.0);
}

#[test]
fn the_second_curves_weights_are_scaled_to_meet_the_first() {
    // The first ends with weight 2, the second starts with 4: factor 1/2.
    let a = curve(
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
        &[1.0, 2.0],
    );
    let b = curve(
        1,
        &[5.0, 5.0, 7.0, 7.0],
        &[[1.0, 0.0, 0.0], [1.0, 2.0, 0.0]],
        &[4.0, 6.0],
    );
    let j = a.join(&b, tolerance(1e-7)).unwrap();
    assert_eq!(j.weights(), &[1.0, 2.0, 3.0]);
    // Scaling leaves the second's shape alone: at its middle (6), the weights
    // 2 and 3 at 1/2 each give (2 (1,0,0) + 3 (1,2,0)) / 5 = (1, 1.2, 0),
    // which is also the point of `b` at 6, and of `j` at 2.
    let want = Point3::new(1.0, 1.2, 0.0);
    assert!(distance(b.point_at(6.0).unwrap(), want) <= POINT);
    assert!(distance(j.point_at(2.0).unwrap(), want) <= POINT);
}

fn quadratic_pieces() -> (NurbsCurve, NurbsCurve) {
    let a = curve(
        2,
        &[0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0],
        &[
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [2.0, 2.0, 0.0],
            [3.0, 0.0, 0.0],
        ],
        &[1.0, 2.0, 3.0, 4.0],
    );
    let b = curve(
        2,
        &[10.0, 10.0, 10.0, 11.0, 13.0, 13.0, 13.0],
        &[
            [3.0, 0.0, 0.0],
            [4.0, -1.0, 0.0],
            [5.0, 1.0, 0.0],
            [6.0, 0.0, 0.0],
        ],
        &[8.0, 2.0, 6.0, 1.0],
    );
    (a, b)
}

#[test]
fn quadratics_with_interior_knots_join_as_worked_out_by_hand() {
    let (a, b) = quadratic_pieces();
    let j = a.join(&b, tolerance(1e-7)).unwrap();
    // The second moves from 10 to 2: its 11 goes to 3 and its 13 to 5. The
    // knot 2 is there twice, the degree. The weights 8 2 6 1 become 4 1 3 0.5.
    assert_eq!(
        j.knots().as_slice(),
        &[0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 3.0, 5.0, 5.0, 5.0]
    );
    let want: Vec<Point3> = [
        [0.0, 0.0, 0.0],
        [1.0, 2.0, 0.0],
        [2.0, 2.0, 0.0],
        [3.0, 0.0, 0.0],
        [4.0, -1.0, 0.0],
        [5.0, 1.0, 0.0],
        [6.0, 0.0, 0.0],
    ]
    .iter()
    .map(|&[x, y, z]| Point3::new(x, y, z))
    .collect();
    assert_eq!(j.control_points(), want.as_slice());
    assert_eq!(j.weights(), &[1.0, 2.0, 3.0, 4.0, 1.0, 3.0, 0.5]);
}

#[test]
fn each_piece_equals_its_original_at_mapped_parameters() {
    let (a, b) = quadratic_pieces();
    let j = a.join(&b, tolerance(1e-7)).unwrap();
    for i in 0..=30 {
        let s = 2.0 * f64::from(i) / 30.0;
        assert!(distance(j.point_at(s).unwrap(), a.point_at(s).unwrap()) <= POINT);
        let u = 10.0 + 3.0 * f64::from(i) / 30.0;
        let got = j.point_at(2.0 + (u - 10.0)).unwrap();
        assert!(distance(got, b.point_at(u).unwrap()) <= POINT, "at {u}");
    }
}

#[test]
fn cutting_the_join_where_it_was_made_gives_the_first_piece_back_exactly() {
    let (a, b) = quadratic_pieces();
    let j = a.join(&b, tolerance(1e-7)).unwrap();
    let (before, after) = j.split(2.0).unwrap();
    assert_eq!(before, a);
    assert_eq!(
        after.knots().as_slice(),
        &[2.0, 2.0, 2.0, 3.0, 5.0, 5.0, 5.0]
    );
    assert_eq!(after.weights(), &[4.0, 1.0, 3.0, 0.5]);
}

#[test]
fn the_pieces_of_a_split_join_into_the_original_with_the_knot_inserted() {
    let knots = [-2.0, -2.0, -2.0, -2.0, -0.5, 1.0, 3.0, 3.0, 3.0, 3.0];
    let c = curve(
        3,
        &knots,
        &[
            [0.0, 0.0, 0.0],
            [1.0, 3.0, 0.5],
            [2.0, -1.0, 1.0],
            [3.0, 2.0, -1.0],
            [4.0, 0.0, 2.0],
            [5.0, 1.0, 0.0],
        ],
        &[1.0, 0.5, 2.0, 1.5, 0.75, 3.0],
    );
    // The second piece already starts where the first ends, so no knot moves,
    // and both have the same weight there. What is left is the knot, there
    // `degree` times. 1 is a knot already. Moved by b + (u - b), the end 3
    // would be off by an ulp for -1.9, and the knot 1 for -1.7.
    for (u, times) in [(0.5, 3), (1.0, 2), (-1.9, 3), (-1.7, 3)] {
        let (a, b) = c.split(u).unwrap();
        let j = a.join(&b, tolerance(1e-7)).unwrap();
        assert_eq!(j, c.insert_knot(u, times).unwrap(), "split at {u}");
    }
}

#[test]
fn a_moved_knot_is_measured_from_the_start_of_its_own_curve() {
    // 1.1 - 0.3 rounds to 0.8, and 0.1 + 0.8 to 0.9. Adding 0.1 - 0.3 to 1.1,
    // or taking 0.3 - 0.1 from it, gives 0.9000000000000001.
    let a = curve(
        1,
        &[0.0, 0.0, 0.1, 0.1],
        &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
        &[1.0; 2],
    );
    let b = curve(
        1,
        &[0.3, 0.3, 1.1, 1.3, 1.3],
        &[[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [1.0, 2.0, 0.0]],
        &[1.0; 3],
    );
    let j = a.join(&b, tolerance(1e-7)).unwrap();
    assert_eq!(j.knots().as_slice(), &[0.0, 0.0, 0.1, 0.9, 1.1, 1.1]);
}

/// The first line ends at (1,0,0); the second starts `gap` to the right.
fn joined_with_gap_in_x(gap: f64, linear: f64) -> Result<NurbsCurve, NurbsError> {
    first_line().join(&second_line(1.0 + gap), tolerance(linear))
}

#[test]
fn a_gap_just_under_the_tolerance_joins_and_one_at_it_does_not() {
    let t = 2f64.powi(-10);
    // Doubles near 1 are 2^-52 apart, so 1 + g is exact for each of these and
    // the gap is exactly g.
    let under = t - 2f64.powi(-52);
    let over = t + 2f64.powi(-52);
    let j = joined_with_gap_in_x(under, t).unwrap();
    // The point at the join is the first curve's, and the second's others stay.
    assert_eq!(j.control_points()[1], Point3::new(1.0, 0.0, 0.0));
    assert_eq!(j.control_points()[2], Point3::new(1.0 + under, 2.0, 0.0));
    match joined_with_gap_in_x(t, t) {
        Err(NurbsError::JoinGap { distance }) => assert_eq!(distance, t),
        other => panic!("{other:?}"),
    }
    assert!(matches!(
        joined_with_gap_in_x(over, t),
        Err(NurbsError::JoinGap { .. })
    ));
}

#[test]
fn the_gap_is_a_distance_not_a_difference_along_each_axis() {
    // The offset (3, 4, 12) k is 13 k long, and no coordinate is over 12 k.
    let k = 2f64.powi(-14);
    let linear = 13.0 * k;
    let a = curve(
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[[-1.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
        &[1.0, 1.0],
    );
    let b = curve(
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[[3.0 * k, 4.0 * k, 12.0 * k], [1.0, 1.0, 1.0]],
        &[1.0, 1.0],
    );
    assert!(matches!(
        a.join(&b, tolerance(linear)),
        Err(NurbsError::JoinGap { .. })
    ));
    assert!(matches!(
        a.join(&b, tolerance(next_down(linear))),
        Err(NurbsError::JoinGap { .. })
    ));
    assert!(a.join(&b, tolerance(next_up(linear))).is_ok());
}

#[test]
fn degrees_must_match_and_that_is_checked_before_the_gap() {
    let quadratic = curve(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[[5.0, 5.0, 5.0], [6.0, 0.0, 0.0], [7.0, 0.0, 0.0]],
        &[1.0; 3],
    );
    assert_eq!(
        first_line().join(&quadratic, tolerance(1e-7)),
        Err(NurbsError::DegreeMismatch {
            first: 1,
            second: 2
        })
    );
}

#[test]
fn the_gap_is_checked_before_the_knots() {
    // The second's knot 2^-53 would collide, and its start is far away.
    let far = curve(
        1,
        &[0.0, 0.0, 2f64.powi(-53), 1.0, 1.0],
        &[[9.0, 0.0, 0.0], [9.0, 1.0, 0.0], [9.0, 2.0, 0.0]],
        &[1.0; 3],
    );
    assert!(matches!(
        first_line().join(&far, tolerance(1e-7)),
        Err(NurbsError::JoinGap { .. })
    ));
}

/// The second piece has an interior knot `k` above its start at 0, and the
/// first ends at 1.
fn second_with_knot(k: f64) -> NurbsCurve {
    curve(
        1,
        &[0.0, 0.0, k, 1.0, 1.0],
        &[[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [1.0, 2.0, 0.0]],
        &[1.0; 3],
    )
}

#[test]
fn a_knot_that_rounds_onto_the_join_is_an_error_and_one_above_the_halfway_point_is_not() {
    // 1 + 2^-53 is halfway between 1 and 1 + 2^-52, and ties to the even 1.
    let half = 2f64.powi(-53);
    assert_eq!(
        first_line().join(&second_with_knot(half), tolerance(1e-7)),
        Err(NurbsError::KnotsCollide {
            first: 0.0,
            second: half
        })
    );
    let j = first_line()
        .join(&second_with_knot(next_up(half)), tolerance(1e-7))
        .unwrap();
    assert_eq!(
        j.knots().as_slice(),
        &[0.0, 0.0, 1.0, 1.0 + 2f64.powi(-52), 2.0, 2.0]
    );
    let j = first_line()
        .join(&second_with_knot(2f64.powi(-52)), tolerance(1e-7))
        .unwrap();
    assert_eq!(j.knots().as_slice()[3], 1.0 + 2f64.powi(-52));
}

#[test]
fn a_second_curve_too_short_to_move_is_an_error() {
    let half = 2f64.powi(-53);
    let tiny = curve(
        1,
        &[0.0, 0.0, half, half],
        &[[1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
        &[1.0; 2],
    );
    assert_eq!(
        first_line().join(&tiny, tolerance(1e-7)),
        Err(NurbsError::KnotsCollide {
            first: 0.0,
            second: half
        })
    );
}

#[test]
fn the_result_may_end_exactly_at_the_largest_knot_and_not_above() {
    let max = rcad_nurbs::MAX_KNOT;
    let long = |end: f64| {
        curve(
            1,
            &[0.0, 0.0, end, end],
            &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
            &[1.0; 2],
        )
    };
    let short = |end: f64| {
        curve(
            1,
            &[0.0, 0.0, end, end],
            &[[1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
            &[1.0; 2],
        )
    };
    // 1048575 + 1 is 2^20, which is allowed.
    let j = long(max - 1.0).join(&short(1.0), tolerance(1e-7)).unwrap();
    assert_eq!(j.domain().end(), max);
    // One more unit in the last place of the sum: 2^-32 above.
    let end = 1.0 + 2f64.powi(-32);
    assert_eq!(
        long(max - 1.0).join(&short(end), tolerance(1e-7)),
        Err(NurbsError::KnotOutOfRange {
            index: 3,
            value: max + 2f64.powi(-32)
        })
    );
}

fn weighted(first: f64, last: f64, second: [f64; 2]) -> Result<NurbsCurve, NurbsError> {
    let a = curve(
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
        &[first, last],
    );
    let b = curve(
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[[1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
        &second,
    );
    a.join(&b, tolerance(1e-7))
}

fn pow2(n: i32) -> f64 {
    2f64.powi(n)
}

#[test]
fn weights_are_scaled_even_where_the_factor_is_out_of_range() {
    // The factors are 2^-2000 and 2^2000, which no f64 holds.
    let j = weighted(1.0, pow2(-1000), [pow2(1000), pow2(1001)]).unwrap();
    assert_eq!(j.weights(), &[1.0, pow2(-1000), pow2(-999)]);
    let j = weighted(1.0, pow2(1000), [pow2(-1000), pow2(-1001)]).unwrap();
    assert_eq!(j.weights(), &[1.0, pow2(1000), pow2(999)]);
}

#[test]
fn a_weight_that_would_be_subnormal_scales_both_curves_up() {
    let smallest = f64::MIN_POSITIVE;
    // Exactly the smallest normal number: kept.
    let j = weighted(1.0, smallest, [1.0, 1.0]).unwrap();
    assert_eq!(j.weights(), &[1.0, smallest, smallest]);
    // Half of it: every weight is multiplied by 2^52 first.
    let j = weighted(1.0, smallest, [1.0, 0.5]).unwrap();
    assert_eq!(j.weights(), &[pow2(52), pow2(-970), pow2(-971)]);
    // As far down as that reaches, and half as far again.
    let j = weighted(1.0, smallest, [1.0, pow2(-52)]).unwrap();
    assert_eq!(j.weights(), &[pow2(52), pow2(-970), smallest]);
    assert_eq!(
        weighted(1.0, smallest, [1.0, pow2(-53)]),
        Err(NurbsError::WeightsTooFarApart)
    );
    // The first curve's own weight leaves room for 2^52, or does not.
    assert!(weighted(pow2(971), smallest, [1.0, 0.5]).is_ok());
    assert_eq!(
        weighted(pow2(972), smallest, [1.0, 0.5]),
        Err(NurbsError::WeightsTooFarApart)
    );
}

#[test]
fn a_scaled_weight_may_be_the_largest_number_and_not_above() {
    // 2^1000 times the largest double below 2^24 is `f64::MAX`.
    let j = weighted(1.0, pow2(1000), [1.0, next_down(pow2(24))]).unwrap();
    assert_eq!(j.weights(), &[1.0, pow2(1000), f64::MAX]);
    assert_eq!(
        weighted(1.0, pow2(1000), [1.0, pow2(24)]),
        Err(NurbsError::WeightsTooFarApart)
    );
}

#[test]
fn weights_that_already_meet_are_copied_even_if_subnormal() {
    let tiny = f64::from_bits(1);
    let j = weighted(1e300, tiny, [tiny, 3.0 * tiny]).unwrap();
    assert_eq!(j.weights(), &[1e300, tiny, 3.0 * tiny]);
}

#[test]
fn knots_are_checked_before_weights() {
    let a = curve(
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
        &[1.0, 1e300],
    );
    let b = curve(
        1,
        &[0.0, 0.0, 2f64.powi(-53), 1.0, 1.0],
        &[[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [1.0, 2.0, 0.0]],
        &[1.0, 1.0, 1e10],
    );
    assert!(matches!(
        a.join(&b, tolerance(1e-7)),
        Err(NurbsError::KnotsCollide { .. })
    ));
}

fn line2(from: [f64; 2], to: [f64; 2], knots: [f64; 2]) -> NurbsCurve2 {
    NurbsCurve2::new(
        KnotVector::new(1, vec![knots[0], knots[0], knots[1], knots[1]]).unwrap(),
        vec![Point2::new(from[0], from[1]), Point2::new(to[0], to[1])],
        vec![1.0, 1.0],
    )
    .unwrap()
}

#[test]
fn p_curves_join_when_the_points_are_equal_and_not_otherwise() {
    let a = line2([0.0, 0.0], [1.0, 0.0], [0.0, 1.0]);
    let b = line2([1.0, 0.0], [1.0, 2.0], [5.0, 7.0]);
    let j = a.join(&b).unwrap();
    assert_eq!(j.knots().as_slice(), &[0.0, 0.0, 1.0, 3.0, 3.0]);
    assert_eq!(
        j.control_points(),
        &[
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 0.0),
            Point2::new(1.0, 2.0)
        ]
    );
    // One ulp of gap is too much: no tolerance in a parameter space.
    let ulp = next_up(1.0) - 1.0;
    let off = line2([next_up(1.0), 0.0], [1.0, 2.0], [5.0, 7.0]);
    match a.join(&off) {
        Err(NurbsError::JoinGap { distance }) => assert_eq!(distance, ulp),
        other => panic!("{other:?}"),
    }
    let off = line2([1.0, ulp], [1.0, 2.0], [5.0, 7.0]);
    assert!(matches!(a.join(&off), Err(NurbsError::JoinGap { .. })));
}

/// The curve in the plane z = 0, as a p-curve.
fn flat(c: &NurbsCurve) -> NurbsCurve2 {
    let points = c.control_points().iter().map(|p| Point2::new(p.x, p.y));
    NurbsCurve2::new(c.knots().clone(), points.collect(), c.weights().to_vec()).unwrap()
}

#[test]
fn a_p_curve_joins_to_the_same_knots_points_and_weights_as_its_curve() {
    let (a, b) = quadratic_pieces();
    let j = a.join(&b, tolerance(1e-7)).unwrap();
    assert_eq!(flat(&a).join(&flat(&b)).unwrap(), flat(&j));
}

#[test]
fn p_curves_that_cannot_be_joined_are_refused_as_curves_are() {
    let line = line2([0.0, 0.0], [1.0, 0.0], [0.0, 1.0]);
    let (quadratic, _) = quadratic_pieces();
    assert_eq!(
        line.join(&flat(&quadratic)),
        Err(NurbsError::DegreeMismatch {
            first: 1,
            second: 2
        })
    );
    let half = 2f64.powi(-53);
    assert_eq!(
        line.join(&flat(&second_with_knot(half))),
        Err(NurbsError::KnotsCollide {
            first: 0.0,
            second: half
        })
    );
}

#[test]
fn the_errors_say_what_is_wrong() {
    let text = NurbsError::DegreeMismatch {
        first: 2,
        second: 3,
    }
    .to_string();
    assert!(text.contains('2') && text.contains('3'), "{text}");
    let text = NurbsError::JoinGap { distance: 0.125 }.to_string();
    assert!(text.contains("0.125"), "{text}");
}

#[test]
fn a_knot_out_of_range_is_reported_before_the_weights() {
    // The moved second curve ends at MAX_KNOT + 1, and its scaled weight
    // 1e300 * 1e10 is too large: the knot is named, not the weight.
    let a = curve(
        1,
        &[0.0, 0.0, MAX_KNOT - 1.0, MAX_KNOT - 1.0],
        &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
        &[1.0, 1e300],
    );
    let b = curve(
        1,
        &[0.0, 0.0, 2.0, 2.0],
        &[[1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
        &[1.0, 1e10],
    );
    assert!(matches!(
        a.join(&b, tolerance(1e-7)),
        Err(NurbsError::KnotOutOfRange { .. })
    ));
}

#[test]
fn a_p_curve_gap_is_reported_as_a_length_off_the_axes() {
    let a = line2([0.0, 0.0], [1.0, 0.0], [0.0, 1.0]);
    let b = line2([4.0, 4.0], [5.0, 5.0], [1.0, 2.0]);
    assert_eq!(a.join(&b), Err(NurbsError::JoinGap { distance: 5.0 }));
}

#[test]
fn a_large_gap_is_reported_without_overflow() {
    let a = first_line();
    let b = curve(
        1,
        &[5.0, 5.0, 7.0, 7.0],
        &[[1.0 + 3e200, 4e200, 0.0], [1.0 + 3e200, 5e200, 0.0]],
        &[1.0, 1.0],
    );
    match a.join(&b, tolerance(1e-7)) {
        Err(NurbsError::JoinGap { distance }) => {
            assert!((distance - 5e200).abs() <= 1e-15 * 5e200, "{distance}");
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn coincidence_is_decided_exactly_not_by_a_rounded_length() {
    // The gap (1/64, 1/64, 0) has length sqrt(2)/64, which rounds up to this
    // tolerance; the exact length is below it, so the curves join.
    let linear = 0.022_097_086_912_079_61;
    let g: f64 = 1.0 / 64.0;
    assert!((g * g + g * g).sqrt() >= linear);
    let a = first_line();
    let b = curve(
        1,
        &[1.0, 1.0, 2.0, 2.0],
        &[[1.0 + g, g, 0.0], [2.0, 1.0, 0.0]],
        &[1.0, 1.0],
    );
    assert!(a.join(&b, tolerance(linear)).is_ok());
}

#[test]
fn scaled_weights_are_the_ratio_times_the_weight() {
    // (1 / 49) * 49 is 0.9999999999999999, while (1 * 49) / 49 is 1.
    let ratio = 1.0 / 49.0;
    assert_ne!(ratio * 49.0, 1.0);
    let j = weighted(1.0, 1.0, [49.0, 49.0]).unwrap();
    assert_eq!(j.weights(), &[1.0, 1.0, ratio * 49.0]);
}
