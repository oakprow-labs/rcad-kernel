//! Curves with different weights, where a removal changes weights as well as
//! points, and the bound is still a distance.

use super::fixtures::{
    NONE, Random, assert_bound, assert_near, change, coords, curve, interior, random_curve,
};
use rcad_nurbs::NurbsCurve;

const INF: f64 = f64::INFINITY;

fn corner(points: [[f64; 3]; 3], weights: [f64; 3]) -> NurbsCurve {
    curve(1, &[0.0, 0.0, 1.0, 2.0, 2.0], &points, &weights)
}

// The weighted points are (0,0,0; 1), (6,2y,0; 2) and (12,12,0; 3). The middle
// of the outer ones is (6,6,0; 2), so the knot comes out exactly when y = 3.
// Otherwise the point at the knot moves by |y - 3| and no weight changes: the
// bound is that distance, whatever the weights.
#[test]
fn where_no_weight_changes_the_bound_is_the_distance() {
    let skew = |y| {
        corner(
            [[0.0, 0.0, 0.0], [3.0, y, 0.0], [4.0, 4.0, 0.0]],
            [1.0, 2.0, 3.0],
        )
    };
    let (new, r) = skew(3.0).remove_knot(1.0, 1, 1e-12).unwrap();
    assert_eq!(r.removed, 1);
    assert_eq!(coords(&new), [[0.0, 0.0, 0.0], [4.0, 4.0, 0.0]]);
    assert_eq!(new.weights(), [1.0, 3.0]);

    let original = skew(3.5);
    let (same, r) = original.remove_knot(1.0, 1, 0.5 - 1e-11).unwrap();
    assert_eq!((same, r), (original.clone(), NONE));
    let (new, r) = original.remove_knot(1.0, 1, 0.5 + 1e-11).unwrap();
    assert_eq!(r.removed, 1);
    assert_bound(r.bound, 0.5);
    assert!((change(&original, &new) - 0.5).abs() < 1e-12);
}

// Weights 1, 3, 1 become 1, 1, 1 at the knot, and the point there stays at
// (1,0,0). The curve still moves along itself: on the first span by
// 3t/(1+2t) - t, at most 2 - sqrt(3). The bound is (1 - 1/3) times the
// distance 1 to a neighbour.
#[test]
fn a_changed_weight_alone_counts() {
    let original = corner(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]],
        [1.0, 3.0, 1.0],
    );
    let (new, r) = original.remove_knot(1.0, 1, INF).unwrap();
    assert_eq!(r.removed, 1);
    assert_bound(r.bound, 2.0 / 3.0);
    assert!((change(&original, &new) - (2.0 - 3.0_f64.sqrt())).abs() < 1e-5);
}

// The same weights, with the point 1 off the line and the neighbours along it:
// the two parts of the bound are at right angles, (0,1) and (2/3,0).
#[test]
fn a_moved_point_and_a_changed_weight_add_up_as_vectors() {
    let original = corner(
        [[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]],
        [1.0, 3.0, 1.0],
    );
    let (_, r) = original.remove_knot(1.0, 1, INF).unwrap();
    assert_bound(r.bound, 13.0_f64.sqrt() / 3.0);
}

// Weights 1, 3, 3 and points at 0, 2.75 and 3 on a line. The knot comes out to
// the weight 2 and the point 2.25. The point has moved by 0.5 and the lost
// third of the weight counts towards the far end: 0.5 + 2.25 / 3 = 1.25.
#[test]
fn a_moved_point_and_a_changed_weight_count_with_their_signs() {
    let mut points = [[0.0, 0.0, 0.0], [2.75, 0.0, 0.0], [3.0, 0.0, 0.0]];
    let mut weights = [1.0, 3.0, 3.0];
    for _ in 0..2 {
        let original = corner(points, weights);
        let (new, r) = original.remove_knot(1.0, 1, INF).unwrap();
        assert_bound(r.bound, 1.25);
        assert!(change(&original, &new) <= r.bound);
        points.reverse();
        weights.reverse();
    }
}

// Only the weight of the third point changes, from 3 to 1. On the second span
// the curve also feels the last point, two further on and 8 away.
#[test]
fn a_changed_weight_counts_towards_every_point_that_acts_with_it() {
    let mut points = [0.0, 1.0, 2.0, 3.0, 10.0].map(|x| [x, 0.0, 0.0]);
    for _ in 0..2 {
        let original = curve(
            2,
            &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0],
            &points,
            &[1.0, 1.0, 3.0, 1.0, 1.0],
        );
        let (_, r) = original.remove_knot(1.0, 1, INF).unwrap();
        assert_bound(r.bound, 16.0 / 3.0);
        points.reverse();
    }
}

// A bound on weighted points would grow with the distance from the origin.
#[test]
fn the_bound_does_not_depend_on_where_the_curve_is() {
    let mut r = Random(0x0ff5e7);
    let random = random_curve(&mut r, 3, true, [0.8, 1.25]);
    let moved = |by: f64| {
        // Multiples of 2^-20, so that the points move exactly.
        let points: Vec<_> = coords(&random)
            .iter()
            .map(|p| p.map(|x| (x * 1048576.0).round() / 1048576.0 + by))
            .collect();
        curve(3, random.knots().as_slice(), &points, random.weights())
    };
    for (u, copies) in interior(&random) {
        let (_, near) = moved(0.0).remove_knot(u, copies, INF).unwrap();
        let (_, far) = moved(1024.0).remove_knot(u, copies, INF).unwrap();
        assert_eq!((near.removed, far.removed), (copies, copies));
        assert!((near.bound - far.bound).abs() < 1e-9, "{near:?} {far:?}");
    }
}

// The new second control point would have the weight
// (0.1 - 0.5 * 1) / 0.5 = -0.8.
#[test]
fn a_removal_that_needs_a_negative_weight_is_not_made() {
    let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 2.0];
    let points = [
        [0.0, 0.0, 0.0],
        [1.0, 2.0, 0.0],
        [2.0, -1.0, 1.0],
        [3.0, 1.0, 0.5],
        [4.0, 0.0, 0.0],
    ];
    let with = |w| curve(3, &knots, &points, &[1.0, w, 0.5, 3.0, 2.0]);
    // At 0.5 the new weight is 0.
    for w in [0.1, 0.5] {
        let original = with(w);
        let (same, r) = original.remove_knot(1.0, 1, INF).unwrap();
        assert_eq!((same, r), (original, NONE), "{w}");
    }
    let (new, r) = with(0.5_f64.next_up()).remove_knot(1.0, 1, INF).unwrap();
    assert_eq!(r.removed, 1);
    assert_eq!(new.weights()[1], f64::EPSILON);
}

#[test]
fn equal_weights_near_the_knot_are_kept() {
    let mut r = Random(0x1dea);
    for degree in 2..=5 {
        for _ in 0..4 {
            let random = random_curve(&mut r, degree, false, [1.0, 1.0]);
            let (u, _) = interior(&random)[1];
            // Points 1 to `degree + 2` are the ones worked with.
            let mut weights = vec![0.7; degree + 4];
            weights[0] = 0.5;
            weights[degree + 3] = 3.0;
            let original = curve(
                degree,
                random.knots().as_slice(),
                &coords(&random),
                &weights,
            );
            let (new, got) = original.remove_knot(u, 1, INF).unwrap();
            assert_eq!(got.removed, 1);
            weights.remove(2);
            assert_eq!(new.weights(), weights, "degree {degree}");
        }
    }
}

// The weight next to those that are replaced counts too: the new second one
// is (1 - 0.5 * 1.5) / 0.5 = 0.5.
#[test]
fn one_different_weight_at_the_edge_is_enough() {
    let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 2.0];
    let points = [0.0, 1.0, 2.0, 3.0, 4.0].map(|x: f64| [x, x * x, 0.0]);
    for (weights, expected) in [
        ([1.5, 1.0, 1.0, 1.0, 1.0], [1.5, 0.5, 1.0, 1.0]),
        ([1.0, 1.0, 1.0, 1.0, 1.5], [1.0, 1.0, 0.5, 1.5]),
    ] {
        let original = curve(3, &knots, &points, &weights);
        let (new, r) = original.remove_knot(1.0, 1, INF).unwrap();
        assert_eq!(r.removed, 1);
        assert_eq!(new.weights(), expected);
    }
}

#[test]
fn an_inserted_knot_comes_out_with_its_weights() {
    let mut r = Random(0xfeed_5eed_0001);
    for degree in 1..=5 {
        for copies in 1..=degree {
            for _ in 0..4 {
                let original = random_curve(&mut r, degree, false, [0.2, 5.0]);
                let u = r.between(0.05, 0.95) * original.domain().end();
                assert_eq!(original.knots().multiplicity(u), 0);
                let inserted = original.insert_knot(u, copies).unwrap();
                let (back, got) = inserted.remove_knot(u, copies, 1e-10).unwrap();
                assert_eq!(got.removed, copies, "degree {degree}");
                assert_near(&back, &original, 1e-10);
            }
        }
    }
}

#[test]
fn the_measured_change_is_within_the_bound() {
    let mut r = Random(0xabad_1dea_0002);
    let (mut cases, mut removals) = (0, 0);
    let mut closest: f64 = 0.0;
    for degree in 1..=5 {
        for round in 0..8 {
            let original = random_curve(&mut r, degree, round % 2 == 1, [0.2, 5.0]);
            for (u, copies) in interior(&original) {
                for times in 1..=copies {
                    cases += 1;
                    let (new, got) = original.remove_knot(u, times, INF).unwrap();
                    if got.removed == 0 {
                        continue;
                    }
                    removals += 1;
                    let moved = change(&original, &new);
                    assert!(moved <= got.bound, "degree {degree}: {moved} {got:?}");
                    closest = closest.max(moved / got.bound);
                }
            }
        }
    }
    // Some need a weight that is not positive, but most do not.
    assert!(2 * removals >= cases, "{removals} of {cases}");
    assert!(closest > 0.5, "{closest}");
}

#[test]
fn the_limit_is_inclusive() {
    let mut r = Random(0x71);
    for degree in [1, 2, 3, 5] {
        let original = random_curve(&mut r, degree, false, [0.8, 1.25]);
        let (u, _) = interior(&original)[1];
        let all = original.remove_knot(u, 1, INF).unwrap();
        assert_eq!(all.1.removed, 1, "degree {degree}");
        let bound = all.1.bound;
        assert_eq!(original.remove_knot(u, 1, bound).unwrap(), all);
        assert_eq!(original.remove_knot(u, 1, bound.next_up()).unwrap(), all);
        assert_eq!(
            original.remove_knot(u, 1, bound.next_down()).unwrap(),
            (original.clone(), NONE)
        );
    }
}

// The second copy cannot be made: it needs a negative weight. The first came
// out, and is kept.
#[test]
fn copies_that_came_out_are_kept_when_a_later_one_cannot() {
    let points: Vec<_> = (0..5).map(|i| [f64::from(i), 0.0, 0.0]).collect();
    let original = curve(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0],
        &points,
        &[1.0, 0.1, 1.0, 0.1, 1.0],
    );
    let (new, r) = original.remove_knot(1.0, 2, INF).unwrap();
    assert_eq!(r.removed, 1);
    assert_bound(r.bound, 1.8);
    assert_eq!((new, r), original.remove_knot(1.0, 1, INF).unwrap());
}

// Only points and weights within the degree of each other act together. Here
// the last point is 100 away, five places from the second.
#[test]
fn points_further_apart_than_the_degree_do_not_count() {
    let go = |reverse: bool| {
        let mut points: Vec<_> = [0.0, 1.0, 2.0, 3.0, 4.0, 100.0]
            .map(|x| [x, 0.0, 0.0])
            .into();
        let mut weights = [1.0, 1.0, 3.0, 1.0, 1.0, 1.0];
        if reverse {
            points.reverse();
            weights.reverse();
        }
        let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 3.0, 3.0, 3.0];
        let knots: Vec<_> = if reverse {
            knots.iter().rev().map(|k| 3.0 - k).collect()
        } else {
            knots.into()
        };
        let u = if reverse { 2.0 } else { 1.0 };
        curve(2, &knots, &points, &weights)
            .remove_knot(u, 1, INF)
            .unwrap()
            .1
    };
    for reverse in [false, true] {
        let r = go(reverse);
        assert_eq!(r.removed, 1);
        assert!(
            (4.0 / 3.0 - 1e-12..4.0 / 3.0 + 1e-10).contains(&r.bound),
            "{r:?}"
        );
    }
}
