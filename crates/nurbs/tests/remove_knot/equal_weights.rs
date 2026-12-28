//! Curves whose weights are all 1, where the bound is a distance between
//! control points.

use super::fixtures::{
    NONE, Random, assert_bound, assert_near, change, coords, curve, curve2, interior, random_curve,
};
use rcad_nurbs::NurbsCurve;

const INF: f64 = f64::INFINITY;

// The corner is 0.5 above the middle of its neighbours, and that is the whole
// change, at the knot.
#[test]
fn a_corner_comes_out_with_its_height_as_the_bound() {
    let original = curve(
        1,
        &[0.0, 0.0, 1.0, 2.0, 2.0],
        &[[0.0, 0.0, 0.0], [1.0, 0.5, 0.0], [2.0, 0.0, 0.0]],
        &[1.0; 3],
    );
    let (new, r) = original.remove_knot(1.0, 1, 10.0).unwrap();
    assert_eq!(r.removed, 1);
    assert_bound(r.bound, 0.5);
    assert_eq!(new.knots().as_slice(), [0.0, 0.0, 2.0, 2.0]);
    assert_eq!(coords(&new), [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]]);
    assert_eq!(new.weights(), [1.0, 1.0]);
    assert!((change(&original, &new) - 0.5).abs() < 1e-12);

    let (same, r) = original.remove_knot(1.0, 1, 0.5 - 1e-11).unwrap();
    assert_eq!((same, r), (original.clone(), NONE));
    let (_, r) = original.remove_knot(1.0, 1, 0.5 + 1e-11).unwrap();
    assert_eq!(r.removed, 1);
}

// Degree 2 with a double knot, where the curve is at the third control point.
// The middle of that point's neighbours is (2, 1).
fn double_knot(y: f64) -> NurbsCurve {
    curve(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0],
        &[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [2.0, y, 0.0],
            [3.0, 2.0, 0.0],
            [4.0, 2.0, 0.0],
        ],
        &[1.0; 5],
    )
}

#[test]
fn an_exact_removal_has_a_bound_of_rounding_only() {
    let original = double_knot(1.0);
    let (new, r) = original.remove_knot(1.0, 1, 1e-12).unwrap();
    assert_eq!(r.removed, 1);
    assert!(0.0 < r.bound, "{}", r.bound);
    assert_eq!(new.knots().as_slice(), [0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0]);
    assert_eq!(
        coords(&new),
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [3.0, 2.0, 0.0],
            [4.0, 2.0, 0.0]
        ]
    );
    let (same, r) = original.remove_knot(1.0, 1, 0.0).unwrap();
    assert_eq!((same, r), (original, NONE));
}

// With y = 1.5 the first copy moves the point at the knot by 0.5. After the
// second the points are (0,0), (2,2), (4,2), and putting both copies back
// gives (0,0), (1,1), (2,1.5), (3,2), (4,2). The largest difference from the
// original is now at the second point, and is 1.
#[test]
fn two_copies_come_out_one_after_the_other() {
    let original = double_knot(1.5);
    let (once, one) = original.remove_knot(1.0, 1, INF).unwrap();
    assert_eq!(one.removed, 1);
    assert_bound(one.bound, 0.5);
    let (twice, two) = original.remove_knot(1.0, 2, INF).unwrap();
    assert_eq!(two.removed, 2);
    assert_bound(two.bound, 1.0);
    assert_eq!(twice.knots().as_slice(), [0.0, 0.0, 0.0, 2.0, 2.0, 2.0]);
    assert_eq!(
        coords(&twice),
        [[0.0, 0.0, 0.0], [2.0, 2.0, 0.0], [4.0, 2.0, 0.0]]
    );

    // The limit decides between two copies, one and none.
    let with = |limit| original.remove_knot(1.0, 2, limit).unwrap();
    assert_eq!(with(two.bound.next_up()), (twice.clone(), two));
    assert_eq!(with(two.bound), (twice, two));
    assert_eq!(with(two.bound.next_down()), (once.clone(), one));
    assert_eq!(with(one.bound), (once, one));
    assert_eq!(with(one.bound.next_down()), (original.clone(), NONE));
}

// With y = 4 the first copy moves the point at the knot by 3. Both together
// move it by 4 - 1.5 = 2.5, and the others by at most 1. So the bound is not
// that of the last copy (1) nor the sum (4), and a limit between 2.5 and 3
// takes both copies although it does not take one.
#[test]
fn the_bound_is_that_of_the_whole_change() {
    let original = double_knot(4.0);
    let (_, one) = original.remove_knot(1.0, 1, INF).unwrap();
    assert_bound(one.bound, 3.0);
    let (new, two) = original.remove_knot(1.0, 2, INF).unwrap();
    assert_bound(two.bound, 2.5);
    assert_eq!(original.remove_knot(1.0, 2, 2.7).unwrap(), (new, two));
    assert_eq!(
        original.remove_knot(1.0, 1, 2.7).unwrap(),
        (original.clone(), NONE)
    );
    assert_eq!(
        original.remove_knot(1.0, 2, 2.4).unwrap(),
        (original.clone(), NONE)
    );
}

// Degree 2 and the knot at 4 of 5: one new point, and two old ones that each
// give it. The second says (4,4) = 0.8 X + 0.2 (0,0), so X = (5,5), and then
// the third should be 0.8 (10,0) + 0.2 X = (9,1). It is (9,5), 4 away. Taking
// X from the third instead would leave the second 16 away.
#[test]
fn the_new_points_come_from_the_side_that_misses_least() {
    let points = [
        [0.0, 0.0, 0.0],
        [4.0, 4.0, 0.0],
        [9.0, 5.0, 0.0],
        [10.0, 0.0, 0.0],
    ];
    let mut mirrored = points;
    mirrored.reverse();
    for (u, points) in [(4.0, points), (1.0, mirrored)] {
        let original = curve(2, &[0.0, 0.0, 0.0, u, 5.0, 5.0, 5.0], &points, &[1.0; 4]);
        let (new, r) = original.remove_knot(u, 1, INF).unwrap();
        assert_bound(r.bound, 4.0);
        let [x, y, z] = coords(&new)[1];
        assert!((x - 5.0).abs() < 1e-14 && (y - 5.0).abs() < 1e-14 && z == 0.0);
    }
}

#[test]
fn an_inserted_knot_comes_out_again() {
    let mut r = Random(0x1234_5678_9abc_def1);
    for degree in 1..=5 {
        for copies in 1..=degree {
            for _ in 0..4 {
                let original = random_curve(&mut r, degree, false, [1.0, 1.0]);
                // Where there was no knot.
                let u = r.between(0.05, 0.95) * original.domain().end();
                assert_eq!(original.knots().multiplicity(u), 0);
                let inserted = original.insert_knot(u, copies).unwrap();
                let (back, got) = inserted.remove_knot(u, copies, 1e-10).unwrap();
                assert_eq!(got.removed, copies, "degree {degree}");
                assert_near(&back, &original, 1e-11);
                // On a knot, which stays when the added copies are gone.
                if copies < degree {
                    let (u, _) = interior(&original)[1];
                    let inserted = original.insert_knot(u, copies).unwrap();
                    let (back, got) = inserted.remove_knot(u, copies + 1, 1e-10).unwrap();
                    assert_eq!(got.removed, copies, "degree {degree}");
                    assert_near(&back, &original, 1e-11);
                }
            }
        }
    }
}

// A knot a thousandth of a span from its neighbour. Working from the wrong
// side divides by that share again and again.
#[test]
fn an_inserted_knot_near_another_comes_out_without_losing_digits() {
    let points: Vec<_> = (0..7)
        .map(f64::from)
        .map(|x| [x, (x * 1.7).sin(), (x * 0.9).cos()])
        .collect();
    let knots = [
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0,
    ];
    let original = curve(5, &knots, &points, &[1.0; 7]);
    for u in [1e-3, 2.0 - 1e-3] {
        let inserted = original.insert_knot(u, 1).unwrap();
        let (back, r) = inserted.remove_knot(u, 1, 1e-10).unwrap();
        assert_eq!(r.removed, 1);
        assert_near(&back, &original, 1e-13);
    }
}

#[test]
fn the_measured_change_is_within_the_bound() {
    let mut r = Random(0x0bad_cafe_0bad_cafe);
    let mut closest: f64 = 0.0;
    for degree in 1..=5 {
        for round in 0..8 {
            let original = random_curve(&mut r, degree, round % 2 == 1, [1.0, 1.0]);
            for (u, copies) in interior(&original) {
                for times in 1..=copies {
                    let (new, got) = original.remove_knot(u, times, INF).unwrap();
                    assert_eq!(got.removed, times, "degree {degree}");
                    let moved = change(&original, &new);
                    assert!(moved <= got.bound, "degree {degree}: {moved} {got:?}");
                    assert!(moved > 1e-6, "degree {degree}: {moved}");
                    closest = closest.max(moved / got.bound);
                }
            }
        }
    }
    // In degree 1 the bound is the change.
    assert!(closest > 0.999_999, "{closest}");
}

// Every coordinate that the points share stays as it is, so a curve in the
// plane z = 0.1 does not leave it.
#[test]
fn a_shared_coordinate_is_kept() {
    let mut r = Random(0xf1a7);
    let space = random_curve(&mut r, 4, true, [1.0, 1.0]);
    let flat: Vec<_> = coords(&space).iter().map(|p| [p[0], p[1], 0.1]).collect();
    let original = curve(4, space.knots().as_slice(), &flat, space.weights());
    for (u, copies) in interior(&original) {
        let (new, got) = original.remove_knot(u, copies, INF).unwrap();
        assert_eq!(got.removed, copies);
        assert!(coords(&new).iter().all(|p| p[2] == 0.1), "{new:?}");
    }
}

#[test]
fn a_p_curve_gives_what_the_same_curve_in_space_gives() {
    let mut r = Random(0x2d);
    for weights in [[1.0, 1.0], [0.8, 1.25]] {
        let random = random_curve(&mut r, 3, true, weights);
        let knots = random.knots().as_slice();
        let uv: Vec<_> = coords(&random).iter().map(|p| [p[0], p[1]]).collect();
        let xyz: Vec<_> = uv.iter().map(|p| [p[0], p[1], 0.0]).collect();
        let flat = curve2(3, knots, &uv, random.weights());
        let space = curve(3, knots, &xyz, random.weights());
        let (u, _) = interior(&space)[0];
        let (a, in_plane) = flat.remove_knot(u, 2, INF).unwrap();
        let (b, in_space) = space.remove_knot(u, 2, INF).unwrap();
        assert_eq!((in_plane.removed, in_space.removed), (2, 2));
        assert!((in_plane.bound - in_space.bound).abs() <= 1e-15 * in_space.bound);
        assert_eq!((a.knots(), a.weights()), (b.knots(), b.weights()));
        let uv: Vec<_> = a.control_points().iter().map(|p| [p.u, p.v, 0.0]).collect();
        assert_eq!(uv, coords(&b));
    }
}
