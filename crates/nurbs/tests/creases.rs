//! Creases of curves: the angle between the two one-sided tangents at each
//! listed break, the `>=` rule against the crease angle, and splitting there.
//!
//! The oracles are polylines whose corner angles are known, and values worked
//! out in exact arithmetic outside the code. No test takes an
//! expected angle from the code under test, except where it says so: the
//! `at the angle` cases use the computed angle itself to hit the threshold
//! exactly, since only the decision (`>=`) is being tested there.

use geometry::{
    BoundingBox, Circle, Curve, CurveDerivatives, Frame, GeometryError, Line, ParameterRange,
    Point3, Side, Vector3,
};
use numeric::Tolerance;
use rcad_nurbs::{
    Crease, CreaseError, KnotVector, NurbsCurve, NurbsError, angle_between, break_angle,
    find_creases,
};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

fn tol() -> Tolerance {
    Tolerance::default()
}

/// The next double above a positive `x`.
fn up(x: f64) -> f64 {
    assert!(x > 0.0 && x.is_finite());
    f64::from_bits(x.to_bits() + 1)
}

/// The next double below a positive `x`.
fn down(x: f64) -> f64 {
    assert!(x > 0.0 && x.is_finite());
    f64::from_bits(x.to_bits() - 1)
}

struct Random(u64);

impl Random {
    fn unit(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }

    fn between(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.unit()
    }
}

/// A degree-1 curve through `points`: knots `0 0 1 2 .. n-1 n-1`, so the
/// corner at `points[i]` is the break at parameter `i`, and the derivative on
/// each segment is exactly its difference vector.
fn polyline(points: &[[f64; 3]]) -> NurbsCurve {
    let n = points.len();
    let mut knots = vec![0.0];
    knots.extend((0..n).map(|i| i as f64));
    knots.push((n - 1) as f64);
    NurbsCurve::new(
        KnotVector::new(1, knots).unwrap(),
        points
            .iter()
            .map(|&[x, y, z]| Point3::new(x, y, z))
            .collect(),
        vec![1.0; n],
    )
    .unwrap()
}

/// A path out along `+x` for one unit, then along `second` for its length:
/// one corner, at parameter 1, between the tangents `(1, 0, 0)` and `second`.
fn corner(second: [f64; 3]) -> NurbsCurve {
    polyline(&[
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0 + second[0], second[1], second[2]],
    ])
}

fn one_crease(curve: &NurbsCurve, angle: f64) -> Option<Crease> {
    let found = find_creases(curve, angle, tol()).unwrap();
    assert!(found.len() <= 1, "{found:?}");
    found.first().copied()
}

fn is_invalid_angle<T>(result: &Result<T, CreaseError>) -> bool {
    matches!(result, Err(CreaseError::InvalidAngle { .. }))
}

/// The angle at a corner, from values worked out in exact arithmetic
/// (exact arithmetic). The pipeline of the code differs from
/// them by at most one ulp (none in [2, 4)), and another maths library's `atan2` by one more. So the
/// bound is two ulps of the numbers in [2, 4), whatever the last bits are.
#[test]
fn corner_angles_match_the_worked_values() {
    let table: [([f64; 3], f64); 10] = [
        ([1.0, 0.0, 0.0], 0.0),
        ([1.0, 1.0, 0.0], FRAC_PI_4),
        ([0.0, 1.0, 0.0], FRAC_PI_2),
        ([-1.0, 1.0, 0.0], 2.356194490192345),
        ([-1.0, 0.0, 0.0], PI),
        ([3.0, 4.0, 0.0], 0.9272952180016122),
        ([4.0, -3.0, 0.0], 0.6435011087932844),
        ([-3.0, -4.0, 0.0], 2.214297435588181),
        ([0.0, 0.0, 1.0], FRAC_PI_2),
        ([1.0, 2.0, 2.0], 1.2309594173407747),
    ];
    for (second, expected) in table {
        let angle = break_angle(&corner(second), 1.0, tol()).unwrap();
        assert!(
            (angle - expected).abs() <= 4.0 * f64::EPSILON,
            "{second:?}: {angle} vs {expected}"
        );
        assert!((0.0..=PI).contains(&angle));
    }
    // Cases the arithmetic makes exact, to the bit.
    assert_eq!(
        break_angle(&corner([1.0, 0.0, 0.0]), 1.0, tol()).unwrap(),
        0.0
    );
    assert_eq!(
        break_angle(&corner([1.0, 1.0, 0.0]), 1.0, tol()).unwrap(),
        FRAC_PI_4
    );
    assert_eq!(
        break_angle(&corner([0.0, 1.0, 0.0]), 1.0, tol()).unwrap(),
        FRAC_PI_2
    );
    assert_eq!(
        break_angle(&corner([-1.0, 0.0, 0.0]), 1.0, tol()).unwrap(),
        PI
    );
}

/// The angle between two directions: symmetric to the bit, unchanged
/// by a positive scaling, `pi` apart for a direction and its reverse, and
/// refused for no direction.
#[test]
fn angle_between_directions() {
    let mut random = Random(0x9e37_79b9_7f4a_7c15);
    let vector = |random: &mut Random| {
        Vector3::new(
            random.between(-1.0, 1.0),
            random.between(-1.0, 1.0),
            random.between(-1.0, 1.0),
        )
    };
    for _ in 0..500 {
        let (a, b) = (vector(&mut random), vector(&mut random));
        let ab = angle_between(a, b).unwrap();
        assert_eq!(ab.to_bits(), angle_between(b, a).unwrap().to_bits());
        for scale in [2f64.powi(100), 2f64.powi(-100), 0.5, 8.0] {
            let scaled = Vector3::new(b.x * scale, b.y * scale, b.z * scale);
            assert_eq!(ab.to_bits(), angle_between(a, scaled).unwrap().to_bits());
        }
        let reversed = angle_between(a, Vector3::new(-b.x, -b.y, -b.z)).unwrap();
        assert!((ab + reversed - PI).abs() <= 1e-15, "{ab} {reversed}");
        assert!((0.0..=PI).contains(&ab));
    }
    // Vectors of any magnitude still have a direction.
    for size in [1e300, 1e-300, 5e-324 * 4.0] {
        let a = Vector3::new(size, 0.0, 0.0);
        let b = Vector3::new(0.0, size, 0.0);
        assert_eq!(angle_between(a, b).unwrap(), FRAC_PI_2, "{size}");
    }
    let x = Vector3::new(1.0, 0.0, 0.0);
    for bad in [
        Vector3::ZERO,
        Vector3::new(f64::NAN, 0.0, 0.0),
        Vector3::new(0.0, f64::INFINITY, 0.0),
    ] {
        assert_eq!(angle_between(x, bad), Err(GeometryError::InvalidDirection));
        assert_eq!(angle_between(bad, x), Err(GeometryError::InvalidDirection));
    }
}

/// The threshold is `>=`: a corner whose angle equals the crease
/// angle is a crease, one ulp more of crease angle makes it smooth, one ulp
/// less keeps it a crease. These angles are exact in the arithmetic used:
/// atan2 of equal numbers, of 1 and 0, of 0 and -1, and of a number under
/// 2^-27 and 1.
#[test]
fn threshold_is_at_or_above() {
    let exact: [([f64; 3], f64); 4] = [
        ([1.0, 1.0, 0.0], FRAC_PI_4),
        ([0.0, 1.0, 0.0], FRAC_PI_2),
        ([1.0, 1e-11, 0.0], 1e-11),
        ([1.0, 1e-9, 0.0], 1e-9),
    ];
    for (second, angle) in exact {
        let curve = corner(second);
        assert_eq!(
            break_angle(&curve, 1.0, tol()).unwrap(),
            angle,
            "{second:?}"
        );
        let at = one_crease(&curve, angle).expect("at the angle is a crease");
        assert_eq!((at.parameter, at.angle), (1.0, angle));
        assert!(
            one_crease(&curve, down(angle)).is_some(),
            "just under it: crease"
        );
        assert!(
            one_crease(&curve, up(angle)).is_none(),
            "just over it: smooth"
        );
    }
    // A full reversal: 180 degrees is a crease at any crease angle up to it.
    let reversal = corner([-1.0, 0.0, 0.0]);
    for angle in [PI, down(PI), 3.0, 1.0] {
        assert_eq!(one_crease(&reversal, angle).unwrap().angle, PI);
    }
}

/// The default tolerance's angular value, `1e-11`, as the crease
/// angle: a corner of exactly `1e-11` is a crease, the next one down is not.
#[test]
fn threshold_at_the_default_angular_tolerance() {
    let angular = tol().angular();
    assert_eq!(angular, 1e-11);
    assert!(one_crease(&corner([1.0, angular, 0.0]), angular).is_some());
    assert!(one_crease(&corner([1.0, up(angular), 0.0]), angular).is_some());
    assert!(one_crease(&corner([1.0, down(angular), 0.0]), angular).is_none());
    // A corner of zero is smooth at every crease angle.
    assert!(one_crease(&corner([1.0, 0.0, 0.0]), 5e-324).is_none());
}

/// Near a reversal the angle is `pi - d`, and `acos` of the dot
/// product would give `pi` for every `d` under about 1e-8. Expected values
/// from exact arithmetic. Spacing of doubles at `pi` is
/// 4.4e-16, so the margins below are far wider than a rounding.
#[test]
fn near_a_reversal_is_still_told_apart() {
    let expected = [
        (1e-3, 3.1405926539231266),
        (1e-6, 3.1415916535897934),
        (1e-9, 3.141592652589793),
        (1e-11, 3.141592653579793),
        (1e-13, 3.141592653589693),
    ];
    for (d, value) in expected {
        let curve = corner([-1.0, d, 0.0]);
        let angle = break_angle(&curve, 1.0, tol()).unwrap();
        assert!((angle - value).abs() <= 1e-15, "d {d}: {angle} vs {value}");
        // The threshold at the computed angle itself.
        assert!(one_crease(&curve, angle).is_some());
        assert!(one_crease(&curve, down(angle)).is_some());
        assert!(one_crease(&curve, up(angle)).is_none());
    }
    // d = 1e-11: 5e-12 under pi is above the corner's angle (smooth), 2e-11
    // under pi is below it (crease), and pi itself is above it (smooth).
    let curve = corner([-1.0, 1e-11, 0.0]);
    assert!(one_crease(&curve, PI - 5e-12).is_none());
    assert!(one_crease(&curve, PI - 2e-11).is_some());
    assert!(one_crease(&curve, PI).is_none());
}

/// Across the range: a corner of `d` radians, for `d` from 1e-3 to
/// 1e-13, is found at crease angles up to `d` and not above. Expected angle
/// `atan(d)` from exact arithmetic.
#[test]
fn small_corners_keep_their_size() {
    let expected = [
        (1e-3, 0.0009999996666668668),
        (1e-6, 9.999999999996666e-07),
        (1e-9, 1e-9),
        (1e-11, 1e-11),
        (1e-13, 1e-13),
    ];
    for (d, value) in expected {
        let curve = corner([1.0, d, 0.0]);
        let angle = break_angle(&curve, 1.0, tol()).unwrap();
        assert!(
            (angle - value).abs() <= 4.5e-16 * value,
            "d {d}: {angle} vs {value}"
        );
        assert!(one_crease(&curve, angle).is_some());
        assert!(one_crease(&curve, up(angle)).is_none());
        assert!(one_crease(&curve, value * 0.999).is_some());
        assert!(one_crease(&curve, value * 1.001).is_none());
    }
}

/// The crease angle must be in `(0, pi]`: zero, negative, NaN,
/// infinite and above `pi` are refused, `pi`, the double below it and the
/// smallest positive double are accepted. The check comes first, whatever the
/// curve.
#[test]
fn crease_angle_must_be_positive_and_at_most_pi() {
    let curve = corner([0.0, 1.0, 0.0]);
    let refused = [
        0.0,
        -0.0,
        -1e-300,
        -1.0,
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
        up(PI),
        4.0,
        180.0,
    ];
    for angle in refused {
        let found = find_creases(&curve, angle, tol());
        assert!(is_invalid_angle(&found), "{angle}: {found:?}");
        match found {
            Err(CreaseError::InvalidAngle { angle: carried }) => {
                assert!(carried.to_bits() == angle.to_bits() || carried.is_nan() && angle.is_nan());
            }
            other => panic!("{other:?}"),
        }
        assert!(is_invalid_angle(&curve.split_at_creases(angle, tol())));
        assert!(is_invalid_angle(&find_creases(&Stall::All, angle, tol())));
    }
    for angle in [PI, down(PI), 5e-324, f64::MIN_POSITIVE, 1.0] {
        assert!(find_creases(&curve, angle, tol()).is_ok(), "{angle}");
        assert!(curve.split_at_creases(angle, tol()).is_ok(), "{angle}");
    }
}

/// Segments `(1,0,0) (0,1,0) (0,1,0) (1,1,0) (-1,0,0)`: breaks 1 to 4 at
/// 90, 0, 45 and 135 degrees.
fn path() -> NurbsCurve {
    polyline(&[
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [1.0, 2.0, 0.0],
        [2.0, 3.0, 0.0],
        [1.0, 3.0, 0.0],
    ])
}

/// Several breaks: ascending, with their angles, deciding each at its
/// own angle. At 45 degrees the break of exactly 45 degrees is in.
#[test]
fn creases_are_listed_in_order_with_their_angles() {
    let curve = path();
    assert_eq!(curve.breaks(), vec![1.0, 2.0, 3.0, 4.0]);
    let angles: Vec<f64> = (1..=4)
        .map(|i| break_angle(&curve, i as f64, tol()).unwrap())
        .collect();
    assert_eq!(angles[0], FRAC_PI_2);
    assert_eq!(angles[1], 0.0);
    assert_eq!(angles[2], FRAC_PI_4);
    assert!((angles[3] - 2.356194490192345).abs() <= 4e-16);

    let found = find_creases(&curve, FRAC_PI_4, tol()).unwrap();
    let parameters: Vec<f64> = found.iter().map(|c| c.parameter).collect();
    assert_eq!(parameters, vec![1.0, 3.0, 4.0]);
    for crease in &found {
        assert_eq!(
            crease.angle.to_bits(),
            angles[crease.parameter as usize - 1].to_bits()
        );
    }
    let over = find_creases(&curve, up(FRAC_PI_4), tol()).unwrap();
    assert_eq!(
        over.iter().map(|c| c.parameter).collect::<Vec<_>>(),
        vec![1.0, 4.0]
    );
    let none = find_creases(&curve, up(angles[3]), tol()).unwrap();
    assert!(none.is_empty());
}

/// A closed square: its three interior corners are creases at 90
/// degrees, and none at one ulp more. The closing corner, where the curve
/// meets itself, is not a break of the curve and is not looked at.
#[test]
fn closed_square_has_three_interior_corners() {
    let square = polyline(&[
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0],
    ]);
    let found = find_creases(&square, FRAC_PI_2, tol()).unwrap();
    assert_eq!(found.len(), 3);
    assert!(found.iter().all(|c| c.angle == FRAC_PI_2));
    assert_eq!(
        found.iter().map(|c| c.parameter).collect::<Vec<_>>(),
        vec![1.0, 2.0, 3.0]
    );
    assert!(
        find_creases(&square, up(FRAC_PI_2), tol())
            .unwrap()
            .is_empty()
    );
}

/// Splitting: one more piece than creases, each over the parameters
/// between neighbouring creases, the shared end point bit for bit, the same
/// points as the original, and no crease left inside any piece.
#[test]
fn split_at_creases_cuts_where_found() {
    let curve = path();
    let pieces = curve.split_at_creases(FRAC_PI_4, tol()).unwrap();
    let cuts = [0.0, 1.0, 3.0, 4.0, 5.0];
    assert_eq!(pieces.len(), 4);
    for (i, piece) in pieces.iter().enumerate() {
        let domain = piece.domain();
        assert_eq!((domain.start(), domain.end()), (cuts[i], cuts[i + 1]));
        assert!(find_creases(piece, FRAC_PI_4, tol()).unwrap().is_empty());
        for k in 0..=40 {
            let u = domain.start() + domain.length() * f64::from(k) / 40.0;
            let (p, q) = (piece.point_at(u).unwrap(), curve.point_at(u).unwrap());
            assert!(p.coincides_with(q, tol()), "u {u}");
            assert!((p.x - q.x).abs() + (p.y - q.y).abs() + (p.z - q.z).abs() <= 1e-14);
        }
    }
    for pair in pieces.windows(2) {
        let end = pair[0].control_points().last().unwrap();
        let start = pair[1].control_points().first().unwrap();
        assert_eq!(
            (end.x.to_bits(), end.y.to_bits()),
            (start.x.to_bits(), start.y.to_bits())
        );
        assert_eq!(end.z.to_bits(), start.z.to_bits());
    }
}

/// With no crease the one piece is the curve itself, unchanged.
#[test]
fn nothing_to_split_returns_the_curve() {
    let curve = path();
    let pieces = curve.split_at_creases(up(FRAC_PI_4 * 3.0), tol()).unwrap();
    assert_eq!(pieces, vec![curve.clone()]);
    let smooth = corner([1.0, 0.0, 0.0]);
    assert_eq!(smooth.split_at_creases(1.0, tol()).unwrap(), vec![smooth]);
}

/// Degree 2, knots `0 0 0 1 1 2 2 2`: a break at 1 where the curve is only
/// continuous, with end tangents `2 (c2 - c1)` before and `2 (c3 - c2)` after.
fn quadratic(points: [[f64; 3]; 5]) -> NurbsCurve {
    NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap(),
        points
            .iter()
            .map(|&[x, y, z]| Point3::new(x, y, z))
            .collect(),
        vec![1.0; 5],
    )
    .unwrap()
}

/// Only the direction counts. Tangents `(4,0,0)` before and
/// `(2,0,0)` after the break differ in speed, not in direction.
#[test]
fn a_change_of_speed_is_not_a_crease() {
    let curve = quadratic([
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [3.0, 0.0, 0.0],
        [4.0, 0.0, 0.0],
        [5.0, 0.0, 0.0],
    ]);
    assert_eq!(curve.breaks(), vec![1.0]);
    assert_eq!(break_angle(&curve, 1.0, tol()).unwrap(), 0.0);
    assert!(find_creases(&curve, 5e-324, tol()).unwrap().is_empty());
}

/// A reversal at a break, tangents `(1,0,0)` then `(-1,0,0)`, is a
/// crease at 180 degrees. `Tolerance::is_parallel`, the rejected test, calls
/// the same angle parallel.
#[test]
fn a_reversal_is_a_crease_though_is_parallel_says_otherwise() {
    let curve = quadratic([
        [0.0, 0.0, 0.0],
        [0.5, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.5, 0.0, 0.0],
        [0.0, 0.0, 0.0],
    ]);
    let angle = break_angle(&curve, 1.0, tol()).unwrap();
    assert_eq!(angle, PI);
    assert!(tol().is_parallel(angle));
    let found = find_creases(&curve, PI, tol()).unwrap();
    assert_eq!(
        found,
        vec![Crease {
            parameter: 1.0,
            angle: PI
        }]
    );
}

/// The cubic Bezier of `x = (t - 1/2)^2`, `y = (t - 1/2)^3`: a cusp at
/// `t = 1/2`, where `C' = 0` and `C'' = (2, 0, 0)`. Control values are `x: 1/4 -1/12 -1/12 1/4`, `y: -1/8 1/8 -1/8 1/8`.
fn cusp() -> NurbsCurve {
    let x = [0.25, -1.0 / 12.0, -1.0 / 12.0, 0.25];
    let y = [-0.125, 0.125, -0.125, 0.125];
    NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        (0..4).map(|i| Point3::new(x[i], y[i], 0.0)).collect(),
        vec![1.0; 4],
    )
    .unwrap()
}

/// The recorded limit. A cusp inside one polynomial piece is not a
/// listed break, so it is not found; with a knot put there it is.
#[test]
fn a_cusp_is_found_only_where_a_knot_lists_it() {
    let curve = cusp();
    let d = curve.derivatives(0.5, 2).unwrap();
    assert!(
        d.get(1).unwrap().length() < 1e-15,
        "the curve has a cusp at 1/2"
    );
    assert!((d.get(2).unwrap().x - 2.0).abs() < 1e-14);
    assert!(curve.breaks().is_empty());
    assert!(find_creases(&curve, 5e-324, tol()).unwrap().is_empty());
    assert_eq!(curve.split_at_creases(0.1, tol()).unwrap().len(), 1);

    let listed = curve.insert_knot(0.5, 1).unwrap();
    assert_eq!(listed.breaks(), vec![0.5]);
    let found = find_creases(&listed, 3.0, tol()).unwrap();
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].parameter, 0.5);
    assert!((found[0].angle - PI).abs() <= 1e-14, "{}", found[0].angle);
    assert_eq!(listed.split_at_creases(3.0, tol()).unwrap().len(), 2);
}

/// A circle has breaks and no creases. Four quarter arcs, a rational
/// quadratic by hand, weights 1 and `1/sqrt 2`: three breaks, each of which
/// has the same tangent on both sides up to rounding.
#[test]
fn a_circle_has_breaks_but_no_creases() {
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let xy: [[f64; 2]; 9] = [
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
        [1.0, -1.0],
        [1.0, 0.0],
    ];
    let circle = NurbsCurve::new(
        KnotVector::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
        )
        .unwrap(),
        xy.iter().map(|&[x, y]| Point3::new(x, y, 0.0)).collect(),
        vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0],
    )
    .unwrap();
    assert_eq!(circle.breaks(), vec![1.0, 2.0, 3.0]);
    for u in [1.0, 2.0, 3.0] {
        assert!(break_angle(&circle, u, tol()).unwrap() < 1e-14, "u {u}");
    }
    assert!(
        find_creases(&circle, tol().angular(), tol())
            .unwrap()
            .is_empty()
    );
    assert_eq!(
        circle
            .split_at_creases(tol().angular(), tol())
            .unwrap()
            .len(),
        1
    );
}

/// Shapes with no breaks have no creases, and any interior point
/// has equal tangents on both sides, to the bit.
#[test]
fn smooth_shapes_have_no_creases() {
    let line = Line::new(
        Point3::new(1.0, 2.0, 3.0),
        Vector3::new(1.0, -1.0, 0.5),
        ParameterRange::new(-2.0, 5.0).unwrap(),
        tol(),
    )
    .unwrap();
    let frame = Frame::new(
        Point3::new(1.0, -2.0, 3.0),
        Vector3::new(1.0, 2.0, 3.0),
        Vector3::new(1.0, 0.0, 0.0),
        tol(),
    )
    .unwrap();
    let circle = Circle::new(frame, 2.0, ParameterRange::FULL_TURN, tol()).unwrap();
    let shapes: [&dyn Curve; 2] = [&line, &circle];
    for shape in shapes {
        assert!(find_creases(shape, PI, tol()).unwrap().is_empty());
        assert!(find_creases(shape, 5e-324, tol()).unwrap().is_empty());
        let domain = shape.domain();
        for k in 1..10 {
            let u = domain.start() + domain.length() * f64::from(k) / 10.0;
            assert_eq!(break_angle(shape, u, tol()).unwrap(), 0.0, "u {u}");
        }
    }
}

/// `break_angle` at the ends and outside the domain.
#[test]
fn break_angle_errors() {
    let curve = path();
    assert_eq!(
        break_angle(&curve, 0.0, tol()),
        Err(GeometryError::SideOutOfDomain {
            parameter: 0.0,
            side: Side::Before
        })
    );
    assert_eq!(
        break_angle(&curve, 5.0, tol()),
        Err(GeometryError::SideOutOfDomain {
            parameter: 5.0,
            side: Side::After
        })
    );
    for u in [-1e-300, 5.000000000000001, f64::NAN, f64::INFINITY] {
        assert!(
            matches!(
                break_angle(&curve, u, tol()),
                Err(GeometryError::ParameterOutOfDomain { .. })
            ),
            "{u}"
        );
    }
    // Just inside the ends is fine.
    assert!(break_angle(&curve, 5e-324, tol()).is_ok());
    assert!(break_angle(&curve, down(5.0), tol()).is_ok());
}

/// A curve that stalls: all derivatives vanish on the side asked for, so a
/// tangent does not exist there. Breaks at 1 and 1.5 over `[0, 2]`.
enum Stall {
    /// Everywhere.
    All,
    /// On the `After` side at 1.5 only.
    AfterAt15,
}

impl Curve for Stall {
    fn moved(
        &self,
        _: &geometry::RigidTransform,
    ) -> Result<std::sync::Arc<dyn geometry::Curve + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not moved in this test")
    }

    fn domain(&self) -> ParameterRange {
        ParameterRange::new(0.0, 2.0).unwrap()
    }

    fn evaluate(&self, u: f64) -> Result<Point3, GeometryError> {
        self.domain().check(u)?;
        Ok(Point3::new(u, 0.0, 0.0))
    }

    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        self.derivatives_from(u, order, if u == 2.0 { Side::Before } else { Side::After })
    }

    fn derivatives_from(
        &self,
        u: f64,
        order: usize,
        side: Side,
    ) -> Result<CurveDerivatives, GeometryError> {
        self.domain().check(u)?;
        let still = match self {
            Self::All => true,
            Self::AfterAt15 => u == 1.5 && side == Side::After,
        };
        CurveDerivatives::from_fn(Point3::new(u, 0.0, 0.0), order, |k| {
            if k == 1 && !still {
                Vector3::new(1.0, 0.0, 0.0)
            } else {
                Vector3::ZERO
            }
        })
    }

    fn breaks(&self) -> Vec<f64> {
        vec![1.0, 1.5]
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        BoundingBox::from_corners(Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0))
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn restricted(
        &self,
        _: geometry::ParameterRange,
        _: numeric::Tolerance,
    ) -> Result<std::sync::Arc<dyn Curve + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

/// A break with no tangent on a side fails the whole call with the
/// geometry error naming it; the lowest such break is reported, and breaks
/// before it are not skipped.
#[test]
fn an_undefined_tangent_is_an_error_naming_the_break() {
    assert_eq!(
        find_creases(&Stall::All, 1.0, tol()),
        Err(CreaseError::Geometry(GeometryError::UndefinedTangent {
            parameter: 1.0
        }))
    );
    assert_eq!(
        find_creases(&Stall::AfterAt15, 1.0, tol()),
        Err(CreaseError::Geometry(GeometryError::UndefinedTangent {
            parameter: 1.5
        }))
    );
    assert_eq!(
        break_angle(&Stall::AfterAt15, 1.5, tol()),
        Err(GeometryError::UndefinedTangent { parameter: 1.5 })
    );
    assert_eq!(break_angle(&Stall::AfterAt15, 1.0, tol()).unwrap(), 0.0);
}

/// Properties over random polylines: the crease list is exactly the
/// breaks whose angle is `>=` the crease angle, at every break's own angle
/// and one ulp above it; lists shrink as the crease angle grows; and reading
/// the path backwards gives the same angle at the mirrored corner, to the bit.
#[test]
fn creases_follow_the_break_angles() {
    let mut random = Random(0x2545_f491_4f6c_dd1d);
    for _ in 0..20 {
        let n = 12 + (random.unit() * 20.0) as usize;
        let points: Vec<[f64; 3]> = (0..n)
            .map(|_| {
                [
                    random.between(-1.0, 1.0),
                    random.between(-1.0, 1.0),
                    random.between(-1.0, 1.0),
                ]
            })
            .collect();
        let curve = polyline(&points);
        let mut reversed_points = points.clone();
        reversed_points.reverse();
        let reversed = polyline(&reversed_points);
        let angles: Vec<f64> = (1..n - 1)
            .map(|i| break_angle(&curve, i as f64, tol()).unwrap())
            .collect();
        for (k, &angle) in angles.iter().enumerate() {
            let u = (k + 1) as f64;
            let mirrored = break_angle(&reversed, (n - 1) as f64 - u, tol()).unwrap();
            assert_eq!(angle.to_bits(), mirrored.to_bits());
            let at = find_creases(&curve, angle, tol()).unwrap();
            let hit = at
                .iter()
                .find(|c| c.parameter == u)
                .expect("at its own angle");
            assert_eq!(hit.angle.to_bits(), angle.to_bits());
            let over = find_creases(&curve, up(angle), tol()).unwrap();
            assert!(over.iter().all(|c| c.parameter != u));
            for c in &at {
                assert!(c.angle >= angle);
            }
        }
        let mut previous: Option<Vec<f64>> = None;
        for step in 1..=30 {
            let ca = PI * f64::from(step) / 30.0;
            let found = find_creases(&curve, ca, tol()).unwrap();
            let parameters: Vec<f64> = found.iter().map(|c| c.parameter).collect();
            assert!(parameters.windows(2).all(|w| w[0] < w[1]));
            let expected: Vec<f64> = angles
                .iter()
                .enumerate()
                .filter(|&(_, &a)| a >= ca)
                .map(|(k, _)| (k + 1) as f64)
                .collect();
            assert_eq!(parameters, expected, "crease angle {ca}");
            if let Some(before) = previous {
                assert!(parameters.iter().all(|p| before.contains(p)));
            }
            previous = Some(parameters);
        }
    }
}

/// The angle does not depend on where the corner is in space: a
/// corner of known angle, turned by a random rotation, keeps it to 2e-15.
#[test]
fn rotated_corners_keep_their_angle() {
    let mut random = Random(0x1234_5678_9abc_def1);
    for theta in [1e-9, 0.1, 1.0, 2.0, 3.0, PI - 1e-6] {
        for _ in 0..50 {
            // Rodrigues' rotation about a random unit axis.
            let (mut ax, mut ay, mut az) = (
                random.between(-1.0, 1.0),
                random.between(-1.0, 1.0),
                random.between(-1.0, 1.0),
            );
            let norm = (ax * ax + ay * ay + az * az).sqrt();
            (ax, ay, az) = (ax / norm, ay / norm, az / norm);
            let phi = random.between(0.0, 2.0 * PI);
            let (s, c) = phi.sin_cos();
            let rotate = |v: [f64; 3]| {
                let dot = ax * v[0] + ay * v[1] + az * v[2];
                let cross = [
                    ay * v[2] - az * v[1],
                    az * v[0] - ax * v[2],
                    ax * v[1] - ay * v[0],
                ];
                [
                    v[0] * c + cross[0] * s + ax * dot * (1.0 - c),
                    v[1] * c + cross[1] * s + ay * dot * (1.0 - c),
                    v[2] * c + cross[2] * s + az * dot * (1.0 - c),
                ]
            };
            let first = rotate([1.0, 0.0, 0.0]);
            let second = rotate([theta.cos(), theta.sin(), 0.0]);
            let curve = polyline(&[
                [0.0, 0.0, 0.0],
                first,
                [
                    first[0] + second[0],
                    first[1] + second[1],
                    first[2] + second[2],
                ],
            ]);
            let angle = break_angle(&curve, 1.0, tol()).unwrap();
            assert!((angle - theta).abs() <= 2e-15, "theta {theta}: {angle}");
        }
    }
}

// ---------------------------------------------------------------- errors

/// `CreaseError` carries the errors it wraps, so that `?` works.
#[test]
fn errors_wrap_what_they_come_from() {
    let from_geometry: CreaseError = GeometryError::Overflow.into();
    assert_eq!(
        from_geometry,
        CreaseError::Geometry(GeometryError::Overflow)
    );
    let from_nurbs: CreaseError = NurbsError::WeightsTooFarApart.into();
    assert_eq!(
        from_nurbs,
        CreaseError::Nurbs(NurbsError::WeightsTooFarApart)
    );
    assert!(!format!("{}", CreaseError::InvalidAngle { angle: 4.0 }).is_empty());
    assert!(!format!("{from_geometry}").is_empty());
    assert!(!format!("{from_nurbs}").is_empty());
}
