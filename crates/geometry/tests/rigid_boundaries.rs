//! Boundary tests for `RigidTransform` (G1, part 1): overflow at and one step
//! past `f64::MAX`, the error that comes out, and the precision bounds at the
//! top of the stated range (translations up to 1e6 mm) and just over it.
//!
//! Written before the implementation, against the arithmetic fixed in the
//! spec (section 2.1):
//! - `apply_vector(v) = X * v.x + Y * v.y + Z * v.z`, per component, left to
//!   right;
//! - `apply_point(p) = origin + apply_vector(p - ORIGIN)`;
//! - `compose(first)` is `apply_frame(first.frame())`, so its translation is
//!   `self.apply_point(first.origin)`;
//! - `inverse` has origin `-(o.X, o.Y, o.Z)`, each a `Vector3::dot`.
//!
//! Every failure is `GeometryError::Overflow`, a unit variant: it carries no
//! index and no coordinate, so "which term overflowed first" cannot be seen
//! and is not tested. The spec's second error, `InvalidDirection` from the
//! rebuild of the axes, is unreachable for a valid `Frame` (rotated unit
//! vectors are unit to within rounding), so no test can reach it and none
//! tries to.
//!
//! Overflow constants, derived in exact arithmetic (Python `fractions`, checked
//! with `python3 -I` before writing):
//! - `MAX = (2 - 2^-52) * 2^1023`, so `MAX / 2` is exact and
//!   `MAX / 2 + MAX / 2 = MAX` exactly.
//! - `next_up(MAX / 2) = MAX / 2 + 2^970`. Added to `MAX / 2` the exact sum is
//!   `MAX + 2^970 = 2^1024 - 2^970`, which is halfway between `MAX`
//!   (`2^1024 - 2^971`) and `2^1024`. Ties go to the even mantissa, and
//!   `MAX`'s mantissa is all ones (odd), so the sum rounds to `2^1024`, which
//!   is `inf`.
//! - So half an ulp of `MAX`, `2^970`, is the smallest addend that overflows
//!   `MAX`; `next_down(2^970)` rounds back to `MAX`.
//!
//! Every error bound is checked with `<=`; handedness is checked with a strict
//! `>`.

use numeric::Tolerance;
use rcad_geometry::{Frame, GeometryError, Point3, RigidTransform, Vector3};

const EPS: f64 = f64::EPSILON;
const MAX: f64 = f64::MAX;

/// `2^970`, half an ulp of `f64::MAX`.
fn half_ulp_of_max() -> f64 {
    f64::from_bits((1023u64 + 970) << 52)
}

fn frame(origin: [f64; 3], z: [f64; 3], x_hint: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(origin[0], origin[1], origin[2]),
        Vector3::new(z[0], z[1], z[2]),
        Vector3::new(x_hint[0], x_hint[1], x_hint[2]),
        Tolerance::default(),
    )
    .unwrap()
}

/// Identity rotation (axes exactly `e_x, e_y, e_z`), translation `t`.
fn translation(t: [f64; 3]) -> RigidTransform {
    RigidTransform::new(frame(t, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]))
}

/// A quarter turn about z: `X = (0, 1, 0)`, `Y = (-1, 0, 0)`, `Z = (0, 0, 1)`,
/// all exact, so every sum of terms below has one non-zero term.
fn quarter_turn(t: [f64; 3]) -> RigidTransform {
    let f = frame(t, [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    assert_eq!(f.x_axis(), Vector3::new(0.0, 1.0, 0.0));
    assert_eq!(f.y_axis(), Vector3::new(-1.0, 0.0, 0.0));
    assert_eq!(f.z_axis(), Vector3::new(0.0, 0.0, 1.0));
    RigidTransform::new(f)
}

/// An eighth turn about z: `X = (a, a, 0)`, `Y = (-a, a, 0)`, `Z = (0, 0, 1)`
/// with `a` about 0.7071. Two terms of a sum can both be large here, so a
/// component can overflow while every input is finite.
fn eighth_turn(t: [f64; 3]) -> (RigidTransform, f64) {
    let f = frame(t, [0.0, 0.0, 1.0], [1.0, 1.0, 0.0]);
    let (x, y) = (f.x_axis(), f.y_axis());
    let a = x.x;
    assert!(a > 0.5 && a < 1.0);
    assert_eq!((x.y, x.z), (a, 0.0));
    assert_eq!((y.x, y.y, y.z), (-a, a, 0.0));
    (RigidTransform::new(f), a)
}

/// A rotation with no axis-aligned axis, for the precision tests.
fn tilted(t: [f64; 3]) -> RigidTransform {
    RigidTransform::new(frame(t, [1.0, 2.0, 3.0], [-3.0, 1.0, 0.5]))
}

fn at(axis: usize, value: f64) -> [f64; 3] {
    let mut c = [0.0; 3];
    c[axis] = value;
    c
}

fn coords(p: Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

fn vcoords(v: Vector3) -> [f64; 3] {
    [v.x, v.y, v.z]
}

fn point(c: [f64; 3]) -> Point3 {
    Point3::new(c[0], c[1], c[2])
}

fn vector(c: [f64; 3]) -> Vector3 {
    Vector3::new(c[0], c[1], c[2])
}

fn overflow<T: std::fmt::Debug>(r: Result<T, GeometryError>) {
    assert_eq!(r.unwrap_err(), GeometryError::Overflow);
}

/// The largest `c` for which `c * a + c * a` is finite, found by bisection on
/// the bit pattern (positive doubles are ordered like their bits). Doubling is
/// exact, so the sum is finite exactly when `c * a <= MAX / 2`. One step up,
/// the sum overflows.
fn largest_c_whose_double_is_finite(a: f64) -> f64 {
    let finite = |c: f64| (c * a + c * a).is_finite();
    let (mut lo, mut hi) = (1.0f64.to_bits(), MAX.to_bits());
    assert!(finite(f64::from_bits(lo)) && !finite(f64::from_bits(hi)));
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        if finite(f64::from_bits(mid)) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let c = f64::from_bits(lo);
    assert!(finite(c) && !finite(c.next_up()));
    assert!(c > 1e300);
    c
}

// ---- exact reference for the precision tests ----

fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let b_virtual = s - a;
    (s, (a - (s - b_virtual)) + (b - b_virtual))
}

fn two_product(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    (p, a.mul_add(b, -p))
}

/// Adds `x` to a non-overlapping expansion, smallest component first, without
/// rounding (Shewchuk's grow-expansion over `two_sum`).
fn grow(expansion: &mut Vec<f64>, x: f64) {
    let mut q = x;
    let mut out = Vec::with_capacity(expansion.len() + 1);
    for &c in expansion.iter() {
        let (s, h) = two_sum(q, c);
        q = s;
        if h != 0.0 {
            out.push(h);
        }
    }
    out.push(q);
    *expansion = out;
}

/// `result - (exact sum of terms)`, to a relative accuracy far below one ulp
/// of the difference: the terms and `-result` are summed exactly.
fn signed_error(result: f64, terms: &[f64]) -> f64 {
    let mut e = Vec::new();
    for &t in terms {
        grow(&mut e, t);
    }
    grow(&mut e, -result);
    -e.iter().sum::<f64>()
}

/// The distance between `t.apply_point(p)` and the exact image
/// `o + X p.x + Y p.y + Z p.z` under the stored (rounded) axes and origin.
fn error_of_apply_point(t: &RigidTransform, p: [f64; 3]) -> f64 {
    let f = t.frame();
    let axes = [f.x_axis(), f.y_axis(), f.z_axis()].map(vcoords);
    let o = coords(f.origin());
    let result = coords(t.apply_point(point(p)).unwrap());
    let mut sum_sq = 0.0;
    for k in 0..3 {
        let mut terms = vec![o[k]];
        for j in 0..3 {
            let (hi, lo) = two_product(axes[j][k], p[j]);
            terms.push(hi);
            terms.push(lo);
        }
        let e = signed_error(result[k], &terms);
        sum_sq += e * e;
    }
    sum_sq.sqrt()
}

fn length(c: [f64; 3]) -> f64 {
    vector(c).length()
}

fn distance(a: Point3, b: Point3) -> f64 {
    (a - b).length()
}

/// `M` of the spec for `apply_point(p)`: `|o| + |p.x| + |p.y| + |p.z|`.
fn m_point(t: &RigidTransform, p: [f64; 3]) -> f64 {
    length(coords(t.frame().origin())) + p[0].abs() + p[1].abs() + p[2].abs()
}

/// Orthonormality within `4 eps` and strict right-handedness.
fn assert_orthonormal_and_right_handed(f: &Frame, what: &str) {
    let (x, y, z) = (f.x_axis(), f.y_axis(), f.z_axis());
    let bound = 4.0 * EPS;
    for (name, d) in [("x.y", x.dot(y)), ("y.z", y.dot(z)), ("z.x", z.dot(x))] {
        assert!(d.abs() <= bound, "{what}: {name} = {d:e}");
    }
    for (name, a) in [("x", x), ("y", y), ("z", z)] {
        let off = (a.length() - 1.0).abs();
        assert!(off <= bound, "{what}: |{name}| - 1 = {off:e}");
    }
    let handed = x.cross(y);
    assert!(handed.dot(z) > 0.0, "{what}: (x cross y) . z not positive");
    let off = (handed - z).length();
    assert!(off <= bound, "{what}: |x cross y - z| = {off:e}");
}

// ---- IDENTITY and exactness at the largest finite values ----

#[test]
fn identity_keeps_the_largest_finite_values_exactly() {
    let big = [MAX, -MAX, MAX];
    assert_eq!(
        coords(RigidTransform::IDENTITY.apply_point(point(big)).unwrap()),
        big
    );
    assert_eq!(
        vcoords(RigidTransform::IDENTITY.apply_vector(vector(big)).unwrap()),
        big
    );
    let moved = RigidTransform::IDENTITY
        .apply_frame(translation(big).frame())
        .unwrap();
    assert_eq!(&moved, translation(big).frame());
}

#[test]
fn a_translation_does_not_enter_apply_vector() {
    // `apply_vector` is the rotation alone, so a translation of `MAX` cannot
    // overflow it, however large the vector.
    let t = translation([MAX, MAX, MAX]);
    let v = [MAX, -MAX, MAX];
    assert_eq!(vcoords(t.apply_vector(vector(v)).unwrap()), v);
}

// ---- apply_point ----

#[test]
fn apply_point_max_half_plus_max_half_is_exactly_max_on_each_axis() {
    for axis in 0..3 {
        for sign in [1.0, -1.0] {
            let half = sign * (MAX / 2.0);
            let t = translation(at(axis, half));
            let moved = t.apply_point(point(at(axis, half))).unwrap();
            assert_eq!(coords(moved), at(axis, sign * MAX), "axis {axis}");
        }
    }
}

#[test]
fn apply_point_one_ulp_past_max_half_overflows_on_each_axis() {
    // The sum is `MAX + 2^970`, a tie that rounds to infinity. Whichever of
    // the translation and the point carries the extra ulp, and on either side
    // of zero.
    for axis in 0..3 {
        for sign in [1.0, -1.0] {
            let half = sign * (MAX / 2.0);
            let over = sign * (MAX / 2.0).next_up();
            overflow(translation(at(axis, over)).apply_point(point(at(axis, half))));
            overflow(translation(at(axis, half)).apply_point(point(at(axis, over))));
        }
    }
}

#[test]
fn apply_point_tie_rounds_to_infinity_and_just_under_it_does_not() {
    // `MAX + 2^970` is a tie (overflows); `MAX + next_down(2^970)` is nearer
    // to `MAX` than to `2^1024` and gives `MAX`. Strictly: the addend that
    // overflows is `>= 2^970`, and one ulp below it does not.
    let tie = half_ulp_of_max();
    for axis in 0..3 {
        overflow(translation(at(axis, MAX)).apply_point(point(at(axis, tie))));
        overflow(translation(at(axis, tie)).apply_point(point(at(axis, MAX))));
        let under = tie.next_down();
        let t = translation(at(axis, MAX));
        let moved = t.apply_point(point(at(axis, under))).unwrap();
        assert_eq!(coords(moved), at(axis, MAX));
        let t = translation(at(axis, under));
        let moved = t.apply_point(point(at(axis, MAX))).unwrap();
        assert_eq!(coords(moved), at(axis, MAX));
    }
}

#[test]
fn apply_point_at_max_with_no_translation_is_exact() {
    let moved = translation([0.0; 3])
        .apply_point(point([MAX, -MAX, MAX]))
        .unwrap();
    assert_eq!(coords(moved), [MAX, -MAX, MAX]);
}

#[test]
fn apply_point_overflows_when_two_rotated_terms_add_past_max() {
    // `X * MAX + Y * MAX` is `(0, 2 a MAX, 0)` with `a > 0.5`: no coordinate of
    // either term overflows, their sum does.
    let (t, a) = eighth_turn([0.0; 3]);
    overflow(t.apply_point(point([MAX, MAX, 0.0])));
    // One term alone is `a * MAX`, finite.
    let moved = t.apply_point(point([MAX, 0.0, 0.0])).unwrap();
    assert_eq!(coords(moved), [a * MAX, a * MAX, 0.0]);
}

#[test]
fn apply_point_overflow_edge_of_a_two_term_sum() {
    // `(c, c, 0)` goes to `(0, 2 * fl(c a), 0)`. `c` is the largest value for
    // which that is finite; one ulp more overflows.
    let (t, a) = eighth_turn([0.0; 3]);
    let c = largest_c_whose_double_is_finite(a);
    let moved = t.apply_point(point([c, c, 0.0])).unwrap();
    assert_eq!(coords(moved), [0.0, (c * a) * 2.0, 0.0]);
    assert!(moved.y.is_finite());
    overflow(t.apply_point(point([c.next_up(), c.next_up(), 0.0])));
}

#[test]
fn apply_point_overflow_in_the_origin_sum_is_overflow_whatever_the_rotation() {
    // The rotated vector is finite; adding the origin is what overflows.
    // Same error, and nothing in it says which step failed.
    let t = quarter_turn([0.0, MAX, 0.0]);
    // Quarter turn: (x, 0, 0) -> (0, x, 0), so p.x = 2^970 adds 2^970 to MAX.
    overflow(t.apply_point(point([half_ulp_of_max(), 0.0, 0.0])));
    let moved = t
        .apply_point(point([half_ulp_of_max().next_down(), 0.0, 0.0]))
        .unwrap();
    assert_eq!(coords(moved), [0.0, MAX, 0.0]);
}

// ---- apply_vector ----

/// An eighth turn about x: `X = (1, 0, 0)`, `Y = (0, a, a)`, `Z = (0, -a, a)`
/// with `a` about 0.7071. Applied to `(0, MAX, MAX)`, x is 0, y cancels to
/// exactly 0 and only z, `2a MAX`, overflows: so each component's finiteness is
/// checked on its own, z included.
#[test]
fn apply_vector_overflows_when_only_z_does() {
    let f = frame([0.0; 3], [0.0, -1.0, 1.0], [1.0, 0.0, 0.0]);
    let (x, y, z) = (f.x_axis(), f.y_axis(), f.z_axis());
    let a = y.y;
    assert!(a > 0.5 && a < 1.0);
    assert_eq!((x.x, x.y, x.z), (1.0, 0.0, 0.0));
    assert_eq!((y.x, y.z), (0.0, a));
    assert_eq!((z.x, z.y, z.z), (0.0, -a, a));
    let t = RigidTransform::new(f);
    overflow(t.apply_vector(vector([0.0, MAX, MAX])));
    // The same turn on a vector whose z stays in range is fine.
    let ok = t.apply_vector(vector([0.0, MAX, 0.0])).unwrap();
    assert_eq!(vcoords(ok)[0], 0.0);
    assert!(vcoords(ok).iter().all(|c| c.is_finite()));
}

#[test]
fn apply_vector_at_max_is_exact_under_a_quarter_turn() {
    // X = (0,1,0), Y = (-1,0,0), Z = (0,0,1): every component has one
    // non-zero term, so (MAX, MAX, MAX) goes to (-MAX, MAX, MAX).
    let t = quarter_turn([0.0; 3]);
    let moved = t.apply_vector(vector([MAX, MAX, MAX])).unwrap();
    assert_eq!(vcoords(moved), [-MAX, MAX, MAX]);
    let moved = t.apply_vector(vector([-MAX, -MAX, -MAX])).unwrap();
    assert_eq!(vcoords(moved), [MAX, -MAX, -MAX]);
}

#[test]
fn apply_vector_overflows_when_two_rotated_terms_add_past_max() {
    let (t, a) = eighth_turn([0.0; 3]);
    overflow(t.apply_vector(vector([MAX, MAX, 0.0])));
    overflow(t.apply_vector(vector([-MAX, -MAX, 0.0])));
    // The same two terms with opposite signs cancel in y and add in x.
    overflow(t.apply_vector(vector([MAX, -MAX, 0.0])));
    // One term is finite.
    let moved = t.apply_vector(vector([MAX, 0.0, 0.0])).unwrap();
    assert_eq!(vcoords(moved), [a * MAX, a * MAX, 0.0]);
}

#[test]
fn apply_vector_overflow_edge_of_a_two_term_sum() {
    let (t, a) = eighth_turn([0.0; 3]);
    let c = largest_c_whose_double_is_finite(a);
    let moved = t.apply_vector(vector([c, c, 0.0])).unwrap();
    assert_eq!(vcoords(moved), [0.0, (c * a) * 2.0, 0.0]);
    overflow(t.apply_vector(vector([c.next_up(), c.next_up(), 0.0])));
}

// ---- compose: the translation of the result ----

#[test]
fn compose_translations_max_half_plus_max_half_is_exactly_max_on_each_axis() {
    for axis in 0..3 {
        for sign in [1.0, -1.0] {
            let half = sign * (MAX / 2.0);
            let (a, b) = (translation(at(axis, half)), translation(at(axis, half)));
            let c = a.compose(&b).unwrap();
            assert_eq!(c, translation(at(axis, sign * MAX)), "axis {axis}");
        }
    }
}

#[test]
fn compose_translations_one_ulp_past_max_half_overflows_in_either_operand() {
    for axis in 0..3 {
        for sign in [1.0, -1.0] {
            let half = sign * (MAX / 2.0);
            let over = sign * (MAX / 2.0).next_up();
            let (exact, past) = (translation(at(axis, half)), translation(at(axis, over)));
            overflow(past.compose(&exact));
            overflow(exact.compose(&past));
        }
    }
}

#[test]
fn compose_tie_at_half_an_ulp_of_max() {
    let tie = half_ulp_of_max();
    for axis in 0..3 {
        let big = translation(at(axis, MAX));
        overflow(big.compose(&translation(at(axis, tie))));
        overflow(translation(at(axis, tie)).compose(&big));
        let under = translation(at(axis, tie.next_down()));
        assert_eq!(big.compose(&under).unwrap(), big);
        assert_eq!(under.compose(&big).unwrap(), big);
    }
}

#[test]
fn compose_through_a_rotation_overflows_at_the_same_edge() {
    // `a` turns x into y: `a.compose(&b)` has translation
    // `a.origin + X * b.x = (0, MAX/2, 0) + (0, MAX/2, 0) = (0, MAX, 0)`.
    let b = translation([MAX / 2.0, 0.0, 0.0]);
    let a = quarter_turn([0.0, MAX / 2.0, 0.0]);
    let c = a.compose(&b).unwrap();
    assert_eq!(coords(c.frame().origin()), [0.0, MAX, 0.0]);
    assert_orthonormal_and_right_handed(c.frame(), "compose through a rotation");

    // One ulp more in either term.
    let up = (MAX / 2.0).next_up();
    overflow(quarter_turn([0.0, up, 0.0]).compose(&b));
    overflow(a.compose(&translation([up, 0.0, 0.0])));
}

// ---- inverse ----

#[test]
fn inverse_of_a_translation_by_max_is_exact() {
    for axis in 0..3 {
        for sign in [1.0, -1.0] {
            let t = translation(at(axis, sign * MAX));
            let inverse = t.inverse().unwrap();
            assert_eq!(inverse, translation(at(axis, -sign * MAX)), "axis {axis}");
        }
    }
}

#[test]
fn inverse_through_a_quarter_turn_at_max_is_exact() {
    // o = (MAX, MAX, -MAX); X = (0,1,0), Y = (-1,0,0), Z = (0,0,1):
    // (o.X, o.Y, o.Z) = (MAX, -MAX, -MAX), so the origin is (-MAX, MAX, MAX).
    // The axes are the rows of [X Y Z]: x' = (X.x, Y.x, Z.x) = (0,-1,0),
    // z' = (X.z, Y.z, Z.z) = (0,0,1), y' = z' cross x' = (1,0,0).
    let t = quarter_turn([MAX, MAX, -MAX]);
    let inverse = t.inverse().unwrap();
    let f = inverse.frame();
    assert_eq!(coords(f.origin()), [-MAX, MAX, MAX]);
    assert_eq!(f.x_axis(), Vector3::new(0.0, -1.0, 0.0));
    assert_eq!(f.y_axis(), Vector3::new(1.0, 0.0, 0.0));
    assert_eq!(f.z_axis(), Vector3::new(0.0, 0.0, 1.0));
}

#[test]
fn inverse_overflow_edge_of_a_two_term_dot_product() {
    // A cube rotation cannot overflow an inverse: each `o.axis` has one
    // non-zero term and `|o_i| <= MAX`. With the eighth turn and origin
    // `(c, c, 0)`, `o.X = c a + c a`, which is finite for the largest `c`
    // with `fl(c a) <= MAX / 2` and overflows one ulp above it. (`o.Y` is
    // `-c a + c a = 0`, `o.Z = 0`.)
    let (probe, a) = eighth_turn([0.0; 3]);
    let _ = probe;
    let c = largest_c_whose_double_is_finite(a);
    let (t, _) = eighth_turn([c, c, 0.0]);
    let inverse = t.inverse().unwrap();
    let o = coords(inverse.frame().origin());
    assert_eq!(o[0], -((c * a) * 2.0));
    assert_eq!((o[1], o[2]), (0.0, 0.0));
    let (t, _) = eighth_turn([c.next_up(), c.next_up(), 0.0]);
    overflow(t.inverse());
}

#[test]
fn inverse_overflows_when_the_dot_product_adds_past_max() {
    let (t, _) = eighth_turn([MAX, MAX, 0.0]);
    overflow(t.inverse());
    let (t, _) = eighth_turn([-MAX, -MAX, 0.0]);
    overflow(t.inverse());
}

// ---- apply_frame ----

#[test]
fn apply_frame_origin_overflow_pair() {
    let half = MAX / 2.0;
    let t = translation([half, 0.0, 0.0]);
    let moved = t
        .apply_frame(translation([half, 0.0, 0.0]).frame())
        .unwrap();
    assert_eq!(coords(moved.origin()), [MAX, 0.0, 0.0]);
    let over = translation([half.next_up(), 0.0, 0.0]);
    overflow(t.apply_frame(over.frame()));
}

#[test]
fn failures_are_overflow_and_nothing_else() {
    // A valid `Frame` is finite and orthonormal, so the rebuild's
    // `InvalidDirection` cannot occur; the only error any apply, compose or
    // inverse returns is the unit variant `Overflow`.
    let over = (MAX / 2.0).next_up();
    let a = translation([over, over, over]);
    let b = translation([MAX / 2.0, MAX / 2.0, MAX / 2.0]);
    assert_eq!(a.compose(&b).unwrap_err(), GeometryError::Overflow);
    assert_eq!(
        a.apply_point(point([MAX / 2.0; 3])).unwrap_err(),
        GeometryError::Overflow
    );
    let (eighth, _) = eighth_turn([MAX, MAX, MAX]);
    assert_eq!(eighth.inverse().unwrap_err(), GeometryError::Overflow);
    // All three coordinates overflow: still the one unit variant, with no
    // index of the first.
    assert_eq!(
        a.apply_frame(b.frame()).unwrap_err(),
        GeometryError::Overflow
    );
}

// ---- precision at the top of the stated range ----

/// Points whose distance from the origin is at most about 2e3.
const NEAR: [[f64; 3]; 4] = [
    [0.0, 0.0, 0.0],
    [1.0, 2.0, 3.0],
    [-1e3, 2e3, 5e2],
    [1e-5, -1e-5, 1e-5],
];

#[test]
fn apply_point_error_at_the_top_of_the_range_meets_both_bounds() {
    // Translations up to and including 1e6 mm: the error is within
    // 32 eps M (`<=`) and within 1e-7 mm (1% of the default linear tolerance).
    for t in [0.0, 1e-5, 1.0, 1e3, 1e6] {
        for offset in [at(0, t), at(1, -t), at(2, t)] {
            let transform = tilted(offset);
            for p in NEAR {
                let err = error_of_apply_point(&transform, p);
                let bound = 32.0 * EPS * m_point(&transform, p);
                assert!(err <= bound, "t={t:e} p={p:?}: {err:e} > {bound:e}");
                assert!(err <= 1e-7, "t={t:e} p={p:?}: {err:e} > 1e-7");
            }
        }
    }
}

#[test]
fn apply_point_error_just_over_the_top_of_the_range_stays_within_the_ulp_bound() {
    // `next_up(1e6)` and 2e6 are past the stated range. The 32 eps M bound
    // still holds, and at M ~ 2e6 it is still under 1e-7 mm: the bound itself,
    // not the measured error.
    for t in [1e6f64.next_up(), 1.5e6, 2e6] {
        for offset in [at(0, t), at(1, -t), at(2, t)] {
            let transform = tilted(offset);
            for p in NEAR {
                let err = error_of_apply_point(&transform, p);
                let bound = 32.0 * EPS * m_point(&transform, p);
                assert!(err <= bound, "t={t:e} p={p:?}: {err:e} > {bound:e}");
                assert!(bound <= 1e-7, "t={t:e}: the bound {bound:e} is over 1e-7");
            }
        }
    }
}

#[test]
fn apply_point_error_with_a_point_far_from_the_origin_too() {
    // Both terms of M large: a shape 1e6 mm out, moved 1e6 mm.
    let transform = tilted([1e6, 1e6, 1e6]);
    for p in [[1e6, -1e6, 1e6], [-1e6, 1e6, 1e6], [1e6, 1e6, -1e6]] {
        let err = error_of_apply_point(&transform, p);
        let bound = 32.0 * EPS * m_point(&transform, p);
        assert!(err <= bound, "p={p:?}: {err:e} > {bound:e}");
    }
}

#[test]
fn inverse_round_trip_error_at_the_top_of_the_range_and_just_over() {
    for t in [0.0, 1e6, 1e6f64.next_up(), 2e6] {
        let transform = tilted([t, -t, t]);
        let inverse = transform.inverse().unwrap();
        let o = length(coords(transform.frame().origin()));
        for p in NEAR {
            let there = transform.apply_point(point(p)).unwrap();
            let back = inverse.apply_point(there).unwrap();
            let err = distance(back, point(p));
            let bound = 32.0 * EPS * (o + length(p));
            assert!(err <= bound, "t={t:e} p={p:?}: {err:e} > {bound:e}");
        }
    }
}

#[test]
fn inverse_round_trip_error_for_an_axis_translation_of_1e6_is_under_1e_7() {
    let transform = tilted([1e6, 0.0, 0.0]);
    let inverse = transform.inverse().unwrap();
    for p in NEAR {
        let back = inverse
            .apply_point(transform.apply_point(point(p)).unwrap())
            .unwrap();
        let err = distance(back, point(p));
        assert!(err <= 32.0 * EPS * (1e6 + length(p)));
        assert!(err <= 1e-7, "p={p:?}: {err:e}");
    }
}

#[test]
fn compose_error_at_the_top_of_the_range_and_just_over() {
    for t in [0.0, 1e6, 1e6f64.next_up(), 2e6] {
        let a = tilted([t, 0.0, -t]);
        let b = quarter_turn([-t, t, 0.0]);
        let ab = a.compose(&b).unwrap();
        let bound_o = length(coords(a.frame().origin())) + length(coords(b.frame().origin()));
        for p in NEAR {
            let together = ab.apply_point(point(p)).unwrap();
            let in_turn = a.apply_point(b.apply_point(point(p)).unwrap()).unwrap();
            let err = distance(together, in_turn);
            let bound = 32.0 * EPS * (bound_o + length(p));
            assert!(err <= bound, "t={t:e} p={p:?}: {err:e} > {bound:e}");
            if t <= 1e6 {
                assert!(err <= 1e-7, "t={t:e} p={p:?}: {err:e} > 1e-7");
            }
        }
    }
}

#[test]
fn frames_stay_orthonormal_and_right_handed_at_the_range_ends() {
    for t in [0.0, 1e6, 1e6f64.next_up(), 2e6, MAX / 2.0] {
        let a = tilted([t, 0.0, -t]);
        let b = quarter_turn([-t, t, 0.0]);
        assert_orthonormal_and_right_handed(a.compose(&b).unwrap().frame(), "compose");
        assert_orthonormal_and_right_handed(b.compose(&a).unwrap().frame(), "compose");
        assert_orthonormal_and_right_handed(a.inverse().unwrap().frame(), "inverse");
        assert_orthonormal_and_right_handed(&a.apply_frame(b.frame()).unwrap(), "apply_frame");
    }
}

#[test]
fn right_handedness_is_strict_and_exact_for_cube_rotations() {
    // For an exact cube rotation, `(x cross y) . z` is exactly 1: strictly
    // positive, and no mirror (-1) comes out of any product or inverse.
    let turns = [
        translation([0.0; 3]),
        quarter_turn([0.0; 3]),
        quarter_turn([1.0, 2.0, 3.0]),
    ];
    for a in &turns {
        for b in &turns {
            for t in [a.compose(b).unwrap(), a.inverse().unwrap()] {
                let f = t.frame();
                let triple = f.x_axis().cross(f.y_axis()).dot(f.z_axis());
                assert!(triple > 0.0);
                assert_eq!(triple, 1.0);
            }
        }
    }
}

// ---- a partial sum past MAX with a finite result ----

/// The half turn about `(1, 1, 1)`: it takes `(m, m, m)` to itself. Its axes
/// are `(-1, 2, 2) / 3`, `(2, -1, 2) / 3` and `(2, 2, -1) / 3`, rounded, so in
/// each component two terms of `2/3 m` come before the `-1/3 m` one. With
/// `m = 0.9 MAX` the first two add to about `1.2 MAX`, past `MAX`, though the
/// whole sum is about `m`.
fn half_turn_about_diagonal(origin: [f64; 3]) -> RigidTransform {
    RigidTransform::new(frame(origin, [2.0, 2.0, -1.0], [-1.0, 2.0, 2.0]))
}

const NEAR_MAX: f64 = 0.9 * MAX;

/// Each coordinate of `got` within `bound` of `want`.
fn assert_close(got: [f64; 3], want: [f64; 3], bound: f64, what: &str) {
    for k in 0..3 {
        let off = (got[k] - want[k]).abs();
        assert!(
            off <= bound,
            "{what}[{k}]: {got:?} vs {want:?}, off {off:e}"
        );
    }
}

/// `32 eps M` with `M = |o| + |p.x| + |p.y| + |p.z|` written as `n * m`, so
/// that the bound itself does not overflow.
fn near_max_bound(n: f64) -> f64 {
    (32.0 * EPS * n) * NEAR_MAX
}

#[test]
fn apply_point_succeeds_when_only_a_partial_sum_passes_max() {
    let m = NEAR_MAX;
    let t = half_turn_about_diagonal([0.0; 3]);
    for s in [1.0, -1.0] {
        let p = [s * m; 3];
        let moved = coords(t.apply_point(point(p)).unwrap());
        assert_close(moved, p, near_max_bound(3.0), "apply_point");
        // Half as far is on the ordinary path and agrees.
        let half = coords(t.apply_point(point(p.map(|c| c / 2.0))).unwrap());
        assert_close(half.map(|c| c * 2.0), moved, near_max_bound(3.0), "half");
    }
}

#[test]
fn apply_vector_succeeds_when_only_a_partial_sum_passes_max() {
    let m = NEAR_MAX;
    let t = half_turn_about_diagonal([5.0, -7.0, 1e300]);
    for s in [1.0, -1.0] {
        let v = [s * m; 3];
        let moved = vcoords(t.apply_vector(vector(v)).unwrap());
        assert_close(moved, v, near_max_bound(3.0), "apply_vector");
    }
}

#[test]
fn apply_point_origin_cancels_a_rotated_sum_past_max() {
    // The rotated sum is about `m`, but its partial sum passes MAX; the
    // origin `-m` brings the result back to about zero. The origin has to
    // be part of the overflow-safe sum, not added to an infinite one.
    let m = NEAR_MAX;
    let t = half_turn_about_diagonal([-m; 3]);
    let moved = coords(t.apply_point(point([m; 3])).unwrap());
    assert_close(moved, [0.0; 3], near_max_bound(6.0), "origin cancels");
}

#[test]
fn apply_point_still_overflows_when_the_result_does() {
    // Origin `m` plus an image of about `m`: about `1.8 MAX`, which no
    // order of summation can hold.
    let m = NEAR_MAX;
    let t = half_turn_about_diagonal([m; 3]);
    overflow(t.apply_point(point([m; 3])));
    let t = half_turn_about_diagonal([-m; 3]);
    overflow(t.apply_point(point([-m; 3])));
    // The vector alone has no origin to add, so it is finite.
    t.apply_vector(vector([-m; 3])).unwrap();
}

#[test]
fn compose_and_apply_frame_succeed_when_only_a_partial_sum_passes_max() {
    let m = NEAR_MAX;
    let turn = half_turn_about_diagonal([0.0; 3]);
    let far = translation([m; 3]);
    let c = turn.compose(&far).unwrap();
    assert_close(
        coords(c.frame().origin()),
        [m; 3],
        near_max_bound(3.0),
        "compose",
    );
    assert_orthonormal_and_right_handed(c.frame(), "compose near MAX");
    let f = turn.apply_frame(far.frame()).unwrap();
    assert_eq!(&f, c.frame());
}

#[test]
fn inverse_succeeds_when_only_a_partial_sum_passes_max() {
    // The half turn is its own inverse, so the inverse's origin is
    // `-R^T o = -(m, m, m)`; each `o . axis` has the same partial sum past MAX.
    let m = NEAR_MAX;
    for s in [1.0, -1.0] {
        let t = half_turn_about_diagonal([s * m; 3]);
        let inverse = t.inverse().unwrap();
        let o = coords(inverse.frame().origin());
        assert_close(o, [-s * m; 3], near_max_bound(3.0), "inverse");
        assert_orthonormal_and_right_handed(inverse.frame(), "inverse near MAX");
    }
}

#[test]
fn apply_point_origin_brings_a_rotated_image_past_max_back_into_range() {
    // The eighth turn takes `(MAX, MAX, 0)` to `(0, 2a MAX, 0)`, about
    // `1.41 MAX`: the rotated vector alone is not finite. The origin
    // `(0, -MAX, 0)` brings the point back to about `0.41 MAX`, so the origin
    // must be inside the overflow-safe sum.
    let (t, a) = eighth_turn([0.0, -MAX, 0.0]);
    overflow(t.apply_vector(vector([MAX, MAX, 0.0])));
    let moved = coords(t.apply_point(point([MAX, MAX, 0.0])).unwrap());
    let want = [0.0, (2.0 * a - 1.0) * MAX, 0.0];
    assert_close(moved, want, (32.0 * EPS * 3.0) * MAX, "origin in the sum");
}
