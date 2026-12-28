//! Behavioural tests for `rcad_geometry::RigidTransform` (G1, part 1).
//! Written before the implementation: it does not compile until the API lands.
//!
//! Target path: crates/geometry/tests/rigid.rs. Written before the
//! implementation, against the public API only. Names other than `compose`
//! and `inverse` are provisional (spec owner questions 1-4).
//!
//! Exact oracle values come from `oracle/rigid.py`: Python `fractions`
//! arithmetic, printed as `float(Fraction)` (one correct rounding). In Rust a
//! value such as `32.0 / 3.0` is one correctly rounded division of two exact
//! operands, so it is the same f64 as the oracle's; that is how the thirds
//! and sevenths below are written. Bounds are spec section 3, with `<=`.

use numeric::Tolerance;
use rcad_geometry::{Frame, Point3, RigidTransform, Vector3};

const EPS: f64 = f64::EPSILON;

fn tol() -> Tolerance {
    Tolerance::default()
}

fn pt(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn vec3(x: f64, y: f64, z: f64) -> Vector3 {
    Vector3::new(x, y, z)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        pt(o[0], o[1], o[2]),
        vec3(z[0], z[1], z[2]),
        vec3(x[0], x[1], x[2]),
        tol(),
    )
    .expect("test frame is valid")
}

fn xf(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> RigidTransform {
    RigidTransform::new(frame(o, z, x))
}

fn arr(p: Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

fn varr(v: Vector3) -> [f64; 3] {
    [v.x, v.y, v.z]
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

fn mag(a: [f64; 3]) -> f64 {
    dist(a, [0.0; 3])
}

/// The test's own arithmetic for a placement, same expression order as the
/// spec: `o + (X*p.x + Y*p.y + Z*p.z)`, read through the accessors.
fn plain(f: &Frame, p: [f64; 3]) -> [f64; 3] {
    let (o, x, y, z) = (
        arr(f.origin()),
        varr(f.x_axis()),
        varr(f.y_axis()),
        varr(f.z_axis()),
    );
    let mut out = [0.0; 3];
    for i in 0..3 {
        out[i] = o[i] + (x[i] * p[0] + y[i] * p[1] + z[i] * p[2]);
    }
    out
}

/// Spec section 3 `M` for a point `o + X p.x + Y p.y + Z p.z`: the sum of
/// the magnitudes of its terms, `|o| + |p.x| + |p.y| + |p.z|` (the axes are
/// unit). Never `|result|`, which can cancel.
fn m_point(o: [f64; 3], p: [f64; 3]) -> f64 {
    mag(o) + p[0].abs() + p[1].abs() + p[2].abs()
}

/// Spec section 3 `M` for a rotated vector `X v.x + Y v.y + Z v.z`:
/// `|v.x| + |v.y| + |v.z|`.
fn m_vector(v: [f64; 3]) -> f64 {
    v[0].abs() + v[1].abs() + v[2].abs()
}

/// Axes of a frame from `apply_frame`, `compose` or `inverse` against the
/// exact rational oracle: `8 EPS` (spec section 3: each input axis is within
/// 2 EPS of exact after `Frame::new`, rotating a unit vector adds at most
/// 3 EPS, the rebuild's normalise and reject at most 3 EPS more).
/// Measured in an f64 simulation of the spec's arithmetic: 0.5 EPS worst.
const AXIS_K: f64 = 8.0;

/// `|got - want| <= k * EPS * m`, Euclidean. `<=`: meeting the bound passes.
fn assert_within(got: [f64; 3], want: [f64; 3], k: f64, m: f64, what: &str) {
    let d = dist(got, want);
    let bound = k * EPS * m;
    assert!(
        d <= bound,
        "{what}: error {d:e} > bound {bound:e} (got {got:?}, want {want:?})"
    );
}

/// A frame's axes are orthonormal within `4 EPS` and right-handed.
fn assert_orthonormal(f: &Frame, what: &str) {
    let (x, y, z) = (varr(f.x_axis()), varr(f.y_axis()), varr(f.z_axis()));
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    for (name, d) in [("xy", dot(x, y)), ("yz", dot(y, z)), ("zx", dot(z, x))] {
        assert!(
            d.abs() <= 4.0 * EPS,
            "{what}: axes {name} not orthogonal: {d:e}"
        );
    }
    for (name, a) in [("x", x), ("y", y), ("z", z)] {
        assert!(
            (mag(a) - 1.0).abs() <= 4.0 * EPS,
            "{what}: axis {name} not unit: {:e}",
            mag(a) - 1.0
        );
    }
    let c = [
        x[1] * y[2] - x[2] * y[1],
        x[2] * y[0] - x[0] * y[2],
        x[0] * y[1] - x[1] * y[0],
    ];
    assert!(dot(c, z) > 0.0, "{what}: not right-handed");
    assert!(
        dist(c, z) <= 4.0 * EPS,
        "{what}: x cross y differs from z by {:e}",
        dist(c, z)
    );
}

/// Seeded 64-bit LCG, uniform in [-1, 1): no dependency, reproducible.
struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((self.0 >> 11) as f64 / (1u64 << 52) as f64) - 1.0
    }
    fn triple(&mut self, scale: f64) -> [f64; 3] {
        [
            self.next() * scale,
            self.next() * scale,
            self.next() * scale,
        ]
    }
    fn transform(&mut self, scale: f64) -> RigidTransform {
        loop {
            let (z, x) = (self.triple(1.0), self.triple(1.0));
            if let Ok(f) = Frame::new(
                pt(
                    self.next() * scale,
                    self.next() * scale,
                    self.next() * scale,
                ),
                vec3(z[0], z[1], z[2]),
                vec3(x[0], x[1], x[2]),
                tol(),
            ) {
                return RigidTransform::new(f);
            }
        }
    }
}

/// The 24 right-handed cube rotations as transforms with translation `t`.
fn cube(t: [f64; 3]) -> Vec<RigidTransform> {
    let axes: [[f64; 3]; 6] = [
        [1.0, 0.0, 0.0],
        [-1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, -1.0, 0.0],
        [0.0, 0.0, 1.0],
        [0.0, 0.0, -1.0],
    ];
    let mut out = Vec::new();
    for z in axes {
        for x in axes {
            let dot = z[0] * x[0] + z[1] * x[1] + z[2] * x[2];
            if dot == 0.0 {
                out.push(xf(t, z, x));
            }
        }
    }
    assert_eq!(out.len(), 24, "the cube has 24 proper rotations");
    out
}

// ---------------------------------------------------------------- identity

#[test]
fn identity_leaves_points_bitwise() {
    // Oracle: identity maps p to 0 + (1*p.x + 0*p.y + 0*p.z) = p, for finite p.
    for p in [[0.0, 0.0, 0.0], [1.5, -2.25, 3.0e5], [1e-300, -1e300, 0.1]] {
        let q = RigidTransform::IDENTITY
            .apply_point(pt(p[0], p[1], p[2]))
            .unwrap();
        assert_eq!(arr(q), p);
    }
}

#[test]
fn identity_frame_is_the_world_frame() {
    let f = RigidTransform::IDENTITY.frame();
    assert_eq!(arr(f.origin()), [0.0, 0.0, 0.0]);
    assert_eq!(varr(f.x_axis()), [1.0, 0.0, 0.0]);
    assert_eq!(varr(f.y_axis()), [0.0, 1.0, 0.0]);
    assert_eq!(varr(f.z_axis()), [0.0, 0.0, 1.0]);
}

#[test]
fn new_keeps_the_frame_it_is_given() {
    let f = frame([1.0, 2.0, 3.0], [1.0, 2.0, 2.0], [2.0, 1.0, -2.0]);
    assert_eq!(*RigidTransform::new(f).frame(), f);
}

#[test]
fn identity_vector_is_unchanged_bitwise() {
    let v = RigidTransform::IDENTITY
        .apply_vector(vec3(0.1, -0.2, 0.3))
        .unwrap();
    assert_eq!(varr(v), [0.1, -0.2, 0.3]);
}

// ----------------------------------------------------- exact quarter turn

#[test]
fn quarter_turn_takes_points_to_exact_integers() {
    // oracle/rigid.py case C1: z=(0,0,1), x=(0,1,0), o=(10,20,30) gives axes
    // X=(0,1,0), Y=(-1,0,0), Z=(0,0,1); (1,2,3) -> o + 1X + 2Y + 3Z = (8,21,33).
    let t = xf([10.0, 20.0, 30.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    assert_eq!(
        arr(t.apply_point(pt(1.0, 2.0, 3.0)).unwrap()),
        [8.0, 21.0, 33.0]
    );
}

#[test]
fn apply_vector_is_rotation_only() {
    // oracle C1: the same turn without the translation: (1,2,3) -> (-2,1,3).
    let t = xf([10.0, 20.0, 30.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    assert_eq!(
        varr(t.apply_vector(vec3(1.0, 2.0, 3.0)).unwrap()),
        [-2.0, 1.0, 3.0]
    );
}

#[test]
fn apply_point_is_bitwise_the_plain_arithmetic() {
    // The spec fixes the expression order, so the test's own arithmetic over
    // the accessors must match to the last bit, on a non-exact rotation.
    let t = xf([10.0, 20.0, 30.0], [1.0, 2.0, 3.0], [-3.0, 1.0, 0.5]);
    let mut rng = Lcg(7);
    for _ in 0..200 {
        let p = rng.triple(1e3);
        let got = arr(t.apply_point(pt(p[0], p[1], p[2])).unwrap());
        assert_eq!(got, plain(t.frame(), p));
    }
}

// ------------------------------------------- rational rotations (oracle)

#[test]
fn rotation_by_thirds_maps_multiples_of_three_to_integers() {
    // oracle Q1: o=(10,20,30), z=(1,2,2), x_hint=(2,1,-2): axes X=(2,1,-2)/3,
    // Y=(-2,2,-1)/3, Z=(1,2,2)/3. (3,6,9) -> o + (1,11,2) = (11,31,32).
    // M = |o| + 3 + 6 + 9 = 37.4 + 18 (m_point); bound 32 EPS M.
    let o = [10.0, 20.0, 30.0];
    let t = xf(o, [1.0, 2.0, 2.0], [2.0, 1.0, -2.0]);
    let got = arr(t.apply_point(pt(3.0, 6.0, 9.0)).unwrap());
    assert_within(
        got,
        [11.0, 31.0, 32.0],
        32.0,
        m_point(o, [3.0, 6.0, 9.0]),
        "Q1(3,6,9)",
    );
    // The vector alone: (1,11,2), no translation. M = 3 + 6 + 9 = 18.
    let v = varr(t.apply_vector(vec3(3.0, 6.0, 9.0)).unwrap());
    assert_within(
        v,
        [1.0, 11.0, 2.0],
        32.0,
        m_vector([3.0, 6.0, 9.0]),
        "Q1 vector (3,6,9)",
    );
}

#[test]
fn rotation_by_thirds_maps_a_unit_step_to_exact_thirds() {
    // oracle Q1: (1,0,0) -> (32/3, 61/3, 88/3).
    let o = [10.0, 20.0, 30.0];
    let t = xf(o, [1.0, 2.0, 2.0], [2.0, 1.0, -2.0]);
    let got = arr(t.apply_point(pt(1.0, 0.0, 0.0)).unwrap());
    assert_within(
        got,
        [32.0 / 3.0, 61.0 / 3.0, 88.0 / 3.0],
        32.0,
        m_point(o, [1.0, 0.0, 0.0]),
        "Q1(1,0,0)",
    );
    // oracle Q1: (1,-2,0.5) -> (73/6, 58/3, 91/3).
    let got = arr(t.apply_point(pt(1.0, -2.0, 0.5)).unwrap());
    assert_within(
        got,
        [73.0 / 6.0, 58.0 / 3.0, 91.0 / 3.0],
        32.0,
        m_point(o, [1.0, -2.0, 0.5]),
        "Q1(1,-2,.5)",
    );
}

#[test]
fn rotation_by_sevenths_maps_multiples_of_seven_to_integers() {
    // oracle Q2: o=(-5,7,1), z=(2,3,6), x_hint=(3,-6,2): (7,14,21) -> (16,14,15).
    // M = |o| + 7 + 14 + 21 = 8.66 + 42 = 50.66 (the old literal 50 was
    // below the spec's M).
    let o = [-5.0, 7.0, 1.0];
    let t = xf(o, [2.0, 3.0, 6.0], [3.0, -6.0, 2.0]);
    let got = arr(t.apply_point(pt(7.0, 14.0, 21.0)).unwrap());
    assert_within(
        got,
        [16.0, 14.0, 15.0],
        32.0,
        m_point(o, [7.0, 14.0, 21.0]),
        "Q2(7,14,21)",
    );
}

#[test]
fn apply_frame_moves_origin_and_rotates_axes() {
    // oracle Q1.apply_frame(f), f = standard axes at (1,2,3): origin
    // (31/3, 71/3, 92/3); axes are Q1's own columns.
    let o = [10.0, 20.0, 30.0];
    let t = xf(o, [1.0, 2.0, 2.0], [2.0, 1.0, -2.0]);
    let f = frame([1.0, 2.0, 3.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let g = t.apply_frame(&f).unwrap();
    assert_within(
        arr(g.origin()),
        [31.0 / 3.0, 71.0 / 3.0, 92.0 / 3.0],
        32.0,
        m_point(o, [1.0, 2.0, 3.0]),
        "origin",
    );
    let want_x = [2.0 / 3.0, 1.0 / 3.0, -2.0 / 3.0];
    let want_y = [-2.0 / 3.0, 2.0 / 3.0, -1.0 / 3.0];
    let want_z = [1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0];
    assert_within(varr(g.x_axis()), want_x, AXIS_K, 1.0, "x axis");
    assert_within(varr(g.y_axis()), want_y, AXIS_K, 1.0, "y axis");
    assert_within(varr(g.z_axis()), want_z, AXIS_K, 1.0, "z axis");
    assert_orthonormal(&g, "apply_frame result");
}

#[test]
fn compose_applies_the_argument_first() {
    // oracle: Q1 = (o=(10,20,30), z=(1,2,2), x=(2,1,-2));
    // Q2 = (o=(-5,7,1), z=(2,3,6), x=(3,-6,2)). Q1(Q2(7,14,21)) = (49/3, 134/3, 74/3)
    // and Q1.compose(&Q2) at the same point gives the same.
    // Spec "compose vs sequential": M = |o_a| + |o_b| + |p| terms
    // = 37.4 + 8.66 + 42 = 88.1 (the old literal 80 was below it).
    let (o1, o2) = ([10.0, 20.0, 30.0], [-5.0, 7.0, 1.0]);
    let q1 = xf(o1, [1.0, 2.0, 2.0], [2.0, 1.0, -2.0]);
    let q2 = xf(o2, [2.0, 3.0, 6.0], [3.0, -6.0, 2.0]);
    let c = q1.compose(&q2).unwrap();
    let got = arr(c.apply_point(pt(7.0, 14.0, 21.0)).unwrap());
    let m = mag(o1) + m_point(o2, [7.0, 14.0, 21.0]);
    assert_within(
        got,
        [49.0 / 3.0, 134.0 / 3.0, 74.0 / 3.0],
        32.0,
        m,
        "Q1 after Q2",
    );
}

#[test]
fn compose_matches_the_oracle_frame() {
    // oracle Q1.compose(Q2): origin (7/3, 71/3, 95/3); x = (20,-5,4)/21,
    // y = (5,4,-20)/21, z = (4,20,5)/21.
    // Origin = Q1 applied to Q2's origin: M = m_point(o1, o2) = 37.4 + 13.
    let (o1, o2) = ([10.0, 20.0, 30.0], [-5.0, 7.0, 1.0]);
    let q1 = xf(o1, [1.0, 2.0, 2.0], [2.0, 1.0, -2.0]);
    let q2 = xf(o2, [2.0, 3.0, 6.0], [3.0, -6.0, 2.0]);
    let f = *q1.compose(&q2).unwrap().frame();
    assert_within(
        arr(f.origin()),
        [7.0 / 3.0, 71.0 / 3.0, 95.0 / 3.0],
        32.0,
        m_point(o1, o2),
        "origin",
    );
    assert_within(
        varr(f.x_axis()),
        [20.0 / 21.0, -5.0 / 21.0, 4.0 / 21.0],
        AXIS_K,
        1.0,
        "x",
    );
    assert_within(
        varr(f.y_axis()),
        [5.0 / 21.0, 4.0 / 21.0, -20.0 / 21.0],
        AXIS_K,
        1.0,
        "y",
    );
    assert_within(
        varr(f.z_axis()),
        [4.0 / 21.0, 20.0 / 21.0, 5.0 / 21.0],
        AXIS_K,
        1.0,
        "z",
    );
    assert_orthonormal(&f, "compose result");
}

#[test]
fn compose_is_not_commutative() {
    // oracle: Q2.compose(Q1) has origin (25,17,21), not (7/3,71/3,95/3), and
    // axes x = (8,-16,-11)/21, y = (4,13,-16)/21, z = (19,4,8)/21.
    let (o1, o2) = ([10.0, 20.0, 30.0], [-5.0, 7.0, 1.0]);
    let q1 = xf(o1, [1.0, 2.0, 2.0], [2.0, 1.0, -2.0]);
    let q2 = xf(o2, [2.0, 3.0, 6.0], [3.0, -6.0, 2.0]);
    let other = *q2.compose(&q1).unwrap().frame();
    assert_within(
        arr(other.origin()),
        [25.0, 17.0, 21.0],
        32.0,
        m_point(o2, o1),
        "other order",
    );
    assert_within(
        varr(other.x_axis()),
        [8.0 / 21.0, -16.0 / 21.0, -11.0 / 21.0],
        AXIS_K,
        1.0,
        "other x",
    );
    assert_within(
        varr(other.y_axis()),
        [4.0 / 21.0, 13.0 / 21.0, -16.0 / 21.0],
        AXIS_K,
        1.0,
        "other y",
    );
    assert_within(
        varr(other.z_axis()),
        [19.0 / 21.0, 4.0 / 21.0, 8.0 / 21.0],
        AXIS_K,
        1.0,
        "other z",
    );
    assert_orthonormal(&other, "Q2 after Q1");
    assert!(
        dist(
            arr(other.origin()),
            arr(q1.compose(&q2).unwrap().frame().origin())
        ) > 1.0
    );
}

#[test]
fn inverse_matches_the_oracle_frame() {
    // oracle Q1.inverse(): origin (20/3, 10/3, -110/3); axes are the rows of
    // [X Y Z]: x = (2,-2,1)/3, y = (1,2,2)/3, z = (-2,-1,2)/3.
    // The inverse's origin is -(o.X, o.Y, o.Z): each dot's terms sum to at
    // most |o_x| + |o_y| + |o_z|, so M = that sum.
    let o1 = [10.0, 20.0, 30.0];
    let q1 = xf(o1, [1.0, 2.0, 2.0], [2.0, 1.0, -2.0]);
    let f = *q1.inverse().unwrap().frame();
    assert_within(
        arr(f.origin()),
        [20.0 / 3.0, 10.0 / 3.0, -110.0 / 3.0],
        32.0,
        m_vector(o1),
        "origin",
    );
    assert_within(
        varr(f.x_axis()),
        [2.0 / 3.0, -2.0 / 3.0, 1.0 / 3.0],
        AXIS_K,
        1.0,
        "x",
    );
    assert_within(
        varr(f.y_axis()),
        [1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0],
        AXIS_K,
        1.0,
        "y",
    );
    assert_within(
        varr(f.z_axis()),
        [-2.0 / 3.0, -1.0 / 3.0, 2.0 / 3.0],
        AXIS_K,
        1.0,
        "z",
    );
    // oracle Q2.inverse(): origin (55/7, 19/7, -17/7).
    let o2 = [-5.0, 7.0, 1.0];
    let q2 = xf(o2, [2.0, 3.0, 6.0], [3.0, -6.0, 2.0]);
    let f = *q2.inverse().unwrap().frame();
    assert_within(
        arr(f.origin()),
        [55.0 / 7.0, 19.0 / 7.0, -17.0 / 7.0],
        32.0,
        m_vector(o2),
        "Q2 origin",
    );
}

// ------------------------------------------------------- the cube group

#[test]
fn cube_rotations_have_exact_axes_and_apply_exactly() {
    // Integer points and translations below 2^53 stay exact: the plain
    // arithmetic over the accessors is bitwise the result, and is an integer.
    for t in cube([3.0, -5.0, 7.0]) {
        for p in [[1.0, 2.0, 3.0], [-4.0, 0.0, 9.0], [0.0, 0.0, 0.0]] {
            let got = arr(t.apply_point(pt(p[0], p[1], p[2])).unwrap());
            assert_eq!(got, plain(t.frame(), p));
            assert!(
                got.iter().all(|c| c.fract() == 0.0),
                "{got:?} is not integer"
            );
        }
        for a in [
            varr(t.frame().x_axis()),
            varr(t.frame().y_axis()),
            varr(t.frame().z_axis()),
        ] {
            assert!(
                a.iter().all(|c| *c == 0.0 || c.abs() == 1.0),
                "{a:?} not exact"
            );
        }
    }
}

#[test]
fn cube_rotations_are_closed_under_compose() {
    // Every product of two of the 24 is one of the 24, bit for bit (zero
    // translation, so the origin is exactly zero too).
    let all = cube([0.0; 3]);
    for a in &all {
        for b in &all {
            let c = a.compose(b).unwrap();
            assert!(all.contains(&c), "product left the group: {c:?}");
        }
    }
}

#[test]
fn cube_compose_is_exactly_sequential_apply() {
    let all = cube([2.0, -3.0, 5.0]);
    let p = pt(1.0, -2.0, 4.0);
    for a in &all {
        for b in &all {
            let seq = a.apply_point(b.apply_point(p).unwrap()).unwrap();
            assert_eq!(a.compose(b).unwrap().apply_point(p).unwrap(), seq);
        }
    }
}

#[test]
fn cube_inverse_is_exact_and_undoes_the_move() {
    for t in cube([3.0, -5.0, 7.0]) {
        let inv = t.inverse().unwrap();
        assert_eq!(t.compose(&inv).unwrap(), RigidTransform::IDENTITY);
        assert_eq!(inv.compose(&t).unwrap(), RigidTransform::IDENTITY);
        assert_eq!(inv.inverse().unwrap(), t);
        let p = pt(1.0, 2.0, 3.0);
        assert_eq!(inv.apply_point(t.apply_point(p).unwrap()).unwrap(), p);
        assert_eq!(t.apply_point(inv.apply_point(p).unwrap()).unwrap(), p);
    }
}

#[test]
fn identity_is_the_unit_of_compose() {
    for t in cube([3.0, -5.0, 7.0]) {
        assert_eq!(RigidTransform::IDENTITY.compose(&t).unwrap(), t);
        assert_eq!(t.compose(&RigidTransform::IDENTITY).unwrap(), t);
    }
    assert_eq!(
        RigidTransform::IDENTITY.inverse().unwrap(),
        RigidTransform::IDENTITY
    );
}

// ------------------------------------------------------- random sweeps

#[test]
fn sweep_inverse_round_trips_within_bound() {
    // Bound 32 EPS (|o| + |p|), `<=`, both orders.
    let mut rng = Lcg(11);
    for _ in 0..500 {
        let t = rng.transform(1e3);
        let (p, o) = (rng.triple(1e3), arr(t.frame().origin()));
        let inv = t.inverse().unwrap();
        let m = mag(o) + mag(p);
        let a = arr(inv
            .apply_point(t.apply_point(pt(p[0], p[1], p[2])).unwrap())
            .unwrap());
        assert_within(a, p, 32.0, m, "t^-1(t(p))");
        let b = arr(t
            .apply_point(inv.apply_point(pt(p[0], p[1], p[2])).unwrap())
            .unwrap());
        assert_within(b, p, 32.0, m + mag(arr(inv.frame().origin())), "t(t^-1(p))");
        let back = inv.inverse().unwrap();
        assert_within(
            arr(back.apply_point(pt(p[0], p[1], p[2])).unwrap()),
            arr(t.apply_point(pt(p[0], p[1], p[2])).unwrap()),
            32.0,
            m,
            "(t^-1)^-1",
        );
    }
}

#[test]
fn sweep_compose_agrees_with_sequential_apply() {
    let mut rng = Lcg(13);
    for _ in 0..500 {
        let (a, b) = (rng.transform(1e3), rng.transform(1e3));
        let p = rng.triple(1e3);
        let m = mag(arr(a.frame().origin())) + mag(arr(b.frame().origin())) + mag(p);
        let seq = a
            .apply_point(b.apply_point(pt(p[0], p[1], p[2])).unwrap())
            .unwrap();
        let one = a
            .compose(&b)
            .unwrap()
            .apply_point(pt(p[0], p[1], p[2]))
            .unwrap();
        assert_within(arr(one), arr(seq), 32.0, m, "compose vs sequential");
    }
}

#[test]
fn sweep_compose_is_associative_on_points() {
    let mut rng = Lcg(17);
    for _ in 0..300 {
        let (a, b, c) = (rng.transform(1e3), rng.transform(1e3), rng.transform(1e3));
        let p = rng.triple(1e3);
        let m = [a, b, c]
            .iter()
            .map(|t| mag(arr(t.frame().origin())))
            .sum::<f64>()
            + mag(p);
        let left = a.compose(&b).unwrap().compose(&c).unwrap();
        let right = a.compose(&b.compose(&c).unwrap()).unwrap();
        let q = pt(p[0], p[1], p[2]);
        // 64 EPS M: two computed images of one point, each within the spec's
        // compose bound 32 EPS M of the exact image (spec section 3,
        // "agreement of two computed values"). Simulated worst: 1.5 EPS M.
        assert_within(
            arr(left.apply_point(q).unwrap()),
            arr(right.apply_point(q).unwrap()),
            64.0,
            m,
            "assoc",
        );
    }
}

#[test]
fn sweep_distances_are_preserved() {
    let mut rng = Lcg(19);
    for _ in 0..500 {
        let t = rng.transform(1e3);
        let (p, q) = (rng.triple(1e3), rng.triple(1e3));
        let tp = arr(t.apply_point(pt(p[0], p[1], p[2])).unwrap());
        let tq = arr(t.apply_point(pt(q[0], q[1], q[2])).unwrap());
        let m = mag(p) + mag(q) + mag(arr(t.frame().origin()));
        let err = (dist(tp, tq) - dist(p, q)).abs();
        assert!(
            err <= 32.0 * EPS * m,
            "isometry error {err:e} > {:e}",
            32.0 * EPS * m
        );
    }
}

#[test]
fn sweep_vectors_keep_their_length() {
    let mut rng = Lcg(23);
    for _ in 0..500 {
        let t = rng.transform(1e3);
        let v = rng.triple(1e3);
        let w = varr(t.apply_vector(vec3(v[0], v[1], v[2])).unwrap());
        // Spec section 3 "length of a rotated vector": 16 EPS |v| (axes unit
        // and orthogonal within 4 EPS give 8 EPS, the three-term sum about
        // 5 EPS, the test's own two lengths about 3 EPS). Simulated worst:
        // 2 EPS |v|.
        assert!((mag(w) - mag(v)).abs() <= 16.0 * EPS * mag(v));
    }
}

// ----------------------------------------------- orthonormality and drift

#[test]
fn every_reachable_frame_is_orthonormal_and_right_handed() {
    let mut rng = Lcg(29);
    for _ in 0..300 {
        let (a, b) = (rng.transform(1e3), rng.transform(1e3));
        assert_orthonormal(a.frame(), "new");
        assert_orthonormal(a.compose(&b).unwrap().frame(), "compose");
        assert_orthonormal(a.inverse().unwrap().frame(), "inverse");
        assert_orthonormal(&a.apply_frame(b.frame()).unwrap(), "apply_frame");
    }
}

#[test]
fn ten_thousand_compositions_do_not_drift_the_axes() {
    // Spec section 3: orthonormality `<= 4 EPS` at every step of a long chain.
    // Position error after the chain is NOT bounded here (enhancements entry).
    let mut rng = Lcg(31);
    let mut acc = RigidTransform::IDENTITY;
    for step in 0..10_000 {
        let t = rng.transform(1.0);
        acc = t.compose(&acc).unwrap();
        assert_orthonormal(acc.frame(), &format!("step {step}"));
    }
}

#[test]
fn no_mirror_can_be_built() {
    // Frame::new takes a z and an x hint; whatever they are, the product
    // x cross y points along z, so (x cross y).z > 0 for every transform.
    let mut rng = Lcg(37);
    for _ in 0..1000 {
        let t = rng.transform(10.0);
        let f = t.frame();
        let (x, y, z) = (varr(f.x_axis()), varr(f.y_axis()), varr(f.z_axis()));
        let c = [
            x[1] * y[2] - x[2] * y[1],
            x[2] * y[0] - x[0] * y[2],
            x[0] * y[1] - x[1] * y[0],
        ];
        assert!(c[0] * z[0] + c[1] * z[1] + c[2] * z[2] > 0.0);
    }
}

// ----------------------------------------------------------- dynamic range

#[test]
fn moves_keep_micron_precision_across_a_kilometre() {
    // design.md "Dynamic range": 1e-5 mm resolved in a ~1e6 mm box. Every
    // error must be <= 1e-7 mm (1% of the default linear tolerance) and
    // within 32 EPS M. Translations and shape positions from 0 to 1e6 mm,
    // both ways round (near shape moved far, far shape moved back).
    let sizes = [0.0, 1e-5, 1.0, 1e3, 1e6];
    let t_rot = ([1.0, 2.0, 3.0], [-3.0, 1.0, 0.5]);
    for &shift in &sizes {
        for &at in &sizes {
            let t = xf([shift, -shift, shift], t_rot.0, t_rot.1);
            let p = [at, -at, at / 2.0 + 1e-5];
            let moved = arr(t.apply_point(pt(p[0], p[1], p[2])).unwrap());
            let m = mag(arr(t.frame().origin())) + mag(p);
            assert_within(moved, plain(t.frame(), p), 32.0, m, "vs plain arithmetic");
            let back = arr(t
                .inverse()
                .unwrap()
                .apply_point(pt(moved[0], moved[1], moved[2]))
                .unwrap());
            assert!(
                dist(back, p) <= 1e-7,
                "round trip {:e} mm at shift {shift}, at {at}",
                dist(back, p)
            );
            assert_within(
                back,
                p,
                32.0,
                m + mag(arr(t.inverse().unwrap().frame().origin())),
                "round trip bound",
            );
        }
    }
}

#[test]
fn a_move_by_1e_minus_5_is_seen_at_1e6() {
    // Translation by exactly the linear tolerance, at a point 1e6 mm out:
    // the image differs from the original by 1e-5 to within 1e-7.
    let t = xf([1e-5, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let moved = t.apply_point(pt(1e6, 0.0, 0.0)).unwrap();
    assert!((moved.x - 1e6 - 1e-5).abs() <= 1e-7);
}

// ------------------------------------------------ more exact cube checks

#[test]
fn cube_compose_is_associative_exactly() {
    // Closed and exact (zero translation), so (a b) c == a (b c) frame for frame.
    let all = cube([0.0; 3]);
    for a in &all {
        for b in &all {
            for c in &all {
                let left = a.compose(b).unwrap().compose(c).unwrap();
                let right = a.compose(&b.compose(c).unwrap()).unwrap();
                assert_eq!(left, right);
            }
        }
    }
}

#[test]
fn cube_apply_frame_is_exact_and_matches_compose() {
    // apply_frame of an axis-aligned frame by a cube rotation with an integer
    // translation: origin is exact integer arithmetic, axes are exact signed
    // unit vectors, and compose is apply_frame of the argument's frame.
    let f = frame([1.0, 2.0, 3.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    for t in cube([3.0, -5.0, 7.0]) {
        let g = t.apply_frame(&f).unwrap();
        assert_eq!(arr(g.origin()), plain(t.frame(), [1.0, 2.0, 3.0]));
        for a in [varr(g.x_axis()), varr(g.y_axis()), varr(g.z_axis())] {
            assert!(
                a.iter().all(|c| *c == 0.0 || c.abs() == 1.0),
                "{a:?} not exact"
            );
        }
        assert_eq!(
            t.compose(&RigidTransform::new(f)).unwrap(),
            RigidTransform::new(g)
        );
    }
}

#[test]
fn cube_quarter_turn_matches_the_plans_example() {
    // The plan's quarter turn: x = (0,1,0), z = (0,0,1) takes (1,2,3) to
    // (-2,1,3), plus the translation.
    let t = xf([100.0, 200.0, 300.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    assert_eq!(
        arr(t.apply_point(pt(1.0, 2.0, 3.0)).unwrap()),
        [98.0, 201.0, 303.0]
    );
    assert_eq!(
        arr(t
            .inverse()
            .unwrap()
            .apply_point(pt(98.0, 201.0, 303.0))
            .unwrap()),
        [1.0, 2.0, 3.0]
    );
}

#[test]
fn general_rotation_matches_plain_arithmetic_within_bound() {
    // The fixed tilted frame of the spec: z = (1,2,3), x_hint = (-3,1,0.5).
    // Not claimed bitwise at all in the sweep below: only `apply_point`
    // against the same expression order is (test above); here the plain
    // arithmetic is the oracle for compose and inverse images.
    let t = xf([4.0, -5.0, 6.0], [1.0, 2.0, 3.0], [-3.0, 1.0, 0.5]);
    let u = xf([-7.0, 8.0, 9.0], [2.0, -1.0, 1.0], [1.0, 1.0, -1.0]);
    let mut rng = Lcg(41);
    for _ in 0..200 {
        let p = rng.triple(100.0);
        let seq = plain(t.frame(), plain(u.frame(), p));
        let one = arr(t
            .compose(&u)
            .unwrap()
            .apply_point(pt(p[0], p[1], p[2]))
            .unwrap());
        let m = mag(arr(t.frame().origin())) + mag(arr(u.frame().origin())) + mag(p);
        assert_within(one, seq, 32.0, m, "compose vs plain");
    }
}
