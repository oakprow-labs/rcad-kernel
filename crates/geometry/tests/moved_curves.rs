//! Behavioural tests for `Curve::moved` on `Line`, `Circle` and `Ellipse`
//! (G1, part 2).
//! Written before the implementation: it does not compile until the API lands.
//!
//! Target path: crates/geometry/tests/moved_curves.rs. The method name
//! `moved` and its return type `Result<Arc<dyn Curve + Send + Sync>,
//! GeometryError>` are provisional (spec owner question 1).
//!
//! Exact oracle values: `oracle/shapes.py` (Fractions; the moving transform
//! is Q1 = frame at (10,20,30), z=(1,2,2), x_hint=(2,1,-2), whose axes are
//! thirds). `n / 3.0` below is one correctly rounded division, the same f64
//! as the oracle's `float(Fraction)`. Bounds are spec section 3, with `<=`.

use numeric::Tolerance;
use rcad_geometry::{
    Circle, Curve, Ellipse, Frame, GeometryError, Line, ParameterRange, Point3, RigidTransform,
    Vector3,
};
use std::sync::Arc;

const EPS: f64 = f64::EPSILON;
type Shared = Arc<dyn Curve + Send + Sync>;

fn tol() -> Tolerance {
    Tolerance::default()
}
fn pt(a: [f64; 3]) -> Point3 {
    Point3::new(a[0], a[1], a[2])
}
fn vec3(a: [f64; 3]) -> Vector3 {
    Vector3::new(a[0], a[1], a[2])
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
fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(pt(o), vec3(z), vec3(x), tol()).unwrap()
}
fn xf(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> RigidTransform {
    RigidTransform::new(frame(o, z, x))
}
fn range(a: f64, b: f64) -> ParameterRange {
    ParameterRange::new(a, b).unwrap()
}
/// Q1 of the oracle.
fn q1() -> RigidTransform {
    xf([10.0, 20.0, 30.0], [1.0, 2.0, 2.0], [2.0, 1.0, -2.0])
}
/// `|got - want| <= k * EPS * m`, `<=`. Where a Q1 oracle case passes a
/// literal `60.0` (or `60.0 + u`, `60.0 + s`), it is spec section 3's M
/// rounded up: |Q1 origin| = |(10,20,30)| = 37.42 plus the case's own terms,
/// at most 22.6 in this file (shape origin terms 6, radius or |u|+|v| up to
/// 9, largest control point up to 18 summed by components). Each site's sum
/// is in the comment above it or in CARD.md; anything else is computed.
fn assert_within(got: [f64; 3], want: [f64; 3], k: f64, m: f64, what: &str) {
    let d = dist(got, want);
    assert!(
        d <= k * EPS * m,
        "{what}: error {d:e} > {:e} (got {got:?}, want {want:?})",
        k * EPS * m
    );
}
fn assert_send_sync<T: Send + Sync + ?Sized>(_: &Arc<T>) {}

/// Spec section 3 `M_k` for a derivative of order `k >= 1`: an upper bound
/// on the sum of the magnitudes of its terms, which a rotation does not
/// change and a translation does not enter (the frame's axes carry no
/// translation). Line: `C' = d`, so 1, and 0 above order 1. Circle:
/// `r (c_k X + s_k Y)` with `|c_k| + |s_k| <= 2`, so `2 r`. Ellipse:
/// `a c_k X + b s_k Y`, so `a + b`. Never `|derivative|`, which can cancel.
fn derivative_terms(c: &Shared, k: usize) -> f64 {
    let any = c.as_any();
    if any.is::<Line>() {
        if k == 1 { 1.0 } else { 0.0 }
    } else if let Some(circle) = any.downcast_ref::<Circle>() {
        2.0 * circle.radius()
    } else if let Some(e) = any.downcast_ref::<Ellipse>() {
        e.x_radius() + e.y_radius()
    } else {
        panic!("derivative_terms: add the shape's term bound here")
    }
}

fn line_at(o: [f64; 3], d: [f64; 3], len: f64) -> Line {
    Line::new(pt(o), vec3(d), range(0.0, len), tol()).unwrap()
}
fn std_frame(o: [f64; 3]) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// Every curve shape under test with a size `M` (|origin| + extent).
fn shapes() -> Vec<(&'static str, Shared, f64)> {
    let f = std_frame([1.0, 2.0, 3.0]);
    let tilted = frame([1.0, -2.0, 3.0], [1.0, 2.0, 3.0], [-3.0, 1.0, 0.5]);
    vec![
        (
            "line",
            Arc::new(line_at([1.0, 2.0, 3.0], [0.0, 0.0, 1.0], 10.0)),
            20.0,
        ),
        (
            "line diagonal",
            Arc::new(line_at([1.0, 2.0, 3.0], [1.0, 2.0, 2.0], 10.0)),
            20.0,
        ),
        (
            "circle",
            Arc::new(Circle::new(f, 6.0, ParameterRange::FULL_TURN, tol()).unwrap()),
            12.0,
        ),
        (
            "circle arc",
            Arc::new(Circle::new(tilted, 6.0, range(0.5, 2.5), tol()).unwrap()),
            12.0,
        ),
        (
            "ellipse",
            Arc::new(Ellipse::new(f, 6.0, 3.0, ParameterRange::FULL_TURN, tol()).unwrap()),
            12.0,
        ),
        (
            "ellipse arc",
            Arc::new(Ellipse::new(tilted, 6.0, 3.0, range(0.25, 4.0), tol()).unwrap()),
            12.0,
        ),
    ]
}

// ------------------------------------------------------------------- Line

#[test]
fn line_moved_matches_oracle() {
    // oracle/shapes.py, Line: origin (1,2,3), direction (0,0,1), moved by Q1:
    // C(0) = (31/3, 71/3, 92/3), C(3) = (34/3, 77/3, 98/3),
    // C(10) = (41/3, 91/3, 112/3); direction = Z = (1,2,2)/3.
    let m = line_at([1.0, 2.0, 3.0], [0.0, 0.0, 1.0], 10.0)
        .moved(&q1())
        .unwrap();
    assert_send_sync(&m);
    let line = m
        .as_any()
        .downcast_ref::<Line>()
        .expect("a Line moves to a Line");
    assert_within(
        arr(line.origin()),
        [31.0 / 3.0, 71.0 / 3.0, 92.0 / 3.0],
        32.0,
        60.0,
        "origin",
    );
    assert_within(
        varr(line.direction()),
        [1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0],
        8.0,
        1.0,
        "direction",
    );
    for (u, want) in [
        (0.0, [31.0 / 3.0, 71.0 / 3.0, 92.0 / 3.0]),
        (3.0, [34.0 / 3.0, 77.0 / 3.0, 98.0 / 3.0]),
        (10.0, [41.0 / 3.0, 91.0 / 3.0, 112.0 / 3.0]),
    ] {
        assert_within(arr(m.evaluate(u).unwrap()), want, 32.0, 60.0 + u, "C(u)");
    }
}

#[test]
fn line_direction_stays_unit_length() {
    for t in [q1(), xf([0.0; 3], [1.0, 2.0, 3.0], [-3.0, 1.0, 0.5])] {
        let m = line_at([1.0, 2.0, 3.0], [1.0, 2.0, 2.0], 10.0)
            .moved(&t)
            .unwrap();
        let d = varr(m.as_any().downcast_ref::<Line>().unwrap().direction());
        assert!(
            (mag(d) - 1.0).abs() <= 4.0 * EPS,
            "|direction| - 1 = {:e}",
            mag(d) - 1.0
        );
    }
}

#[test]
fn line_integer_translation_keeps_stored_data_exact() {
    // Spec section 5: under a cube rotation plus an integer translation the
    // stored origin and direction are exact integers.
    // Turn x=(0,1,0), z=(0,0,1): X=(0,1,0), Y=(-1,0,0), Z=(0,0,1); origin
    // (1,2,3) -> (10,20,30) + 1X + 2Y + 3Z = (8,21,33); direction (1,0,0)->(0,1,0).
    let t = xf([10.0, 20.0, 30.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    let m = line_at([1.0, 2.0, 3.0], [1.0, 0.0, 0.0], 5.0)
        .moved(&t)
        .unwrap();
    let l = m.as_any().downcast_ref::<Line>().unwrap();
    assert_eq!(arr(l.origin()), [8.0, 21.0, 33.0]);
    assert_eq!(varr(l.direction()), [0.0, 1.0, 0.0]);
    assert_eq!(arr(m.evaluate(2.0).unwrap()), [8.0, 23.0, 33.0]);
}

// ----------------------------------------------------------------- Circle

#[test]
fn circle_moved_matches_oracle() {
    // oracle Circle: frame at (1,2,3) std axes, r=6; Q1 moves C(0)=(7,2,3) to
    // (43/3, 77/3, 80/3), C'(0) = 6 Y -> (-4, 4, -2), centre to
    // (31/3, 71/3, 92/3); the moved frame's axes are Q1's columns.
    let f = std_frame([1.0, 2.0, 3.0]);
    let m = Circle::new(f, 6.0, ParameterRange::FULL_TURN, tol())
        .unwrap()
        .moved(&q1())
        .unwrap();
    let c = m
        .as_any()
        .downcast_ref::<Circle>()
        .expect("a Circle moves to a Circle");
    assert_within(
        arr(c.frame().origin()),
        [31.0 / 3.0, 71.0 / 3.0, 92.0 / 3.0],
        32.0,
        60.0,
        "centre",
    );
    assert_within(
        varr(c.frame().x_axis()),
        [2.0 / 3.0, 1.0 / 3.0, -2.0 / 3.0],
        8.0,
        1.0,
        "x",
    );
    assert_within(
        varr(c.frame().y_axis()),
        [-2.0 / 3.0, 2.0 / 3.0, -1.0 / 3.0],
        8.0,
        1.0,
        "y",
    );
    assert_within(
        varr(c.frame().z_axis()),
        [1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0],
        8.0,
        1.0,
        "z",
    );
    assert_within(
        arr(m.evaluate(0.0).unwrap()),
        [43.0 / 3.0, 77.0 / 3.0, 80.0 / 3.0],
        32.0,
        60.0,
        "C(0)",
    );
    let d = m.derivatives(0.0, 1).unwrap().get(1).unwrap();
    assert_within(varr(d), [-4.0, 4.0, -2.0], 32.0, 6.0, "C'(0)");
}

#[test]
fn circle_radius_and_domain_are_unchanged_bitwise() {
    let f = frame([1.0, -2.0, 3.0], [1.0, 2.0, 3.0], [-3.0, 1.0, 0.5]);
    let orig = Circle::new(f, 6.5, range(0.5, 2.5), tol()).unwrap();
    let m = orig.moved(&q1()).unwrap();
    let c = m.as_any().downcast_ref::<Circle>().unwrap();
    assert_eq!(c.radius(), 6.5);
    assert_eq!(m.domain(), orig.domain());
    assert_eq!(m.breaks(), orig.breaks());
    // Out of domain fails the same way at the same parameter.
    assert!(orig.evaluate(2.6).is_err());
    assert_eq!(m.evaluate(2.6).err(), orig.evaluate(2.6).err());
}

// ---------------------------------------------------------------- Ellipse

#[test]
fn ellipse_moved_matches_oracle() {
    // oracle Ellipse: x_radius 6, y_radius 3, frame at (1,2,3), moved by Q1:
    // E(0) = (43/3, 77/3, 80/3); E'(0) = 3 Y -> (-2, 2, -1);
    // E''(0) = -6 X -> (-4, -2, 4).
    let f = std_frame([1.0, 2.0, 3.0]);
    let e = Ellipse::new(f, 6.0, 3.0, ParameterRange::FULL_TURN, tol()).unwrap();
    let m = e.moved(&q1()).unwrap();
    let g = m
        .as_any()
        .downcast_ref::<Ellipse>()
        .expect("an Ellipse moves to an Ellipse");
    assert_eq!((g.x_radius(), g.y_radius()), (6.0, 3.0));
    assert_within(
        arr(m.evaluate(0.0).unwrap()),
        [43.0 / 3.0, 77.0 / 3.0, 80.0 / 3.0],
        32.0,
        60.0,
        "E(0)",
    );
    let d = m.derivatives(0.0, 2).unwrap();
    assert_within(
        varr(d.get(1).unwrap()),
        [-2.0, 2.0, -1.0],
        32.0,
        6.0,
        "E'(0)",
    );
    assert_within(
        varr(d.get(2).unwrap()),
        [-4.0, -2.0, 4.0],
        32.0,
        6.0,
        "E''(0)",
    );
}

#[test]
fn ellipse_x_radius_stays_along_the_moved_x_axis() {
    // The point at u=0 is centre + x_radius * x_axis of the MOVED frame.
    let f = frame([1.0, -2.0, 3.0], [1.0, 2.0, 3.0], [-3.0, 1.0, 0.5]);
    let e = Ellipse::new(f, 6.0, 3.0, ParameterRange::FULL_TURN, tol()).unwrap();
    let o = [5.0, 6.0, 7.0];
    let m = e.moved(&xf(o, [0.0, 1.0, 1.0], [1.0, 0.0, 0.0])).unwrap();
    let g = m.as_any().downcast_ref::<Ellipse>().unwrap();
    let c = arr(g.frame().origin());
    let x = varr(g.frame().x_axis());
    let want = [c[0] + 6.0 * x[0], c[1] + 6.0 * x[1], c[2] + 6.0 * x[2]];
    // Spec M: |t.origin| + |ellipse origin| + x_radius + y_radius
    // = 10.5 + 3.74 + 9. (Was 16 EPS with a literal 20, below that M.)
    let m_spec = mag(o) + mag([1.0, -2.0, 3.0]) + 6.0 + 3.0;
    assert_within(arr(m.evaluate(0.0).unwrap()), want, 32.0, m_spec, "E(0)");
}

// ------------------------------------------- exactness under cube rotations

fn cube_frames(t: [f64; 3]) -> Vec<RigidTransform> {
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
            if z[0] * x[0] + z[1] * x[1] + z[2] * x[2] == 0.0 {
                out.push(xf(t, z, x));
            }
        }
    }
    assert_eq!(out.len(), 24);
    out
}

/// Shapes whose frame axes or direction are axis-aligned unit vectors. Only
/// these are held to bitwise equivariance under cube rotations (spec section
/// 5, decision G): the rebuild in `apply_frame` and the renormalised line
/// direction return an exact signed unit vector bit for bit, where a tilted
/// frame is merely close.
fn aligned_shapes() -> Vec<(&'static str, Shared)> {
    let f = std_frame([1.0, -2.0, 3.0]);
    let up = frame([1.0, -2.0, 3.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    vec![
        (
            "line z",
            Arc::new(line_at([1.0, 2.0, 3.0], [0.0, 0.0, 1.0], 10.0)),
        ),
        (
            "line -y",
            Arc::new(line_at([1.0, 2.0, 3.0], [0.0, -1.0, 0.0], 7.5)),
        ),
        (
            "circle",
            Arc::new(Circle::new(f, 6.0, ParameterRange::FULL_TURN, tol()).unwrap()),
        ),
        (
            "circle arc",
            Arc::new(Circle::new(up, 6.5, range(0.5, 2.5), tol()).unwrap()),
        ),
        (
            "ellipse",
            Arc::new(Ellipse::new(f, 6.0, 3.0, ParameterRange::FULL_TURN, tol()).unwrap()),
        ),
        (
            "ellipse arc",
            Arc::new(Ellipse::new(up, 6.0, 3.0, range(0.25, 4.0), tol()).unwrap()),
        ),
    ]
}

#[test]
fn pure_cube_rotation_moves_axis_aligned_shapes_bitwise() {
    // Spec section 5: with zero translation, a signed permutation commutes
    // with per-component rounding, so the moved shape evaluates BIT FOR BIT
    // as `t.apply_point(original.evaluate(u))`, at non-exact u too, and its
    // derivatives to order 2 match `apply_vector`. A failure is a finding
    // about evaluation order in the implementation, not a bound to loosen.
    //
    // Only axis-aligned shapes (decision G): `apply_frame` rebuilds the axes
    // and a moved line renormalises, which sum squares in component order.
    for t in cube_frames([0.0; 3]) {
        for (name, c) in aligned_shapes() {
            let m = c.moved(&t).unwrap();
            let d = c.domain();
            for u in [d.start(), d.start() + 0.7 * d.length(), d.end()] {
                let want = t.apply_point(c.evaluate(u).unwrap()).unwrap();
                assert_eq!(m.evaluate(u).unwrap(), want, "{name} at {u}");
                let (od, md) = (c.derivatives(u, 2).unwrap(), m.derivatives(u, 2).unwrap());
                for k in 1..=2 {
                    let want = t.apply_vector(od.get(k).unwrap()).unwrap();
                    assert_eq!(md.get(k).unwrap(), want, "{name} derivative {k} at {u}");
                }
            }
        }
    }
}

#[test]
fn tilted_shapes_under_cube_rotations_are_held_to_the_bound_not_bitwise() {
    // The same 24 rotations on the tilted fixtures: within 32 EPS M only.
    for t in cube_frames([0.0; 3]) {
        for (name, c, size) in shapes() {
            let m = c.moved(&t).unwrap();
            let d = c.domain();
            for u in [d.start(), d.start() + 0.7 * d.length(), d.end()] {
                let want = arr(t.apply_point(c.evaluate(u).unwrap()).unwrap());
                assert_within(
                    arr(m.evaluate(u).unwrap()),
                    want,
                    32.0,
                    size + u.abs(),
                    name,
                );
                let (od, md) = (c.derivatives(u, 2).unwrap(), m.derivatives(u, 2).unwrap());
                for k in 1..=2 {
                    let want = varr(t.apply_vector(od.get(k).unwrap()).unwrap());
                    assert_within(
                        varr(md.get(k).unwrap()),
                        want,
                        32.0,
                        derivative_terms(&c, k),
                        name,
                    );
                }
            }
        }
    }
}

#[test]
fn identity_keeps_axis_aligned_shapes_bitwise_and_tilted_within_bound() {
    for (name, c) in aligned_shapes() {
        let m = c.moved(&RigidTransform::IDENTITY).unwrap();
        let d = c.domain();
        for u in [d.start(), d.start() + 0.7 * d.length(), d.end()] {
            assert_eq!(
                m.evaluate(u).unwrap(),
                c.evaluate(u).unwrap(),
                "{name} at {u}"
            );
        }
    }
    for (name, c, size) in shapes() {
        let m = c.moved(&RigidTransform::IDENTITY).unwrap();
        let d = c.domain();
        for u in [d.start(), d.start() + 0.7 * d.length(), d.end()] {
            assert_within(
                arr(m.evaluate(u).unwrap()),
                arr(c.evaluate(u).unwrap()),
                32.0,
                size + u.abs(),
                name,
            );
        }
    }
}

#[test]
fn moving_there_and_back_returns_the_shape_within_bound() {
    // moved(moved(S, t), t^-1) ~ S, both ways round, 64 EPS M: two computed
    // images, plus the inverse's own origin in M.
    let t = q1();
    let inv = t.inverse().unwrap();
    let mo = mag(arr(t.frame().origin())) + mag(arr(inv.frame().origin()));
    for (name, c, size) in shapes() {
        let back = c.moved(&t).unwrap().moved(&inv).unwrap();
        assert_eq!(back.domain(), c.domain(), "{name}");
        let d = c.domain();
        for i in 0..=4 {
            let u = d.start() + d.length() * (i as f64) / 4.0;
            assert_within(
                arr(back.evaluate(u).unwrap()),
                arr(c.evaluate(u).unwrap()),
                64.0,
                mo + size + u.abs(),
                name,
            );
        }
    }
}

#[test]
fn integer_cube_move_keeps_circle_and_ellipse_frames_exact() {
    let t = xf([10.0, 20.0, 30.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    let f = std_frame([1.0, 2.0, 3.0]);
    let c = Circle::new(f, 6.0, ParameterRange::FULL_TURN, tol())
        .unwrap()
        .moved(&t)
        .unwrap();
    let c = c.as_any().downcast_ref::<Circle>().unwrap();
    assert_eq!(arr(c.frame().origin()), [8.0, 21.0, 33.0]);
    assert_eq!(varr(c.frame().x_axis()), [0.0, 1.0, 0.0]);
    assert_eq!(varr(c.frame().y_axis()), [-1.0, 0.0, 0.0]);
    assert_eq!(varr(c.frame().z_axis()), [0.0, 0.0, 1.0]);
    // u = 0 is exact on a circle: centre + 6 x = (8, 27, 33).
    assert_eq!(arr(c.evaluate(0.0).unwrap()), [8.0, 27.0, 33.0]);
}

// --------------------------------------- general rotations: plain arithmetic

struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((self.0 >> 11) as f64 / (1u64 << 52) as f64) - 1.0
    }
    fn triple(&mut self, s: f64) -> [f64; 3] {
        [self.next() * s, self.next() * s, self.next() * s]
    }
    fn transform(&mut self, s: f64) -> RigidTransform {
        loop {
            let (z, x, o) = (self.triple(1.0), self.triple(1.0), self.triple(s));
            if let Ok(f) = Frame::new(pt(o), vec3(z), vec3(x), tol()) {
                return RigidTransform::new(f);
            }
        }
    }
}

#[test]
fn sweep_moved_points_equal_transformed_points_within_bound() {
    // Bound 32 EPS M, M = |t.origin| + shape size, `<=`.
    let mut rng = Lcg(101);
    for _ in 0..100 {
        let t = rng.transform(1e3);
        let mt = mag(arr(t.frame().origin()));
        for (name, c, size) in shapes() {
            let m = c.moved(&t).unwrap();
            let d = c.domain();
            for i in 0..=8 {
                let u = d.start() + d.length() * (i as f64) / 8.0;
                let want = arr(t.apply_point(c.evaluate(u).unwrap()).unwrap());
                assert_within(
                    arr(m.evaluate(u).unwrap()),
                    want,
                    32.0,
                    mt + size + u.abs(),
                    name,
                );
            }
        }
    }
}

#[test]
fn sweep_moved_derivatives_equal_rotated_derivatives_within_bound() {
    let mut rng = Lcg(103);
    for _ in 0..100 {
        let t = rng.transform(1e3);
        let mt = mag(arr(t.frame().origin()));
        for (name, c, size) in shapes() {
            let m = c.moved(&t).unwrap();
            let u = c.domain().start() + 0.37 * c.domain().length();
            let (od, md) = (c.derivatives(u, 3).unwrap(), m.derivatives(u, 3).unwrap());
            // Spec M = |t.origin| + shape size + |u|: |t.origin| reaches
            // sqrt(3) 1e3 here, so a literal 1e3 + 20 was below it.
            let m_point = mt + size + u.abs();
            assert_within(
                arr(md.point()),
                arr(t.apply_point(od.point()).unwrap()),
                32.0,
                m_point,
                name,
            );
            for k in 1..=3 {
                let want = varr(t.apply_vector(od.get(k).unwrap()).unwrap());
                assert_within(
                    varr(md.get(k).unwrap()),
                    want,
                    32.0,
                    derivative_terms(&c, k),
                    name,
                );
            }
        }
    }
}

// -------------------------------------------------------------- properties

#[test]
fn moved_shape_has_the_same_type_domain_and_breaks() {
    let t = q1();
    for (name, c, _) in shapes() {
        let m = c.moved(&t).unwrap();
        assert_eq!(m.domain(), c.domain(), "{name} domain");
        assert_eq!(m.breaks(), c.breaks(), "{name} breaks");
        assert_eq!(
            m.as_any().is::<Line>(),
            c.as_any().is::<Line>(),
            "{name} is Line"
        );
        assert_eq!(
            m.as_any().is::<Circle>(),
            c.as_any().is::<Circle>(),
            "{name} is Circle"
        );
        assert_eq!(
            m.as_any().is::<Ellipse>(),
            c.as_any().is::<Ellipse>(),
            "{name} is Ellipse"
        );
    }
}

/// The next f64 above `x` (any finite `x`, zero included).
fn next_up(x: f64) -> f64 {
    if x == 0.0 {
        5e-324
    } else if x > 0.0 {
        f64::from_bits(x.to_bits() + 1)
    } else {
        f64::from_bits(x.to_bits() - 1)
    }
}

/// The next f64 below `x`.
fn next_down(x: f64) -> f64 {
    -next_up(-x)
}

#[test]
fn out_of_domain_parameter_fails_identically() {
    // Just inside, at, and just outside the end: `evaluate` accepts the end
    // (closed domain) and refuses one ulp past it, as the original does.
    for (name, c, _) in shapes() {
        let m = c.moved(&q1()).unwrap();
        let end = c.domain().end();
        let past = next_up(end);
        assert!(m.evaluate(end).is_ok(), "{name}: end is inside");
        assert_eq!(
            m.evaluate(past).err(),
            c.evaluate(past).err(),
            "{name}: past the end"
        );
        assert!(matches!(
            m.evaluate(past),
            Err(GeometryError::ParameterOutOfDomain { .. })
        ));
        let before = next_down(c.domain().start());
        assert_eq!(
            m.evaluate(before).err(),
            c.evaluate(before).err(),
            "{name}: before the start"
        );
    }
}

#[test]
fn identity_move_is_bitwise_for_axis_aligned_shapes() {
    let f = std_frame([1.0, 2.0, 3.0]);
    let c = Circle::new(f, 6.0, ParameterRange::FULL_TURN, tol()).unwrap();
    let m = c.moved(&RigidTransform::IDENTITY).unwrap();
    for u in [0.0, 0.7, 3.0, 6.0] {
        assert_eq!(m.evaluate(u).unwrap(), c.evaluate(u).unwrap());
    }
    let l = line_at([1.0, 2.0, 3.0], [0.0, 0.0, 1.0], 10.0);
    assert_eq!(
        l.moved(&RigidTransform::IDENTITY)
            .unwrap()
            .as_any()
            .downcast_ref::<Line>(),
        Some(&l)
    );
}

#[test]
fn moving_twice_equals_moving_by_the_composition() {
    // moved(moved(S, b), a) ~ moved(S, a.compose(&b)), bound 64 EPS M.
    let (a, b) = (
        q1(),
        xf([-5.0, 7.0, 1.0], [2.0, 3.0, 6.0], [3.0, -6.0, 2.0]),
    );
    let ab = a.compose(&b).unwrap();
    // M = |a.origin| + |b.origin| + size + |u|; 64 EPS: two computed images
    // of one point, each within 32 EPS M (spec section 3).
    let mo = mag(arr(a.frame().origin())) + mag(arr(b.frame().origin()));
    for (name, c, size) in shapes() {
        let twice = c.moved(&b).unwrap().moved(&a).unwrap();
        let once = c.moved(&ab).unwrap();
        let d = c.domain();
        for i in 0..=4 {
            let u = d.start() + d.length() * (i as f64) / 4.0;
            assert_within(
                arr(twice.evaluate(u).unwrap()),
                arr(once.evaluate(u).unwrap()),
                64.0,
                mo + size + u.abs(),
                name,
            );
        }
    }
}

#[test]
fn moving_does_not_change_the_original() {
    let l = line_at([1.0, 2.0, 3.0], [1.0, 2.0, 2.0], 10.0);
    let before = l;
    let _ = l.moved(&q1()).unwrap();
    assert_eq!(l, before);
}

#[test]
fn moved_bounding_box_holds_every_moved_sample() {
    // No exactness claimed: containment of samples only.
    let mut rng = Lcg(107);
    for _ in 0..50 {
        let t = rng.transform(1e3);
        for (name, c, _) in shapes() {
            let m = c.moved(&t).unwrap();
            let b = m.bounding_box().unwrap();
            let d = c.domain();
            for i in 0..=16 {
                let u = d.start() + d.length() * (i as f64) / 16.0;
                assert!(b.contains(m.evaluate(u).unwrap()), "{name} at {u}");
            }
        }
    }
}

// ------------------------------------------------------------ dynamic range

#[test]
fn moves_keep_micron_precision_at_a_kilometre() {
    // design.md "Dynamic range": every error <= 1e-7 mm and within 32 EPS M,
    // shapes placed 0 and 1e6 mm out, moves of 0, 1e-5, 1, 1e3, 1e6 mm, near
    // shape moved far and far shape moved back to the origin.
    let sizes = [0.0, 1e-5, 1.0, 1e3, 1e6];
    for &place in &[0.0, 1e6] {
        for &shift in &sizes {
            for sign in [1.0, -1.0] {
                let t = xf(
                    [sign * shift, -sign * shift, sign * shift],
                    [1.0, 2.0, 3.0],
                    [-3.0, 1.0, 0.5],
                );
                let f = std_frame([place, -place, place / 2.0]);
                let circle = Circle::new(f, 6.0, ParameterRange::FULL_TURN, tol()).unwrap();
                let m = circle.moved(&t).unwrap();
                let size = mag(arr(t.frame().origin())) + mag([place, place, place / 2.0]) + 6.0;
                for u in [0.0, 1.0, 2.5, 5.0] {
                    let want = arr(t.apply_point(circle.evaluate(u).unwrap()).unwrap());
                    let got = arr(m.evaluate(u).unwrap());
                    assert!(
                        dist(got, want) <= 1e-7,
                        "{:e} mm (place {place}, shift {shift})",
                        dist(got, want)
                    );
                    assert_within(got, want, 32.0, size, "dynamic range");
                }
            }
        }
    }
}

#[test]
fn moved_shape_is_not_rechecked_against_the_default_tolerance() {
    // Decision D: the move copies fields and replaces only the placement. A
    // circle of radius 1e-6 mm is valid under a 1e-8 mm tolerance but would
    // be refused by the default 1e-5 mm one; the shape does not store the
    // tolerance, so moving it must succeed and keep the radius bitwise.
    let fine = Tolerance::new(1e-8, 1e-11).unwrap();
    let c = Circle::new(std_frame([0.0; 3]), 1e-6, ParameterRange::FULL_TURN, fine).unwrap();
    assert!(Circle::new(std_frame([0.0; 3]), 1e-6, ParameterRange::FULL_TURN, tol()).is_err());
    let m = c.moved(&q1()).unwrap();
    assert_eq!(m.as_any().downcast_ref::<Circle>().unwrap().radius(), 1e-6);
}
