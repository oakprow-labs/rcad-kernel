//! Behavioural tests for `Surface::moved` on `Plane` and `Cylinder` (G1,
//! part 3), with the p-curve oracle.
//! Written before the implementation: it does not compile until the API lands.
//!
//! Target path: crates/geometry/tests/moved_surfaces.rs. Base:
//! `origin/gpullela/dev` at `012976e`, where G5 is done: `Cone` implements
//! `Surface` (PRs #166-#168), so part 3 moves it too. `Cone::moved` takes
//! the frame through `apply_frame` and copies radius, half_angle, slope
//! (`tan(half_angle)`), both domains and the stored linear tolerance, none
//! of which depends on position (spec section 2.2, decision D).
//!
//! Exact oracle values: `oracle/shapes.py`, moving transform Q1 = frame at
//! (10,20,30), z=(1,2,2), x_hint=(2,1,-2). `n / 3.0` is one correctly
//! rounded division, the same f64 as the oracle's `float(Fraction)`. Bounds
//! are spec section 3, with `<=`.

use numeric::Tolerance;
use rcad_geometry::{
    Circle2, Cone, Curve2, Cylinder, Frame, GeometryError, Line2, ParameterRange, Plane, Point2,
    Point3, RigidTransform, Surface, Vector2, Vector3, Winding,
};
use std::sync::Arc;

const EPS: f64 = f64::EPSILON;
type Shared = Arc<dyn Surface + Send + Sync>;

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
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(pt(o), vec3(z), vec3(x), tol()).unwrap()
}
fn std_frame(o: [f64; 3]) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}
fn xf(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> RigidTransform {
    RigidTransform::new(frame(o, z, x))
}
fn range(a: f64, b: f64) -> ParameterRange {
    ParameterRange::new(a, b).unwrap()
}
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

/// Spec section 3 `M_k` for a partial of total order >= 1: an upper bound on
/// the sum of the magnitudes of its terms. Translation does not enter (the
/// frame's axes carry none). Plane: `S_u = X`, `S_v = Y`, the rest zero, so 1.
/// Cylinder: `S_u`, `S_uu` are `r (c X + s Y)` with `|c| + |s| <= 2`,
/// `S_v = Z`, the rest zero, so `max(2 r, 1)`. Never `|partial|`.
fn partial_terms(s: &Shared) -> f64 {
    let any = s.as_any();
    if any.is::<Plane>() {
        1.0
    } else if let Some(c) = any.downcast_ref::<Cylinder>() {
        (2.0 * c.radius()).max(1.0)
    } else if let Some(c) = any.downcast_ref::<Cone>() {
        // S_u, S_uu: r(v) (c X + s Y), at most 2 r_max; S_v = slope (c X +
        // s Y) + Z and S_uv = slope (c' X + s' Y): at most 2 slope + 1; the
        // radius grows with v, so r_max is at the end of the v domain.
        let r_max = c.radius_at(s.v_domain().end()).unwrap().abs();
        let slope = c.half_angle().tan();
        (2.0 * r_max).max(2.0 * slope + 1.0)
    } else {
        panic!("partial_terms: add the shape's term bound here")
    }
}
fn plane(o: [f64; 3]) -> Plane {
    Plane::new(std_frame(o), range(-10.0, 10.0), range(-10.0, 10.0), tol()).unwrap()
}
fn cylinder_at_origin() -> Cylinder {
    Cylinder::new(
        std_frame([0.0; 3]),
        6.0,
        ParameterRange::FULL_TURN,
        range(-10.0, 10.0),
        tol(),
    )
    .unwrap()
}
/// Radius 2 at v = 0, half-angle 0.5 rad (slope 0.546), v in [0, 4]: the
/// apex is at v = -3.66, outside the domain, so every normal is defined.
fn cone_at_origin() -> Cone {
    Cone::new(
        std_frame([0.0; 3]),
        2.0,
        0.5,
        ParameterRange::FULL_TURN,
        range(0.0, 4.0),
        tol(),
    )
    .unwrap()
}

/// A named surface, its size `M` and a list of interior (u, v).
type Case = (&'static str, Shared, f64, Vec<(f64, f64)>);

/// Each surface under test, with its size `M` and a list of interior (u, v).
fn shapes() -> Vec<Case> {
    let tilted = frame([1.0, -2.0, 3.0], [1.0, 2.0, 3.0], [-3.0, 1.0, 0.5]);
    let uv = vec![(0.0, 0.0), (0.7, 1.3), (-2.5, 4.0), (3.0, -4.0)];
    let arc = vec![(0.5, 0.0), (1.7, 1.3), (2.5, -2.5)];
    vec![
        ("plane", Arc::new(plane([1.0, 2.0, 3.0])), 30.0, uv.clone()),
        (
            "plane tilted",
            Arc::new(Plane::new(tilted, range(-10.0, 10.0), range(-5.0, 15.0), tol()).unwrap()),
            30.0,
            uv,
        ),
        (
            "cylinder",
            Arc::new(cylinder_at_origin()),
            20.0,
            arc.clone(),
        ),
        (
            "cylinder tilted arc",
            Arc::new(Cylinder::new(tilted, 6.5, range(0.5, 2.8), range(-3.0, 9.0), tol()).unwrap()),
            30.0,
            arc.clone(),
        ),
        // Size: |origin| + 2 r_max. r_max = 2 + 4 tan(0.5) = 4.19 here.
        (
            "cone",
            Arc::new(cone_at_origin()),
            20.0,
            vec![(0.5, 0.0), (1.7, 1.3), (2.5, 4.0)],
        ),
        // r_max = 2 + 3 tan(0.5) = 3.64; |origin| 3.74.
        (
            "cone tilted arc",
            Arc::new(
                Cone::new(tilted, 2.0, 0.5, range(0.5, 2.8), range(-1.0, 3.0), tol()).unwrap(),
            ),
            30.0,
            vec![(0.5, -1.0), (1.7, 1.3), (2.5, 3.0)],
        ),
    ]
}

// ------------------------------------------------------------------- Plane

#[test]
fn plane_moved_matches_oracle() {
    // oracle Plane at (1,2,3): S(u,v) = (1+u, 2+v, 3). Q1 moves S(3,6) =
    // (4,8,3) to (25/3, 86/3, 80/3), S(0,0) to (31/3, 71/3, 92/3); S_u, S_v,
    // normal are Q1's columns X, Y, Z.
    let m = plane([1.0, 2.0, 3.0]).moved(&q1()).unwrap();
    let p = m
        .as_any()
        .downcast_ref::<Plane>()
        .expect("a Plane moves to a Plane");
    assert_within(
        arr(p.frame().origin()),
        [31.0 / 3.0, 71.0 / 3.0, 92.0 / 3.0],
        32.0,
        60.0,
        "origin",
    );
    assert_within(
        arr(m.evaluate(3.0, 6.0).unwrap()),
        [25.0 / 3.0, 86.0 / 3.0, 80.0 / 3.0],
        32.0,
        60.0,
        "S(3,6)",
    );
    let d = m.derivatives(3.0, 6.0, 1).unwrap();
    assert_within(
        varr(d.get(1, 0).unwrap()),
        [2.0 / 3.0, 1.0 / 3.0, -2.0 / 3.0],
        8.0,
        1.0,
        "S_u",
    );
    assert_within(
        varr(d.get(0, 1).unwrap()),
        [-2.0 / 3.0, 2.0 / 3.0, -1.0 / 3.0],
        8.0,
        1.0,
        "S_v",
    );
    assert_within(
        varr(m.normal(3.0, 6.0).unwrap()),
        [1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0],
        16.0,
        1.0,
        "normal",
    );
}

#[test]
fn plane_domains_are_unchanged_bitwise() {
    let orig = Plane::new(
        std_frame([1.0, 2.0, 3.0]),
        range(-10.0, 12.5),
        range(-5.0, 15.0),
        tol(),
    )
    .unwrap();
    let m = orig.moved(&q1()).unwrap();
    assert_eq!(m.u_domain(), orig.u_domain());
    assert_eq!(m.v_domain(), orig.v_domain());
    assert_eq!(m.u_breaks(), orig.u_breaks());
    assert_eq!(m.v_breaks(), orig.v_breaks());
}

#[test]
fn far_frame_origin_plane_keeps_its_precision() {
    // PR #85 case: a thin plane whose frame origin is 1000 mm from the face.
    // Frame at the origin, u in [1000, 1010], v in [2000, 2010]; oracle
    // S(1005, 2005) = (1005, 2005, 0) -> Q1 -> (-1970/3, 5075/3, -3925/3).
    // M = |t.origin| + |u| + |v| ~ 3060, the terms of the sum, not |S(u,v)|.
    let thin = Plane::new(
        std_frame([0.0; 3]),
        range(1000.0, 1010.0),
        range(2000.0, 2010.0),
        tol(),
    )
    .unwrap();
    let m = thin.moved(&q1()).unwrap();
    assert_within(
        arr(m.evaluate(1005.0, 2005.0).unwrap()),
        [-1970.0 / 3.0, 5075.0 / 3.0, -3925.0 / 3.0],
        32.0,
        3100.0,
        "S(1005,2005)",
    );
}

// ---------------------------------------------------------------- Cylinder

#[test]
fn cylinder_moved_matches_oracle() {
    // oracle Cylinder at the origin, r=6: S(0,3) = (6,0,3) -> (15,24,28);
    // S_u(0,3) = 6 Y -> (-4,4,-2); S_v = Z -> (1,2,2)/3; the outward normal
    // at u=0 is +x -> X = (2,1,-2)/3.
    let m = cylinder_at_origin().moved(&q1()).unwrap();
    let c = m
        .as_any()
        .downcast_ref::<Cylinder>()
        .expect("a Cylinder moves to a Cylinder");
    assert_eq!(c.radius(), 6.0);
    assert_within(
        arr(m.evaluate(0.0, 3.0).unwrap()),
        [15.0, 24.0, 28.0],
        32.0,
        60.0,
        "S(0,3)",
    );
    let d = m.derivatives(0.0, 3.0, 1).unwrap();
    assert_within(
        varr(d.get(1, 0).unwrap()),
        [-4.0, 4.0, -2.0],
        32.0,
        6.0,
        "S_u",
    );
    assert_within(
        varr(d.get(0, 1).unwrap()),
        [1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0],
        32.0,
        1.0,
        "S_v",
    );
    assert_within(
        varr(m.normal(0.0, 3.0).unwrap()),
        [2.0 / 3.0, 1.0 / 3.0, -2.0 / 3.0],
        16.0,
        1.0,
        "normal",
    );
}

#[test]
fn cylinder_radius_and_domains_are_unchanged_bitwise() {
    let orig = Cylinder::new(
        std_frame([0.0; 3]),
        6.5,
        range(0.5, 2.8),
        range(-3.0, 9.0),
        tol(),
    )
    .unwrap();
    let m = orig.moved(&q1()).unwrap();
    assert_eq!(m.as_any().downcast_ref::<Cylinder>().unwrap().radius(), 6.5);
    assert_eq!(m.u_domain(), orig.u_domain());
    assert_eq!(m.v_domain(), orig.v_domain());
    assert_eq!(m.u_breaks(), orig.u_breaks());
    assert_eq!(m.v_breaks(), orig.v_breaks());
}

#[test]
fn cylinder_frame_origin_stays_on_the_moved_section() {
    // The frame's origin is on the section at v = 0 (not the centre of the
    // v range): the moved frame keeps that meaning.
    let c = Cylinder::new(
        std_frame([0.0, 0.0, 5.0]),
        6.0,
        ParameterRange::FULL_TURN,
        range(-3.0, 9.0),
        tol(),
    )
    .unwrap();
    let t = q1();
    let m = c.moved(&t).unwrap();
    let moved_origin = arr(m
        .as_any()
        .downcast_ref::<Cylinder>()
        .unwrap()
        .frame()
        .origin());
    // Spec M: |t.origin| + |frame origin| (+ r for the section point).
    let m_origin = mag(arr(t.frame().origin())) + 5.0;
    assert_within(
        moved_origin,
        arr(t.apply_point(c.frame().origin()).unwrap()),
        32.0,
        m_origin,
        "origin",
    );
    // v = 0 is the frame's own section: S(0,0) = origin + r x.
    let on_section = arr(m.evaluate(0.0, 0.0).unwrap());
    let x = varr(
        m.as_any()
            .downcast_ref::<Cylinder>()
            .unwrap()
            .frame()
            .x_axis(),
    );
    let want = [
        moved_origin[0] + 6.0 * x[0],
        moved_origin[1] + 6.0 * x[1],
        moved_origin[2] + 6.0 * x[2],
    ];
    // Was 16 EPS with a literal 70; now the spec's 32 EPS M.
    assert_within(on_section, want, 32.0, m_origin + 6.0, "S(0,0)");
}

// -------------------------------------------------------------------- Cone

#[test]
fn cone_moved_matches_plain_arithmetic() {
    // The cone's own S(u, v) = o + r(v) (cos u X + sin u Y) + v Z, written
    // out with the moved frame's accessors and the original's `radius_at`
    // (the slope is tan(0.5), not a rational, so the oracle is the plain
    // arithmetic of spec section 5). At u = 0 the moved point is Q1's
    // origin + r(v) X1 + v Z1, X1 = (2,1,-2)/3, Z1 = (1,2,2)/3.
    let c = cone_at_origin();
    let t = q1();
    let m = c.moved(&t).unwrap();
    let g = m
        .as_any()
        .downcast_ref::<Cone>()
        .expect("a Cone moves to a Cone");
    let (o, x, z) = (
        arr(g.frame().origin()),
        varr(g.frame().x_axis()),
        varr(g.frame().z_axis()),
    );
    assert_within(
        o,
        [10.0, 20.0, 30.0],
        32.0,
        mag([10.0, 20.0, 30.0]),
        "apex-side origin",
    );
    assert_within(x, [2.0 / 3.0, 1.0 / 3.0, -2.0 / 3.0], 8.0, 1.0, "x");
    assert_within(z, [1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0], 8.0, 1.0, "z");
    for v in [0.0, 1.3, 4.0] {
        let r = c.radius_at(v).unwrap();
        let want = [
            o[0] + r * x[0] + v * z[0],
            o[1] + r * x[1] + v * z[1],
            o[2] + r * x[2] + v * z[2],
        ];
        let m_spec = mag(o) + r + v;
        assert_within(
            arr(m.evaluate(0.0, v).unwrap()),
            want,
            32.0,
            m_spec,
            &format!("S(0,{v})"),
        );
    }
    // The normal makes the same angle with the moved axis everywhere:
    // n . Z1 = -sin(0.5), within the unit-vector bound.
    for (u, v) in [(0.0, 0.0), (1.7, 1.3), (4.0, 4.0)] {
        let n = varr(m.normal(u, v).unwrap());
        assert!(
            (dot(n, z) + 0.5f64.sin()).abs() <= 16.0 * EPS,
            "cone normal angle at ({u},{v})"
        );
    }
}

#[test]
fn cone_keeps_radius_half_angle_domains_and_tolerance() {
    let f = frame([1.0, -2.0, 3.0], [1.0, 2.0, 3.0], [-3.0, 1.0, 0.5]);
    let orig = Cone::new(f, 2.0, 0.5, range(0.5, 2.8), range(-1.0, 3.0), tol()).unwrap();
    let m = orig.moved(&q1()).unwrap();
    let g = m.as_any().downcast_ref::<Cone>().unwrap();
    assert_eq!(
        (g.radius(), g.half_angle()),
        (orig.radius(), orig.half_angle())
    );
    assert_eq!(
        (m.u_domain(), m.v_domain()),
        (orig.u_domain(), orig.v_domain())
    );
    assert_eq!(
        (m.u_breaks(), m.v_breaks()),
        (orig.u_breaks(), orig.v_breaks())
    );
    for v in [-1.0, 0.0, 1.5, 3.0] {
        assert_eq!(
            g.radius_at(v),
            orig.radius_at(v),
            "radius_at({v}) is copied, not recomputed"
        );
    }
}

#[test]
fn cone_normal_is_undefined_at_the_same_apex_parameters_after_a_move() {
    // The cone stores the linear tolerance for its undefined normal (G5);
    // the move copies it. A cone whose domain starts at the apex: the normal
    // is undefined at v = start (r = 0 <= tolerance) before and after, and
    // defined where r is well above the tolerance.
    let half: f64 = 0.5;
    let apex = -2.0 / half.tan();
    let c = Cone::new(
        std_frame([0.0; 3]),
        2.0,
        half,
        ParameterRange::FULL_TURN,
        range(apex, 4.0),
        tol(),
    )
    .unwrap();
    let m = c.moved(&q1()).unwrap();
    let start = c.v_domain().start();
    assert!(matches!(
        c.normal(1.0, start),
        Err(GeometryError::UndefinedNormal { .. })
    ));
    assert_eq!(m.normal(1.0, start).err(), c.normal(1.0, start).err());
    assert!(m.normal(1.0, 0.0).is_ok());
    // The boundary itself: the v where r(v) is exactly the linear tolerance
    // is not constructed here (r(v) is rounded); task G5's tests own it.
    // What G1 owns is that the moved cone answers as the original does at
    // the same (u, v), sampled across the apex band.
    for i in 0..=20 {
        let v = start + 1e-4 * (i as f64);
        assert_eq!(
            m.normal(0.3, v).is_ok(),
            c.normal(0.3, v).is_ok(),
            "v = {v}"
        );
    }
}

// ------------------------------------------------ exactness under cube moves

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
            if dot(z, x) == 0.0 {
                out.push(xf(t, z, x));
            }
        }
    }
    assert_eq!(out.len(), 24);
    out
}

/// A named surface and a list of interior (u, v).
type AlignedCase = (&'static str, Shared, Vec<(f64, f64)>);

/// Surfaces whose frame axes are axis-aligned unit vectors. Only these are
/// held to bitwise equivariance under cube rotations (spec section 5,
/// decision G): `apply_frame` rebuilds the axes, which is exact for exact
/// signed unit vectors and only close for a tilted frame.
fn aligned_shapes() -> Vec<AlignedCase> {
    let side = frame([1.0, -2.0, 3.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let uv = vec![(0.0, 0.0), (0.7, 1.3), (-2.5, 4.0), (3.0, -4.0)];
    let arc = vec![(0.5, 0.0), (1.7, 1.3), (2.5, -2.5)];
    vec![
        ("plane", Arc::new(plane([1.0, 2.0, 3.0])), uv.clone()),
        (
            "plane side",
            Arc::new(Plane::new(side, range(-10.0, 10.0), range(-5.0, 15.0), tol()).unwrap()),
            uv,
        ),
        ("cylinder", Arc::new(cylinder_at_origin()), arc.clone()),
        (
            "cylinder side arc",
            Arc::new(Cylinder::new(side, 6.5, range(0.5, 2.8), range(-3.0, 9.0), tol()).unwrap()),
            arc,
        ),
        (
            "cone",
            Arc::new(cone_at_origin()),
            vec![(0.5, 0.0), (1.7, 1.3), (2.5, 4.0)],
        ),
        (
            "cone side arc",
            Arc::new(Cone::new(side, 2.0, 0.5, range(0.5, 2.8), range(-1.0, 3.0), tol()).unwrap()),
            vec![(0.5, -1.0), (1.7, 1.3), (2.5, 3.0)],
        ),
    ]
}

#[test]
fn pure_cube_rotation_moves_axis_aligned_surfaces_bitwise() {
    // Spec section 5: with zero translation, evaluate, every partial of
    // order <= 2 and the normal of Plane, Cylinder and Cone (a stored axis or
    // a per-component sum of frame axes, no normalisation) equal the
    // transform of the original's bit for bit, at non-exact (u, v). A failure
    // is a finding about evaluation order, not a bound to loosen. Only
    // axis-aligned frames (decision G).
    for t in cube([0.0; 3]) {
        for (name, s, uvs) in aligned_shapes() {
            let m = s.moved(&t).unwrap();
            for &(u, v) in &uvs {
                let want = t.apply_point(s.evaluate(u, v).unwrap()).unwrap();
                assert_eq!(m.evaluate(u, v).unwrap(), want, "{name} at ({u},{v})");
                let (od, md) = (
                    s.derivatives(u, v, 2).unwrap(),
                    m.derivatives(u, v, 2).unwrap(),
                );
                for (i, j) in [(1, 0), (0, 1), (2, 0), (1, 1), (0, 2)] {
                    let want = t.apply_vector(od.get(i, j).unwrap()).unwrap();
                    assert_eq!(
                        md.get(i, j).unwrap(),
                        want,
                        "{name} partial ({i},{j}) at ({u},{v})"
                    );
                }
                let n_want = t.apply_vector(s.normal(u, v).unwrap()).unwrap();
                assert_eq!(
                    m.normal(u, v).unwrap(),
                    n_want,
                    "{name} normal at ({u},{v})"
                );
            }
        }
    }
}

#[test]
fn tilted_surfaces_under_cube_rotations_are_held_to_the_bound_not_bitwise() {
    for t in cube([0.0; 3]) {
        for (name, s, size, uvs) in shapes() {
            let m = s.moved(&t).unwrap();
            for (u, v) in uvs {
                let want = arr(t.apply_point(s.evaluate(u, v).unwrap()).unwrap());
                assert_within(
                    arr(m.evaluate(u, v).unwrap()),
                    want,
                    32.0,
                    size + u.abs() + v.abs(),
                    name,
                );
                let (od, md) = (
                    s.derivatives(u, v, 2).unwrap(),
                    m.derivatives(u, v, 2).unwrap(),
                );
                for (i, j) in [(1, 0), (0, 1), (2, 0), (1, 1), (0, 2)] {
                    let want = varr(t.apply_vector(od.get(i, j).unwrap()).unwrap());
                    assert_within(
                        varr(md.get(i, j).unwrap()),
                        want,
                        32.0,
                        partial_terms(&s),
                        name,
                    );
                }
                let n_want = varr(t.apply_vector(s.normal(u, v).unwrap()).unwrap());
                let n_got = varr(m.normal(u, v).unwrap());
                assert_within(n_got, n_want, 16.0, 1.0, name);
                assert!(dot(n_got, n_want) > 0.0, "{name}: normal reversed");
            }
        }
    }
}

#[test]
fn identity_keeps_axis_aligned_surfaces_bitwise() {
    for (name, s, uvs) in aligned_shapes() {
        let m = s.moved(&RigidTransform::IDENTITY).unwrap();
        for (u, v) in uvs {
            assert_eq!(
                m.evaluate(u, v).unwrap(),
                s.evaluate(u, v).unwrap(),
                "{name}"
            );
            assert_eq!(
                m.normal(u, v).unwrap(),
                s.normal(u, v).unwrap(),
                "{name} normal"
            );
        }
    }
}

#[test]
fn moving_there_and_back_returns_the_surface_within_bound() {
    let t = q1();
    let inv = t.inverse().unwrap();
    let mo = mag(arr(t.frame().origin())) + mag(arr(inv.frame().origin()));
    for (name, s, size, uvs) in shapes() {
        let back = s.moved(&t).unwrap().moved(&inv).unwrap();
        assert_eq!(
            (back.u_domain(), back.v_domain()),
            (s.u_domain(), s.v_domain()),
            "{name}"
        );
        for (u, v) in uvs {
            assert_within(
                arr(back.evaluate(u, v).unwrap()),
                arr(s.evaluate(u, v).unwrap()),
                64.0,
                mo + size + u.abs() + v.abs(),
                name,
            );
        }
    }
}

#[test]
fn far_frame_origin_plane_under_a_tilted_move_at_a_kilometre() {
    // PR #85 again, with a general rotation and a 1e6 mm translation: the
    // frame origin is 1000 mm from the face, and the bound uses the terms of
    // the sum (|t.origin|, |u|, |v|), not the small |S(u,v)| it could reach.
    let thin = Plane::new(
        std_frame([0.0; 3]),
        range(1000.0, 1010.0),
        range(2000.0, 2010.0),
        tol(),
    )
    .unwrap();
    for shift in [0.0, 1e3, 1e6] {
        let t = xf([shift, -shift, shift], [1.0, 2.0, 3.0], [-3.0, 1.0, 0.5]);
        let m = thin.moved(&t).unwrap();
        let size = mag(arr(t.frame().origin())) + 1010.0 + 2010.0;
        for (u, v) in [(1000.0, 2000.0), (1005.0, 2005.0), (1010.0, 2010.0)] {
            let want = arr(t.apply_point(thin.evaluate(u, v).unwrap()).unwrap());
            let got = arr(m.evaluate(u, v).unwrap());
            assert!(
                dist(got, want) <= 1e-7,
                "{:e} mm at shift {shift}",
                dist(got, want)
            );
            assert_within(got, want, 32.0, size, "thin plane");
        }
    }
}

#[test]
fn integer_cube_move_keeps_the_stored_frame_exact() {
    // Turn x=(0,1,0), z=(0,0,1) with translation (10,20,30): X=(0,1,0),
    // Y=(-1,0,0), Z=(0,0,1); frame origin (1,2,3) -> (8,21,33); S(3,6) =
    // (4,8,3) -> 10 + 4*0 + 8*(-1) = 2, 20 + 4 + 0 = 24, 33 -> (2, 24, 33).
    let t = xf([10.0, 20.0, 30.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    let m = plane([1.0, 2.0, 3.0]).moved(&t).unwrap();
    let p = m.as_any().downcast_ref::<Plane>().unwrap();
    assert_eq!(arr(p.frame().origin()), [8.0, 21.0, 33.0]);
    assert_eq!(varr(p.frame().x_axis()), [0.0, 1.0, 0.0]);
    assert_eq!(varr(p.frame().y_axis()), [-1.0, 0.0, 0.0]);
    assert_eq!(arr(m.evaluate(3.0, 6.0).unwrap()), [2.0, 24.0, 33.0]);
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
    let mut rng = Lcg(201);
    for _ in 0..100 {
        let t = rng.transform(1e3);
        let mt = mag(arr(t.frame().origin()));
        for (name, s, size, uvs) in shapes() {
            let m = s.moved(&t).unwrap();
            for (u, v) in uvs {
                let want = arr(t.apply_point(s.evaluate(u, v).unwrap()).unwrap());
                assert_within(
                    arr(m.evaluate(u, v).unwrap()),
                    want,
                    32.0,
                    mt + size + u.abs() + v.abs(),
                    name,
                );
            }
        }
    }
}

#[test]
fn sweep_moved_partials_and_normals_follow_apply_vector() {
    let mut rng = Lcg(203);
    for _ in 0..100 {
        let t = rng.transform(1e3);
        for (name, s, _, uvs) in shapes() {
            let m = s.moved(&t).unwrap();
            for (u, v) in uvs {
                let (od, md) = (
                    s.derivatives(u, v, 2).unwrap(),
                    m.derivatives(u, v, 2).unwrap(),
                );
                for (i, j) in [(1, 0), (0, 1), (2, 0), (1, 1), (0, 2)] {
                    let want = varr(t.apply_vector(od.get(i, j).unwrap()).unwrap());
                    assert_within(
                        varr(md.get(i, j).unwrap()),
                        want,
                        32.0,
                        partial_terms(&s),
                        name,
                    );
                }
                let want = varr(t.apply_vector(s.normal(u, v).unwrap()).unwrap());
                let got = varr(m.normal(u, v).unwrap());
                assert_within(got, want, 16.0, 1.0, name);
                // The normal keeps its sense: it is not reversed.
                assert!(dot(got, want) > 0.0, "{name}: normal reversed");
            }
        }
    }
}

// -------------------------------------------------------------- properties

#[test]
fn moved_shape_has_the_same_type_domains_and_breaks() {
    for (name, s, _, _) in shapes() {
        let m = s.moved(&q1()).unwrap();
        assert_eq!(m.u_domain(), s.u_domain(), "{name}");
        assert_eq!(m.v_domain(), s.v_domain(), "{name}");
        assert_eq!(m.u_breaks(), s.u_breaks(), "{name}");
        assert_eq!(m.v_breaks(), s.v_breaks(), "{name}");
        assert_eq!(
            m.as_any().is::<Plane>(),
            s.as_any().is::<Plane>(),
            "{name} is Plane"
        );
        assert_eq!(
            m.as_any().is::<Cylinder>(),
            s.as_any().is::<Cylinder>(),
            "{name} is Cylinder"
        );
        assert_eq!(
            m.as_any().is::<Cone>(),
            s.as_any().is::<Cone>(),
            "{name} is Cone"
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

#[test]
fn out_of_domain_parameters_fail_identically_at_and_past_the_end() {
    // At the end: accepted. One ulp past: refused, with the same error.
    for (name, s, _, _) in shapes() {
        let m = s.moved(&q1()).unwrap();
        let (ue, ve) = (s.u_domain().end(), s.v_domain().end());
        let (us, vs) = (s.u_domain().start(), s.v_domain().start());
        assert!(m.evaluate(ue, ve).is_ok(), "{name}: corner is inside");
        let up = next_up(ue);
        let vp = next_up(ve);
        assert_eq!(
            m.evaluate(up, vs).err(),
            s.evaluate(up, vs).err(),
            "{name}: u past end"
        );
        assert!(matches!(
            m.evaluate(up, vs),
            Err(GeometryError::ParameterOutOfDomain { .. })
        ));
        assert_eq!(
            m.evaluate(us, vp).err(),
            s.evaluate(us, vp).err(),
            "{name}: v past end"
        );
    }
}

#[test]
fn moving_twice_equals_moving_by_the_composition() {
    let (a, b) = (
        q1(),
        xf([-5.0, 7.0, 1.0], [2.0, 3.0, 6.0], [3.0, -6.0, 2.0]),
    );
    let ab = a.compose(&b).unwrap();
    // M = |a.origin| + |b.origin| + size + |u| + |v|; 64 EPS: two computed
    // images of one point, each within 32 EPS M (spec section 3).
    let mo = mag(arr(a.frame().origin())) + mag(arr(b.frame().origin()));
    for (name, s, size, uvs) in shapes() {
        let twice = s.moved(&b).unwrap().moved(&a).unwrap();
        let once = s.moved(&ab).unwrap();
        for (u, v) in uvs {
            assert_within(
                arr(twice.evaluate(u, v).unwrap()),
                arr(once.evaluate(u, v).unwrap()),
                64.0,
                mo + size + u.abs() + v.abs(),
                name,
            );
        }
    }
}

#[test]
fn identity_move_is_bitwise_for_axis_aligned_shapes() {
    let (p, c) = (plane([1.0, 2.0, 3.0]), cylinder_at_origin());
    let (mp, mc) = (
        p.moved(&RigidTransform::IDENTITY).unwrap(),
        c.moved(&RigidTransform::IDENTITY).unwrap(),
    );
    assert_eq!(mp.as_any().downcast_ref::<Plane>(), Some(&p));
    // Cone derives PartialEq over every field, the stored tolerance too.
    let k = cone_at_origin();
    assert_eq!(
        k.moved(&RigidTransform::IDENTITY)
            .unwrap()
            .as_any()
            .downcast_ref::<Cone>(),
        Some(&k)
    );
    for (u, v) in [(0.5, 1.0), (1.7, -4.0), (6.0, 9.5)] {
        assert_eq!(mc.evaluate(u, v).unwrap(), c.evaluate(u, v).unwrap());
    }
}

#[test]
fn moved_bounding_box_holds_every_moved_sample() {
    let mut rng = Lcg(207);
    for _ in 0..50 {
        let t = rng.transform(1e3);
        for (name, s, _, _) in shapes() {
            let m = s.moved(&t).unwrap();
            let b = m.bounding_box().unwrap();
            let (ud, vd) = (s.u_domain(), s.v_domain());
            for i in 0..=8 {
                for j in 0..=8 {
                    let u = ud.start() + ud.length() * (i as f64) / 8.0;
                    let v = vd.start() + vd.length() * (j as f64) / 8.0;
                    assert!(b.contains(m.evaluate(u, v).unwrap()), "{name} at ({u},{v})");
                }
            }
        }
    }
}

// ------------------------------------------------------- p-curves never move

#[test]
fn line2_on_a_plane_still_traces_the_moved_edge() {
    // oracle: p(s) = (0,0) + s (1,2) on the plane at (1,2,3): S(p(2)) =
    // (3,6,3) -> Q1 -> (9,27,28). The p-curve object is not touched.
    let line2 = Line2::new(
        Point2::new(0.0, 0.0),
        Vector2::new(1.0, 2.0),
        range(0.0, 4.0),
    )
    .unwrap();
    let before = line2;
    let p = plane([1.0, 2.0, 3.0]);
    let m = p.moved(&q1()).unwrap();
    let uv = line2.evaluate(2.0).unwrap();
    assert_within(
        arr(m.evaluate(uv.u, uv.v).unwrap()),
        [9.0, 27.0, 28.0],
        32.0,
        60.0,
        "S(p(2))",
    );
    assert_eq!(line2, before);
}

#[test]
fn circle2_on_a_plane_still_traces_the_moved_edge() {
    // oracle: Circle2 centre (2,3), start (4,0), CCW; p(0) = (6,3) on the
    // plane at (1,2,3) is S = (7,5,3) -> Q1 -> (37/3, 83/3, 77/3).
    let c2 = Circle2::new(
        Point2::new(2.0, 3.0),
        Vector2::new(4.0, 0.0),
        Winding::CounterClockwise,
        ParameterRange::FULL_TURN,
    )
    .unwrap();
    let m = plane([1.0, 2.0, 3.0]).moved(&q1()).unwrap();
    let uv = c2.evaluate(0.0).unwrap();
    assert_within(
        arr(m.evaluate(uv.u, uv.v).unwrap()),
        [37.0 / 3.0, 83.0 / 3.0, 77.0 / 3.0],
        32.0,
        60.0,
        "S(p(0))",
    );
}

#[test]
fn line2_on_a_cylinder_still_traces_the_moved_seam_edge() {
    // oracle: p(s) = (0,0) + s (0,1) on the origin cylinder, r=6: S(p(4)) =
    // (6,0,4) -> Q1 -> (46/3, 74/3, 86/3). Sampled across the sweep too.
    let line2 = Line2::new(
        Point2::new(0.0, 0.0),
        Vector2::new(0.0, 1.0),
        range(0.0, 8.0),
    )
    .unwrap();
    let c = cylinder_at_origin();
    let t = q1();
    let m = c.moved(&t).unwrap();
    let uv = line2.evaluate(4.0).unwrap();
    assert_within(
        arr(m.evaluate(uv.u, uv.v).unwrap()),
        [46.0 / 3.0, 74.0 / 3.0, 86.0 / 3.0],
        32.0,
        60.0,
        "S(p(4))",
    );
    for i in 0..=16 {
        let s = 8.0 * (i as f64) / 16.0;
        let uv = line2.evaluate(s).unwrap();
        let want = arr(t.apply_point(c.evaluate(uv.u, uv.v).unwrap()).unwrap());
        assert_within(
            arr(m.evaluate(uv.u, uv.v).unwrap()),
            want,
            32.0,
            60.0 + s,
            "sweep",
        );
    }
}

// ------------------------------------------------------------ dynamic range

#[test]
fn moves_keep_micron_precision_at_a_kilometre() {
    // design.md "Dynamic range": every error <= 1e-7 mm and within 32 EPS M,
    // shapes placed 0 and 1e6 mm out, moves of 0, 1e-5, 1, 1e3, 1e6 mm,
    // both ways round.
    let sizes = [0.0, 1e-5, 1.0, 1e3, 1e6];
    for &place in &[0.0, 1e6] {
        for &shift in &sizes {
            for sign in [1.0, -1.0] {
                let t = xf(
                    [sign * shift, -sign * shift, sign * shift],
                    [1.0, 2.0, 3.0],
                    [-3.0, 1.0, 0.5],
                );
                let p = Plane::new(
                    std_frame([place, -place, place / 2.0]),
                    range(-10.0, 10.0),
                    range(-10.0, 10.0),
                    tol(),
                )
                .unwrap();
                let c = Cylinder::new(
                    std_frame([place, -place, place / 2.0]),
                    6.0,
                    ParameterRange::FULL_TURN,
                    range(-10.0, 10.0),
                    tol(),
                )
                .unwrap();
                let size = mag(arr(t.frame().origin())) + mag([place, place, place / 2.0]) + 30.0;
                for (name, s, uvs) in [
                    (
                        "plane",
                        Arc::new(p) as Shared,
                        vec![(0.0, 0.0), (3.0, -6.0)],
                    ),
                    (
                        "cylinder",
                        Arc::new(c) as Shared,
                        vec![(0.0, 0.0), (1.0, 4.0)],
                    ),
                ] {
                    let m = s.moved(&t).unwrap();
                    for (u, v) in uvs {
                        let want = arr(t.apply_point(s.evaluate(u, v).unwrap()).unwrap());
                        let got = arr(m.evaluate(u, v).unwrap());
                        assert!(dist(got, want) <= 1e-7, "{name}: {:e} mm", dist(got, want));
                        assert_within(got, want, 32.0, size, name);
                    }
                }
            }
        }
    }
}

#[test]
fn moved_surface_is_not_rechecked_against_the_default_tolerance() {
    // Decision D: a plane 1e-6 mm wide is valid under a 1e-8 mm tolerance and
    // refused under the default; it moves, with its domains bitwise intact.
    let fine = Tolerance::new(1e-8, 1e-11).unwrap();
    let p = Plane::new(std_frame([0.0; 3]), range(0.0, 1e-6), range(0.0, 1.0), fine).unwrap();
    assert!(
        Plane::new(
            std_frame([0.0; 3]),
            range(0.0, 1e-6),
            range(0.0, 1.0),
            tol()
        )
        .is_err()
    );
    let m = p.moved(&q1()).unwrap();
    assert_eq!(m.u_domain(), p.u_domain());
}
