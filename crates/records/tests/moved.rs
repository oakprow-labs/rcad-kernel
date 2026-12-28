//! Behavioural tests that a moved shape keeps its record variant and round
//! trips through its record (G1, parts 2 and 3).
//! Written before the implementation: it does not compile until the API lands.
//!
//! Target path: crates/records/tests/moved.rs. Relations only, so no oracle
//! script is needed: every expected value is derived in the test from the
//! original's record and the transform. The `Unrecorded` mocks of
//! `records/tests/records.rs` are not involved (they gain a `moved` body of
//! their own, logged in docs/test-changes.md).
//!
//! The curve half lands with part 2, the surface half with part 3 (spec
//! section 8). `<=` for every bound; spec section 3.

use geometry::{
    Circle, Cone, Curve, Cylinder, Ellipse, Frame, Line, ParameterRange, Plane, Point3,
    RigidTransform, Surface, Vector3,
};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, NurbsSurface};
use rcad_records::{CurveRecord, SurfaceRecord};
use std::mem::discriminant;
use std::sync::Arc;

const EPS: f64 = f64::EPSILON;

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
fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}
fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(pt(o), vec3(z), vec3(x), tol()).unwrap()
}
fn xf(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> RigidTransform {
    RigidTransform::new(frame(o, z, x))
}
fn q1() -> RigidTransform {
    xf([10.0, 20.0, 30.0], [1.0, 2.0, 2.0], [2.0, 1.0, -2.0])
}
fn range(a: f64, b: f64) -> ParameterRange {
    ParameterRange::new(a, b).unwrap()
}
fn assert_within(got: [f64; 3], want: [f64; 3], k: f64, m: f64, what: &str) {
    let d = dist(got, want);
    assert!(d <= k * EPS * m, "{what}: error {d:e} > {:e}", k * EPS * m);
}

type SharedCurve = Arc<dyn Curve + Send + Sync>;
type SharedSurface = Arc<dyn Surface + Send + Sync>;

fn curves() -> Vec<(&'static str, SharedCurve)> {
    let tilted = frame([1.0, -2.0, 3.0], [1.0, 2.0, 3.0], [-3.0, 1.0, 0.5]);
    let spline = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            pt([6.0, 0.0, 0.0]),
            pt([6.0, 6.0, 0.0]),
            pt([0.0, 6.0, 0.0]),
        ],
        vec![1.0, 0.5, 1.0],
    )
    .unwrap();
    vec![
        (
            "line",
            Arc::new(
                Line::new(
                    pt([1.0, 2.0, 3.0]),
                    vec3([1.0, 2.0, 2.0]),
                    range(0.0, 10.0),
                    tol(),
                )
                .unwrap(),
            ),
        ),
        (
            "circle",
            Arc::new(Circle::new(tilted, 6.5, range(0.5, 2.5), tol()).unwrap()),
        ),
        (
            "ellipse",
            Arc::new(Ellipse::new(tilted, 6.0, 3.0, range(0.25, 4.0), tol()).unwrap()),
        ),
        ("nurbs curve", Arc::new(spline)),
    ]
}

fn surfaces() -> Vec<(&'static str, SharedSurface)> {
    let tilted = frame([1.0, -2.0, 3.0], [1.0, 2.0, 3.0], [-3.0, 1.0, 0.5]);
    let lin = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let patch = NurbsSurface::new(
        lin(),
        lin(),
        vec![
            pt([0.0, 0.0, 0.0]),
            pt([0.0, 6.0, 0.0]),
            pt([6.0, 0.0, 0.0]),
            pt([6.0, 6.0, 6.0]),
        ],
        vec![1.0; 4],
    )
    .unwrap();
    vec![
        (
            "plane",
            Arc::new(Plane::new(tilted, range(-10.0, 10.0), range(-5.0, 15.0), tol()).unwrap()),
        ),
        (
            "cylinder",
            Arc::new(Cylinder::new(tilted, 6.5, range(0.5, 2.8), range(-3.0, 9.0), tol()).unwrap()),
        ),
        (
            "cone",
            Arc::new(
                Cone::new(tilted, 2.0, 0.5, range(0.5, 2.8), range(-1.0, 3.0), tol()).unwrap(),
            ),
        ),
        ("nurbs surface", Arc::new(patch)),
    ]
}

// ----------------------------------------------------------------- curves

#[test]
fn a_moved_curve_has_the_record_variant_of_the_original() {
    for (name, c) in curves() {
        let before = CurveRecord::of(&*c).expect("every shape here is recorded");
        let after =
            CurveRecord::of(&*c.moved(&q1()).unwrap()).expect("the moved shape is recorded too");
        assert_eq!(discriminant(&before), discriminant(&after), "{name}");
    }
}

#[test]
fn a_moved_curve_record_keeps_every_unmoved_field_bitwise() {
    // Radii, domains, weights and knots are copied, not recomputed.
    let t = q1();
    for (name, c) in curves() {
        let (a, b) = (
            CurveRecord::of(&*c).unwrap(),
            CurveRecord::of(&*c.moved(&t).unwrap()).unwrap(),
        );
        match (a, b) {
            (
                CurveRecord::Line { domain: d0, .. },
                CurveRecord::Line {
                    domain: d1,
                    direction,
                    ..
                },
            ) => {
                assert_eq!(d0, d1, "{name}");
                let len = (direction.x * direction.x
                    + direction.y * direction.y
                    + direction.z * direction.z)
                    .sqrt();
                assert!(
                    (len - 1.0).abs() <= 4.0 * EPS,
                    "{name}: direction length {len}"
                );
            }
            (
                CurveRecord::Circle {
                    radius: r0,
                    domain: d0,
                    ..
                },
                CurveRecord::Circle {
                    radius: r1,
                    domain: d1,
                    ..
                },
            ) => {
                assert_eq!((r0, d0), (r1, d1), "{name}");
            }
            (
                CurveRecord::Ellipse {
                    x_radius: a0,
                    y_radius: b0,
                    domain: d0,
                    ..
                },
                CurveRecord::Ellipse {
                    x_radius: a1,
                    y_radius: b1,
                    domain: d1,
                    ..
                },
            ) => assert_eq!((a0, b0, d0), (a1, b1, d1), "{name}"),
            (
                CurveRecord::NurbsCurve {
                    knots: k0,
                    weights: w0,
                    control_points: p0,
                },
                CurveRecord::NurbsCurve {
                    knots: k1,
                    weights: w1,
                    control_points: p1,
                },
            ) => {
                assert_eq!((k0, w0), (k1, w1), "{name}");
                assert_eq!(p0.len(), p1.len());
                for (a, b) in p0.iter().zip(&p1) {
                    // M = |Q1 origin| 37.4 + the point's terms (at most
                    // 6+6+6 = 18 here) = 55.4 <= 60.
                    assert_within(arr(*b), arr(t.apply_point(*a).unwrap()), 32.0, 60.0, name);
                }
            }
            _ => panic!("{name}: record variant changed"),
        }
    }
}

#[test]
fn a_moved_curve_round_trips_through_its_record() {
    // Building the record back re-normalises the frame through `Frame::new`,
    // so the rebuilt shape is within the 32 EPS M bound of the moved one,
    // not bit for bit.
    let t = q1();
    for (name, c) in curves() {
        let moved = c.moved(&t).unwrap();
        let rebuilt = CurveRecord::of(&*moved).unwrap().build(tol()).unwrap();
        assert_eq!(rebuilt.domain(), moved.domain(), "{name}");
        for i in 0..=8 {
            let u = c.domain().start() + c.domain().length() * (i as f64) / 8.0;
            // Two computed images of one point: 64 EPS M (spec section 3).
            // M = |Q1 origin| 37.4 + shape terms (line 3.7 + |u| <= 10;
            // circle, ellipse 3.7 + 9; spline 8.5) <= 80.
            assert_within(
                arr(rebuilt.evaluate(u).unwrap()),
                arr(moved.evaluate(u).unwrap()),
                64.0,
                80.0,
                name,
            );
        }
        assert_eq!(
            discriminant(&CurveRecord::of(&*rebuilt).unwrap()),
            discriminant(&CurveRecord::of(&*c).unwrap()),
            "{name}: variant after the round trip"
        );
    }
}

#[test]
fn an_integer_cube_move_gives_exact_record_data() {
    // Turn x=(0,1,0), z=(0,0,1), translation (10,20,30): the circle centre
    // (1,2,3) is recorded as (8,21,33), z axis (0,0,1) and x axis (0,1,0).
    let t = xf([10.0, 20.0, 30.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    let circle = Circle::new(
        frame([1.0, 2.0, 3.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        6.0,
        ParameterRange::FULL_TURN,
        tol(),
    )
    .unwrap();
    match CurveRecord::of(&*circle.moved(&t).unwrap()).unwrap() {
        CurveRecord::Circle { frame, radius, .. } => {
            assert_eq!(arr(frame.origin), [8.0, 21.0, 33.0]);
            assert_eq!(
                [frame.z_axis.x, frame.z_axis.y, frame.z_axis.z],
                [0.0, 0.0, 1.0]
            );
            assert_eq!(
                [frame.x_axis.x, frame.x_axis.y, frame.x_axis.z],
                [0.0, 1.0, 0.0]
            );
            assert_eq!(radius, 6.0);
        }
        other => panic!("not a circle record: {other:?}"),
    }
}

// --------------------------------------------------------------- surfaces

#[test]
fn a_moved_surface_has_the_record_variant_of_the_original() {
    for (name, s) in surfaces() {
        let before = SurfaceRecord::of(&*s).expect("every shape here is recorded");
        let after =
            SurfaceRecord::of(&*s.moved(&q1()).unwrap()).expect("the moved shape is recorded too");
        assert_eq!(discriminant(&before), discriminant(&after), "{name}");
    }
}

#[test]
fn a_moved_surface_record_keeps_every_unmoved_field_bitwise() {
    let t = q1();
    for (name, s) in surfaces() {
        let (a, b) = (
            SurfaceRecord::of(&*s).unwrap(),
            SurfaceRecord::of(&*s.moved(&t).unwrap()).unwrap(),
        );
        match (a, b) {
            (
                SurfaceRecord::Plane {
                    u_domain: u0,
                    v_domain: v0,
                    ..
                },
                SurfaceRecord::Plane {
                    u_domain: u1,
                    v_domain: v1,
                    ..
                },
            ) => assert_eq!((u0, v0), (u1, v1), "{name}"),
            (
                SurfaceRecord::Cylinder {
                    radius: r0,
                    u_domain: u0,
                    v_domain: v0,
                    ..
                },
                SurfaceRecord::Cylinder {
                    radius: r1,
                    u_domain: u1,
                    v_domain: v1,
                    ..
                },
            ) => assert_eq!((r0, u0, v0), (r1, u1, v1), "{name}"),
            (
                SurfaceRecord::Cone {
                    radius: r0,
                    half_angle: h0,
                    u_domain: u0,
                    v_domain: v0,
                    ..
                },
                SurfaceRecord::Cone {
                    radius: r1,
                    half_angle: h1,
                    u_domain: u1,
                    v_domain: v1,
                    ..
                },
            ) => assert_eq!((r0, h0, u0, v0), (r1, h1, u1, v1), "{name}"),
            (
                SurfaceRecord::NurbsSurface {
                    u_knots: ku0,
                    v_knots: kv0,
                    weights: w0,
                    control_points: p0,
                },
                SurfaceRecord::NurbsSurface {
                    u_knots: ku1,
                    v_knots: kv1,
                    weights: w1,
                    control_points: p1,
                },
            ) => {
                assert_eq!((ku0, kv0, w0), (ku1, kv1, w1), "{name}");
                for (a, b) in p0.iter().zip(&p1) {
                    // M = |Q1 origin| 37.4 + the point's terms (at most
                    // 6+6+6 = 18 here) = 55.4 <= 60.
                    assert_within(arr(*b), arr(t.apply_point(*a).unwrap()), 32.0, 60.0, name);
                }
            }
            _ => panic!("{name}: record variant changed"),
        }
    }
}

#[test]
fn a_moved_surface_round_trips_through_its_record() {
    let t = q1();
    for (name, s) in surfaces() {
        let moved = s.moved(&t).unwrap();
        let rebuilt = SurfaceRecord::of(&*moved).unwrap().build(tol()).unwrap();
        assert_eq!(
            (rebuilt.u_domain(), rebuilt.v_domain()),
            (moved.u_domain(), moved.v_domain()),
            "{name}"
        );
        let (ud, vd) = (s.u_domain(), s.v_domain());
        for (fu, fv) in [(0.0, 0.0), (0.3, 0.7), (1.0, 1.0)] {
            let (u, v) = (ud.start() + fu * ud.length(), vd.start() + fv * vd.length());
            // Two computed images of one point: 64 EPS M (spec section 3).
            // M = |Q1 origin| 37.4 + shape terms (plane 3.7 + 10 + 15,
            // cylinder 3.7 + 6.5 + 9, cone 3.7 + 2 r_max 7.3 + 3,
            // patch 10.4) <= 80.
            assert_within(
                arr(rebuilt.evaluate(u, v).unwrap()),
                arr(moved.evaluate(u, v).unwrap()),
                64.0,
                80.0,
                name,
            );
        }
    }
}

#[test]
fn an_integer_cube_move_gives_exact_plane_record_data() {
    let t = xf([10.0, 20.0, 30.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    let plane = Plane::new(
        frame([1.0, 2.0, 3.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        range(-1.0, 1.0),
        range(-1.0, 1.0),
        tol(),
    )
    .unwrap();
    match SurfaceRecord::of(&*plane.moved(&t).unwrap()).unwrap() {
        SurfaceRecord::Plane { frame, .. } => {
            assert_eq!(arr(frame.origin), [8.0, 21.0, 33.0]);
            assert_eq!(
                [frame.x_axis.x, frame.x_axis.y, frame.x_axis.z],
                [0.0, 1.0, 0.0]
            );
        }
        other => panic!("not a plane record: {other:?}"),
    }
}
