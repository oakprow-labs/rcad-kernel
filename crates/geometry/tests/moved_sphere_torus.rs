//! Behavioural tests for `Surface::moved` on `Sphere` and `Torus`, which
//! landed on dev after G1 part 3 was cut. Bounds are spec section 3: a moved
//! point is within `32 EPS M` of the transformed point, with
//! `M = |t.origin| + size of the shape`, and a moved unit vector within
//! `16 EPS`. Every comparison is `<=`.

use numeric::Tolerance;
use rcad_geometry::{
    Frame, GeometryError, ParameterRange, Point3, RigidTransform, Sphere, Surface, Torus, Vector3,
};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

const EPS: f64 = f64::EPSILON;

fn tol() -> Tolerance {
    Tolerance::default()
}
fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vector3::new(z[0], z[1], z[2]),
        Vector3::new(x[0], x[1], x[2]),
        tol(),
    )
    .unwrap()
}
fn range(a: f64, b: f64) -> ParameterRange {
    ParameterRange::new(a, b).unwrap()
}
fn q1() -> RigidTransform {
    RigidTransform::new(frame([10.0, 20.0, 30.0], [1.0, 2.0, 2.0], [2.0, 1.0, -2.0]))
}
fn tilted() -> Frame {
    frame([1.0, -2.0, 3.0], [1.0, 2.0, 3.0], [-3.0, 1.0, 0.5])
}
fn dist(a: Point3, b: Point3) -> f64 {
    ((a.x - b.x).powi(2) + (a.y - b.y).powi(2) + (a.z - b.z).powi(2)).sqrt()
}
fn vdist(a: Vector3, b: Vector3) -> f64 {
    ((a.x - b.x).powi(2) + (a.y - b.y).powi(2) + (a.z - b.z).powi(2)).sqrt()
}

fn sphere() -> Sphere {
    Sphere::new(
        tilted(),
        3.0,
        range(0.0, TAU),
        range(-FRAC_PI_2, FRAC_PI_2),
        tol(),
    )
    .unwrap()
}
fn torus() -> Torus {
    Torus::new(tilted(), 5.0, 2.0, range(0.0, TAU), range(-PI, PI), tol()).unwrap()
}

/// Interior samples, away from the sphere's poles.
const UV: [(f64, f64); 4] = [(0.0, 0.0), (0.7, 1.3), (2.5, -1.2), (5.9, 0.4)];

/// `|origin of tilted| + the shape's reach from its centre`, rounded up.
const SIZE: f64 = 4.0 + 7.0;

fn assert_moves_like_its_points(s: &dyn Surface) {
    let t = q1();
    let m = s.moved(&t).unwrap();
    let bound = 32.0 * EPS * (37.5 + SIZE);
    for (u, v) in UV {
        let want = t.apply_point(s.evaluate(u, v).unwrap()).unwrap();
        let d = dist(m.evaluate(u, v).unwrap(), want);
        assert!(d <= bound, "point at ({u}, {v}): {d:e} > {bound:e}");
        let want = t.apply_vector(s.normal(u, v).unwrap()).unwrap();
        let d = vdist(m.normal(u, v).unwrap(), want);
        assert!(d <= 16.0 * EPS, "normal at ({u}, {v}): {d:e}");
    }
    assert_eq!((m.u_domain(), m.v_domain()), (s.u_domain(), s.v_domain()));
    assert_eq!((m.u_breaks(), m.v_breaks()), (s.u_breaks(), s.v_breaks()));
}

#[test]
fn moved_sphere_points_and_normals_follow_the_transform() {
    assert_moves_like_its_points(&sphere());
}

#[test]
fn moved_torus_points_and_normals_follow_the_transform() {
    assert_moves_like_its_points(&torus());
}

#[test]
fn moved_sphere_is_a_sphere_with_the_same_radius_and_a_moved_frame() {
    let s = sphere();
    let t = q1();
    let m = s.moved(&t).unwrap();
    let g = m.as_any().downcast_ref::<Sphere>().unwrap();
    assert_eq!(g.radius(), s.radius());
    assert_eq!(*g.frame(), t.apply_frame(s.frame()).unwrap());
}

#[test]
fn moved_torus_is_a_torus_with_the_same_radii_and_a_moved_frame() {
    let s = torus();
    let t = q1();
    let m = s.moved(&t).unwrap();
    let g = m.as_any().downcast_ref::<Torus>().unwrap();
    assert_eq!(
        (g.major_radius(), g.minor_radius()),
        (s.major_radius(), s.minor_radius())
    );
    assert_eq!(*g.frame(), t.apply_frame(s.frame()).unwrap());
    for v in [0.0, 1.0, 3.0] {
        assert_eq!(g.axis_distance(v), s.axis_distance(v));
    }
}

#[test]
fn moved_sphere_normal_is_undefined_at_the_same_pole_parameters() {
    // The sphere stores the linear tolerance for its undefined normal; the
    // move copies it, so the moved sphere answers as the original does at
    // the poles and across the band round them.
    let s = sphere();
    let m = s.moved(&q1()).unwrap();
    for v in [FRAC_PI_2, -FRAC_PI_2] {
        assert!(matches!(
            s.normal(1.0, v),
            Err(GeometryError::UndefinedNormal { .. })
        ));
        assert_eq!(m.normal(1.0, v).err(), s.normal(1.0, v).err());
    }
    for i in 0..=20 {
        let v = FRAC_PI_2 - 1e-6 * f64::from(i);
        assert_eq!(
            m.normal(0.3, v).is_ok(),
            s.normal(0.3, v).is_ok(),
            "v = {v}"
        );
    }
}
