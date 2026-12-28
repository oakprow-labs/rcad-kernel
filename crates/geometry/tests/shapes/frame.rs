use super::{non_finite_points, tilted_frame};
use numeric::Tolerance;
use rcad_geometry::{Frame, GeometryError, Point3, Vector3};
use shape_checks::ROUNDING;

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);
const X: Vector3 = Vector3::new(1.0, 0.0, 0.0);
const Z: Vector3 = Vector3::new(0.0, 0.0, 1.0);

fn assert_right_handed_orthonormal(f: Frame) {
    let (x, y, z) = (f.x_axis(), f.y_axis(), f.z_axis());
    for (a, b) in [(x, y), (y, z), (z, x)] {
        assert!(a.dot(b).abs() < 1e-15, "{f:?}");
        assert!((a.length() - 1.0).abs() < 1e-15, "{f:?}");
    }
    assert!((x.cross(y) - z).length() < 1e-15, "{f:?}");
}

#[test]
fn keeps_the_z_direction_and_projects_the_x_hint() {
    let hint = Vector3::new(3.0, 0.0, 7.0);
    let origin = Point3::new(1.0, -2.0, 3.0);
    let f = Frame::new(origin, Z * 5.0, hint, Tolerance::default()).unwrap();
    assert_eq!(f.origin(), origin);
    assert_eq!(f.z_axis(), Z);
    assert!((f.x_axis() - X).length() < ROUNDING);
    assert_right_handed_orthonormal(f);
    assert_right_handed_orthonormal(tilted_frame());
}

/// `z` and a vector at `angle` from it, in a plane with no model axis.
fn pair_at(angle: f64) -> (Vector3, Vector3) {
    let f = tilted_frame();
    let hint = f.z_axis() * angle.cos() + f.x_axis() * angle.sin();
    (f.z_axis(), hint)
}

// Projecting a nearly parallel hint cancels most of its digits, which a
// single Gram-Schmidt pass would turn into visibly skewed axes.
#[test]
fn stays_orthonormal_when_the_hint_is_barely_not_parallel() {
    let t = Tolerance::default();
    for angle in [1e-10, 1e-8, 1e-4] {
        let (z, hint) = pair_at(angle);
        assert_right_handed_orthonormal(Frame::new(ORIGIN, z, hint, t).unwrap());
    }
}

#[test]
fn parallel_threshold_is_exclusive() {
    let t = Tolerance::default();
    let with_angle = |a: f64| Frame::new(ORIGIN, Z, Vector3::new(a, 0.0, 1.0), t);
    let threshold = t.angular();
    assert_eq!(
        with_angle(threshold.next_down()),
        Err(GeometryError::ParallelAxes)
    );
    assert!(with_angle(threshold).is_ok());
    assert!(with_angle(threshold.next_up()).is_ok());
}

#[test]
fn uses_the_callers_angular_tolerance() {
    let t = Tolerance::new(1e-5, 0.5).unwrap();
    let with_angle = |a: f64| Frame::new(ORIGIN, Z, Vector3::new(a.sin(), 0.0, a.cos()), t);
    assert_eq!(with_angle(0.49), Err(GeometryError::ParallelAxes));
    assert!(with_angle(0.51).is_ok());
}

// An angular tolerance finer than f64 resolves lets through a hint with
// nothing left after projection. Both inputs are valid directions, so the
// fault is still that they are parallel.
#[test]
fn unresolvably_parallel_axes_are_reported_as_parallel() {
    let t = Tolerance::new(1e-5, 1e-300).unwrap();
    let z = Vector3::new(
        0.6493898383318386,
        -0.6880427525996742,
        -0.24838288421844457,
    );
    let hint = Vector3::new(0.8148267751377892, -0.8633268095138179, -0.311660288782833);
    assert_eq!(
        Frame::new(ORIGIN, z, hint, t),
        Err(GeometryError::ParallelAxes)
    );
}

// Near PI the threshold itself is not representable, so only just under and
// just over are checked on the antiparallel side.
#[test]
fn rejects_parallel_and_antiparallel_hints() {
    let t = Tolerance::default();
    for sign in [1.0, -1.0] {
        let (z, under) = pair_at(t.angular() * 0.5);
        assert_eq!(
            Frame::new(ORIGIN, z, under * sign, t),
            Err(GeometryError::ParallelAxes)
        );
        let (z, over) = pair_at(t.angular() * 1.5);
        assert!(Frame::new(ORIGIN, z, over * sign, t).is_ok());
    }
}

#[test]
fn rejects_unusable_inputs() {
    let t = Tolerance::default();
    let zero = X * 0.0;
    for bad in non_finite_points() {
        assert_eq!(Frame::new(bad, Z, X, t), Err(GeometryError::NonFinitePoint));
    }
    for (z, x) in [(zero, X), (Z, zero)] {
        assert_eq!(
            Frame::new(ORIGIN, z, x, t),
            Err(GeometryError::InvalidDirection)
        );
    }
}
