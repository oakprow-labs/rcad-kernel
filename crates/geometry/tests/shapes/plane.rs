use super::{custom_tolerance_cases, range, tilted_frame, world_frame};
use numeric::Tolerance;
use rcad_geometry::{BoundingBox, Frame, GeometryError, Plane, Point3, Surface, Vector3};
use shape_checks::check_surface;

#[test]
fn meets_the_surface_contract() {
    let t = Tolerance::default();
    for frame in [tilted_frame(), world_frame()] {
        let p = Plane::new(frame, range(-4.0, 9.0), range(1.0, 3.0), t).unwrap();
        check_surface(&p, 3, 1e-12);
    }
}

#[test]
fn meets_the_surface_contract_at_any_size() {
    let t = Tolerance::default();
    for size in [1e-3, 1e4] {
        let p = Plane::new(
            tilted_frame(),
            range(-size, 2.0 * size),
            range(0.0, size),
            t,
        )
        .unwrap();
        check_surface(&p, 3, 1e-12 * size.max(1.0));
    }
}

#[test]
fn parameters_are_distances_from_the_frame_origin_along_its_axes() {
    let t = Tolerance::default();
    let w = world_frame();
    let origin = Point3::new(10.0, 20.0, 30.0);
    let f = Frame::new(origin, w.z_axis(), w.x_axis(), t).unwrap();
    let p = Plane::new(f, range(-4.0, 9.0), range(1.0, 3.0), t).unwrap();
    assert_eq!(p.evaluate(-4.0, 3.0), Ok(Point3::new(6.0, 23.0, 30.0)));
    assert_eq!(p.normal(-4.0, 3.0), Ok(Vector3::new(0.0, 0.0, 1.0)));
    let expected =
        BoundingBox::from_corners(Point3::new(6.0, 21.0, 30.0), Point3::new(19.0, 23.0, 30.0));
    assert_eq!(p.bounding_box(), expected);
}

#[test]
fn rejects_sides_within_tolerance_of_zero() {
    let t = Tolerance::default();
    let short = t.linear().next_down();
    let side = range(0.0, 1.0);
    let with = |u, v| Plane::new(world_frame(), u, v, t);
    let error = Err(GeometryError::ExtentBelowTolerance { extent: short });
    assert_eq!(with(range(0.0, short), side), error);
    assert_eq!(with(side, range(0.0, short)), error);
    for enough in [t.linear(), t.linear().next_up()] {
        assert!(with(range(0.0, enough), side).is_ok());
        assert!(with(side, range(0.0, enough)).is_ok());
    }
}

#[test]
fn uses_the_callers_linear_tolerance() {
    let side = range(0.0, 1.0);
    for (extent, t, ok) in custom_tolerance_cases() {
        let r = range(0.0, extent);
        assert_eq!(Plane::new(world_frame(), r, side, t).is_ok(), ok);
        assert_eq!(Plane::new(world_frame(), side, r, t).is_ok(), ok);
    }
}
