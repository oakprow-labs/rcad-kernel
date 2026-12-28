//! The checks probe each end of a domain exactly. `start + (end - start)` can
//! round to the number after `end`, which a correct surface refuses.

use numeric::Tolerance;
use rcad_geometry::{Frame, ParameterRange, Plane, Point3, Vector3};

#[test]
fn a_plane_whose_domain_end_is_rounded_past_passes() {
    let (start, end) = (-1.0_f64, 0.3_f64);
    assert!(start + (end - start) > end, "the case no longer rounds up");
    let tol = Tolerance::default();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tol,
    )
    .unwrap();
    let range = ParameterRange::new(start, end).unwrap();
    let plane = Plane::new(frame, range, range, tol).unwrap();
    assert_eq!(shape_checks::surface_fault(&plane, 2, 1e-9), None);
}
