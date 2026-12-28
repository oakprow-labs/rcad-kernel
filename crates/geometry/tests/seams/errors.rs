//! The errors, in their order, and that an error changes nothing.

use super::fixtures::*;
use numeric::Tolerance;
use rcad_geometry::{GeometryError, LoopPcurve, Plane, Point2, SeamError, place_loops};

fn plane() -> Plane {
    let r = range(-10.0, 10.0);
    Plane::new(world(), r, r, Tolerance::default()).unwrap()
}

fn one_loop(case: Case) -> Vec<Vec<LoopPcurve>> {
    vec![case.patch(0.0, 1.0, -0.25, 0.0)]
}

#[test]
fn a_surface_that_is_not_periodic_is_refused_before_anything_is_read() {
    let mut loops = one_loop(CASES[0]);
    let given = loops.clone();
    for with_loops in [true, false] {
        let mut empty: Vec<Vec<LoopPcurve>> = Vec::new();
        let mut points = vec![Point2::new(f64::NAN, 0.0)];
        let l = if with_loops { &mut loops } else { &mut empty };
        let r = place_loops(&plane(), l, &mut points, Tolerance::default());
        assert_eq!(r, Err(SeamError::NotPeriodic));
    }
    assert_eq!(loops, given);
}

#[test]
fn no_edges_is_refused_even_with_points_and_before_a_bad_point() {
    for case in CASES {
        for loops in [Vec::new(), vec![Vec::new()], vec![Vec::new(), Vec::new()]] {
            let mut loops: Vec<Vec<LoopPcurve>> = loops;
            let mut points = vec![Point2::new(0.0, 0.0), Point2::new(f64::NAN, 0.0)];
            assert_eq!(
                case.place(&mut loops, &mut points, Tolerance::default()),
                Err(SeamError::NoEdges),
                "{case:?}"
            );
        }
    }
}

#[test]
fn a_point_that_is_not_finite_is_refused_and_nothing_is_moved() {
    for case in CASES {
        for bad in [
            Point2::new(f64::NAN, 0.0),
            Point2::new(0.0, f64::INFINITY),
            Point2::new(f64::NEG_INFINITY, 1.0),
        ] {
            let mut loops = one_loop(case);
            loops.push(case.window(40.0, 40.25, -0.2, 0.0));
            let given = loops.clone();
            let mut points = vec![Point2::new(30.0, 30.0), bad];
            let given_points = points.clone();
            let r = case.place(&mut loops, &mut points, Tolerance::default());
            assert_eq!(
                r,
                Err(SeamError::Geometry(GeometryError::NonFinitePoint)),
                "{case:?}"
            );
            assert_eq!(loops, given, "{case:?}");
            assert_eq!(points.len(), given_points.len());
            assert_eq!(points[0], given_points[0], "{case:?}");
        }
    }
}

#[test]
fn a_face_no_wider_than_the_linear_tolerance_over_the_axis_is_refused_and_one_wider_is_not() {
    let rows = [
        (
            Case {
                shape: Shape::Cone,
                dir: Dir::U,
            },
            CONE_RADIUS,
        ),
        (
            Case {
                shape: Shape::Sphere,
                dir: Dir::U,
            },
            SPHERE_RADIUS,
        ),
    ];
    for (case, rmax) in rows {
        let mut loops = vec![case.patch(0.0, 1.0, -0.25, 0.0)];
        let given = loops.clone();
        let at = case.place(&mut loops, &mut [], tol(rmax));
        assert_eq!(
            at,
            Err(SeamError::Geometry(GeometryError::ExtentBelowTolerance {
                extent: rmax
            })),
            "{case:?}: rmax equal to the tolerance"
        );
        assert_eq!(loops, given, "{case:?}: nothing moved");
        let over = case.place(&mut loops, &mut [], tol(below(rmax)));
        assert!(
            over.is_ok(),
            "{case:?}: rmax just above the tolerance: {over:?}"
        );
    }
}

#[test]
fn a_cone_face_below_its_apex_is_judged_by_its_largest_signed_radius() {
    // From the apex (about v = -3.66) down, the radius is negative: a face
    // there has no positive radius at all.
    let case = Case {
        shape: Shape::Cone,
        dir: Dir::U,
    };
    let mut loops = vec![case.patch(0.0, 1.0, -9.0, -5.0)];
    let r = case.place(&mut loops, &mut [], Tolerance::default());
    assert!(
        matches!(r, Err(SeamError::Geometry(GeometryError::ExtentBelowTolerance { extent })) if extent < 0.0),
        "{r:?}"
    );
}

#[test]
fn a_loop_pcurve_keeps_its_parts_and_the_error_prints() {
    let line = one_loop(CASES[0])[0][0].pcurve;
    let p = LoopPcurve::new(line, false);
    assert_eq!((p.pcurve, p.forwards), (line, false));
    for e in [
        SeamError::NotPeriodic,
        SeamError::NoEdges,
        SeamError::Geometry(GeometryError::NonFinitePoint),
    ] {
        assert!(!e.to_string().is_empty());
    }
    let source = std::error::Error::source(&SeamError::Geometry(GeometryError::NonFinitePoint));
    assert!(source.is_some());
    assert!(std::error::Error::source(&SeamError::NoEdges).is_none());
}
