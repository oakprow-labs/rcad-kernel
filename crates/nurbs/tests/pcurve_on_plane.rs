//! Task S5: the plane's map applied to any spline curve, public so that
//! phase 4's caps and the booleans use the same one.
//!
//! The p-curve keeps the curve's knots and weights, and its control points are
//! the curve's in the plane's x and y axes. The map is affine, so the two
//! agree at every parameter. A control point must be strictly nearer the plane
//! than the linear tolerance (`<`), else `NurbsError::NotOnPlane`.

use geometry::{Frame, Point2, Point3, Vector3};
use numeric::Tolerance;
use rcad_nurbs::{KnotVector, NurbsCurve, NurbsError};

fn frame(origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let [ox, oy, oz] = origin;
    Frame::new(
        Point3::new(ox, oy, oz),
        Vector3::new(z[0], z[1], z[2]),
        Vector3::new(x[0], x[1], x[2]),
        Tolerance::default(),
    )
    .unwrap()
}

fn curve(degree: usize, knots: &[f64], points: &[[f64; 3]], weights: &[f64]) -> NurbsCurve {
    NurbsCurve::new(
        KnotVector::new(degree, knots.to_vec()).unwrap(),
        points
            .iter()
            .map(|p| Point3::new(p[0], p[1], p[2]))
            .collect(),
        weights.to_vec(),
    )
    .unwrap()
}

fn cubic(points: [[f64; 3]; 4]) -> NurbsCurve {
    curve(
        3,
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        &points,
        &[1.0; 4],
    )
}

#[test]
fn the_xy_plane_gives_the_control_points_x_and_y_with_knots_and_weights_kept() {
    let spline = cubic([
        [0.0, 0.0, 0.0],
        [1.0, 2.0, 0.0],
        [3.0, 2.0, 0.0],
        [4.0, 0.0, 0.0],
    ]);
    let xy = frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let pcurve = spline.pcurve_on_plane(&xy, Tolerance::default()).unwrap();
    assert_eq!(pcurve.knots(), spline.knots());
    assert_eq!(pcurve.weights(), spline.weights());
    assert_eq!(
        pcurve.control_points(),
        [
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 2.0),
            Point2::new(3.0, 2.0),
            Point2::new(4.0, 0.0)
        ]
    );
}

// The frame's y axis is z cross x, so with x = (0, 1, 0) it is (-1, 0, 0):
// a point (a, b, 3) of the plane z = 3 about (1, 2, 3) has u = b - 2 and
// v = -(a - 1).
#[test]
fn a_shifted_and_turned_plane_maps_each_control_point_by_its_axes() {
    let spline = cubic([
        [1.0, 2.0, 3.0],
        [2.0, 4.0, 3.0],
        [3.0, 2.0, 3.0],
        [0.0, 0.0, 3.0],
    ]);
    let plane = frame([1.0, 2.0, 3.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    let pcurve = spline
        .pcurve_on_plane(&plane, Tolerance::default())
        .unwrap();
    assert_eq!(
        pcurve.control_points(),
        [
            Point2::new(0.0, 0.0),
            Point2::new(2.0, -1.0),
            Point2::new(0.0, -2.0),
            Point2::new(-2.0, 1.0)
        ]
    );
}

#[test]
fn the_curve_and_its_p_curve_agree_at_equal_parameters() {
    let spline = cubic([
        [1.0, 2.0, 3.0],
        [2.0, 4.0, 3.0],
        [3.0, 2.0, 3.0],
        [0.0, 0.0, 3.0],
    ]);
    let plane = frame([1.0, 2.0, 3.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    let pcurve = spline
        .pcurve_on_plane(&plane, Tolerance::default())
        .unwrap();
    for i in 0..=16 {
        let t = f64::from(i) / 16.0;
        let p = spline.point_at(t).unwrap();
        let q = pcurve.point_at(t).unwrap();
        let back = plane.origin() + plane.x_axis() * q.u + plane.y_axis() * q.v;
        assert!(
            (p - back).length() < 1e-14,
            "t = {t}: {p:?} against {back:?}"
        );
    }
}

// Weights (1, 1/2, 1): the point at 1/2 is (P0 + 2 w P1 + P2) / (2 + 2 w),
// which is (0.5, -1/6) here, and the weights are kept bit for bit.
#[test]
fn a_rational_curve_keeps_its_weights_and_agrees_with_its_p_curve() {
    let spline = curve(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[[0.0, 0.0, 0.0], [0.5, -0.5, 0.0], [1.0, 0.0, 0.0]],
        &[1.0, 0.5, 1.0],
    );
    let xy = frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let pcurve = spline.pcurve_on_plane(&xy, Tolerance::default()).unwrap();
    assert_eq!(pcurve.weights(), [1.0, 0.5, 1.0]);
    let mid = pcurve.point_at(0.5).unwrap();
    assert!(
        (mid.u - 0.5).abs() < 1e-15 && (mid.v + 1.0 / 6.0).abs() < 1e-15,
        "{mid:?}"
    );
}

// Every control point is exactly `height` off the plane, so the distance is
// the value written. Powers of two keep the tolerance exact.
#[test]
fn control_points_must_be_strictly_nearer_the_plane_than_the_tolerance() {
    let limit = 2.0_f64.powi(-10);
    let tolerance = Tolerance::new(limit, Tolerance::default().angular()).unwrap();
    let xy = frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let at = |height: f64| {
        cubic([
            [0.0, 0.0, 0.0],
            [1.0, 1.0, height],
            [2.0, 1.0, 0.0],
            [3.0, 0.0, 0.0],
        ])
    };
    for sign in [1.0, -1.0] {
        assert!(
            at(sign * limit.next_down())
                .pcurve_on_plane(&xy, tolerance)
                .is_ok()
        );
        for height in [limit, limit.next_up()] {
            assert_eq!(
                at(sign * height).pcurve_on_plane(&xy, tolerance),
                Err(NurbsError::NotOnPlane {
                    index: 1,
                    distance: height
                })
            );
        }
    }
}

#[test]
fn a_control_point_ten_times_the_tolerance_away_is_refused_at_its_index() {
    let tolerance = Tolerance::default();
    let xy = frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let height = 10.0 * tolerance.linear();
    let spline = cubic([
        [0.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [2.0, 1.0, 0.0],
        [3.0, 0.0, height],
    ]);
    assert_eq!(
        spline.pcurve_on_plane(&xy, tolerance),
        Err(NurbsError::NotOnPlane {
            index: 3,
            distance: height
        })
    );
}
