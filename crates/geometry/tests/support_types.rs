//! Behavioural tests for the value types the `Curve` and `Surface`
//! signatures are written in terms of.

use rcad_geometry::{
    BoundingBox, CurveDerivatives, GeometryError, MAX_DERIVATIVE_ORDER, ParameterRange, Point3,
    Side, SurfaceDerivatives, Vector3,
};

mod vector {
    use super::*;

    #[test]
    fn point_difference_points_from_right_to_left() {
        let d = Point3::new(4.0, 6.0, 8.0) - Point3::new(1.0, 2.0, 3.0);
        assert_eq!(d, Vector3::new(3.0, 4.0, 5.0));
    }

    #[test]
    fn difference_and_scaling_are_componentwise() {
        let v = Vector3::new(1.0, -2.0, 3.0);
        assert_eq!(
            v - Vector3::new(1.0, 1.0, 1.0),
            Vector3::new(0.0, -3.0, 2.0)
        );
        assert_eq!(v * 2.0, Vector3::new(2.0, -4.0, 6.0));
    }

    #[test]
    fn displacement_adds_to_points_and_vectors() {
        let v = Vector3::new(1.0, -2.0, 3.0);
        assert_eq!(Point3::new(1.0, 1.0, 1.0) + v, Point3::new(2.0, -1.0, 4.0));
        assert_eq!(Point3::new(1.0, 1.0, 1.0) - v, Point3::new(0.0, 3.0, -2.0));
        assert_eq!(v + v, Vector3::new(2.0, -4.0, 6.0));
    }

    // Only the direction matters, so magnitudes whose squares overflow or
    // underflow still normalize.
    #[test]
    fn normalized_is_unit_length_at_any_magnitude() {
        let smallest = f64::MIN_POSITIVE * f64::EPSILON;
        for scale in [1.0, 1e-200, 1e200, smallest, f64::MAX] {
            for axis in [
                Vector3::new(1.0, 0.0, 0.0),
                Vector3::new(0.0, 1.0, 0.0),
                Vector3::new(0.0, 0.0, 1.0),
            ] {
                assert_eq!((axis * scale).normalized(), Ok(axis), "{scale}");
                assert_eq!((axis * -scale).normalized(), Ok(axis * -1.0), "{scale}");
            }
        }
        let n = Vector3::new(f64::MAX, f64::MAX, 0.0).normalized().unwrap();
        assert!((n.length() - 1.0).abs() < 1e-15);
        let n = Vector3::new(2e200, 3e200, 6e200).normalized().unwrap();
        assert!((n - Vector3::new(2.0, 3.0, 6.0) * (1.0 / 7.0)).length() < 1e-15);
    }

    #[test]
    fn zero_and_non_finite_vectors_have_no_direction() {
        for bad in [0.0, f64::NAN, f64::INFINITY] {
            for v in [
                Vector3::new(bad, 0.0, 0.0),
                Vector3::new(0.0, bad, 0.0),
                Vector3::new(0.0, 0.0, bad),
            ] {
                assert_eq!(v.normalized(), Err(GeometryError::InvalidDirection));
            }
        }
        assert!(Vector3::new(1.0, f64::NAN, 0.0).normalized().is_err());
    }

    #[test]
    fn cross_is_right_handed() {
        let x = Vector3::new(1.0, 0.0, 0.0);
        let y = Vector3::new(0.0, 1.0, 0.0);
        let z = Vector3::new(0.0, 0.0, 1.0);
        assert_eq!(x.cross(y), z);
        assert_eq!(y.cross(z), x);
        assert_eq!(z.cross(x), y);
        assert_eq!(y.cross(x), z * -1.0);
    }

    // The squares in a naive length overflow above about 1e154 and flush to
    // zero below about 1e-162; the length itself must not.
    #[test]
    fn length_is_right_at_every_magnitude() {
        for scale in [1e300, 1e200, 1e160, 1.0, 1e-160, 1e-200, 1e-300] {
            let v = Vector3::new(3.0 * scale, 0.0, 4.0 * scale);
            let ratio = v.length() / (5.0 * scale);
            assert!((ratio - 1.0).abs() < 1e-15, "{scale}: {ratio}");
        }
        let smallest = f64::MIN_POSITIVE * f64::EPSILON;
        assert_eq!(Vector3::new(0.0, smallest, 0.0).length(), smallest);
        assert_eq!(Vector3::new(f64::MAX, 0.0, 0.0).length(), f64::MAX);
        assert_eq!(Vector3::ZERO.length(), 0.0);
    }

    #[test]
    fn length_is_infinite_only_when_it_exceeds_the_largest_f64() {
        let half = Vector3::new(f64::MAX / 2.0, f64::MAX / 2.0, 0.0);
        assert!(half.length().is_finite(), "{}", half.length());
        let full = Vector3::new(f64::MAX, f64::MAX, 0.0);
        assert_eq!(full.length(), f64::INFINITY);
    }

    #[test]
    fn dot_and_length() {
        let v = Vector3::new(2.0, 3.0, 6.0);
        assert_eq!(v.dot(Vector3::new(1.0, 10.0, 100.0)), 632.0);
        assert_eq!(v.length(), 7.0);
    }
}

mod parameter_range {
    use super::*;

    #[test]
    fn keeps_its_own_bounds_rather_than_normalizing() {
        let r = ParameterRange::new(-2.0, 5.0).unwrap();
        assert_eq!((r.start(), r.end()), (-2.0, 5.0));
    }

    #[test]
    fn length_is_end_minus_start() {
        assert_eq!(ParameterRange::new(-2.0, 5.0).unwrap().length(), 7.0);
    }

    #[test]
    fn rejects_empty_and_reversed() {
        assert!(ParameterRange::new(1.0, 1.0).is_err());
        let (start, end) = (2.0, 1.0);
        assert_eq!(
            ParameterRange::new(start, end),
            Err(GeometryError::InvalidParameterRange { start, end })
        );
        assert!(ParameterRange::new(1.0, 1.0_f64.next_down()).is_err());
        assert!(ParameterRange::new(1.0, 1.0_f64.next_up()).is_ok());
    }

    #[test]
    fn rejects_non_finite_bounds() {
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(ParameterRange::new(bad, 1.0).is_err(), "start={bad}");
            assert!(ParameterRange::new(0.0, bad).is_err(), "end={bad}");
        }
    }

    // Closed at both ends, and exact: one ULP outside is outside.
    #[test]
    fn check_is_closed_and_exact() {
        let r = ParameterRange::new(1.0, 2.0).unwrap();
        for inside in [1.0, 1.0_f64.next_up(), 2.0_f64.next_down(), 2.0] {
            assert_eq!(r.check(inside), Ok(()), "{inside}");
        }
        for outside in [1.0_f64.next_down(), 2.0_f64.next_up()] {
            assert_eq!(
                r.check(outside),
                Err(GeometryError::ParameterOutOfDomain {
                    parameter: outside,
                    domain: r
                })
            );
        }
    }

    #[test]
    fn check_rejects_non_finite_parameters() {
        let r = ParameterRange::new(0.0, 1.0).unwrap();
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(r.check(bad).is_err(), "{bad}");
        }
    }
}

mod bounding_box {
    use super::*;

    #[test]
    fn sorts_corners_per_axis() {
        let b = BoundingBox::from_corners(Point3::new(1.0, -2.0, 3.0), Point3::new(-1.0, 2.0, 0.0))
            .unwrap();
        assert_eq!(b.min(), Point3::new(-1.0, -2.0, 0.0));
        assert_eq!(b.max(), Point3::new(1.0, 2.0, 3.0));
    }

    // An axis-aligned plane or line has zero extent along some axis.
    #[test]
    fn may_be_flat() {
        let p = Point3::new(1.0, 2.0, 3.0);
        let b = BoundingBox::from_corners(p, p).unwrap();
        assert!(b.contains(p));
    }

    #[test]
    fn union_takes_the_outermost_side_per_axis() {
        let corners = |a, b| BoundingBox::from_corners(a, b).unwrap();
        let a = corners(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 5.0, 1.0));
        let b = corners(Point3::new(-1.0, 1.0, 2.0), Point3::new(0.5, 2.0, 3.0));
        let expected = corners(Point3::new(-1.0, 0.0, 0.0), Point3::new(1.0, 5.0, 3.0));
        assert_eq!(a.union(b), expected);
        assert_eq!(b.union(a), expected);
    }

    #[test]
    fn rejects_non_finite_corners_on_any_axis() {
        let origin = Point3::new(0.0, 0.0, 0.0);
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            for p in [
                Point3::new(bad, 0.0, 0.0),
                Point3::new(0.0, bad, 0.0),
                Point3::new(0.0, 0.0, bad),
            ] {
                let error = Err(GeometryError::NonFiniteBoundingBox);
                assert_eq!(BoundingBox::from_corners(p, origin), error, "{p:?}");
                assert_eq!(BoundingBox::from_corners(origin, p), error, "{p:?}");
            }
        }
    }

    #[test]
    fn contains_is_closed_and_exact_on_every_axis() {
        let b = BoundingBox::from_corners(Point3::new(1.0, 1.0, 1.0), Point3::new(2.0, 2.0, 2.0))
            .unwrap();
        assert!(b.contains(b.min()));
        assert!(b.contains(b.max()));
        for outside in [1.0_f64.next_down(), 2.0_f64.next_up(), f64::NAN] {
            assert!(!b.contains(Point3::new(outside, 1.5, 1.5)), "x={outside}");
            assert!(!b.contains(Point3::new(1.5, outside, 1.5)), "y={outside}");
            assert!(!b.contains(Point3::new(1.5, 1.5, outside)), "z={outside}");
        }
    }
}

mod derivatives {
    use super::*;

    const P: Point3 = Point3::new(7.0, 8.0, 9.0);

    #[test]
    fn curve_orders_run_from_one_to_order() {
        let mut calls = Vec::new();
        let d = CurveDerivatives::from_fn(P, 2, |k| {
            calls.push(k);
            Vector3::new(k as f64, 0.0, 0.0)
        })
        .unwrap();
        assert_eq!(calls, [1, 2], "ascending, for recurrences");
        assert_eq!(d.point(), P);
        assert_eq!(d.get(0), None);
        assert_eq!(d.get(1), Some(Vector3::new(1.0, 0.0, 0.0)));
        assert_eq!(d.get(2), Some(Vector3::new(2.0, 0.0, 0.0)));
        assert_eq!(d.get(3), None);
    }

    // Order zero is the position, which is a point and not a vector.
    #[test]
    fn order_zero_is_only_available_as_the_point() {
        let c = CurveDerivatives::from_fn(P, 0, |_| unreachable!()).unwrap();
        assert_eq!((c.point(), c.get(0), c.get(1)), (P, None, None));
        let s = SurfaceDerivatives::from_fn(P, 0, |_, _| unreachable!()).unwrap();
        assert_eq!((s.point(), s.get(0, 0), s.get(1, 0)), (P, None, None));
    }

    // Every (i, j) must come back from its own slot, for all i + j <= order
    // and nothing beyond.
    #[test]
    fn surface_holds_every_partial_up_to_total_order() {
        let order = 4;
        let d = SurfaceDerivatives::from_fn(P, order, |i, j| Vector3::new(i as f64, j as f64, 0.0))
            .unwrap();
        assert_eq!(d.point(), P);
        for i in 0..=order + 1 {
            for j in 0..=order + 1 {
                let expected = (1..=order)
                    .contains(&(i + j))
                    .then(|| Vector3::new(i as f64, j as f64, 0.0));
                assert_eq!(d.get(i, j), expected, "i={i}, j={j}");
            }
        }
    }

    #[test]
    fn order_is_capped_before_anything_is_computed() {
        let zero = Vector3::ZERO;
        let max = MAX_DERIVATIVE_ORDER;
        for order in [max - 1, max] {
            let c = CurveDerivatives::from_fn(P, order, |_| zero).unwrap();
            assert_eq!((c.get(order), c.get(order + 1)), (Some(zero), None));
            let s = SurfaceDerivatives::from_fn(P, order, |_, _| zero).unwrap();
            assert_eq!((s.get(0, order), s.get(1, order)), (Some(zero), None));
        }
        for requested in [max + 1, usize::MAX] {
            let error = GeometryError::UnsupportedDerivativeOrder { requested, max };
            let c = CurveDerivatives::from_fn(P, requested, |_| unreachable!());
            assert_eq!(c, Err(error));
            let s = SurfaceDerivatives::from_fn(P, requested, |_, _| unreachable!());
            assert_eq!(s, Err(error));
        }
    }

    #[test]
    fn absurd_indices_are_absent_rather_than_overflowing() {
        let d = SurfaceDerivatives::from_fn(P, 2, |_, _| Vector3::new(0.0, 0.0, 0.0)).unwrap();
        let max = usize::MAX;
        for (i, j) in [(max, max), (max, 2), (max, 1), (max, 0), (max - 1, 0)] {
            assert_eq!(d.get(i, j), None, "({i}, {j})");
        }
    }
}

// Only messages with more than one value in them, where a swap would mislead.
#[test]
fn error_messages_put_each_value_in_its_place() {
    let domain = ParameterRange::new(1.0, 2.0).unwrap();
    for (error, message) in [
        (
            GeometryError::InvalidParameterRange {
                start: 2.0,
                end: 1.0,
            },
            "parameter range [2, 1] must be finite with start < end",
        ),
        (
            GeometryError::ParameterOutOfDomain {
                parameter: 3.0,
                domain,
            },
            "parameter 3 is outside the domain [1, 2]",
        ),
        (
            GeometryError::UnsupportedDerivativeOrder {
                requested: 3,
                max: 2,
            },
            "derivative order 3 requested, at most 2 supported",
        ),
        (
            GeometryError::UndefinedNormal { u: 1.0, v: 0.5 },
            "surface normal is undefined at (1, 0.5)",
        ),
        (
            GeometryError::ExceedsFullTurn { domain },
            "angular domain [1, 2] is longer than a full turn",
        ),
        (
            GeometryError::SideOutOfDomain {
                parameter: 3.0,
                side: Side::After,
            },
            "the After side of parameter 3 is outside the domain",
        ),
        (
            GeometryError::SideOutOfDomain {
                parameter: 1.5,
                side: Side::Before,
            },
            "the Before side of parameter 1.5 is outside the domain",
        ),
        (
            GeometryError::UndefinedTangent { parameter: 0.5 },
            "tangent is undefined at parameter 0.5",
        ),
    ] {
        assert_eq!(error.to_string(), message);
    }
}
