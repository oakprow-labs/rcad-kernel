//! Evaluating from `Side::Before` at the domain's first knot, where nothing
//! lies before: through the `Curve` and `Curve2` traits it is refused with
//! `SideOutOfDomain`, never an index before the knot vector, and just above
//! the first knot `Before` is the first piece. The span search's own guard for
//! the first knot cannot be reached from here, since the side is checked
//! first; an inline test in `knots.rs` covers it.

use geometry::{Curve, Curve2, GeometryError, Point2, Point3, Side};
use rcad_nurbs::{KnotVector, NurbsCurve, NurbsCurve2};

/// Clamped knots of `degree` from `start`, with interior knots after it.
fn knots(degree: usize, start: f64, interior: &[f64], end: f64) -> KnotVector {
    let mut k = vec![start; degree + 1];
    k.extend_from_slice(interior);
    k.extend(vec![end; degree + 1]);
    KnotVector::new(degree, k).unwrap()
}

fn curve(degree: usize, start: f64, interior: &[f64], end: f64) -> NurbsCurve {
    let kv = knots(degree, start, interior, end);
    let n = kv.control_point_count();
    let points = (0..n)
        .map(|i| Point3::new(i as f64, (i * i) as f64 - 2.0, 1.0 + i as f64 / 3.0))
        .collect();
    let weights = (0..n).map(|i| 1.0 + i as f64 / 2.0).collect();
    NurbsCurve::new(kv, points, weights).unwrap()
}

#[test]
fn before_at_the_first_knot_is_refused_for_every_start() {
    for degree in 1..=5 {
        for (start, interior, end) in [
            (0.0, vec![], 1.0),
            (0.0, vec![0.5], 1.0),
            (-3.0, vec![-1.0, 2.0], 4.0),
            (2.0, vec![2.5, 3.0], 5.0),
            (1000.0, vec![1000.5], 1001.0),
        ] {
            let c = curve(degree, start, &interior, end);
            for order in [0, 1, 3] {
                assert_eq!(
                    c.derivatives_from(start, order, Side::Before).err(),
                    Some(GeometryError::SideOutOfDomain {
                        parameter: start,
                        side: Side::Before
                    }),
                    "degree {degree} start {start} order {order}"
                );
            }
            // From the right, and by default, the first knot is fine.
            let after = c.derivatives_from(start, 3, Side::After).unwrap();
            assert_eq!(c.derivatives(start, 3).unwrap().get(1), after.get(1));
            // The same, one step above the knot, from the left.
            let u = start.next_up();
            let before = c.derivatives_from(u, 3, Side::Before).unwrap();
            let right = c.derivatives_from(u, 3, Side::After).unwrap();
            assert_eq!(before.point(), right.point());
            for k in 1..=3 {
                assert_eq!(before.get(k), right.get(k), "degree {degree} order {k}");
            }
        }
    }
}

#[test]
fn p_curves_refuse_before_at_the_first_knot_too() {
    for degree in 1..=4 {
        let kv = knots(degree, -1.5, &[0.0], 2.0);
        let n = kv.control_point_count();
        let points: Vec<Point2> = (0..n)
            .map(|i| Point2::new(i as f64, (i * i) as f64))
            .collect();
        let c = NurbsCurve2::new(kv, points, vec![1.0; n]).unwrap();
        assert_eq!(
            c.derivatives_from(-1.5, 2, Side::Before).err(),
            Some(GeometryError::SideOutOfDomain {
                parameter: -1.5,
                side: Side::Before
            })
        );
        let u = (-1.5f64).next_up();
        let before = c.derivatives_from(u, 2, Side::Before).unwrap();
        let after = c.derivatives_from(u, 2, Side::After).unwrap();
        assert_eq!(before.point(), after.point());
        assert_eq!(before.get(1), after.get(1));
        assert_eq!(before.get(2), after.get(2));
    }
}
