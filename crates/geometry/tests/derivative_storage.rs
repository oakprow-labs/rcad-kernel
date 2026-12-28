//! Low orders are kept without a list on the heap. What is read back is what
//! the list held, at each order to both sides of that.

use rcad_geometry::{
    Curve2Derivatives, CurveDerivatives, Point2, Point3, SurfaceDerivatives, Vector2, Vector3,
};

const POINT: Point3 = Point3::new(1.0, 2.0, 3.0);
const POINT_2: Point2 = Point2::new(1.0, 2.0);

fn along(k: usize) -> Vector3 {
    Vector3::new(k as f64, -0.0, 0.5)
}

fn along_2(k: usize) -> Vector2 {
    Vector2::new(k as f64, -0.0)
}

/// The partials in the order that `from_fn` is documented to hold them.
fn partials(order: usize) -> Vec<(usize, usize)> {
    (1..=order)
        .flat_map(|total| (0..=total).map(move |j| (total - j, j)))
        .collect()
}

fn mixed(i: usize, j: usize) -> Vector3 {
    Vector3::new(i as f64, j as f64, -0.0)
}

#[test]
fn a_curve_gives_back_each_derivative_of_its_order_and_no_other() {
    for order in 0..=4 {
        let mut asked = Vec::new();
        let found = CurveDerivatives::from_fn(POINT, order, |k| {
            asked.push(k);
            along(k)
        })
        .unwrap();
        let mut asked_2 = Vec::new();
        let found_2 = Curve2Derivatives::from_fn(POINT_2, order, |k| {
            asked_2.push(k);
            along_2(k)
        })
        .unwrap();
        let wanted: Vec<_> = (1..=order).collect();
        assert_eq!(asked, wanted);
        assert_eq!(asked_2, wanted);
        for k in 0..=6 {
            let has = (1..=order).contains(&k);
            assert_eq!(found.get(k), has.then(|| along(k)), "{order} {k}");
            assert_eq!(found_2.get(k), has.then(|| along_2(k)), "{order} {k}");
        }
        assert_eq!(found.point(), POINT);
        assert_eq!(found_2.point(), POINT_2);
    }
}

#[test]
fn a_surface_gives_back_each_partial_of_its_order_and_no_other() {
    for order in 0..=4 {
        let mut asked = Vec::new();
        let found = SurfaceDerivatives::from_fn(POINT, order, |i, j| {
            asked.push((i, j));
            mixed(i, j)
        })
        .unwrap();
        assert_eq!(asked, partials(order));
        for (i, j) in (0..=5).flat_map(|i| (0..=5).map(move |j| (i, j))) {
            let has = i + j >= 1 && i + j <= order;
            assert_eq!(found.get(i, j), has.then(|| mixed(i, j)), "{order} {i} {j}");
        }
        assert_eq!(found.point(), POINT);
    }
}

#[test]
fn derivatives_are_equal_only_at_one_order_with_every_vector_equal() {
    for order in 0..=4 {
        let curve = |other: usize| {
            CurveDerivatives::from_fn(POINT, order, |k| along(k + usize::from(k == other))).unwrap()
        };
        let curve_2 = |other: usize| {
            Curve2Derivatives::from_fn(POINT_2, order, |k| along_2(k + usize::from(k == other)))
                .unwrap()
        };
        let surface = |other: usize| {
            let mut at = 0;
            SurfaceDerivatives::from_fn(POINT, order, |i, j| {
                at += 1;
                mixed(i, j + usize::from(at == other))
            })
            .unwrap()
        };
        assert_eq!(curve(0), curve(0).clone());
        assert_eq!(curve_2(0), curve_2(0).clone());
        assert_eq!(surface(0), surface(0).clone());
        for other in 1..=order {
            assert_ne!(curve(0), curve(other));
            assert_ne!(curve_2(0), curve_2(other));
        }
        for other in 1..=partials(order).len() {
            assert_ne!(surface(0), surface(other));
        }
        let longer = CurveDerivatives::from_fn(POINT, order + 1, along).unwrap();
        assert_ne!(curve(0), longer);
    }
}

#[test]
fn derivatives_print_their_vectors_as_one_list() {
    for order in 0..=4 {
        let vectors: Vec<_> = (1..=order).map(along).collect();
        let found = CurveDerivatives::from_fn(POINT, order, along).unwrap();
        let wanted = format!("CurveDerivatives {{ point: {POINT:?}, vectors: {vectors:?} }}");
        assert_eq!(format!("{found:?}"), wanted);

        let vectors: Vec<_> = (1..=order).map(along_2).collect();
        let found = Curve2Derivatives::from_fn(POINT_2, order, along_2).unwrap();
        let wanted = format!("Curve2Derivatives {{ point: {POINT_2:?}, vectors: {vectors:?} }}");
        assert_eq!(format!("{found:?}"), wanted);

        let vectors: Vec<_> = partials(order).iter().map(|&(i, j)| mixed(i, j)).collect();
        let found = SurfaceDerivatives::from_fn(POINT, order, mixed).unwrap();
        let wanted = format!(
            "SurfaceDerivatives {{ point: {POINT:?}, order: {order}, vectors: {vectors:?} }}"
        );
        assert_eq!(format!("{found:?}"), wanted);
    }
}
