//! The checks that every `Surface` must pass, on surfaces with breaks and with
//! a pole, at very different sizes and parameter scales.

use super::fixtures::*;
use geometry::{
    BoundingBox, GeometryError, ParameterRange, Point3, Side, Surface, SurfaceDerivatives, Vector3,
};
use rcad_nurbs::NurbsSurface;
use shape_checks::surface_fault;
use std::any::Any;
use std::f64::consts::FRAC_PI_2;

/// A quarter of a polar cap, from latitude 0.2 to the pole.
fn cap(size: f64, param: f64) -> NurbsSurface {
    let (arc, wu) = arc_parts(FRAC_PI_2);
    let half = (FRAC_PI_2 - 0.2) / 2.0;
    let profile = [
        (0.2_f64.cos(), 0.2_f64.sin()),
        (half.tan(), 1.0),
        (0.0, 1.0),
    ];
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for ((x, y), wu) in arc.into_iter().zip(wu) {
        for ((c, z), wv) in profile.into_iter().zip([1.0, half.cos(), 1.0]) {
            points.push(Point3::new(size * c * x, size * c * y, size * z));
            weights.push(wu * wv);
        }
    }
    let k = || piece(2, (0.0, param));
    NurbsSurface::new(k(), k(), points, weights).unwrap()
}

// One test for each size, since they are slow and run in parallel.
macro_rules! sizes {
    ($($name:ident: $size:expr, $param:expr, $order:expr;)*) => {$(
        mod $name {
            use super::*;

            #[test]
            fn a_free_form_surface_passes() {
                let s = net($size, $param);
                assert_eq!(surface_fault(&s, $order, 4.0 * $size), None);
            }

            #[test]
            fn a_polar_cap_passes() {
                assert_eq!(surface_fault(&cap($size, $param), 3, $size), None);
            }
        }
    )*};
}

sizes! {
    plain: 1.0, 1.0, 3;
    small: 1e-3, 1.0, 2;
    large: 1e4, 1.0, 2;
    short_parameter: 1.0, 1e-3, 2;
    long_parameter: 1.0, 1e3, 2;
    small_with_long_parameter: 1e-3, 1e3, 2;
    large_with_short_parameter: 1e4, 1e-3, 2;
}

// At order 3 the checks refuse a right answer along the equator, where `S_uv`
// is 0 and a difference of it has only rounding to measure.
#[test]
fn an_octant_from_equator_to_pole_passes() {
    let s = arcs(1.0, (FRAC_PI_2, FRAC_PI_2), (0.0, 1.0), (0.0, 1.0));
    assert_eq!(surface_fault(&s, 2, 1.0), None);
}

/// A surface that doesn't list its breaks in one parameter.
struct Unlisted {
    inner: NurbsSurface,
    in_u: bool,
}

impl Surface for Unlisted {
    fn moved(
        &self,
        _: &geometry::RigidTransform,
    ) -> Result<std::sync::Arc<dyn geometry::Surface + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not moved in this test")
    }

    fn u_domain(&self) -> ParameterRange {
        self.inner.u_domain()
    }
    fn v_domain(&self) -> ParameterRange {
        self.inner.v_domain()
    }
    fn evaluate(&self, u: f64, v: f64) -> Result<Point3, GeometryError> {
        self.inner.evaluate(u, v)
    }
    fn derivatives(&self, u: f64, v: f64, n: usize) -> Result<SurfaceDerivatives, GeometryError> {
        self.inner.derivatives(u, v, n)
    }
    fn derivatives_from(
        &self,
        u: f64,
        v: f64,
        n: usize,
        us: Side,
        vs: Side,
    ) -> Result<SurfaceDerivatives, GeometryError> {
        self.inner.derivatives_from(u, v, n, us, vs)
    }
    fn u_breaks(&self) -> Vec<f64> {
        if self.in_u {
            Vec::new()
        } else {
            self.inner.u_breaks()
        }
    }
    fn v_breaks(&self) -> Vec<f64> {
        if self.in_u {
            self.inner.v_breaks()
        } else {
            Vec::new()
        }
    }
    fn normal(&self, u: f64, v: f64) -> Result<Vector3, GeometryError> {
        self.inner.normal(u, v)
    }
    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        self.inner.bounding_box()
    }
    fn as_any(&self) -> &dyn Any {
        self
    }
}

// Both knots are on the checks' sample grid, which this needs.
#[test]
fn a_break_that_is_not_listed_is_found() {
    for (size, param) in [(1.0, 1.0), (1e-3, 1.0), (1e4, 1.0), (1.0, 1e-3)] {
        for in_u in [true, false] {
            let inner = net(size, param);
            let fault = surface_fault(&Unlisted { inner, in_u }, 2, 4.0 * size);
            let fault = fault.expect("a fault");
            assert!(fault.contains("where"), "not a wrong slope: {fault}");
        }
    }
}

// By hand from the net's formula: the largest `x` is at (5, 1), the largest `y`
// at (0, 3), and the largest `z` at (1, 2) and others. A size of -1 turns the
// net around, so that the least coordinates are not all 0.
#[test]
fn the_box_is_the_box_of_the_control_points() {
    let far = Point3::new(10.75, 9.25, 4.0);
    for size in [1.0, -1.0] {
        let far = Point3::new(size * far.x, size * far.y, size * far.z);
        let want = BoundingBox::from_corners(Point3::new(0.0, 0.0, 0.0), far);
        assert_eq!(net(size, 1.0).bounding_box(), want);
    }
}

#[test]
fn it_works_as_a_trait_object() {
    let s: Box<dyn Surface> = Box::new(net(1.0, 1.0));
    let corner = s.evaluate(1.5, 0.0).unwrap();
    assert_eq!(corner, Point3::new(10.125, 0.0, 2.5));
    let back = s.as_any().downcast_ref::<NurbsSurface>();
    assert_eq!(back, Some(&net(1.0, 1.0)));
}
