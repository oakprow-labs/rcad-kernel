//! Two throwaway implementors covering what the kernel's own primitives do
//! not yet: a curve with torsion, a degenerate boundary, and a limited
//! derivative order.

use rcad_geometry::{
    BoundingBox, Curve, CurveDerivatives, GeometryError, ParameterRange, Point3, Surface,
    SurfaceDerivatives, Vector3,
};
use shape_checks::{check_curve, check_surface};
use std::f64::consts::{FRAC_PI_2, TAU};

/// `(cos u, sin u, u)` for `u` in `[0, 2π]`: non-zero at every order.
struct Helix;

impl Curve for Helix {
    fn moved(
        &self,
        _: &rcad_geometry::RigidTransform,
    ) -> Result<std::sync::Arc<dyn rcad_geometry::Curve + Send + Sync>, rcad_geometry::GeometryError>
    {
        unimplemented!("not moved in this test")
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn domain(&self) -> ParameterRange {
        ParameterRange::new(0.0, TAU).unwrap()
    }

    fn evaluate(&self, u: f64) -> Result<Point3, GeometryError> {
        self.domain().check(u)?;
        Ok(Point3::new(u.cos(), u.sin(), u))
    }

    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        let point = self.evaluate(u)?;
        CurveDerivatives::from_fn(point, order, |k| {
            let phase = u + k as f64 * FRAC_PI_2;
            Vector3::new(phase.cos(), phase.sin(), if k == 1 { 1.0 } else { 0.0 })
        })
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        BoundingBox::from_corners(Point3::new(-1.0, -1.0, 0.0), Point3::new(1.0, 1.0, TAU))
    }

    fn restricted(
        &self,
        _: rcad_geometry::ParameterRange,
        _: numeric::Tolerance,
    ) -> Result<std::sync::Arc<dyn Curve + Send + Sync>, rcad_geometry::GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

/// `(v cos u, v sin u, v)` for `u` in `[0, 2π]`, `v` in `[0, 1]`: the
/// `v = 0` boundary collapses to an apex. Stops at the minimum order, 2.
struct Cone;

impl Surface for Cone {
    fn moved(
        &self,
        _: &rcad_geometry::RigidTransform,
    ) -> Result<
        std::sync::Arc<dyn rcad_geometry::Surface + Send + Sync>,
        rcad_geometry::GeometryError,
    > {
        unimplemented!("not moved in this test")
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn u_domain(&self) -> ParameterRange {
        ParameterRange::new(0.0, TAU).unwrap()
    }

    fn v_domain(&self) -> ParameterRange {
        ParameterRange::new(0.0, 1.0).unwrap()
    }

    fn evaluate(&self, u: f64, v: f64) -> Result<Point3, GeometryError> {
        self.u_domain().check(u)?;
        self.v_domain().check(v)?;
        Ok(Point3::new(v * u.cos(), v * u.sin(), v))
    }

    fn derivatives(
        &self,
        u: f64,
        v: f64,
        order: usize,
    ) -> Result<SurfaceDerivatives, GeometryError> {
        let point = self.evaluate(u, v)?;
        if order > 2 {
            return Err(GeometryError::UnsupportedDerivativeOrder {
                requested: order,
                max: 2,
            });
        }
        let (sin, cos) = u.sin_cos();
        SurfaceDerivatives::from_fn(point, order, |i, j| match (i, j) {
            (1, 0) => Vector3::new(-v * sin, v * cos, 0.0),
            (0, 1) => Vector3::new(cos, sin, 1.0),
            (2, 0) => Vector3::new(-v * cos, -v * sin, 0.0),
            (1, 1) => Vector3::new(-sin, cos, 0.0),
            _ => Vector3::new(0.0, 0.0, 0.0),
        })
    }

    fn normal(&self, u: f64, v: f64) -> Result<Vector3, GeometryError> {
        self.evaluate(u, v)?;
        if v == 0.0 {
            return Err(GeometryError::UndefinedNormal { u, v });
        }
        Ok(Vector3::new(u.cos(), u.sin(), -1.0) * 0.5_f64.sqrt())
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        BoundingBox::from_corners(Point3::new(-1.0, -1.0, 0.0), Point3::new(1.0, 1.0, 1.0))
    }
}

#[test]
fn helix_meets_the_curve_contract() {
    check_curve(&Helix, 4, 0.01);
}

#[test]
fn cone_meets_the_surface_contract() {
    check_surface(&Cone, 2, 0.01);
}

#[test]
fn degenerate_boundary_has_a_point_but_no_normal() {
    assert_eq!(Cone.evaluate(1.0, 0.0), Ok(Point3::new(0.0, 0.0, 0.0)));
    assert!(Cone.derivatives(1.0, 0.0, 2).is_ok());
    assert_eq!(
        Cone.normal(1.0, 0.0),
        Err(GeometryError::UndefinedNormal { u: 1.0, v: 0.0 })
    );
}

#[test]
fn order_above_an_implementors_maximum_is_an_error() {
    assert_eq!(
        Cone.derivatives(1.0, 0.5, 3),
        Err(GeometryError::UnsupportedDerivativeOrder {
            requested: 3,
            max: 2
        })
    );
}
