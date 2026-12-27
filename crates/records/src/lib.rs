//! Records: plain data naming a shape, for saving and loading geometry.
//!
//! This crate sits above `geometry`, so a shape cannot name its own record.
//! [`CurveRecord::of`] and its siblings recognise a shape by downcasting it
//! through `as_any()` to the types this crate knows. A shape it does not
//! know has no record. It knows `geometry`'s lines, circles, ellipses, planes,
//! cylinders, cones, tori and spheres, the p-curves `Line2`, `Circle2` and `Ellipse2`, the
//! spline curves and p-curves `NurbsCurve` and `NurbsCurve2`, and the spline
//! surface `NurbsSurface`.
//!
//! With the `serde` feature the records can be saved and loaded. It is off by
//! default, so the crate has no third-party dependency unless it is asked for.
//!
//! A record holds what the shape's constructor takes, not what the shape
//! stores, so building one goes through that constructor and its checks.
//! Nothing is checked when a record is made or read; everything is checked
//! when it is built. Splines and p-curves come back bit for bit. The other
//! shapes come back equal within tolerance, since their constructors normalize
//! a direction or a frame.

use geometry::{
    Circle, Circle2, Cone, Curve, Curve2, Cylinder, Ellipse, Ellipse2, Frame, GeometryError, Line,
    Line2, ParameterRange, Plane, Point2, Point3, Sphere, Surface, Torus, Vector2, Vector3,
    Winding,
};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, NurbsCurve2, NurbsError, NurbsSurface};
use std::fmt;
use std::sync::Arc;

/// Why a record was refused when it was built: the error of the constructor
/// that refused it.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum RecordError {
    /// An analytic shape, a frame or a range.
    Geometry(GeometryError),
    /// A spline: its knots, control points or weights.
    Nurbs(NurbsError),
}

impl fmt::Display for RecordError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Geometry(error) => error.fmt(f),
            Self::Nurbs(error) => error.fmt(f),
        }
    }
}

impl std::error::Error for RecordError {}

impl From<GeometryError> for RecordError {
    fn from(error: GeometryError) -> Self {
        Self::Geometry(error)
    }
}

impl From<NurbsError> for RecordError {
    fn from(error: NurbsError) -> Self {
        Self::Nurbs(error)
    }
}

/// A [`KnotVector`]: its degree and its flat list of knots.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct KnotVectorRecord {
    pub degree: usize,
    /// Every knot, repeated as often as its multiplicity.
    pub values: Vec<f64>,
}

impl KnotVectorRecord {
    fn build(&self) -> Result<KnotVector, NurbsError> {
        KnotVector::new(self.degree, self.values.clone())
    }
}

impl From<&KnotVector> for KnotVectorRecord {
    fn from(knots: &KnotVector) -> Self {
        Self {
            degree: knots.degree(),
            values: knots.as_slice().to_vec(),
        }
    }
}

/// The bounds of a [`ParameterRange`].
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct RangeRecord {
    pub start: f64,
    pub end: f64,
}

impl RangeRecord {
    fn build(self) -> Result<ParameterRange, GeometryError> {
        ParameterRange::new(self.start, self.end)
    }
}

impl From<ParameterRange> for RangeRecord {
    fn from(range: ParameterRange) -> Self {
        Self {
            start: range.start(),
            end: range.end(),
        }
    }
}

/// A [`Frame`], given as [`Frame::new`] takes it: `x_axis` is the hint.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct FrameRecord {
    pub origin: Point3,
    pub z_axis: Vector3,
    pub x_axis: Vector3,
}

impl FrameRecord {
    fn build(self, tolerance: Tolerance) -> Result<Frame, GeometryError> {
        Frame::new(self.origin, self.z_axis, self.x_axis, tolerance)
    }
}

impl From<&Frame> for FrameRecord {
    fn from(frame: &Frame) -> Self {
        Self {
            origin: frame.origin(),
            z_axis: frame.z_axis(),
            x_axis: frame.x_axis(),
        }
    }
}

/// A [`Curve`] this crate can rebuild.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[cfg_attr(feature = "serde", serde(tag = "kind"))]
pub enum CurveRecord {
    Line {
        origin: Point3,
        direction: Vector3,
        domain: RangeRecord,
    },
    Circle {
        frame: FrameRecord,
        radius: f64,
        domain: RangeRecord,
    },
    NurbsCurve {
        knots: KnotVectorRecord,
        control_points: Vec<Point3>,
        weights: Vec<f64>,
    },
    Ellipse {
        frame: FrameRecord,
        x_radius: f64,
        y_radius: f64,
        domain: RangeRecord,
    },
}

impl CurveRecord {
    /// The record of `curve`, or `None` for a curve this crate does not know.
    pub fn of(curve: &dyn Curve) -> Option<Self> {
        let any = curve.as_any();
        if let Some(line) = any.downcast_ref::<Line>() {
            return Some(Self::Line {
                origin: line.origin(),
                direction: line.direction(),
                domain: line.domain().into(),
            });
        }
        if let Some(circle) = any.downcast_ref::<Circle>() {
            return Some(Self::Circle {
                frame: circle.frame().into(),
                radius: circle.radius(),
                domain: circle.domain().into(),
            });
        }
        if let Some(ellipse) = any.downcast_ref::<Ellipse>() {
            return Some(Self::Ellipse {
                frame: ellipse.frame().into(),
                x_radius: ellipse.x_radius(),
                y_radius: ellipse.y_radius(),
                domain: ellipse.domain().into(),
            });
        }
        let spline = any.downcast_ref::<NurbsCurve>()?;
        Some(Self::NurbsCurve {
            knots: spline.knots().into(),
            control_points: spline.control_points().to_vec(),
            weights: spline.weights().to_vec(),
        })
    }

    /// The curve this record names. Fails as its constructor would, with the
    /// constructor's own error inside a [`RecordError`].
    ///
    /// `tolerance` is not used for a spline.
    pub fn build(&self, tolerance: Tolerance) -> Result<Arc<dyn Curve + Send + Sync>, RecordError> {
        Ok(match *self {
            Self::Line {
                origin,
                direction,
                domain,
            } => Arc::new(Line::new(origin, direction, domain.build()?, tolerance)?),
            Self::Circle {
                frame,
                radius,
                domain,
            } => {
                let frame = frame.build(tolerance)?;
                Arc::new(Circle::new(frame, radius, domain.build()?, tolerance)?)
            }
            Self::NurbsCurve {
                ref knots,
                ref control_points,
                ref weights,
            } => {
                let knots = knots.build()?;
                Arc::new(NurbsCurve::new(
                    knots,
                    control_points.clone(),
                    weights.clone(),
                )?)
            }
            Self::Ellipse {
                frame,
                x_radius,
                y_radius,
                domain,
            } => {
                let frame = frame.build(tolerance)?;
                let domain = domain.build()?;
                Arc::new(Ellipse::new(frame, x_radius, y_radius, domain, tolerance)?)
            }
        })
    }
}

/// A [`Surface`] this crate can rebuild.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[cfg_attr(feature = "serde", serde(tag = "kind"))]
pub enum SurfaceRecord {
    Plane {
        frame: FrameRecord,
        u_domain: RangeRecord,
        v_domain: RangeRecord,
    },
    Cylinder {
        frame: FrameRecord,
        radius: f64,
        u_domain: RangeRecord,
        v_domain: RangeRecord,
    },
    /// `control_points` and `weights` are in the order `NurbsSurface::new`
    /// takes: `v` runs fastest.
    NurbsSurface {
        u_knots: KnotVectorRecord,
        v_knots: KnotVectorRecord,
        control_points: Vec<Point3>,
        weights: Vec<f64>,
    },
    Cone {
        frame: FrameRecord,
        /// The radius at `v = 0`.
        radius: f64,
        /// Between the axis and the surface, in radians.
        half_angle: f64,
        u_domain: RangeRecord,
        v_domain: RangeRecord,
    },
    Torus {
        frame: FrameRecord,
        /// The radius of the circle the centre of the tube follows.
        major_radius: f64,
        /// The radius of the tube.
        minor_radius: f64,
        u_domain: RangeRecord,
        v_domain: RangeRecord,
    },
    Sphere {
        /// The origin is the centre; the z axis runs through the poles.
        frame: FrameRecord,
        radius: f64,
        /// The longitude.
        u_domain: RangeRecord,
        /// The latitude, within `-pi/2..=pi/2`.
        v_domain: RangeRecord,
    },
}

impl SurfaceRecord {
    /// The record of `surface`, or `None` for a surface this crate does not
    /// know.
    pub fn of(surface: &dyn Surface) -> Option<Self> {
        let any = surface.as_any();
        if let Some(plane) = any.downcast_ref::<Plane>() {
            return Some(Self::Plane {
                frame: plane.frame().into(),
                u_domain: plane.u_domain().into(),
                v_domain: plane.v_domain().into(),
            });
        }
        if let Some(cylinder) = any.downcast_ref::<Cylinder>() {
            return Some(Self::Cylinder {
                frame: cylinder.frame().into(),
                radius: cylinder.radius(),
                u_domain: cylinder.u_domain().into(),
                v_domain: cylinder.v_domain().into(),
            });
        }
        if let Some(cone) = any.downcast_ref::<Cone>() {
            return Some(Self::Cone {
                frame: cone.frame().into(),
                radius: cone.radius(),
                half_angle: cone.half_angle(),
                u_domain: cone.u_domain().into(),
                v_domain: cone.v_domain().into(),
            });
        }
        if let Some(torus) = any.downcast_ref::<Torus>() {
            return Some(Self::Torus {
                frame: torus.frame().into(),
                major_radius: torus.major_radius(),
                minor_radius: torus.minor_radius(),
                u_domain: torus.u_domain().into(),
                v_domain: torus.v_domain().into(),
            });
        }
        if let Some(sphere) = any.downcast_ref::<Sphere>() {
            return Some(Self::Sphere {
                frame: sphere.frame().into(),
                radius: sphere.radius(),
                u_domain: sphere.u_domain().into(),
                v_domain: sphere.v_domain().into(),
            });
        }
        let spline = any.downcast_ref::<NurbsSurface>()?;
        Some(Self::NurbsSurface {
            u_knots: spline.u_knots().into(),
            v_knots: spline.v_knots().into(),
            control_points: spline.control_points().to_vec(),
            weights: spline.weights().to_vec(),
        })
    }

    /// The surface this record names. Fails as its constructor would, with the
    /// constructor's own error inside a [`RecordError`].
    ///
    /// `tolerance` is not used for a spline.
    pub fn build(
        &self,
        tolerance: Tolerance,
    ) -> Result<Arc<dyn Surface + Send + Sync>, RecordError> {
        Ok(match *self {
            Self::Plane {
                frame,
                u_domain,
                v_domain,
            } => {
                let frame = frame.build(tolerance)?;
                let (u, v) = (u_domain.build()?, v_domain.build()?);
                Arc::new(Plane::new(frame, u, v, tolerance)?)
            }
            Self::Cylinder {
                frame,
                radius,
                u_domain,
                v_domain,
            } => {
                let frame = frame.build(tolerance)?;
                let (u, v) = (u_domain.build()?, v_domain.build()?);
                Arc::new(Cylinder::new(frame, radius, u, v, tolerance)?)
            }
            Self::NurbsSurface {
                ref u_knots,
                ref v_knots,
                ref control_points,
                ref weights,
            } => {
                let (u_knots, v_knots) = (u_knots.build()?, v_knots.build()?);
                Arc::new(NurbsSurface::new(
                    u_knots,
                    v_knots,
                    control_points.clone(),
                    weights.clone(),
                )?)
            }
            Self::Cone {
                frame,
                radius,
                half_angle,
                u_domain,
                v_domain,
            } => {
                let frame = frame.build(tolerance)?;
                let (u, v) = (u_domain.build()?, v_domain.build()?);
                Arc::new(Cone::new(frame, radius, half_angle, u, v, tolerance)?)
            }
            Self::Torus {
                frame,
                major_radius,
                minor_radius,
                u_domain,
                v_domain,
            } => {
                let frame = frame.build(tolerance)?;
                let (u, v) = (u_domain.build()?, v_domain.build()?);
                Arc::new(Torus::new(
                    frame,
                    major_radius,
                    minor_radius,
                    u,
                    v,
                    tolerance,
                )?)
            }
            Self::Sphere {
                frame,
                radius,
                u_domain,
                v_domain,
            } => {
                let frame = frame.build(tolerance)?;
                let (u, v) = (u_domain.build()?, v_domain.build()?);
                Arc::new(Sphere::new(frame, radius, u, v, tolerance)?)
            }
        })
    }
}

/// A [`Curve2`] this crate can rebuild. Its constructors normalize nothing,
/// so it comes back bit for bit.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[cfg_attr(feature = "serde", serde(tag = "kind"))]
pub enum Curve2Record {
    Line2 {
        origin: Point2,
        velocity: Vector2,
        domain: RangeRecord,
    },
    Circle2 {
        centre: Point2,
        start: Vector2,
        winding: Winding,
        domain: RangeRecord,
    },
    NurbsCurve2 {
        knots: KnotVectorRecord,
        control_points: Vec<Point2>,
        weights: Vec<f64>,
    },
    Ellipse2 {
        centre: Point2,
        start: Vector2,
        quarter: Vector2,
        domain: RangeRecord,
    },
}

impl Curve2Record {
    /// The record of `curve`, or `None` for a p-curve this crate does not
    /// know.
    pub fn of(curve: &dyn Curve2) -> Option<Self> {
        let any = curve.as_any();
        if let Some(line) = any.downcast_ref::<Line2>() {
            return Some(Self::Line2 {
                origin: line.origin(),
                velocity: line.velocity(),
                domain: line.domain().into(),
            });
        }
        if let Some(circle) = any.downcast_ref::<Circle2>() {
            return Some(Self::Circle2 {
                centre: circle.centre(),
                start: circle.start(),
                winding: circle.winding(),
                domain: circle.domain().into(),
            });
        }
        if let Some(ellipse) = any.downcast_ref::<Ellipse2>() {
            return Some(Self::Ellipse2 {
                centre: ellipse.centre(),
                start: ellipse.start(),
                quarter: ellipse.quarter(),
                domain: ellipse.domain().into(),
            });
        }
        let spline = any.downcast_ref::<NurbsCurve2>()?;
        Some(Self::NurbsCurve2 {
            knots: spline.knots().into(),
            control_points: spline.control_points().to_vec(),
            weights: spline.weights().to_vec(),
        })
    }

    /// The p-curve this record names. Fails as its constructor would, with the
    /// constructor's own error inside a [`RecordError`]. `tolerance` matters
    /// only to an [`Ellipse2`], whose vectors must not be parallel within it.
    pub fn build(
        &self,
        tolerance: Tolerance,
    ) -> Result<Arc<dyn Curve2 + Send + Sync>, RecordError> {
        Ok(match *self {
            Self::Line2 {
                origin,
                velocity,
                domain,
            } => Arc::new(Line2::new(origin, velocity, domain.build()?)?),
            Self::Circle2 {
                centre,
                start,
                winding,
                domain,
            } => Arc::new(Circle2::new(centre, start, winding, domain.build()?)?),
            Self::NurbsCurve2 {
                ref knots,
                ref control_points,
                ref weights,
            } => {
                let knots = knots.build()?;
                Arc::new(NurbsCurve2::new(
                    knots,
                    control_points.clone(),
                    weights.clone(),
                )?)
            }
            Self::Ellipse2 {
                centre,
                start,
                quarter,
                domain,
            } => {
                let domain = domain.build()?;
                Arc::new(Ellipse2::new(centre, start, quarter, domain, tolerance)?)
            }
        })
    }
}
