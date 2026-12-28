//! B-spline and NURBS curves and surfaces: knot vectors, de Boor evaluation,
//! rational derivatives, and the basis-function values that fitting needs.
//!
//! [`KnotVector`] checks and indexes a clamped knot list. [`NurbsCurve`] is a
//! rational curve in model space and implements [`geometry::Curve`];
//! [`NurbsCurve2`] is one in a surface's parameter space, a p-curve, and
//! implements [`geometry::Curve2`]. The two are separate types over one
//! private core, so neither can pass for the other. Points come from de
//! Boor's algorithm; basis functions come from
//! [`KnotVector::basis_functions`] and are never used to evaluate a point.
//!
//! On either curve type, `insert_knot` adds a knot and leaves the shape alone,
//! `split` cuts the curve in two, and `restrict` keeps the part over a range.
//! `remove_knot` takes copies of a knot out again, as many as keep the curve
//! within a given distance, and reports a bound on the change.
//! `elevate_degree` raises the degree by one and leaves the shape alone, with a
//! bound on the change.
//! A curve has no domain apart from its knots: a piece is a clamped curve over
//! its own range, at the original's parameters. `from_unclamped` takes knots
//! that are not clamped, such as uniform and periodic ones, and returns the
//! clamped curve with the same shape.
//!
//! [`NurbsSurface`] is a rational tensor-product surface in model space, with
//! its own degree and knots in each parameter. It implements
//! [`geometry::Surface`]: points by de Boor's algorithm in `v` and then in
//! `u`, every mixed partial, and the unit normal. `insert_knot_u` and
//! `insert_knot_v` add a knot in one parameter and leave the shape alone, and
//! `curve_at_u` and `curve_at_v` give the [`NurbsCurve`] at a constant
//! parameter.
//!
//! [`NurbsCurve::from_line`] and [`NurbsCurve::from_circle`] turn the analytic
//! shapes into splines. A circle's spline has the circle's points and domain,
//! but its parameter is not the angle: [`AngleMap`] gives one from the other.
//! [`NurbsCurve::from_line_on_plane`] and [`NurbsCurve::from_circle_on_plane`]
//! also give the p-curve on a plane, at the same parameter.
//!
//! `reversed` turns a curve round on its own domain, `join` makes one curve of
//! two that meet end to start, and `with_start` moves the start of a closed
//! curve.
//!
//! `find_creases` finds the breaks of a curve where the two sides meet at a
//! sharp angle, and `split_at_creases` cuts the curve there.
//! `find_surface_creases` does the same for the `u` and `v` breaks of a
//! surface, by the angle between the normals on the two sides; `split_at_u`
//! and `split_at_v` cut a surface in two, and its `split_at_creases` cuts it
//! along every crease.
//!
//! `derivative_bounds`, on either curve type, gives numbers at least as large
//! as the length of every derivative up to order 4, over the whole domain and on
//! both sides of every break, from the control points alone. On a surface it does
//! the same for every partial derivative, up to order 4 in each parameter.
//!
//! Through the traits, every distinct interior knot is a break, with
//! one-sided derivatives on either side of it, and derivatives are given to
//! [`geometry::MAX_DERIVATIVE_ORDER`]. Evaluation errors arrive as
//! [`NurbsError`] from the inherent methods and as
//! [`geometry::GeometryError`] through the traits, with the same parameter
//! and domain.
//!
//! ```
//! use geometry::Point3;
//! use rcad_nurbs::{KnotVector, NurbsCurve};
//!
//! // A quarter of the unit circle: a rational quadratic.
//! let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])?;
//! let curve = NurbsCurve::new(
//!     knots,
//!     vec![
//!         Point3::new(1.0, 0.0, 0.0),
//!         Point3::new(1.0, 1.0, 0.0),
//!         Point3::new(0.0, 1.0, 0.0),
//!     ],
//!     vec![1.0, std::f64::consts::FRAC_1_SQRT_2, 1.0],
//! )?;
//! let p = curve.point_at(0.5)?;
//! assert!((p.x.hypot(p.y) - 1.0).abs() < 1e-15);
//! # Ok::<(), rcad_nurbs::NurbsError>(())
//! ```

mod analytic;
mod angle_map;
mod bounds;
mod chord_area;
mod crease;
mod curve;
mod curve2;
mod deboor;
mod elevate;
mod error;
mod insert;
mod join;
mod knots;
mod nearest_point;
mod nearest_point_surface;
mod rational_area;
mod remove;
mod restrict;
mod reverse;
mod shared;
mod surface;
mod surface_split;
mod wide;
mod with_start;

pub use angle_map::AngleMap;
pub use crease::{
    CREASE_SAMPLES_PER_SPAN, Crease, CreaseError, SurfaceCrease, SurfaceCreases, SurfaceDirection,
    angle_between, break_angle, find_creases, find_surface_creases,
};
pub use curve::NurbsCurve;
pub use curve2::NurbsCurve2;
pub use elevate::DegreeElevation;
pub use error::NurbsError;
pub use knots::{BasisValues, KnotVector, MAX_DEGREE, MAX_KNOT};
pub use remove::KnotRemoval;
pub use surface::NurbsSurface;
