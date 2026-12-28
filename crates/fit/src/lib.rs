//! Fitting splines to points: interpolation and least-squares approximation.
//!
//! Evaluation in `nurbs` answers "given a curve, where is it"; this crate
//! answers "given points, what curve". It builds on `nurbs`'s knot vectors
//! and basis values and keeps its own tolerance, [`FitTolerance`].
//!
//! To fit a curve, give the points parameters, then either pass through
//! every point or come as near to them as given knots allow:
//!
//! - [`Parameterization`] gives data points their parameters, by a
//!   caller-chosen exponent between uniform and chord length, defaulting to
//!   centripetal.
//! - [`interpolate_curve`] and [`interpolate_curve_2d`] give the curve of a
//!   chosen degree through every point, with optional derivatives at its
//!   ends. [`interpolation_knots`] makes the knots they use.
//! - [`interpolate_curve_local`] and [`interpolate_curve_local_2d`] also pass
//!   through every point, and stay within a quarter of the distance between two
//!   neighbours from the line between them, however uneven the spacing.
//! - [`least_squares_curve`] and [`least_squares_curve_2d`] give the curve
//!   on given knots that is nearest to the points. At each end, an
//!   [`EndCondition`] can fix the position and any number of derivatives up
//!   to the degree.
//! - [`approximate_curve`] and [`approximate_curve_2d`] choose the knots too:
//!   they add knots where the curve is worst until it is within a
//!   [`FitTolerance`] of every point, or say what was reached.
//!   [`approximate_curves_shared`] does it for several curves on the same
//!   knots, and [`curve_sag_bound`] bounds how far a curve is from its data
//!   between the points.
//!
//! For a surface, [`grid_parameters`] gives a grid of points its parameters in
//! both directions, and [`least_squares_surface`] gives the surface on given
//! knots that is nearest to the points. [`approximate_surface`] chooses the
//! knots too, adding them in the direction that needs them until the surface is
//! within a [`FitTolerance`] of every point. Both keep a side of the grid that is
//! one point, such as a pole.
//!
//! For an edge on a surface, [`fit_pcurve`] fits a p-curve at the edge's own
//! parameter, with a bound on how far it is from the edge in space.
//! [`pcurve_error_bound`] gives such a bound for a p-curve from elsewhere.
//!
//! [`interpolate_control_points`], [`least_squares_control_points`] and
//! [`least_squares_surface_control_points`] do the same for rows of any number
//! of coordinates, such as weighted points. The last keeps no side.
//! Beneath them are:
//!
//! - [`BandedLeastSquares`] solves the banded least-squares systems a fit
//!   makes, by Givens QR, and refuses a nearly singular one.
//! - [`check_schoenberg_whitney`] says whether a set of parameters can
//!   determine a spline on given knots, and if not, which basis function
//!   has no data.
//!
//! ```
//! use rcad_fit::{Parameterization, interpolate_curve};
//! use geometry::Point3;
//!
//! let points = [
//!     Point3::new(0.0, 0.0, 0.0),
//!     Point3::new(1.0, 0.0, 0.0),
//!     Point3::new(1.0, 4.0, 0.0),
//!     Point3::new(2.0, 4.0, 0.0),
//!     Point3::new(2.0, 4.0, 4.0),
//! ];
//! // Centripetal: steps of 1 and 4 count as 1 and 2.
//! let t = Parameterization::default().parameters(&points)?;
//! assert_eq!(t, vec![0.0, 1.0 / 6.0, 0.5, 4.0 / 6.0, 1.0]);
//!
//! // The cubic through all five, with nothing prescribed at the ends.
//! let curve = interpolate_curve(3, &t, &points, &[], &[])?;
//! let p = curve.point_at(t[2])?;
//! assert!((p.x - 1.0).abs() < 1e-11 && (p.y - 4.0).abs() < 1e-11 && p.z.abs() < 1e-11);
//! # Ok::<(), rcad_fit::FitError>(())
//! ```
//!
//! ```
//! use rcad_fit::{ApproximationLimits, EndCondition, FitTolerance, approximate_curve};
//! use geometry::Point3;
//!
//! // Nine points on two sides of a triangle take one knot, at the corner.
//! let t: Vec<f64> = (0..9).map(|i| i as f64 / 8.0).collect();
//! let points: Vec<Point3> = t
//!     .iter()
//!     .map(|&x| Point3::new(x, (x - 0.5).abs(), 0.0))
//!     .collect();
//! let limits = ApproximationLimits {
//!     tolerance: FitTolerance::new(1e-9)?,
//!     max_interior_knots: 4,
//! };
//! let free = EndCondition::Free;
//! let fit = approximate_curve(1, &t, &points, free, free, limits)?;
//! assert_eq!(fit.curve.knots().as_slice(), &[0.0, 0.0, 0.5, 1.0, 1.0]);
//! assert!(fit.max_residual <= 1e-9);
//! # Ok::<(), rcad_fit::FitError>(())
//! ```

mod approximation;
mod error;
mod grid;
mod interpolation;
mod least_squares;
mod local_interpolation;
mod parameters;
mod pcurve_bound;
mod pcurve_fit;
mod pcurve_map;
mod sag;
mod schoenberg_whitney;
mod shared_knots;
mod solver;
mod surface_approximation;
mod tolerance;

pub use approximation::{
    ApproximationLimits, CurveApproximation, CurveApproximation2, RowApproximation, RowSet,
    StopReason, approximate_control_points, approximate_curve, approximate_curve_2d,
};
pub use error::FitError;
pub use grid::{
    Direction, GridParameters, ParameterFault, grid_parameters, least_squares_surface,
    least_squares_surface_control_points,
};
pub use interpolation::{
    INTERPOLATION_RESIDUAL_MAX, interpolate_control_points, interpolate_curve,
    interpolate_curve_2d, interpolation_knots,
};
pub use least_squares::{
    EndCondition, least_squares_control_points, least_squares_curve, least_squares_curve_2d,
};
pub use local_interpolation::{interpolate_curve_local, interpolate_curve_local_2d};
pub use parameters::Parameterization;
pub use pcurve_bound::pcurve_error_bound;
pub use pcurve_fit::{PcurveFit, PcurveLimits, fit_pcurve};
pub use sag::{curve_sag_bound, curve_sag_bound_2d};
pub use schoenberg_whitney::check_schoenberg_whitney;
pub use shared_knots::{
    PointSet2, PointSet3, SharedApproximation, SharedCurves, SharedCurves2,
    approximate_curves_shared, approximate_curves_shared_2d, approximate_shared_control_points,
};
pub use solver::{BandedLeastSquares, RANK_RATIO_MIN, Solution};
pub use surface_approximation::{
    GridApproximation, SurfaceApproximation, SurfaceLimits, approximate_surface,
    approximate_surface_control_points,
};
pub use tolerance::FitTolerance;
