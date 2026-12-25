//! The p-curve of an intersection curve on one of its surfaces, and its 3D
//! error.

use fit::FitError;
use geometry::{Curve, Curve2, GeometryError, Surface};
use numeric::Tolerance;
use std::sync::Arc;

#[cfg(test)]
mod tests;

/// A p-curve and an upper bound, in millimetres, on `|S(p(t)) - C(t)|`.
pub(crate) struct Pcurve {
    pub(crate) curve: Arc<dyn Curve2 + Send + Sync>,
    pub(crate) error: f64,
}

/// Why there is no p-curve.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum PcurveError {
    /// The closed form is further than the tolerance from the curve.
    OffSurface { error: f64 },
    /// The fit failed.
    Fit(FitError),
    /// Evaluating a shape failed.
    Geometry(GeometryError),
}

impl From<FitError> for PcurveError {
    fn from(error: FitError) -> Self {
        Self::Fit(error)
    }
}

impl From<GeometryError> for PcurveError {
    fn from(error: GeometryError) -> Self {
        Self::Geometry(error)
    }
}

/// How far in radians a path may start before a cylinder's domain and still be
/// taken to start in it.
const ANGLE_SLACK: f64 = 1e-9;

/// A closed form's bound of at most this is rounding, and is reported as 0.
fn without_rounding(_bound: f64, _size: f64) -> f64 {
    f64::NAN
}

/// The p-curve of `curve` on the plane or cylinder `surface`, with an error of
/// at most `tolerance.linear()`.
pub(crate) fn intersection_pcurve(
    _curve: &dyn Curve,
    _surface: &dyn Surface,
    _tolerance: Tolerance,
) -> Result<Pcurve, PcurveError> {
    Err(FitError::UnsupportedCurve.into())
}
