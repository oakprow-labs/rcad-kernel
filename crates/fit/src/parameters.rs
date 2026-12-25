use crate::FitError;
use geometry::{Point2, Point3};

/// How data points are given parameters before a fit: each step between
/// consecutive points counts as its length raised to an exponent `a` in
/// `[0, 1]`, and the running sums are divided by the total.
///
/// `a = 0` counts every step the same (uniform), `a = 1/2` is centripetal
/// (Lee, 1989), and `a = 1` is chord length. Smaller exponents shorten long
/// steps relative to short ones. The default is centripetal.
///
/// No exponent keeps the curve of [`interpolate_curve`](crate::interpolate_curve)
/// between its points where the spacing is uneven. With centripetal parameters it
/// nearly stops at two points that are very close together.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Parameterization {
    exponent: f64,
}

impl Default for Parameterization {
    fn default() -> Self {
        Self::CENTRIPETAL
    }
}

impl Parameterization {
    /// Every step counts the same: exponent 0.
    pub const UNIFORM: Self = Self { exponent: 0.0 };
    /// The square root of each step's length: exponent 1/2. The default.
    pub const CENTRIPETAL: Self = Self { exponent: 0.5 };
    /// Each step's length: exponent 1.
    pub const CHORD_LENGTH: Self = Self { exponent: 1.0 };

    /// A parameterization with exponent `a`, which must satisfy
    /// `0 <= a <= 1`; both ends are included, and `-0.0` counts as 0.
    pub fn new(exponent: f64) -> Result<Self, FitError> {
        if (0.0..=1.0).contains(&exponent) {
            Ok(Self { exponent })
        } else {
            Err(FitError::InvalidExponent { exponent })
        }
    }

    pub fn exponent(&self) -> f64 {
        self.exponent
    }

    /// Parameters for points in model space: the first is exactly 0, the
    /// last exactly 1, and each is strictly greater than the one before.
    ///
    /// Fails, in this order, with fewer than two points, a coordinate that is
    /// not finite, a point equal to the one before it (`-0.0` equals `0.0`),
    /// a distance or total that overflows, or a step so small beside the
    /// total that two parameters come out equal.
    pub fn parameters(&self, points: &[Point3]) -> Result<Vec<f64>, FitError> {
        let finite = |p: &Point3| p.x.is_finite() && p.y.is_finite() && p.z.is_finite();
        self.weighted_parameters(points, finite, distance)
    }

    /// Parameters for points in a surface's `(u, v)` space, as
    /// [`parameters`](Self::parameters) does for model space. Distances are
    /// taken in `(u, v)` as given, so they mean what the surface's units
    /// make them mean.
    pub fn parameters_2d(&self, points: &[Point2]) -> Result<Vec<f64>, FitError> {
        let finite = |p: &Point2| p.u.is_finite() && p.v.is_finite();
        let distance = |a: &Point2, b: &Point2| (b.u - a.u).hypot(b.v - a.v);
        self.weighted_parameters(points, finite, distance)
    }

    /// Parameters from the distance between each pair of neighbours, weighed
    /// and normalised as [`parameters`](Self::parameters) does: one parameter
    /// more than there are distances, the first exactly 0, the last exactly 1,
    /// each strictly greater than the one before.
    ///
    /// Fails, in this order, with no distances (`TooFewPoints { count: 1 }`);
    /// then for each distance in turn with one that is NaN or negative
    /// (`InvalidDistance`), zero or `-0.0` (`RepeatedPoint` at the point after
    /// it) or infinite (`Overflow`); then a total that overflows, or a step so
    /// small beside the total that two parameters come out equal.
    pub fn parameters_from_distances(&self, distances: &[f64]) -> Result<Vec<f64>, FitError> {
        if distances.is_empty() {
            return Err(FitError::TooFewPoints { count: 1 });
        }
        // Running sums of the weighted steps; sums[0] = 0.
        let mut sums = Vec::with_capacity(distances.len() + 1);
        sums.push(0.0);
        let mut total = 0.0;
        for (i, &d) in distances.iter().enumerate() {
            if d.is_nan() || d < 0.0 {
                return Err(FitError::InvalidDistance { index: i });
            }
            if d == 0.0 {
                return Err(FitError::RepeatedPoint { index: i + 1 });
            }
            if !d.is_finite() {
                return Err(FitError::Overflow);
            }
            total += self.weigh(d);
            sums.push(total);
        }
        if !total.is_finite() {
            return Err(FitError::Overflow);
        }
        let last = sums.len() - 1;
        let mut out = Vec::with_capacity(sums.len());
        for (i, s) in sums.into_iter().enumerate() {
            let t = if i == last { 1.0 } else { s / total };
            if let Some(&prev) = out.last()
                && t <= prev
            {
                return Err(FitError::CoincidentParameters { index: i });
            }
            out.push(t);
        }
        Ok(out)
    }

    /// The shared work for points: check them, measure each step, and hand
    /// the distances on.
    fn weighted_parameters<P: PartialEq>(
        &self,
        points: &[P],
        finite: impl Fn(&P) -> bool,
        distance: impl Fn(&P, &P) -> f64,
    ) -> Result<Vec<f64>, FitError> {
        if points.len() < 2 {
            return Err(FitError::TooFewPoints {
                count: points.len(),
            });
        }
        if let Some(index) = points.iter().position(|p| !finite(p)) {
            return Err(FitError::NonFinitePoint { index });
        }
        let distances: Vec<f64> = points.windows(2).map(|w| distance(&w[0], &w[1])).collect();
        self.parameters_from_distances(&distances)
    }

    /// `d` raised to the exponent, positive for any positive `d`. The
    /// presets are computed exactly or correctly rounded rather than by
    /// `powf`.
    pub(crate) fn weigh(&self, d: f64) -> f64 {
        let a = self.exponent;
        if a == 0.0 {
            1.0
        } else if a == 0.5 {
            d.sqrt()
        } else if a == 1.0 {
            d
        } else {
            d.powf(a)
        }
    }
}

pub(crate) fn distance(a: &Point3, b: &Point3) -> f64 {
    (b.x - a.x).hypot(b.y - a.y).hypot(b.z - a.z)
}
