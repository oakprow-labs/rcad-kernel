//! The point of a spline curve nearest to a point.
//!
//! The distance from `p` to `C(u)` is stationary where `g(u) = C'(u) . (C(u) -
//! p)` is zero, and a local minimum where `g` goes from negative to
//! non-negative. Each knot span is a smooth piece, so `g` is sampled on every
//! span, each such sign change is polished by Newton steps held inside the
//! bracket (bisection takes over wherever a step would leave it), and the
//! knots and the ends of the domain join in where `g` allows a minimum there.

use crate::NurbsCurve;
use geometry::{Curve, CurveNearest, GeometryError, Point3, Side};
use numeric::Tolerance;

/// Samples of `g` per knot span, per degree plus one.
const SAMPLES_PER_DEGREE: usize = 8;

/// The most steps one bracket gets; bisection alone needs under 1100 to
/// separate two adjacent floats, and Newton steps only shorten that.
const MAX_STEPS: usize = 1100;

struct Foot {
    parameter: f64,
    point: Point3,
    distance: f64,
}

fn finite(value: f64) -> Result<f64, GeometryError> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(GeometryError::Overflow)
    }
}

impl NurbsCurve {
    /// The point of the curve nearest to `p`.
    ///
    /// The parameter is in the domain. A foot at a knot or an end of the
    /// domain is returned exactly there, and where a closed curve's foot is
    /// the seam, the start of the domain is returned.
    ///
    /// A curve whose two ends are within the linear tolerance of each other is
    /// closed, and its seam is treated as a knot: the start of the domain is a
    /// candidate only if the distance also rises after it and does not rise
    /// into the end. Where that leaves no candidate, which only an open curve
    /// about as short as the tolerance can, the two ends are the candidates.
    ///
    /// The candidates are every local minimum of the distance on each knot
    /// span, found by sampling the sign of the derivative of the squared
    /// distance on `8 * (degree + 1)` equal steps and polishing each sign
    /// change, together with the knots and the two ends of the domain where
    /// the one-sided derivative allows a minimum (exactly zero counts). The
    /// nearest wins, and equal distances go to the smaller parameter.
    ///
    /// Fails with
    /// - [`GeometryError::NonFinitePoint`] if `p` is not finite;
    /// - [`GeometryError::AmbiguousNearest`] if two feet more than the linear
    ///   tolerance apart are equally near: their distances differ by the
    ///   tolerance or less, exactly the tolerance included. At the centre of
    ///   a spline circle every point is as near, but the answer is then only
    ///   sure to be ambiguous if two minima are found;
    /// - [`GeometryError::Overflow`] if a result is too large for an `f64`,
    ///   or a rational spline's weights leave no sure digits in a derivative.
    pub fn nearest_point(
        &self,
        p: Point3,
        tolerance: Tolerance,
    ) -> Result<CurveNearest, GeometryError> {
        if !p.is_finite() {
            return Err(GeometryError::NonFinitePoint);
        }
        let mut feet = Vec::new();
        let mut distinct = self.knots().as_slice().to_vec();
        distinct.dedup();
        let last = distinct.len() - 1;
        let steps = SAMPLES_PER_DEGREE * (self.degree() + 1);
        // The sign of `g` just after each knot, and just before it.
        let mut after = vec![0.0; distinct.len()];
        let mut before = vec![0.0; distinct.len()];
        for (i, span) in distinct.windows(2).enumerate() {
            let (a, b) = (span[0], span[1]);
            let g_at = |j: usize| -> Result<f64, GeometryError> {
                let u = if j == steps {
                    b
                } else {
                    a + (b - a) * (j as f64 / steps as f64)
                };
                let side = match j {
                    0 => Some(Side::After),
                    j if j == steps => Some(Side::Before),
                    _ => None,
                };
                Ok(self.stationary(u, p, side)?.0)
            };
            let mut previous = g_at(0)?;
            after[i] = previous;
            for j in 1..=steps {
                let g = g_at(j)?;
                if previous < 0.0 && g >= 0.0 {
                    let lo = a + (b - a) * ((j - 1) as f64 / steps as f64);
                    let hi = if j == steps {
                        b
                    } else {
                        a + (b - a) * (j as f64 / steps as f64)
                    };
                    feet.push(self.polish(lo, hi, p)?);
                }
                previous = g;
            }
            before[i + 1] = previous;
        }
        let closed = (self.evaluate(distinct[0])? - self.evaluate(distinct[last])?).length()
            <= tolerance.linear();
        for (i, &u) in distinct.iter().enumerate() {
            if closed && i == last {
                continue;
            }
            let falls_in = if closed && i == 0 {
                before[last] <= 0.0
            } else {
                i == 0 || before[i] <= 0.0
            };
            let rises_out = i == last || after[i] >= 0.0;
            if falls_in && rises_out {
                feet.push(self.foot(u, p)?);
            }
        }
        // Ends within the tolerance also make a short open curve closed, and it
        // may then fall or rise all along.
        if feet.is_empty() {
            feet.push(self.foot(distinct[0], p)?);
            feet.push(self.foot(distinct[last], p)?);
        }
        let best = feet
            .iter()
            .min_by(|a, b| {
                a.distance
                    .total_cmp(&b.distance)
                    .then(a.parameter.total_cmp(&b.parameter))
            })
            .ok_or(GeometryError::Overflow)?;
        let linear = tolerance.linear();
        let tied = feet.iter().any(|f| {
            (f.point - best.point).length() > linear && f.distance - best.distance <= linear
        });
        if tied {
            return Err(GeometryError::AmbiguousNearest { point: p });
        }
        Ok(CurveNearest::new(best.parameter, best.distance))
    }

    fn foot(&self, u: f64, p: Point3) -> Result<Foot, GeometryError> {
        let point = self.evaluate(u)?;
        let distance = finite((point - p).length())?;
        Ok(Foot {
            parameter: u,
            point,
            distance,
        })
    }

    /// `g` and its derivative at `u`; `side` picks a one-sided derivative at
    /// a knot.
    fn stationary(
        &self,
        u: f64,
        p: Point3,
        side: Option<Side>,
    ) -> Result<(f64, f64), GeometryError> {
        let ders = match side {
            Some(side) => self.derivatives_from(u, 2, side)?,
            None => self.derivatives(u, 2)?,
        };
        let missing = GeometryError::UnsupportedDerivativeOrder {
            requested: 2,
            max: 1,
        };
        let first = ders.get(1).ok_or(missing)?;
        let second = ders.get(2).ok_or(missing)?;
        let off = ders.point() - p;
        Ok((
            finite(first.dot(off))?,
            finite(first.dot(first) + second.dot(off))?,
        ))
    }

    /// The root of `g` in `(lo, hi)` given that `g(lo) < 0 <= g(hi)`, by
    /// Newton steps that fall back to bisection whenever one would leave the
    /// bracket or `g` is not increasing. A root that rounds to within a float
    /// of an end of the bracket is no nearer than that end, which wins a tie,
    /// so a foot at a knot comes back exactly there.
    fn polish(&self, lo: f64, hi: f64, p: Point3) -> Result<Foot, GeometryError> {
        let (lo0, hi0) = (lo, hi);
        let (mut lo, mut hi) = (lo, hi);
        let mut u = lo + (hi - lo) / 2.0;
        for _ in 0..MAX_STEPS {
            let (g, slope) = self.stationary(u, p, None)?;
            if g == 0.0 {
                break;
            }
            if g < 0.0 {
                lo = u;
            } else {
                hi = u;
            }
            let newton = u - g / slope;
            let next = if slope > 0.0 && newton > lo && newton < hi {
                newton
            } else {
                lo + (hi - lo) / 2.0
            };
            if next == u || next <= lo || next >= hi {
                break;
            }
            u = next;
        }
        let found = self.foot(u, p)?;
        let (start, end) = (self.foot(lo0, p)?, self.foot(hi0, p)?);
        Ok([start, end].into_iter().fold(found, |best, end| {
            if end.distance <= best.distance {
                end
            } else {
                best
            }
        }))
    }
}
