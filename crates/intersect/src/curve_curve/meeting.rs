//! The one point of a part.

use super::CurveCurvePoint;
use super::carrier::Shared;
use super::parts::{Parts, Place};
use super::strands::Strand;
use crate::{Contact, IntersectError};
use geometry::{Point3, Vector3};

/// How many places of a part are looked at for where the curves touch in it.
const SAMPLES: usize = 64;

/// How the walked curve lies to the other at a place.
struct Aside {
    place: Place,
    distance: f64,
    /// How fast the distance grows with its length, times that distance.
    parting: f64,
    /// Whether the way to it is square to the other. In front of a corner it is not,
    /// and is on no side of either arm.
    is_square: bool,
    /// How far it is to the left of the other in the surface, and how fast that
    /// grows with its length.
    left: f64,
    slope: f64,
}

impl Parts<'_> {
    /// The surface's normal at `p`; zero on the axis of a cylinder.
    pub fn normal(&self, p: Point3) -> Vector3 {
        match *self.on {
            Shared::Plane { normal } => normal,
            Shared::Cylinder { origin, axis } => {
                let out = axis.cross((p - origin).cross(axis));
                out.normalized().unwrap_or(Vector3::ZERO)
            }
        }
    }

    /// How the walked curve lies at `t` to the other in a part.
    fn aside(&self, part: &[usize], t: f64) -> Result<Aside, IntersectError> {
        let nearest = self.nearest(part, t)?;
        let (strand, foot, distance) = nearest.ok_or(IntersectError::BudgetExceeded {})?;
        let Strand { piece, other, .. } = self.strands[strand];
        let p = self.walked().at(t)?;
        let heading = self.other().direction(other, foot)?;
        let left = self.normal(p).cross(heading).normalized();
        let left = left.unwrap_or(Vector3::ZERO);
        let way = self.other().way_to(other, foot, p)?;
        let along = self.walked().direction(piece, t)?;
        Ok(Aside {
            place: Place {
                walked: t,
                other: foot,
            },
            distance,
            parting: along.dot(way),
            is_square: 64.0 * way.dot(heading).abs() <= way.dot(left).abs(),
            left: way.dot(left),
            slope: along.dot(left),
        })
    }

    /// The parameters over which a part goes along the walked curve.
    fn span(&self, part: &[usize]) -> (f64, f64) {
        let strands = part.iter().map(|&i| self.strands[i]);
        strands.fold((f64::INFINITY, f64::NEG_INFINITY), |(from, to), s| {
            (from.min(s.from), to.max(s.to))
        })
    }

    /// The one point of a part: where the curves cross, or are furthest past each
    /// other if they come back, or are nearest.
    pub fn point(&self, part: &[usize]) -> Result<CurveCurvePoint, IntersectError> {
        let (place, contact) = match self.crossed(part)? {
            Some(t) => (self.crossing_beside(part, t)?, Contact::Transversal),
            None => (self.touch(part)?, Contact::Tangent),
        };
        let p = self.walked().at(place.walked)?;
        Ok(CurveCurvePoint::new(p, place.walked, place.other, contact))
    }

    /// Where in a part the curves cross, as seen square to the surface:
    /// beside `t` of the walked curve, which is nearly there.
    fn crossing_beside(&self, part: &[usize], t: f64) -> Result<Place, IntersectError> {
        let (from, to) = self.span(part);
        let at = |t: f64| self.aside(part, t);
        let mut step = (to - from) * f64::EPSILON;
        loop {
            let (low, high) = ((t - step).max(from), (t + step).min(to));
            let (before, after) = (at(low)?, at(high)?);
            if before.is_square && after.is_square && before.left * after.left <= 0.0 {
                let is_before = |t: f64| Ok(at(t)?.left * before.left > 0.0);
                return Ok(at(end_of(low, high, &is_before)?)?.place);
            }
            if low == from && high == to {
                return Ok(at(t)?.place);
            }
            step *= 2.0;
        }
    }

    /// Where in a part the curves touch: where they are furthest past
    /// each other, if they come back, or are nearest.
    fn touch(&self, part: &[usize]) -> Result<Place, IntersectError> {
        let (from, to) = self.span(part);
        let at = |t: f64| self.aside(part, t);
        let mut places = Vec::new();
        for i in 0..=SAMPLES {
            let t = (from + (to - from) * i as f64 / SAMPLES as f64).min(to);
            places.push((t, at(t)?));
        }
        // Where a measure is least. It comes with how fast it grows.
        let least = |measure: &dyn Fn(&Aside) -> (f64, f64)| -> Result<Aside, IntersectError> {
            let value = |i: &usize| measure(&places[*i].1).0;
            let least = (0..=SAMPLES).min_by(|i, j| value(i).total_cmp(&value(j)));
            let least = least.unwrap_or(0);
            let (low, _) = places[least.saturating_sub(1)];
            let (high, _) = places[(least + 1).min(SAMPLES)];
            at(end_of(low, high, &|t| Ok(measure(&at(t)?).1 < 0.0))?)
        };
        let (before, after) = (&places[0].1, &places[SAMPLES].1);
        if before.is_square && after.is_square && before.left * after.left > 0.0 {
            let side = before.left.signum();
            let deepest = least(&|a| (side * a.left, side * a.slope))?;
            if side * deepest.left < 0.0 {
                return Ok(deepest.place);
            }
        }
        Ok(least(&|a| (a.distance, a.parting))?.place)
    }

    /// Points less than the tolerance apart on both curves are one.
    pub fn merged(
        &self,
        mut points: Vec<CurveCurvePoint>,
    ) -> Result<Vec<CurveCurvePoint>, IntersectError> {
        points.sort_by(|a, b| a.parameter_first.total_cmp(&b.parameter_first));
        let mut kept: Vec<CurveCurvePoint> = Vec::new();
        for point in points {
            if let Some(last) = kept.last_mut() {
                let (a, b) = (last.parameter_second, point.parameter_second);
                let from = last.parameter_first;
                if self.short(self.walked(), from, point.parameter_first)?
                    && self.short(self.other(), a.min(b), a.max(b))?
                {
                    last.contact = if last.contact == point.contact {
                        Contact::Tangent
                    } else {
                        Contact::Transversal
                    };
                    continue;
                }
            }
            kept.push(point);
        }
        Ok(kept)
    }
}

/// The end of the parameters from `low` towards `high` where a condition holds.
fn end_of(
    mut low: f64,
    mut high: f64,
    holds: &dyn Fn(f64) -> Result<bool, IntersectError>,
) -> Result<f64, IntersectError> {
    loop {
        let half = 0.5 * (low + high);
        if half <= low || half >= high {
            return Ok(high);
        }
        if holds(half)? {
            low = half;
        } else {
            high = half;
        }
    }
}
