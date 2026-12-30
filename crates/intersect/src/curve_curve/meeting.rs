//! The one point of a part without a stretch.

use super::CurveCurvePoint;
use super::carrier::{Shared, past};
use super::parts::{Parts, Place};
use super::strands::{Search, Strand};
use super::track::Track;
use crate::{Contact, IntersectError};
use geometry::{Point3, Vector3};

/// How many places of a part are looked at for where the curves touch in it, and
/// for how far one of them counts.
pub(super) const SAMPLES: usize = 64;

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
        let nearest = self.nearest(part, 0, t)?;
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

    /// The parameters over which a part goes along the walked curve. The second
    /// is past the end of a closed curve if the part leads over the seam.
    fn span(&self, part: &[usize]) -> (f64, f64) {
        let mut spans: Vec<(f64, f64)> = Vec::new();
        let mut strands: Vec<Strand> = part.iter().map(|&i| self.strands[i]).collect();
        strands.sort_by(|a, b| a.from.total_cmp(&b.from));
        for s in strands {
            match spans.last_mut() {
                Some(last) if s.from <= last.1 => last.1 = last.1.max(s.to),
                _ => spans.push((s.from, s.to)),
            }
        }
        let domain = self.walked().side.curve.domain();
        let (first, last) = (spans[0], spans[spans.len() - 1]);
        let over = spans.len() > 1 && first.0 == domain.start() && last.1 == domain.end();
        if self.walked().closed && over {
            (last.0, first.1 + domain.length())
        } else {
            (first.0, last.1)
        }
    }

    /// A parameter of the walked curve, taken back over its seam if it is past it.
    fn folded(&self, t: f64) -> f64 {
        let domain = self.walked().side.curve.domain();
        if t > domain.end() {
            (t - domain.length()).max(domain.start())
        } else {
            t
        }
    }

    /// The one point of a part without a stretch: at an end of a curve if there is
    /// one, and else where the curves cross, or are furthest past each other if they
    /// come back, or are nearest. If one runs along the other, they do not cross.
    pub fn point(
        &self,
        part: &[usize],
        one_runs_along: bool,
    ) -> Result<CurveCurvePoint, IntersectError> {
        let crossed = if one_runs_along {
            None
        } else {
            self.crossed(part)?
        };
        let cuts = self.cuts(part, true)?;
        let mut ends = cuts.iter().filter(|c| self.walked().ends_at(c.walked));
        let place = if let Some(end) = ends.next().or(cuts.first()) {
            self.at_end(*end)?
        } else if let Some(t) = crossed {
            // Where the polygons cross says nothing of which of several
            // crossings of two circles or ellipses is the middle one.
            let middle = match self.walked().spline() {
                None => self.middle_crossing(part)?,
                Some(_) => None,
            };
            match middle {
                Some(place) => place,
                None => self.crossing_beside(part, t)?,
            }
        } else {
            self.touch(part)?
        };
        let contact = crossed.map_or(Contact::Tangent, |_| Contact::Transversal);
        let p = self.walked().at(place.walked)?;
        Ok(CurveCurvePoint::new(p, place.walked, place.other, contact))
    }

    /// Where in a part without ends the curves cross, as seen square to the surface:
    /// beside `t` of the walked curve, which is nearly there.
    fn crossing_beside(&self, part: &[usize], t: f64) -> Result<Place, IntersectError> {
        let (from, to) = self.span(part);
        let at = |t: f64| self.aside(part, self.folded(t));
        let once_round = t + self.walked().side.curve.domain().length();
        let t = if t < from && once_round <= to {
            once_round
        } else {
            t
        };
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

    /// The middle one of the places of a part where the walked curve gets from
    /// one side of the other to the other side, counted from where the part
    /// starts and not from a seam. They are looked for among `SAMPLES` places.
    fn middle_crossing(&self, part: &[usize]) -> Result<Option<Place>, IntersectError> {
        let (from, to) = self.span(part);
        let at = |t: f64| self.aside(part, self.folded(t));
        let still = past(self.tolerance()).linear();
        let mut before: Option<(f64, f64)> = None;
        let mut changes = Vec::new();
        for i in 0..=SAMPLES {
            let t = (from + (to - from) * i as f64 / SAMPLES as f64).min(to);
            let here = at(t)?;
            if !here.is_square || here.left.abs() < still {
                continue;
            }
            if let Some((low, side)) = before
                && side * here.left < 0.0
            {
                changes.push((low, t, side));
            }
            before = Some((t, here.left));
        }
        let Some(&(low, high, side)) = changes.get(changes.len() / 2) else {
            return Ok(None);
        };
        let is_before = |t: f64| Ok(at(t)?.left * side > 0.0);
        Ok(Some(at(end_of(low, high, &is_before)?)?.place))
    }

    /// Where in a part without ends the curves touch: where they are furthest past
    /// each other, if they come back, or are nearest.
    fn touch(&self, part: &[usize]) -> Result<Place, IntersectError> {
        let (from, to) = self.span(part);
        let at = |t: f64| self.aside(part, self.folded(t));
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

    /// Whether either curve is all less than the tolerance from the other.
    pub fn one_runs_along(&self) -> Result<bool, IntersectError> {
        let (walked, other) = (self.search.first, self.search.second);
        if covers(walked, &self.strands) {
            return Ok(true);
        }
        // Most curves end or go somewhere far from the other.
        for (i, piece) in other.pieces.iter().enumerate() {
            for end in [piece.from, piece.to] {
                let mut is_near = false;
                for s in self.strands.iter().filter(|s| s.other == i) {
                    is_near |= self.beside_end(s.piece, i, end)?.is_some();
                }
                if !is_near {
                    return Ok(false);
                }
            }
        }
        let back = Search::new(other, walked, self.tolerance());
        Ok(covers(other, &back.strands()?))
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

/// Whether the strands take in the whole of the curve that they are of.
fn covers(track: &Track, strands: &[Strand]) -> bool {
    track.pieces.iter().enumerate().all(|(i, piece)| {
        let mut own: Vec<&Strand> = strands.iter().filter(|s| s.piece == i).collect();
        own.sort_by(|a, b| a.from.total_cmp(&b.from));
        let reached = own.iter().fold(piece.from, |reached, s| {
            if s.from <= reached {
                reached.max(s.to)
            } else {
                reached
            }
        });
        reached >= piece.to
    })
}
