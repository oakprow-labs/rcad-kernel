//! The stretches along which two curves run together, in a part of the places
//! where they are near each other.

use super::CurveOverlap;
use super::carrier::past;
use super::parts::{Join, Parts, Place, groups};
use super::strands::Strand;
use super::track::Track;
use crate::IntersectError;
use crate::curve_surface::Shape;
use geometry::ParameterRange;

/// At how many places, with one more, two pieces that are one are compared at
/// least.
const PLACES: usize = 8;

impl Parts<'_> {
    /// The stretches through a part: runs of strands that go the same way, from
    /// one end of an open curve to another, or on which the curves are one from
    /// one break or end to another. A seam cuts a run and does not end it.
    pub fn stretches(&self, part: &[usize]) -> Result<Vec<CurveOverlap>, IntersectError> {
        let alike = |j: &&Join| {
            let [a, b] = [j.before.0, j.after.0];
            part.contains(&a) && self.strands[a].forward == self.strands[b].forward
        };
        let joins: Vec<&Join> = self.joins.iter().filter(alike).collect();
        let inside = joins.iter().copied().filter(|j| !j.seam);
        let mut runs = groups(self.strands.len(), inside);
        runs.retain(|run| part.contains(&run[0]));
        let seams: Vec<&Join> = joins.iter().copied().filter(|j| j.seam).collect();
        let run_of = |strand: usize| runs.iter().position(|run| run.contains(&strand));
        let mut ends = Vec::new();
        for run in &runs {
            ends.push(self.cuts(run, true)?);
        }
        // The furthest place up to which ends bound a run, up or down the walked
        // curve: at a seam if the run beyond it is bounded, or comes round.
        let reach = |run: usize, up: bool| -> Result<Option<Place>, IntersectError> {
            let mut seen = vec![run];
            let mut at = None;
            loop {
                let now = seen[seen.len() - 1];
                let mut over: Option<(Place, usize)> = None;
                for j in &seams {
                    let (here, there) = if up {
                        (j.before, j.after)
                    } else {
                        (j.after, j.before)
                    };
                    if let Some(next) = run_of(there.0)
                        && run_of(here.0) == Some(now)
                        && match &over {
                            Some((best, _)) => self.gap(&here.1)? < self.gap(best)?,
                            None => true,
                        }
                    {
                        over = Some((here.1, next));
                    }
                }
                let own = if up {
                    ends[now].last()
                } else {
                    ends[now].first()
                };
                let Some((seam, next)) = over else {
                    return Ok(own.and(at.or(own.copied())));
                };
                at = at.or(Some(seam));
                if seen.contains(&next) || !ends[next].is_empty() {
                    return Ok(at);
                }
                seen.push(next);
            }
        };
        let mut found = Vec::new();
        for (i, run) in runs.iter().enumerate() {
            let bounds = (reach(i, false)?.or(ends[i].first().copied()))
                .zip(reach(i, true)?.or(ends[i].last().copied()));
            let over_seams = seams.iter().flat_map(|j| [j.before, j.after]);
            let over_seams = over_seams.filter(|(strand, _)| run.contains(strand));
            let mut cuts = self.cuts(run, false)?;
            cuts.extend(over_seams.map(|(_, place)| place));
            cuts.extend(&ends[i]);
            let cuts = self.nearest_of_each(cuts)?;
            let mut open: Option<(Place, Place)> = None;
            for pair in cuts.windows(2) {
                let (from, to) = (pair[0], pair[1]);
                let bounded = bounds.is_some_and(|(low, high)| {
                    low.walked <= from.walked && to.walked <= high.walked
                });
                if bounded || self.is_one(run, from, to)? {
                    open = Some((open.map_or(from, |(start, _)| start), to));
                } else if let Some((from, to)) = open.take() {
                    found.extend(self.stretch(from, to)?);
                }
            }
            if let Some((from, to)) = open {
                found.extend(self.stretch(from, to)?);
            }
        }
        self.through_corners(found)
    }

    /// The stretches, with those that go on into each other as one: a run of
    /// strands is cut where a copy turns a sharp corner, as each piece beside it
    /// is then also near the other in the other direction.
    fn through_corners(
        &self,
        mut found: Vec<CurveOverlap>,
    ) -> Result<Vec<CurveOverlap>, IntersectError> {
        found.sort_by(|a, b| a.range_first.start().total_cmp(&b.range_first.start()));
        let mut whole: Vec<CurveOverlap> = Vec::new();
        for next in found {
            let mut before = None;
            for (i, one) in whole.iter().enumerate() {
                let (a, b) = (one.range_second, next.range_second);
                let (end, start) = if one.same_direction {
                    (a.end(), b.start())
                } else {
                    (b.end(), a.start())
                };
                let (last, first) = (one.range_first.end(), next.range_first.start());
                if one.same_direction == next.same_direction
                    && self.short(self.walked(), last.min(first), last.max(first))?
                    && self.short(self.other(), end.min(start), end.max(start))?
                {
                    before = Some(i);
                }
            }
            let Some(i) = before else {
                whole.push(next);
                continue;
            };
            let join = |a: ParameterRange, b: ParameterRange| {
                ParameterRange::new(a.start().min(b.start()), a.end().max(b.end()))
            };
            let one = &mut whole[i];
            one.range_first = join(one.range_first, next.range_first)?;
            one.range_second = join(one.range_second, next.range_second)?;
        }
        Ok(whole)
    }

    /// Whether the curves are one between two places of a run: only by rounding from
    /// each other. Each part of one piece beside one other is looked at in more places
    /// than two curves of these degrees can meet in.
    fn is_one(&self, run: &[usize], from: Place, to: Place) -> Result<bool, IntersectError> {
        let (start, end) = (from.walked, to.walked);
        let along = |low: f64, high: f64, count: usize| {
            let place = move |i| (low + (high - low) * i as f64 / count as f64).min(high);
            (0..=count).map(place)
        };
        let count = PLACES.max(degree(self.walked()) * degree(self.other()));
        let joins = self.joins.iter().flat_map(|j| [j.before, j.after]);
        let own = joins.filter(|(strand, _)| run.contains(strand));
        let mut cuts: Vec<f64> = own.map(|(_, place)| place.walked).collect();
        cuts.retain(|t| (start..=end).contains(t));
        cuts.extend([start, end]);
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let mut is_known = true;
        for cut in cuts.windows(2) {
            let Some((strand, ..)) = self.nearest(run, 0, 0.5 * (cut[0] + cut[1]))? else {
                return Ok(false);
            };
            let other = self.strands[strand].other;
            for t in along(cut[0], cut[1], count) {
                let (_, distance) = self.other().foot(other, self.walked().at(t)?)?;
                match self.is_rounding(strand, distance) {
                    Some(true) => {}
                    Some(false) => return Ok(false),
                    None => is_known = false,
                }
            }
        }
        if is_known {
            Ok(true)
        } else {
            Err(IntersectError::BudgetExceeded {})
        }
    }

    /// Whether two pieces are apart by no more than rounding at a place, that of
    /// the parameters included. It is not known if that is as much as counts for a
    /// crossing.
    fn is_rounding(&self, strand: usize, distance: f64) -> Option<bool> {
        let Strand { piece, other, .. } = self.strands[strand];
        let step = 16.0 * self.search.parameter_step((piece, other));
        if distance > 4.0 * self.search.rounding.max(step) {
            Some(false)
        } else {
            past(self.tolerance()).is_zero(distance).then_some(true)
        }
    }

    /// The stretch between two places, if it is long enough on both curves.
    fn stretch(&self, from: Place, to: Place) -> Result<Option<CurveOverlap>, IntersectError> {
        let (from, to) = (self.at_end(from)?, self.at_end(to)?);
        let (low, high) = (from.other.min(to.other), from.other.max(to.other));
        if from.walked >= to.walked
            || low == high
            || self.short(self.walked(), from.walked, to.walked)?
            || self.short(self.other(), low, high)?
        {
            return Ok(None);
        }
        Ok(Some(CurveOverlap::new(
            ParameterRange::new(from.walked, to.walked)?,
            ParameterRange::new(low, high)?,
            from.other < to.other,
        )))
    }

    /// The place, with the end of the other curve in it if that is as near.
    pub fn at_end(&self, place: Place) -> Result<Place, IntersectError> {
        let other = self.other();
        let domain = other.side.curve.domain();
        let p = self.walked().at(place.walked)?;
        for end in [domain.start(), domain.end()] {
            if other.ends_at(end)
                && p.coincides_with(other.at(end)?, self.tolerance())
                && self.short(other, end.min(place.other), end.max(place.other))?
            {
                return Ok(Place {
                    other: end,
                    ..place
                });
            }
        }
        Ok(place)
    }
}

/// The degree of a curve as an equation in the plane.
fn degree(track: &Track) -> usize {
    match track.side.shape {
        Shape::Line(_) => 1,
        Shape::Conic(_) => 2,
        Shape::Spline(spline) => spline.degree(),
    }
}
