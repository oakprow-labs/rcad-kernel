//! The stretches along which two curves run together, in a part of the places
//! where they are near each other.

use super::CurveOverlap;
use super::parts::{Join, Parts, Place, groups};
use crate::IntersectError;
use geometry::ParameterRange;

impl Parts<'_> {
    /// The stretches through a part: runs of strands that go the same way, from
    /// one end of an open curve to another. A seam cuts a run and does not end it.
    /// A pair that may run together up to another place is refused.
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
            let is_bounded = |from: &Place, to: &Place| {
                bounds.is_some_and(|(low, high)| {
                    low.walked <= from.walked && to.walked <= high.walked
                })
            };
            for beyond in cuts.chunk_by(|from, to| !is_bounded(from, to)) {
                if self.may_run_together(beyond)? {
                    return Err(IntersectError::UnsupportedCurve);
                }
            }
            let mut open: Option<(Place, Place)> = None;
            for pair in cuts.windows(2) {
                let (from, to) = (pair[0], pair[1]);
                if is_bounded(&from, &to) {
                    open = Some((open.map_or(from, |(start, _)| start), to));
                } else if let Some((from, to)) = open.take() {
                    found.extend(self.stretch(from, to)?);
                }
            }
            if let Some((from, to)) = open {
                found.extend(self.stretch(from, to)?);
            }
        }
        Ok(found)
    }

    /// Whether the curves may be one between two of these places, ends, seams or breaks
    /// of a run in order: two are the tolerance or more apart. A shallow crossing beside
    /// two knots counts too.
    fn may_run_together(&self, places: &[Place]) -> Result<bool, IntersectError> {
        let (first, last) = (places[0].walked, places[places.len() - 1].walked);
        // A place too far from one of two breaks is so from that one and the first or
        // the last.
        for place in places {
            let t = place.walked;
            if !self.short(self.walked(), first, t)? || !self.short(self.walked(), t, last)? {
                return Ok(true);
            }
        }
        Ok(false)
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
