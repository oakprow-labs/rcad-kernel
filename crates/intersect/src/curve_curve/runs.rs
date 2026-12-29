//! The stretches along which two curves run together, in a part of the places
//! where they are near each other.

use super::CurveOverlap;
use super::carrier::past;
use super::parts::{Join, Parts, Place, groups};
use super::strands::Strand;
use super::track::Track;
use crate::IntersectError;
use crate::curve_surface::Shape;
use geometry::{ParameterRange, Point3};

/// At how many places, with one more, two pieces that are one are compared at
/// least.
const PLACES: usize = 8;

/// Strands that go on into each other the same way, but not over a seam.
pub(super) struct Run<'j> {
    strands: Vec<usize>,
    /// The same strands, in the order of their pieces of the walked curve.
    by_piece: Vec<usize>,
    /// Where the walked curve is when a strand joins another, in order.
    joins: Vec<f64>,
    /// The joins over a seam from or to one of the strands, the same way on.
    seams: Vec<&'j Join>,
    /// The places at ends of open curves.
    ends: Vec<Place>,
}

/// Every run, and which one each strand is in.
pub(super) struct Runs<'j> {
    all: Vec<Run<'j>>,
    of: Vec<usize>,
}

impl Parts<'_> {
    /// The runs of all parts. What is looked up for each window between two cuts is
    /// sorted here, once.
    pub fn runs(&self) -> Result<Runs<'_>, IntersectError> {
        let alike = |j: &&Join| self.strands[j.before.0].forward == self.strands[j.after.0].forward;
        let inside = self.joins.iter().filter(alike).filter(|j| !j.seam);
        let mut of = vec![0; self.strands.len()];
        let mut all = Vec::new();
        for strands in groups(self.strands.len(), inside) {
            strands.iter().for_each(|&i| of[i] = all.len());
            let mut by_piece = strands.clone();
            by_piece.sort_by_key(|&i| self.strands[i].piece);
            all.push(Run {
                ends: self.cuts(&strands, true)?,
                strands,
                by_piece,
                joins: Vec::new(),
                seams: Vec::new(),
            });
        }
        for j in &self.joins {
            for (strand, place) in [j.before, j.after] {
                all[of[strand]].joins.push(place.walked);
            }
        }
        for j in self.joins.iter().filter(alike).filter(|j| j.seam) {
            let (before, after) = (of[j.before.0], of[j.after.0]);
            all[before].seams.push(j);
            if after != before {
                all[after].seams.push(j);
            }
        }
        for run in &mut all {
            run.joins.sort_by(f64::total_cmp);
            run.joins.dedup();
        }
        Ok(Runs { all, of })
    }

    /// The furthest place up to which ends bound a run, up or down the walked
    /// curve: at a seam if the run beyond it is bounded, or comes round.
    fn reach(&self, runs: &Runs, run: usize, up: bool) -> Result<Option<Place>, IntersectError> {
        let mut seen = vec![run];
        let mut now = run;
        let mut at = None;
        loop {
            let mut over: Option<(Place, usize)> = None;
            for j in &runs.all[now].seams {
                self.search.step()?;
                let (here, there) = if up {
                    (j.before, j.after)
                } else {
                    (j.after, j.before)
                };
                if runs.of[here.0] == now
                    && match &over {
                        Some((best, _)) => self.gap(&here.1)? < self.gap(best)?,
                        None => true,
                    }
                {
                    over = Some((here.1, runs.of[there.0]));
                }
            }
            let ends = &runs.all[now].ends;
            let own = if up { ends.last() } else { ends.first() };
            let Some((seam, next)) = over else {
                return Ok(own.and(at.or(own.copied())));
            };
            at = at.or(Some(seam));
            if seen.contains(&next) || !runs.all[next].ends.is_empty() {
                return Ok(at);
            }
            seen.push(next);
            now = next;
        }
    }

    /// The stretches through a part: runs of strands that go the same way, from
    /// one end of an open curve to another, or on which the curves are one from
    /// one break or end to another. A seam cuts a run and does not end it.
    pub fn stretches(
        &self,
        runs: &Runs,
        part: &[usize],
    ) -> Result<Vec<CurveOverlap>, IntersectError> {
        let mut own: Vec<usize> = part.iter().map(|&i| runs.of[i]).collect();
        own.sort_unstable();
        own.dedup();
        let mut found = Vec::new();
        for i in own {
            let run = &runs.all[i];
            let bounds = (self.reach(runs, i, false)?.or(run.ends.first().copied()))
                .zip(self.reach(runs, i, true)?.or(run.ends.last().copied()));
            let over_seams = run.seams.iter().flat_map(|j| [j.before, j.after]);
            let over_seams = over_seams.filter(|(strand, _)| runs.of[*strand] == i);
            let mut cuts = self.cuts(&run.strands, false)?;
            cuts.extend(over_seams.map(|(_, place)| place));
            cuts.extend(&run.ends);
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
            let (forward, across) = (next.same_direction, next.range_second);
            let first = next.range_first.start();
            let start = if forward {
                across.start()
            } else {
                across.end()
            };
            let beside = [
                self.around(self.walked(), first)?,
                self.around(self.other(), start)?,
            ];
            let is_in = |t: f64, (low, high): (f64, f64)| low < t && t < high;
            let mut before = None;
            for (i, one) in whole.iter().enumerate().rev() {
                let (last, across) = (one.range_first.end(), one.range_second);
                let end = if forward {
                    across.end()
                } else {
                    across.start()
                };
                if one.same_direction != forward
                    || !is_in(last, beside[0])
                    || !is_in(end, beside[1])
                {
                    continue;
                }
                self.search.step()?;
                if self.short(self.walked(), last.min(first), last.max(first))?
                    && self.short(self.other(), end.min(start), end.max(start))?
                {
                    before = Some(i);
                    break;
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

    /// The ends of pieces next to `t` on both sides that are the tolerance or more from
    /// there. A part of the curve from `t` to one of them, or past it, is not short.
    fn around(&self, track: &Track, t: f64) -> Result<(f64, f64), IntersectError> {
        let p = track.at(t)?;
        let far = |end: &Point3| !end.coincides_with(p, self.tolerance());
        let at = track.pieces.partition_point(|piece| piece.to < t);
        let (mut low, mut high) = (f64::NEG_INFINITY, f64::INFINITY);
        for piece in track.pieces.iter().take(at + 1).rev() {
            self.search.step()?;
            if far(&piece.start) {
                low = piece.from;
                break;
            }
        }
        for piece in track.pieces.iter().skip(at) {
            self.search.step()?;
            if far(&piece.end) {
                high = piece.to;
                break;
            }
        }
        Ok((low, high))
    }

    /// The strands of a run whose pieces of the walked curve have `t` in them.
    fn strands_at<'r>(&self, run: &'r Run, t: f64) -> &'r [usize] {
        let piece = |i: &usize| &self.walked().pieces[self.strands[*i].piece];
        let from = run.by_piece.partition_point(|i| piece(i).to < t);
        let count = run.by_piece[from..].partition_point(|i| piece(i).from <= t);
        &run.by_piece[from..from + count]
    }

    /// Whether the curves are one between two places of a run: only by rounding from
    /// each other. Each part of one piece beside one other is looked at in more places
    /// than two curves of these degrees can meet in. Each nearest point sought is a
    /// step of the search.
    fn is_one(&self, run: &Run, from: Place, to: Place) -> Result<bool, IntersectError> {
        let (start, end) = (from.walked, to.walked);
        if start == end {
            return Ok(true);
        }
        let count = PLACES.max(degree(self.walked()) * degree(self.other()));
        let first = run.joins.partition_point(|&t| t <= start);
        let inside = run.joins[first..].iter().copied();
        let ends = inside.take_while(|&t| t < end).chain([end]);
        let mut low = start;
        let mut is_known = true;
        for high in ends {
            let middle = 0.5 * (low + high);
            let beside = self.strands_at(run, middle);
            for _ in beside {
                self.search.step()?;
            }
            let Some((strand, ..)) = self.nearest(beside, 0, middle)? else {
                return Ok(false);
            };
            let other = self.strands[strand].other;
            for i in 0..=count {
                self.search.step()?;
                let t = (low + (high - low) * i as f64 / count as f64).min(high);
                let (_, distance) = self.other().foot(other, self.walked().at(t)?)?;
                match self.is_rounding(strand, distance) {
                    Some(true) => {}
                    Some(false) => return Ok(false),
                    None => is_known = false,
                }
            }
            low = high;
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
