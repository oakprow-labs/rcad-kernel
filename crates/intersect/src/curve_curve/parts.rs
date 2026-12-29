//! The points of two curves of which at least one is a spline.
//!
//! The pairs of parameters at which the curves are nearer than the tolerance
//! make up parts of the plane of the two parameters. Each strand is one piece of
//! such a part, and strands that meet at an end of a piece are of one part. A
//! part is a point. What is not solved yet is refused: curves that meet at an end
//! or at a seam, or that may run together.

use super::carrier::{Shared, past};
use super::strands::{Search, Strand};
use super::track::Track;
use super::{CurveCurvePoint, Side};
use crate::IntersectError;
use numeric::Tolerance;

/// A place where the two curves are near each other.
#[derive(Clone, Copy)]
pub(super) struct Place {
    pub walked: f64,
    pub other: f64,
}

pub(super) struct Parts<'a> {
    pub search: Search<'a>,
    pub on: &'a Shared,
    pub strands: Vec<Strand>,
    /// The strands that go on into each other at an end of a piece, the one that
    /// comes first along the walked curve before the other.
    pub joins: Vec<(usize, usize)>,
}

/// Where `walked` and `other`, curves of the surface `on`, meet.
pub(super) fn meet(
    walked: &Side,
    other: &Side,
    on: &Shared,
    tolerance: Tolerance,
) -> Result<Vec<CurveCurvePoint>, IntersectError> {
    let still = past(tolerance).linear();
    let walked = Track::new(walked, still)?;
    let other = Track::new(other, still)?;
    if ends_near(&walked, &other, tolerance)? || ends_near(&other, &walked, tolerance)? {
        return Err(IntersectError::UnsupportedCurve);
    }
    let parts = Parts::new(&walked, &other, on, tolerance)?;
    let mut points = Vec::new();
    for part in parts.groups() {
        if parts.may_run_together(&part)? {
            return Err(IntersectError::UnsupportedCurve);
        }
        points.push(parts.point(&part)?);
    }
    parts.merged(points)
}

/// Whether an end of the curve, or its seam, is near the other.
fn ends_near(track: &Track, other: &Track, tolerance: Tolerance) -> Result<bool, IntersectError> {
    let last = track.pieces.len() - 1;
    for end in [track.pieces[0].start, track.pieces[last].end] {
        for piece in 0..other.pieces.len() {
            if tolerance.is_zero(other.foot(piece, end)?.1) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

impl<'a> Parts<'a> {
    fn new(
        walked: &'a Track<'a>,
        other: &'a Track<'a>,
        on: &'a Shared,
        tolerance: Tolerance,
    ) -> Result<Self, IntersectError> {
        let search = Search::new(walked, other, tolerance);
        let strands = search.strands()?;
        let mut parts = Self {
            search,
            on,
            strands,
            joins: Vec::new(),
        };
        parts.join()?;
        Ok(parts)
    }

    /// The parts, each as its strands.
    fn groups(&self) -> Vec<Vec<usize>> {
        let count = self.strands.len();
        let mut group: Vec<usize> = (0..count).collect();
        let mut members: Vec<Vec<usize>> = (0..count).map(|i| vec![i]).collect();
        for &(one, two) in &self.joins {
            let (a, b) = (group[one], group[two]);
            let (keep, gone) = if members[a].len() < members[b].len() {
                (b, a)
            } else {
                (a, b)
            };
            if keep != gone {
                let moved = std::mem::take(&mut members[gone]);
                moved.iter().for_each(|&i| group[i] = keep);
                members[keep].extend(moved);
            }
        }
        members.retain(|group| !group.is_empty());
        members
    }

    /// Whether the part of a curve between two parameters is shorter than the
    /// tolerance.
    pub fn short(&self, track: &Track, from: f64, to: f64) -> Result<bool, IntersectError> {
        track.short(from, to, self.tolerance(), self.search.rounding)
    }

    pub fn walked(&self) -> &Track<'_> {
        self.search.first
    }

    pub fn other(&self) -> &Track<'_> {
        self.search.second
    }

    pub fn tolerance(&self) -> Tolerance {
        self.search.tolerance
    }

    /// The strand of these two pieces that is nearest the parameter `t`.
    pub fn strand(&self, piece: usize, other: usize, t: f64) -> Option<usize> {
        let first = |s: &Strand| (s.piece, s.other) < (piece, other);
        let start = self.strands.partition_point(first);
        let of_both = self.strands[start..].iter();
        let of_both = of_both.take_while(|s| (s.piece, s.other) == (piece, other));
        let gap = |s: &Strand| (s.from - t).max(t - s.to).max(0.0);
        let nearest = of_both
            .enumerate()
            .min_by(|(_, a), (_, b)| gap(a).total_cmp(&gap(b)));
        nearest.map(|(i, _)| start + i)
    }

    /// The strand of a part whose pieces are nearest each other at `t` of the walked
    /// curve, with the point of the other piece nearest it there and its distance.
    pub fn nearest(
        &self,
        part: &[usize],
        t: f64,
    ) -> Result<Option<(usize, f64, f64)>, IntersectError> {
        let p = self.walked().at(t)?;
        let mut nearest: Option<(usize, f64, f64)> = None;
        for &i in part {
            let s = self.strands[i];
            let own = &self.walked().pieces[s.piece];
            if t < own.from || t > own.to {
                continue;
            }
            let (foot, distance) = self.other().foot(s.other, p)?;
            if nearest.is_none_or(|(.., least)| distance < least) {
                nearest = Some((i, foot, distance));
            }
        }
        Ok(nearest)
    }

    /// The parameter of a piece of the walked curve beside the end of a piece of the
    /// other at `end`, with the strand it is on, if the two are near there.
    pub fn beside_end(
        &self,
        piece: usize,
        other: usize,
        end: f64,
    ) -> Result<Option<(usize, f64)>, IntersectError> {
        let (t, distance) = self.walked().foot(piece, self.other().at(end)?)?;
        if !self.tolerance().is_zero(distance) {
            return Ok(None);
        }
        Ok(self.strand(piece, other, t).map(|i| (i, t)))
    }

    fn join(&mut self) -> Result<(), IntersectError> {
        let mut joins = Vec::new();
        let (walked, other) = (self.search.first, self.search.second);
        for (one, two) in walked.steps() {
            let t = walked.pieces[two].from;
            for across in 0..other.pieces.len() {
                let at = |piece| {
                    let strand = self.strand(piece, across, t);
                    strand.filter(|&i| [self.strands[i].from, self.strands[i].to].contains(&t))
                };
                joins.extend(at(one).zip(at(two)));
            }
        }
        for (one, two) in other.steps() {
            let start = other.pieces[two].from;
            for piece in 0..walked.pieces.len() {
                if self.strand(piece, one, 0.0).is_none() || self.strand(piece, two, 0.0).is_none()
                {
                    continue;
                }
                let low = self.beside_end(piece, one, start)?;
                let high = self.beside_end(piece, two, start)?;
                if let (Some((low, _)), Some((high, _))) = (low, high) {
                    joins.push(if self.strands[low].forward {
                        (low, high)
                    } else {
                        (high, low)
                    });
                }
            }
        }
        self.joins = joins;
        Ok(())
    }

    /// Where the walked curve is in these strands at the breaks of either curve.
    fn cuts(&self, strands: &[usize]) -> Result<Vec<f64>, IntersectError> {
        let mut found = Vec::new();
        for &i in strands {
            let s = self.strands[i];
            let own = &self.walked().pieces[s.piece];
            for t in [own.from, own.to] {
                if (t == s.from || t == s.to) && self.walked().breaks.contains(&t) {
                    found.push(t);
                }
            }
            let across = &self.other().pieces[s.other];
            for end in [across.from, across.to] {
                if self.other().breaks.contains(&end)
                    && let Some((strand, t)) = self.beside_end(s.piece, s.other, end)?
                    && strand == i
                {
                    found.push(t);
                }
            }
        }
        Ok(found)
    }

    /// Whether the curves may be one along a stretch of a part. Without an end in it
    /// that is between two breaks which are the tolerance or more apart. A shallow
    /// crossing beside two knots counts too.
    fn may_run_together(&self, part: &[usize]) -> Result<bool, IntersectError> {
        let mut cuts = self.cuts(part)?;
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let (Some(&first), Some(&last)) = (cuts.first(), cuts.last()) else {
            return Ok(false);
        };
        // A place too far from one of two breaks is so from that one and the first or
        // the last.
        for t in cuts {
            if !self.short(self.walked(), first, t)? || !self.short(self.walked(), t, last)? {
                return Ok(true);
            }
        }
        Ok(false)
    }
}
