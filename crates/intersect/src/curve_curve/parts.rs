//! The points and stretches of two curves that have no closed form: a pair with
//! a spline, two ellipses that no plane or height parts, or loops on a cylinder.
//!
//! The pairs of parameters at which the curves are nearer than the tolerance
//! make up parts of the plane of the two parameters. Each strand is one piece of
//! such a part, and strands that meet at an end of a piece are of one part. A
//! part is a point, or holds the stretches that run through it.

use super::carrier::{Shared, past};
use super::strands::{Search, Strand};
use super::track::Track;
use super::{CurveCurvePoint, CurveOverlap, Side};
use crate::IntersectError;
use numeric::Tolerance;

/// A place where the two curves are near each other.
#[derive(Clone, Copy)]
pub(super) struct Place {
    pub walked: f64,
    pub other: f64,
}

/// Two strands that go on into each other at an end of a piece: `before` comes
/// first along the walked curve. Its place there and that of `after` differ
/// where the way leads over a seam.
pub(super) struct Join {
    pub before: (usize, Place),
    pub after: (usize, Place),
    pub seam: bool,
}

pub(super) struct Parts<'a> {
    pub search: Search<'a>,
    pub on: &'a Shared,
    pub strands: Vec<Strand>,
    pub joins: Vec<Join>,
}

/// Where `walked` and `other`, curves of the surface `on`, meet.
pub(super) fn meet(
    walked: &Side,
    other: &Side,
    on: &Shared,
    tolerance: Tolerance,
) -> Result<(Vec<CurveCurvePoint>, Vec<CurveOverlap>), IntersectError> {
    let still = past(tolerance).linear();
    let walked = Track::new(walked, still, tolerance)?;
    let other = Track::new(other, still, tolerance)?;
    let parts = Parts::new(&walked, &other, on, tolerance)?;
    let (mut points, mut overlaps) = (Vec::new(), Vec::new());
    let mut one_runs_along = None;
    let runs = parts.runs()?;
    for part in parts.groups() {
        let stretches = parts.stretches(&runs, &part)?;
        if stretches.is_empty() {
            let along = match one_runs_along {
                Some(along) => along,
                None => parts.one_runs_along()?,
            };
            one_runs_along = Some(along);
            points.push(parts.point(&part, along)?);
        }
        overlaps.extend(stretches);
    }
    let points = parts.merged(points)?;
    Ok((points, overlaps))
}

/// The numbers up to `count` in groups that the joins connect.
pub(super) fn groups<'j>(count: usize, joins: impl Iterator<Item = &'j Join>) -> Vec<Vec<usize>> {
    let mut group: Vec<usize> = (0..count).collect();
    let mut members: Vec<Vec<usize>> = (0..count).map(|i| vec![i]).collect();
    for join in joins {
        let (a, b) = (group[join.before.0], group[join.after.0]);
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
    pub fn groups(&self) -> Vec<Vec<usize>> {
        groups(self.strands.len(), self.joins.iter())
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

    /// The strand of a part whose pieces are nearest each other at `t` of the first
    /// curve, or of the second if `k` is 1, with the point of the other piece nearest
    /// it there and its distance.
    pub fn nearest(
        &self,
        part: &[usize],
        k: usize,
        t: f64,
    ) -> Result<Option<(usize, f64, f64)>, IntersectError> {
        let tracks = [self.walked(), self.other()];
        let p = tracks[k].at(t)?;
        let mut nearest: Option<(usize, f64, f64)> = None;
        for &i in part {
            let s = self.strands[i];
            let own = &tracks[k].pieces[s.of(k)];
            if t < own.from || t > own.to {
                continue;
            }
            let (foot, distance) = tracks[1 - k].foot(s.of(1 - k), p)?;
            if nearest.is_none_or(|(.., least)| distance < least) {
                nearest = Some((i, foot, distance));
            }
        }
        Ok(nearest)
    }

    /// The place on a piece of the walked curve beside the end of a piece of the
    /// other at `end`, with the strand it is on, if the two are near there.
    pub fn beside_end(
        &self,
        piece: usize,
        other: usize,
        end: f64,
    ) -> Result<Option<(usize, Place)>, IntersectError> {
        let (t, distance) = self.walked().foot(piece, self.other().at(end)?)?;
        if !self.tolerance().is_zero(distance) {
            return Ok(None);
        }
        let place = Place {
            walked: t,
            other: end,
        };
        Ok(self.strand(piece, other, t).map(|i| (i, place)))
    }

    fn join(&mut self) -> Result<(), IntersectError> {
        let mut joins = Vec::new();
        let (walked, other) = (self.search.first, self.search.second);
        for (one, two, seam) in walked.steps() {
            let (end, start) = (walked.pieces[one].to, walked.pieces[two].from);
            for across in 0..other.pieces.len() {
                let at = |piece, t| -> Result<Option<(usize, Place)>, IntersectError> {
                    let strand = self.strand(piece, across, t);
                    let meets =
                        |&i: &usize| [self.strands[i].from, self.strands[i].to].contains(&t);
                    let Some(i) = strand.filter(meets) else {
                        return Ok(None);
                    };
                    let (foot, _) = other.foot(across, walked.at(t)?)?;
                    let place = Place {
                        walked: t,
                        other: foot,
                    };
                    Ok(Some((i, place)))
                };
                if let (Some(before), Some(after)) = (at(one, end)?, at(two, start)?) {
                    joins.push(Join {
                        before,
                        after,
                        seam,
                    });
                }
            }
        }
        for (one, two, seam) in other.steps() {
            let (end, start) = (other.pieces[one].to, other.pieces[two].from);
            for piece in 0..walked.pieces.len() {
                if self.strand(piece, one, 0.0).is_none() || self.strand(piece, two, 0.0).is_none()
                {
                    continue;
                }
                let low = self.beside_end(piece, one, end)?;
                let high = self.beside_end(piece, two, start)?;
                if let (Some(low), Some(high)) = (low, high) {
                    let (before, after) = if self.strands[low.0].forward {
                        (low, high)
                    } else {
                        (high, low)
                    };
                    joins.push(Join {
                        before,
                        after,
                        seam,
                    });
                }
            }
        }
        self.joins = joins;
        Ok(())
    }

    /// The places of these strands at the ends of open curves, or at the breaks
    /// of a spline.
    pub fn cuts(&self, strands: &[usize], at_ends: bool) -> Result<Vec<Place>, IntersectError> {
        let counts = |track: &Track, t: f64| {
            if at_ends {
                track.ends_at(t)
            } else {
                track.breaks.contains(&t)
            }
        };
        let mut found = Vec::new();
        for &i in strands {
            let s = self.strands[i];
            let own = &self.walked().pieces[s.piece];
            for t in [own.from, own.to] {
                if (t == s.from || t == s.to) && counts(self.walked(), t) {
                    let (foot, _) = self.other().foot(s.other, self.walked().at(t)?)?;
                    found.push(Place {
                        walked: t,
                        other: foot,
                    });
                }
            }
            let across = &self.other().pieces[s.other];
            for end in [across.from, across.to] {
                if counts(self.other(), end)
                    && let Some((strand, place)) = self.beside_end(s.piece, s.other, end)?
                    && strand == i
                {
                    found.push(place);
                }
            }
        }
        self.nearest_of_each(found)
    }

    /// The distance between the curves at a place.
    pub fn gap(&self, place: &Place) -> Result<f64, IntersectError> {
        let (p, q) = (
            self.walked().at(place.walked)?,
            self.other().at(place.other)?,
        );
        Ok((p - q).length())
    }

    /// The places in order, without those that another stands for: one beside it
    /// at the same parameter of either curve, with the two curves nearer. An end
    /// of one curve is near two pieces of the other beside a cut between them.
    pub fn nearest_of_each(&self, mut places: Vec<Place>) -> Result<Vec<Place>, IntersectError> {
        places.sort_by(|a, b| a.walked.total_cmp(&b.walked));
        let mut kept: Vec<Place> = Vec::new();
        for place in places {
            let mut like = None;
            for (i, one) in kept.iter().enumerate() {
                let same = one.walked == place.walked || one.other == place.other;
                if same && self.short(self.walked(), one.walked, place.walked)? {
                    like = Some(i);
                }
            }
            match like {
                Some(i) if self.gap(&place)? < self.gap(&kept[i])? => {
                    kept.remove(i);
                    kept.push(place);
                }
                Some(_) => {}
                None => kept.push(place),
            }
        }
        Ok(kept)
    }
}
