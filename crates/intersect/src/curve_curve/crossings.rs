//! Whether two curves cross in a part of the places where they are near each
//! other: whether they do so an odd number of times.
//!
//! On the edge of a part the curves are the tolerance apart, or one of them ends.
//! So two polygons that are nearer to them than half the tolerance cross in it an
//! odd number of times exactly if the curves do: on the way from one to the other
//! crossings come and go in pairs, however the curves bend inside the part. The
//! signs are exact, and ties are broken as if the first curve were moved aside by
//! next to nothing (Edelsbrunner and Muecke, Simulation of Simplicity).

use super::carrier::{Shared, past};
use super::meeting::SAMPLES;
use super::parts::{Parts, Place};
use super::track::{Chord, Track};
use crate::IntersectError;
use geometry::{Point3, Vector3};
use numeric::{Sign, orient2d};
use std::f64::consts::TAU;

/// How far a side of a polygon may be from its curve, as a share of how far apart
/// the curves are in the surface on the edge of a part.
const EVEN: f64 = 1.0 / 8.0;

/// The surface laid flat. A place around a cylinder is a share of a turn, to a
/// whole number of steps of `2^-52`, so that a whole turn on is exact.
struct Flat {
    origin: Point3,
    axes: [Vector3; 3],
    is_round: bool,
}

impl Flat {
    fn new(on: &Shared) -> Result<Self, IntersectError> {
        let (origin, axis, is_round) = match *on {
            Shared::Plane { normal } => (Point3::new(0.0, 0.0, 0.0), normal, false),
            Shared::Cylinder { origin, axis } => (origin, axis, true),
        };
        let aside = if axis.x.abs() < 0.6 {
            Vector3::new(1.0, 0.0, 0.0)
        } else {
            Vector3::new(0.0, 1.0, 0.0)
        };
        let x = axis.cross(aside).normalized()?;
        Ok(Self {
            origin,
            axes: [x, axis.cross(x), axis],
            is_round,
        })
    }

    fn place(&self, p: Point3) -> [f64; 2] {
        let [x, y, along] = self.axes.map(|axis| (p - self.origin).dot(axis));
        if self.is_round {
            let turn = (y.atan2(x) / TAU / f64::EPSILON).round() * f64::EPSILON;
            [turn, along]
        } else {
            [x, y]
        }
    }

    /// Where two sides of polygons cross.
    fn crossing(&self, first: &Chord, second: &Chord) -> Option<Place> {
        let start = self.place(first.start);
        let beside = |p: Point3| {
            let mut place = self.place(p);
            if self.is_round {
                place[0] -= (place[0] - start[0]).round();
            }
            place
        };
        let (end, from, to) = (beside(first.end), beside(second.start), beside(second.end));
        let is_apart = |a, b, p, q, moved| is_left(a, b, p, moved) != is_left(a, b, q, moved);
        if !is_apart(from, to, start, end, 1.0) || !is_apart(start, end, from, to, -1.0) {
            return None;
        }
        // Where the way from `p` to `q` gets to the line through `a` and `b`.
        let share = |a: [f64; 2], b: [f64; 2], p: [f64; 2], q: [f64; 2]| {
            let height =
                |c: [f64; 2]| (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
            let (before, after) = (height(p), height(q));
            if before == after {
                0.5
            } else {
                (before / (before - after)).clamp(0.0, 1.0)
            }
        };
        Some(Place {
            walked: first.at(share(from, to, start, end)),
            other: second.at(share(start, end, from, to)),
        })
    }
}

/// Whether `p` is to the left of the way from `a` to `b`. On it, `p` counts as
/// moved by `moved` times a step `(e, e^2)`, with `e` as small as it takes.
fn is_left(a: [f64; 2], b: [f64; 2], p: [f64; 2], moved: f64) -> bool {
    match orient2d(a, b, p) {
        Some(Sign::Positive) => true,
        Some(Sign::Negative) => false,
        _ => {
            let up = a[1] - b[1];
            moved * if up == 0.0 { b[0] - a[0] } else { up } > 0.0
        }
    }
}

/// One of the two curves, as far as it counts in a part.
struct Walk<'t> {
    track: &'t Track<'t>,
    from: f64,
    to: f64,
    /// The straight ways on from its ends in the part, or over the gap between the
    /// ends of a closed curve, each with its piece. The parameter stays the end's.
    tails: Vec<(usize, Chord)>,
}

impl Walk<'_> {
    /// Its sides along a piece. `other` is near it: beside the ends of that one,
    /// the polygon has corners on the curve, so that it leaves them on their side.
    fn sides(&self, piece: usize, other: &Self) -> Result<Vec<Chord>, IntersectError> {
        let own = &self.track.pieces[piece];
        let ends: Vec<Point3> = other.tails.iter().map(|(_, tail)| tail.end).collect();
        let (from, to) = (own.from.max(self.from), own.to.min(self.to));
        let mut sides = self.track.chords(piece, (from, to), &ends)?;
        let tails = self.tails.iter().filter(|(of, _)| *of == piece);
        sides.extend(tails.map(|(_, tail)| *tail));
        Ok(sides)
    }
}

/// A place where the polygons cross, and for each whether that is on a tail.
struct Crossing {
    at: [f64; 2],
    on_tail: [bool; 2],
}

impl Parts<'_> {
    fn tracks(&self) -> [&Track<'_>; 2] {
        [self.walked(), self.other()]
    }

    /// Near which parameter the walked curve crosses the other in a part, if it
    /// does. A curve that ends goes on straight for less than the tolerance, if it is
    /// clear which way it then passes the other. If not, it counts up to where it is
    /// last a 1,024th of the tolerance aside.
    pub fn crossed(&self, part: &[usize]) -> Result<Option<f64>, IntersectError> {
        let mut walks = [self.walk(part, 0)?, self.walk(part, 1)?];
        let mut found = self.crossings(part, &walks)?;
        let mut is_cut = false;
        for (k, walk) in walks.iter_mut().enumerate() {
            if walk.track.closed {
                continue;
            }
            for (_, tail) in &mut walk.tails {
                if self.goes_on(part, k, tail, &found)? {
                    continue;
                }
                let Some(end) = self.last_aside(part, k, tail.from)? else {
                    return Ok(None);
                };
                if tail.from == walk.from {
                    walk.from = end;
                } else {
                    walk.to = end;
                }
                let p = walk.track.at(end)?;
                *tail = Chord::straight(end, p, p);
                is_cut = true;
            }
        }
        if is_cut {
            found = self.crossings(part, &walks)?;
        }
        let is_odd = found.len() % 2 == 1;
        Ok(found.first().filter(|_| is_odd).map(|c| c.at[0]))
    }

    /// The first or the second curve, going on past each of its ends in the part.
    fn walk(&self, part: &[usize], k: usize) -> Result<Walk<'_>, IntersectError> {
        let track = self.tracks()[k];
        let domain = track.side.curve.domain();
        let (from, to) = (domain.start(), domain.end());
        let last = track.pieces.len() - 1;
        let mut tails = Vec::new();
        if track.closed {
            tails.push((last, Chord::straight(to, track.at(to)?, track.at(from)?)));
        }
        let still = past(self.tolerance()).linear();
        let length = self.tolerance().linear() - self.search.rounding;
        for (piece, end) in [(0, from), (last, to)] {
            let nearest = self.nearest(part, k, end)?;
            let is_here = nearest.is_some_and(|(.., gap)| self.tolerance().is_zero(gap));
            if is_here && !track.closed {
                let p = track.at(end)?;
                let [on, _] = track.ways_on(end, still, length)?;
                tails.push((piece, Chord::straight(end, p, p + on * length)));
            }
        }
        Ok(Walk {
            track,
            from,
            to,
            tails,
        })
    }

    /// Where the polygons of the two curves cross in a part.
    fn crossings(
        &self,
        part: &[usize],
        walks: &[Walk; 2],
    ) -> Result<Vec<Crossing>, IntersectError> {
        let flat = Flat::new(self.on)?;
        let within = self.tolerance();
        let even = EVEN * self.aside_at_edge(part)?;
        let pairs = part.iter().map(|&i| self.strands[i]);
        let mut pairs: Vec<(usize, usize)> = pairs.map(|s| (s.piece, s.other)).collect();
        pairs.sort_unstable();
        pairs.dedup();
        let mut found = Vec::new();
        for (piece, other) in pairs {
            let across = walks[1].sides(other, &walks[0])?;
            let own = walks[0].sides(piece, &walks[1])?.into_iter();
            let mut waiting: Vec<(Chord, Chord)> = own
                .flat_map(|a| across.iter().map(move |b| (a, *b)))
                .collect();
            while let Some((a, b)) = waiting.pop() {
                self.search.step()?;
                if a.apart(&b) >= within.linear() + self.search.rounding {
                    continue;
                }
                if a.sag.max(b.sag) > even.max(self.search.rounding) {
                    if a.sag >= b.sag {
                        waiting.extend(walks[0].track.halves(piece, &a)?.map(|a| (a, b)));
                    } else {
                        waiting.extend(walks[1].track.halves(other, &b)?.map(|b| (a, b)));
                    }
                } else if let Some(place) = flat.crossing(&a, &b)
                    && let Some(strand) = self.strand(piece, other, place.walked)
                    && part.contains(&strand)
                    && within.is_zero(self.off(&place)?)
                {
                    found.push(Crossing {
                        at: [place.walked, place.other],
                        on_tail: [a, b].map(|side| side.from == side.to),
                    });
                }
            }
        }
        Ok(found)
    }

    /// How far one curve is off the surface from the other at a crossing. How far they
    /// are along it says nothing: over long sides that is rounding.
    fn off(&self, place: &Place) -> Result<f64, IntersectError> {
        let p = self.walked().at(place.walked)?;
        Ok((p - self.other().at(place.other)?).dot(self.normal(p)))
    }

    /// How far apart the curves of a part are in the surface where they are the
    /// tolerance apart. That is less than the tolerance if they are off it by
    /// different amounts, for which three places of each strand are looked at.
    fn aside_at_edge(&self, part: &[usize]) -> Result<f64, IntersectError> {
        let mut off = 0.0_f64;
        for &i in part {
            let s = self.strands[i];
            for t in [s.from, 0.5 * (s.from + s.to), s.to] {
                let p = self.walked().at(t)?;
                let (foot, _) = self.other().foot(s.other, p)?;
                let way = p - self.other().at(foot)?;
                off = off.max(way.dot(self.normal(p)).abs() / self.tolerance().linear());
            }
        }
        Ok(self.tolerance().linear() * (1.0 - off * off).max(0.0).sqrt())
    }

    /// Whether it is clear on which side of the other curve a tail ends. Where it
    /// gets to that one, the two are to part by the tolerance over the length of
    /// either, and the curve is not to turn away before, even if it bends on twice as
    /// fast as over its last quarter of a tolerance.
    fn goes_on(
        &self,
        part: &[usize],
        k: usize,
        tail: &Chord,
        found: &[Crossing],
    ) -> Result<bool, IntersectError> {
        let (own, other) = (self.tracks()[k], self.tracks()[1 - k]);
        let linear = self.tolerance().linear();
        let still = past(self.tolerance()).linear();
        let [on, before] = own.ways_on(tail.from, still, 0.25 * linear)?;
        let mut places = vec![(tail.end, 0.0)];
        for c in found {
            if c.on_tail[k] && c.at[k] == tail.from {
                let q = other.at(c.at[1 - k])?;
                places.push((q, (q - tail.start).length() / linear));
            }
        }
        for (q, ahead) in places {
            let extent = |track: &Track| {
                let ends = track.pieces.iter().flat_map(|p| [p.start, p.end]);
                ends.fold(0.0, |far: f64, end| far.max((end - q).length()))
            };
            let length = extent(own).min(extent(other));
            for &i in part {
                let s = self.strands[i];
                let piece = s.of(1 - k);
                let (foot, _) = other.foot(piece, q)?;
                if other.pieces[piece].is_dot || !self.is_on(other, piece, foot, q)? {
                    continue;
                }
                let heading = other.direction(piece, foot)?;
                let sine = |way: Vector3| way.cross(heading).dot(self.normal(q));
                let slope = sine(on).abs();
                let fall = sine(before) * sine(on).signum() - slope;
                if on.cross(heading).length() * length < linear
                    || past(self.tolerance()).is_zero(slope * length)
                    || slope <= 16.0 * fall * ahead
                {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// Whether `q` is less than a 1,024th of the tolerance to a side of the point
    /// at `foot` of a piece, as seen square to the surface.
    fn is_on(
        &self,
        track: &Track,
        piece: usize,
        foot: f64,
        q: Point3,
    ) -> Result<bool, IntersectError> {
        let way = track.way_to(piece, foot, q)?;
        Ok(past(self.tolerance()).is_zero(way.cross(self.normal(q)).length()))
    }

    /// The place nearest `end`, of some along a part, where the first or the second
    /// curve is a 1,024th of the tolerance or more to a side of the other.
    fn last_aside(
        &self,
        part: &[usize],
        k: usize,
        end: f64,
    ) -> Result<Option<f64>, IntersectError> {
        let (own, other) = (self.tracks()[k], self.tracks()[1 - k]);
        let mut far = end;
        for &i in part {
            let s = self.strands[i];
            for t in [s.from, s.to] {
                let t = if k == 0 {
                    t
                } else {
                    own.foot(s.other, other.at(t)?)?.0
                };
                if (t - end).abs() > (far - end).abs() {
                    far = t;
                }
            }
        }
        for i in 0..=SAMPLES {
            let t = end + (far - end) * i as f64 / SAMPLES as f64;
            let t = t.clamp(end.min(far), end.max(far));
            let is_on = match self.nearest(part, k, t)? {
                Some((i, foot, _)) => {
                    self.is_on(other, self.strands[i].of(1 - k), foot, own.at(t)?)?
                }
                None => false,
            };
            if !is_on {
                return Ok(Some(t));
            }
        }
        Ok(None)
    }
}
