//! Whether two curves cross in a part of the places where they are near each
//! other: whether they do so an odd number of times.
//!
//! On the edge of a part the curves are the tolerance apart. So two polygons that
//! are nearer to them than half the tolerance cross in it an odd number of times
//! exactly if the curves do: on the way from one to the other crossings come and go
//! in pairs, however the curves bend inside the part. The signs are exact, and ties
//! are broken as if the first curve were moved aside by next to nothing
//! (Edelsbrunner and Muecke, Simulation of Simplicity).

use super::carrier::Shared;
use super::parts::{Parts, Place};
use super::track::Chord;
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

impl Parts<'_> {
    /// Near which parameter the walked curve crosses the other in a part, if it
    /// does.
    pub fn crossed(&self, part: &[usize]) -> Result<Option<f64>, IntersectError> {
        let found = self.crossings(part)?;
        let is_odd = found.len() % 2 == 1;
        Ok(found.first().copied().filter(|_| is_odd))
    }

    /// Where along the walked curve the polygons of the two cross in a part.
    fn crossings(&self, part: &[usize]) -> Result<Vec<f64>, IntersectError> {
        let flat = Flat::new(self.on)?;
        let within = self.tolerance();
        let even = EVEN * self.aside_at_edge(part)?;
        let pairs = part.iter().map(|&i| self.strands[i]);
        let mut pairs: Vec<(usize, usize)> = pairs.map(|s| (s.piece, s.other)).collect();
        pairs.sort_unstable();
        pairs.dedup();
        let mut found = Vec::new();
        for (piece, other) in pairs {
            let own = Chord::of(&self.walked().pieces[piece]);
            let mut waiting = vec![(own, Chord::of(&self.other().pieces[other]))];
            while let Some((a, b)) = waiting.pop() {
                self.search.step()?;
                if a.apart(&b) >= within.linear() + self.search.rounding {
                    continue;
                }
                if a.sag.max(b.sag) > even.max(self.search.rounding) {
                    if a.sag >= b.sag {
                        waiting.extend(self.walked().halves(piece, &a)?.map(|a| (a, b)));
                    } else {
                        waiting.extend(self.other().halves(other, &b)?.map(|b| (a, b)));
                    }
                } else if let Some(place) = flat.crossing(&a, &b)
                    && let Some(strand) = self.strand(piece, other, place.walked)
                    && part.contains(&strand)
                    && within.is_zero(self.off(&place)?)
                {
                    found.push(place.walked);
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
}
