//! The stretches of the parameters along which two curves are near each other,
//! found by halving.
//!
//! A tile is a stretch of a piece of the first curve, against a piece of the
//! second. Each curve is its chord to within its sag, `|C''| h^2 / 8` over a
//! stretch of `h` in the parameter, so the chords bound the distance from both
//! sides: it is under the tolerance all along the tile, or nowhere on it, or the
//! tile is halved. What is left at the end is as short as a 1,024th of the
//! tolerance, or known to rounding, and its least or greatest distance is
//! solved for.

use super::track::{Chord, Track};
use crate::IntersectError;
use geometry::{ParameterRange, Point3};
use numeric::Tolerance;
use std::cell::Cell;

/// How many tiles and chords a search may look at in all.
const STEPS: usize = 1 << 20;

/// The share of the tolerance under which a tile is not halved again.
const SHORTEST: f64 = 1.0 / 1024.0;

/// The share of the tolerance that rounding may be where the curves are near each
/// other, that of a place and that of a parameter each: strictly less.
const COARSE: f64 = 1.0 / 16.0;

/// A stretch of a piece of the first curve that stays less than the tolerance
/// from a piece of the second.
#[derive(Clone, Copy, PartialEq)]
pub(super) struct Strand {
    pub piece: usize,
    pub other: usize,
    pub from: f64,
    pub to: f64,
    /// Whether the two run the same way.
    pub forward: bool,
}

impl Strand {
    /// The piece of the first curve, or of the second if `k` is 1.
    pub fn of(&self, k: usize) -> usize {
        if k == 0 { self.piece } else { self.other }
    }
}

/// Two curves, the first of which is followed.
pub(super) struct Search<'a> {
    pub first: &'a Track<'a>,
    pub second: &'a Track<'a>,
    pub tolerance: Tolerance,
    /// Distances that differ by less are not told apart by halving.
    pub rounding: f64,
    steps: Cell<usize>,
}

/// A stretch of the first curve, with the point of the second nearest each of
/// its ends and the distance there, and the chords of the second that are not
/// known to be too far from it.
struct Tile {
    chord: Chord,
    feet: [(f64, f64); 2],
    chords: Vec<Chord>,
    is_first: bool,
}

/// Adds a stretch to those before it, as one with the last if they meet.
fn add(found: &mut Vec<(f64, f64)>, from: f64, to: f64) {
    match found.last_mut() {
        Some(last) if last.1 >= from => last.1 = to,
        _ => found.push((from, to)),
    }
}

impl<'a> Search<'a> {
    pub fn new(first: &'a Track<'a>, second: &'a Track<'a>, tolerance: Tolerance) -> Self {
        let world = Point3::new(0.0, 0.0, 0.0);
        let pieces = first.pieces.iter().chain(&second.pieces);
        let ends = pieces.flat_map(|piece| [piece.start, piece.end]);
        let size = ends.map(|p| (p - world).length()).fold(0.0, f64::max);
        Self {
            first,
            second,
            tolerance,
            rounding: 16.0 * f64::EPSILON * size,
            steps: Cell::new(STEPS),
        }
    }

    /// Counts one step, or refuses if there are none left.
    pub fn step(&self) -> Result<(), IntersectError> {
        let left = self.steps.get().checked_sub(1);
        self.steps
            .set(left.ok_or(IntersectError::BudgetExceeded {})?);
        Ok(())
    }

    /// The larger step of the parameter of two pieces, as a distance.
    pub fn parameter_step(&self, (piece, other): (usize, usize)) -> f64 {
        let own = self.first.pieces[piece].step();
        own.max(self.second.pieces[other].step())
    }

    /// Every strand, by the piece of the first curve, then that of the second,
    /// then the parameter.
    pub fn strands(&self) -> Result<Vec<Strand>, IntersectError> {
        let mut strands = Vec::new();
        let limit = self.tolerance.linear() + self.rounding;
        let chords: Vec<Chord> = self.second.pieces.iter().map(Chord::of).collect();
        for (piece, own) in self.first.pieces.iter().enumerate() {
            let whole = Chord::of(own);
            for (other, chord) in chords.iter().enumerate() {
                if whole.apart(chord) >= limit {
                    continue;
                }
                for (from, to) in self.near((piece, other))? {
                    let at = 0.5 * (from + to);
                    let (foot, _) = self.second.foot(other, self.first.at(at)?)?;
                    let along = self.first.direction(piece, at)?;
                    strands.push(Strand {
                        piece,
                        other,
                        from,
                        to,
                        forward: along.dot(self.second.direction(other, foot)?) >= 0.0,
                    });
                }
            }
        }
        Ok(strands)
    }

    /// Where a piece of the first curve is nearer than the tolerance to a piece of
    /// the second: the stretches in order.
    fn near(&self, (piece, other): (usize, usize)) -> Result<Vec<(f64, f64)>, IntersectError> {
        let own = &self.first.pieces[piece];
        let across = &self.second.pieces[other];
        let within = self.tolerance;
        let rounding = self.rounding.max(self.parameter_step((piece, other)));
        let is_coarse = rounding >= COARSE * within.linear();
        let mut found = Vec::new();
        let limit = within.linear() + self.rounding;
        let foot = |p: Point3| self.second.foot(other, p);
        // Cut first beside the ends of the other piece, so that a tile of a curve
        // and of a copy of it are one polynomial.
        let sides = self
            .first
            .chords(piece, (own.from, own.to), &[across.start, across.end])?;
        let mut waiting = Vec::new();
        for chord in sides.into_iter().rev() {
            waiting.push(Tile {
                chord,
                feet: [foot(chord.start)?, foot(chord.end)?],
                chords: vec![Chord::of(across)],
                is_first: true,
            });
        }
        while let Some(mut tile) = waiting.pop() {
            self.step()?;
            let Chord { from, to, sag, .. } = tile.chord;
            let [before, after] = tile.feet;
            let at_ends = before.1.max(after.1);
            let mut most = at_ends + sag + across.sag(before.0, after.0);
            if tile.is_first && !within.is_zero(most) {
                most = most.min(self.copied((from, to), (before.0, after.0)));
            }
            if within.is_zero(most) {
                if is_coarse {
                    return Err(IntersectError::BudgetExceeded {});
                }
                add(&mut found, from, to);
                continue;
            }
            // One that is near at both ends is not too far all along.
            let mut least = at_ends;
            if !within.is_zero(at_ends) {
                least = self.keep_near(&mut tile, other, limit)?;
                if tile.chords.is_empty() {
                    continue;
                }
            }
            let half = 0.5 * (from + to);
            let is_short = own.speed * (to - from) <= SHORTEST * within.linear();
            if is_short || most - least <= self.rounding || half <= from || half >= to {
                if is_coarse {
                    return Err(IntersectError::BudgetExceeded {});
                }
                self.settle((piece, other), &tile, &mut found)?;
                continue;
            }
            let [left, right] = self.first.halves(piece, &tile.chord)?;
            let between = foot(left.end)?;
            waiting.push(Tile {
                chord: right,
                feet: [between, after],
                chords: tile.chords.clone(),
                is_first: false,
            });
            waiting.push(Tile {
                chord: left,
                feet: [before, between],
                chords: tile.chords,
                is_first: false,
            });
        }
        self.joined((piece, other), found)
    }

    /// Drops the chords of a tile that are `limit` or more from it, and halves
    /// those that sag by more than the tile does, or than a chord twice as long as
    /// the tile. Returns a distance that the rest is not under.
    fn keep_near(&self, tile: &mut Tile, other: usize, limit: f64) -> Result<f64, IntersectError> {
        let across = &self.second.pieces[other];
        let length = (tile.chord.end - tile.chord.start).length();
        let as_long = across.sag(0.0, length / across.speed.max(f64::MIN_POSITIVE));
        let sag = tile.chord.sag.max(4.0 * as_long).max(0.25 * self.rounding);
        let mut waiting = std::mem::take(&mut tile.chords);
        let mut least = f64::INFINITY;
        while let Some(chord) = waiting.pop() {
            let apart = tile.chord.apart(&chord);
            if apart >= limit {
                continue;
            }
            let half = 0.5 * (chord.from + chord.to);
            if chord.sag <= sag || half <= chord.from || half >= chord.to {
                least = least.min(apart);
                tile.chords.push(chord);
                continue;
            }
            self.step()?;
            waiting.extend(self.second.halves(other, &chord)?);
        }
        Ok(least)
    }

    /// A bound on the distance between two stretches at even shares of them, if
    /// both are splines of one degree: that of their control points. It is
    /// rounding if one is a copy of the other, however long they are.
    fn copied(&self, own: (f64, f64), across: (f64, f64)) -> f64 {
        let part = |track: &Track, (from, to): (f64, f64)| {
            let range = ParameterRange::new(from.min(to), from.max(to)).ok()?;
            track.spline()?.restrict(range).ok()
        };
        let (Some(a), Some(b)) = (part(self.first, own), part(self.second, across)) else {
            return f64::INFINITY;
        };
        let points = |curve: &nurbs::NurbsCurve| -> Vec<(Point3, f64)> {
            let weights = curve.weights().iter().copied();
            curve
                .control_points()
                .iter()
                .copied()
                .zip(weights)
                .collect()
        };
        let (a, mut b) = (points(&a), points(&b));
        if across.1 < across.0 {
            b.reverse();
        }
        if a.len() != b.len() {
            return f64::INFINITY;
        }
        // Weights that differ by a share of `uneven` move a point by up to that
        // share of the size of its hull.
        let (mut apart, mut size, mut uneven) = (0.0_f64, 0.0_f64, 0.0_f64);
        for (p, q) in a.iter().zip(&b) {
            apart = apart.max((p.0 - q.0).length());
            size = size.max((q.0 - b[0].0).length());
            uneven = uneven.max(((p.1 / a[0].1) / (q.1 / b[0].1) - 1.0).abs());
        }
        if uneven < 0.5 {
            apart + 4.0 * uneven * size
        } else {
            f64::INFINITY
        }
    }

    /// How fast the distance from a piece of the second curve grows at `t` of one
    /// of the first, times that distance.
    fn grows(&self, (piece, other): (usize, usize), t: f64) -> Result<f64, IntersectError> {
        let (p, along) = self.first.moving(piece, t)?;
        let (foot, _) = self.second.foot(other, p)?;
        Ok(along.dot(self.second.way_to(other, foot, p)?))
    }

    /// Joins stretches between which the distance passes the tolerance by
    /// rounding alone: it grows the same way at both sides of the gap, and is no
    /// more than its rounding over in the middle.
    fn joined(
        &self,
        pair: (usize, usize),
        found: Vec<(f64, f64)>,
    ) -> Result<Vec<(f64, f64)>, IntersectError> {
        let over = |t: f64| -> Result<bool, IntersectError> {
            let (_, distance) = self.second.foot(pair.1, self.first.at(t)?)?;
            Ok(distance > self.tolerance.linear() + self.rounding)
        };
        let mut joined: Vec<(f64, f64)> = Vec::new();
        for next in found {
            if let Some(last) = joined.last_mut()
                && !over(0.5 * (last.1 + next.0))?
                && self.grows(pair, last.1)? * self.grows(pair, next.0)? > 0.0
            {
                last.1 = next.1;
            } else {
                joined.push(next);
            }
        }
        Ok(joined)
    }

    /// Adds what of a tile too short to halve is near: by the distance at its
    /// ends, and where it turns between them.
    fn settle(
        &self,
        (piece, other): (usize, usize),
        tile: &Tile,
        found: &mut Vec<(f64, f64)>,
    ) -> Result<(), IntersectError> {
        let within = self.tolerance;
        let Chord { from, to, .. } = tile.chord;
        let is_near = tile.feet.map(|(_, distance)| within.is_zero(distance));
        if is_near[0] != is_near[1] {
            let end = if is_near[0] { from } else { to };
            add(found, end, end);
            return Ok(());
        }
        // The way the distance grows, on the side from which its turn is sought.
        let side = if is_near[0] { -1.0 } else { 1.0 };
        let grows = |t: f64| Ok::<f64, IntersectError>(side * self.grows((piece, other), t)?);
        let mut turn = None;
        if grows(from)? < 0.0 && grows(to)? > 0.0 {
            let (mut low, mut high) = (from, to);
            loop {
                let half = 0.5 * (low + high);
                if half <= low || half >= high {
                    break;
                }
                if grows(half)? < 0.0 {
                    low = half;
                } else {
                    high = half;
                }
            }
            let (_, distance) = self.second.foot(other, self.first.at(low)?)?;
            turn = (within.is_zero(distance) != is_near[0]).then_some(low);
        }
        match (is_near[0], turn) {
            (true, None) => add(found, from, to),
            (true, Some(_)) => {
                add(found, from, from);
                found.push((to, to));
            }
            (false, Some(turn)) => add(found, turn, turn),
            (false, None) => {}
        }
        Ok(())
    }
}
