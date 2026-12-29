//! A curve cut into pieces that hardly turn, and the point of a piece nearest a
//! point.

use super::Side;
use crate::IntersectError;
use crate::curve_surface::Shape;
use geometry::{GeometryError, ParameterRange, Point3, Side as Limit, Vector3};
use numeric::Tolerance;
use nurbs::{NurbsCurve, NurbsError};

/// The most that a piece turns to either side of its direction in the middle,
/// as the share of its speed there that half of it can add.
const TURN: f64 = 0.125;

/// The cosine of the least turn at a place that counts as going straight back,
/// a wedge of about 8 degrees or less.
const BACK: f64 = -0.99;

/// The most pieces of one curve.
const PIECES: usize = 1 << 13;

/// A piece of a curve between two parameters. It turns by under a seventh of a
/// radian from its middle, or is shorter than a 1,024th of the tolerance.
pub(super) struct Piece {
    pub from: f64,
    pub to: f64,
    /// A bound on the length of the first derivative.
    pub speed: f64,
    /// A bound on the length of the second derivative.
    pub bend: f64,
    pub start: Point3,
    pub end: Point3,
    /// Whether it is so short that the curve does not count as moved over it. It
    /// can turn by more than the other pieces.
    pub is_dot: bool,
}

impl Piece {
    /// How far the piece goes over the rounding of its parameter, at most.
    pub fn step(&self) -> f64 {
        f64::EPSILON * self.from.abs().max(self.to.abs()) * self.speed
    }

    /// How far the piece can get, between two parameters, from the straight way
    /// between them at an even speed.
    pub fn sag(&self, from: f64, to: f64) -> f64 {
        self.bend * (to - from) * (to - from) / 8.0
    }
}

/// A stretch of a curve with its chord and its sag.
#[derive(Clone, Copy)]
pub(super) struct Chord {
    pub from: f64,
    pub to: f64,
    pub start: Point3,
    pub end: Point3,
    pub sag: f64,
}

fn middle(a: Point3, b: Point3) -> Point3 {
    a + (b - a) * 0.5
}

impl Chord {
    pub fn of(piece: &Piece) -> Self {
        Self {
            from: piece.from,
            to: piece.to,
            start: piece.start,
            end: piece.end,
            sag: piece.sag(piece.from, piece.to),
        }
    }

    /// A straight way that stays at one parameter of its curve.
    pub fn straight(at: f64, start: Point3, end: Point3) -> Self {
        Self {
            from: at,
            to: at,
            start,
            end,
            sag: 0.0,
        }
    }

    /// The parameter at a share of the way.
    pub fn at(&self, share: f64) -> f64 {
        (self.from + (self.to - self.from) * share).clamp(self.from, self.to)
    }

    /// The way to `p` from the nearest point of the chord.
    fn way_to(&self, p: Point3) -> Vector3 {
        let along = self.end - self.start;
        let square = along.dot(along).max(f64::MIN_POSITIVE);
        let share = (p - self.start).dot(along) / square;
        let way = p - (self.start + along * share.clamp(0.0, 1.0));
        if (0.0..=1.0).contains(&share) {
            // Square to the chord: over a long one the rounding of a short way
            // would tell.
            way - along * (way.dot(along) / square)
        } else {
            way
        }
    }

    /// A distance that no two points of the two stretches are under: how far
    /// apart they are along the way from the middle of one to the other.
    pub fn apart(&self, other: &Self) -> f64 {
        let (from, to) = (middle(self.start, self.end), middle(other.start, other.end));
        let ways = [other.way_to(from), self.way_to(to) * -1.0];
        let along = |way: Vector3| {
            let unit = way * way.length().recip();
            let ends = [self.start, self.end].into_iter();
            let gaps = ends.flat_map(|a| [other.start, other.end].map(|b| (a - b).dot(unit)));
            gaps.fold(f64::INFINITY, f64::min)
        };
        let chords = ways.map(along).into_iter().filter(|gap| gap.is_finite());
        chords.fold(0.0, f64::max) - self.sag - other.sag
    }
}

/// A curve as its pieces, in order. A spline has an end of a piece at each knot.
pub(super) struct Track<'a> {
    pub side: &'a Side<'a>,
    pub pieces: Vec<Piece>,
    /// Whether the two ends are one point, and the curve goes on from the last
    /// piece to the first.
    pub closed: bool,
    /// Where the curve may change from one way to another: the knots inside a
    /// spline, its seam if it is closed, and where it goes straight back.
    pub breaks: Vec<f64>,
}

/// Any failure on a curve that was valid: a number does not fit an `f64`.
fn overflow(_: NurbsError) -> IntersectError {
    IntersectError::Geometry(GeometryError::Overflow)
}

impl<'a> Track<'a> {
    /// `still` is a distance under which a curve does not count as moved.
    pub fn new(
        side: &'a Side<'a>,
        still: f64,
        tolerance: Tolerance,
    ) -> Result<Self, IntersectError> {
        let domain = side.curve.domain();
        let mut track = Self {
            side,
            pieces: Vec::new(),
            closed: side.is_closed(tolerance),
            breaks: Vec::new(),
        };
        let mut spans = vec![domain.start(), domain.end()];
        if let Shape::Spline(spline) = side.shape {
            let points = spline.control_points();
            let (first, last) = (points[0], points[points.len() - 1]);
            let leaves = points.iter().any(|p| !p.coincides_with(first, tolerance));
            track.closed = leaves && first.coincides_with(last, tolerance);
            spans = spline.knots().as_slice().to_vec();
            spans.dedup();
            let last = spans.len() - 1;
            let inside = if track.closed { 0..=last } else { 1..=last - 1 };
            track.breaks = spans[inside].to_vec();
        }
        for span in spans.windows(2) {
            track.cut(span[0], span[1], still)?;
        }
        track.find_tips()?;
        Ok(track)
    }

    /// Adds the pieces from `from` to `to`, two parameters of one span.
    fn cut(&mut self, from: f64, to: f64, still: f64) -> Result<(), IntersectError> {
        let mut waiting = vec![(from, to)];
        while let Some((from, to)) = waiting.pop() {
            let (speed, bend) = match &self.side.shape {
                Shape::Line(_) => (1.0, 0.0),
                Shape::Conic(conic) => {
                    let radius = conic.x_radius.max(conic.y_radius);
                    (radius, radius)
                }
                Shape::Spline(spline) => {
                    let part = spline.restrict(ParameterRange::new(from, to)?);
                    let bounds = part.and_then(|part| part.derivative_bounds());
                    let [_, speed, bend, ..] = bounds.map_err(overflow)?;
                    (speed, bend)
                }
            };
            let middle = 0.5 * (from + to);
            let slowest = self.side.curve.derivatives(middle, 1)?;
            let slowest = slowest.get(1).map_or(0.0, Vector3::length);
            let turns = bend * (middle - from) > TURN * slowest;
            if turns && speed * (to - from) > still && from < middle && middle < to {
                waiting.extend([(middle, to), (from, middle)]);
                continue;
            }
            if self.pieces.len() == PIECES {
                return Err(IntersectError::BudgetExceeded {});
            }
            self.pieces.push(Piece {
                from,
                to,
                speed,
                bend,
                start: self.at(from)?,
                end: self.at(to)?,
                is_dot: speed * (to - from) <= still,
            });
        }
        Ok(())
    }

    /// Adds the places where the curve goes straight back to its breaks: a corner,
    /// or the ends of some dots, as at a cusp.
    fn find_tips(&mut self) -> Result<(), IntersectError> {
        let count = self.pieces.len();
        for one in 0..count {
            if self.pieces[one].is_dot {
                continue;
            }
            let after = (1..=count).map(|step| (one + step) % count);
            let after = after.take_while(|&i| self.closed || i > one);
            let mut over = Vec::new();
            let mut next = None;
            for i in after {
                if !self.pieces[i].is_dot {
                    next = Some(i);
                    break;
                }
                over.push(i);
            }
            let Some(two) = next else {
                continue;
            };
            let before = self.direction(one, self.pieces[one].to)?;
            if before.dot(self.direction(two, self.pieces[two].from)?) < BACK {
                let ends = over.iter().map(|&i| self.pieces[i].to);
                let ends = [self.pieces[one].to, self.pieces[two].from]
                    .into_iter()
                    .chain(ends);
                self.breaks.extend(ends);
            }
        }
        Ok(())
    }

    /// Whether the part from `from` to `to` is shorter than the tolerance: all of
    /// it is less than that from both its ends. `rounding` is a distance that does
    /// not count.
    pub fn short(
        &self,
        from: f64,
        to: f64,
        tolerance: Tolerance,
        rounding: f64,
    ) -> Result<bool, IntersectError> {
        if self.spline().is_none() {
            return self.side.short(from, to, tolerance);
        }
        let ends = [self.at(from)?, self.at(to)?];
        let far = |p: Point3| (p - ends[0]).length().max((p - ends[1]).length());
        if !tolerance.is_zero(far(ends[0])) {
            return Ok(false);
        }
        let first = self.pieces.partition_point(|piece| piece.to <= from);
        for piece in self.pieces[first..].iter().take_while(|p| p.from < to) {
            let mut waiting = vec![(piece.from.max(from), piece.to.min(to))];
            while let Some((low, high)) = waiting.pop() {
                let at_ends = far(self.at(low)?).max(far(self.at(high)?));
                if !tolerance.is_zero(at_ends) {
                    return Ok(false);
                }
                let sag = piece.sag(low, high);
                let half = 0.5 * (low + high);
                let is_least = sag <= rounding || half <= low || half >= high;
                if !is_least && !tolerance.is_zero(at_ends + sag) {
                    waiting.extend([(half, high), (low, half)]);
                }
            }
        }
        Ok(true)
    }

    pub fn at(&self, t: f64) -> Result<Point3, IntersectError> {
        Ok(self.side.curve.evaluate(t)?)
    }

    pub fn spline(&self) -> Option<&'a NurbsCurve> {
        match self.side.shape {
            Shape::Spline(spline) => Some(spline),
            _ => None,
        }
    }

    /// The point at `t` of a piece and the first derivative, as the limit from
    /// inside the piece at its ends.
    pub fn moving(&self, piece: usize, t: f64) -> Result<(Point3, Vector3), IntersectError> {
        let curve = self.side.curve;
        let piece = &self.pieces[piece];
        let found = if t == piece.from {
            curve.derivatives_from(t, 1, Limit::After)?
        } else if t == piece.to {
            curve.derivatives_from(t, 1, Limit::Before)?
        } else {
            curve.derivatives(t, 1)?
        };
        Ok((found.point(), found.get(1).unwrap_or(Vector3::ZERO)))
    }

    /// The first place, from the end at `end` inwards, that is `distance` from that
    /// end, with its piece: the other end if there is none.
    fn away(&self, end: f64, distance: f64) -> Result<(usize, f64), IntersectError> {
        let is_start = end == self.pieces[0].from;
        let last = self.pieces.len() - 1;
        let tip = self.at(end)?;
        let is_near = |t: f64| Ok::<_, IntersectError>((self.at(t)? - tip).length() < distance);
        for i in 0..=last {
            let i = if is_start { i } else { last - i };
            let Piece { from, to, .. } = self.pieces[i];
            let (mut near, mut far) = if is_start { (from, to) } else { (to, from) };
            if is_near(far)? {
                continue;
            }
            loop {
                let half = 0.5 * (near + far);
                if half <= near.min(far) || half >= near.max(far) {
                    return Ok((i, far));
                }
                if is_near(half)? {
                    near = half;
                } else {
                    far = half;
                }
            }
        }
        Ok(if is_start {
            (last, self.pieces[last].to)
        } else {
            (0, self.pieces[0].from)
        })
    }

    /// The unit way straight on from the end at `end`, and the way that the curve goes
    /// `back` before that. What it does nearer than `still` to its end does not count:
    /// a few control points in one place can head anywhere.
    pub fn ways_on(&self, end: f64, still: f64, back: f64) -> Result<[Vector3; 2], IntersectError> {
        let is_start = end == self.pieces[0].from;
        let (piece, _) = self.away(end, still)?;
        let Piece { from, to, .. } = self.pieces[piece];
        let on = self.direction(piece, if is_start { from } else { to })?;
        let (piece, at) = self.away(end, back)?;
        let before = self.direction(piece, at)?;
        Ok([on, before].map(|way| way * if is_start { -1.0 } else { 1.0 }))
    }

    fn chord(&self, piece: usize, from: f64, to: f64) -> Result<Chord, IntersectError> {
        Ok(Chord {
            from,
            to,
            start: self.at(from)?,
            end: self.at(to)?,
            sag: self.pieces[piece].sag(from, to),
        })
    }

    /// The chords of a piece between two parameters in order, cut where it is
    /// nearest each of `beside`.
    pub fn chords(
        &self,
        piece: usize,
        (from, to): (f64, f64),
        beside: &[Point3],
    ) -> Result<Vec<Chord>, IntersectError> {
        let mut cuts = vec![from];
        if from < to {
            cuts.push(to);
            for &p in beside {
                cuts.push(self.foot(piece, p)?.0.clamp(from, to));
            }
            cuts.sort_by(f64::total_cmp);
            cuts.dedup();
        }
        let sides = cuts.windows(2);
        sides.map(|cut| self.chord(piece, cut[0], cut[1])).collect()
    }

    /// The two halves of a chord of a piece.
    pub fn halves(&self, piece: usize, chord: &Chord) -> Result<[Chord; 2], IntersectError> {
        let half = 0.5 * (chord.from + chord.to);
        let middle = self.at(half)?;
        let own = &self.pieces[piece];
        Ok([
            Chord {
                to: half,
                end: middle,
                sag: own.sag(chord.from, half),
                ..*chord
            },
            Chord {
                from: half,
                start: middle,
                sag: own.sag(half, chord.to),
                ..*chord
            },
        ])
    }

    /// The unit direction of a piece at `t`: that of the piece as a whole where
    /// the curve stands still.
    pub fn direction(&self, piece: usize, t: f64) -> Result<Vector3, IntersectError> {
        let Piece { start, end, .. } = self.pieces[piece];
        let along = self.moving(piece, t)?.1.normalized();
        Ok(along
            .or_else(|_| (end - start).normalized())
            .unwrap_or(Vector3::ZERO))
    }

    /// The parameter of the point of a piece nearest `p`, and its distance: an end of
    /// the piece, or where the distance turns between them. If it does so at more
    /// than one place, that is one of them.
    pub fn foot(&self, piece: usize, p: Point3) -> Result<(f64, f64), IntersectError> {
        let own = &self.pieces[piece];
        let (from, to) = (own.from, own.to);
        let past = |t: f64| -> Result<(f64, f64), IntersectError> {
            let (q, along) = self.moving(piece, t)?;
            Ok(((q - p).dot(along), along.dot(along)))
        };
        let found = |t: f64| {
            let mut nearest = (t, (self.at(t)? - p).length());
            for (end, q) in [(from, own.start), (to, own.end)] {
                // Inside a tight bend the distance can turn at both ends.
                if (q - p).length() < nearest.1 {
                    nearest = (end, (q - p).length());
                }
            }
            Ok(nearest)
        };
        if past(from)?.0 >= 0.0 {
            return found(from);
        }
        if past(to)?.0 <= 0.0 {
            return found(to);
        }
        let (mut low, mut high) = (from, to);
        let mut t = 0.5 * (from + to);
        let mut before = to - from;
        loop {
            let (over, square) = past(t)?;
            if over < 0.0 {
                low = t;
            } else {
                high = t;
            }
            let step = t - over / square;
            // Beside a place twice the radius of a bend from its centre the steps go
            // to and fro and hardly get shorter.
            let is_closing = (step - t).abs() <= 0.5 * before;
            let next = if low < step && step < high && is_closing {
                step
            } else {
                0.5 * (low + high)
            };
            if over == 0.0 || next == t || next <= low || next >= high {
                return found(t);
            }
            // Not a share of `t`, which would close in on 0 for ever.
            if (next - t).abs() <= 2.0 * f64::EPSILON * from.abs().max(to.abs()) {
                return found(next);
            }
            before = (next - t).abs();
            t = next;
        }
    }

    /// The way to `p` from the point of a piece nearest it, which is at `foot`:
    /// square to the piece inside it, where rounding may have moved the foot by
    /// more than counts beside a short way.
    pub fn way_to(&self, piece: usize, foot: f64, p: Point3) -> Result<Vector3, IntersectError> {
        let way = p - self.at(foot)?;
        let Piece { from, to, .. } = self.pieces[piece];
        if foot == from || foot == to {
            return Ok(way);
        }
        let along = self.direction(piece, foot)?;
        Ok(way - along * way.dot(along))
    }

    /// The pieces that follow each other: the last piece of a closed curve comes
    /// before its first, over the seam.
    pub fn steps(&self) -> impl Iterator<Item = (usize, usize, bool)> {
        let last = self.pieces.len() - 1;
        let inside = (0..last).map(|i| (i, i + 1, false));
        inside.chain(self.closed.then_some((last, 0, true)))
    }

    /// Whether the curve ends at `t`: an end of a closed curve is its seam.
    pub fn ends_at(&self, t: f64) -> bool {
        let domain = self.side.curve.domain();
        !self.closed && (t == domain.start() || t == domain.end())
    }
}
