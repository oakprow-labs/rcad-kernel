//! A spline with a plane.
//!
//! Each Bezier piece is halved until it is simple: the height crosses each of
//! the tolerance, zero and minus the tolerance at most once in it, which the
//! signs of the Bernstein coefficients tell. A simple piece hides no visit to
//! the band or beyond it between its ends, so the ends of the pieces, in
//! order, say on which side the curve comes to the band and leaves it.
//!
//! A touch is then the least height over its stretch, by branch and bound on
//! the control points, and an end inside the band is judged by the way the
//! curve heads there.
//!
//! The heights are held times the weights. The sum of the weights is
//! positive, so a rational curve is above a level exactly where the
//! polynomial `heights - level * weights` is positive.

use super::bernstein::{extend, halve, sign_changes};
use super::{Found, Root, finite};
use crate::{Contact, IntersectError};
use geometry::{Curve, GeometryError, ParameterRange, Plane, Point3, Vector3};
use numeric::Tolerance;
use nurbs::{NurbsCurve, NurbsError};

/// The smallest weight of a piece over its largest: 2^-500. Halves and
/// products of two weights this far apart are still normal numbers.
const WEIGHT_RATIO_MIN: f64 = f64::from_bits((1023 - 500) << 52);

/// A call may halve this many times the degree times the number of Bezier
/// pieces, in all. A few for each are enough unless roots nearly merge.
const HALVINGS: usize = 64;

/// Where `curve`, whose ends are one point if it is `closed`, meets `plane`.
pub(super) fn plane(
    curve: &NurbsCurve,
    closed: bool,
    plane: &Plane,
    tolerance: Tolerance,
) -> Result<Found<'static>, IntersectError> {
    let mut height = Height::new(curve, plane, tolerance)?;
    if closed {
        height.join_ends()?;
    }
    let pieces = height.pieces()?;
    let mut budget = Budget(HALVINGS * curve.degree() * pieces.len());
    let parts = height.scan(pieces.clone(), &mut budget)?;
    let mut nodes = nodes(&parts);
    let mut roots = Vec::new();
    if nodes.iter().any(|n| !tolerance.is_zero(n.height)) {
        roots = height.roots(closed, &pieces, &parts, &mut budget)?;
    } else {
        for side in [1.0, -1.0] {
            nodes.push(height.lowest(&parts, side, &mut budget)?);
        }
    }
    let domain = curve.domain();
    let deviation = move |from: f64, to: f64| {
        // Past an end a closed curve goes on from the other.
        let wrapped = |t: f64| {
            let turn = domain.length()
                * f64::from(i8::from(t < domain.start()) - i8::from(t > domain.end()));
            (t + turn).clamp(domain.start(), domain.end())
        };
        let over_the_seam = from < domain.start() || to > domain.end();
        let (from, to) = (wrapped(from), wrapped(to));
        let is_between = |n: &&Node| {
            let (after, before) = (from < n.parameter, n.parameter < to);
            if over_the_seam {
                after || before
            } else {
                after && before
            }
        };
        let ends = [from, to].map(|t| height.at(t).map_or(f64::INFINITY, f64::abs));
        let between = nodes.iter().filter(is_between).map(|n| n.height.abs());
        between.fold(ends[0].max(ends[1]), f64::max)
    };
    Ok(Found {
        deviation: Box::new(deviation),
        roots,
    })
}

/// Any failure on a curve that was valid: a number does not fit an `f64`.
fn overflow(_: NurbsError) -> IntersectError {
    IntersectError::Geometry(GeometryError::Overflow)
}

/// The height of a curve above a plane.
struct Height {
    /// The curve seen from the plane's origin, so that rounding grows with
    /// its size from there and not with the distance of both from the
    /// world's origin.
    local: NurbsCurve,
    normal: Vector3,
    /// The largest distance of a control point from the plane's origin.
    size: f64,
    /// The same from the world's origin, or `size` if that is larger. The
    /// control points were rounded at this distance.
    farthest: f64,
    tolerance: Tolerance,
}

/// The curve's height at one parameter.
#[derive(Clone, Copy)]
struct Node {
    parameter: f64,
    height: f64,
}

/// How many more times pieces may be halved.
struct Budget(usize);

/// A part of a Bezier piece.
#[derive(Clone)]
struct Piece {
    ends: [Node; 2],
    /// How many times it was halved.
    depth: usize,
    /// The heights of the control points times their weights.
    heights: Vec<f64>,
    weights: Vec<f64>,
}

impl Height {
    fn new(
        curve: &NurbsCurve,
        plane: &Plane,
        tolerance: Tolerance,
    ) -> Result<Self, IntersectError> {
        let origin = plane.frame().origin();
        let offsets = curve.control_points().iter().map(|&p| p - origin);
        let points = offsets.clone().map(|d| Point3::new(d.x, d.y, d.z));
        let weights = curve.weights().to_vec();
        let local = NurbsCurve::new(curve.knots().clone(), points.collect(), weights);
        let size = finite(offsets.map(Vector3::length).fold(0.0, f64::max))?;
        let world = Point3::new(0.0, 0.0, 0.0);
        let distances = curve.control_points().iter().map(|&p| (p - world).length());
        Ok(Self {
            local: local.map_err(overflow)?,
            normal: plane.frame().z_axis(),
            size,
            farthest: distances.fold(size, f64::max),
            tolerance,
        })
    }

    /// Moves one end of the closed curve onto the other, the one nearer to the
    /// plane, if their heights differ by rounding only (`<=`). They are one
    /// point then, and must not be on two sides of an edge of the band.
    ///
    /// The control point is moved, not only the height at the end, so that the
    /// pieces beside the seam agree with it.
    fn join_ends(&mut self) -> Result<(), IntersectError> {
        let domain = self.local.domain();
        let [start, end] = [self.node(domain.start())?, self.node(domain.end())?];
        let rounding = self.end_rounding(start).max(self.end_rounding(end));
        if (start.height - end.height).abs() > rounding {
            return Ok(());
        }
        let mut points = self.local.control_points().to_vec();
        let last = points.len() - 1;
        if start.height.abs() <= end.height.abs() {
            points[last] = points[0];
        } else {
            points[0] = points[last];
        }
        let weights = self.local.weights().to_vec();
        let joined = NurbsCurve::new(self.local.knots().clone(), points, weights);
        self.local = joined.map_err(overflow)?;
        Ok(())
    }

    fn at(&self, parameter: f64) -> Result<f64, IntersectError> {
        let point = self.local.point_at(parameter).map_err(overflow)?;
        Ok(self.of(point))
    }

    fn of(&self, point: Point3) -> f64 {
        (point - Point3::new(0.0, 0.0, 0.0)).dot(self.normal)
    }

    /// How fast the height grows with the parameter; NaN if that does not fit
    /// an `f64`.
    fn slope(&self, parameter: f64) -> f64 {
        let derivatives = self.local.derivatives(parameter, 1).ok();
        let first = derivatives.and_then(|d| d.get(1));
        first.map_or(f64::NAN, |d| d.dot(self.normal))
    }

    fn node(&self, parameter: f64) -> Result<Node, IntersectError> {
        let height = self.at(parameter)?;
        Ok(Node { parameter, height })
    }

    /// One Bezier piece for each span between distinct knots.
    fn pieces(&self) -> Result<Vec<Piece>, IntersectError> {
        let mut knots = self.local.knots().as_slice().to_vec();
        knots.dedup();
        let spans = knots.windows(2);
        spans.map(|span| self.piece(span[0], span[1])).collect()
    }

    fn piece(&self, start: f64, end: f64) -> Result<Piece, IntersectError> {
        let part = self.local.restrict(ParameterRange::new(start, end)?);
        let part = part.map_err(overflow)?;
        let largest = part.weights().iter().copied().fold(0.0, f64::max);
        let weights: Vec<f64> = part.weights().iter().map(|w| w / largest).collect();
        if weights.iter().any(|&w| w < WEIGHT_RATIO_MIN) {
            return Err(overflow(NurbsError::WeightsTooFarApart));
        }
        let points = part.control_points().iter().zip(&weights);
        Ok(Piece {
            ends: [self.node(start)?, self.node(end)?],
            depth: 0,
            heights: points.map(|(&p, w)| w * self.of(p)).collect(),
            weights,
        })
    }

    /// The simple parts of `pieces`, which follow each other.
    fn scan(&self, pieces: Vec<Piece>, budget: &mut Budget) -> Result<Vec<Piece>, IntersectError> {
        let mut parts = Vec::new();
        let mut waiting = pieces;
        waiting.reverse();
        while let Some(piece) = waiting.pop() {
            if piece.is_simple(self.tolerance.linear(), self.rounding(piece.depth)) {
                parts.push(piece);
                continue;
            }
            let halves = self.halve(&piece, budget)?;
            let [first, second] = halves.ok_or(IntersectError::BudgetExceeded {})?;
            waiting.extend([second, first]);
        }
        Ok(parts)
    }

    /// A bound on the rounding of a control point's height after `depth`
    /// halvings. Heights that differ by no more are not told apart: in halving,
    /// in the search for a lowest point, and where an end is judged to be on
    /// the plane or level there. It never moves the tolerance.
    fn rounding(&self, depth: usize) -> f64 {
        let degree = self.local.degree();
        let steps = 8 + 4 * degree + degree * depth;
        0.5 * f64::EPSILON * steps as f64 * self.size
    }

    /// A bound on the rounding of the difference in height of two of the curve's
    /// own points, before the curve came here. It grows with their distance from
    /// the world's origin, not from the plane's.
    fn point_rounding(&self) -> f64 {
        16.0 * f64::EPSILON * self.farthest
    }

    /// As `point_rounding`, for an end of the domain, with one step of its
    /// parameter: the end of a whole turn is a rounded sum of the start and the
    /// turn.
    fn end_rounding(&self, end: Node) -> f64 {
        let step = (end.parameter * self.slope(end.parameter)).abs();
        self.point_rounding() + f64::EPSILON * step.max(0.0)
    }

    /// The two halves of `piece`, or `None` if its ends are neighbouring
    /// parameters.
    fn halve(
        &self,
        piece: &Piece,
        budget: &mut Budget,
    ) -> Result<Option<[Piece; 2]>, IntersectError> {
        let [start, end] = piece.ends;
        let Some(middle) = midpoint(start, end) else {
            return Ok(None);
        };
        let left = budget.0.checked_sub(1);
        budget.0 = left.ok_or(IntersectError::BudgetExceeded {})?;
        let middle = self.node(middle)?;
        let (heights, weights) = (halve(&piece.heights), halve(&piece.weights));
        let half = |ends, heights, weights| Piece {
            ends,
            depth: piece.depth + 1,
            heights,
            weights,
        };
        Ok(Some([
            half([start, middle], heights.0, weights.0),
            half([middle, end], heights.1, weights.1),
        ]))
    }

    /// One root for each stretch inside the band, or jump over it, of a curve
    /// of these simple `parts` that is not wholly inside. `finish` puts the ends
    /// in place of those of their stretches.
    ///
    /// The two ends of a closed curve follow each other. If only one is in the
    /// band, the other is what its stretch comes to across the seam, and tells
    /// its side.
    fn roots(
        &self,
        closed: bool,
        pieces: &[Piece],
        parts: &[Piece],
        budget: &mut Budget,
    ) -> Result<Vec<Root>, IntersectError> {
        let nodes = nodes(parts);
        let end = nodes.len() - 1;
        let is_outside = |i: &usize| !self.tolerance.is_zero(nodes[*i].height);
        let outside: Vec<usize> = (0..=end).filter(is_outside).collect();
        let (first, last) = (outside[0], outside[outside.len() - 1]);
        let mut roots = Vec::new();
        for pair in outside.windows(2) {
            let (from, to) = (pair[0], pair[1]);
            if opposite(nodes[from], nodes[to]) {
                roots.push(transversal(self.crossing(&nodes[from..=to])?));
            } else if to > from + 1 {
                let side = nodes[from].height.signum();
                roots.push(self.touch(&parts[from..to], side, budget)?);
            }
        }
        if closed && (first > 0 || last < end) {
            if opposite(nodes[last], nodes[first]) {
                let around = [&nodes[last..], &nodes[..=first]].concat();
                roots.push(transversal(self.crossing(&around)?));
            } else {
                let around = [&parts[last..], &parts[..first]].concat();
                roots.push(self.touch(&around, nodes[last].height.signum(), budget)?);
            }
            return Ok(roots);
        }
        let ends = [(End::Start, 0..first), (End::Finish, last..end)];
        for (at, stretch) in ends.into_iter().filter(|(_, part)| !part.is_empty()) {
            let part = &nodes[stretch.start..=stretch.end];
            let (near, far) = match at {
                End::Start => (part[0], part[part.len() - 1]),
                End::Finish => (part[part.len() - 1], part[0]),
            };
            let side = far.height.signum();
            let rounding = self.rounding(0) + self.end_rounding(near);
            let is_past = side * near.height <= rounding;
            if !(is_past && self.heads_for(side, at, pieces)?) {
                roots.push(self.touch(&parts[stretch], side, budget)?);
            } else if side * near.height < 0.0 {
                roots.push(transversal(self.crossing(part)?));
            } else {
                roots.push(transversal(near.parameter));
            }
        }
        Ok(roots)
    }

    /// Whether the curve, followed from its end `at`, first moves to `side` of
    /// the height it has there.
    ///
    /// On a Bezier piece seen from that end, the first control point off the
    /// height of the end says so if it is the first, third, fifth...: the
    /// height then moves away like an odd power. If it is an even one, the
    /// curve would turn back at the end.
    ///
    /// A short first piece may be flat to rounding, or nearly so, whatever the
    /// curve does. The next piece, extended back to the end, is asked then. Once
    /// the pieces so far reach the tolerance or more from the end, it has to pass
    /// through the end: if not, the curve runs level and then turns off.
    fn heads_for(&self, side: f64, at: End, pieces: &[Piece]) -> Result<bool, IntersectError> {
        let count = pieces.len();
        let domain = self.local.domain();
        let end = match at {
            End::Start => domain.start(),
            End::Finish => domain.end(),
        };
        let end_point = self.local.point_at(end).map_err(overflow)?;
        let rounding = 2.0 * self.rounding(0) + self.point_rounding();
        let mut through = None;
        for i in 0..count {
            let piece = &pieces[if at == End::Start { i } else { count - 1 - i }];
            if let Some(answer) = piece.heads_for(side, at, end, rounding, through) {
                return Ok(answer);
            }
            let [start, end] = piece.ends.map(|n| n.parameter);
            let part = self.local.restrict(ParameterRange::new(start, end)?);
            let part = part.map_err(overflow)?;
            let mut points = part.control_points().iter();
            if !points.all(|p| p.coincides_with(end_point, self.tolerance)) {
                through = Some(self.of(end_point));
            }
        }
        Ok(false)
    }

    /// The touch of a curve that comes from `side` of the plane, on a stretch
    /// made of `parts`.
    fn touch(
        &self,
        parts: &[Piece],
        side: f64,
        budget: &mut Budget,
    ) -> Result<Root, IntersectError> {
        let parameter = self.lowest(parts, side, budget)?.parameter;
        let contact = Contact::Tangent;
        Ok(Root { parameter, contact })
    }

    /// Where the curve, on `parts`, is furthest from `side` of the plane, of
    /// the points inside the band, which hold at least one end of a part.
    ///
    /// Branch and bound: a part is dropped if its control points show that it
    /// has nothing lower than the lowest point yet, to within rounding.
    fn lowest(
        &self,
        parts: &[Piece],
        side: f64,
        budget: &mut Budget,
    ) -> Result<Node, IntersectError> {
        let mut seen: Vec<Node> = parts.iter().flat_map(|p| p.ends).collect();
        let inside = seen
            .iter()
            .filter(|n| self.tolerance.is_zero(n.height))
            .min_by(|a, b| (side * a.height).total_cmp(&(side * b.height)));
        let mut lowest = *inside.ok_or(IntersectError::BudgetExceeded {})?;
        let mut waiting: Vec<Piece> = parts.iter().rev().cloned().collect();
        while let Some(part) = waiting.pop() {
            if part.lowest(side) >= side * lowest.height - self.rounding(part.depth) {
                continue;
            }
            let Some([first, second]) = self.halve(&part, budget)? else {
                continue;
            };
            let middle = second.ends[0];
            if side * middle.height < side * lowest.height && self.tolerance.is_zero(middle.height)
            {
                lowest = middle;
            }
            seen.push(middle);
            waiting.extend([second, first]);
        }
        self.polish(lowest, &seen, side)
    }

    /// The stationary point beside `lowest`, between its neighbours in `seen`,
    /// if there is one and it is as low to within rounding. The height alone
    /// places a lowest point to the root of its rounding only. A knot is kept
    /// as it is.
    fn polish(&self, lowest: Node, seen: &[Node], side: f64) -> Result<Node, IntersectError> {
        let at = lowest.parameter;
        let slope = |t: f64| side * self.slope(t);
        if slope(at) == 0.0 || self.local.knots().as_slice().contains(&at) {
            return Ok(lowest);
        }
        let parameters = seen.iter().map(|n| n.parameter);
        let below = parameters.clone().filter(|&t| t < at);
        let mut low = below.fold(f64::NEG_INFINITY, f64::max);
        let mut high = parameters.filter(|&t| t > at).fold(f64::INFINITY, f64::min);
        while !(slope(low) < 0.0 && slope(high) > 0.0) {
            match (between(low, at), between(at, high)) {
                (Some(nearer), Some(also)) => (low, high) = (nearer, also),
                _ => return Ok(lowest),
            }
        }
        while let Some(middle) = between(low, high) {
            if slope(middle) > 0.0 {
                high = middle;
            } else {
                low = middle;
            }
        }
        let node = self.node(low)?;
        let is_as_low = side * node.height <= side * lowest.height + self.rounding(0);
        let is_better = is_as_low && self.tolerance.is_zero(node.height);
        Ok(if is_better { node } else { lowest })
    }

    /// The middle one of the roots between `nodes`, the first and the last of
    /// which are on opposite sides of the plane. The first node exactly on the
    /// plane is taken as it is, so that a root at a knot is that knot. If the
    /// nodes run over the seam of a closed curve and the plane is between its
    /// two ends, the root is the nearer end.
    fn crossing(&self, nodes: &[Node]) -> Result<f64, IntersectError> {
        let off: Vec<usize> = (0..nodes.len())
            .filter(|&i| nodes[i].height != 0.0)
            .collect();
        let mut changes: Vec<_> = off.windows(2).collect();
        changes.retain(|pair| opposite(nodes[pair[0]], nodes[pair[1]]));
        let change = changes[changes.len() / 2];
        if change[1] > change[0] + 1 {
            return Ok(nodes[change[0] + 1].parameter);
        }
        self.bisect(nodes[change[0]], nodes[change[1]])
    }

    /// The parameter nearest to the plane of the two neighbouring ones that
    /// the plane is between. An error if neither is within the tolerance.
    fn bisect(&self, mut from: Node, mut to: Node) -> Result<f64, IntersectError> {
        while let Some(middle) = midpoint(from, to) {
            let middle = self.node(middle)?;
            if opposite(from, middle) {
                to = middle;
            } else {
                from = middle;
            }
        }
        let nearest = if from.height.abs() <= to.height.abs() {
            from
        } else {
            to
        };
        if self.tolerance.is_zero(nearest.height) {
            Ok(nearest.parameter)
        } else {
            Err(IntersectError::BudgetExceeded {})
        }
    }
}

impl Piece {
    /// Whether the height crosses each of `tolerance`, zero and `-tolerance`
    /// at most once, or stays within `rounding` of the one it may cross more
    /// often.
    ///
    /// The signs at the ends are those of the heights measured there. A
    /// height of exactly the tolerance is outside the band, so it counts as
    /// past that level, and the curve may still dip below it: heights `T, 0, T`
    /// have two changes. An end exactly on the plane is a root already, so
    /// there may be no other.
    fn is_simple(&self, tolerance: f64, rounding: f64) -> bool {
        let ends = self.ends.map(|end| end.height);
        let sign = |positive: bool| if positive { 1.0 } else { -1.0 };
        let at_root = ends.contains(&0.0);
        let levels = [
            (tolerance, ends.map(|h| sign(h >= tolerance)), 1),
            (0.0, ends, usize::from(!at_root)),
            (-tolerance, ends.map(|h| sign(h > -tolerance)), 1),
        ];
        levels.into_iter().all(|(level, ends, most)| {
            let above = self.heights.iter().zip(&self.weights);
            let above: Vec<f64> = above.map(|(h, w)| h - level * w).collect();
            let mut sizes = above.iter().zip(&self.weights);
            sign_changes(ends, &above[1..above.len() - 1]) <= most
                || sizes.all(|(a, w)| a.abs() <= rounding * w)
        })
    }

    /// No point of the piece is further from `side` of the plane than this.
    fn lowest(&self, side: f64) -> f64 {
        let points = self.heights.iter().zip(&self.weights);
        points
            .map(|(h, w)| side * h / w)
            .fold(f64::INFINITY, f64::min)
    }

    /// Whether the piece, extended to the parameter `end` that is before it,
    /// or after it for `End::Finish`, moves away from there to `side`; `None`
    /// if it is too flat to tell. It does not if it is not at the height
    /// `through` there, if one is given.
    ///
    /// `rounding` is that of a move in height, which the extension magnifies.
    /// Along `t^k` the first control point to move is lower than the last by the
    /// binomial of the degree over `k`, so the largest move has to be `2^degree`
    /// times the rounding. If not, the first ones may be lost in it, and with
    /// them whether `k` is odd.
    ///
    /// The parameter `end` is rounded too, by up to 16 steps as in `within`: a
    /// curve that is level a step beside its end has a slope there. If the steps
    /// are a share `s` of the piece, a control point is off by up to `s * degree`
    /// times the move of the next. Along `t^k` that move is at most `degree` times
    /// the one before, so `s * degree^2` of a move may be lost, and only the rest
    /// counts against the rounding.
    fn heads_for(
        &self,
        side: f64,
        at: End,
        end: f64,
        rounding: f64,
        through: Option<f64>,
    ) -> Option<bool> {
        let (mut heights, mut weights) = (self.heights.clone(), self.weights.clone());
        let [mut near, mut far] = self.ends.map(|n| n.parameter);
        if at == End::Finish {
            heights.reverse();
            weights.reverse();
            (near, far) = (far, near);
        }
        let by = (end - near) / (near - far);
        let (heights, weights) = (extend(&heights, by), extend(&weights, by));
        let start = (weights[0] > 0.0).then(|| heights[0] / weights[0])?;
        let degree = heights.len() as i32 - 1;
        let rounding = rounding * (1.0 + 2.0 * by).powi(degree);
        let slip = f64::from(degree) * 16.0 * f64::EPSILON * (end / (far - end)).abs();
        let moves = heights.iter().zip(&weights).skip(1);
        let moves: Vec<_> = moves.map(|(h, w)| (h - start * w, w.abs())).collect();
        let least = rounding * 2f64.powi(degree);
        let rest = 1.0 - slip * f64::from(degree);
        if moves.iter().all(|(by, w)| by.abs() * rest <= least * w) {
            return None;
        }
        let off = (rounding + slip * moves[0].0.abs()) / weights[0];
        if through.is_some_and(|height| (start - height).abs() > off) {
            return Some(false);
        }
        let next = moves.iter().skip(1).map(|(by, _)| by.abs()).chain([0.0]);
        let first = moves
            .iter()
            .zip(next)
            .position(|((by, w), next)| by.abs() > rounding * w + slip * next)?;
        Some(first % 2 == 0 && moves[first].0 * side > 0.0)
    }
}

/// An end of a curve's domain.
#[derive(Clone, Copy, PartialEq)]
enum End {
    Start,
    Finish,
}

/// The ends of `parts`, which follow each other.
fn nodes(parts: &[Piece]) -> Vec<Node> {
    let start = parts.iter().take(1).map(|p| p.ends[0]);
    start.chain(parts.iter().map(|p| p.ends[1])).collect()
}

fn transversal(parameter: f64) -> Root {
    let contact = Contact::Transversal;
    Root { parameter, contact }
}

/// Whether the plane is between two nodes, where one on it counts as below.
fn opposite(a: Node, b: Node) -> bool {
    (a.height > 0.0) != (b.height > 0.0)
}

/// The parameter halfway between two nodes, unless they are neighbours.
fn midpoint(a: Node, b: Node) -> Option<f64> {
    between(a.parameter, b.parameter)
}

/// The number halfway from `low` to `high`, if it is neither.
fn between(low: f64, high: f64) -> Option<f64> {
    let middle = low + 0.5 * (high - low);
    (low < middle && middle < high).then_some(middle)
}

#[cfg(test)]
mod tests {
    use super::{Budget, End, Height, IntersectError, Node, Piece, nodes};
    use geometry::{Frame, ParameterRange, Plane, Point3, Vector3};
    use numeric::Tolerance;
    use nurbs::{KnotVector, NurbsCurve};

    const T: f64 = 1.0 / 1024.0;

    fn piece(heights: [f64; 3]) -> Piece {
        let node = |parameter, height| Node { parameter, height };
        Piece {
            ends: [node(0.0, heights[0]), node(1.0, heights[2])],
            depth: 0,
            heights: heights.to_vec(),
            weights: vec![1.0; 3],
        }
    }

    #[test]
    fn an_end_at_exactly_the_tolerance_is_outside_the_band() {
        for (heights, simple) in [
            ([T, 0.5 * T, T], false),
            ([T, 2.0 * T, T], true),
            ([T, 0.5 * T, 0.5 * T], true),
            ([2.0 * T, T, 2.0 * T], true),
        ] {
            assert_eq!(piece(heights).is_simple(T, 0.0), simple, "{heights:?}");
            let below = heights.map(|h| -h);
            assert_eq!(piece(below).is_simple(T, 0.0), simple, "{below:?}");
        }
    }

    #[test]
    fn an_end_on_the_plane_leaves_room_for_no_other_root() {
        assert!(piece([0.0, 0.5 * T, 0.5 * T]).is_simple(T, 0.0));
        assert!(!piece([0.0, -0.5 * T, 0.5 * T]).is_simple(T, 0.0));
    }

    #[test]
    fn a_piece_within_exactly_the_rounding_of_a_level_is_simple() {
        let flat = piece([0.5 * T, -0.5 * T, 0.5 * T]);
        assert!(flat.is_simple(T, 0.5 * T));
        assert!(!flat.is_simple(T, (0.5 * T).next_down()));
    }

    #[test]
    fn a_piece_flat_to_rounding_does_not_say_where_it_heads() {
        let heads = |end: f64, rounding| {
            piece([0.0, 0.25, 0.5]).heads_for(1.0, End::Start, end, rounding, None)
        };
        assert_eq!(heads(0.0, 0.125f64.next_down()), Some(true));
        assert_eq!(heads(0.0, 0.125), None);
        assert_eq!(heads(-0.5, 0.01), Some(true));
    }

    /// Extended by half its length, the piece moves by 0.75, and its rounding is
    /// `2^degree` times as large.
    #[test]
    fn extending_a_piece_magnifies_its_rounding() {
        let mut later = piece([0.0, 0.25, 0.5]);
        (later.ends[0].parameter, later.ends[1].parameter) = (1.0, 3.0);
        let heads = |rounding| later.heads_for(1.0, End::Start, 0.0, rounding, None);
        let least = 0.75 / 4.0 / 4.0;
        assert_eq!(heads(least), None);
        assert_eq!(heads(f64::next_down(least)), Some(true));
    }

    /// 16 steps of the parameter are a sixteenth of this piece, so a quarter of its
    /// move may be lost to them, and the rest has to be more than 4 times the
    /// rounding.
    #[test]
    fn a_piece_of_few_parameters_moves_by_less_than_it_seems_to() {
        let start = 1.0;
        let mut short = piece([0.0, 0.25, 0.5]);
        let end = start + 256.0 * f64::EPSILON;
        (short.ends[0].parameter, short.ends[1].parameter) = (start, end);
        let heads = |rounding| short.heads_for(1.0, End::Start, start, rounding, None);
        let least = 0.75 * 0.5 / 4.0;
        assert_eq!(heads(least), None);
        assert_eq!(heads(f64::next_down(least)), Some(true));
    }

    /// The piece is 2^-10 long, from 1 on, so the 16 steps are 2^-38 of it and move
    /// its end by 2^-38 of twice the first move. Its weights are 1/2.
    #[test]
    fn a_piece_that_misses_the_end_by_more_than_the_rounding_heads_nowhere() {
        let step = 1.0 / 274877906944.0;
        let mut later = piece([0.0, 0.125, 0.25]);
        later.weights = vec![0.5; 3];
        (later.ends[0].parameter, later.ends[1].parameter) = (1.0, 1.0 + T);
        let heads = |height| later.heads_for(1.0, End::Start, 1.0, 0.25 * step, Some(height));
        let off = 2.0 * (0.25 * step + 0.25 * step);
        assert_eq!(heads(off), Some(true));
        assert_eq!(heads(f64::next_up(off)), Some(false));
        assert_eq!(heads(-off), Some(true));
        assert_eq!(heads(f64::next_down(-off)), Some(false));
    }

    /// Weights 1, 1, 3 are 1 + 2t^2, which is positive everywhere, and
    /// 1, 3, 5 are 1 + 4t, which is negative before -1/4.
    #[test]
    fn a_piece_extended_past_where_its_weights_vanish_does_not_say_where_it_heads() {
        let weighted = |weights: [f64; 3]| {
            let mut piece = piece([0.0, 0.25, 0.5]);
            piece.weights = weights.to_vec();
            piece.heads_for(1.0, End::Start, -0.5, 1e-9, None)
        };
        assert!(weighted([1.0, 1.0, 3.0]).is_some());
        assert_eq!(weighted([1.0, 3.0, 5.0]), None);
    }

    /// The parabola from 1 down to 0 needs one halving, at its lowest point.
    #[test]
    fn a_scan_may_use_its_whole_budget_and_no_more() {
        let tolerance = Tolerance::new(T, 1e-11).unwrap();
        let (up, along) = (Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0));
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), up, along, tolerance).unwrap();
        let side = ParameterRange::new(-1.0, 1.0).unwrap();
        let plane = Plane::new(frame, side, side, tolerance).unwrap();
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = [(0.0, 1.0), (0.5, -1.0), (1.0, 1.0)];
        let points = points.map(|(x, z)| Point3::new(x, 0.0, z)).to_vec();
        let curve = NurbsCurve::new(knots, points, vec![1.0; 3]).unwrap();
        let height = Height::new(&curve, &plane, tolerance).unwrap();
        let scan = |budget| height.scan(height.pieces().unwrap(), &mut Budget(budget));
        let ends = nodes(&scan(1).unwrap());
        let ends: Vec<f64> = ends.iter().map(|n| n.parameter).collect();
        assert_eq!(ends, [0.0, 0.5, 1.0]);
        assert_eq!(scan(0).err(), Some(IntersectError::BudgetExceeded {}));
    }
}
