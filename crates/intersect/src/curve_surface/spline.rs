//! A spline with a plane or a cylinder.
//!
//! The height of a point is its signed distance from the surface's carrier:
//! above a plane, or outside a cylinder.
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
//! The points are held times the weights. The height, or for a cylinder the
//! squared distance from the axis, is a quotient of two polynomials then, of
//! which the second is positive (see `Carrier`). So a rational curve is above a
//! level exactly where `first - level * second` is positive.

use super::bernstein::{binomials, extend, halve, sign_changes};
use super::carrier::Carrier;
use super::{Found, Root, finite};
use crate::{Contact, IntersectError};
use geometry::{Curve, Cylinder, GeometryError, ParameterRange, Plane, Point3, Vector3};
use numeric::Tolerance;
use nurbs::{NurbsCurve, NurbsError};

/// The smallest weight of a piece over its largest: 2^-500. Halves and
/// products of two weights this far apart are still normal numbers.
const WEIGHT_RATIO_MIN: f64 = f64::from_bits((1023 - 500) << 52);

/// A call may halve this many times the degree of the carrier's quotient times the
/// number of Bezier pieces, in all. A few for each are enough unless roots nearly
/// merge.
const HALVINGS: usize = 64;

/// To say that a level curve does not head to a side, it has to move more than this
/// many times as far as a slope that is lost in the rounding could have moved it. If
/// it does not, a longer piece may still show the slope.
const CLEARLY: f64 = 8.0;

/// Where `curve`, whose ends are one point if it is `closed`, meets `plane`.
pub(super) fn plane(
    curve: &NurbsCurve,
    closed: bool,
    plane: &Plane,
    tolerance: Tolerance,
) -> Result<Found<'static>, IntersectError> {
    let frame = plane.frame();
    let carrier = Carrier::Plane(frame.z_axis());
    meet(
        Height::new(curve, carrier, frame.origin(), tolerance)?,
        closed,
    )
}

/// Where `curve`, whose ends are one point if it is `closed`, meets `cylinder`.
pub(super) fn cylinder(
    curve: &NurbsCurve,
    closed: bool,
    cylinder: &Cylinder,
    tolerance: Tolerance,
) -> Result<Found<'static>, IntersectError> {
    let frame = cylinder.frame();
    let carrier = Carrier::Cylinder([frame.x_axis(), frame.y_axis()], cylinder.radius());
    meet(
        Height::new(curve, carrier, frame.origin(), tolerance)?,
        closed,
    )
}

fn meet(mut height: Height, closed: bool) -> Result<Found<'static>, IntersectError> {
    if closed {
        height.join_ends()?;
    }
    let pieces = height.pieces()?;
    let (nodes, roots) = height.solve(closed, &pieces, &mut height.budget(&pieces))?;
    let domain = height.local.domain();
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
        turning: Vec::new(),
    })
}

/// Any failure on a curve that was valid: a number does not fit an `f64`.
fn overflow(_: NurbsError) -> IntersectError {
    IntersectError::Geometry(GeometryError::Overflow)
}

/// The height of a curve above a carrier.
struct Height {
    /// The curve seen from the carrier's origin, so that rounding grows with
    /// its size from there and not with the distance of both from the
    /// world's origin.
    local: NurbsCurve,
    carrier: Carrier,
    /// The largest distance of a control point from the carrier's origin.
    size: f64,
    /// The largest distance of a control point from the world's origin, or `size`
    /// if that is larger. The control points were rounded at this distance.
    farthest: f64,
    /// The height at both ends of a closed curve, if they are one point: moving
    /// one to the other leaves it a rounding error away.
    seam: Option<f64>,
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
    carrier: Carrier,
    /// The carrier's coordinates of the control points times their weights, one
    /// row for each coordinate.
    rows: Vec<Vec<f64>>,
    weights: Vec<f64>,
}

impl Height {
    fn new(
        curve: &NurbsCurve,
        carrier: Carrier,
        origin: Point3,
        tolerance: Tolerance,
    ) -> Result<Self, IntersectError> {
        let offsets = curve.control_points().iter().map(|&p| p - origin);
        let points = offsets.clone().map(|d| Point3::new(d.x, d.y, d.z));
        let weights = curve.weights().to_vec();
        let local = NurbsCurve::new(curve.knots().clone(), points.collect(), weights);
        let size = finite(offsets.map(Vector3::length).fold(0.0, f64::max))?;
        if let Carrier::Cylinder(..) = carrier {
            finite(size * size)?;
        }
        let world = Point3::new(0.0, 0.0, 0.0);
        let distances = curve.control_points().iter().map(|&p| (p - world).length());
        Ok(Self {
            local: local.map_err(overflow)?,
            carrier,
            size,
            farthest: distances.fold(size, f64::max),
            seam: None,
            tolerance,
        })
    }

    fn budget(&self, pieces: &[Piece]) -> Budget {
        let degree = self.carrier.quotient_degree(self.local.degree());
        Budget(HALVINGS * degree * pieces.len())
    }

    /// The curve's points between which it hides nothing, and the roots. If it
    /// lies in the carrier there are none, and its highest and lowest points are
    /// among the first.
    fn solve(
        &self,
        closed: bool,
        pieces: &[Piece],
        budget: &mut Budget,
    ) -> Result<(Vec<Node>, Vec<Root>), IntersectError> {
        let parts = self.scan(pieces.to_vec(), budget)?;
        let mut nodes = nodes(&parts);
        if nodes.iter().any(|n| !self.tolerance.is_zero(n.height)) {
            let roots = self.roots(closed, pieces, &parts, budget)?;
            return Ok((nodes, roots));
        }
        for side in [1.0, -1.0] {
            nodes.push(self.lowest(&parts, side, budget)?);
        }
        Ok((nodes, Vec::new()))
    }

    /// Moves one end of the closed curve to the height of the other, the one
    /// nearer to the carrier, if they differ by rounding only (`<=`). They are one
    /// point then, and must not be on two sides of an edge of the band.
    ///
    /// The control point is moved, not only the height at the end, so that the
    /// pieces beside the seam agree with it. It moves straight up or down: the
    /// ends may be further apart along a cylinder.
    fn join_ends(&mut self) -> Result<(), IntersectError> {
        let domain = self.local.domain();
        let [start, end] = [self.node(domain.start())?, self.node(domain.end())?];
        let rounding = self.end_rounding(start).max(self.end_rounding(end));
        if (start.height - end.height).abs() > rounding {
            return Ok(());
        }
        let mut points = self.local.control_points().to_vec();
        let (height, moved, by) = if start.height.abs() <= end.height.abs() {
            let last = points.len() - 1;
            (start.height, last, start.height - end.height)
        } else {
            (end.height, 0, end.height - start.height)
        };
        points[moved] = points[moved] + self.carrier.up(points[moved]) * by;
        let weights = self.local.weights().to_vec();
        let joined = NurbsCurve::new(self.local.knots().clone(), points, weights);
        self.local = joined.map_err(overflow)?;
        self.seam = Some(height);
        Ok(())
    }

    fn at(&self, parameter: f64) -> Result<f64, IntersectError> {
        let domain = self.local.domain();
        if let Some(height) = self.seam
            && [domain.start(), domain.end()].contains(&parameter)
        {
            return Ok(height);
        }
        let point = self.local.point_at(parameter).map_err(overflow)?;
        Ok(self.carrier.height(point))
    }

    /// How fast the height grows with the parameter; NaN if that does not fit
    /// an `f64`, and zero on the axis of a cylinder.
    fn slope(&self, parameter: f64) -> f64 {
        let derivatives = self.local.derivatives(parameter, 1).ok();
        let slope = derivatives.and_then(|d| Some(d.get(1)?.dot(self.carrier.up(d.point()))));
        slope.unwrap_or(f64::NAN)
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
        let points = part.control_points().iter();
        let from = points.map(|&p| p - Point3::new(0.0, 0.0, 0.0));
        let from: Vec<_> = from.map(|v| self.carrier.coordinates(v)).collect();
        let row = |i: usize| from.iter().zip(&weights).map(|(v, w)| w * v[i]).collect();
        Ok(Piece {
            ends: [self.node(start)?, self.node(end)?],
            depth: 0,
            carrier: self.carrier,
            rows: (0..from[0].len()).map(row).collect(),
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
    /// halvings, and for a cylinder of the products of `degree + 1` terms in its
    /// quotient. Heights that differ by no more are not told apart: in halving,
    /// in the search for a lowest point, and where an end is judged to be on
    /// the carrier or level there. It never moves the tolerance.
    fn rounding(&self, depth: usize) -> f64 {
        let degree = self.local.degree();
        let products = match self.carrier {
            Carrier::Plane(_) => 0,
            Carrier::Cylinder(..) => degree + 4,
        };
        let steps = 8 + 4 * degree + degree * depth + products;
        0.5 * f64::EPSILON * steps as f64 * self.size
    }

    /// A bound on the rounding of the difference in height of two of the curve's
    /// own points, before the curve came here. It grows with their distance from
    /// the world's origin, not from the carrier's.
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
        let (first, second) = piece.rows.iter().map(|row| halve(row)).unzip();
        let weights = halve(&piece.weights);
        let half = |ends, rows, weights| Piece {
            ends,
            depth: piece.depth + 1,
            carrier: piece.carrier,
            rows,
            weights,
        };
        Ok(Some([
            half([start, middle], first, weights.0),
            half([middle, end], second, weights.1),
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
                through = Some(self.carrier.height(end_point));
            }
        }
        Ok(false)
    }

    /// The touch of a curve that comes from `side` of the carrier, on a stretch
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

    /// Where the curve, on `parts`, is furthest from `side` of the carrier, of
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
    /// which are on opposite sides of the carrier. The first node exactly on it
    /// is taken as it is, so that a root at a knot is that knot. If the nodes run
    /// over the seam of a closed curve and the carrier is between its two ends,
    /// the root is the nearer end.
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

    /// The parameter nearest to the carrier of the two neighbouring ones that
    /// it is between. An error if neither is within the tolerance.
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
    /// have two changes. An end exactly on the carrier is a root already, so
    /// there may be no other. A cylinder thinner than the tolerance has nothing
    /// at the last level.
    fn is_simple(&self, tolerance: f64, rounding: f64) -> bool {
        let (values, weights) = self.carrier.quotient(&self.rows, &self.weights);
        let ends = self.ends.map(|end| end.height);
        let sign = |positive: bool| if positive { 1.0 } else { -1.0 };
        let at_root = ends.contains(&0.0);
        let levels = [
            (tolerance, ends.map(|h| sign(h >= tolerance)), 1),
            (0.0, ends, usize::from(!at_root)),
            (-tolerance, ends.map(|h| sign(h > -tolerance)), 1),
        ];
        levels.into_iter().all(|(height, ends, most)| {
            let Some(level) = self.carrier.quotient_at(height) else {
                return true;
            };
            let above = values.iter().zip(&weights);
            let above: Vec<f64> = above.map(|(v, w)| v - level * w).collect();
            if sign_changes(ends, &above[1..above.len() - 1]) <= most {
                return true;
            }
            let rounding = self.quotient_rounding(rounding);
            let mut sizes = above.iter().zip(&weights);
            sizes.all(|(a, w)| a.abs() <= rounding * w)
        })
    }

    fn quotient_rounding(&self, rounding: f64) -> f64 {
        self.carrier
            .quotient_rounding(rounding, &self.rows, &self.weights)
    }

    /// No point of the piece is further from `side` of the carrier than this.
    fn lowest(&self, side: f64) -> f64 {
        let (values, weights) = self.carrier.quotient(&self.rows, &self.weights);
        let points = values.iter().zip(&weights);
        points
            .map(|(v, w)| side * self.carrier.height_at(v / w))
            .fold(f64::INFINITY, f64::min)
    }

    /// Whether the piece, extended to the parameter `end` that is before it,
    /// or after it for `End::Finish`, moves away from there to `side`; `None`
    /// if it is too flat to tell. It does not if it is not at the height
    /// `through` there, if one is given.
    ///
    /// The moves, and the degree, are those of the carrier's quotient.
    /// `rounding` is that of a move in height, which the extension magnifies.
    /// Along `t^k` the control point `k` is the first to move, and `i` moves as
    /// many times as far as there are ways to choose `k` of `i`. So the first to
    /// move by more than the rounding tells the power, unless the first move of a
    /// lower one is lost in it. That is ruled out if some control point moves
    /// further than the lower power could then have moved it, or `CLEARLY` times
    /// further if the answer is no. If the very first moves, there is no lower
    /// power: the curve has a slope, however little the others move.
    ///
    /// The parameter `end` is rounded too, by up to 16 steps as in `within`: a
    /// curve that is level a step beside its end has a slope there. If the steps
    /// are a share `s` of the piece, a control point is off by up to `s * degree`
    /// times the move of the next. Along `t^k` that move is at most `degree` times
    /// the one before, so `s * degree^2` of a move may be lost, and only the rest
    /// counts against the rounding. If that is all of it, the piece is too short.
    fn heads_for(
        &self,
        side: f64,
        at: End,
        end: f64,
        rounding: f64,
        through: Option<f64>,
    ) -> Option<bool> {
        let (mut rows, mut weights) = (self.rows.clone(), self.weights.clone());
        let [mut near, mut far] = self.ends.map(|n| n.parameter);
        if at == End::Finish {
            rows.iter_mut().for_each(|row| row.reverse());
            weights.reverse();
            (near, far) = (far, near);
        }
        let by = (end - near) / (near - far);
        let rows: Vec<_> = rows.iter().map(|row| extend(row, by)).collect();
        let weights = extend(&weights, by);
        (weights[0] > 0.0).then_some(())?;
        let (values, squares) = self.carrier.quotient(&rows, &weights);
        let start = values[0] / squares[0];
        let degree = values.len() as i32 - 1;
        let rounding = self.quotient_rounding(rounding) * (1.0 + 2.0 * by).powi(degree);
        let weights = squares;
        let slip = f64::from(degree) * 16.0 * f64::EPSILON * (end / (far - end)).abs();
        let moves = values.iter().zip(&weights).skip(1);
        let moves: Vec<_> = moves.map(|(v, w)| (v - start * w, w.abs())).collect();
        let next = moves.iter().skip(1).map(|(by, _)| by.abs()).chain([0.0]);
        let first = moves
            .iter()
            .zip(next)
            .position(|((by, w), next)| by.abs() > rounding * w + slip * next)?;
        let rest = 1.0 - slip * f64::from(degree);
        let ways: Vec<_> = (1..=moves.len()).map(binomials).collect();
        let answer = first % 2 == 0 && moves[first].0 * side > 0.0;
        let lost = if answer { rounding } else { CLEARLY * rounding };
        let may_be_lost = |power: usize| {
            let mut later = moves.iter().zip(&ways).skip(power);
            later.all(|((by, w), ways)| by.abs() * rest <= lost * w * ways[power])
        };
        if rest <= 0.0 || (1..=first).any(may_be_lost) {
            return None;
        }
        let off = (rounding + slip * moves[0].0.abs()) / weights[0];
        let through = through.and_then(|height| self.carrier.quotient_at(height));
        if through.is_some_and(|value| (start - value).abs() > off) {
            return Some(false);
        }
        Some(answer)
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

/// Whether the carrier is between two nodes, where one on it counts as below.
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
    use super::{Budget, Carrier, End, Height, IntersectError, Node, Piece, nodes};
    use crate::Contact::{Tangent, Transversal};
    use geometry::{Point3, Vector3};
    use numeric::Tolerance;
    use nurbs::{KnotVector, NurbsCurve};
    use std::f64::consts::TAU;

    const T: f64 = 1.0 / 1024.0;

    fn piece(heights: [f64; 3]) -> Piece {
        let node = |parameter, height| Node { parameter, height };
        Piece {
            ends: [node(0.0, heights[0]), node(1.0, heights[2])],
            depth: 0,
            carrier: Carrier::Plane(Vector3::new(0.0, 0.0, 1.0)),
            rows: vec![heights.to_vec()],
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
        assert_eq!(heads(0.0, 0.25f64.next_down()), Some(true));
        assert_eq!(heads(0.0, 0.25), None);
        assert_eq!(heads(-0.5, 0.01), Some(true));
    }

    /// The cubic `3 t^3`, over a piece from `start` of these many steps.
    fn level(start: f64, steps: f64) -> Piece {
        let node = |parameter, height| Node { parameter, height };
        let end = start + steps * f64::EPSILON;
        Piece {
            ends: [node(start, 0.0), node(end, 3.0)],
            rows: vec![vec![0.0, 0.0, 0.0, 1.5]],
            weights: vec![0.5; 4],
            ..piece([0.0; 3])
        }
    }

    /// A slope that is lost in the rounding could move the last point by 3 times that.
    /// To say no takes 8 times as much, because a longer piece may still say yes.
    #[test]
    fn a_level_piece_says_where_it_heads_if_no_lost_slope_moves_it_as_far() {
        let heads = |side: f64, rounding: f64| {
            level(0.0, 1.0).heads_for(side, End::Start, 0.0, rounding, None)
        };
        for (side, least) in [(1.0, 1.0), (-1.0, 0.125)] {
            assert_eq!(heads(side, least), None);
            assert_eq!(heads(side, least.next_down()), Some(side > 0.0));
        }
    }

    /// 16 steps of the parameter are a sixteenth of the piece, so nine sixteenths of
    /// its move may be lost to them.
    #[test]
    fn a_level_piece_of_few_parameters_counts_for_less() {
        let heads = |rounding| level(1.0, 256.0).heads_for(1.0, End::Start, 1.0, rounding, None);
        let least = 1.0 - 9.0 / 16.0;
        assert_eq!(heads(least), None);
        assert_eq!(heads(f64::next_down(least)), Some(true));
    }

    /// Extended by half its length, the piece first moves by 0.375, and its
    /// rounding is `2^degree` times as large.
    #[test]
    fn extending_a_piece_magnifies_its_rounding() {
        let mut later = piece([0.0, 0.25, 0.5]);
        (later.ends[0].parameter, later.ends[1].parameter) = (1.0, 3.0);
        let heads = |rounding| later.heads_for(1.0, End::Start, 0.0, rounding, None);
        let least = 0.375 / 4.0;
        assert_eq!(heads(least), None);
        assert_eq!(heads(f64::next_down(least)), Some(true));
    }

    /// 16 steps of the parameter are a sixteenth of this piece, so an eighth of its
    /// second move may be lost from its first, and the rest has to be more than the
    /// rounding.
    #[test]
    fn a_piece_of_few_parameters_moves_by_less_than_it_seems_to() {
        let start = 1.0;
        let mut short = piece([0.0, 0.25, 0.5]);
        let end = start + 256.0 * f64::EPSILON;
        (short.ends[0].parameter, short.ends[1].parameter) = (start, end);
        let heads = |rounding| short.heads_for(1.0, End::Start, start, rounding, None);
        let least = 0.25 - 0.5 / 8.0;
        assert_eq!(heads(least), None);
        assert_eq!(heads(f64::next_down(least)), Some(true));
    }

    /// 16 steps of the parameter are a quarter of a piece of 64, and times the square of
    /// the degree they are all of it.
    #[test]
    fn a_piece_of_too_few_parameters_does_not_say_where_it_heads() {
        let heads = |steps: f64| {
            let mut short = piece([0.0, 0.25, 0.25]);
            let end = 1.0 + steps * f64::EPSILON;
            (short.ends[0].parameter, short.ends[1].parameter) = (1.0, end);
            short.heads_for(1.0, End::Start, 1.0, 1e-9, None)
        };
        assert_eq!(heads(64.0), None);
        assert_eq!(heads(65.0), Some(true));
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

    /// The last point moves by twice the rounding, which a slope lost in it could do.
    #[test]
    fn a_flat_piece_that_misses_the_end_leaves_the_answer_to_the_next() {
        let flat = piece([T, T, 2.0 * T]);
        let heads = |through| flat.heads_for(1.0, End::Start, 0.0, 0.5 * T, through);
        assert_eq!([None, Some(0.0)].map(heads), [None; 2]);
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

    const ACROSS: [Vector3; 2] = [Vector3::new(1.0, 0.0, 0.0), Vector3::new(0.0, 1.0, 0.0)];

    /// A piece in the plane `y = 0` with these distances from the axis, and a
    /// cylinder of radius 1.
    fn out_from_the_axis(distances: &[f64], weights: &[f64]) -> Piece {
        let node = |parameter, distance: f64| Node {
            parameter,
            height: distance - 1.0,
        };
        let last = distances.len() - 1;
        let row = distances.iter().zip(weights).map(|(d, w)| d * w);
        Piece {
            ends: [node(0.0, distances[0]), node(1.0, distances[last])],
            depth: 0,
            carrier: Carrier::Cylinder(ACROSS, 1.0),
            rows: vec![row.collect(), vec![0.0; last + 1]],
            weights: weights.to_vec(),
        }
    }

    /// The square of a distance is off by twice the distance times its rounding.
    #[test]
    fn a_piece_within_the_rounding_of_a_wall_is_simple() {
        let e = 1.0 / 1048576.0;
        for weight in [1.0, 0.25] {
            let flat = out_from_the_axis(&[1.0 + e, 1.0 - e, 1.0 + e], &[weight; 3]);
            assert!(flat.is_simple(T, e));
            assert!(!flat.is_simple(T, e * (1.0 - e)));
        }
    }

    /// The first control point of a line's squared distance moves by the length
    /// over the degree, whatever the degree is.
    #[test]
    fn a_piece_that_leaves_a_wall_says_so_if_it_moves_enough() {
        let far = 1.0 / 1024.0;
        for degree in [1, 12, 13, 25] {
            let along = (0..=degree).map(|i| 1.0 + far * f64::from(i) / f64::from(degree));
            let along: Vec<f64> = along.collect();
            let out = out_from_the_axis(&along, &vec![1.0; along.len()]);
            let heads = |rounding| out.heads_for(1.0, End::Start, 0.0, rounding, None);
            let least = far / f64::from(2 * degree);
            assert_eq!(heads(least), None, "{degree}");
            assert_eq!(heads(least * (1.0 - 2.0 * far)), Some(true), "{degree}");
        }
    }

    /// The first control point to move along `t^power` is the one at `power`. If that
    /// move is lost in the rounding, the next one says that the power is `power + 1`:
    /// it is higher, but may be over the rounding. Squares of distances near 1 are
    /// themselves rounded, by less than 1e-14.
    #[test]
    fn a_power_whose_first_move_is_lost_in_rounding_is_not_taken_for_the_next() {
        let far = 1.0 / 256.0;
        for (degree, power) in (1..=25).flat_map(|n| (1..=n).map(move |k| (n, k))) {
            let choose = |n: usize| (0..power).fold(1.0, |all, j| all * (n as f64 - j as f64));
            let along: Vec<f64> = (0..=degree).map(|i| choose(i) / choose(degree)).collect();
            let level = Piece {
                rows: vec![along.clone()],
                weights: vec![1.0; along.len()],
                ..piece([0.0, 0.5, 1.0])
            };
            let out: Vec<f64> = along.iter().map(|h| 1.0 + far * h).collect();
            let out = out_from_the_axis(&out, &level.weights);
            for (piece, whole) in [(level, 1.0), (out, far)] {
                let degree = piece.carrier.quotient_degree(degree);
                let first = whole * choose(power) / choose(degree);
                let heads = |rounding| piece.heads_for(1.0, End::Start, 0.0, rounding, None);
                let about = format!("t^{power} at degree {degree}");
                for half in 0..20 {
                    let share = 1.01 * 2f64.powf(0.5 * f64::from(half));
                    if first * share > 1e-14 {
                        assert_eq!(heads(first * share), None, "{about}, {share}");
                    }
                    if first / share > 1e-14 {
                        let answer = heads(first / share);
                        let is_right = answer.is_none_or(|heads| heads == (power % 2 == 1));
                        assert!(is_right, "{about}, 1 / {share}");
                        let is_clear = share > 8.0 && 2 * power <= degree;
                        assert!(answer.is_some() || !is_clear, "{about}, 1 / {share}");
                    }
                }
            }
        }
    }

    /// As for a plane, though the square of a negative weight is positive.
    #[test]
    fn a_piece_beside_a_wall_whose_weights_vanish_does_not_say_where_it_heads() {
        let weighted = |weights: [f64; 3]| {
            let piece = out_from_the_axis(&[1.0, 1.25, 1.5], &weights);
            piece.heads_for(1.0, End::Start, -0.5, 1e-9, None)
        };
        assert!(weighted([1.0, 1.0, 3.0]).is_some());
        assert_eq!(weighted([1.0, 3.0, 5.0]), None);
    }

    /// The start is nearer to the axis than the tolerance, inside a wall that is too.
    #[test]
    fn a_line_from_inside_a_thin_cylinder_crosses_it_if_it_is_on_its_way_out() {
        let tolerance = Tolerance::new(T, 1e-11).unwrap();
        let wall = Carrier::Cylinder(ACROSS, 0.75 * T);
        let origin = Point3::new(0.0, 0.0, 0.0);
        for (from, contact) in [(-0.25 * T, Tangent), (0.25 * T, Transversal)] {
            let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let points = [from, 1.0].map(|x| Point3::new(x, 0.25 * T, 0.0));
            let line = NurbsCurve::new(knots, points.to_vec(), vec![1.0; 2]).unwrap();
            let height = Height::new(&line, wall, origin, tolerance).unwrap();
            let pieces = height.pieces().unwrap();
            let mut budget = height.budget(&pieces);
            let (_, roots) = height.solve(false, &pieces, &mut budget).unwrap();
            let contacts: Vec<_> = roots.iter().map(|root| root.contact).collect();
            assert_eq!(contacts, [contact]);
        }
    }

    /// The steps for a line are 12, one more for each halving, and 5 for the
    /// products of a cylinder.
    #[test]
    fn a_cylinder_allows_for_the_rounding_of_the_products_too() {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = [0.0, 1.0].map(|x| Point3::new(x, 0.0, 0.0)).to_vec();
        let line = NurbsCurve::new(knots, points, vec![1.0; 2]).unwrap();
        let steps = |carrier, depth| {
            let origin = Point3::new(0.0, 0.0, 0.0);
            let height = Height::new(&line, carrier, origin, Tolerance::default()).unwrap();
            height.rounding(depth) / (0.5 * f64::EPSILON)
        };
        assert_eq!(
            [0, 3].map(|depth| steps(Carrier::Plane(ACROSS[0]), depth)),
            [12.0, 15.0]
        );
        let wall = Carrier::Cylinder(ACROSS, 1.0);
        assert_eq!([0, 3].map(|depth| steps(wall, depth)), [17.0, 20.0]);
    }

    /// The oblique ellipse in the cylinder of radius 10 as `count` cubics through
    /// its points, which leave the wall between them, with the axis moved by `by`.
    fn fitted_edge(count: usize, by: f64) -> Height {
        let (mut knots, mut points) = (vec![0.0; 2], Vec::new());
        for i in 0..=count {
            let at = TAU * i as f64 / count as f64;
            let (sin, cos) = at.sin_cos();
            let on = Point3::new(10.0 * cos, 10.0 * sin, 5.0 * sin);
            let arm = Vector3::new(-10.0 * sin, 10.0 * cos, 5.0 * cos) * (TAU / count as f64 / 3.0);
            points.extend([on - arm, on + arm]);
            knots.extend([at; 2]);
        }
        knots.extend([TAU; 2]);
        let last = points.len() - 1;
        points[0] = Point3::new(10.0, 0.0, 0.0);
        points[last] = points[0];
        let knots = KnotVector::new(3, knots).unwrap();
        let curve = NurbsCurve::new(knots, points, vec![1.0; last + 1]).unwrap();
        let (carrier, origin) = (Carrier::Cylinder(ACROSS, 10.0), Point3::new(by, 0.0, 0.0));
        Height::new(&curve, carrier, origin, Tolerance::default()).unwrap()
    }

    /// How many halvings `height` takes, of how many, for a closed curve.
    fn halvings(mut height: Height) -> (usize, usize) {
        height.join_ends().unwrap();
        let pieces = height.pieces().unwrap();
        let mut budget = height.budget(&pieces);
        let whole = budget.0;
        height.solve(true, &pieces, &mut budget).unwrap();
        (whole - budget.0, whole)
    }

    #[test]
    fn a_fitted_edge_takes_less_than_a_tenth_of_its_budget() {
        for count in [16, 50, 64, 200] {
            for by in [0.0, 0.01, 0.3, 0.999, 1.0, 1.001, 3.0, 100.0] {
                let (used, whole) = halvings(fitted_edge(count, by * 1e-5));
                assert_eq!(whole, 64 * 2 * 3 * count);
                assert!(10 * used < whole, "{count} cubics, {by}: {used} of {whole}");
            }
        }
    }

    /// The parabola from 1 down to 0 needs one halving, at its lowest point.
    #[test]
    fn a_scan_may_use_its_whole_budget_and_no_more() {
        let tolerance = Tolerance::new(T, 1e-11).unwrap();
        let (up, origin) = (Vector3::new(0.0, 0.0, 1.0), Point3::new(0.0, 0.0, 0.0));
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = [(0.0, 1.0), (0.5, -1.0), (1.0, 1.0)];
        let points = points.map(|(x, z)| Point3::new(x, 0.0, z)).to_vec();
        let curve = NurbsCurve::new(knots, points, vec![1.0; 3]).unwrap();
        let height = Height::new(&curve, Carrier::Plane(up), origin, tolerance).unwrap();
        let scan = |budget| height.scan(height.pieces().unwrap(), &mut Budget(budget));
        let ends = nodes(&scan(1).unwrap());
        let ends: Vec<f64> = ends.iter().map(|n| n.parameter).collect();
        assert_eq!(ends, [0.0, 0.5, 1.0]);
        assert_eq!(scan(0).err(), Some(IntersectError::BudgetExceeded {}));
    }
}
