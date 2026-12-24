//! A spline with a plane.
//!
//! Each Bezier piece is halved until it is simple: the height crosses each of
//! the tolerance, zero and minus the tolerance at most once in it, which the
//! signs of the Bernstein coefficients tell. A simple piece hides no visit to
//! the band or beyond it between its ends, so the ends of the pieces, in
//! order, say on which side the curve comes to the band and leaves it.
//!
//! The heights are held times the weights. The sum of the weights is
//! positive, so a rational curve is above a level exactly where the
//! polynomial `heights - level * weights` is positive.

use super::bernstein::{halve, sign_changes};
use super::{Found, Root, finite};
use crate::{Contact, IntersectError};
use geometry::{GeometryError, ParameterRange, Plane, Point3, Vector3};
use numeric::Tolerance;
use nurbs::{NurbsCurve, NurbsError};

/// The smallest weight of a piece over its largest: 2^-500. Halves and
/// products of two weights this far apart are still normal numbers.
const WEIGHT_RATIO_MIN: f64 = f64::from_bits((1023 - 500) << 52);

/// A call may halve this many times the degree times the number of Bezier
/// pieces, in all. A few for each are enough unless roots nearly merge.
const HALVINGS: usize = 64;

/// Where `curve` crosses `plane`. A touch, an end inside the band and a curve
/// that lies in the plane are not solved yet.
pub(super) fn plane(
    curve: &NurbsCurve,
    plane: &Plane,
    tolerance: Tolerance,
) -> Result<Found<'static>, IntersectError> {
    let height = Height::new(curve, plane, tolerance)?;
    let pieces = height.pieces()?;
    let budget = HALVINGS * curve.degree() * pieces.len();
    let nodes = height.scan(pieces, budget)?;
    let roots = height.crossings(&nodes)?;
    let deviation = move |from: f64, to: f64| {
        let ends = [from, to].map(|t| height.at(t).map_or(f64::INFINITY, f64::abs));
        let between = nodes
            .iter()
            .filter(|n| from < n.parameter && n.parameter < to);
        between
            .map(|n| n.height.abs())
            .fold(ends[0].max(ends[1]), f64::max)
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
    tolerance: Tolerance,
}

/// The curve's height at one parameter.
#[derive(Clone, Copy)]
struct Node {
    parameter: f64,
    height: f64,
}

/// A part of a Bezier piece.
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
        Ok(Self {
            local: local.map_err(overflow)?,
            normal: plane.frame().z_axis(),
            size: finite(offsets.map(Vector3::length).fold(0.0, f64::max))?,
            tolerance,
        })
    }

    fn at(&self, parameter: f64) -> Result<f64, IntersectError> {
        let point = self.local.point_at(parameter).map_err(overflow)?;
        Ok(self.of(point))
    }

    fn of(&self, point: Point3) -> f64 {
        (point - Point3::new(0.0, 0.0, 0.0)).dot(self.normal)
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

    /// The ends of the simple parts of `pieces`, which follow each other,
    /// after no more than `budget` halvings.
    fn scan(&self, pieces: Vec<Piece>, budget: usize) -> Result<Vec<Node>, IntersectError> {
        let mut left = budget;
        let mut nodes: Vec<Node> = pieces.iter().take(1).map(|p| p.ends[0]).collect();
        let mut waiting = pieces;
        waiting.reverse();
        while let Some(piece) = waiting.pop() {
            if piece.is_simple(self.tolerance.linear(), self.rounding(piece.depth)) {
                nodes.push(piece.ends[1]);
                continue;
            }
            left = left
                .checked_sub(1)
                .ok_or(IntersectError::BudgetExceeded {})?;
            let [first, second] = self.halve(&piece)?;
            waiting.extend([second, first]);
        }
        Ok(nodes)
    }

    /// A bound on the rounding of a control point's height after `depth`
    /// halvings. It only stops the halving of a part that is flat to within
    /// it, and never moves the tolerance.
    fn rounding(&self, depth: usize) -> f64 {
        let degree = self.local.degree();
        let steps = 8 + 4 * degree + degree * depth;
        0.5 * f64::EPSILON * steps as f64 * self.size
    }

    fn halve(&self, piece: &Piece) -> Result<[Piece; 2], IntersectError> {
        let [start, end] = piece.ends;
        let middle = midpoint(start, end).ok_or(IntersectError::BudgetExceeded {})?;
        let middle = self.node(middle)?;
        let (heights, weights) = (halve(&piece.heights), halve(&piece.weights));
        let half = |ends, heights, weights| Piece {
            ends,
            depth: piece.depth + 1,
            heights,
            weights,
        };
        Ok([
            half([start, middle], heights.0, weights.0),
            half([middle, end], heights.1, weights.1),
        ])
    }

    /// One root for each time the curve goes from one side of the band to the
    /// other.
    fn crossings(&self, nodes: &[Node]) -> Result<Vec<Root>, IntersectError> {
        let is_outside = |i: &usize| !self.tolerance.is_zero(nodes[*i].height);
        let outside: Vec<usize> = (0..nodes.len()).filter(is_outside).collect();
        if outside.first() != Some(&0) || outside.last() != Some(&(nodes.len() - 1)) {
            return Err(IntersectError::UnsupportedCurve);
        }
        let mut roots = Vec::new();
        for pair in outside.windows(2) {
            let (from, to) = (pair[0], pair[1]);
            if opposite(nodes[from], nodes[to]) {
                let parameter = self.crossing(&nodes[from..=to])?;
                let contact = Contact::Transversal;
                roots.push(Root { parameter, contact });
            } else if to > from + 1 {
                return Err(IntersectError::UnsupportedCurve);
            }
        }
        Ok(roots)
    }

    /// The middle one of the roots between `nodes`, the first and the last of
    /// which are on opposite sides of the plane. The first node exactly on the
    /// plane is taken as it is, so that a root at a knot is that knot.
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
}

/// Whether the plane is between two nodes, where one on it counts as below.
fn opposite(a: Node, b: Node) -> bool {
    (a.height > 0.0) != (b.height > 0.0)
}

/// The parameter halfway between two nodes, unless they are neighbours.
fn midpoint(a: Node, b: Node) -> Option<f64> {
    let middle = a.parameter + 0.5 * (b.parameter - a.parameter);
    (a.parameter < middle && middle < b.parameter).then_some(middle)
}

#[cfg(test)]
mod tests {
    use super::{Height, IntersectError, Node, Piece};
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
        let scan = |budget| height.scan(height.pieces().unwrap(), budget);
        let nodes: Vec<f64> = scan(1).unwrap().iter().map(|n| n.parameter).collect();
        assert_eq!(nodes, [0.0, 0.5, 1.0]);
        assert_eq!(scan(0).err(), Some(IntersectError::BudgetExceeded {}));
    }
}
