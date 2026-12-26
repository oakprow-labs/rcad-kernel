//! Whether a side passes through a flat cap.
//!
//! All the sides of a loft are looked at together, so that a crossing along the
//! joint of two layers or of two segments is one like any other. A side is cut
//! into Bézier patches, whose control points bound them since the weights are
//! positive. A patch whose shadow on the cap's plane is clear of the cap is done
//! with. One that is not inside it and has control points on both sides of the
//! plane is cut in two, across the parameter along which its height changes
//! more. The rest are leaves. The sides cross the cap if a leaf inside it has
//! points on both sides, or if a leaf with points under the plane meets one with
//! points over it along an edge that runs into the cap, directly or through
//! leaves that keep to the plane.
//!
//! The second test is needed where no one patch that is inside holds points of
//! both sides: where the plane is crossed on a knot of a side, and beside a
//! cap's own outline, where the side comes back through the plane close to the
//! edge it starts from.

use geometry::{Frame, Vector3};
use numeric::Tolerance;
use nurbs::{NurbsCurve2, NurbsError, NurbsSurface};
use std::collections::BTreeMap;

/// Where a patch is cut, as a fraction of it. Not a half, so that a side made
/// symmetrically does not cross the plane exactly along a cut.
const CUT: f64 = 0.4846;

/// The sides are cut until a patch that is not inside the outline keeps to one
/// side of the plane to within this much of the linear tolerance. The edges that
/// join a part under the plane to a part over it are then where the sides pass
/// through it.
const PASSING: f64 = 0.0625;

/// How many patches of one side are looked at against one cap. A side that goes
/// through the plane along a curved outline of radius `r` needs some multiple of
/// `sqrt(r / tolerance)` of them.
const BUDGET: usize = 100_000;

/// Across the cap's plane, `(a w, b w)`, the height over it `h w`, and the
/// weight `w`.
type Homogeneous = [f64; 4];

/// A Bézier patch, with control point `(i, j)` at `i * nv + j`. A curve is one
/// with `nv = 1`.
#[derive(Debug, Clone)]
struct Patch {
    points: Vec<Homogeneous>,
    nv: usize,
    /// The parameters it covers in `u` and in `v`, on the scale of all the
    /// sides: segment `s` of layer `l` is `[s, s + 1]` by `[l, l + 1]`.
    over: [[f64; 2]; 2],
}

/// A patch that is not cut any further.
struct Leaf {
    patch: Patch,
    /// Whether it has points more than the tolerance under the plane, and over.
    reaches: [bool; 2],
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Crossing {
    None,
    Found,
    Undecided,
}

/// The part of the cap's plane inside a closed row of curves.
pub(crate) struct CapOutline {
    frame: Frame,
    pieces: Vec<Patch>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Shadow {
    Inside,
    Outside,
    Meets,
}

impl CapOutline {
    /// `curves` are in the coordinates of `frame`.
    pub(crate) fn new(frame: Frame, curves: &[NurbsCurve2]) -> Result<Self, NurbsError> {
        let mut pieces = Vec::new();
        for curve in curves {
            let mut rest = curve.clone();
            for knot in inner_knots(curve.knots().as_slice(), curve.degree()) {
                let (before, after) = rest.split(knot)?;
                pieces.push(curve_patch(&before));
                rest = after;
            }
            pieces.push(curve_patch(&rest));
        }
        Ok(Self { frame, pieces })
    }

    /// Whether the sides, `layers[layer][segment]`, go from more than the
    /// linear tolerance under the plane to more than that over it, inside the
    /// outline; and if they do, or it is not decided, the layer and segment
    /// where that was seen. Each segment starts where the one before it ends,
    /// the first after the last, and each layer where the one before it ends.
    pub(crate) fn crossed_by(
        &self,
        layers: &[&[NurbsSurface]],
        tolerance: Tolerance,
    ) -> Result<(Crossing, usize, usize), NurbsError> {
        let mut sides = Vec::new();
        let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
        for (layer, surfaces) in layers.iter().enumerate() {
            for (segment, surface) in surfaces.iter().enumerate() {
                let patches = self.patches_of(surface, [segment, layer])?;
                for (a, b) in patches.iter().map(Patch::heights) {
                    (low, high) = (low.min(a), high.max(b));
                }
                sides.push((layer, segment, patches));
            }
        }
        let tolerance = tolerance.linear();
        // All but a few lofts keep to one side of a cap, and are done with here.
        if keeps_to_one_side(low, high, tolerance) {
            return Ok((Crossing::None, 0, 0));
        }
        let work = BUDGET * sides.len();
        let mut leaves = Vec::new();
        for (layer, segment, patches) in sides {
            let found = self.search(patches, tolerance, BUDGET, &mut leaves);
            if found != Crossing::None {
                return Ok((found, layer, segment));
            }
        }
        let segments = layers.first().map_or(0, |surfaces| surfaces.len());
        Ok(self.joined(&leaves, segments, tolerance, work))
    }

    /// The Bézier patches of the side at `[segment, layer]`.
    fn patches_of(&self, surface: &NurbsSurface, at: [usize; 2]) -> Result<Vec<Patch>, NurbsError> {
        let domains = [surface.u_domain(), surface.v_domain()];
        let mut patches: Vec<_> = bezier_patches(surface)?
            .iter()
            .map(|patch| self.patch(patch))
            .collect();
        for patch in &mut patches {
            for ((over, domain), at) in patch.over.iter_mut().zip(domains).zip(at) {
                let width = domain.end() - domain.start();
                *over = over.map(|x| at as f64 + (x - domain.start()) / width);
            }
        }
        Ok(patches)
    }

    fn patch(&self, surface: &NurbsSurface) -> Patch {
        let origin = self.frame.origin();
        let axes = [
            self.frame.x_axis(),
            self.frame.y_axis(),
            self.frame.z_axis(),
        ];
        let points = surface.control_points().iter().zip(surface.weights());
        let points = points.map(|(&point, &w)| {
            let [a, b, h] = axes.map(|axis: Vector3| (point - origin).dot(axis) * w);
            [a, b, h, w]
        });
        Patch {
            points: points.collect(),
            nv: surface.v_knots().control_point_count(),
            over: [surface.u_domain(), surface.v_domain()]
                .map(|domain| [domain.start(), domain.end()]),
        }
    }

    /// Cuts one side into leaves, unless a patch of it crosses the cap by
    /// itself or the work runs out.
    fn search(
        &self,
        mut patches: Vec<Patch>,
        tolerance: f64,
        mut budget: usize,
        leaves: &mut Vec<Leaf>,
    ) -> Crossing {
        while let Some(patch) = patches.pop() {
            let Some(left) = budget.checked_sub(1) else {
                return Crossing::Undecided;
            };
            budget = left;
            let (low, high) = patch.heights();
            let shadow = self.shadow(&patch, tolerance);
            if shadow == Shadow::Outside {
                continue;
            }
            if shadow == Shadow::Meets && !keeps_to_one_side(low, high, PASSING * tolerance) {
                patches.extend(patch.cut(patch.steeper()));
                continue;
            }
            let [Some(under), Some(over)] =
                [-1.0, 1.0].map(|sign| reaches(patch.clone(), sign, tolerance, &mut budget))
            else {
                return Crossing::Undecided;
            };
            if shadow == Shadow::Inside && under && over {
                return Crossing::Found;
            }
            leaves.push(Leaf {
                patch,
                reaches: [under, over],
            });
        }
        Crossing::None
    }

    /// Whether a leaf under the plane is joined to one over it through edges
    /// that run into the outline, with only leaves on the plane between them.
    fn joined(
        &self,
        leaves: &[Leaf],
        segments: usize,
        tolerance: f64,
        mut budget: usize,
    ) -> (Crossing, usize, usize) {
        let none = (Crossing::None, 0, 0);
        if (0..2).any(|side| !leaves.iter().any(|leaf| leaf.reaches[side])) {
            return none;
        }
        let mut next = vec![Vec::new(); leaves.len()];
        for (a, b, edge) in neighbours(leaves, segments) {
            next[a].push((b, edge.clone()));
            next[b].push((a, edge));
        }
        let mut seen: Vec<bool> = leaves.iter().map(|leaf| leaf.reaches[0]).collect();
        let mut from: Vec<usize> = (0..leaves.len()).filter(|&k| seen[k]).collect();
        while let Some(k) = from.pop() {
            for (to, edge) in &next[k] {
                if seen[*to] {
                    continue;
                }
                let [segment, layer] = leaves[*to].patch.over.map(|[low, _]| low as usize);
                match self.holds_part_of(edge.clone(), tolerance, &mut budget) {
                    None => return (Crossing::Undecided, layer, segment),
                    Some(false) => continue,
                    Some(true) => {}
                }
                if leaves[*to].reaches[1] {
                    return (Crossing::Found, layer, segment);
                }
                seen[*to] = true;
                from.push(*to);
            }
        }
        none
    }

    /// Whether a part of the curve `edge` is inside the outline: the edge of a
    /// large leaf reaches past it where a part of the edge does not. It is cut
    /// until a piece or an end of one is inside, or it is shorter than a tenth
    /// of the tolerance or runs along the outline. `None` if the budget ran out
    /// first.
    fn holds_part_of(&self, edge: Patch, tolerance: f64, budget: &mut usize) -> Option<bool> {
        let mut pieces = vec![edge];
        while let Some(piece) = pieces.pop() {
            *budget = budget.checked_sub(1)?;
            match self.shadow(&piece, tolerance) {
                Shadow::Inside => return Some(true),
                Shadow::Outside => {}
                Shadow::Meets => {
                    let mut ends = [0, piece.points.len() - 1].into_iter();
                    if ends.any(|k| self.shadow(&piece.point(k), tolerance) == Shadow::Inside) {
                        return Some(true);
                    }
                    let seen = piece.seen();
                    if extent(&seen) > 0.1 * tolerance && !self.runs_along(&seen, tolerance) {
                        pieces.extend(piece.cut(0));
                    }
                }
            }
        }
        Some(false)
    }

    /// Whether every point is within `tolerance` of one stretch of the outline,
    /// so that no part of their hull is more than that clear of it.
    fn runs_along(&self, points: &[[f64; 2]], tolerance: f64) -> bool {
        let mut pieces = self.pieces.clone();
        while let Some(piece) = pieces.pop() {
            let outline = piece.seen();
            let (Some(&start), Some(&end)) = (outline.first(), outline.last()) else {
                continue;
            };
            let boxed = [[1.0, 0.0], [0.0, 1.0]].into_iter().all(|axis| {
                let (a, b) = (range(points, axis), range(&outline, axis));
                a.0 >= b.0 - tolerance && a.1 <= b.1 + tolerance
            });
            if !boxed {
                continue;
            }
            let off = |p: &[f64; 2]| distance_to_segment(*p, start, end);
            let bend = outline.iter().map(off).fold(0.0, f64::max);
            let farthest = points.iter().map(off).fold(0.0, f64::max);
            if farthest + bend <= tolerance {
                return true;
            }
            // A straighter piece could still tell, unless the points are too far
            // from the outline for any.
            if bend > 0.01 * tolerance && farthest - bend <= tolerance {
                pieces.extend(piece.cut(0));
            }
        }
        false
    }

    /// Where the control points of `patch`, seen along the normal, are: all
    /// more than `tolerance` inside the outline, all clear outside it, or
    /// neither. What is outside at all has no point inside, so that needs no
    /// margin, and the two verdicts leave no band that no cut can leave.
    fn shadow(&self, patch: &Patch, tolerance: f64) -> Shadow {
        match self.clear_of(patch, tolerance, tolerance) {
            Shadow::Meets if self.clear_of(patch, 0.0, tolerance) == Shadow::Outside => {
                Shadow::Outside
            }
            found => found,
        }
    }

    /// Whether the control points are all more than `margin` clear of the
    /// outline, and on which side of it. The outline is not cut into pieces
    /// shorter than the patch, or than `shortest`.
    fn clear_of(&self, patch: &Patch, margin: f64, shortest: f64) -> Shadow {
        let seen = patch.seen();
        let Some(&from) = seen.first() else {
            return Shadow::Outside;
        };
        let size = extent(&seen).max(shortest);
        let mut inside = false;
        let mut pieces = self.pieces.clone();
        while let Some(piece) = pieces.pop() {
            let outline = piece.seen();
            let (Some(&start), Some(&end)) = (outline.first(), outline.last()) else {
                continue;
            };
            if apart(&seen, &outline, margin) {
                // The point is clear of the control points of the piece, so the
                // chord goes round it as the piece does.
                if passes_right_of(from, start, end) {
                    inside = !inside;
                }
            } else if extent(&outline) > size {
                pieces.extend(piece.cut(0));
            } else {
                return Shadow::Meets;
            }
        }
        if inside {
            Shadow::Inside
        } else {
            Shadow::Outside
        }
    }
}

/// The pairs of leaves that share part of an edge, with the shorter of the two
/// edges. The last segment meets the first. Every cut is at the same place in the
/// same span, so along a line the shorter edge is within the longer one.
fn neighbours(leaves: &[Leaf], segments: usize) -> Vec<(usize, usize, Patch)> {
    // By the line the edge is on: those of the leaves before it and after it.
    let mut lines = BTreeMap::<(usize, u64), [Vec<(f64, f64, usize)>; 2]>::new();
    for (k, leaf) in leaves.iter().enumerate() {
        for axis in 0..2 {
            let along = leaf.patch.over[1 - axis];
            for (after, at) in [(1, leaf.patch.over[axis][0]), (0, leaf.patch.over[axis][1])] {
                let wraps = axis == 0 && at == segments as f64;
                let at = if wraps { 0.0 } else { at };
                let line = lines.entry((axis, at.to_bits())).or_default();
                line[after].push((along[0], along[1], k));
            }
        }
    }
    let mut pairs = Vec::new();
    for ((axis, _), [mut before, mut after]) in lines {
        for side in [&mut before, &mut after] {
            side.sort_by(|a, b| a.0.total_cmp(&b.0));
        }
        let (mut i, mut j) = (0, 0);
        while let (Some(&a), Some(&b)) = (before.get(i), after.get(j)) {
            if a.0.max(b.0) < a.1.min(b.1) {
                let edge = if a.1 - a.0 <= b.1 - b.0 {
                    leaves[a.2].patch.edge(axis, 1)
                } else {
                    leaves[b.2].patch.edge(axis, 0)
                };
                pairs.push((a.2, b.2, edge));
            }
            if a.1 <= b.1 {
                i += 1;
            } else {
                j += 1;
            }
        }
    }
    pairs
}

/// Heights within `tolerance` of the plane are on it, so a patch from `low` to
/// `high` crosses it only if `low < -tolerance` and `high > tolerance`.
fn keeps_to_one_side(low: f64, high: f64, tolerance: f64) -> bool {
    low >= -tolerance || high <= tolerance
}

/// Whether the patch has a point more than `tolerance` over the plane, or under
/// it with `sign = -1`. `None` if the budget ran out first.
fn reaches(patch: Patch, sign: f64, tolerance: f64, budget: &mut usize) -> Option<bool> {
    let mut patches = vec![patch];
    while let Some(patch) = patches.pop() {
        *budget = budget.checked_sub(1)?;
        let (low, high) = patch.heights();
        if (sign * low).max(sign * high) <= tolerance {
            continue;
        }
        if patch.corners().any(|[_, _, h, w]| sign * h / w > tolerance) {
            return Some(true);
        }
        patches.extend(patch.cut(patch.steeper()));
    }
    Some(false)
}

impl Patch {
    /// The curve along the low side (`end = 0`) or the high side of `axis`.
    fn edge(&self, axis: usize, end: usize) -> Self {
        let (nu, nv) = (self.points.len() / self.nv, self.nv);
        let points = if axis == 0 {
            let first = end * (nu - 1) * nv;
            self.points[first..first + nv].to_vec()
        } else {
            let column = end * (nv - 1);
            (0..nu).map(|i| self.points[i * nv + column]).collect()
        };
        Self {
            points,
            nv: 1,
            over: self.over,
        }
    }

    fn point(&self, k: usize) -> Self {
        Self {
            points: vec![self.points[k]],
            nv: 1,
            over: self.over,
        }
    }

    fn heights(&self) -> (f64, f64) {
        let heights = self.points.iter().map(|[_, _, h, w]| h / w);
        heights.fold((f64::INFINITY, f64::NEG_INFINITY), widen)
    }

    fn seen(&self) -> Vec<[f64; 2]> {
        let points = self.points.iter();
        points.map(|[a, b, _, w]| [a / w, b / w]).collect()
    }

    /// The control points that are on the patch.
    fn corners(&self) -> impl Iterator<Item = Homogeneous> + '_ {
        let last = self.points.len() - 1;
        let corners = [0, self.nv - 1, last + 1 - self.nv, last];
        corners.into_iter().map(|k| self.points[k])
    }

    /// The axis along which the heights of the control points differ more, so
    /// that cutting across it brings the halves towards one side of the plane.
    fn steeper(&self) -> usize {
        let [u, v] = [0, 1].map(|axis| {
            let ranges = self.lines(axis).into_iter().map(|line| {
                let heights = line.iter().map(|&k| self.points[k][2] / self.points[k][3]);
                let (low, high) = heights.fold((f64::INFINITY, f64::NEG_INFINITY), widen);
                high - low
            });
            ranges.fold(0.0, f64::max)
        });
        usize::from(v > u)
    }

    /// The indices of each line of control points along `axis`.
    fn lines(&self, axis: usize) -> Vec<Vec<usize>> {
        let (nu, nv) = (self.points.len() / self.nv, self.nv);
        let line = |first, step, count| (0..count).map(|k| first + k * step).collect();
        if axis == 0 {
            (0..nv).map(|j| line(j, nv, nu)).collect()
        } else {
            (0..nu).map(|i| line(i * nv, 1, nv)).collect()
        }
    }

    fn cut(&self, axis: usize) -> [Self; 2] {
        let mut halves = [self.clone(), self.clone()];
        let [low, high] = self.over[axis];
        let at = low + CUT * (high - low);
        halves[0].over[axis][1] = at;
        halves[1].over[axis][0] = at;
        for line in self.lines(axis) {
            // De Casteljau: the first points of each round are one half, and
            // the last are the other.
            let mut row: Vec<_> = line.iter().map(|&k| self.points[k]).collect();
            for round in 0..line.len() {
                halves[0].points[line[round]] = row[0];
                halves[1].points[line[line.len() - 1 - round]] = row[row.len() - 1];
                row = row.windows(2).map(|p| between(p[0], p[1])).collect();
            }
        }
        halves
    }
}

fn between(a: Homogeneous, b: Homogeneous) -> Homogeneous {
    std::array::from_fn(|k| (1.0 - CUT) * a[k] + CUT * b[k])
}

/// The knots strictly inside the domain, each once.
fn inner_knots(knots: &[f64], degree: usize) -> Vec<f64> {
    let mut inner = knots[degree + 1..knots.len() - degree - 1].to_vec();
    inner.dedup();
    inner
}

fn bezier_patches(surface: &NurbsSurface) -> Result<Vec<NurbsSurface>, NurbsError> {
    let mut strips = Vec::new();
    let mut rest = surface.clone();
    for knot in inner_knots(surface.u_knots().as_slice(), surface.u_degree()) {
        let (before, after) = rest.split_at_u(knot)?;
        strips.push(before);
        rest = after;
    }
    strips.push(rest);
    let mut patches = Vec::new();
    for mut rest in strips {
        for knot in inner_knots(surface.v_knots().as_slice(), surface.v_degree()) {
            let (before, after) = rest.split_at_v(knot)?;
            patches.push(before);
            rest = after;
        }
        patches.push(rest);
    }
    Ok(patches)
}

fn curve_patch(curve: &NurbsCurve2) -> Patch {
    let points = curve.control_points().iter().zip(curve.weights());
    let points = points.map(|(point, &w)| [point.u * w, point.v * w, 0.0, w]);
    Patch {
        points: points.collect(),
        nv: 1,
        over: [[curve.domain().start(), curve.domain().end()], [0.0; 2]],
    }
}

/// The larger side of the box of the points.
fn extent(points: &[[f64; 2]]) -> f64 {
    let range = |axis| range(points, axis);
    let [x, y] = [[1.0, 0.0], [0.0, 1.0]].map(range);
    (x.1 - x.0).max(y.1 - y.0)
}

fn range(points: &[[f64; 2]], axis: [f64; 2]) -> (f64, f64) {
    let along = points.iter().map(|p| p[0] * axis[0] + p[1] * axis[1]);
    along.fold((f64::INFINITY, f64::NEG_INFINITY), widen)
}

fn widen((low, high): (f64, f64), x: f64) -> (f64, f64) {
    (low.min(x), high.max(x))
}

fn distance_to_segment(point: [f64; 2], start: [f64; 2], end: [f64; 2]) -> f64 {
    let [x, y] = [end[0] - start[0], end[1] - start[1]];
    let [a, b] = [point[0] - start[0], point[1] - start[1]];
    let length = x * x + y * y;
    let along = if length > 0.0 {
        ((a * x + b * y) / length).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (a - along * x).hypot(b - along * y)
}

/// Whether a line with more than `margin` between them parts the two sets:
/// along an axis of the plane, or along the chord of the second.
fn apart(patch: &[[f64; 2]], piece: &[[f64; 2]], margin: f64) -> bool {
    let chord = piece.first().zip(piece.last()).and_then(|(a, b)| {
        let [x, y] = [b[0] - a[0], b[1] - a[1]];
        let length = x.hypot(y);
        (length > 0.0).then_some([-y / length, x / length])
    });
    let axes = [Some([1.0, 0.0]), Some([0.0, 1.0]), chord];
    axes.into_iter().flatten().any(|axis| {
        let (a, b) = (range(patch, axis), range(piece, axis));
        a.0 - b.1 > margin || b.0 - a.1 > margin
    })
}

/// Whether the segment passes to the right of `point`, at its height.
fn passes_right_of(point: [f64; 2], start: [f64; 2], end: [f64; 2]) -> bool {
    if (start[1] > point[1]) == (end[1] > point[1]) {
        return false;
    }
    let along = (point[1] - start[1]) / (end[1] - start[1]);
    start[0] + along * (end[0] - start[0]) > point[0]
}

#[cfg(test)]
mod tests {
    use super::{CapOutline, Crossing, Leaf, Patch, keeps_to_one_side, neighbours};
    use geometry::{Frame, Point3, Vector3};
    use numeric::Tolerance;
    use nurbs::{KnotVector, NurbsCurve2};

    #[test]
    fn a_height_of_the_tolerance_is_on_the_plane() {
        let t = 1e-6_f64;
        for (low, high) in [(-t, 1.0), (-t.next_down(), 1.0), (-1.0, t), (0.0, 0.0)] {
            assert!(keeps_to_one_side(low, high, t), "{low} {high}");
        }
        assert!(keeps_to_one_side(-1.0, t.next_down(), t));
        assert!(!keeps_to_one_side(-t.next_up(), t.next_up(), t));
    }

    #[test]
    fn the_last_segment_is_next_to_the_first() {
        let leaf = |from, to| Leaf {
            patch: Patch {
                points: vec![[0.0, 0.0, 0.0, 1.0]; 4],
                nv: 2,
                over: [[from, to], [0.0, 1.0]],
            },
            reaches: [false; 2],
        };
        let leaves = [leaf(0.0, 1.0), leaf(1.0, 2.0)];
        let pairs = neighbours(&leaves, 2);
        let mut pairs: Vec<_> = pairs.iter().map(|&(a, b, _)| (a, b)).collect();
        pairs.sort_unstable();
        assert_eq!(pairs, [(0, 1), (1, 0)]);
    }

    /// The longer edge can reach into the cap where the shared stretch does not.
    #[test]
    fn the_edge_of_two_neighbours_is_the_shorter_one() {
        let leaf = |u: [f64; 2], v: [f64; 2]| Leaf {
            patch: Patch {
                points: u
                    .into_iter()
                    .flat_map(|u| v.map(|v| [u, v, 0.0, 1.0]))
                    .collect(),
                nv: 2,
                over: [u, v],
            },
            reaches: [false; 2],
        };
        for (before, after) in [(1.0, 0.5), (0.5, 1.0)] {
            let leaves = [
                leaf([0.0, before], [0.0, 1.0]),
                leaf([0.0, after], [1.0, 2.0]),
            ];
            let pairs = neighbours(&leaves, 2);
            let [(0, 1, edge)] = pairs.as_slice() else {
                panic!("{pairs:?}");
            };
            assert_eq!(edge.points, [[0.0, 1.0, 0.0, 1.0], [0.5, 1.0, 0.0, 1.0]]);
        }
    }

    /// A wall on an edge of the square cap, from under it to over it, goes
    /// through the plane along the whole edge. It only touches the cap, which
    /// takes cutting it down to the tolerance to tell: it is decided with a
    /// budget of 1000 patches and runs out with one of 10.
    #[test]
    fn a_crossing_along_the_outline_runs_out_of_work() {
        let tolerance = Tolerance::default();
        let up = Vector3::new(0.0, 0.0, 1.0);
        let x = Vector3::new(1.0, 0.0, 0.0);
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), up, x, tolerance).unwrap();
        let corners = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]];
        let sides = corners.windows(2).map(|ends| {
            let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let points = ends.iter().map(|&[u, v]| geometry::Point2::new(u, v));
            NurbsCurve2::new(knots, points.collect(), vec![1.0; 2]).unwrap()
        });
        let outline = CapOutline::new(frame, &sides.collect::<Vec<_>>()).unwrap();
        let wall = Patch {
            points: vec![
                [0.0, 0.0, -1.0, 1.0],
                [0.0, 0.0, 1.0, 1.0],
                [1.0, 0.0, -1.0, 1.0],
                [1.0, 0.0, 1.0, 1.0],
            ],
            nv: 2,
            over: [[0.0, 1.0]; 2],
        };
        let search = |budget| {
            let wall = vec![wall.clone()];
            outline.search(wall, tolerance.linear(), budget, &mut Vec::new())
        };
        assert_eq!(search(10), Crossing::Undecided);
        assert_eq!(search(1000), Crossing::None);
    }
}
