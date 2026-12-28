//! The search for two segments, one of each polyline, that meet.

use super::LocateError;
use geometry::Point2;

pub(super) type Segment = (Point2, Point2);

/// The answer of `meet` at the first pair, by `ones` and then `others`, that is
/// not `Ok(false)`. `meet` must be `Ok(false)` for two segments whose boxes are
/// apart: such pairs are not handed to it. `looked` counts the boxes compared.
pub(super) fn any_meet(
    ones: &[Segment],
    others: &[Segment],
    looked: &mut usize,
    mut meet: impl FnMut(Segment, Segment) -> Result<bool, LocateError>,
) -> Result<bool, LocateError> {
    let tree = Tree::new(others);
    let Some(root) = tree.levels.len().checked_sub(1) else {
        return Ok(false);
    };
    for &one in ones {
        let mut hand_over = |at: usize| meet(one, others[at]);
        if tree.search((root, 0), Bounds::of(one), looked, &mut hand_over)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// A box in `(u, v)`, closed.
#[derive(Clone, Copy)]
struct Bounds {
    u: [f64; 2],
    v: [f64; 2],
}

impl Bounds {
    /// The box of a segment. `max` and `min` pass over one NaN, as the box test
    /// of a meeting does; where both ends are NaN, that test finds nothing
    /// apart, so the box is everything.
    fn of((a, b): Segment) -> Self {
        let side = |a: f64, b: f64| {
            if a.is_nan() && b.is_nan() {
                [f64::NEG_INFINITY, f64::INFINITY]
            } else {
                [a.min(b), a.max(b)]
            }
        };
        Self {
            u: side(a.u, b.u),
            v: side(a.v, b.v),
        }
    }

    /// The box round both.
    fn with(self, other: Self) -> Self {
        let side = |a: [f64; 2], b: [f64; 2]| [a[0].min(b[0]), a[1].max(b[1])];
        Self {
            u: side(self.u, other.u),
            v: side(self.v, other.v),
        }
    }

    /// Whether there is a gap between the two. Touching boxes are not apart.
    fn apart(self, other: Self) -> bool {
        let side = |a: [f64; 2], b: [f64; 2]| a[1] < b[0] || b[1] < a[0];
        side(self.u, other.u) || side(self.v, other.v)
    }
}

/// Boxes round the segments of a polyline: level 0 has one for each, and each
/// level above one for every two below, up to a single box. Neighbours in a
/// polyline are near one another, so the boxes are small.
struct Tree {
    levels: Vec<Vec<Bounds>>,
}

impl Tree {
    fn new(segments: &[Segment]) -> Self {
        let mut levels = Vec::new();
        let mut level: Vec<_> = segments.iter().map(|&s| Bounds::of(s)).collect();
        while level.len() > 1 {
            let above = level
                .chunks(2)
                .map(|two| two.iter().fold(two[0], |all, &one| all.with(one)))
                .collect();
            levels.push(std::mem::replace(&mut level, above));
        }
        if !level.is_empty() {
            levels.push(level);
        }
        Self { levels }
    }

    /// Hands over, in their order, the segments under box `at` of `level` whose
    /// own box is not apart from `of`, until one answer is not `Ok(false)`.
    fn search(
        &self,
        (level, at): (usize, usize),
        of: Bounds,
        looked: &mut usize,
        hand_over: &mut impl FnMut(usize) -> Result<bool, LocateError>,
    ) -> Result<bool, LocateError> {
        let Some(&bounds) = self.levels[level].get(at) else {
            return Ok(false);
        };
        *looked += 1;
        if bounds.apart(of) {
            return Ok(false);
        }
        let Some(below) = level.checked_sub(1) else {
            return hand_over(at);
        };
        Ok(self.search((below, 2 * at), of, looked, hand_over)?
            || self.search((below, 2 * at + 1), of, looked, hand_over)?)
    }
}

#[cfg(test)]
mod tests;
