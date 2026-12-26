//! Which corner of a vertex an arc leaves into, from the directions in (u, v).

use geometry::{Curve, Curve2, GeometryError, Point2, Surface, Vector3};
use numeric::{Sign, Tolerance, orient2d};
use std::cmp::Ordering;

/// The direction in which a curve on a surface leaves one of its ends.
#[derive(Debug, Clone, Copy)]
pub(super) struct Direction {
    /// In (u, v), if the p-curve is a straight line; its size has no meaning.
    straight: Option<[f64; 2]>,
    /// In the plane that touches the surface there, on a square frame that
    /// turns as (u, v) does.
    pub(super) touching: [f64; 2],
}

/// How the second of two directions lies to the first.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Turn {
    /// They are one direction.
    Same,
    /// Anticlockwise of it, by less than half a turn.
    Left,
    /// Clockwise of it, by less than half a turn.
    Right,
    Opposite,
}

impl Direction {
    /// The direction from the start of `curve` on, or from its end back, and
    /// the place of that end on `surface`.
    pub(super) fn leaving(
        curve: &dyn Curve,
        pcurve: &dyn Curve2,
        surface: &dyn Surface,
        from_start: bool,
        tolerance: Tolerance,
    ) -> Result<(Self, Point2), GeometryError> {
        let domain = curve.domain();
        let (end, way) = if from_start {
            (domain.start(), 1.0)
        } else {
            (domain.end(), -1.0)
        };
        let place = pcurve.evaluate(end)?;
        let along = curve.tangent(end, tolerance)? * way;
        let [x, y] = touching_frame(surface, place)?;
        let line = pcurve.as_any().downcast_ref::<geometry::Line2>();
        let direction = Self {
            straight: line.map(|line| [line.velocity().u * way, line.velocity().v * way]),
            touching: [along.dot(x), along.dot(y)],
        };
        Ok((direction, place))
    }

    /// How `other` lies to this one. Between two straight p-curves this is
    /// exact, on the stored velocities. Else they are one direction if the
    /// angle between them, measured in space, is less than the angular
    /// tolerance (`<`).
    pub(super) fn turn(self, other: Self, tolerance: Tolerance) -> Result<Turn, GeometryError> {
        if let (Some(a), Some(b)) = (self.straight, other.straight) {
            let sign = orient2d([0.0; 2], a, b).ok_or(GeometryError::Overflow)?;
            let ahead = |k: usize| a[k] != 0.0 && (a[k] > 0.0) == (b[k] > 0.0);
            return Ok(match sign {
                Sign::Positive => Turn::Left,
                Sign::Negative => Turn::Right,
                Sign::Zero if ahead(0) || ahead(1) => Turn::Same,
                Sign::Zero => Turn::Opposite,
            });
        }
        let ([a, b], [c, d]) = (self.touching, other.touching);
        let (cross, dot) = (a * d - b * c, a * c + b * d);
        if cross.abs().atan2(dot) < tolerance.angular() {
            return Ok(Turn::Same);
        }
        match cross.partial_cmp(&0.0) {
            Some(Ordering::Greater) => Ok(Turn::Left),
            Some(Ordering::Less) => Ok(Turn::Right),
            Some(Ordering::Equal) => Ok(Turn::Opposite),
            None => Err(GeometryError::Overflow),
        }
    }
}

/// Two unit vectors at right angles in the plane that touches `surface` at
/// `at`: the first along `u`, and `v` on the side of the second.
fn touching_frame(surface: &dyn Surface, at: Point2) -> Result<[Vector3; 2], GeometryError> {
    let d = surface.derivatives(at.u, at.v, 1)?;
    let along = |i, j| d.get(i, j).ok_or(GeometryError::InvalidDirection);
    let x = along(1, 0)?.normalized()?;
    let normal = x.cross(along(0, 1)?).normalized()?;
    Ok([x, normal.cross(x)])
}

/// Whether `way` leaves into the part of a surface between `right` and `left`,
/// anticlockwise from the first to the second. `None` if that cannot be told,
/// because two of the three are one direction. With `all_round` the two
/// are the one edge that ends there, and only that edge is not between them.
pub(super) fn is_between(
    right: Direction,
    way: Direction,
    left: Direction,
    all_round: bool,
    tolerance: Tolerance,
) -> Result<Option<bool>, GeometryError> {
    let from_right = right.turn(way, tolerance)?;
    let to_left = way.turn(left, tolerance)?;
    if from_right == Turn::Same || to_left == Turn::Same {
        return Ok(None);
    }
    if all_round {
        return Ok(Some(true));
    }
    Ok(match right.turn(left, tolerance)? {
        Turn::Same => None,
        Turn::Left => Some(from_right == Turn::Left && to_left == Turn::Left),
        Turn::Opposite => Some(from_right == Turn::Left),
        // More than half a turn: not in the part from `left` on to `right`.
        Turn::Right => Some(!(to_left == Turn::Right && from_right == Turn::Right)),
    })
}

#[cfg(test)]
mod tests;
