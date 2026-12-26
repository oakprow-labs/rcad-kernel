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
    touching: [f64; 2],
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
    /// How `other` lies to this one.
    pub(super) fn turn(self, _other: Self, _tolerance: Tolerance) -> Result<Turn, GeometryError> {
        Ok(Turn::Same)
    }
}

/// Whether `way` leaves into the part of a surface between `right` and `left`.
pub(super) fn is_between(
    _right: Direction,
    _way: Direction,
    _left: Direction,
    _all_round: bool,
    _tolerance: Tolerance,
) -> Result<Option<bool>, GeometryError> {
    Ok(None)
}

#[cfg(test)]
mod tests;
