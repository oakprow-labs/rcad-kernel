//! Which part of a line is inside a patch, and what rounding allows.

use super::{Path, Piece};
use crate::Contact;
use geometry::{ParameterRange, Plane, Point3, Surface, Vector3};
use numeric::Tolerance;

/// What a sum of numbers of size `s` may round by is at most `ROUNDING * s`.
const ROUNDING: f64 = 64.0 * f64::EPSILON;

/// How far off a distance between shapes `size` from the origin of space may
/// be by rounding alone.
pub(super) fn rounding(size: f64) -> f64 {
    ROUNDING * size
}

/// What rounding may move a line by.
#[derive(Clone, Copy)]
pub(super) struct Allowance {
    /// Across the line.
    pub(super) length: f64,
    /// In its direction, as how far it goes across an edge per millimetre.
    speed: f64,
}

impl Allowance {
    /// For shapes `size` from the origin of space, whose carriers cross at an
    /// angle with the sine `sine`: the smaller it is, the further the line
    /// moves. The length is never more than the tolerance, though a line
    /// along an edge that starts that far from it may drift by as much again.
    pub(super) fn new(size: f64, sine: f64, tolerance: Tolerance) -> Self {
        let length = (rounding(size) / sine).min(tolerance.linear());
        Self {
            length,
            // Under `sqrt(1/2)`, so that no line is along both axes.
            speed: (length / size).min(0.5),
        }
    }
}

/// How far a patch of the plane is from the origin of space, at most.
pub(super) fn reach(plane: &Plane) -> f64 {
    let (u, v) = (plane.u_domain(), plane.v_domain());
    (plane.frame().origin() - Point3::new(0.0, 0.0, 0.0)).length() + farthest(u).max(farthest(v))
}

/// The largest magnitude of a parameter in the domain.
pub(super) fn farthest(domain: ParameterRange) -> f64 {
    domain.start().abs().max(domain.end().abs())
}

/// The parameters of a line from `from` to `to`, none of them if `to` is
/// before `from` by more than `slack`, the rounding of the two.
#[derive(Clone, Copy)]
pub(super) struct Span {
    from: f64,
    to: f64,
    slack: f64,
}

impl Span {
    const ALL: Self = Self {
        from: f64::NEG_INFINITY,
        to: f64::INFINITY,
        slack: 0.0,
    };

    const NONE: Self = Self {
        from: f64::INFINITY,
        to: f64::NEG_INFINITY,
        slack: 0.0,
    };

    /// The domain itself, whose ends are exact: the rounding is in the span of
    /// the plane that it is put together with.
    pub(super) fn over(domain: ParameterRange) -> Self {
        Self {
            from: domain.start(),
            to: domain.end(),
            slack: 0.0,
        }
    }

    pub(super) fn and(self, other: Self) -> Self {
        Self {
            from: self.from.max(other.from),
            to: self.to.min(other.to),
            slack: self.slack.max(other.slack),
        }
    }

    pub(super) fn piece(
        self,
        origin: Point3,
        direction: Vector3,
        contact: Contact,
    ) -> Option<Piece> {
        (self.from - self.to <= self.slack).then_some(Piece {
            path: Path::Line { origin, direction },
            from: self.from,
            to: self.to,
            contact,
        })
    }
}

/// The part of the line, taken as lying in the plane, that is inside the
/// patch.
pub(super) fn on_plane(
    plane: &Plane,
    origin: Point3,
    direction: Vector3,
    allowance: Allowance,
) -> Span {
    let frame = plane.frame();
    let offset = origin - frame.origin();
    let slack = allowance.length;
    let within = |axis: Vector3, domain: ParameterRange| {
        let (start, speed) = (offset.dot(axis), direction.dot(axis));
        // A line along an edge: it is inside all the way or not at all.
        if speed.abs() <= allowance.speed {
            let inside = start >= domain.start() - slack && start <= domain.end() + slack;
            return if inside { Span::ALL } else { Span::NONE };
        }
        let (a, b) = (
            (domain.start() - start) / speed,
            (domain.end() - start) / speed,
        );
        Span {
            from: a.min(b),
            to: a.max(b),
            slack,
        }
    };
    within(frame.x_axis(), plane.u_domain()).and(within(frame.y_axis(), plane.v_domain()))
}
