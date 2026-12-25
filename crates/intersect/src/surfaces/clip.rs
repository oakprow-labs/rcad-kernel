//! Which part of a line is inside a patch.

use super::Piece;
use crate::Contact;
use geometry::{ParameterRange, Plane, Point3, Surface, Vector3};

/// What a sum of numbers of size `s` may round by is at most `ROUNDING * s`.
const ROUNDING: f64 = 64.0 * f64::EPSILON;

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

    pub(super) fn over(domain: ParameterRange) -> Self {
        Self {
            from: domain.start(),
            to: domain.end(),
            slack: ROUNDING * domain.start().abs().max(domain.end().abs()),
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
            origin,
            direction,
            from: self.from,
            to: self.to,
            contact,
        })
    }
}

/// The part of the line, taken as lying in the plane, that is inside the
/// patch.
pub(super) fn on_plane(plane: &Plane, origin: Point3, direction: Vector3) -> Span {
    let frame = plane.frame();
    let offset = origin - frame.origin();
    let reach = |d: ParameterRange| d.start().abs().max(d.end().abs());
    let size = (frame.origin() - Point3::new(0.0, 0.0, 0.0)).length()
        + offset.length()
        + reach(plane.u_domain()).max(reach(plane.v_domain()));
    let slack = ROUNDING * size;
    let within = |axis: Vector3, domain: ParameterRange| {
        let (start, speed) = (offset.dot(axis), direction.dot(axis));
        // A line along an edge: it is inside all the way or not at all.
        if speed.abs() <= ROUNDING {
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
