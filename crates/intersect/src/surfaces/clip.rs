//! Which part of a line is inside a patch, what rounding allows, and which
//! lines stand for two carriers that touch.

use super::{Path, Piece, turned_by};
use crate::Contact;
use crate::curve_surface::shift_into;
use geometry::{Cylinder, ParameterRange, Plane, Point3, Surface, Vector3};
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

/// How far a patch of the cylinder is from the origin of space, at most.
pub(super) fn cylinder_reach(cylinder: &Cylinder) -> f64 {
    let from = cylinder.frame().origin() - Point3::new(0.0, 0.0, 0.0);
    from.length() + cylinder.radius() + farthest(cylinder.v_domain())
}

/// Whether the ruling of `cylinder` out from its axis along `offset` is in its
/// turn, up to rounding.
pub(super) fn in_turn(cylinder: &Cylinder, offset: Vector3, allowance: Allowance) -> bool {
    let frame = cylinder.frame();
    let angle = offset.dot(frame.y_axis()).atan2(offset.dot(frame.x_axis()));
    let turn = cylinder.u_domain();
    let on_edge = [turn.start(), turn.end()]
        .iter()
        .any(|&end| turned_by(angle, end) <= allowance.length / cylinder.radius());
    shift_into(angle, turn).is_some() || on_edge
}

/// The lines where two carriers meet that are `gap` apart in a cross-section,
/// negative if they cut there, with the lines of a cut `half` to each side of
/// the touching line: none, the touching line, or the lines of the cut.
pub(super) fn touching_or_crossing(
    gap: f64,
    half: f64,
    size: f64,
    tolerance: Tolerance,
    touching: impl FnOnce() -> Option<Piece>,
    crossing: impl FnOnce() -> Vec<Piece>,
) -> Vec<Piece> {
    if gap >= tolerance.linear() {
        return Vec::new();
    }
    if !tolerance.is_zero(gap) {
        return crossing();
    }
    let touching = touching();
    // A cut no deeper than the distances round by is none, and lines of a cut
    // that are less than the tolerance from the touching line are that line.
    if -gap <= rounding(size) || tolerance.is_zero(half) {
        return touching.into_iter().collect();
    }
    // Further off, the touching line stands for them only where it is inside
    // wherever they are.
    let lines = crossing();
    let stands = |line: &Piece| {
        touching.as_ref().is_some_and(|touching| {
            let beyond = (touching.from - line.from).max(line.to - touching.to);
            beyond < tolerance.linear()
        })
    };
    if lines.iter().all(stands) {
        touching.into_iter().collect()
    } else {
        lines
    }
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

    /// Between two parameters that come in either order and are off by no
    /// more than `slack`.
    pub(super) fn between([a, b]: [f64; 2], slack: f64) -> Self {
        Self {
            from: a.min(b),
            to: a.max(b),
            slack,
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
            path: Path::Line {
                origin,
                direction,
                centred: false,
            },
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
        let ends = [domain.start(), domain.end()].map(|end| (end - start) / speed);
        Span::between(ends, slack)
    };
    within(frame.x_axis(), plane.u_domain()).and(within(frame.y_axis(), plane.v_domain()))
}
