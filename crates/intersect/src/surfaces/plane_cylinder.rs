//! A plane with a cylinder. Along the axis: two lines, a touching line or
//! nothing. Square to the axis: a circle. Leaning: an ellipse.

use super::arcs::{Slack, Turn, Wave, inside};
use super::clip::{Allowance, Span, farthest, on_plane, reach, rounding};
use super::{Path, Piece, turned_by};
use crate::curve_surface::{finite, shift_into};
use crate::{Contact, IntersectError};
use geometry::{
    Circle, Curve, Cylinder, Ellipse, Frame, GeometryError, ParameterRange, Plane, Point3, Surface,
    Vector3,
};
use numeric::Tolerance;
use std::sync::Arc;

/// A circle, or an ellipse, with its radii along the x and y axes of its
/// frame.
#[derive(Clone, Copy)]
pub(super) struct Conic {
    frame: Frame,
    x_radius: f64,
    y_radius: f64,
    round: bool,
}

impl Conic {
    pub(super) fn point(&self, t: f64) -> Point3 {
        let (sin, cos) = t.sin_cos();
        self.frame.origin()
            + self.frame.x_axis() * (self.x_radius * cos)
            + self.frame.y_axis() * (self.y_radius * sin)
    }

    /// The part from `from` to `to`, `None` if it is shorter than the
    /// tolerance.
    pub(super) fn curve(
        &self,
        from: f64,
        to: f64,
        tolerance: Tolerance,
    ) -> Result<Option<Arc<dyn Curve + Send + Sync>>, IntersectError> {
        if to <= from {
            return Ok(None);
        }
        let domain = ParameterRange::new(from, to)?;
        let curve: Result<Arc<dyn Curve + Send + Sync>, _> = if self.round {
            Circle::new(self.frame, self.x_radius, domain, tolerance).map(|c| Arc::new(c) as _)
        } else {
            let (x, y) = (self.x_radius, self.y_radius);
            Ellipse::new(self.frame, x, y, domain, tolerance).map(|e| Arc::new(e) as _)
        };
        match curve {
            Ok(curve) => Ok(Some(curve)),
            Err(GeometryError::ExtentBelowTolerance { .. }) => Ok(None),
            Err(error) => Err(error.into()),
        }
    }
}

pub(super) fn pieces(
    plane: &Plane,
    cylinder: &Cylinder,
    tolerance: Tolerance,
) -> Result<Vec<Piece>, IntersectError> {
    let (normal, axis) = (plane.frame().z_axis(), cylinder.frame().z_axis());
    // How much the plane's distance from the axis changes per millimetre.
    let lean = normal.dot(axis);
    let slope = (normal - axis * lean).length();
    let height = cylinder.v_domain().length();
    // A plane that leans more than it lies along is not along the axis.
    let short = tolerance.is_zero(height);
    if slope > lean.abs() && (short || tolerance.is_zero(lean * height)) {
        // A cylinder shorter than the tolerance has no direction to lie along.
        if short {
            return Err(IntersectError::UnsupportedSurface);
        }
        along(plane, cylinder, tolerance)
    } else {
        across(plane, cylinder, tolerance)
    }
}

/// The circle or the ellipse of a plane that is not along the axis.
fn across(
    plane: &Plane,
    cylinder: &Cylinder,
    tolerance: Tolerance,
) -> Result<Vec<Piece>, IntersectError> {
    let (flat, round) = (plane.frame(), cylinder.frame());
    let (normal, axis) = (flat.z_axis(), round.z_axis());
    let (radius, heights) = (cylinder.radius(), cylinder.v_domain());
    if tolerance.is_zero(radius) {
        return Err(IntersectError::UnsupportedSurface);
    }
    let lean = normal.dot(axis);
    let leaning = normal - axis * lean;
    let slope = leaning.length();
    // The height on the axis where the plane crosses it.
    let middle = finite((flat.origin() - round.origin()).dot(normal) / lean)?;
    let size = reach(plane)
        + (round.origin() - Point3::new(0.0, 0.0, 0.0)).length()
        + radius
        + farthest(heights);
    let allowance = Allowance::new(size, lean.abs(), tolerance);
    // Square to the axis if the plane's distance changes by less than the
    // tolerance over the diameter of the cylinder.
    let square = tolerance.is_zero(2.0 * radius * slope);
    let (conic, phase) = if square {
        let held = middle.clamp(heights.start(), heights.end());
        // The cut goes this far above and below its height on the axis.
        if (middle - held).abs() > radius * slope / lean.abs() + allowance.length {
            return Ok(Vec::new());
        }
        let frame = Frame::new(
            round.origin() + axis * held,
            axis,
            round.x_axis(),
            tolerance,
        )?;
        let circle = Conic {
            frame,
            x_radius: radius,
            y_radius: radius,
            round: true,
        };
        (circle, 0.0)
    } else {
        // The direction from the axis in which the plane falls or climbs most.
        let steepest = leaning * (1.0 / slope);
        let side = lean.signum();
        // The frame turns about the axis the way the cylinder's `u` does.
        let major = steepest * lean.abs() - axis * (slope * side);
        let centre = round.origin() + axis * middle;
        let ellipse = Conic {
            frame: Frame::new(centre, normal * side, major, tolerance)?,
            x_radius: finite(radius / lean.abs())?,
            y_radius: radius,
            round: false,
        };
        let phase = steepest
            .dot(round.y_axis())
            .atan2(steepest.dot(round.x_axis()));
        (ellipse, phase)
    };
    let x = conic.frame.x_axis() * conic.x_radius;
    let y = conic.frame.y_axis() * conic.y_radius;
    let wave = |along: Vector3, from: Point3, bounds| Wave {
        mean: (conic.frame.origin() - from).dot(along),
        cos: x.dot(along),
        sin: y.dot(along),
        bounds,
    };
    let mut waves = vec![
        wave(flat.x_axis(), flat.origin(), plane.u_domain()),
        wave(flat.y_axis(), flat.origin(), plane.v_domain()),
    ];
    // The circle is inside the heights as it is.
    if !square {
        waves.push(wave(axis, round.origin(), heights));
    }
    // The circle that stands for a tilted cut is within `r a^2` of it in the
    // plane.
    let standing = if square { radius * slope * slope } else { 0.0 };
    let short = (allowance.length + standing).min(tolerance.linear());
    // Half the tolerance, so that a p-curve on the cylinder can take up what
    // the conic goes past the heights.
    let past = short.min(tolerance.linear() / 2.0);
    let graze = (rounding(size) / 4.0 + standing).min(past);
    let turn = Turn {
        domain: cylinder.u_domain(),
        phase,
    };
    let near = |a, b| tolerance.is_zero((conic.point(b) - conic.point(a)).length());
    let ranges = inside(&waves, &turn, Slack { short, past, graze }, near);
    // A point of the ellipse is rounded in proportion to how far the ellipse
    // reaches, and one rounded by the tolerance is on neither surface.
    let extent = (conic.frame.origin() - Point3::new(0.0, 0.0, 0.0)).length() + conic.x_radius;
    if !square && !ranges.is_empty() && !tolerance.is_zero(rounding(extent)) {
        return Err(IntersectError::ToleranceNotMet {});
    }
    Ok(ranges
        .into_iter()
        .map(|(from, to)| Piece {
            path: Path::Conic(conic),
            from,
            to,
            contact: Contact::Transversal,
        })
        .collect())
}

/// The lines of a plane along the axis.
fn along(
    plane: &Plane,
    cylinder: &Cylinder,
    tolerance: Tolerance,
) -> Result<Vec<Piece>, IntersectError> {
    let (flat, round) = (plane.frame(), cylinder.frame());
    let (normal, axis) = (flat.z_axis(), round.z_axis());
    let heights = cylinder.v_domain();
    let across = normal - axis * normal.dot(axis);
    let slope = across.length();
    let middle = round.origin() + axis * (heights.start() + heights.length() / 2.0);
    let height = finite((middle - flat.origin()).dot(normal))?;
    let radius = cylinder.radius();
    let distance = height.abs() / slope;
    let gap = distance - radius;
    if gap >= tolerance.linear() {
        return Ok(Vec::new());
    }
    // From the axis towards the plane, and square to that in the section.
    let towards = across * (-height.signum() / slope);
    let side = axis.cross(towards);
    let size = reach(plane)
        + (round.origin() - Point3::new(0.0, 0.0, 0.0)).length()
        + radius
        + farthest(heights);
    let turn = cylinder.u_domain();
    // The part inside both patches of the line at `offset` from the axis.
    // `sine` is that of the angle at which the section's circle crosses the
    // plane there: rounding moves the lines of a shallow cut further.
    let cut = |offset: Vector3, contact, sine| {
        let allowance = Allowance::new(size, sine, tolerance);
        let angle = offset.dot(round.y_axis()).atan2(offset.dot(round.x_axis()));
        let on_edge = [turn.start(), turn.end()]
            .iter()
            .any(|&end| turned_by(angle, end) <= allowance.length / radius);
        if shift_into(angle, turn).is_none() && !on_edge {
            return None;
        }
        let origin = round.origin() + offset;
        let span = on_plane(plane, origin, axis, allowance).and(Span::over(heights));
        span.piece(origin, axis, contact)
    };
    // Half the distance between the lines of a cut, 0 if there is no cut.
    let half = ((radius - distance) * (radius + distance)).max(0.0).sqrt();
    let crossings = || -> Vec<Piece> {
        [half, -half]
            .into_iter()
            .filter_map(|aside| {
                let offset = towards * distance + side * aside;
                cut(offset, Contact::Transversal, half / radius)
            })
            .collect()
    };
    if !tolerance.is_zero(gap) {
        return Ok(crossings());
    }
    let touching = cut(towards * (radius + gap / 2.0), Contact::Tangent, 1.0);
    // A cut no deeper than the distances round by is none, and lines of a cut
    // that are less than the tolerance from the touching line are that line.
    if -gap <= rounding(size) || tolerance.is_zero(half) {
        return Ok(touching.into_iter().collect());
    }
    // Further off, the touching line stands for them only where it is inside
    // wherever they are.
    let lines = crossings();
    let stands = |line: &Piece| {
        touching.as_ref().is_some_and(|touching| {
            let beyond = (touching.from - line.from).max(line.to - touching.to);
            beyond < tolerance.linear()
        })
    };
    Ok(if lines.iter().all(stands) {
        touching.into_iter().collect()
    } else {
        lines
    })
}
