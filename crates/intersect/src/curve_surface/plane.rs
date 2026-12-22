//! A line, circle or ellipse with a plane. The height above the plane is
//! linear along a line and `a + b cos t + c sin t` along a conic, so every
//! root is found in closed form.

use super::{Conic, Found, Root, finite, shift_between, shift_into, within};
use crate::{Contact, IntersectError};
use geometry::{Curve, Line, Plane};
use numeric::Tolerance;
use std::f64::consts::PI;

pub(super) fn line<'a>(line: &'a Line, plane: &'a Plane) -> Result<Found<'a>, IntersectError> {
    let (origin, normal) = (plane.frame().origin(), plane.frame().z_axis());
    let domain = line.domain();
    let height = move |t: f64| ((line.origin() + line.direction() * t) - origin).dot(normal);
    let start = finite(height(domain.start()))?;
    finite(height(domain.end()))?;
    let slope = line.direction().dot(normal);
    let mut roots = Vec::new();
    if slope != 0.0 {
        let step = start / slope;
        let scale = domain.start().abs() + step.abs();
        if let Some(parameter) = within(domain.start() - step, scale, domain) {
            let contact = Contact::Transversal;
            roots.push(Root { parameter, contact });
        }
    }
    let deviation = move |from: f64, to: f64| height(from).abs().max(height(to).abs());
    Ok(Found {
        deviation: Box::new(deviation),
        roots,
    })
}

pub(super) fn conic<'a>(
    conic: &Conic<'a>,
    plane: &Plane,
    tolerance: Tolerance,
) -> Result<Found<'a>, IntersectError> {
    let (origin, normal) = (plane.frame().origin(), plane.frame().z_axis());
    let frame = conic.frame;
    let a = finite((frame.origin() - origin).dot(normal))?;
    let b = conic.x_radius * frame.x_axis().dot(normal);
    let c = conic.y_radius * frame.y_axis().dot(normal);
    let height = move |t: f64| a + b * t.cos() + c * t.sin();
    let (radius, phase) = (b.hypot(c), c.atan2(b));
    let domain = conic.domain;
    let mut roots = Vec::new();
    let reach = radius - a.abs();
    let nearest = shift_into(if a < 0.0 { phase } else { phase + PI }, domain);
    let touch = nearest.filter(|_| tolerance.is_zero(reach));
    if let Some(parameter) = touch {
        let contact = Contact::Tangent;
        roots.push(Root { parameter, contact });
    }
    if reach > 0.0 {
        // The touch stands for the crossings beside it, which are no more than
        // a quarter turn away. An arc of nearly a turn may have the touch near
        // one end and a crossing, on a stretch of its own, near the other.
        let closed = conic.is_closed(tolerance);
        let alone = |t: f64| touch.is_none_or(|touch| !closed && (t - touch).abs() > PI);
        let spread = (-a / radius).clamp(-1.0, 1.0).acos();
        let mut angles = vec![phase - spread, phase + spread];
        angles.dedup();
        let inside = angles.into_iter().filter_map(|t| shift_into(t, domain));
        for parameter in inside.filter(|&t| alone(t)) {
            let contact = Contact::Transversal;
            roots.push(Root { parameter, contact });
        }
    }
    // The heights are extreme at the ends and where the slope is zero.
    let deviation = move |from: f64, to: f64| {
        [phase, phase + PI]
            .into_iter()
            .filter_map(|angle| shift_between(angle, from, to))
            .map(|t| height(t).abs())
            .fold(height(from).abs().max(height(to).abs()), f64::max)
    };
    Ok(Found {
        deviation: Box::new(deviation),
        roots,
    })
}
