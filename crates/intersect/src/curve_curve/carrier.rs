//! How one curve meets the whole line, circle or ellipse of another on the
//! surface they share: where it crosses or touches it, and how far from it it
//! gets.

use crate::curve_surface::{Conic, Found, Root, Shape, cylinder, plane};
use crate::{Contact, IntersectError};
use geometry::{Curve, Frame, Line, ParameterRange, Point3, Vector3};
use numeric::Tolerance;
use std::f64::consts::TAU;

/// The surface two curves share.
pub(super) enum Shared {
    Plane { normal: Vector3 },
    Cylinder { origin: Point3, axis: Vector3 },
}

/// Where one curve comes to the whole line, circle or ellipse of another.
pub(super) struct Meeting<'a> {
    /// The crossings and touches, as points of the two whole curves.
    pub points: Vec<(Point3, Contact)>,
    /// Places where the walked curve is nearest the other whole line or circle
    /// in space: not those of `points` if the two are off the surface by
    /// different amounts.
    pub nearest: Vec<Point3>,
    /// The largest distance from the other whole curve of the walked one
    /// between two of its parameters.
    pub deviation: Box<dyn Fn(f64, f64) -> f64 + 'a>,
}

impl Conic<'_> {
    /// The point at `t` of the whole circle or ellipse.
    fn whole_point(&self, t: f64) -> Point3 {
        let (sin, cos) = t.sin_cos();
        let (x, y) = (self.frame.x_axis(), self.frame.y_axis());
        self.frame.origin() + x * (self.x_radius * cos) + y * (self.y_radius * sin)
    }

    pub fn is_circle(&self) -> bool {
        self.x_radius == self.y_radius
    }

    /// Where the unit vector `v` of its plane goes if the circle of radius 1
    /// is stretched along the axes of the ellipse: the same whichever axes and
    /// direction the ellipse is written with.
    fn stretched(&self, v: Vector3) -> Vector3 {
        let (x, y) = (self.frame.x_axis(), self.frame.y_axis());
        x * (x.dot(v) * self.x_radius) + y * (y.dot(v) * self.y_radius)
    }

    /// A bound on the distance from either ellipse to the other.
    fn gap_to(&self, other: &Conic) -> f64 {
        let apart = |v: Vector3| (self.stretched(v) - other.stretched(v)).length();
        let shape = apart(self.frame.x_axis()).hypot(apart(self.frame.y_axis()));
        (self.frame.origin() - other.frame.origin()).length() + shape
    }
}

/// How `walked` meets the whole curve of `other`. A line is never walked
/// against a circle or an ellipse, nor a circle against an ellipse.
pub(super) fn meet<'a>(
    walked: &Shape<'a>,
    other: &Shape<'a>,
    on: &Shared,
    tolerance: Tolerance,
) -> Result<Meeting<'a>, IntersectError> {
    match (walked, other) {
        (&Shape::Line(walked), &Shape::Line(other)) => {
            Ok(lines(walked, other, across(other, on)?, tolerance))
        }
        (Shape::Conic(walked), &Shape::Line(other)) => {
            let normal = across(other, on)?;
            let whole = whole(walked)?;
            let mut found = crossings(tolerance, |within| {
                plane::conic(&whole, other.origin(), normal, within)
            })?;
            // The distance from the line is that from the axis of a cylinder
            // of no radius.
            let axis = Frame::new(other.origin(), other.direction(), normal, tolerance)?;
            let space = cylinder::conic(&whole, &axis, 0.0, tolerance)?;
            found.deviation = space.deviation;
            Ok(around(whole, found, space.roots, tolerance))
        }
        (Shape::Conic(walked), Shape::Conic(other)) => {
            let whole = whole(walked)?;
            let (frame, flat) = (other.frame, matches!(on, Shared::Plane { .. }));
            let through = |within| plane::conic(&whole, frame.origin(), frame.z_axis(), within);
            let height = through(tolerance)?.deviation;
            let in_its_plane =
                || tolerance.is_zero(height(whole.domain.start(), whole.domain.end()));
            if other.is_circle() {
                let across = |within| cylinder::conic(&whole, frame, other.x_radius, within);
                let radial = across(tolerance)?.deviation;
                // Two circles in one plane cross as on a plane, and others
                // where one passes through the other's plane.
                let mut found = if flat || in_its_plane() {
                    crossings(tolerance, across)?
                } else {
                    crossings(tolerance, through)?
                };
                // The distance from the whole circle is the one to its
                // cylinder and the one from its plane at once.
                found.deviation =
                    Box::new(move |from, to| radial(from, to).hypot(height(from, to)));
                let nearest = nearest_to_circle(&whole, frame, other.x_radius);
                return Ok(around(whole, found, nearest, tolerance));
            }
            let gap = walked.gap_to(other);
            if tolerance.is_zero(gap) {
                return Ok(Meeting {
                    points: Vec::new(),
                    nearest: Vec::new(),
                    deviation: Box::new(move |_, _| gap),
                });
            }
            // In the other's plane though not the same ellipse: near it on some
            // of the way only, which is not solved.
            if flat || in_its_plane() {
                return Err(IntersectError::UnsupportedCurve);
            }
            let found = crossings(tolerance, through)?;
            Ok(around(whole, found, Vec::new(), tolerance))
        }
        _ => Err(IntersectError::UnsupportedCurve),
    }
}

/// The crossings and touches of what `solve` solves for. Within the tolerance
/// a solver gives one touch for the crossings beside it, but the curves are
/// apart by more than what it solves for, and may be near at those crossings
/// and not at the touch: so each crossing is solved for by itself as well.
fn crossings<'a>(
    tolerance: Tolerance,
    solve: impl Fn(Tolerance) -> Result<Found<'a>, IntersectError>,
) -> Result<Found<'a>, IntersectError> {
    let sharp = Tolerance::new(f64::MIN_POSITIVE, tolerance.angular()).unwrap_or(tolerance);
    let mut found = solve(tolerance)?;
    found.roots.retain(|root| root.contact == Contact::Tangent);
    let crossed = solve(sharp)?.roots;
    let crossed = crossed
        .into_iter()
        .filter(|root| root.contact == Contact::Transversal);
    found.roots.extend(crossed);
    Ok(found)
}

/// The unit vector of the surface that is square to `line`.
fn across(line: &Line, on: &Shared) -> Result<Vector3, IntersectError> {
    let normal = match *on {
        Shared::Plane { normal } => normal,
        Shared::Cylinder { origin, axis } => {
            let domain = line.domain();
            let middle = 0.5 * (domain.start() + domain.end());
            let from = line.origin() + line.direction() * middle - origin;
            axis.cross(from.cross(axis))
        }
    };
    Ok(normal.cross(line.direction()).normalized()?)
}

fn lines<'a>(walked: &'a Line, other: &Line, normal: Vector3, tolerance: Tolerance) -> Meeting<'a> {
    let from = walked.origin() - other.origin();
    let up = other.direction().cross(normal);
    // The distance from the other line in the surface and out of it, each
    // linear along the walked one.
    let (start, slope) = (from.dot(normal), walked.direction().dot(normal));
    let (rise, climb) = (from.dot(up), walked.direction().dot(up));
    // Where the two are nearest: their crossing, if they are level. Parallel
    // lines have no such place.
    let t = -(start * slope + rise * climb) / (slope * slope + climb * climb);
    let point = walked.origin() + walked.direction() * t;
    let apart = move |t: f64| (start + slope * t).hypot(rise + climb * t);
    let deviation = move |from, to| apart(from).max(apart(to));
    // Rounding gives lines that are one a slope, and so a crossing anywhere.
    let along = walked.domain();
    let everywhere = tolerance.is_zero(deviation(along.start(), along.end()));
    let contact = if slope == 0.0 {
        Contact::Tangent
    } else {
        Contact::Transversal
    };
    let met = (!everywhere && point.is_finite()).then_some((point, contact));
    Meeting {
        points: met.into_iter().collect(),
        nearest: Vec::new(),
        deviation: Box::new(deviation),
    }
}

/// Where the whole circle or ellipse is nearest the circle of `radius` about
/// the z axis of `frame`: each place where the distance is least among samples
/// of a turn, refined between its neighbours.
fn nearest_to_circle(whole: &Conic, frame: &Frame, radius: f64) -> Vec<Root> {
    const SAMPLES: usize = 64;
    let distance = |t: f64| {
        let from = whole.whole_point(t) - frame.origin();
        let up = from.dot(frame.z_axis());
        ((from - frame.z_axis() * up).length() - radius).hypot(up)
    };
    let step = TAU / SAMPLES as f64;
    let start = whole.domain.start();
    let values: Vec<f64> = (0..SAMPLES)
        .map(|i| distance(start + step * i as f64))
        .collect();
    let least = |&i: &usize| {
        let before = values[(i + SAMPLES - 1) % SAMPLES];
        values[i] <= before && values[i] < values[(i + 1) % SAMPLES]
    };
    let refined = |i: usize| {
        let at = start + step * i as f64;
        let (mut low, mut high) = (at - step, at + step);
        for _ in 0..64 {
            let third = (high - low) / 3.0;
            if distance(low + third) < distance(high - third) {
                high -= third;
            } else {
                low += third;
            }
        }
        Root {
            parameter: start + (low - start).rem_euclid(TAU),
            contact: Contact::Tangent,
        }
    };
    (0..SAMPLES).filter(least).map(refined).collect()
}

/// The whole circle or ellipse, from the start of the arc.
fn whole<'a>(conic: &Conic<'a>) -> Result<Conic<'a>, IntersectError> {
    let start = conic.domain.start();
    let domain = ParameterRange::new(start, start + TAU)?;
    Ok(Conic { domain, ..*conic })
}

/// The meeting of a whole circle or ellipse, from the crossings and touches
/// and the distance of `found`, and the `nearest` places.
fn around<'a>(
    whole: Conic<'a>,
    found: Found<'a>,
    nearest: Vec<Root>,
    tolerance: Tolerance,
) -> Meeting<'a> {
    let domain = whole.domain;
    let deviation = found.deviation;
    // Roots of a curve that is within the tolerance all the way round are
    // rounding.
    let everywhere = tolerance.is_zero(deviation(domain.start(), domain.end()));
    let kept = |_: &&Root| !everywhere;
    let at = |root: &Root| whole.whole_point(root.parameter);
    let crossings = found.roots.iter().filter(kept);
    Meeting {
        points: crossings.map(|root| (at(root), root.contact)).collect(),
        nearest: nearest.iter().filter(kept).map(at).collect(),
        deviation,
    }
}
