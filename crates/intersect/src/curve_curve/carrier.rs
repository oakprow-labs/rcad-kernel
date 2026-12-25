//! How one curve meets the whole line, circle or ellipse of another on the
//! surface they share: where it crosses or touches it, and how far from it it
//! gets.

use crate::curve_surface::{Conic, Found, Root, Shape, cylinder, farthest, plane, trig};
use crate::{Contact, IntersectError};
use geometry::{Curve, Ellipse, Frame, Line, ParameterRange, Point3, Vector3};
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
    /// Places where the walked curve is nearest the other whole curve in space:
    /// not those of `points` if the two are off the surface by different
    /// amounts, or if they come near without crossing where one is steep.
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

    /// Whether the axis of a cylinder goes through the inside of the circle or
    /// ellipse as seen along it, as it does for a section of that cylinder.
    fn goes_round(&self, origin: Point3, axis: Vector3) -> bool {
        let flat = |v: Vector3| axis.cross(v.cross(axis));
        let centre = flat(self.frame.origin() - origin);
        let x = flat(self.frame.x_axis()) * self.x_radius;
        let y = flat(self.frame.y_axis()) * self.y_radius;
        // The axis is at `centre + u x + v y`: inside if `u^2 + v^2 < 1`.
        let area = axis.dot(x.cross(y));
        let u = axis.dot(y.cross(centre));
        let v = axis.dot(centre.cross(x));
        u.hypot(v) < area.abs()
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
            let gap = walked.gap_to(other);
            // The searches below follow curves round a cylinder. Others that
            // lie on it are small loops, whose meetings they can miss.
            if let Shared::Cylinder { origin, axis } = *on
                && !tolerance.is_zero(gap)
                && !(walked.goes_round(origin, axis) && other.goes_round(origin, axis))
            {
                return Err(IntersectError::UnsupportedCurve);
            }
            let whole = whole(walked)?;
            let (frame, flat) = (other.frame, matches!(on, Shared::Plane { .. }));
            let through = |within| plane::conic(&whole, frame.origin(), frame.z_axis(), within);
            let height = through(tolerance)?.deviation;
            let in_its_plane =
                || tolerance.is_zero(height(whole.domain.start(), whole.domain.end()));
            if other.is_circle() {
                let size = other.x_radius;
                let across = |within| cylinder::conic(&whole, frame, size, within);
                let radial = across(tolerance)?.deviation;
                // Two circles in one plane cross as on a plane, and others
                // where one passes through the other's plane.
                let mut found = if flat || in_its_plane() {
                    crossings(tolerance, across)?
                } else {
                    crossings(tolerance, through)?
                };
                let to_circle = move |t: f64| {
                    let from = whole.whole_point(t) - frame.origin();
                    let up = from.dot(frame.z_axis());
                    ((from - frame.z_axis() * up).length() - size).hypot(up)
                };
                let start = whole.domain.start();
                let nearest = least(to_circle, start);
                let greatest = least(move |t| -to_circle(t), start);
                let checked: Vec<(f64, f64)> = greatest
                    .into_iter()
                    .map(|root| (root.parameter, to_circle(root.parameter)))
                    .collect();
                // The distance from the whole circle is the one to its
                // cylinder and the one from its plane at once. The greatest of
                // the two together bounds it, and where that bound is not
                // under the tolerance its own greatest values are taken.
                found.deviation = Box::new(move |from, to| {
                    let bound = radial(from, to).hypot(height(from, to));
                    if tolerance.is_zero(bound) {
                        bound
                    } else {
                        farthest(to_circle, &checked, from, to)
                    }
                });
                return Ok(around(whole, found, nearest, tolerance));
            }
            if tolerance.is_zero(gap) {
                return Ok(Meeting {
                    points: Vec::new(),
                    nearest: Vec::new(),
                    deviation: Box::new(move |_, _| gap),
                });
            }
            // Two ellipses that are not one are not solved on a plane, nor on a
            // cylinder where one keeps to the other's plane all the way round.
            let Shared::Cylinder { axis, .. } = *on else {
                return Err(IntersectError::UnsupportedCurve);
            };
            if in_its_plane() {
                return Err(IntersectError::UnsupportedCurve);
            }
            let mut found = crossings(tolerance, through)?;
            let full = ParameterRange::FULL_TURN;
            let ellipse = Ellipse::new(*frame, other.x_radius, other.y_radius, full, tolerance)?;
            // A point with no single nearest one is nowhere near.
            let to_ellipse = move |t: f64| {
                let nearest = ellipse.nearest_point(whole.whole_point(t), tolerance);
                nearest.map_or(f64::INFINITY, |n| n.distance)
            };
            let start = whole.domain.start();
            let turns = stationary(&whole, axis, frame)?;
            let mut nearest = least(to_ellipse, start);
            let contact = Contact::Tangent;
            nearest.extend(turns.iter().map(|&parameter| Root { parameter, contact }));
            // The distance is greatest at a turn, exactly, unless what the
            // curves being off the cylinder adds to it moves that place: so
            // it is closed in on as well.
            let greatest = least(move |t| -to_ellipse(t), start);
            let checked: Vec<(f64, f64)> = greatest
                .into_iter()
                .map(|root| root.parameter)
                .chain(turns)
                .map(|t| (t, to_ellipse(t)))
                .collect();
            found.deviation = Box::new(move |from, to| farthest(to_ellipse, &checked, from, to));
            Ok(around(whole, found, nearest, tolerance))
        }
        _ => Err(IntersectError::UnsupportedCurve),
    }
}

/// The point of the whole line, circle or ellipse of `of` nearest `p`, if there
/// is just one.
pub(super) fn foot(of: &Shape, p: Point3, tolerance: Tolerance) -> Option<Point3> {
    match of {
        Shape::Line(line) => {
            let along = (p - line.origin()).dot(line.direction());
            Some(line.origin() + line.direction() * along)
        }
        Shape::Conic(conic) if conic.is_circle() => {
            let from = p - conic.frame.origin();
            let (x, y) = (
                from.dot(conic.frame.x_axis()),
                from.dot(conic.frame.y_axis()),
            );
            (x.hypot(y) > 0.0).then(|| conic.whole_point(y.atan2(x)))
        }
        Shape::Conic(conic) => {
            let full = ParameterRange::FULL_TURN;
            let (x, y) = (conic.x_radius, conic.y_radius);
            let whole = Ellipse::new(*conic.frame, x, y, full, tolerance).ok()?;
            let nearest = whole.nearest_point(p, tolerance).ok()?;
            whole.evaluate(nearest.parameter).ok()
        }
        Shape::Spline(_) => None,
    }
}

/// Whether one of two curves is all less than the tolerance from the whole
/// line, circle or ellipse of the other. `meeting` is that of the first.
pub(super) fn one_runs_along(
    (walked, walked_curve): (&Shape, &dyn Curve),
    (other, other_curve): (&Shape, &dyn Curve),
    meeting: &Meeting,
    on: &Shared,
    tolerance: Tolerance,
) -> Result<bool, IntersectError> {
    let domain = walked_curve.domain();
    if tolerance.is_zero((meeting.deviation)(domain.start(), domain.end())) {
        return Ok(true);
    }
    let domain = other_curve.domain();
    let distance = |t: f64| {
        let p = other_curve.evaluate(t).ok();
        let apart = p.and_then(|p| Some((p - foot(walked, p, tolerance)?).length()));
        apart.unwrap_or(f64::INFINITY)
    };
    if !under(distance, domain, tolerance) {
        return Ok(false);
    }
    // Two curves of one kind are measured the same way both times: whichever
    // is followed, the answer is the same.
    let alike = match (walked, other) {
        (Shape::Line(_), Shape::Line(_)) => true,
        (Shape::Conic(a), Shape::Conic(b)) => a.is_circle() == b.is_circle(),
        _ => false,
    };
    if !alike {
        return Ok(true);
    }
    match meet(other, walked, on, tolerance) {
        Ok(back) => Ok(tolerance.is_zero((back.deviation)(domain.start(), domain.end()))),
        // The pair is solved one way round only: the samples stand.
        Err(IntersectError::UnsupportedCurve) => Ok(true),
        Err(error) => Err(error),
    }
}

/// Whether `distance` is less than the tolerance all along `domain`: at samples
/// of it, and where it is greatest between two of them.
fn under(distance: impl Fn(f64) -> f64, domain: ParameterRange, tolerance: Tolerance) -> bool {
    const SAMPLES: usize = 64;
    let at = |i: usize| {
        let t = domain.start() + domain.length() * i as f64 / SAMPLES as f64;
        t.min(domain.end())
    };
    let mut values = Vec::with_capacity(SAMPLES + 1);
    for i in 0..=SAMPLES {
        values.push(distance(at(i)));
        if !tolerance.is_zero(values[i]) {
            return false;
        }
    }
    let peaks = (1..SAMPLES).filter(|&i| values[i] >= values[i - 1] && values[i] > values[i + 1]);
    peaks.into_iter().all(|i| {
        let (mut low, mut high) = (at(i - 1), at(i + 1));
        for _ in 0..64 {
            let third = (high - low) / 3.0;
            if distance(low + third) < distance(high - third) {
                low += third;
            } else {
                high -= third;
            }
        }
        tolerance.is_zero(distance(low))
    })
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

/// The parameters of `walked`, a section of the cylinder about `axis`, where
/// its distance from the section in the plane of `other`, taken on the
/// cylinder, is stationary away from their crossings.
///
/// With `h` the height of the point above that plane and `p` the part of the
/// plane's normal along the radius there, that distance is
/// `|h| / sqrt(1 - p^2)`. Both `h = a + b cos t + c sin t` and
/// `p = d cos t + e sin t`, so it is stationary at the zeros of
/// `h' - p (h' p - h p')`, which is of the second degree.
fn stationary(walked: &Conic, axis: Vector3, other: &Frame) -> Result<Vec<f64>, IntersectError> {
    let normal = other.z_axis();
    let outward = |v: Vector3| axis.cross(v.cross(axis)).normalized();
    let a = (walked.frame.origin() - other.origin()).dot(normal);
    let b = walked.x_radius * walked.frame.x_axis().dot(normal);
    let c = walked.y_radius * walked.frame.y_axis().dot(normal);
    let d = outward(walked.frame.x_axis())?.dot(normal);
    let e = outward(walked.frame.y_axis())?.dot(normal);
    let k = c * d - b * e;
    let zeros = trig::zeros(c - k * d, -b - k * e, a * d * e, 0.5 * a * (e * e - d * d));
    let start = walked.domain.start();
    let placed = zeros
        .into_iter()
        .map(|t| start + (t - start).rem_euclid(TAU));
    Ok(placed.collect())
}

/// Where `distance`, along a turn from `start`, is least: each place where it
/// is least among samples, refined between its neighbours.
fn least(distance: impl Fn(f64) -> f64, start: f64) -> Vec<Root> {
    const SAMPLES: usize = 64;
    let step = TAU / SAMPLES as f64;
    let values: Vec<f64> = (0..SAMPLES)
        .map(|i| distance(start + step * i as f64))
        .collect();
    let lowest = |&i: &usize| {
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
    (0..SAMPLES).filter(lowest).map(refined).collect()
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
