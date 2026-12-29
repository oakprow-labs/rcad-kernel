//! How one curve meets the whole line, circle or ellipse of another on the
//! surface they share: where it crosses or touches it, and how far from it it
//! gets.

use crate::curve_surface::{Conic, Found, Root, Shape, cylinder, farthest, plane, trig};
use crate::{Contact, IntersectError};
use geometry::{Curve, Ellipse, Line, ParameterRange, Point3, Vector3};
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
    /// Whether the walked curve is less than the tolerance from the other whole
    /// one all the way between two of its parameters.
    pub near: Box<dyn Fn(f64, f64) -> bool + 'a>,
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

    /// The parameter of the whole circle or ellipse, which goes round the axis
    /// through `origin`, at the angle about it that `p` is at.
    fn beside(&self, p: Point3, origin: Point3, axis: Vector3) -> f64 {
        let across = axis.cross(p - origin);
        // How far the point at `s` is to the left of `p` seen from the axis:
        // `a + b cos s + c sin s`. It grows with the angle at that of `p`, and
        // falls on the other side of the axis.
        let a = (self.frame.origin() - origin).dot(across);
        let b = self.x_radius * self.frame.x_axis().dot(across);
        let c = self.y_radius * self.frame.y_axis().dot(across);
        let spread = (-a / b.hypot(c)).clamp(-1.0, 1.0).acos();
        c.atan2(b) - spread.copysign(axis.dot(self.frame.z_axis()))
    }

    /// The parameter of the point of the whole circle or ellipse nearest `p`,
    /// if there is just one.
    fn nearest(&self, p: Point3, tolerance: Tolerance) -> Option<f64> {
        let from = p - self.frame.origin();
        let (x, y) = (from.dot(self.frame.x_axis()), from.dot(self.frame.y_axis()));
        if self.is_circle() {
            return (x.hypot(y) > 0.0).then(|| y.atan2(x));
        }
        let (x, y, full) = (self.x_radius, self.y_radius, ParameterRange::FULL_TURN);
        let whole = Ellipse::new(*self.frame, x, y, full, tolerance).ok()?;
        Some(whole.nearest_point(p, tolerance).ok()?.parameter)
    }

    /// A bound on the distance from either ellipse to the other.
    fn gap_to(&self, other: &Conic) -> f64 {
        let apart = |v: Vector3| (self.stretched(v) - other.stretched(v)).length();
        let shape = apart(self.frame.x_axis()).hypot(apart(self.frame.y_axis()));
        (self.frame.origin() - other.frame.origin()).length() + shape
    }
}

/// How far one curve is to get past another to cross it, as a share of the
/// tolerance. Rounding alone puts curves that touch a little past each other: at
/// the largest size that a tolerance is good for, 1e11 times it, a unit in the
/// last place is a 65,536th of it, and the machine epsilon times that size a
/// 45,000th.
const PAST: f64 = 1.0 / 1024.0;

/// The tolerance under which one curve is not past another.
pub(super) fn past(tolerance: Tolerance) -> Tolerance {
    Tolerance::new(PAST * tolerance.linear(), tolerance.angular()).unwrap_or(tolerance)
}

/// How `walked` meets the whole curve of `other`, or `None` for the pairs that
/// are left to the search of `parts`. A line is never walked against a circle
/// or an ellipse, nor a circle against an ellipse.
pub(super) fn meet<'a>(
    walked: &Shape<'a>,
    other: &Shape<'a>,
    on: &Shared,
    tolerance: Tolerance,
) -> Result<Option<Meeting<'a>>, IntersectError> {
    match (walked, other) {
        (&Shape::Line(walked), &Shape::Line(other)) => {
            Ok(Some(lines(walked, other, across(other, on)?, tolerance)))
        }
        (Shape::Conic(walked), &Shape::Line(line)) => {
            let (origin, normal) = (line.origin(), across(line, on)?);
            let whole = whole(walked)?;
            let aside = |within| plane::conic(&whole, origin, normal, within);
            let up = line.direction().cross(normal);
            let apart = [
                aside(tolerance)?,
                plane::conic(&whole, origin, up, tolerance)?,
            ];
            Ok(Some(two_ways(
                whole,
                crossings(tolerance, aside)?,
                apart,
                tolerance,
            )))
        }
        (Shape::Conic(walked), &Shape::Conic(other)) => conics(walked, other, on, tolerance),
        _ => Err(IntersectError::UnsupportedCurve),
    }
}

fn conics<'a>(
    walked: &Conic<'a>,
    other: Conic<'a>,
    on: &Shared,
    tolerance: Tolerance,
) -> Result<Option<Meeting<'a>>, IntersectError> {
    if tolerance.is_zero(walked.gap_to(&other)) {
        return Ok(Some(Meeting {
            points: Vec::new(),
            nearest: Vec::new(),
            near: Box::new(|_, _| true),
        }));
    }
    // Two curves that go round a cylinder are followed round it. Others that lie
    // on it are small loops, whose meetings would be missed.
    if let Shared::Cylinder { origin, axis } = *on
        && !(walked.goes_round(origin, axis) && other.goes_round(origin, axis))
    {
        return Ok(None);
    }
    let whole = whole(walked)?;
    let (start, frame, size) = (whole.domain.start(), other.frame, other.x_radius);
    let across = |within| cylinder::conic(&whole, frame, size, within);
    let above = plane::conic(&whole, frame.origin(), frame.z_axis(), tolerance)?;
    let height = (above.deviation)(start, start + TAU);
    let roots = match *on {
        Shared::Cylinder { origin, axis } if !tolerance.is_zero(height) => {
            level(&whole, &other, (origin, axis), tolerance)
        }
        // Two ellipses that are not one have no closed form on a plane, nor on
        // a cylinder where one keeps to the other's plane all the way round.
        _ if !other.is_circle() => return Ok(None),
        // Two curves of one plane cross where they do on it.
        _ => crossings(tolerance, across)?,
    };
    if other.is_circle() {
        return Ok(Some(two_ways(
            whole,
            roots,
            [across(tolerance)?, above],
            tolerance,
        )));
    }
    // Where a steep section is level it bends sharply, and its distance from
    // another changes as fast: so the places are spaced by its direction too.
    let bends = even(0.0).into_iter().filter_map(|direction| {
        let (sin, cos) = direction.sin_cos();
        let s = (other.y_radius * sin).atan2(other.x_radius * cos);
        whole.nearest(other.whole_point(s), tolerance)
    });
    let met = roots.iter().map(|root| root.parameter);
    let places = [even(start), in_turn(start, bends), in_turn(start, met)];
    let shape = Shape::Conic(other);
    let distance = move |t: f64| apart(whole.whole_point(t), &shape, tolerance);
    let nearest = least(distance, &places);
    let turning = least(|t| -distance(t), &places).into_iter();
    let turning: Vec<(f64, f64)> = turning.map(|t| (t, distance(t))).collect();
    let near = move |from, to| tolerance.is_zero(farthest(distance, &turning, from, to));
    Ok(Some(around(whole, roots, nearest, Box::new(near))))
}

/// The meeting with a whole line or circle. The distance from it is made of two
/// at right angles, of which it is known exactly how great they get and where
/// they turn: from a plane through the line or the cylinder of the circle, and
/// from the plane that the line or the circle lies in.
fn two_ways<'a>(
    whole: Conic<'a>,
    roots: Vec<Root>,
    [aside, above]: [Found<'a>; 2],
    tolerance: Tolerance,
) -> Meeting<'a> {
    let start = whole.domain.start();
    // The turns of the distance from the plane add none: on a plane and beside a
    // ruling it is too slight to part two places, and `level` gives the others.
    let met = roots.iter().map(|root| root.parameter);
    let places = [even(start), in_turn(start, met.chain(aside.turning))];
    let (aside, above) = (aside.deviation, above.deviation);
    let nearest = least(|t| aside(t, t).hypot(above(t, t)), &places);
    let greatest = move |from, to| (aside(from, to), above(from, to));
    let near = move |from, to| all_under(&greatest, (from, to), HALVINGS, tolerance);
    around(whole, roots, nearest, Box::new(near))
}

/// Where two curves that go round a cylinder cross, and where they turn back
/// towards each other.
///
/// They cross where they are at one height at the same angle about the axis,
/// however far each is off the cylinder. The place where one passes through the
/// plane of the other is as much further from it as the other is steep.
fn level(
    whole: &Conic,
    other: &Conic,
    (origin, axis): (Point3, Vector3),
    tolerance: Tolerance,
) -> Vec<Root> {
    let above = |t: f64| {
        let p = whole.whole_point(t);
        (p - other.whole_point(other.beside(p, origin, axis))).dot(axis)
    };
    // From where the heights differ most, whose sign is the same a turn on.
    let differ = |a: &f64, b: &f64| above(*a).abs().total_cmp(&above(*b).abs());
    let start = even(0.0).into_iter().max_by(differ).unwrap_or(0.0);
    let places = [even(start)];
    let mut turns = least(above, &places);
    turns.extend(least(|t| -above(t), &places));
    let [places] = places;
    let mut cuts = in_turn(start, places.into_iter().chain(turns.iter().copied()));
    cuts.push(start + TAU);
    cuts.retain(|&t| !past(tolerance).is_zero(above(t)));
    let root = |contact| move |parameter| Root { parameter, contact };
    let crossed = trig::sign_changes(&above, &cuts).into_iter();
    let turned = turns.into_iter().map(root(Contact::Tangent));
    crossed
        .map(root(Contact::Transversal))
        .chain(turned)
        .collect()
}

/// How often `all_under` halves a stretch. The places it has looked at are then
/// so close that the distance is not a thousandth of the tolerance more between
/// two of them.
const HALVINGS: u32 = 10;

/// Whether the hypotenuse of two distances is less than the tolerance all the
/// way between two parameters. `greatest` gives the greatest of each between
/// two: over the tolerance in one is over it, and under it in both together is
/// under it. Where that does not decide, the stretch is halved.
fn all_under(
    greatest: &dyn Fn(f64, f64) -> (f64, f64),
    (from, to): (f64, f64),
    halvings: u32,
    tolerance: Tolerance,
) -> bool {
    let under = |(a, b): (f64, f64)| tolerance.is_zero(a.hypot(b));
    let half = |from, to| all_under(greatest, (from, to), halvings - 1, tolerance);
    let middle = 0.5 * (from + to);
    let both = greatest(from, to);
    under(both)
        || tolerance.is_zero(both.0.max(both.1))
            && [from, middle, to].iter().all(|&t| under(greatest(t, t)))
            && (halvings == 0 || half(from, middle) && half(middle, to))
}

/// The distance of `p` from the whole line, circle or ellipse of `of`; infinite
/// where no point of it is the one nearest, which is as far as it bends.
fn apart(p: Point3, of: &Shape, tolerance: Tolerance) -> f64 {
    foot(of, p, tolerance).map_or(f64::INFINITY, |foot| (p - foot).length())
}

/// The point of the whole line, circle or ellipse of `of` nearest `p`, if there
/// is just one.
pub(super) fn foot(of: &Shape, p: Point3, tolerance: Tolerance) -> Option<Point3> {
    match of {
        Shape::Line(line) => {
            let along = (p - line.origin()).dot(line.direction());
            Some(line.origin() + line.direction() * along)
        }
        Shape::Conic(conic) => conic.nearest(p, tolerance).map(|t| conic.whole_point(t)),
        Shape::Spline(_) => None,
    }
}

/// Whether one of two curves is all less than the tolerance from the whole
/// line, circle or ellipse of the other. Each is measured the same way, so the
/// answer does not depend on which comes first.
pub(super) fn one_runs_along(
    one: (&Shape, &dyn Curve),
    two: (&Shape, &dyn Curve),
    tolerance: Tolerance,
) -> bool {
    let within = |(_, curve): (&Shape, &dyn Curve), (of, _): (&Shape, &dyn Curve)| {
        let at = |t: f64| curve.evaluate(t);
        let distance = |t: f64| at(t).map_or(f64::INFINITY, |p| apart(p, of, tolerance));
        under(distance, curve.domain(), tolerance)
    };
    within(one, two) || within(two, one)
}

/// How many places of a turn, or of a curve, are looked at first.
const SAMPLES: usize = 64;

/// Whether `distance` is less than the tolerance all along `domain`: at samples
/// of it, and where it is greatest between two of them.
fn under(distance: impl Fn(f64) -> f64, domain: ParameterRange, tolerance: Tolerance) -> bool {
    let at = |i: usize| {
        let t = domain.start() + domain.length() * i as f64 / SAMPLES as f64;
        t.min(domain.end())
    };
    let values: Vec<f64> = (0..=SAMPLES).map(|i| distance(at(i))).collect();
    let mut peaks =
        (1..SAMPLES).filter(|&i| values[i] >= values[i - 1] && values[i] > values[i + 1]);
    values.iter().all(|&d| tolerance.is_zero(d))
        && peaks.all(|i| tolerance.is_zero(distance(dip(|t| -distance(t), at(i - 1), at(i + 1)))))
}

/// The crossings and touches of what `solve` solves for. Within the tolerance
/// a solver gives one touch for the crossings beside it, but the curves are
/// apart by more than what it solves for, and may be near at those crossings
/// and not at the touch: so each crossing is solved for by itself as well,
/// if one curve gets past the other there.
fn crossings<'a>(
    tolerance: Tolerance,
    solve: impl Fn(Tolerance) -> Result<Found<'a>, IntersectError>,
) -> Result<Vec<Root>, IntersectError> {
    let mut roots = solve(tolerance)?.roots;
    roots.retain(|root| root.contact == Contact::Tangent);
    let crossed = solve(past(tolerance))?.roots.into_iter();
    roots.extend(crossed.filter(|root| root.contact == Contact::Transversal));
    Ok(roots)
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

/// Two lines cross where they do as seen along `normal`, which is square to
/// `other` in the surface. Off the surface by different amounts, they are
/// nearest somewhere else.
fn lines<'a>(walked: &'a Line, other: &Line, normal: Vector3, tolerance: Tolerance) -> Meeting<'a> {
    let from = walked.origin() - other.origin();
    let up = other.direction().cross(normal);
    // The distance from the other line in the surface and out of it, each
    // linear along the walked one.
    let (start, slope) = (from.dot(normal), walked.direction().dot(normal));
    let (rise, climb) = (from.dot(up), walked.direction().dot(up));
    let at = |t: f64| walked.origin() + walked.direction() * t;
    let crossed = -start / slope;
    let nearest = -(start * slope + rise * climb) / (slope * slope + climb * climb);
    // Neither is a number if the lines are parallel.
    let reached = |t: f64| {
        let (domain, short) = (walked.domain(), tolerance.linear());
        (domain.start() - short..=domain.end() + short).contains(&t)
    };
    // Rounding gives lines that are one in the surface a slope, and so a
    // crossing: a curve then does not get past the other's line.
    let leaves = |line: &Line, t: f64| {
        let domain = line.domain();
        let furthest = (domain.start() - t).abs().max((domain.end() - t).abs());
        !past(tolerance).is_zero(slope * furthest)
    };
    let beside = (at(crossed) - other.origin()).dot(other.direction());
    let crosses = reached(crossed) && leaves(walked, crossed) && leaves(other, beside);
    let points = crosses.then(|| (at(crossed), Contact::Transversal));
    let nearest = reached(nearest).then(|| at(nearest));
    let apart = move |t: f64| (start + slope * t).hypot(rise + climb * t);
    Meeting {
        points: points.into_iter().collect(),
        nearest: nearest.into_iter().collect(),
        near: Box::new(move |from, to| tolerance.is_zero(apart(from).max(apart(to)))),
    }
}

/// Evenly spaced places round a turn from `start`.
fn even(start: f64) -> Vec<f64> {
    let step = TAU / SAMPLES as f64;
    (0..SAMPLES).map(|i| start + step * i as f64).collect()
}

/// The `places` in the turn from `start`, in order.
fn in_turn(start: f64, places: impl Iterator<Item = f64>) -> Vec<f64> {
    let mut places: Vec<f64> = places
        .map(|t| start + (t - start).rem_euclid(TAU))
        .collect();
    places.sort_by(f64::total_cmp);
    places
}

/// Where `distance` is least round a turn: each of the places of a list, in
/// order round it, where it is least among them, refined between its
/// neighbours.
fn least(distance: impl Fn(f64) -> f64, lists: &[Vec<f64>]) -> Vec<f64> {
    let mut found = Vec::new();
    for places in lists {
        let values: Vec<f64> = places.iter().map(|&t| distance(t)).collect();
        let last = places.len().saturating_sub(1);
        for i in 0..places.len() {
            let (before, low) = match i {
                0 => (last, places[last] - TAU),
                _ => (i - 1, places[i - 1]),
            };
            let (after, high) = match i {
                _ if i == last => (0, places[0] + TAU),
                _ => (i + 1, places[i + 1]),
            };
            if values[i] <= values[before] && values[i] < values[after] {
                found.push(dip(&distance, low, high));
            }
        }
    }
    found
}

/// The place between `low` and `high` where `f`, which has one dip there, is
/// least.
fn dip(f: impl Fn(f64) -> f64, mut low: f64, mut high: f64) -> f64 {
    for _ in 0..64 {
        let third = (high - low) / 3.0;
        if f(low + third) < f(high - third) {
            high -= third;
        } else {
            low += third;
        }
    }
    low
}

/// The whole circle or ellipse, from the start of the arc.
fn whole<'a>(conic: &Conic<'a>) -> Result<Conic<'a>, IntersectError> {
    let start = conic.domain.start();
    let domain = ParameterRange::new(start, start + TAU)?;
    Ok(Conic { domain, ..*conic })
}

/// The meeting of a whole circle or ellipse, from its crossings and touches, the
/// places where it is `nearest`, and where it is `near`.
fn around<'a>(
    whole: Conic<'a>,
    roots: Vec<Root>,
    nearest: Vec<f64>,
    near: Box<dyn Fn(f64, f64) -> bool + 'a>,
) -> Meeting<'a> {
    // Roots of a curve that is within the tolerance all the way round are
    // rounding.
    if near(whole.domain.start(), whole.domain.end()) {
        let (points, nearest) = (Vec::new(), Vec::new());
        return Meeting {
            points,
            nearest,
            near,
        };
    }
    let at = |t: f64| whole.whole_point(t);
    Meeting {
        points: roots
            .iter()
            .map(|root| (at(root.parameter), root.contact))
            .collect(),
        nearest: nearest.into_iter().map(at).collect(),
        near,
    }
}
