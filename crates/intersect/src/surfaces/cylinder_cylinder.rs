//! Two cylinders. One surface; parallel axes: two lines, a touching line or
//! nothing; equal radii with axes that meet: two ellipses. Every other pair is
//! for `cylinder_branches`.

use super::Piece;
use super::clip::{Allowance, Span, cylinder_reach, in_turn, rounding, touching_or_crossing};
use super::cylinder_branches;
use super::plane_cylinder::Conic;
use crate::curve_surface::{finite, shift_into, trig};
use crate::{Contact, Facing, IntersectError};
use geometry::{Cylinder, Frame, ParameterRange, Point3, Surface, Vector3};
use numeric::Tolerance;

/// The pieces of a pair and the points where they cross.
type Found = (Vec<Piece>, Vec<Point3>);

/// How the normals lie and how far the patches are apart if the two count as
/// one surface.
pub(super) fn coincidence(
    first: &Cylinder,
    second: &Cylinder,
    tolerance: Tolerance,
) -> Result<Option<(Facing, f64)>, IntersectError> {
    let rounding = rounding(cylinder_reach(first) + cylinder_reach(second));
    for (patch, carrier) in [(first, second), (second, first)] {
        let gap = finite(farthest_from(patch, carrier, rounding))?;
        if tolerance.is_zero(gap) {
            return Ok(Some((facing(patch, carrier)?, gap)));
        }
    }
    Ok(None)
}

/// How the normals lie at the middle of `patch`, which is along `carrier`:
/// against each other where one surface is outside the other.
fn facing(patch: &Cylinder, carrier: &Cylinder) -> Result<Facing, IntersectError> {
    let middle = |domain: ParameterRange| domain.start() + domain.length() / 2.0;
    let (u, v) = (middle(patch.u_domain()), middle(patch.v_domain()));
    let from = patch.evaluate(u, v)? - carrier.frame().origin();
    let axis = carrier.frame().z_axis();
    let out = from - axis * from.dot(axis);
    let same = patch.normal(u, v)?.dot(out) > 0.0;
    Ok(if same { Facing::Same } else { Facing::Opposite })
}

/// The largest distance from the patch of `one` to the carrier of `other`. An
/// offset of the axes of no more than `rounding` is none.
///
/// The distance from the other axis is convex along a ruling, so it is largest
/// on a rim. It is smallest on a rim, on an end of the turn or where it is 0.
/// So the angles looked at are the ends of the turn, those where it is
/// stationary round a rim and those of the rulings that reach the other axis,
/// each at both rims and where its ruling comes nearest.
fn farthest_from(one: &Cylinder, other: &Cylinder, rounding: f64) -> f64 {
    let (frame, radius) = (one.frame(), one.radius());
    let axis = other.frame().z_axis();
    let flat = |v: Vector3| v - axis * v.dot(axis);
    // From the other axis to the point of this one at `v`, in the other's
    // cross-section, is `start + drift * v`.
    let start = flat(frame.origin() - other.frame().origin());
    let drift = flat(frame.z_axis());
    let offset = |v: f64| {
        let offset = start + drift * v;
        if offset.length() <= rounding {
            Vector3::ZERO
        } else {
            offset
        }
    };
    let heights = one.v_domain();
    let ends = [heights.start(), heights.end()];
    let turn = one.u_domain();
    let mut angles = Vec::new();
    // Round the rim with its centre at `rim`, the slope of the squared
    // distance over twice the radius is a sum of this form.
    let (p, q) = (frame.x_axis().dot(axis), frame.y_axis().dot(axis));
    for rim in ends.map(offset) {
        angles.extend(trig::zeros(
            rim.dot(frame.y_axis()),
            -rim.dot(frame.x_axis()),
            -radius * p * q,
            radius * (p - q) * (p + q) / 2.0,
        ));
    }
    // Measured square to both axes, the line of the ruling at `u` is
    // `|miss + r cos(u - towards)|` from the other axis.
    let square = axis.cross(frame.z_axis());
    let sine = square.length();
    if sine > 0.0 {
        let towards = square.dot(frame.y_axis()).atan2(square.dot(frame.x_axis()));
        let miss = start.dot(square) / sine;
        let reaching = (-miss / radius).clamp(-1.0, 1.0).acos();
        angles.extend([towards - reaching, towards + reaching]);
    }
    let inside = angles.into_iter().filter_map(|u| shift_into(u, turn));
    let mut worst: f64 = 0.0;
    for u in [turn.start(), turn.end()].into_iter().chain(inside) {
        let (sin, cos) = u.sin_cos();
        let out = frame.x_axis() * cos + frame.y_axis() * sin;
        // Where the ruling comes nearest to the other axis.
        let speed = drift.dot(drift);
        let nearest = (speed > 0.0).then(|| {
            let v = -(start + flat(out) * radius).dot(drift) / speed;
            v.clamp(ends[0], ends[1])
        });
        for v in ends.into_iter().chain(nearest) {
            let offset = offset(v);
            // For one axis, written so that it is the radius itself. For two,
            // the vectors are added before they are squared: a large radius
            // and the offset may all but cancel.
            let from_other = if offset == Vector3::ZERO {
                let along = radius * out.dot(axis);
                ((radius - along) * (radius + along)).max(0.0).sqrt()
            } else {
                (offset + flat(out) * radius).length()
            };
            worst = worst.max((from_other - other.radius()).abs());
        }
    }
    worst
}

/// The pieces of two cylinders that are not one surface, and the points where
/// two of their curves cross.
pub(super) fn pieces(
    first: &Cylinder,
    second: &Cylinder,
    tolerance: Tolerance,
) -> Result<(Vec<Piece>, Vec<Point3>), IntersectError> {
    // One order whichever way round they come, so that both give one result.
    let (a, b) = if order(second) < order(first) {
        (second, first)
    } else {
        (first, second)
    };
    if parallel(a, b, tolerance) {
        Ok((lines(a, b, tolerance)?, Vec::new()))
    } else if let Some(found) = ellipses(a, b, tolerance)? {
        Ok(found)
    } else {
        // `order` puts the smaller radius first.
        Ok((cylinder_branches::pieces(a, b, tolerance)?, Vec::new()))
    }
}

/// Everything that tells one cylinder from another.
fn order(cylinder: &Cylinder) -> [f64; 14] {
    let (frame, u, v) = (cylinder.frame(), cylinder.u_domain(), cylinder.v_domain());
    let (o, z, x) = (frame.origin(), frame.z_axis(), frame.x_axis());
    let (radius, turn, height) = (cylinder.radius(), u.length(), v.length());
    [
        radius,
        height,
        turn,
        o.x,
        o.y,
        o.z,
        z.x,
        z.y,
        z.z,
        x.x,
        x.y,
        x.z,
        u.start(),
        v.start(),
    ]
}

/// Whether the axes are parallel over the patches: less than 45 degrees apart
/// and `s (h + s d) < tol`, with `s` the sine of the angle between them, `h`
/// the height of the shorter patch and `d` the larger diameter. A lean moves a
/// point by `s h` along the patches, and flattens a cross-section by less than
/// `s^2 d`.
fn parallel(a: &Cylinder, b: &Cylinder, tolerance: Tolerance) -> bool {
    let (one, two) = (a.frame().z_axis(), b.frame().z_axis());
    let sine = one.cross(two).length();
    let height = a.v_domain().length().min(b.v_domain().length());
    let diameter = 2.0 * a.radius().max(b.radius());
    sine < one.dot(two).abs() && tolerance.is_zero(sine * (height + sine * diameter))
}

/// The lines of two cylinders with parallel axes, along the first's.
fn lines(a: &Cylinder, b: &Cylinder, tolerance: Tolerance) -> Result<Vec<Piece>, IntersectError> {
    let (one, two) = (a.frame(), b.frame());
    let (axis, other) = (one.z_axis(), two.z_axis());
    let (r, s) = (a.radius(), b.radius());
    let (heights, others) = (a.v_domain(), b.v_domain());
    let size = cylinder_reach(a) + cylinder_reach(b);
    // Halfway along the part of the first axis that both patches reach.
    let lean = axis.dot(other);
    let base = (two.origin() - one.origin()).dot(axis);
    let reach = [others.start(), others.end()].map(|v| base + v * lean);
    let low = heights.start().max(reach[0].min(reach[1]));
    let high = heights.end().min(reach[0].max(reach[1]));
    let middle = (low + high) / 2.0;
    // From the first axis to the second, in the first's cross-section there.
    // The origins are differenced first: a point built up far from the origin
    // of space would round the offset, and with it where the lines are.
    let between = two.origin() - one.origin();
    let offset = between + other * ((middle - base) / lean) - axis * middle;
    // What rounding leaves along the axis would be magnified with the
    // direction, and move the lines along it.
    let offset = offset - axis * offset.dot(axis);
    let apart = finite(offset.length())?;
    let (apart, towards) = if apart <= rounding(size) {
        (0.0, one.x_axis())
    } else {
        (apart, offset * (1.0 / apart))
    };
    let side = axis.cross(towards);
    // How far apart the two circles are, outside each other or one inside.
    let outside = apart - (r + s);
    let within = (r - s).abs() - apart;
    let gap = outside.max(within);
    // The lines of a cut are `across` towards the second axis, and `half` to
    // each side.
    let (across, half) = if apart > 0.0 {
        // The radii are differenced before they are squared, which would
        // lose the digits of two large ones that are nearly equal.
        let across = (apart * apart + (r - s) * (r + s)) / (2.0 * apart);
        let factors = [-outside, -within, apart + r + s, apart + (r - s).abs()];
        let product: f64 = factors.iter().map(|f| f.max(0.0).sqrt()).product();
        (across, product / (2.0 * apart))
    } else {
        (0.0, 0.0)
    };
    // Circles that cross have lines, which an overflow here would lose.
    if gap < 0.0 {
        finite(across)?;
        finite(half)?;
    }
    // Where the line halfway between the circles, at their nearest, is. Of one
    // inside the other the first is inside, since `order` puts the smaller
    // radius first.
    let touch = if outside >= within {
        r + apart - s
    } else {
        apart - s - r
    };
    // The part inside both patches of the line at `from_axis` from the first
    // axis, where the surfaces cross at an angle of this sine.
    let cut = |from_axis: Vector3, contact, sine| {
        let allowance = Allowance::new(size, sine, tolerance);
        let origin = one.origin() + from_axis;
        let from_other = origin + axis * middle - two.origin();
        if !in_turn(a, from_axis, allowance) || !in_turn(b, from_other, allowance) {
            return None;
        }
        let start = (origin - two.origin()).dot(other);
        let ends = [others.start(), others.end()].map(|v| (v - start) / lean);
        let span = Span::over(heights).and(Span::between(ends, allowance.length));
        span.piece(origin, axis, contact).map(Piece::centred)
    };
    let crossing = || {
        let sine = (apart * half / (r * s)).min(1.0);
        [half, -half]
            .into_iter()
            .filter_map(|aside| cut(towards * across + side * aside, Contact::Transversal, sine))
            .collect()
    };
    let touching = || cut(towards * (touch / 2.0), Contact::Tangent, 1.0);
    // Circles of one radius that cut by less than the tolerance are nearest
    // where they cross, and neither side of the offset is the nearer for one
    // line to stand on: which cylinder is first may change when both move.
    let one_radius = within > outside && tolerance.is_zero(r - s);
    let shallow = tolerance.is_zero(gap) && -gap > rounding(size);
    if one_radius && shallow {
        // Lines under the tolerance from the touching line are that line, as
        // for other pairs. At exactly one radius of the tolerance or more
        // they are never that near, so the radii tell the side the line is
        // on, and moving both does not change it.
        let one_line = tolerance.is_zero((across - touch / 2.0).hypot(half));
        if let Some(line) = touching().filter(|_| one_line) {
            return Ok(vec![line]);
        }
        let lines: Vec<Piece> = crossing();
        if !lines.is_empty() {
            return Ok(lines);
        }
        // Where neither line of the cut is in both patches, they may still lie
        // along each other on a side of the offset. Away from the second axis
        // the surfaces are the depth of the cut apart; towards it they are
        // the distance of the axes and the difference of the radii apart,
        // which may be almost three tolerances.
        let near = apart - s - r;
        let far = tolerance.is_zero(apart + (s - r)).then_some(apart + s + r);
        let sides = [Some(near), far].into_iter().flatten();
        let found = sides.filter_map(|at| cut(towards * (at / 2.0), Contact::Tangent, 1.0));
        return Ok(found.collect());
    }
    Ok(touching_or_crossing(
        gap, half, size, tolerance, touching, crossing,
    ))
}

/// The two ellipses of cylinders of one radius whose axes meet, and the two
/// points where they cross, or `None` for a pair that is not so.
fn ellipses(
    a: &Cylinder,
    b: &Cylinder,
    tolerance: Tolerance,
) -> Result<Option<Found>, IntersectError> {
    let (one, two) = (a.frame(), b.frame());
    let (axis, other) = (one.z_axis(), two.z_axis());
    let normal = axis.cross(other);
    let square = normal.dot(normal);
    let between = two.origin() - one.origin();
    // How far the two axes, as lines, pass from each other.
    let miss = between.dot(normal) / square.sqrt();
    let equal = tolerance.is_zero(a.radius() - b.radius());
    if !equal || !tolerance.is_zero(miss) {
        return Ok(None);
    }
    if tolerance.is_zero(a.radius().min(b.radius())) {
        return Err(IntersectError::UnsupportedSurface);
    }
    // Halfway between the nearest points of the two axes.
    let along = |line: Vector3| between.cross(line).dot(normal) / square;
    let near = one.origin() + axis * along(other);
    let far = two.origin() + other * along(axis);
    let centre = near + (far - near) * 0.5;
    let turned = other * axis.dot(other).signum();
    let side = axis.cross(turned).normalized()?;
    let radius = (a.radius() + b.radius()) / 2.0;
    let size = cylinder_reach(a) + cylinder_reach(b);
    let bounds = [
        (axis, one.origin(), a.v_domain()),
        (other, two.origin(), b.v_domain()),
    ];
    // From each axis to the ellipses' centre, which is halfway between them.
    let off = [one, two].map(|frame| {
        let (from, axis) = (centre - frame.origin(), frame.z_axis());
        from - axis * from.dot(axis)
    });
    let mut pieces = Vec::new();
    // The ellipses are in the two planes that halve the angle between the
    // axes. Each comes with its major and minor directions, turning as the
    // first cylinder's `u` does, and the cosine of the angle between its
    // plane's normal and the axes.
    for (major, minor, cosine) in [
        (axis + turned, side, (axis - turned).length() / 2.0),
        (axis - turned, side * -1.0, (axis + turned).length() / 2.0),
    ] {
        let frame = Frame::new(centre, major.cross(minor), major, tolerance)?;
        let conic = Conic::ellipse(frame, finite(radius / cosine)?, radius);
        let turns = [conic.turn(a, off[0]), conic.turn(b, off[1])];
        let allowance = Allowance::new(size, cosine, tolerance);
        let found = conic.inside(&bounds, &turns, allowance, 0.0, size, tolerance);
        if !found.is_empty() && !conic.placed(tolerance) {
            return Err(IntersectError::ToleranceNotMet {});
        }
        pieces.extend(found);
    }
    let crossings = [radius, -radius].map(|out| centre + side * out);
    Ok(Some((pieces, crossings.to_vec())))
}
