use crate::{CollapsedSides, ConstructError, Revolution, RevolutionMap, RevolvedSurface};
use geometry::{
    Circle, Cone, Curve, Cylinder, Frame, GeometryError, Line, ParameterRange, Plane, Point3,
    Vector3,
};
use numeric::Tolerance;
use nurbs::{AngleMap, NurbsCurve, NurbsError, NurbsSurface};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);

/// The axis: a point on it and its unit direction.
struct Axis {
    origin: Point3,
    z: Vector3,
}

/// The axis, checked: direction first, then origin.
fn check_axis(origin: Point3, direction: Vector3) -> Result<Axis, ConstructError> {
    let z = direction.normalized()?;
    if !origin.is_finite() {
        return Err(GeometryError::NonFinitePoint.into());
    }
    Ok(Axis { origin, z })
}

/// The angle, checked: positive and finite, then at most a full turn.
fn check_angle(angle: f64) -> Result<ParameterRange, ConstructError> {
    // NaN fails both tests of the first.
    if !angle.is_finite() || angle <= 0.0 {
        return Err(ConstructError::InvalidAngle { angle });
    }
    let turn = ParameterRange::new(0.0, angle)?;
    if angle > TAU {
        return Err(GeometryError::ExceedsFullTurn { domain: turn }.into());
    }
    Ok(turn)
}

/// A point of the profile seen from the axis: the foot of its perpendicular
/// on the axis, the radial vector from the foot, and its length.
#[derive(Clone, Copy)]
struct Radial {
    foot: Point3,
    arm: Vector3,
    radius: f64,
}

impl Radial {
    fn new(point: Point3, axis: &Axis) -> Result<Self, ConstructError> {
        let offset = point - axis.origin;
        let height = offset.dot(axis.z);
        let foot = axis.origin + axis.z * height;
        let arm = point - foot;
        let radius = arm.length();
        // A point further from the axis's origin than an `f64` holds, as the
        // corner of a quarter turn of a circle near the limit is, is refused
        // although its coordinates fit, as `Line::between` refuses such a length.
        if !(foot.is_finite() && radius.is_finite() && offset.length().is_finite()) {
            return Err(NurbsError::Overflow.into());
        }
        Ok(Self { foot, arm, radius })
    }
}

/// What the checks on the profile's control points found out.
struct Profile {
    radials: Vec<Radial>,
    /// The unit radial vector of the control point farthest from the axis: the
    /// profile plane's `x` axis. Its `y` axis is the axis's `z` cross `x`.
    x: Vector3,
    /// The signed distance of each control point from the axis along `x`.
    rho: Vec<f64>,
    /// The largest distance of a control point from the axis.
    r_max: f64,
}

impl Profile {
    /// Checks the control points `points`, in this order: not all on the axis
    /// ([`ConstructError::ProfileOnAxis`]), all in the plane through the axis
    /// and the farthest of them ([`ConstructError::ProfileNotInAxisPlane`]).
    fn new(points: &[Point3], axis: &Axis, tolerance: Tolerance) -> Result<Self, ConstructError> {
        let radials = points
            .iter()
            .map(|&p| Radial::new(p, axis))
            .collect::<Result<Vec<_>, _>>()?;
        if radials.iter().all(|r| tolerance.is_zero(r.radius)) {
            return Err(ConstructError::ProfileOnAxis);
        }
        // The first one on a tie.
        let mut far = radials[0];
        for r in &radials[1..] {
            if r.radius > far.radius {
                far = *r;
            }
        }
        let x = far.arm.normalized()?;
        let y = axis.z.cross(x);
        if radials.iter().any(|r| !tolerance.is_zero(r.arm.dot(y))) {
            return Err(ConstructError::ProfileNotInAxisPlane);
        }
        let rho = radials.iter().map(|r| r.arm.dot(x)).collect();
        Ok(Self {
            r_max: far.radius,
            radials,
            x,
            rho,
        })
    }

    /// [`ConstructError::ProfileCrossesAxis`] if a signed distance reaches
    /// minus the linear tolerance (`<=`).
    fn check_crossing(&self, tolerance: Tolerance) -> Result<(), ConstructError> {
        check_least(
            self.rho.iter().copied().fold(f64::INFINITY, f64::min),
            tolerance,
        )
    }

    /// `Geometry(ExtentBelowTolerance)` if the farthest control point sweeps
    /// less than the linear tolerance.
    fn check_extent(&self, angle: f64, tolerance: Tolerance) -> Result<(), ConstructError> {
        let extent = self.r_max * angle;
        if tolerance.is_zero(extent) {
            return Err(GeometryError::ExtentBelowTolerance { extent }.into());
        }
        Ok(())
    }
}

/// [`ConstructError::ProfileCrossesAxis`] if the least signed distance from
/// the axis is at most minus the linear tolerance.
fn check_least(least: f64, tolerance: Tolerance) -> Result<(), ConstructError> {
    if least <= -tolerance.linear() {
        return Err(ConstructError::ProfileCrossesAxis);
    }
    Ok(())
}

/// The spline of a unit circle turned from 0 to `angle`, with the map from the
/// turn's angle to its parameter.
struct Turn {
    spline: NurbsCurve,
    angles: AngleMap,
    /// The circle's radius: a power of two, so that dividing by it is exact.
    radius: f64,
}

impl Turn {
    fn new(turn: ParameterRange, tolerance: Tolerance) -> Result<Self, ConstructError> {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
            Vector3::new(1.0, 0.0, 0.0),
            tolerance,
        )?;
        // The knots and weights depend on the domain only. A circle refuses a
        // sweep under the linear tolerance, so for a short turn of a profile far
        // from the axis it is made larger, by doubling.
        let mut radius = 1.0;
        let circle = loop {
            match Circle::new(frame, radius, turn, tolerance) {
                Err(GeometryError::ExtentBelowTolerance { .. }) if radius < 1e300 => radius *= 2.0,
                other => break other?,
            }
        };
        Ok(Self {
            spline: NurbsCurve::from_circle(&circle)?,
            angles: AngleMap::from_circle(&circle),
            radius,
        })
    }
}

/// The surface whose rows are the profile turned: `u` is the turn spline's
/// parameter, `v` the profile's.
///
/// The net is `Q_ij = foot_j + cx_i a_j + cy_i (z x a_j)` with weight
/// `wc_i * w_j`, where `(cx_i, cy_i)` is the turn spline's unit control point
/// `i`, and `foot_j`, `a_j` are those of the profile's control point `j`. Row 0
/// is the profile's, bit for bit.
fn spline_core(
    curve: &NurbsCurve,
    along: Option<AngleMap>,
    profile: &Profile,
    axis: &Axis,
    turn: ParameterRange,
    tolerance: Tolerance,
) -> Result<Revolution, ConstructError> {
    let (points, weights) = (curve.control_points(), curve.weights());
    let rim = Turn::new(turn, tolerance)?;
    let rows = rim.spline.control_points().len();
    let mut net = Vec::with_capacity(rows * points.len());
    let mut net_weights = Vec::with_capacity(net.capacity());
    for (i, (c, &wc)) in rim
        .spline
        .control_points()
        .iter()
        .zip(rim.spline.weights())
        .enumerate()
    {
        let (cx, cy) = (c.x / rim.radius, c.y / rim.radius);
        for ((&p, &w), r) in points.iter().zip(weights).zip(&profile.radials) {
            let q = if i == 0 {
                p
            } else {
                r.foot + r.arm * cx + axis.z.cross(r.arm) * cy
            };
            // A control point whose distance from the axis is more than an `f64`
            // holds, as a corner of a quarter turn of a profile near the limit
            // is, is refused although its coordinates fit: nothing could take
            // its radius.
            if !q.is_finite() || !(q - r.foot).length().is_finite() {
                return Err(NurbsError::Overflow.into());
            }
            net.push(q);
            net_weights.push(wc * w);
        }
    }
    let surface = NurbsSurface::new(
        rim.spline.knots().clone(),
        curve.knots().clone(),
        net,
        net_weights,
    )?;
    let (first, last) = (profile.radials[0], profile.radials[points.len() - 1]);
    Ok(Revolution {
        surface: RevolvedSurface::Spline(surface),
        map: RevolutionMap::spline(turn, rim.angles, along),
        collapsed: CollapsedSides {
            v_start: tolerance.is_zero(first.radius),
            v_end: tolerance.is_zero(last.radius),
        },
        deviation: 0.0,
    })
}

/// Turns `curve` by `angle` radians about the line through `axis_origin` along
/// `axis_direction`, whose own length is ignored, and gives the spline surface
/// it sweeps.
///
/// The turn is counter-clockwise about the direction (right hand), from the
/// profile at angle 0 to `angle`. A clockwise turn is a turn about the reversed
/// direction. `u` goes round the axis and `v` along the profile: `v` is the
/// curve's own parameter and `u` the parameter of the spline
/// [`NurbsCurve::from_circle`] makes of a circle over `[0, angle]`, whose knots
/// and weights the surface takes, so `u` is not the angle (see
/// [`nurbs::AngleMap`]). The net is each control point of the curve turned
/// along that spline's control polygon, and its row at `u = 0` is the curve's
/// control points, bit for bit. A turn of a full circle closes to rounding, not
/// bit for bit.
///
/// A control point out of the profile's plane by under the linear tolerance is
/// revolved as it stands: nothing is projected. A side is collapsed when its end
/// of the curve is less than the linear tolerance from the axis; the net is not
/// moved onto the axis.
///
/// # Errors
///
/// In this order: `Geometry(InvalidDirection)` for an axis direction that is
/// zero or not finite; `Geometry(NonFinitePoint)` for an origin that is not
/// finite; [`ConstructError::InvalidAngle`] for an angle that is NaN, infinite,
/// zero or negative; `Geometry(ExceedsFullTurn)` for an angle over a full turn
/// (a full turn is accepted); [`ConstructError::ProfileOnAxis`] if every control
/// point is less than the linear tolerance from the axis;
/// [`ConstructError::ProfileNotInAxisPlane`] if a control point is at least the
/// linear tolerance out of the plane through the axis and the control point
/// farthest from it; [`ConstructError::ProfileCrossesAxis`] if a control point
/// is on the far side of the axis, at least the linear tolerance past it
/// (a curve that stays on one side with a control polygon that does not is
/// refused: the test is on the control points); `Geometry(ExtentBelowTolerance)`
/// if the farthest control point's sweep is under the linear tolerance; then
/// whatever building refuses, such as `Nurbs(Overflow)` for a profile so far out
/// that a corner of the turn does not fit in an `f64`.
pub fn revolve_spline(
    curve: &NurbsCurve,
    axis_origin: Point3,
    axis_direction: Vector3,
    angle: f64,
    tolerance: Tolerance,
) -> Result<Revolution, ConstructError> {
    let axis = check_axis(axis_origin, axis_direction)?;
    let turn = check_angle(angle)?;
    let profile = Profile::new(curve.control_points(), &axis, tolerance)?;
    profile.check_crossing(tolerance)?;
    profile.check_extent(angle, tolerance)?;
    spline_core(curve, None, &profile, &axis, turn, tolerance)
}

/// A cone through the line's two ends, with `v` along its axis from the start's
/// foot. Its `z` is the axis or the axis reversed, whichever way the line gets
/// farther from it. An end less than the linear tolerance from the axis (`<`), or
/// not on the profile's side of it, is the apex, and the cone goes through the
/// axis there exactly. `half_angle` is the line's, in `[0, pi/2]`.
fn cone(
    line: &Line,
    half_angle: f64,
    noise: f64,
    profile: &Profile,
    axis: &Axis,
    turn: ParameterRange,
    tolerance: Tolerance,
) -> Result<Revolution, ConstructError> {
    // Only for what it refuses: a line past `nurbs::MAX_KNOT`, which was refused
    // while a cone was a spline, stays refused.
    NurbsCurve::from_line(line)?;
    let [start, end] = [profile.radials[0], profile.radials[1]];
    let at_apex = apexes(profile, tolerance);
    let [first, last] = signed_radii(profile, tolerance);
    let d = line.direction();
    let length = line.domain().length();
    let up = d.dot(axis.z);
    let sense = if (last - first) * up < 0.0 { -1.0 } else { 1.0 };
    let z = axis.z * sense;
    let most = |found: [f64; 2]| {
        let over = found.into_iter().filter(|&distance| distance > noise);
        over.fold(0.0_f64, f64::max)
    };
    // How far the apex's end of the line is from the axis, and how far an end is
    // out of the profile's plane.
    let apex = most([0, 1].map(|k| {
        if at_apex[k] {
            profile.radials[k].radius
        } else {
            0.0
        }
    }));
    let across = axis.z.cross(profile.x);
    let out_of_plane = most([start, end].map(|r| r.arm.dot(across).abs()));
    // How far `v` goes for each unit of `t`. Next to a quarter turn the tangent of
    // the half angle is coarse, so there the radius decides: the cone holds the
    // line's radius, and its height to rounding.
    let rise = if half_angle > FRAC_PI_4 {
        (last - first) / length / half_angle.tan()
    } else {
        up * sense
    };
    // Towards the farther end: an end out of the profile's plane is then off the
    // cone by no more than it is out, where from the nearer end it would be
    // magnified by the ratio of the two radii.
    let frame = Frame::new(start.foot, z, profile.x, tolerance)?;
    let u = if sense < 0.0 {
        ParameterRange::new(-turn.end(), 0.0)?
    } else {
        turn
    };
    let cone = Cone::new(
        frame,
        first,
        half_angle,
        u,
        between_zero_and(rise * length)?,
        tolerance,
    )?;
    Ok(Revolution {
        surface: RevolvedSurface::Cone(cone),
        map: RevolutionMap::cone(turn, line.domain().start(), rise, sense < 0.0),
        collapsed: CollapsedSides {
            v_start: at_apex[0],
            v_end: at_apex[1],
        },
        deviation: apex.max(out_of_plane),
    })
}

/// The range from `0` to `end`, whichever way round.
fn between_zero_and(end: f64) -> Result<ParameterRange, ConstructError> {
    Ok(ParameterRange::new(end.min(0.0), end.max(0.0))?)
}

/// Which of a cone's two ends are its apex. An end can be the linear tolerance or
/// more from the axis and still not on the profile's side of it, by being out of
/// the profile's plane.
fn apexes(profile: &Profile, tolerance: Tolerance) -> [bool; 2] {
    [0, 1].map(|k| tolerance.is_zero(profile.radials[k].radius) || profile.rho[k] <= 0.0)
}

/// The ends' signed distances from the axis, 0 for an apex.
fn signed_radii(profile: &Profile, tolerance: Tolerance) -> [f64; 2] {
    let at_apex = apexes(profile, tolerance);
    [0, 1].map(|k| if at_apex[k] { 0.0 } else { profile.rho[k] })
}

/// A cylinder about the axis, which is `frame`'s z, with `v` along it from the
/// frame's origin, the foot of the line's start.
fn cylinder(
    line: &Line,
    frame: Frame,
    radius: f64,
    turn: ParameterRange,
    deviation: f64,
    tolerance: Tolerance,
) -> Result<Revolution, ConstructError> {
    let rise = line.direction().dot(frame.z_axis());
    let length = line.domain().length();
    let cylinder = Cylinder::new(
        frame,
        radius,
        turn,
        between_zero_and(rise * length)?,
        tolerance,
    )?;
    Ok(Revolution {
        surface: RevolvedSurface::Cylinder(cylinder),
        map: RevolutionMap::cylinder(turn, line.domain().start(), rise),
        collapsed: CollapsedSides {
            v_start: false,
            v_end: false,
        },
        deviation,
    })
}

/// The bounding box of the annular sector between the signed radii `rho_start`
/// and `rho_end` and the angles `0` to `angle`, as `(u range, v range)`: the
/// four corners, and each multiple of a quarter turn strictly inside the turn
/// at the outer radius. The origin is not added.
fn sector_box(rho_start: f64, rho_end: f64, angle: f64) -> ([f64; 2], [f64; 2]) {
    let mut corners = Vec::with_capacity(8);
    for rho in [rho_start, rho_end] {
        let (sin, cos) = angle.sin_cos();
        corners.extend([(rho, 0.0), (rho * cos, rho * sin)]);
    }
    let outer = rho_start.max(rho_end);
    let mut quarter = 1;
    while f64::from(quarter) * FRAC_PI_2 < angle {
        let (x, y) = [(0.0, 1.0), (-1.0, 0.0), (0.0, -1.0), (1.0, 0.0)][(quarter as usize - 1) % 4];
        corners.push((outer * x, outer * y));
        quarter += 1;
    }
    let reach = |pick: fn(&(f64, f64)) -> f64| {
        corners
            .iter()
            .map(pick)
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], c| {
                [lo.min(c), hi.max(c)]
            })
    };
    (reach(|c| c.0), reach(|c| c.1))
}

/// A plane in the profile's frame, with the sector box widened by the linear
/// tolerance on each side, so that p-curves on its rim stay in its domain.
fn plane(
    line: &Line,
    profile: &Profile,
    axis: &Axis,
    turn: ParameterRange,
    tolerance: Tolerance,
) -> Result<Revolution, ConstructError> {
    let (rho_start, rho_end) = (profile.rho[0], profile.rho[1]);
    let frame = Frame::new(profile.radials[0].foot, axis.z, profile.x, tolerance)?;
    let (u, v) = sector_box(rho_start, rho_end, turn.end());
    let widen =
        |[lo, hi]: [f64; 2]| ParameterRange::new(lo - tolerance.linear(), hi + tolerance.linear());
    let plane = Plane::new(frame, widen(u)?, widen(v)?, tolerance)?;
    let length = line.domain().length();
    Ok(Revolution {
        surface: RevolvedSurface::Plane(plane),
        map: RevolutionMap::plane(
            turn,
            line.domain().start(),
            rho_start,
            (rho_end - rho_start) / length,
        ),
        collapsed: CollapsedSides {
            v_start: false,
            v_end: false,
        },
        deviation: length * line.direction().dot(axis.z).abs(),
    })
}

/// Turns `line` by `angle` radians about the line through `axis_origin` along
/// `axis_direction`, whose own length is ignored.
///
/// The turn is counter-clockwise about the direction, from the line at angle 0;
/// a clockwise turn is a turn about the reversed direction. `alpha` is the line's
/// angle to the axis, `atan2(|d x z|, d . z)`. For `alpha` within the angular
/// tolerance of 0 or pi (`<`) the surface is a [`Cylinder`] of the start's
/// radius: its frame has the axis as `z`, never flipped, and the start's foot
/// as origin; `u` is the angle and `v` runs from 0 to `(d . z) L`, below 0 for a
/// line against the axis. For `alpha` within the angular tolerance of a right
/// angle (`<`) it is a [`Plane`] in the profile's frame with the start's foot as
/// origin, `x` along the farther end, and a domain that holds the swept sector
/// widened by the linear tolerance on each side; the map is polar. The
/// `deviation` is then the sideways error of taking the line as exactly parallel
/// or perpendicular: `L |d x z|`, or `L |d . z|`.
///
/// A line whose ends are out of the profile's plane by different amounts is skew to
/// the axis. What it goes sideways widens nothing: unless it is within the tolerance
/// by its direction, `alpha` is then its angle in that plane, with an end that would
/// be a cone's apex (below) taken as on the axis. The same goes for any line with an
/// end that is moved to the axis so. If that angle is within the tolerance of 0 the
/// surface is a cylinder of the start's distance from the axis in the plane, or of
/// the end's if the start is the one on the axis, with `u = 0` in the profile's
/// plane. Its `deviation` is how far the farther-off end is from it, which with an
/// end moved to the axis is the linear tolerance or more.
///
/// Any other line is a [`Cone`]
/// through its two ends. Its frame has the start's foot as origin, `x` towards the
/// farther end and, as `z`, the axis or the axis reversed, whichever way the line
/// gets farther from the axis.
/// `u` is the angle, or its negative when `z` is reversed, over `[0, angle]` or
/// `[-angle, 0]`, and `v` runs from 0 at the start along that `z`.
///
/// A side is collapsed when its end of a cone is less than the linear tolerance
/// from the axis (`<`), or is not on the profile's side of the axis in the
/// profile's plane: that end is the apex, and the cone goes to the axis there
/// exactly. A cone's `deviation` is the larger of the apex end's distance from the
/// axis and an end's distance out of the profile's plane, each 0 where it is only
/// rounding of the coordinates. A cylinder and a plane have no collapsed sides; the
/// centre of a disc is an inside point.
///
/// # Errors
///
/// As [`revolve_spline`] for a profile of the line's two ends (the crossing is tested
/// at the ends, which is exact for a line); then, for a cylinder or a plane, whatever
/// building it refuses, such as a radius under the linear tolerance; for a cone,
/// `Nurbs(KnotOutOfRange)` for a domain end further from zero than `nurbs::MAX_KNOT`,
/// then what [`Cone::new`] refuses: `Geometry(ExtentBelowTolerance)` for a line whose
/// part in the profile's plane is under the linear tolerance long, also if the line
/// itself is longer by going sideways, and for a line from the axis to a radius of
/// the linear tolerance; and `Geometry(ConeIsPlane)` for a line that an end moved to
/// the axis turns to within the angular tolerance of a right angle, which takes a
/// coarse one. A cone's angle comes from the line's direction and its ends carry the
/// rounding of their coordinates, so a line of a very small angle that ends on the
/// axis far from the origin can be refused with `Geometry(PastApex)`.
pub fn revolve_line(
    line: &Line,
    axis_origin: Point3,
    axis_direction: Vector3,
    angle: f64,
    tolerance: Tolerance,
) -> Result<Revolution, ConstructError> {
    let axis = check_axis(axis_origin, axis_direction)?;
    let turn = check_angle(angle)?;
    let ends = [
        line.evaluate(line.domain().start())?,
        line.evaluate(line.domain().end())?,
    ];
    let profile = Profile::new(&ends, &axis, tolerance)?;
    profile.check_crossing(tolerance)?;
    profile.check_extent(angle, tolerance)?;
    let d = line.direction();
    let length = line.domain().length();
    let start = profile.radials[0];
    let sideways = d.cross(axis.z).length();
    let alpha = sideways.atan2(d.dot(axis.z));
    // What is only rounding of the coordinates is nothing.
    let size = ends.iter().map(|&p| (p - ORIGIN).length());
    let noise = 16.0 * f64::EPSILON * (size.fold(0.0, f64::max) + (axis_origin - ORIGIN).length());
    // A line whose ends are out of the profile's plane by different amounts is
    // skew to the axis. What it goes sideways widens nothing, so the angle that
    // counts is the one in the plane.
    let across = axis.z.cross(profile.x);
    let skew = d.dot(across).abs() * length > noise;
    let at_apex = apexes(&profile, tolerance);
    // An apex moved to the axis changes the line's angle as well.
    let moved = (0..2).any(|k| at_apex[k] && profile.radials[k].radius > noise);
    let [first, last] = signed_radii(&profile, tolerance);
    let widening = (last - first).abs();
    let in_plane = widening.atan2((d.dot(axis.z) * length).abs());
    if tolerance.is_parallel(alpha) {
        // A start on the axis has no radial direction; the cylinder is then
        // refused for its radius, as for any other that thin.
        let towards = if start.radius > 0.0 {
            start.arm
        } else {
            profile.x
        };
        let frame = Frame::new(start.foot, axis.z, towards, tolerance)?;
        cylinder(
            line,
            frame,
            start.radius,
            turn,
            length * sideways,
            tolerance,
        )
    } else if (alpha - FRAC_PI_2).abs() < tolerance.angular() {
        plane(line, &profile, &axis, turn, tolerance)
    } else if (skew || moved) && tolerance.is_parallel(in_plane) {
        let radius = if at_apex[0] { last } else { first };
        let off = |k: usize| {
            let arm = profile.radials[k].arm;
            (profile.rho[k] - radius).hypot(arm.dot(across))
        };
        let frame = Frame::new(start.foot, axis.z, profile.x, tolerance)?;
        cylinder(line, frame, radius, turn, off(0).max(off(1)), tolerance)
    } else {
        let half_angle = if skew || moved {
            in_plane
        } else if alpha <= FRAC_PI_2 {
            alpha
        } else if PI - alpha < FRAC_PI_4 {
            // `PI - alpha` loses a small angle to rounding. The angle tolerance
            // was judged from `alpha`, so it is not undercut.
            sideways.atan2(-d.dot(axis.z)).max(tolerance.angular())
        } else {
            PI - alpha
        };
        cone(line, half_angle, noise, &profile, &axis, turn, tolerance)
    }
}

/// The least signed distance from the axis of the points of the arc, on the
/// arc's own side: the side of its point farthest from the axis, `x` or `-x`
/// (the first on a tie). The control points cannot give the side: an arc's
/// corner reaches further than the arc and can lie past the axis when the arc
/// does not. The candidates are the ends and, where they are inside the arc,
/// the points whose radial direction is `-x` and `x`. Exact where the control
/// points' bound is not.
fn least_signed_radius(circle: &Circle, axis: &Axis, x: Vector3) -> Result<f64, ConstructError> {
    let rho_at = |angle: f64| -> Result<f64, ConstructError> {
        Ok(Radial::new(circle.evaluate(angle)?, axis)?.arm.dot(x))
    };
    let domain = circle.domain();
    let ends = [rho_at(domain.start())?, rho_at(domain.end())?];
    let mut least = ends[0].min(ends[1]);
    let mut most = ends[0].max(ends[1]);
    // The signed radius is `c + R m cos(angle - delta)`, least at `delta + pi`
    // and most at `delta`.
    let frame = circle.frame();
    let delta = frame.y_axis().dot(x).atan2(frame.x_axis().dot(x));
    for base in [delta + PI, delta] {
        let angle = base + ((domain.start() - base) / TAU).ceil() * TAU;
        if angle > domain.start() && angle < domain.end() {
            let rho = rho_at(angle)?;
            least = least.min(rho);
            most = most.max(rho);
        }
    }
    Ok(if most >= -least { least } else { -most })
}

/// Turns `circle` by `angle` radians about the line through `axis_origin` along
/// `axis_direction`, whose own length is ignored, and gives the spline surface it
/// sweeps: the torus, or the sphere for a half circle about a centre on the axis.
///
/// The surface is [`revolve_spline`]'s for the circle's spline
/// ([`NurbsCurve::from_circle`]), so `v` is that spline's parameter, not the
/// circle's angle: `nurbs::AngleMap::from_circle(circle)` gives one from the
/// other. There is no `Sphere` or `Torus` shape yet.
///
/// # Errors
///
/// As [`revolve_spline`], after the angle and with `Nurbs(Overflow)` first for a
/// circle too large to be a spline. The test for the far side of the axis is
/// exact on the arc, not on the control points, whose corners reach further: the
/// least signed distance of the arc, at its ends and where its radial direction
/// is along or against the axis's radial, must be above minus the linear
/// tolerance (`<=` crosses). The side it is signed to is that of the arc's point
/// farthest from the axis, never a control point's.
pub fn revolve_circle(
    circle: &Circle,
    axis_origin: Point3,
    axis_direction: Vector3,
    angle: f64,
    tolerance: Tolerance,
) -> Result<Revolution, ConstructError> {
    let axis = check_axis(axis_origin, axis_direction)?;
    let turn = check_angle(angle)?;
    let curve = NurbsCurve::from_circle(circle)?;
    let profile = Profile::new(curve.control_points(), &axis, tolerance)?;
    check_least(least_signed_radius(circle, &axis, profile.x)?, tolerance)?;
    profile.check_extent(angle, tolerance)?;
    spline_core(
        &curve,
        Some(AngleMap::from_circle(circle)),
        &profile,
        &axis,
        turn,
        tolerance,
    )
}
