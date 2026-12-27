//! The `(u, v)` of the points of a curve on a plane, a cylinder, a cone, a sphere or a
//! torus, for a fit that is given no map.
//!
//! They are the point's coordinates in the surface's own frame. Two things need care:
//!
//! - On a cylinder `u` is an angle, and a point gives that only up to whole turns. Samples
//!   do not say which way round a curve goes from one to the next. So it is cut into parts
//!   that each span less than half a turn about the axis, all of the part and not only its
//!   samples, and the angle is followed from one part to the next. It is then known at any
//!   parameter, in any order. The same goes for `u` on a cone, a sphere and a torus, and
//!   for `v` on a torus, which is an angle about the circle in the middle of the tube.
//! - A pole of a sphere and the apex of a cone have no `u`. A curve that ends there takes
//!   the angle of its tangent.
//! - A point rounds by its distance from the world origin, and the surface's domain is
//!   exact. So a coordinate that is beside an end of the domain by no more than that is
//!   taken to be the end.

use crate::FitError;
use crate::pcurve_bound::{CurveBounds, ROUNDING, SurfaceBounds, between};
use geometry::{
    Circle, Cone, Curve, Cylinder, Ellipse, Frame, GeometryError, Line, ParameterRange, Plane,
    Point2, Point3, Sphere, Surface, Torus,
};
use nurbs::NurbsCurve;
use std::f64::consts::{PI, TAU};

/// One of the surface's two parameters.
struct Coordinate {
    domain: ParameterRange,
    /// The size of the terms that a point is added up from, as a length of this parameter.
    size: f64,
}

impl Coordinate {
    /// How far rounding can move a value that is meant to be `end`. For the point it is
    /// what the bound on the error of a p-curve allows. An angle also rounds by its own
    /// size, where it has whole turns in it.
    fn rounding(&self, end: f64) -> f64 {
        ROUNDING * (self.size + end.abs())
    }

    /// `value`, or the nearer end of the domain if it is off that by rounding only (`<=`),
    /// to either side.
    fn held(&self, value: f64) -> f64 {
        let (start, end) = (self.domain.start(), self.domain.end());
        let nearer = if value - start < end - value {
            start
        } else {
            end
        };
        if (value - nearer).abs() <= self.rounding(nearer) {
            nearer
        } else {
            value
        }
    }
}

/// A part of the curve that spans less than half a turn about the axis, so that all of it
/// is less than half a turn from its middle. On a torus the same about the tube.
struct Part {
    /// The parameter where it ends. It starts where the one before it ends.
    to: f64,
    /// The angle of its middle, with the whole turns that are in `u` there.
    angle: f64,
    /// The same for `v` on a torus, and 0 on other surfaces.
    tube: f64,
}

/// What a surface is to the map.
#[derive(Clone, Copy)]
enum Shape {
    Plane,
    Cylinder,
    Cone,
    Sphere,
    /// With its major radius.
    Torus(f64),
}

impl Shape {
    /// Whether the surface closes to a point on its axis, where a curve may end.
    fn closes(self) -> bool {
        matches!(self, Self::Cone | Self::Sphere)
    }
}

/// A point of the curve in the surface's frame, and its angles.
struct At {
    point: Point3,
    /// Where the point is from the axis. At a pole or an apex, where the curve goes.
    across: [f64; 2],
    angle: f64,
    /// The angle about the tube of a torus.
    tube: f64,
}

/// The map from the parameter of `curve` to `(u, v)` on an analytic surface.
pub(crate) struct OwnMap<'a> {
    curve: &'a dyn Curve,
    frame: Frame,
    shape: Shape,
    /// How far rounding can move a point.
    rounding: f64,
    u: Coordinate,
    v: Coordinate,
    /// Empty on a plane, which has no angle.
    parts: Vec<Part>,
}

impl<'a> OwnMap<'a> {
    /// `c` and `s` are the bounds of `curve` and of `surface`.
    ///
    /// Fails with [`FitError::NoParameterMap`] for a spline surface, or one of a type from
    /// outside the kernel, and as [`cut_into_parts`](Self::cut_into_parts) does.
    pub(crate) fn new(
        curve: &'a dyn Curve,
        surface: &dyn Surface,
        c: &CurveBounds,
        s: &SurfaceBounds,
    ) -> Result<Self, FitError> {
        let any = surface.as_any();
        let found = if let Some(plane) = any.downcast_ref::<Plane>() {
            Some((Shape::Plane, plane.frame()))
        } else if let Some(cylinder) = any.downcast_ref::<Cylinder>() {
            Some((Shape::Cylinder, cylinder.frame()))
        } else if let Some(cone) = any.downcast_ref::<Cone>() {
            Some((Shape::Cone, cone.frame()))
        } else if let Some(sphere) = any.downcast_ref::<Sphere>() {
            Some((Shape::Sphere, sphere.frame()))
        } else {
            let torus = any.downcast_ref::<Torus>();
            torus.map(|torus| (Shape::Torus(torus.major_radius()), torus.frame()))
        };
        let (shape, frame) = found.ok_or(FitError::NoParameterMap)?;
        let size = c[0] + s[0][0];
        let coordinate = |domain, rate| Coordinate {
            domain,
            size: size / rate,
        };
        // On a cone `v` is the height, though a step of it covers more on the surface.
        let v_rate = match shape {
            Shape::Cone => 1.0,
            _ => s[0][1],
        };
        let mut map = Self {
            curve,
            frame: *frame,
            shape,
            rounding: ROUNDING * size,
            u: coordinate(surface.u_domain(), s[1][0]),
            v: coordinate(surface.v_domain(), v_rate),
            parts: Vec::new(),
        };
        if !matches!(shape, Shape::Plane) {
            map.parts = map.cut_into_parts()?;
        }
        Ok(map)
    }

    /// The `(u, v)` of the curve's point at `t`. Fails if the curve has none.
    pub(crate) fn at(&self, t: f64) -> Result<Point2, FitError> {
        let part = self.parts.partition_point(|part| part.to < t);
        let (u, v) = match self.parts.get(part) {
            None => {
                let [x, y, _] = self.local(self.curve.evaluate(t)?);
                (x, y)
            }
            Some(part) => {
                let at = self.angles(t)?;
                let [x, y, z] = self.local(at.point);
                let v = match self.shape {
                    Shape::Sphere => z.atan2(x.hypot(y)),
                    Shape::Torus(_) => on_turn_of(part.tube, at.tube),
                    _ => z,
                };
                (on_turn_of(part.angle, at.angle), v)
            }
        };
        Ok(Point2::new(self.u.held(u), self.v.held(v)))
    }

    /// The angles of the curve's point at `t`.
    ///
    /// Fails with [`GeometryError::AmbiguousNearest`] if the point is on the axis, up to
    /// rounding, unless it is a pole or apex at an end of a curve that has a tangent there
    /// to give the angle; or if it is in the middle of the tube of a torus.
    fn angles(&self, t: f64) -> Result<At, FitError> {
        let point = self.curve.evaluate(t)?;
        let ambiguous = || FitError::Geometry(GeometryError::AmbiguousNearest { point });
        let [x, y, z] = self.local(point);
        let mut across = [x, y];
        if x.hypot(y) <= self.rounding {
            let domain = self.curve.domain();
            let away = if t == domain.start() {
                1.0
            } else if t == domain.end() {
                -1.0
            } else {
                return Err(ambiguous());
            };
            if !self.shape.closes() {
                return Err(ambiguous());
            }
            let along = self.curve.derivatives(t, 1)?.get(1).ok_or_else(ambiguous)?;
            let [x, y] = [self.frame.x_axis(), self.frame.y_axis()];
            across = [along.dot(x) * away, along.dot(y) * away];
            if across == [0.0; 2] {
                return Err(ambiguous());
            }
        }
        let tube = match self.shape {
            Shape::Torus(major) => {
                let out = x.hypot(y) - major;
                if out.hypot(z) <= self.rounding {
                    return Err(ambiguous());
                }
                z.atan2(out)
            }
            _ => 0.0,
        };
        Ok(At {
            point,
            across,
            angle: across[1].atan2(across[0]),
            tube,
        })
    }

    /// Whether `point` is less than a quarter of a turn from `middle` (`<`), about the axis
    /// and about the tube of a torus. If so for each corner of a [hull], it is so for all
    /// of the hull: each test is of a function that is nowhere less in a hull than at all
    /// of its corners.
    fn beside(&self, middle: &At, point: Point3) -> bool {
        let [x, y] = middle.across;
        let [px, py, pz] = self.local(point);
        // A pole or apex may be a corner of the hull. The curve inside the part is a
        // mean of all the corners, so it is off the axis if the others are.
        let closes = self.shape.closes() && px.hypot(py) <= self.rounding;
        let about_axis = closes || px * x + py * y > 0.0;
        let about_tube = match self.shape {
            Shape::Torus(major) => {
                let (up, out) = middle.tube.sin_cos();
                // The distance from the axis is between these two, of which the first is
                // linear and the second convex.
                let from_axis = if out >= 0.0 {
                    (px * x + py * y) / x.hypot(y)
                } else {
                    px.hypot(py)
                };
                out * (from_axis - major) + up * pz > 0.0
            }
            _ => true,
        };
        about_axis && about_tube
    }

    /// The parts of the curve on a surface with an angle, in order.
    ///
    /// A part is one if the points whose [hull] it is in are all less than a quarter of a
    /// turn from its middle (`<`). Otherwise it is cut in two there.
    ///
    /// The turns are the lowest that have nothing of the path before the start of the
    /// domain, as seen at the ends and middles of the parts and at the
    /// [points inside each span](inside_spans) of a spline. If the path fits in the domain
    /// at all, it does there, up to a few times rounding where the weights are alike.
    ///
    /// Fails as [`angles`](Self::angles) does at the ends and middles of the parts, or with
    /// [`GeometryError::AmbiguousNearest`] if the curve is so fast that a part cannot be
    /// cut, since its ends are two `f64`s next to each other.
    fn cut_into_parts(&self) -> Result<Vec<Part>, FitError> {
        let mut from = self.curve.domain().start();
        // Where the parts end that are still to be looked at, the next one last.
        let mut ends = vec![self.curve.domain().end()];

        let first = self.angles(from)?;
        let (mut angle, mut tube) = (first.angle, first.tube);
        let mut lowest = [angle, tube];
        let mut parts = Vec::new();
        while let Some(&to) = ends.last() {
            let middle = between(from, to);
            let at = self.angles(middle.unwrap_or(from))?;
            let hull = hull(self.curve, from, to, at.point)?;
            if hull.is_some_and(|hull| hull.iter().all(|&p| self.beside(&at, p))) {
                let end = self.angles(to)?;
                let middle_angles = [on_turn_of(angle, at.angle), on_turn_of(tube, at.tube)];
                angle = on_turn_of(middle_angles[0], end.angle);
                tube = on_turn_of(middle_angles[1], end.tube);
                lowest[0] = lowest[0].min(middle_angles[0]).min(angle);
                lowest[1] = lowest[1].min(middle_angles[1]).min(tube);
                parts.push(Part {
                    to,
                    angle: middle_angles[0],
                    tube: middle_angles[1],
                });
                from = to;
                ends.pop();
            } else if let Some(middle) = middle {
                ends.push(middle);
            } else {
                return Err(GeometryError::AmbiguousNearest { point: at.point }.into());
            }
        }

        if let Some(spline) = self.curve.as_any().downcast_ref::<NurbsCurve>() {
            for t in inside_spans(spline) {
                let at = self.angles(t)?;
                let part = &parts[parts.partition_point(|part| part.to < t)];
                lowest[0] = lowest[0].min(on_turn_of(part.angle, at.angle));
                lowest[1] = lowest[1].min(on_turn_of(part.tube, at.tube));
            }
        }

        let turns = |coordinate: &Coordinate, lowest: f64| {
            let start = coordinate.domain.start();
            ((start - coordinate.rounding(start) - lowest) / TAU).ceil() * TAU
        };
        let about_axis = turns(&self.u, lowest[0]);
        let about_tube = match self.shape {
            Shape::Torus(_) => turns(&self.v, lowest[1]),
            _ => 0.0,
        };
        for part in &mut parts {
            part.angle += about_axis;
            part.tube += about_tube;
        }
        Ok(parts)
    }

    /// The coordinates of `point` along the axes of the frame.
    fn local(&self, point: Point3) -> [f64; 3] {
        let offset = point - self.frame.origin();
        [
            offset.dot(self.frame.x_axis()),
            offset.dot(self.frame.y_axis()),
            offset.dot(self.frame.z_axis()),
        ]
    }
}

/// `angle` with the whole turns added that bring it nearest to `near`.
fn on_turn_of(near: f64, angle: f64) -> f64 {
    angle + ((near - angle) / TAU).round() * TAU
}

/// `degree + 1` parameters inside each span of `spline`, at the Chebyshev points. The path
/// can leave a meridian and come back between the ends and middles of the parts. On a span it
/// is beside the meridian by a polynomial of that degree over the weight, which is zero if
/// it is zero at all of these, and between them is not much larger than at them.
fn inside_spans(spline: &NurbsCurve) -> impl Iterator<Item = f64> {
    let degree = spline.degree();
    let knots = spline.knots().as_slice();
    let spans = knots[degree..knots.len() - degree].windows(2);
    let count = degree + 1;
    spans
        .filter(|ends| ends[0] < ends[1])
        .flat_map(move |ends| {
            let (from, to) = (ends[0], ends[1]);
            (0..count).map(move |i| {
                let angle = PI * (2 * i + 1) as f64 / (2 * count) as f64;
                (from + (to - from) * (1.0 - angle.cos()) / 2.0).min(to)
            })
        })
}

/// Points whose convex hull has all of `curve` between `from` and `to` in it, given its point
/// in the `middle`: the ends of a line, the control points of a spline, and for an arc the
/// ends and the point where the tangents there meet. An arc of half a turn or more has none.
fn hull(
    curve: &dyn Curve,
    from: f64,
    to: f64,
    middle: Point3,
) -> Result<Option<Vec<Point3>>, FitError> {
    let any = curve.as_any();
    if let Some(spline) = any.downcast_ref::<NurbsCurve>() {
        let part = spline.restrict(ParameterRange::new(from, to)?)?;
        return Ok(Some(part.control_points().to_vec()));
    }
    let ends = vec![curve.evaluate(from)?, curve.evaluate(to)?];
    if any.is::<Line>() {
        return Ok(Some(ends));
    }
    let circle = any.downcast_ref::<Circle>().map(Circle::frame);
    let frame = circle.or(any.downcast_ref::<Ellipse>().map(Ellipse::frame));
    let centre = frame.ok_or(FitError::UnsupportedCurve)?.origin();
    let share = ((to - from) / 2.0).cos();
    if share <= 0.0 {
        return Ok(None);
    }
    let corner = centre + (middle - centre) * (1.0 / share);
    Ok(Some([ends, vec![corner]].concat()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pcurve_bound::{curve_bounds, surface_bounds};
    use geometry::{
        Cylinder, Ellipse, Frame, GeometryError, Line, ParameterRange, Point3, Torus, Vector3,
    };
    use numeric::Tolerance;
    use nurbs::{KnotVector, NurbsCurve};
    use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2};

    fn range(start: f64, end: f64) -> ParameterRange {
        ParameterRange::new(start, end).unwrap()
    }

    /// The map of `curve` on the cylinder of radius 1 about the z axis, over a whole turn.
    fn map_of(curve: &dyn Curve) -> Result<OwnMap<'_>, FitError> {
        let tolerance = Tolerance::default();
        let up = Vector3::new(0.0, 0.0, 1.0);
        let x = Vector3::new(1.0, 0.0, 0.0);
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), up, x, tolerance).unwrap();
        let turn = ParameterRange::FULL_TURN;
        let surface = Cylinder::new(frame, 1.0, turn, range(-1.0, 1.0), tolerance).unwrap();
        let (c, s) = (curve_bounds(curve)?, surface_bounds(&surface)?);
        OwnMap::new(curve, &surface, &c, &s)
    }

    /// The spline over `[0, 1]` of one piece with the control points `points` at height 0.
    fn piece(points: &[[f64; 2]], weights: &[f64]) -> NurbsCurve {
        let degree = points.len() - 1;
        let knots = [vec![0.0; degree + 1], vec![1.0; degree + 1]].concat();
        let points = points.iter().map(|&[x, y]| Point3::new(x, y, 0.0));
        let knots = KnotVector::new(degree, knots).unwrap();
        NurbsCurve::new(knots, points.collect(), weights.to_vec()).unwrap()
    }

    /// The middle of the parabola is on the x axis, and its ends are straight above and
    /// below the axis of the cylinder, or a little beside that. A part spans less than half
    /// a turn (`<`), so with the ends exactly half a turn apart it is cut in two.
    #[test]
    fn a_part_that_spans_half_a_turn_or_more_is_cut() {
        let little = 2.0_f64.powi(-40);
        for (beside, count) in [(little, 1), (0.0, 2), (-little, 2)] {
            for side in [1.0, -1.0] {
                let points = [[beside, -1.0], [2.0, 0.0], [beside, 1.0]];
                let curve = piece(&points.map(|[x, y]| [side * x, y]), &[1.0; 3]);
                let map = map_of(&curve).unwrap();
                assert_eq!(map.parts.len(), count, "{beside} on the side {side}");
            }
        }
    }

    /// Half a turn is about 3.14.
    #[test]
    fn an_arc_of_half_a_turn_or_more_is_cut() {
        let tolerance = Tolerance::default();
        let up = Vector3::new(0.0, 0.0, 1.0);
        let x = Vector3::new(1.0, 0.0, 0.0);
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), up, x, tolerance).unwrap();
        for (length, count) in [(3.1, 1), (3.2, 2), (6.2, 2)] {
            let arc = Ellipse::new(frame, 1.0, 1.0, range(0.5, 0.5 + length), tolerance).unwrap();
            assert_eq!(map_of(&arc).unwrap().parts.len(), count, "{length}");
        }
    }

    /// An ellipse of radii 10 and 1, with the axis of the cylinder inside it, close to a tip.
    /// The two ends of these arcs are on the same side of the axis as the middle, but the arc
    /// goes round the axis between the middle and an end. The first two are whole turns, and
    /// the others are a little under half a turn, 2.8 of 3.14.
    #[test]
    fn an_arc_that_goes_round_the_axis_and_comes_back_is_cut() {
        let tolerance = Tolerance::default();
        let up = Vector3::new(0.0, 0.0, 1.0);
        let x = Vector3::new(1.0, 0.0, 0.0);
        let frame = Frame::new(Point3::new(-9.7, 0.0, 0.0), up, x, tolerance).unwrap();
        for (start, end) in [
            (-PI / 2.0, 1.5 * PI),
            (-1.5 * PI, PI / 2.0),
            (-0.7, 2.1),
            (-2.1, 0.7),
        ] {
            let arc = Ellipse::new(frame, 10.0, 1.0, range(start, end), tolerance).unwrap();
            let map = map_of(&arc).unwrap();
            let steps = 2000;
            let at = |i| start + (end - start) * f64::from(i) / f64::from(steps);
            for i in 0..steps {
                let step = map.at(at(i + 1)).unwrap().u - map.at(at(i)).unwrap().u;
                assert!(step > 0.0 && step < 0.1, "{step} at {}", at(i));
            }
        }
    }

    /// The quartic is on the seam at both ends and in the middle, and dips below it by
    /// `depth` in between. A dip by rounding only leaves the path at the start of the
    /// domain, and a deeper one puts it at the end.
    #[test]
    fn a_dip_below_the_seam_counts_if_it_is_more_than_rounding() {
        let dipped = |depth: f64| {
            let y = [0.0, -4.0, 16.0 / 3.0, -4.0, 0.0].map(|y| [1.0, y * depth]);
            piece(&y, &[1.0; 5])
        };
        let rounding = map_of(&dipped(0.0)).unwrap().u.rounding(0.0);
        for (share, u) in [(0.9, 0.0), (1.2, TAU)] {
            let curve = dipped(share * rounding);
            let map = map_of(&curve).unwrap();
            assert_eq!(map.parts.len(), 1);
            assert_eq!(map.at(0.0).unwrap().u, u, "{share}");
        }
    }

    /// Only the middle of the arc is off the seam, which it goes below.
    #[test]
    fn an_arc_that_leaves_the_seam_and_comes_back_is_on_the_side_that_it_goes_to() {
        let tolerance = Tolerance::default();
        let up = Vector3::new(0.0, 0.0, 1.0);
        let x = Vector3::new(1.0, 0.0, 0.0);
        let frame = Frame::new(Point3::new(1.0, 0.0, 0.0), up, x, tolerance).unwrap();
        let arc = Ellipse::new(frame, 0.5, 0.1, range(PI, TAU), tolerance).unwrap();
        let map = map_of(&arc).unwrap();
        assert_eq!(map.parts.len(), 1);
        let end = map.at(PI).unwrap().u;
        assert!((end - TAU).abs() < 1e-15, "{end}");
    }

    /// The angle is 0 in the middle of both, and just under a whole turn at an end. On the
    /// turn below, that end is outside the domain. The first only touches the seam in its
    /// middle, and the second is on it up to there.
    #[test]
    fn a_path_that_goes_back_from_the_seam_is_at_the_end_of_the_domain() {
        let touches = piece(&[[1.0, -0.1], [1.0, 0.1], [1.0, -0.1]], &[1.0; 3]);
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap();
        let points = [0.0, 0.0, 0.0, -0.1].map(|y| Point3::new(1.0, y, 0.0));
        let leaves = NurbsCurve::new(knots, points.to_vec(), vec![1.0; 4]).unwrap();
        for curve in [touches, leaves] {
            let map = map_of(&curve).unwrap();
            assert_eq!(map.parts.len(), 1);
            assert_eq!(map.at(0.5).unwrap().u, TAU);
            let end = map.at(1.0).unwrap().u;
            assert!((end - (TAU - 0.1_f64.atan())).abs() < 1e-15, "{end}");
        }
    }

    /// There is no `f64` between the two ends to say which way round it goes. The start takes
    /// the place of the middle, so a quarter of a turn is too much (`<`).
    #[test]
    fn a_curve_too_fast_for_neighbouring_parameters_has_no_angle() {
        let knots = [[1.0; 3], [1.0_f64.next_up(); 3]].concat();
        let knots = KnotVector::new(2, knots).unwrap();
        for (x, known) in [(0.1, true), (0.0, false), (-0.1, false)] {
            let points = [[1.0, 0.0], [1.0, 1.0], [x, 1.0]];
            let points = points.map(|[x, y]| Point3::new(x, y, 0.0)).to_vec();
            let curve = NurbsCurve::new(knots.clone(), points, vec![1.0; 3]).unwrap();
            let map = map_of(&curve);
            if known {
                let end = map.unwrap().at(1.0_f64.next_up()).unwrap();
                assert!((end.u - x.recip().atan()).abs() < 1e-15, "{end:?}");
            } else {
                let point = Point3::new(1.0, 0.0, 0.0);
                let error = GeometryError::AmbiguousNearest { point };
                assert_eq!(map.err(), Some(FitError::Geometry(error)));
            }
        }
    }

    /// The points of the line are added up from up to 9, and those of the cylinder from 8.
    /// A radian of it is 8 long.
    #[test]
    fn an_angle_rounds_by_less_on_a_larger_cylinder() {
        let tolerance = Tolerance::default();
        let up = Vector3::new(0.0, 0.0, 1.0);
        let x = Vector3::new(1.0, 0.0, 0.0);
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), up, x, tolerance).unwrap();
        let turn = ParameterRange::FULL_TURN;
        let surface = Cylinder::new(frame, 8.0, turn, range(0.0, 1.0), tolerance).unwrap();
        let line = Line::new(Point3::new(8.0, 0.0, 0.0), up, range(0.0, 1.0), tolerance).unwrap();
        let bounds = (
            curve_bounds(&line).unwrap(),
            surface_bounds(&surface).unwrap(),
        );
        let map = OwnMap::new(&line, &surface, &bounds.0, &bounds.1).unwrap();
        assert_eq!([map.u.size, map.v.size], [17.0 / 8.0, 17.0]);
    }

    /// On a cone `v` is the height, so its rounding is that of the point, however steep the
    /// side is.
    #[test]
    fn a_height_on_a_cone_rounds_as_the_point_does() {
        let tolerance = Tolerance::default();
        let up = Vector3::new(0.0, 0.0, 1.0);
        let x = Vector3::new(1.0, 0.0, 0.0);
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), up, x, tolerance).unwrap();
        let turn = ParameterRange::FULL_TURN;
        let surface = Cone::new(frame, 2.0, 1.5, turn, range(0.0, 1.0), tolerance).unwrap();
        let line = Line::new(Point3::new(2.0, 0.0, 0.0), up, range(0.0, 1.0), tolerance).unwrap();
        let (c, s) = (
            curve_bounds(&line).unwrap(),
            surface_bounds(&surface).unwrap(),
        );
        let map = OwnMap::new(&line, &surface, &c, &s).unwrap();
        assert_eq!(map.v.size, c[0] + s[0][0]);
    }

    /// Three turns in the 12 quarters of a circle's spline. The angle goes on, and is the
    /// same whatever it was asked for before.
    #[test]
    fn the_angle_goes_on_over_several_turns_in_any_order() {
        let corners = [
            [1.0, 0.0],
            [1.0, 1.0],
            [0.0, 1.0],
            [-1.0, 1.0],
            [-1.0, 0.0],
            [-1.0, -1.0],
            [0.0, -1.0],
            [1.0, -1.0],
        ];
        for sign in [1.0, -1.0] {
            let points = (0..25).map(|i| corners[i % 8]);
            let points = points.map(|[x, y]| Point3::new(x, sign * y, 0.0)).collect();
            let weights = (0..25).map(|i| if i % 2 == 0 { 1.0 } else { FRAC_1_SQRT_2 });
            let inner = (1..12).flat_map(|i| [f64::from(i); 2]);
            let knots: Vec<f64> = [0.0; 3].into_iter().chain(inner).chain([12.0; 3]).collect();
            let knots = KnotVector::new(2, knots).unwrap();
            let curve = NurbsCurve::new(knots, points, weights.collect()).unwrap();
            let map = map_of(&curve).unwrap();
            let start = map.at(0.0).unwrap().u;
            // Every tenth, out of order.
            for i in (0..=120).map(|i| i * 7 % 121) {
                let t = f64::from(i) / 10.0;
                // The quarter is the square of the complex line from 1 to exp(i pi / 4).
                let (quarter, x) = (t.floor(), t.fract());
                let half = (x * FRAC_1_SQRT_2).atan2(1.0 - x + x * FRAC_1_SQRT_2);
                let angle = sign * (quarter * PI / 2.0 + 2.0 * half);
                let u = map.at(t).unwrap().u;
                assert!((u - start - angle).abs() < 1e-13, "{u} at {t}");
            }
        }
    }

    /// The line up the cylinder at `x`. `32 eps` of the terms that it and the surface are
    /// added up from, `x + 1` and 1, is a few digits over `2^-46`. That close to the axis
    /// a point has no angle (`<=`).
    #[test]
    fn a_curve_that_meets_the_axis_has_no_angle() {
        let most = 2.0_f64.powi(-46) + 2.0_f64.powi(-93);
        let tolerance = Tolerance::default();
        for (x, known) in [
            (0.0, false),
            (most.next_down(), false),
            (most, false),
            (most.next_up(), true),
        ] {
            let point = Point3::new(x, 0.0, 0.0);
            let up = Vector3::new(0.0, 0.0, 1.0);
            let line = Line::new(point, up, range(0.0, 1.0), tolerance).unwrap();
            let map = map_of(&line);
            if known {
                assert_eq!(map.unwrap().at(0.5).unwrap(), Point2::new(0.0, 0.5));
            } else {
                let error = GeometryError::AmbiguousNearest { point };
                assert_eq!(map.err(), Some(FitError::Geometry(error)));
            }
        }
    }

    /// The end of the domain at 4 is off by up to `32 eps` of 12 and 4, which is `2^-43`,
    /// and that at -2 by `32 eps` of 12 and 2. A value that close, on either side, is taken
    /// to be the end (`<=`).
    #[test]
    fn a_value_beside_an_end_by_rounding_only_is_the_end() {
        let coordinate = Coordinate {
            domain: range(-2.0, 4.0),
            size: 12.0,
        };
        for (end, most) in [(4.0, 2.0_f64.powi(-43)), (-2.0, 14.0 * 2.0_f64.powi(-47))] {
            for side in [1.0, -1.0] {
                let at: f64 = end + side * most;
                let further = if side > 0.0 {
                    at.next_up()
                } else {
                    at.next_down()
                };
                let closer = if side > 0.0 {
                    at.next_down()
                } else {
                    at.next_up()
                };
                assert_eq!(coordinate.held(closer), end);
                assert_eq!(coordinate.held(at), end);
                assert_eq!(coordinate.held(further), further);
            }
        }
    }

    /// Both ends are within reach of rounding, so it is the nearer one.
    #[test]
    fn a_value_beside_both_ends_is_the_nearer() {
        let (start, end) = (1.0, 1.0 + 8.0 * f64::EPSILON);
        let coordinate = Coordinate {
            domain: range(start, end),
            size: 1.0,
        };
        for (steps, nearer) in [(-1.0, start), (3.0, start), (5.0, end), (9.0, end)] {
            assert_eq!(coordinate.held(1.0 + steps * f64::EPSILON), nearer);
        }
    }

    #[test]
    fn a_whole_turn_starts_on_the_seam() {
        let tolerance = Tolerance::default();
        let up = Vector3::new(0.0, 0.0, 1.0);
        let x = Vector3::new(1.0, 0.0, 0.0);
        let origin = Point3::new(0.0, 0.0, 0.0);
        for (up, ends) in [(up, [0.0, TAU]), (up * -1.0, [TAU, 0.0])] {
            let frame = Frame::new(origin, up, x, tolerance).unwrap();
            let turn = ParameterRange::FULL_TURN;
            let ellipse = Ellipse::new(frame, 1.0, 1.0, turn, tolerance).unwrap();
            let map = map_of(&ellipse).unwrap();
            assert_eq!([0.0, TAU].map(|t| map.at(t).unwrap().u), ends);
        }
    }

    /// The map of `curve` on the torus of radii 5 and 2 about the z axis, over a
    /// whole turn both ways.
    fn torus_map_of(curve: &dyn Curve) -> OwnMap<'_> {
        let tolerance = Tolerance::default();
        let up = Vector3::new(0.0, 0.0, 1.0);
        let x = Vector3::new(1.0, 0.0, 0.0);
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), up, x, tolerance).unwrap();
        let turn = ParameterRange::FULL_TURN;
        let surface = Torus::new(frame, 5.0, 2.0, turn, turn, tolerance).unwrap();
        let (c, s) = (
            curve_bounds(curve).unwrap(),
            surface_bounds(&surface).unwrap(),
        );
        OwnMap::new(curve, &surface, &c, &s).unwrap()
    }

    /// Once round the tube, three quarters of it before `t = 0.3`, so that the
    /// start is more than half a turn of the tube from the middle parameter. It
    /// does not turn about the axis at all.
    #[test]
    fn the_tube_angle_is_followed_where_a_curve_goes_fast_round_it() {
        let points = [
            [7.0, 0.0],
            [7.0, 2.0],
            [5.0, 2.0],
            [3.0, 2.0],
            [3.0, 0.0],
            [3.0, -2.0],
            [5.0, -2.0],
            [7.0, -2.0],
            [7.0, 0.0],
        ];
        let points = points.map(|[x, z]| Point3::new(x, 0.0, z)).to_vec();
        let weights = (0..9).map(|i| if i % 2 == 0 { 1.0 } else { FRAC_1_SQRT_2 });
        let knots = [0.0, 0.0, 0.0, 0.1, 0.1, 0.2, 0.2, 0.3, 0.3, 1.0, 1.0, 1.0];
        let knots = KnotVector::new(2, knots.to_vec()).unwrap();
        let circle = NurbsCurve::new(knots, points, weights.collect()).unwrap();
        let map = torus_map_of(&circle);
        let mut last = 0.0;
        for i in 0..=100 {
            let t = f64::from(i) / 100.0;
            let p = circle.evaluate(t).unwrap();
            let v = map.at(t).unwrap().v;
            let angle = p.z.atan2(p.x - 5.0);
            assert!((v - on_turn_of(v, angle)).abs() < 1e-9, "{t}: {v}");
            assert!(v >= last && v - last < 0.5, "{t}: {v} after {last}");
            last = v;
        }
        assert!((last - TAU).abs() < 1e-9, "{last}");
    }

    /// What makes a hull's corners speak for the whole of it: a point between two
    /// that are beside a middle is beside it too.
    #[test]
    fn a_point_between_two_that_are_beside_a_part_of_a_torus_is_beside_it() {
        let ends = [Point3::new(7.0, 0.0, 0.0), Point3::new(5.0, 0.0, 2.0)];
        let line = Line::between(ends[0], ends[1], Tolerance::default()).unwrap();
        let map = torus_map_of(&line);
        let mut points = Vec::new();
        for around in [-1.4_f64, -0.7, 0.0, 0.7, 1.4] {
            for out in [1.0, 3.5, 5.5, 6.9] {
                for z in [-1.5, 0.25, 1.5] {
                    points.push(Point3::new(out * around.cos(), out * around.sin(), z));
                }
            }
        }
        for tube in [0.0, 1.2, FRAC_PI_2 + 0.4, PI, -2.0] {
            let middle = At {
                point: ends[0],
                across: [1.0, 0.0],
                angle: 0.0,
                tube,
            };
            let inside: Vec<_> = points.iter().filter(|&&p| map.beside(&middle, p)).collect();
            assert!(!inside.is_empty(), "{tube}");
            for &&a in &inside {
                for &&b in &inside {
                    let between = a + (b - a) * 0.5;
                    assert!(map.beside(&middle, between), "{tube}: {a:?} and {b:?}");
                }
            }
        }
    }

    /// On the inner side of the tube a point off the meridian is further from the
    /// axis than it is along the meridian, which puts it nearer the middle circle
    /// or past it. At 5 from the axis it is on the circle, which is too far (`<`).
    #[test]
    fn a_point_off_the_meridian_on_the_inner_side_counts_by_its_distance_from_the_axis() {
        let start = Point3::new(3.0, 0.0, 0.0);
        let line = Line::between(start, Point3::new(4.0, 0.0, 0.0), Tolerance::default()).unwrap();
        let map = torus_map_of(&line);
        let middle = At {
            point: start,
            across: [1.0, 0.0],
            angle: 0.0,
            tube: PI,
        };
        for (y, beside) in [(0.0, true), (3.9, true), (4.0, false), (4.1, false)] {
            let point = Point3::new(3.0, y, 0.0);
            assert_eq!(map.beside(&middle, point), beside, "{y}");
        }
    }
}
