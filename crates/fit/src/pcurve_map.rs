//! The `(u, v)` of the points of a curve on a plane or a cylinder, for a fit that is given
//! no map.
//!
//! They are the point's coordinates in the surface's own frame. Two things need care:
//!
//! - On a cylinder `u` is an angle, and a point gives that only up to whole turns. Samples
//!   do not say which way round a curve goes from one to the next. So it is cut into parts
//!   that each span less than half a turn about the axis, all of the part and not only its
//!   samples, and the angle is followed from one part to the next. It is then known at any
//!   parameter, in any order.
//! - A point rounds by its distance from the world origin, and the surface's domain is
//!   exact. So a coordinate that is beside an end of the domain by no more than that is
//!   taken to be the end.

use crate::FitError;
use crate::pcurve_bound::{CurveBounds, ROUNDING, SurfaceBounds, between};
use geometry::{
    Circle, Curve, Cylinder, Ellipse, Frame, GeometryError, Line, ParameterRange, Plane, Point2,
    Point3, Surface,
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

/// A part of the curve that spans less than half a turn about the axis of a cylinder, so
/// that all of it is less than half a turn from its middle.
struct Part {
    /// The parameter where it ends. It starts where the one before it ends.
    to: f64,
    /// The angle of its middle, with the whole turns that are in `u` there.
    angle: f64,
}

/// The map from the parameter of `curve` to `(u, v)` on a plane or a cylinder.
pub(crate) struct OwnMap<'a> {
    curve: &'a dyn Curve,
    frame: Frame,
    u: Coordinate,
    v: Coordinate,
    /// Empty on a plane, which has no angle.
    parts: Vec<Part>,
}

impl<'a> OwnMap<'a> {
    /// `c` and `s` are the bounds of `curve` and of `surface`.
    ///
    /// Fails with [`FitError::NoParameterMap`] unless the surface is a plane or a cylinder,
    /// and as [`cut_into_parts`](Self::cut_into_parts) does.
    pub(crate) fn new(
        curve: &'a dyn Curve,
        surface: &dyn Surface,
        c: &CurveBounds,
        s: &SurfaceBounds,
    ) -> Result<Self, FitError> {
        let any = surface.as_any();
        let cylinder = any.downcast_ref::<Cylinder>();
        let frame = any.downcast_ref::<Plane>().map(Plane::frame);
        let frame = frame.or(cylinder.map(Cylinder::frame));
        let size = c[0] + s[0][0];
        let coordinate = |domain, rate| Coordinate {
            domain,
            size: size / rate,
        };
        let mut map = Self {
            curve,
            frame: *frame.ok_or(FitError::NoParameterMap)?,
            u: coordinate(surface.u_domain(), s[1][0]),
            v: coordinate(surface.v_domain(), s[0][1]),
            parts: Vec::new(),
        };
        if cylinder.is_some() {
            map.parts = map.cut_into_parts(ROUNDING * size)?;
        }
        Ok(map)
    }

    /// The `(u, v)` of the curve's point at `t`. Fails if the curve has none.
    pub(crate) fn at(&self, t: f64) -> Result<Point2, FitError> {
        let [x, y, z] = self.local(self.curve.evaluate(t)?);
        let part = self.parts.partition_point(|part| part.to < t);
        let (u, v) = match self.parts.get(part) {
            Some(part) => (on_turn_of(part.angle, y.atan2(x)), z),
            None => (x, y),
        };
        Ok(Point2::new(self.u.held(u), self.v.held(v)))
    }

    /// The parts of the curve on a cylinder, in order.
    ///
    /// A part is one if the points whose [hull] it is in are all less than a quarter of a
    /// turn from its middle (`<`). Otherwise it is cut in two there.
    ///
    /// The turns are the lowest that have nothing of the path before the start of the
    /// domain, as seen at the ends and middles of the parts and at the
    /// [points inside each span](inside_spans) of a spline. If the path fits in the domain
    /// at all, it does there, up to a few times rounding where the weights are alike.
    ///
    /// Fails with [`GeometryError::AmbiguousNearest`] if the curve meets the axis, up to
    /// `rounding`, or is so fast that a part cannot be cut, since its ends are two `f64`s
    /// next to each other.
    fn cut_into_parts(&self, rounding: f64) -> Result<Vec<Part>, FitError> {
        let angle_at = |t: f64| {
            let point = self.curve.evaluate(t)?;
            let [x, y, _] = self.local(point);
            if x.hypot(y) <= rounding {
                return Err(FitError::Geometry(GeometryError::AmbiguousNearest {
                    point,
                }));
            }
            Ok((point, [x, y], y.atan2(x)))
        };
        let mut from = self.curve.domain().start();
        // Where the parts end that are still to be looked at, the next one last.
        let mut ends = vec![self.curve.domain().end()];

        let (_, _, mut angle) = angle_at(from)?;
        let mut lowest = angle;
        let mut parts = Vec::new();
        while let Some(&to) = ends.last() {
            let middle = between(from, to);
            let (point, [x, y], middle_angle) = angle_at(middle.unwrap_or(from))?;
            let beside_middle = |p: &Point3| {
                let [px, py, _] = self.local(*p);
                px * x + py * y > 0.0
            };
            let hull = hull(self.curve, from, to, point)?;
            if hull.is_some_and(|hull| hull.iter().all(beside_middle)) {
                let middle_angle = on_turn_of(angle, middle_angle);
                angle = on_turn_of(middle_angle, angle_at(to)?.2);
                lowest = lowest.min(middle_angle).min(angle);
                parts.push(Part {
                    to,
                    angle: middle_angle,
                });
                from = to;
                ends.pop();
            } else if let Some(middle) = middle {
                ends.push(middle);
            } else {
                return Err(GeometryError::AmbiguousNearest { point }.into());
            }
        }

        if let Some(spline) = self.curve.as_any().downcast_ref::<NurbsCurve>() {
            for t in inside_spans(spline) {
                let [x, y, _] = self.local(self.curve.evaluate(t)?);
                let part = &parts[parts.partition_point(|part| part.to < t)];
                lowest = lowest.min(on_turn_of(part.angle, y.atan2(x)));
            }
        }

        let start = self.u.domain.start();
        let turns = ((start - self.u.rounding(start) - lowest) / TAU).ceil();
        for part in &mut parts {
            part.angle += turns * TAU;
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
        Cylinder, Ellipse, Frame, GeometryError, Line, ParameterRange, Point3, Vector3,
    };
    use numeric::Tolerance;
    use nurbs::{KnotVector, NurbsCurve};
    use std::f64::consts::FRAC_1_SQRT_2;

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
}
