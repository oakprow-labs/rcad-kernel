//! Intersecting two curves of one plane or cylinder: what is returned, and the
//! solver.

mod carrier;
mod crossings;
mod meeting;
mod parts;
mod runs;
mod strands;
mod track;

use crate::curve_surface::{Conic, Shape, finite};
use crate::{Contact, CurveSurfaceIntersection, IntersectError, intersect_curve_surface};
use carrier::{Meeting, Shared};
use geometry::{
    Circle, Curve, Cylinder, Ellipse, GeometryError, Line, ParameterRange, Plane, Point3, Surface,
    Vector3,
};
use numeric::Tolerance;
use std::cmp::Ordering;
use std::f64::consts::{PI, TAU};

/// One point where two curves meet.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct CurveCurvePoint {
    /// The point on the first curve, at `parameter_first`.
    pub point: Point3,
    /// The first curve's parameter, in its domain.
    pub parameter_first: f64,
    /// The second curve's parameter, in its domain.
    pub parameter_second: f64,
    /// Whether the whole lines, circles and ellipses, or the splines, cross or
    /// only touch here.
    pub contact: Contact,
}

impl CurveCurvePoint {
    /// A point of the given contact. Nothing is checked.
    pub fn new(
        point: Point3,
        parameter_first: f64,
        parameter_second: f64,
        contact: Contact,
    ) -> Self {
        Self {
            point,
            parameter_first,
            parameter_second,
            contact,
        }
    }
}

/// A stretch along which two curves run together.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct CurveOverlap {
    /// The first curve's parameters.
    pub range_first: ParameterRange,
    /// The second curve's parameters.
    pub range_second: ParameterRange,
    /// Whether the two run the same way along it. If not, the start of one
    /// range is at the end of the other.
    pub same_direction: bool,
}

impl CurveOverlap {
    /// A stretch. Nothing is checked.
    pub fn new(
        range_first: ParameterRange,
        range_second: ParameterRange,
        same_direction: bool,
    ) -> Self {
        Self {
            range_first,
            range_second,
            same_direction,
        }
    }
}

/// What intersecting two curves returns.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CurveCurveIntersection {
    /// The curves do not meet.
    Empty,
    /// The curves meet at points, along stretches, or both: at least one of
    /// the two lists is not empty. Each is sorted by the first curve's
    /// parameter.
    #[non_exhaustive]
    Found {
        /// Where the curves meet at one place; none of these is on a stretch.
        points: Vec<CurveCurvePoint>,
        /// Where they run together.
        overlaps: Vec<CurveOverlap>,
    },
}

impl CurveCurveIntersection {
    /// `Empty` if both lists are empty, and `Found` otherwise. Each list is to
    /// be sorted by the first curve's parameter. Nothing is checked.
    pub fn from_parts(points: Vec<CurveCurvePoint>, overlaps: Vec<CurveOverlap>) -> Self {
        if points.is_empty() && overlaps.is_empty() {
            Self::Empty
        } else {
            Self::Found { points, overlaps }
        }
    }

    /// The points; none unless the result is `Found`.
    pub fn points(&self) -> &[CurveCurvePoint] {
        match self {
            Self::Found { points, .. } => points,
            Self::Empty => &[],
        }
    }

    /// The stretches; none unless the result is `Found`.
    pub fn overlaps(&self) -> &[CurveOverlap] {
        match self {
            Self::Found { overlaps, .. } => overlaps,
            Self::Empty => &[],
        }
    }

    /// Whether the curves do not meet.
    pub fn is_empty(&self) -> bool {
        matches!(self, Self::Empty)
    }
}

/// Where `first` and `second`, two curves lying in the surface `on`, meet, as
/// a tolerant intersection.
///
/// The curves are a [`Line`](geometry::Line), a [`Circle`], an [`Ellipse`] or a
/// [`NurbsCurve`](nurbs::NurbsCurve), and the surface a [`Plane`] or a
/// [`Cylinder`], of which only the carrier counts and not its domains. Each curve
/// is to lie in it, as [`intersect_curve_surface`] judges that.
///
/// Some pairs without a spline have no closed form, and are searched as a pair
/// with a spline is, unless the two whole curves are taken for one: that is if a
/// bound on how far apart they get, which can be about twice the real distance,
/// is less than the tolerance. These are
///
/// - two ellipses on a plane;
/// - two ellipses on a cylinder, where one stays less than the tolerance from
///   the other's plane all the way round;
/// - two circles or ellipses on a cylinder, where either does not go round its
///   axis: a small loop beside a large cylinder can lie on it and not go round.
///
/// What is said below of a pair with a spline holds for these too.
///
/// Two places are one if they are less than the linear tolerance apart; every
/// comparison is strict.
///
/// - A **stretch** is a part of the curves along which one stays less than the
///   tolerance from the whole line, circle or ellipse of the other, and on the
///   other curve. It is bounded by ends of open curves, or is all of a whole
///   one. The curves are less than the tolerance apart at both ends of it:
///   where one ends past the end or the seam of the other, and to one side, so
///   that the two offsets put that end the tolerance or more from the other,
///   the stretch ends where the other does. On each curve its two ends, or its
///   middle and an end, are the tolerance or more apart: a part exactly as long
///   as the tolerance is a stretch, and a shorter one a point. The seam of a
///   whole circle or ellipse is no end: it cuts a stretch, as every end of
///   either curve does, so that each range is in one piece, and bounds none by
///   itself. Two ellipses that are not one have a stretch only where a part that
///   stays that near is bounded by ends of their arcs, or is all of a whole one.
/// - A **point** is anywhere else the curves are less than the tolerance apart:
///   where the whole curves cross or touch, and at an end of either curve. The
///   points of one part that stays that near are one, at an end of a curve if
///   there is one. Two crossings with the curves apart between them are two
///   points. Near a shallow crossing the curves stay within the tolerance for
///   a long way, and are one point all the same unless ends of the curves
///   bound that part on both sides. The places where curves that do not lie
///   quite in the surface, or two ellipses of a cylinder, are nearest or
///   farthest between their crossings are looked for among 64 places of a turn,
///   so two such places closer together than that can be one.
/// - A point's [`contact`](CurveCurvePoint::contact) says how the curves meet
///   there: [`Transversal`](Contact::Transversal) if they cross, and
///   [`Tangent`](Contact::Tangent) if they touch, or cross twice without
///   getting the tolerance apart between, or come near without crossing, or
///   if either curve is all within the tolerance of the other's whole line,
///   circle or ellipse. A crossing counts if both curves reach it, or end less
///   than the tolerance short of it: an arc that ends between two shallow
///   crossings has the one it reaches, and crosses.
/// - Curves that are off the surface cross where they do as seen square to it,
///   if they are less than the tolerance apart there. To cross, one curve gets
///   from one side of the other to the other side: by a 1,024th of the tolerance
///   or more on each, as rounding alone can put curves that touch a little past
///   each other. On a cylinder two circles or ellipses cross where they are at
///   one height at the same angle about the axis, however steep they are and
///   however far each is off the cylinder. If one stays less than the tolerance
///   from the plane of the other all the way round, they cross as on that plane.
///
/// The same holds for a pair with a spline, with these differences, as a spline
/// has no whole curve that goes on past its ends:
///
/// - Each curve is measured to the other itself. One that ends counts as going on
///   straight for less than the tolerance, so it can still cross there. If it
///   heads through so slowly that the two would not part by the tolerance over the
///   length of either, or would turn away first if it went on bending twice as
///   fast, it touches. Which way it heads is taken from where it is a 1,024th of
///   the tolerance from its end: a few control points in one place there change
///   nothing.
/// - A stretch is also bounded where a spline changes from one polynomial to
///   another, if the two curves are one from there on, to rounding: a spline with
///   a straight part runs along a line for that part. A knot that changes nothing
///   bounds nothing. A place where the spline goes straight back, and the seam of
///   a closed one, count as knots here.
/// - A part is as long as it gets far: it is a stretch if some place of it is the
///   tolerance or more from one of its ends, on each curve.
/// - A spline whose ends are less than the tolerance apart is closed, and those
///   ends are its seam. A place near neither end is off the curve, though it is
///   between them.
/// - A spline that passes one place twice has a point there for each pass.
/// - Where a spline stands still counts beside its knots only if it goes straight
///   back there. If it goes on, or turns in a bend however tight, the place changes
///   nothing.
/// - The curves cross at a point if they do so an odd number of times where they
///   stay less than the tolerance apart, however they bend there: at a corner, a
///   cusp, a hairpin or a loop. Of three or more crossings of two circles or
///   ellipses in one such part, the point is at the middle one. The two arms of
///   a tip are on one side of what passes in front of it, and a curve that ends
///   short of a corner and would go through both arms within the tolerance
///   touches it.
/// - The search bounds the distance from both sides, so no crossing is lost
///   between samples. Two things about the contact do rest on samples, and it can be
///   wrong for a curve that weaves between them inside the tolerance: if a curve
///   ends on the other without a clear way through, on which side it was last, among
///   64 places; and if the two are off the surface by different amounts, how near
///   they get along it, at three places of each piece.
/// - Beside a bend tighter than the tolerance, a distance can come out up to 1% too
///   long, so curves that come only just within the tolerance there can have no
///   point, or two for one.
///
/// Swapping the curves swaps the parameters and gives the same result.
///
/// # Errors
///
/// [`IntersectError::UnsupportedSurface`] if `on` is of another kind.
/// [`IntersectError::UnsupportedCurve`] if a curve is.
/// [`IntersectError::CurveNotOnSurface`] if a curve is the tolerance or more
/// from the surface somewhere. [`IntersectError::Geometry`] if a curve is larger
/// or further from the origin than about 1e151 mm, where products of distances
/// do not fit in an `f64`, or if a circle or an ellipse that bends more tightly
/// than twice the tolerance has no single nearest point to a point near it.
///
/// [`IntersectError::BudgetExceeded`], for a pair with a spline or one searched
/// as it, if the answer cannot be settled:
///
/// - The search takes more than about a million steps. That is so for curves that
///   bend and stay about the tolerance apart, or a few times that, for a long way.
///   It is so too for two that each go to and fro hundreds of times within the
///   tolerance of the other.
///   First every piece of one curve is held against every piece of the other,
///   which is not counted: two splines of 6,000 control points take seconds.
/// - Rounding is a sixteenth of the tolerance or more where the curves are near
///   each other. It is taken as 2^-52 of a parameter times the speed of the curve
///   there, or 2^-48 of the distance from the origin. At a tolerance of 1e-5 mm the
///   first is so for a curve that goes 2,800 km for each unit of the parameter at
///   1, or 280 m at 10,000. Less than that can still hide whether two curves are
///   one up to a knot.
pub fn intersect_curve_curve(
    first: &dyn Curve,
    second: &dyn Curve,
    on: &dyn Surface,
    tolerance: Tolerance,
) -> Result<CurveCurveIntersection, IntersectError> {
    let shared = if let Some(plane) = on.as_any().downcast_ref::<Plane>() {
        Shared::Plane {
            normal: plane.frame().z_axis(),
        }
    } else if let Some(cylinder) = on.as_any().downcast_ref::<Cylinder>() {
        Shared::Cylinder {
            origin: cylinder.frame().origin(),
            axis: cylinder.frame().z_axis(),
        }
    } else {
        return Err(IntersectError::UnsupportedSurface);
    };
    let one = Side::of(first)?;
    let two = Side::of(second)?;
    // Products of distances are to fit in an `f64`.
    for number in one.sizes().into_iter().chain(two.sizes()) {
        let room = 1024.0 * number;
        finite(room * room)?;
    }
    for curve in [first, second] {
        let found = intersect_curve_surface(curve, on, tolerance)?;
        if !matches!(found, CurveSurfaceIntersection::LiesIn { .. }) {
            return Err(IntersectError::CurveNotOnSurface {});
        }
    }
    // The curve whose whole line or circle the other is followed against is
    // picked by the curves alone, so that the order they come in changes
    // nothing.
    let swapped = one.comes_before(&two);
    let (walked, other) = if swapped { (&two, &one) } else { (&one, &two) };
    // A spline has no closed form, and nor do some circles and ellipses.
    let closed = match walked.shape {
        Shape::Spline(_) => None,
        _ => closed_forms(walked, other, &shared, tolerance)?,
    };
    let (mut points, mut overlaps) = match closed {
        Some(found) => found,
        None => parts::meet(walked, other, &shared, tolerance)?,
    };
    if swapped {
        for p in &mut points {
            (p.parameter_first, p.parameter_second) = (p.parameter_second, p.parameter_first);
        }
        for o in &mut overlaps {
            (o.range_first, o.range_second) = (o.range_second, o.range_first);
        }
    }
    for p in &mut points {
        p.point = first.evaluate(p.parameter_first)?;
    }
    points.sort_by(|a, b| a.parameter_first.total_cmp(&b.parameter_first));
    overlaps.sort_by(|a, b| a.range_first.start().total_cmp(&b.range_first.start()));
    Ok(CurveCurveIntersection::from_parts(points, overlaps))
}

/// The points and stretches of the curves of one result.
type Found = (Vec<CurveCurvePoint>, Vec<CurveOverlap>);

/// Those of two lines, circles or ellipses, if they have a closed form.
fn closed_forms(
    walked: &Side,
    other: &Side,
    shared: &Shared,
    tolerance: Tolerance,
) -> Result<Option<Found>, IntersectError> {
    let Some(meeting) = carrier::meet(&walked.shape, &other.shape, shared, tolerance)? else {
        return Ok(None);
    };
    let (mut points, overlaps) = assemble(walked, other, &meeting, tolerance)?;
    if points.iter().any(|p| p.contact == Contact::Transversal) {
        let walked = (&walked.shape, walked.curve);
        let other = (&other.shape, other.curve);
        if carrier::one_runs_along(walked, other, tolerance) {
            for p in &mut points {
                p.contact = Contact::Tangent;
            }
        }
    }
    Ok(Some((points, overlaps)))
}

/// A curve that is solved here.
struct Side<'a> {
    curve: &'a dyn Curve,
    shape: Shape<'a>,
}

impl<'a> Side<'a> {
    fn of(curve: &'a dyn Curve) -> Result<Self, IntersectError> {
        match Shape::of(curve) {
            Some(shape) => Ok(Self { curve, shape }),
            None => Err(IntersectError::UnsupportedCurve),
        }
    }

    /// Whether this curve comes before `other`: a line before a circle before
    /// an ellipse before a spline, then by radii and domain, which a rigid motion leaves as
    /// they are, and only then by where the curve lies.
    fn comes_before(&self, other: &Side) -> bool {
        let (rank, numbers) = self.key();
        let (other_rank, others) = other.key();
        let mut apart = numbers.iter().zip(&others).map(|(a, b)| a.total_cmp(b));
        let by_numbers = apart.find(|order| order.is_ne()).unwrap_or(Ordering::Equal);
        let by_count = numbers.len().cmp(&others.len());
        rank.cmp(&other_rank)
            .then(by_numbers)
            .then(by_count)
            .is_lt()
    }

    fn key(&self) -> (u8, Vec<f64>) {
        let domain = self.curve.domain();
        let (rank, radii, place) = match &self.shape {
            Shape::Line(line) => {
                let (o, d) = (line.origin(), line.direction());
                (0, [0.0; 2], vec![o.x, o.y, o.z, d.x, d.y, d.z])
            }
            Shape::Conic(conic) => {
                let (o, x) = (conic.frame.origin(), conic.frame.x_axis());
                let y = conic.frame.y_axis();
                let place = vec![o.x, o.y, o.z, x.x, x.y, x.z, y.x, y.y, y.z];
                let rank = if conic.is_circle() { 1 } else { 2 };
                (rank, [conic.x_radius, conic.y_radius], place)
            }
            Shape::Spline(spline) => {
                let mut place = spline.knots().as_slice().to_vec();
                place.extend(spline.weights());
                place.extend(self.sizes());
                (3, [0.0; 2], place)
            }
        };
        let mut numbers = radii.to_vec();
        numbers.extend([domain.start(), domain.end()]);
        numbers.extend(place);
        (rank, numbers)
    }

    /// The numbers that say how large the curve is and how far from the origin.
    fn sizes(&self) -> Vec<f64> {
        match &self.shape {
            Shape::Spline(spline) => {
                let points = spline.control_points().iter();
                points.flat_map(|p| [p.x, p.y, p.z]).collect()
            }
            _ => self.key().1,
        }
    }

    /// Whether the two ends are one point after a turn: the ends of an arc
    /// shorter than the tolerance are one point too, and stay its ends.
    fn is_closed(&self, tolerance: Tolerance) -> bool {
        matches!(
            &self.shape,
            Shape::Conic(conic) if conic.domain.length() > PI && conic.is_closed(tolerance)
        )
    }

    /// The ends of an open curve; a closed one has none.
    fn ends(&self, tolerance: Tolerance) -> Vec<f64> {
        let domain = self.curve.domain();
        if self.is_closed(tolerance) {
            Vec::new()
        } else {
            vec![domain.start(), domain.end()]
        }
    }

    /// The parameter of the point of the curve nearest `p`, if that is less
    /// than the tolerance from it.
    fn near(&self, p: Point3, tolerance: Tolerance) -> Result<Option<f64>, IntersectError> {
        let any = self.curve.as_any();
        let nearest = if let Some(line) = any.downcast_ref::<Line>() {
            line.nearest_point(p)
        } else if let Some(circle) = any.downcast_ref::<Circle>() {
            circle.nearest_point(p, tolerance)
        } else if let Some(ellipse) = any.downcast_ref::<Ellipse>() {
            ellipse.nearest_point(p, tolerance)
        } else {
            return Err(IntersectError::UnsupportedCurve);
        };
        match nearest {
            Ok(n) => Ok(tolerance.is_zero(n.distance).then_some(n.parameter)),
            // Such a point is as far from the curve as its tightest bend, or
            // nearly, so it is not near unless that is as small as the
            // tolerance.
            Err(GeometryError::AmbiguousNearest { .. })
                if self.bend() >= 2.0 * tolerance.linear() =>
            {
                Ok(None)
            }
            Err(error) => Err(error.into()),
        }
    }

    /// The parameter at which the curve reaches `p`, or its end if it ends less
    /// than the tolerance short of it: taken on the whole line, circle or
    /// ellipse, which `p` is to be less than the tolerance from.
    fn reaches(&self, p: Point3, tolerance: Tolerance) -> Result<Option<f64>, IntersectError> {
        match carrier::foot(&self.shape, p, tolerance) {
            Some(foot) if p.coincides_with(foot, tolerance) => self.near(foot, tolerance),
            _ => Ok(None),
        }
    }

    /// Whether `p` is beside the curve: less than the tolerance from it, or,
    /// if it is closed, from the whole circle or ellipse, as in the gap that
    /// its ends leave.
    fn beside(&self, p: Point3, tolerance: Tolerance) -> Result<bool, IntersectError> {
        if self.near(p, tolerance)?.is_some() {
            return Ok(true);
        }
        let foot = carrier::foot(&self.shape, p, tolerance);
        Ok(self.is_closed(tolerance) && foot.is_some_and(|foot| p.coincides_with(foot, tolerance)))
    }

    /// The smallest radius of curvature of a circle or an ellipse.
    fn bend(&self) -> f64 {
        match &self.shape {
            Shape::Conic(Conic {
                x_radius, y_radius, ..
            }) => {
                let (small, large) = (x_radius.min(*y_radius), x_radius.max(*y_radius));
                small * (small / large)
            }
            _ => f64::INFINITY,
        }
    }

    /// Whether the part from `from` to `to` is shorter than the tolerance.
    fn short(&self, from: f64, to: f64, tolerance: Tolerance) -> Result<bool, IntersectError> {
        let at = |t: f64| self.curve.evaluate(t);
        let start = at(from)?;
        Ok(start.coincides_with(at(to)?, tolerance)
            && start.coincides_with(at(0.5 * (from + to))?, tolerance))
    }
}

/// A place where the curves are near each other, at these parameters.
#[derive(Clone, Copy)]
struct Candidate {
    walked: f64,
    other: f64,
    /// How the whole curves meet, for a crossing or a touch.
    contact: Option<Contact>,
    walked_end: bool,
    other_end: bool,
}

/// The points and stretches, with `walked` first.
fn assemble(
    walked: &Side,
    other: &Side,
    meeting: &Meeting,
    tolerance: Tolerance,
) -> Result<(Vec<CurveCurvePoint>, Vec<CurveOverlap>), IntersectError> {
    let domain = walked.curve.domain();
    let mut overlaps = Vec::new();
    for (from, to) in between_ends(walked, other, meeting, tolerance)? {
        overlaps.extend(stretch(walked, other, (&from, &to), tolerance)?);
    }

    // Whether a candidate is on one of the stretches, or less than the tolerance
    // past its end on either curve, and so no point.
    let covered = |c: &Candidate| -> Result<bool, IntersectError> {
        for overlap in &overlaps {
            let (first, second) = (overlap.range_first, overlap.range_second);
            if (first.start()..=first.end()).contains(&c.walked) {
                return Ok(true);
            }
            for (side, range, t) in [(walked, first, c.walked), (other, second, c.other)] {
                let at = side.curve.evaluate(t)?;
                for end in [range.start(), range.end()] {
                    if at.coincides_with(side.curve.evaluate(end)?, tolerance) {
                        return Ok(true);
                    }
                }
            }
        }
        Ok(false)
    };
    let mut alone = Vec::new();
    for c in candidates(walked, other, meeting, tolerance)? {
        if !covered(&c)? {
            alone.push(c);
        }
    }
    alone.sort_by(|a, b| a.walked.total_cmp(&b.walked));

    // Whether the walked curve stays near the other between two parameters.
    let joined = |from: f64, to: f64| -> Result<bool, IntersectError> {
        Ok(walked.short(from, to, tolerance)?
            || ((meeting.near)(from, to)
                && other.beside(walked.curve.evaluate(0.5 * (from + to))?, tolerance)?))
    };
    let mut clusters: Vec<Vec<Candidate>> = Vec::new();
    for c in alone {
        match clusters.last_mut() {
            Some(cluster) if joined(cluster[cluster.len() - 1].walked, c.walked)? => {
                cluster.push(c)
            }
            _ => clusters.push(vec![c]),
        }
    }
    // A closed curve goes on from its end to its start.
    if clusters.len() > 1 && walked.is_closed(tolerance) {
        let first = clusters[0][0].walked;
        let last = clusters[clusters.len() - 1][clusters[clusters.len() - 1].len() - 1].walked;
        if joined(last, domain.end())? && joined(domain.start(), first)? {
            let tail = clusters.pop().unwrap_or_default();
            clusters[0].extend(tail);
        }
    }

    let mut points = Vec::new();
    for cluster in clusters {
        points.extend(point(walked, other, &cluster, tolerance)?);
    }
    Ok((points, overlaps))
}

/// A place where the walked curve is cut: its parameters there, less than the
/// tolerance apart, in the order they are tried as the end of a stretch. An
/// end of the walked curve comes before the places of the other's ends.
struct Cut {
    at: Vec<f64>,
    /// Whether an open curve ends here.
    is_end: bool,
}

/// The parameters that can end a part of the walked curve, at its two ends.
type Part = (Vec<f64>, Vec<f64>);

/// The parts of the walked curve, between neighbouring ends of either curve,
/// that the ends bound: those of a run of parts near the other curve that has
/// an end of an open curve at both sides of it, or is all of a closed curve.
/// The seam of a whole circle or ellipse cuts a run and does not end it.
fn between_ends(
    walked: &Side,
    other: &Side,
    meeting: &Meeting,
    tolerance: Tolerance,
) -> Result<Vec<Part>, IntersectError> {
    let domain = walked.curve.domain();
    let closed = walked.is_closed(tolerance);
    let other_open = !other.is_closed(tolerance);
    let mut breaks = Vec::new();
    for end in [other.curve.domain().start(), other.curve.domain().end()] {
        let p = other.curve.evaluate(end)?;
        match walked.near(p, tolerance)? {
            Some(t) => breaks.push(t),
            // In the gap of a closed curve: at its seam.
            None if walked.beside(p, tolerance)? => breaks.push(domain.start()),
            None => {}
        }
    }
    breaks.sort_by(f64::total_cmp);
    let mut cuts = vec![Cut {
        at: vec![domain.start()],
        is_end: !closed,
    }];
    for t in breaks {
        let last = cuts.len() - 1;
        if walked.short(cuts[last].at[0], t, tolerance)? {
            cuts[last].at.push(t);
            cuts[last].is_end |= other_open;
        } else {
            cuts.push(Cut {
                at: vec![t],
                is_end: other_open,
            });
        }
    }
    let mut last = Cut {
        at: vec![domain.end()],
        is_end: !closed,
    };
    if cuts.len() > 1
        && walked.short(cuts[cuts.len() - 1].at[0], domain.end(), tolerance)?
        && let Some(cut) = cuts.pop()
    {
        last.at.extend(cut.at);
        last.is_end |= cut.is_end;
    }
    cuts.push(last);
    let parts = cuts.len() - 1;
    if closed {
        let either = cuts[0].is_end || cuts[parts].is_end;
        (cuts[0].is_end, cuts[parts].is_end) = (either, either);
    }

    // Judged between the innermost places of its cuts: an end of the walked
    // curve can be the tolerance off the other whole one where the part beside
    // it is not.
    let mut near: Vec<bool> = cuts
        .windows(2)
        .map(|w| {
            let from = w[0].at.iter().copied().fold(w[0].at[0], f64::max);
            let to = w[1].at.iter().copied().fold(w[1].at[0], f64::min);
            (meeting.near)(from, to.max(from))
        })
        .collect();
    // A part that no end of an open curve separates from a part further off is
    // on a run that goes on out of the tolerance.
    let mut changed = true;
    while changed {
        changed = false;
        for i in 0..parts {
            let runs_off = (!cuts[i].is_end && !near[(i + parts - 1) % parts])
                || (!cuts[i + 1].is_end && !near[(i + 1) % parts]);
            if near[i] && runs_off {
                near[i] = false;
                changed = true;
            }
        }
    }
    let bounded = cuts.windows(2).zip(near).filter(|&(_, near)| near);
    Ok(bounded
        .map(|(w, _)| (w[0].at.clone(), w[1].at.clone()))
        .collect())
}

/// Where the curves are near each other: at the crossings and touches of the
/// whole curves, and at the ends of each.
fn candidates(
    walked: &Side,
    other: &Side,
    meeting: &Meeting,
    tolerance: Tolerance,
) -> Result<Vec<Candidate>, IntersectError> {
    let mut found = Vec::new();
    // The candidate at `t` on the walked curve, if the other is near there.
    let at = |t: f64| -> Result<Option<Candidate>, IntersectError> {
        let near = other.near(walked.curve.evaluate(t)?, tolerance)?;
        Ok(near.map(|s| Candidate {
            walked: t,
            other: s,
            contact: None,
            walked_end: false,
            other_end: false,
        }))
    };
    let met = meeting
        .points
        .iter()
        .map(|&(p, contact)| (p, Some(contact)));
    let nearest = meeting.nearest.iter().map(|&p| (p, None));
    for (point, contact) in met.chain(nearest) {
        let Some(t) = walked.near(point, tolerance)? else {
            continue;
        };
        // The walked curve reaches this crossing; the other must too. If that
        // ends short of it, the two may be near only at its end.
        let reached = other.reaches(point, tolerance)?;
        let mut place = at(t)?;
        if let (None, Some(s)) = (place, reached)
            && let Some(t) = walked.near(other.curve.evaluate(s)?, tolerance)?
        {
            place = at(t)?;
        }
        found.extend(place.map(|c| Candidate {
            contact: contact.filter(|&c| c == Contact::Tangent || reached.is_some()),
            ..c
        }));
    }
    for end in walked.ends(tolerance) {
        if let Some(mut c) = at(end)? {
            c.walked_end = true;
            found.push(c);
        }
    }
    for end in other.ends(tolerance) {
        if let Some(t) = walked.near(other.curve.evaluate(end)?, tolerance)?
            && let Some(mut c) = at(t)?
        {
            c.other = end;
            c.other_end = true;
            found.push(c);
        }
    }
    // A closed curve that is all within the tolerance of the other whole one
    // has no crossing and may have no stretch: then its seam stands for it.
    // Anywhere else the point would move with the seam.
    if found.is_empty() && walked.is_closed(tolerance) {
        found.extend(at(walked.curve.domain().start())?);
    }
    Ok(found)
}

/// The one point of places that are near one another: at an end of a curve if
/// there is one, and crossing or touching as the whole curves do there.
fn point(
    walked: &Side,
    other: &Side,
    cluster: &[Candidate],
    tolerance: Tolerance,
) -> Result<Option<CurveCurvePoint>, IntersectError> {
    let met: Vec<_> = cluster.iter().filter(|c| c.contact.is_some()).collect();
    let crossings = met
        .iter()
        .filter(|c| c.contact == Some(Contact::Transversal))
        .count();
    let contact = if crossings % 2 == 1 {
        Contact::Transversal
    } else {
        Contact::Tangent
    };
    // The middle of the roots that meet as the point does: the touch between
    // two crossings, or one crossing.
    let alike: Vec<_> = met.iter().filter(|c| c.contact == Some(contact)).collect();
    let walked_end = cluster.iter().find(|c| c.walked_end);
    let other_end = cluster.iter().find(|c| c.other_end);
    let chosen = walked_end
        .or(other_end)
        .or_else(|| alike.get(alike.len() / 2).map(|&&c| c))
        .or_else(|| met.get(met.len() / 2).copied())
        .or(cluster.first());
    let Some(chosen) = chosen else {
        return Ok(None);
    };
    let at = walked.curve.evaluate(chosen.walked)?;
    let mut s = chosen.other;
    if let Some(end) = other_end
        && at.coincides_with(other.curve.evaluate(end.other)?, tolerance)
    {
        s = end.other;
    }
    Ok(Some(CurveCurvePoint::new(at, chosen.walked, s, contact)))
}

/// The stretch of the walked curve over a part near the other curve that ends
/// bound, if it is long enough and on the other curve. Each end of it is the
/// first of the part's parameters there at which the curves are less than the
/// tolerance apart: an end of one curve can be that far from the other, past it
/// and to one side, or past a seam.
fn stretch(
    walked: &Side,
    other: &Side,
    (from, to): (&[f64], &[f64]),
    tolerance: Tolerance,
) -> Result<Option<CurveOverlap>, IntersectError> {
    let middle = 0.5 * (from[0] + to[0]);
    let near = |t: f64| other.near(walked.curve.evaluate(t)?, tolerance);
    let Some(half) = near(middle)? else {
        return Ok(None);
    };
    // How fast the other's parameter goes for the walked one, on a circle or an
    // ellipse, where the nearest point can be a whole turn off at the seam.
    let rate = if matches!(other.shape, Shape::Conic(_)) {
        let along = |curve: &dyn Curve, t: f64| {
            curve
                .derivatives(t, 1)
                .map(|d| d.get(1).unwrap_or(Vector3::ZERO))
        };
        let (a, b) = (along(walked.curve, middle)?, along(other.curve, half)?);
        Some(a.dot(b) / b.dot(b))
    } else {
        None
    };
    // `t` with the other's parameter beside it, if the two are near there.
    let beside = |t: f64| -> Result<Option<(f64, f64)>, IntersectError> {
        let Some(mut s) = near(t)? else {
            return Ok(None);
        };
        if let Some(rate) = rate {
            // The one meant is the one the way from the middle leads to.
            let turns = ((half + rate * (t - middle) - s) / TAU).round();
            let domain = other.curve.domain();
            s = (s + turns * TAU).clamp(domain.start(), domain.end());
        }
        let met = walked
            .curve
            .evaluate(t)?
            .coincides_with(other.curve.evaluate(s)?, tolerance);
        Ok(met.then_some((t, s)))
    };
    let first = |at: &[f64]| at.iter().find_map(|&t| beside(t).transpose()).transpose();
    let (Some((from, start)), Some((to, end))) = (first(from)?, first(to)?) else {
        return Ok(None);
    };
    let (low, high) = (start.min(end), start.max(end));
    if walked.short(from, to, tolerance)? || low == high || other.short(low, high, tolerance)? {
        return Ok(None);
    }
    Ok(Some(CurveOverlap::new(
        ParameterRange::new(from, to)?,
        ParameterRange::new(low, high)?,
        start < end,
    )))
}
