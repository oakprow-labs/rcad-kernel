//! Area and volume by integrals on the exact shapes. A face's area is the
//! integral of `|S_u × S_v|` over its region of (u, v), and its contribution
//! to the volume, by the divergence theorem, that of `S · (S_u × S_v) / 3`
//! (or of `(S - p) · (S_u × S_v) / 3` for a point `p`, over a closed shell);
//! by Green's theorem either is a sum
//! over the loops of the face, each an integral along its p-curves of
//! `F(u, v) dv`, where `F` is the integral of the integrand along `u` from a
//! reference `u₀` of the loop. Both integrals are Gauss-Legendre.
//!
//! Where one p-curve ends away from where the next one starts, the measures
//! also integrate along the straight segment between the two in (u, v), so
//! that the loop closes (see [`joins`]).
//!
//! A side that is collapsed to a point has no edge. The path of its marker is
//! one more side of the loop: it adds nothing at constant `v`, where `dv` is
//! zero, and what the loop would otherwise miss at constant `u`. A seam is two
//! sides that cancel or add as the loop says.

use crate::spline_crossings::spline_crossings;
use crate::{Body, BodyKind, Face, HalfEdge, Handle, Loop, LoopBoundary, TopologyError};
use geometry::{
    Cone, Curve2, Cylinder, GeometryError, ParameterRange, Plane, Point2, Point3, Side, Sphere,
    Surface, Torus, Vector2, Vector3,
};
use nurbs::NurbsCurve2;
use std::cell::OnceCell;
use std::fmt;

/// `2^-53`, the largest relative error of one rounded operation.
pub(crate) const UNIT_ROUNDOFF: f64 = 1.0 / 9_007_199_254_740_992.0;

/// How many roundings a point of a surface is taken to carry: its own
/// position is a few operations, each off by `UNIT_ROUNDOFF` of its size.
///
/// The author's own estimate, not certified by a published bound: a plane or
/// a quadric is a handful of operations, but the bound for a spline surface
/// grows with its degree (see `docs/enhancements.md`).
const EVALUATION_ROUNDOFFS: f64 = 8.0;

/// The fewest points per piece that the first estimate uses. The count doubles
/// until the target is met or [`MeasureOptions::max_points`] is passed.
const FIRST_POINTS: usize = 4;

/// How many times its error the volume of a shell is to be before
/// [`Body::signed_shell_volume`] stops adding points. The sign needs no more
/// than once; the rest is a margin, as the error is an estimate.
const SIGN_MARGIN: f64 = 8.0;

/// The most points per piece for a sign: 16 384 looks at the surface for each
/// piece. On a smooth piece each doubling about squares the relative error, so
/// that a face settles long before this, unless a break was missed.
const SIGN_MAX_POINTS: usize = 128;

/// Where a shell's [`Extent`] is looked for along a piece of a loop, and along a
/// part of an inner integral. Not at a half: from one side of a closed face to
/// the other, that is a plane of symmetry.
const LOOKS: [f64; 2] = [0.2, 0.8];

/// A surface is closed round in `u` or `v` if the two ends of that domain are
/// no farther apart than this part of the way from one to the middle.
const CLOSED_ROUND: f64 = 1.0 / 1024.0;

/// A step across that is at most this part of the domain, in `u` and in `v`, is
/// the rounding in the ends of p-curves, and is integrated with two points. The
/// error estimate cannot see what they miss, so a longer step takes the rule of
/// the sides.
const ROUNDING_STEP: f64 = 1.0 / (1 << 30) as f64;

/// The origin of the model, which every public volume is measured about but a
/// shell's sign.
const MODEL_ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);

/// A measured quantity and a bound on how far it can be from the exact one.
///
/// The error covers the quadrature, estimated from the change between a rule
/// and one of twice the points, and the rounding in the arithmetic. It does
/// not cover [`Curve2::evaluate`] or [`Surface::derivatives`] being a few ulps
/// off, and for an integrand that is not a polynomial the quadrature part is
/// an estimate and not a proof. It does not cover p-curves that are off their
/// edges, so that faces do not quite meet: the value is that of the faces as
/// their p-curves bound them (see [`Body::face_area`]).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct Measure {
    value: f64,
    error: f64,
}

impl Measure {
    pub(crate) fn new(value: f64, error: f64) -> Self {
        Self { value, error }
    }

    /// The measured value, in mm² for an area and mm³ for a volume.
    pub fn value(&self) -> f64 {
        self.value
    }

    /// The achieved error: how far the exact value can be from
    /// [`value`](Self::value), in the same unit. Never negative. The target
    /// that was asked for is [`MeasureOptions::error`].
    pub fn error(&self) -> f64 {
        self.error
    }

    fn plus(self, other: Self) -> Self {
        Self::new(self.value + other.value, self.error + other.error)
    }
}

/// How accurately to measure, and how hard to try.
///
/// `Default` asks for an error of at most `1e-6` of the unit measured, with at
/// most 1024 points per piece in each of the two integrals.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct MeasureOptions {
    error: f64,
    max_points: usize,
}

impl Default for MeasureOptions {
    fn default() -> Self {
        Self {
            error: 1e-6,
            max_points: 1024,
        }
    }
}

impl MeasureOptions {
    /// The largest error to accept, in the unit measured. A result whose error
    /// is `<=` this is returned; a shell or body first gives each face an equal
    /// share, and is returned too if the faces' errors add up to no more than
    /// the whole, whether or not each met its share. Must be finite and zero or more.
    pub fn with_error(mut self, error: f64) -> Self {
        self.error = error;
        self
    }

    /// The most points per piece in each integral, at least 8. Counts of 4, 8,
    /// 16 and so on up to this are tried, and the first estimate needs a
    /// second, so 8 is the least that gives an error.
    pub fn with_max_points(mut self, max_points: usize) -> Self {
        self.max_points = max_points;
        self
    }

    /// The target error that was set: what a result's
    /// [`Measure::error`], the error actually achieved, must be `<=`.
    pub fn error(&self) -> f64 {
        self.error
    }

    /// The most points per piece that was set.
    pub fn max_points(&self) -> usize {
        self.max_points
    }

    fn check(&self) -> Result<()> {
        if self.error.is_finite() && self.error >= 0.0 && self.max_points >= 2 * FIRST_POINTS {
            Ok(())
        } else {
            Err(MeasureError::InvalidOptions)
        }
    }
}

/// Why a measure could not be made.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum MeasureError {
    /// The target error is negative or not finite, or `max_points` is under 8.
    InvalidOptions,
    /// The error asked for was not reached with `max_points`. This is the
    /// best measure found: of a face, the one of smallest error over the
    /// counts of points tried, which is above the target. For a shell or a
    /// body it is the whole: the sum of every face's best measure, whose
    /// error is also above the target; a sum that meets it is returned as
    /// `Ok`.
    ErrorNotReached(Measure),
    /// A handle or link of the body is not live.
    Topology(TopologyError),
    /// A curve or surface failed to evaluate.
    Geometry(GeometryError),
    /// The measure overflowed or is not a number.
    NonFinite,
    /// A sheet, or a shell with a free halfedge, encloses no volume.
    NoVolume,
}

impl fmt::Display for MeasureError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidOptions => write!(
                f,
                "target error must be finite and zero or more, and max_points at least 8"
            ),
            Self::ErrorNotReached(best) => {
                write!(f, "target error not reached; best error {}", best.error)
            }
            Self::Topology(e) => write!(f, "{e}"),
            Self::Geometry(e) => write!(f, "{e}"),
            Self::NonFinite => write!(f, "the measure is not a finite number"),
            Self::NoVolume => write!(f, "a sheet or an open shell has no volume"),
        }
    }
}

impl std::error::Error for MeasureError {}

impl From<TopologyError> for MeasureError {
    fn from(e: TopologyError) -> Self {
        Self::Topology(e)
    }
}

impl From<GeometryError> for MeasureError {
    fn from(e: GeometryError) -> Self {
        Self::Geometry(e)
    }
}

type Result<T> = std::result::Result<T, MeasureError>;

impl Body {
    /// The area of a face, in mm², from the integral of its surface's
    /// `|S_u × S_v|` over its loops. Positive for a face whose loops wind the
    /// way its [sense](Face::same_sense) says; a face whose loops wind the
    /// other way has a negative area.
    ///
    /// Where one p-curve of a loop ends away from where the next one starts,
    /// the loop is closed by the straight segment between the two in (u, v). A
    /// step of more than half a domain round a surface that closes on itself is
    /// taken the short way, round the surface.
    ///
    /// What is left is not in the [error](Measure::error): a p-curve may be off
    /// its edge by just less than the tolerance, and then faces that share the
    /// edge do not quite meet. A volume takes such a sliver times its distance
    /// from the origin of the model. For unions, differences and intersections
    /// of two boxes of 1.5 to 36 mm sides that nearly miss, a vertex or an
    /// edge of one near a face or an edge of the other, the largest differences
    /// found from the volume of the exact boxes were, about 1 m from the
    /// origin, 2e-8 mm³ at the default tolerance and 1.5e-4 mm³ at a tolerance
    /// of 2^-10 mm, and within 8 mm of it 5e-10 and 5e-6 mm³. These are the
    /// largest of random samples and not bounds. About 1 m out the errors
    /// returned were up to 7e-10 mm³ for sides of 1.5 to 6 mm and 2.3e-8 mm³
    /// for sides of 9 to 36 mm. It grows with the distance from the origin and,
    /// faster than in proportion, with the tolerance. Areas are off too: for
    /// intersections of two boxes at general angles the largest differences
    /// found in samples, not a bound, were about 4e-8 mm² at a tolerance of
    /// 1e-5 mm and 6e-5 mm² at 2^-10 mm, against returned errors of about
    /// 2e-12 mm². The samples leave out boxes tilted against each other by
    /// about a tolerance over their size, where the boolean itself drops
    /// slivers within tolerance.
    ///
    /// An ordinary oblique cut is off by far more than those boxes. For a
    /// cylinder of radius `r` and height `3r`, cut through its middle by a
    /// plane tilted towards +y, the volume about 1.6 m from the origin was off
    /// by 6e-4 mm³ for `r` = 1 mm and a tilt of 0.3 rad, 1.1e-2 mm³ for `r` =
    /// 10 mm and 45 degrees, and 9e-2 mm³ for `r` = 50 mm and 0.3 rad, all at
    /// the default tolerance, and by 0.16 mm³ for `r` = 1 mm at a tolerance of
    /// 2^-10 mm. Other directions of the tilt give other amounts. The error
    /// returned does not cover it. To measure such a body, copy it with
    /// [`Body::duplicate`], move the copy home with [`Body::transform`] and
    /// measure the copy. That leaves a far smaller difference, which the error
    /// returned may still not cover.
    ///
    /// Fails with [`MeasureError::ErrorNotReached`], carrying the best result,
    /// if no count of points up to [`MeasureOptions::max_points`] reaches the
    /// target error.
    pub fn face_area(&self, face: Handle<Face>, options: &MeasureOptions) -> Result<Measure> {
        options.check()?;
        self.face_measure(face, options, Integrand::Area, &Rules::new())
    }

    /// The contribution of a face to the volume, in mm³: `(1/3) ∫ p · n dA`
    /// over the face, with `p` the point and `n` the outward normal, about the
    /// origin of the model.
    ///
    /// Only the sum over a closed shell is independent of the origin, and it
    /// is the shell's volume. A face on its own, or on an open shell or a
    /// sheet, has a contribution that is not meaningful as a volume, and it
    /// changes with the origin. Positive for a face whose loops wind the way
    /// its [sense](Face::same_sense) says, as for the area: the outward
    /// normal's side is already in the winding. Fails as
    /// [`face_area`](Self::face_area) does.
    pub fn face_volume(&self, face: Handle<Face>, options: &MeasureOptions) -> Result<Measure> {
        options.check()?;
        self.face_measure(
            face,
            options,
            Integrand::Volume(MODEL_ORIGIN),
            &Rules::new(),
        )
    }

    /// The area of a shell: the sum of its faces', each to an equal share of
    /// the target error. A sheet or an open shell has an area too. Returned
    /// or failed as for [`area`](Self::area).
    pub fn shell_area(
        &self,
        shell: Handle<crate::Shell>,
        options: &MeasureOptions,
    ) -> Result<Measure> {
        options.check()?;
        let faces = self.shells.get(shell)?.faces();
        self.sum(faces.iter().copied(), faces.len(), options, Integrand::Area)
    }

    /// The volume of a shell, in mm³: the sum of its faces' contributions,
    /// each to an equal share of the target error. Negative for a shell turned
    /// inside out. Measured about the origin of the model, like
    /// [`face_volume`](Self::face_volume), so that a target shared between
    /// the faces is the same one. Fails with
    /// [`MeasureError::NoVolume`] for a shell of a sheet, or with a free
    /// halfedge. Returned or failed as for [`area`](Self::area).
    pub fn shell_volume(
        &self,
        shell: Handle<crate::Shell>,
        options: &MeasureOptions,
    ) -> Result<Measure> {
        options.check()?;
        let faces = self.shells.get(shell)?.faces();
        if self.kind == BodyKind::Sheet || self.is_open(faces)? {
            return Err(MeasureError::NoVolume);
        }
        self.sum(
            faces.iter().copied(),
            faces.len(),
            options,
            Integrand::Volume(MODEL_ORIGIN),
        )
    }

    /// The volume of a shell, in mm³, as accurately as its sign needs: positive
    /// if its faces point out of it, and negative if they point in, as for a
    /// shell turned inside out or the wall of a cavity.
    /// [`validate_geometry`](Self::validate_geometry) judges a solid by it.
    ///
    /// Both signs are `Ok`, and a result's error is always strictly less than
    /// its size, so `value() < 0.0` is all there is to ask. If the best volume
    /// found is no larger than its error, the sign is not known, and the result
    /// is [`MeasureError::ErrorNotReached`] with that measure. The value is for
    /// its sign only: [`shell_volume`](Self::shell_volume) gives a volume to a
    /// target.
    ///
    /// There is no target to give, because none is right for every shell: a
    /// plate's volume goes to zero with its thickness, however large the plate.
    /// Points are added until the error is at most an eighth of the volume
    /// found, each face being held to an equal share of that, or until the
    /// error is mostly rounding, or there are 128 a piece.
    ///
    /// Unlike [`shell_volume`](Self::shell_volume) it measures about a vertex of
    /// the shell, so that p-curves that are off their edges by less than the
    /// tolerance do not count for more the farther the shell is from the origin
    /// of the model. The error does not cover such p-curves. They cannot turn
    /// the sign of a convex shell, but they can that of a ring much thinner than
    /// it is wide (see `docs/enhancements.md`). The rounding of the coordinates
    /// does grow with that distance and with the length of the shell, and the
    /// error covers it. So the sign of a shell with next to no thickness is not
    /// known: at 1 m that is less than 1e-10 mm, and for a spline face whose
    /// parameter lines all run nearly along its length a few billionths of the
    /// length.
    ///
    /// A rational face with uneven weights can have much of its extent within a
    /// small part of its parameters, where a few points miss it and agree. So
    /// the error here has a part that [`Measure`] does not speak of: how far
    /// each face, at the points taken, is from bounding a solid together with
    /// the cone over its loops, and how much of its loops the points miss. It
    /// is measured in a box turned to fit the shell, in units of its sides, so
    /// that a long thin shell needs no more points than a cube does. That part
    /// is an estimate too. If the weights are far apart, the 128 points can be
    /// too few, and the sign of a good solid not known. How far depends on the
    /// shape: mostly from about a thousand times, and from about a hundred for a
    /// prism with a very long thin base.
    ///
    /// The time goes with the number of pieces that knots cut the faces into,
    /// which for a spline face with knots in both directions is every cell
    /// between them.
    ///
    /// The volume means nothing for a body that fails
    /// [`validate`](Self::validate) or the other checks of
    /// [`validate_geometry`](Self::validate_geometry). Fails as
    /// [`shell_volume`](Self::shell_volume) does otherwise.
    pub fn signed_shell_volume(&self, shell: Handle<crate::Shell>) -> Result<Measure> {
        let faces = self.shells.get(shell)?.faces();
        if self.kind == BodyKind::Sheet || self.is_open(faces)? {
            return Err(MeasureError::NoVolume);
        }
        let about = match self.halfedges_of(faces)?.first() {
            Some(&halfedge) => {
                let origin = self.halfedges.get(halfedge)?.origin;
                self.vertices.get(origin)?.position
            }
            None => MODEL_ORIGIN,
        };
        let rules = Rules::new();
        let faces = faces
            .iter()
            // Left open where they are: the cone below is over the p-curves.
            .map(|&face| self.face_integral(face, Integrand::Volume(about), false, &rules));
        let mut faces = faces.collect::<Result<Vec<_>>>()?;
        let mut points = Vec::new();
        for face in &faces {
            face.look(&mut points)?;
        }
        let extent = Extent::new(about, &points);
        for face in &mut faces {
            face.double_in(&extent)?;
        }
        loop {
            let sum = total(faces.iter().map(|face| Ok(face.last)), f64::INFINITY)?;
            let target = sum.value.abs() / SIGN_MARGIN;
            let share = target / faces.len() as f64;
            let mut doubled = false;
            if sum.error > target {
                for face in &mut faces {
                    if face.last.error > share
                        && !face.settled
                        && 2 * face.points <= SIGN_MAX_POINTS
                    {
                        face.double_in(&extent)?;
                        doubled = true;
                    }
                }
            }
            if !doubled {
                return with_a_sign(sum);
            }
        }
    }

    /// The area of a body: the sum of its faces', each to an equal share of
    /// the target error. The sum is returned if its error is `<=` the whole
    /// target, even when a face missed its share. Otherwise fails with
    /// [`MeasureError::ErrorNotReached`] carrying the sum of every face's
    /// best, whose error is above the target; a face that cannot be measured
    /// fails the whole.
    pub fn area(&self, options: &MeasureOptions) -> Result<Measure> {
        options.check()?;
        let faces = self.faces.iter().map(|(face, _)| face);
        self.sum(faces, self.faces.len(), options, Integrand::Area)
    }

    /// The volume of a body, in mm³: the sum of its faces' contributions, each
    /// to an equal share of the target error. Fails with
    /// [`MeasureError::NoVolume`] for a sheet or a body with a free halfedge.
    /// Returned or failed as for [`area`](Self::area).
    pub fn volume(&self, options: &MeasureOptions) -> Result<Measure> {
        options.check()?;
        if self.kind == BodyKind::Sheet
            || self
                .halfedges
                .iter()
                .any(|(_, halfedge)| halfedge.parent_loop().is_none())
        {
            return Err(MeasureError::NoVolume);
        }
        let faces = self.faces.iter().map(|(face, _)| face);
        self.sum(
            faces,
            self.faces.len(),
            options,
            Integrand::Volume(MODEL_ORIGIN),
        )
    }

    /// The halfedges in the loops of the faces.
    fn halfedges_of(&self, faces: &[Handle<Face>]) -> Result<Vec<Handle<HalfEdge>>> {
        let mut found = Vec::new();
        for &face in faces {
            let face = self.faces.get(face)?;
            for bound in [face.outer].into_iter().chain(face.inner.iter().copied()) {
                let LoopBoundary::HalfEdges(first) = self.loops.get(bound)?.boundary else {
                    continue;
                };
                let mut at = first;
                loop {
                    found.push(at);
                    at = self.halfedges.get(at)?.next;
                    if at == first {
                        break;
                    }
                }
            }
        }
        Ok(found)
    }

    /// Whether a face in the list has an edge whose other side is free.
    fn is_open(&self, faces: &[Handle<Face>]) -> Result<bool> {
        for halfedge in self.halfedges_of(faces)? {
            let twin = self.halfedges.get(halfedge)?.twin;
            if self.halfedges.get(twin)?.parent_loop().is_none() {
                return Ok(true);
            }
        }
        Ok(false)
    }

    fn sum(
        &self,
        faces: impl Iterator<Item = Handle<Face>>,
        count: usize,
        options: &MeasureOptions,
        integrand: Integrand,
    ) -> Result<Measure> {
        let share = MeasureOptions {
            error: options.error / count.max(1) as f64,
            ..*options
        };
        let rules = Rules::new();
        total(
            faces.map(|face| self.face_measure(face, &share, integrand, &rules)),
            options.error,
        )
    }

    fn face_measure(
        &self,
        face: Handle<Face>,
        options: &MeasureOptions,
        integrand: Integrand,
        rules: &Rules,
    ) -> Result<Measure> {
        let mut integral = self.face_integral(face, integrand, true, rules)?;
        let mut best = Measure::new(0.0, f64::INFINITY);
        while 2 * integral.points <= options.max_points {
            let measure = integral.double()?;
            if measure.error <= options.error {
                return Ok(measure);
            }
            if measure.error < best.error {
                best = measure;
            }
        }
        Err(MeasureError::ErrorNotReached(best))
    }

    fn face_integral<'a>(
        &'a self,
        face: Handle<Face>,
        integrand: Integrand,
        closed: bool,
        rules: &'a Rules,
    ) -> Result<FaceIntegral<'a>> {
        let face = self.faces.get(face)?;
        let plans = [face.outer]
            .into_iter()
            .chain(face.inner.iter().copied())
            .map(|bound| self.plan(bound, face.surface(), closed))
            .collect::<Result<Vec<_>>>()?;
        let sense = match integrand {
            Integrand::Area if !face.same_sense => -1.0,
            _ => 1.0,
        };
        let mut integral = FaceIntegral {
            surface: face.surface(),
            own_point: point_comes_with_derivatives(face.surface()),
            rules,
            plans,
            integrand,
            sense,
            points: FIRST_POINTS,
            last: Measure::new(0.0, f64::INFINITY),
            settled: false,
        };
        integral.last.value = integral.at(rules.of(FIRST_POINTS))?.value;
        Ok(integral)
    }

    /// The pieces of one loop to integrate along, and, if it is to be
    /// `closed`, the steps between them.
    fn plan<'a>(
        &'a self,
        bound: Handle<Loop>,
        surface: &dyn Surface,
        closed: bool,
    ) -> Result<LoopPlan<'a>> {
        let LoopBoundary::HalfEdges(first) = self.loops.get(bound)?.boundary else {
            return Ok(LoopPlan::default());
        };
        let (u_breaks, v_breaks) = (surface.u_breaks(), surface.v_breaks());
        let mut plan = LoopPlan::default();
        let mut at = first;
        loop {
            let halfedge = self.halfedges.get(at)?;
            if let Some(marker) = halfedge.collapsed_side() {
                let forward = !marker.is_reversed();
                let path = Piece::new(marker.pcurve(), forward, &u_breaks, &v_breaks)?;
                plan.pieces.push(path);
            }
            let pcurve = halfedge.pcurve().ok_or(TopologyError::FreeHalfEdge)?;
            let forward = self.edges.get(halfedge.edge)?.halfedge == at;
            let side = Piece::new(pcurve, forward, &u_breaks, &v_breaks)?;
            if at == first {
                plan.origin = side.start()?.u;
            }
            plan.pieces.push(side);
            at = halfedge.next;
            if at == first {
                break;
            }
        }
        if closed {
            plan.joins = joins(surface, &plan.pieces)?;
        }
        Ok(plan)
    }
}

/// The measure, if it is strictly larger than its error, so that the exact value
/// has its sign.
fn with_a_sign(measure: Measure) -> Result<Measure> {
    if measure.value.abs() > measure.error {
        Ok(measure)
    } else {
        Err(MeasureError::ErrorNotReached(measure))
    }
}

/// The integral over a face, at one count of points per piece after another.
struct FaceIntegral<'a> {
    surface: &'a dyn Surface,
    /// [`point_comes_with_derivatives`] of the surface.
    own_point: bool,
    rules: &'a Rules,
    plans: Vec<LoopPlan<'a>>,
    integrand: Integrand,
    sense: f64,
    /// The count that gave `last`.
    points: usize,
    last: Measure,
    /// Whether the last doubling changed no more than rounding can, so that
    /// another would not lower the error.
    settled: bool,
}

impl FaceIntegral<'_> {
    fn at(&self, rule: &Rule) -> Result<Sum> {
        let mut sum = Sum::default();
        for plan in &self.plans {
            let on = |u, v| self.integrand.at(self.surface, self.own_point, u, v);
            sum.add(plan.integrate(self.surface, self.rules, rule, on)?, 1.0);
        }
        sum.value *= self.sense;
        Ok(sum)
    }

    /// The measure with twice the points, whose error is the change from the
    /// last count and a bound on rounding.
    fn double(&mut self) -> Result<Measure> {
        let rule = self.rules.of(2 * self.points);
        let sum = self.at(rule)?;
        self.take(rule, sum, 0.0)
    }

    /// The same for the sign of a shell, whose error also counts how far the
    /// face is from closing up with the cone over its loops, and how much of
    /// the loops the points miss. The two together bound a solid, however the
    /// face bends, so [`Moments::skew`] of both is zero but for what the points
    /// miss.
    fn double_in(&mut self, shell: &Extent) -> Result<()> {
        let rule = self.rules.of(2 * self.points);
        let (mut seen, mut missed) = (Seen::default(), 0.0);
        for plan in &self.plans {
            let on = |u, v| shell.at(self.surface, u, v);
            seen.add(plan.integrate(self.surface, self.rules, rule, on)?, 1.0);
            missed += plan.close(self.surface, rule, shell, &mut seen.moments)?;
        }
        let Seen { sum, moments } = seen;
        let unseen = moments.skew() + missed * shell.volume();
        self.take(rule, sum, unseen)?;
        self.settled &= unseen <= rule.roundoff() * shell.steepness() * moments.size;
        Ok(())
    }

    /// Makes `sum` the last measure, with this much more in its error.
    fn take(&mut self, rule: &Rule, sum: Sum, more: f64) -> Result<Measure> {
        let rounding =
            rule.roundoff() * sum.absolute + EVALUATION_ROUNDOFFS * UNIT_ROUNDOFF * sum.reach;
        let change = (sum.value - self.last.value).abs();
        let error = change + more + rounding;
        if !sum.value.is_finite() || !error.is_finite() {
            return Err(MeasureError::NonFinite);
        }
        self.points = rule.nodes.len();
        self.last = Measure::new(sum.value, error);
        self.settled = change <= rounding;
        Ok(self.last)
    }

    /// Adds some of the points that the integral can look at: three on each piece
    /// of the loops, and from each of them two in every part of its inner
    /// integral, unless the piece is at one `v` and has none.
    fn look(&self, points: &mut Vec<Point3>) -> Result<()> {
        let u_breaks = self.surface.u_breaks();
        let mut add = |u, v| -> Result<()> {
            let (u, v) = clamp(self.surface, u, v);
            points.push(self.surface.evaluate(u, v)?);
            Ok(())
        };
        for plan in &self.plans {
            for piece in &plan.pieces {
                for &(from, to) in &piece.ranges {
                    let on = |part: f64| piece.pcurve.evaluate(from + part * (to - from));
                    let on = [on(0.0)?, on(LOOKS[0])?, on(LOOKS[1])?];
                    let level = on.iter().all(|at| at.v == on[0].v);
                    for at in on {
                        add(at.u, at.v)?;
                        if level {
                            continue;
                        }
                        for (from, to) in plan.spans(&u_breaks, at.u) {
                            for part in LOOKS {
                                add(from + part * (to - from), at.v)?;
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }
}

/// The sum of the faces' measures. A face that misses its share adds its best;
/// the sum is returned if its error is `<=` the whole `target`, and is
/// otherwise [`MeasureError::ErrorNotReached`]. Any other error fails the
/// whole at once.
fn total(faces: impl Iterator<Item = Result<Measure>>, target: f64) -> Result<Measure> {
    let mut total = Measure::new(0.0, 0.0);
    let mut missed = false;
    for measured in faces {
        let measured = match measured {
            Ok(measured) => measured,
            Err(MeasureError::ErrorNotReached(best)) => {
                missed = true;
                best
            }
            Err(other) => return Err(other),
        };
        total = total.plus(measured);
    }
    if !total.value.is_finite() || !total.error.is_finite() {
        Err(MeasureError::NonFinite)
    } else if missed && total.error > target {
        Err(MeasureError::ErrorNotReached(total))
    } else {
        Ok(total)
    }
}

/// What is integrated over a face.
#[derive(Clone, Copy)]
enum Integrand {
    /// `|S_u × S_v|`.
    Area,
    /// `(S - p) · (S_u × S_v) / 3`, about this point `p`.
    Volume(Point3),
}

impl Integrand {
    fn at(self, surface: &dyn Surface, own_point: bool, u: f64, v: f64) -> Result<Sum> {
        let Some((point, normal)) = normal_at(surface, u, v)? else {
            return Ok(Sum::default());
        };
        Ok(match self {
            Self::Area => Sum {
                value: normal.length(),
                absolute: normal.length(),
                reach: 0.0,
            },
            Self::Volume(about) => {
                let point = if own_point {
                    point
                } else {
                    surface.evaluate(u, v)?
                };
                Sum::volume(point, normal, about)
            }
        })
    }
}

/// Whether the point that comes with the surface's derivatives is the very one
/// that [`Surface::evaluate`] gives, as it is for the shapes of `geometry`,
/// whose derivatives start by evaluating. Another surface is asked for both.
fn point_comes_with_derivatives(surface: &dyn Surface) -> bool {
    let any = surface.as_any();
    any.is::<Plane>()
        || any.is::<Cylinder>()
        || any.is::<Cone>()
        || any.is::<Sphere>()
        || any.is::<Torus>()
}

/// The surface's point as its derivatives give it, and `S_u × S_v`.
fn normal_at(surface: &dyn Surface, u: f64, v: f64) -> Result<Option<(Point3, Vector3)>> {
    let on = surface.derivatives(u, v, 1)?;
    Ok(match (on.get(1, 0), on.get(0, 1)) {
        (Some(du), Some(dv)) => Some((on.point(), du.cross(dv))),
        _ => None,
    })
}

/// What a [`Rule`] adds up.
trait Terms: Default {
    fn add(&mut self, other: Self, weight: f64);
}

/// The value of an integral and the sum of the magnitudes of its terms, from
/// which rounding is bounded.
#[derive(Clone, Copy, Default)]
struct Sum {
    value: f64,
    absolute: f64,
    /// The magnitude of the terms with the position taken from the model's
    /// origin: the size of what evaluating the surface rounds.
    reach: f64,
}

impl Sum {
    /// The term of a volume about this point.
    fn volume(p: Point3, normal: Vector3, about: Point3) -> Self {
        let from = p - about;
        let terms = [from.x * normal.x, from.y * normal.y, from.z * normal.z];
        Self {
            value: terms.iter().sum::<f64>() / 3.0,
            absolute: terms.iter().map(|t| t.abs()).sum::<f64>() / 3.0,
            reach: (p.x.abs() * normal.x.abs()
                + p.y.abs() * normal.y.abs()
                + p.z.abs() * normal.z.abs())
                / 3.0,
        }
    }
}

impl Terms for Sum {
    fn add(&mut self, other: Self, weight: f64) {
        self.value += weight * other.value;
        self.absolute += weight.abs() * other.absolute;
        self.reach += weight.abs() * other.reach;
    }
}

/// The volume of what the points see of a face, with the moments that show
/// whether they see all of it.
#[derive(Default)]
struct Seen {
    sum: Sum,
    moments: Moments,
}

impl Terms for Seen {
    fn add(&mut self, other: Self, weight: f64) {
        self.sum.add(other.sum, weight);
        self.moments.add(other.moments, weight);
    }
}

/// A box about a shell, turned to fit it: as long, as wide and as thick as some
/// points of the shell show it to be.
///
/// The moments of a shell are taken along its axes, in units of its sides. A
/// long thin shell then counts as a cube does. Along the axes of the model its
/// length would count in every one of them, and with it the rounding of its
/// coordinates, which is many times its volume. The skew of a part that is
/// missed is at least √6 times its volume along any axes and in any units, if
/// the part is flat.
struct Extent {
    about: Point3,
    /// Longest first. None is less than the rounding of a point.
    sides: [f64; 3],
    /// Each axis over its side, for the coordinates of a step.
    steps: [Vector3; 3],
    /// Each axis times its side, for those of an area.
    areas: [Vector3; 3],
}

impl Extent {
    /// From `about` the first axis is towards the farthest point, the second
    /// towards the one farthest from the first axis.
    fn new(about: Point3, points: &[Point3]) -> Self {
        let mut from: Vec<_> = points.iter().map(|&p| p - about).collect();
        let reach = from.iter().map(|p| p.length()).fold(0.0, f64::max);
        let least = UNIT_ROUNDOFF * (reach + (about - MODEL_ORIGIN).length());
        let least = if least > 0.0 { least } else { 1.0 };
        let model = [(1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)];
        from.extend(model.map(|(x, y, z)| Vector3::new(x, y, z) * least));
        let mut farthest = || {
            let far = from.iter().copied().fold(Vector3::ZERO, |far, p| {
                if p.length() > far.length() { p } else { far }
            });
            let axis = far * (1.0 / far.length());
            for p in &mut from {
                *p = *p - axis * axis.dot(*p);
            }
            (axis, far.length())
        };
        let (first, long) = farthest();
        let (second, wide) = farthest();
        // Once more, since what is left of a long vector is mostly rounding.
        let second = second - first * first.dot(second);
        let second = second * (1.0 / second.length());
        let third = first.cross(second);
        let thick = from.iter().map(|p| third.dot(*p).abs()).fold(0.0, f64::max);
        Self {
            about,
            sides: [long, wide, thick],
            steps: [
                first * (1.0 / long),
                second * (1.0 / wide),
                third * (1.0 / thick),
            ],
            areas: [first * long, second * wide, third * thick],
        }
    }

    fn volume(&self) -> f64 {
        self.sides.iter().product()
    }

    /// A step between two points, in units of the sides.
    fn step(&self, v: Vector3) -> Vector3 {
        let [x, y, z] = self.steps;
        Vector3::new(x.dot(v), y.dot(v), z.dot(v))
    }

    /// An area across the sides, so that its dot product with a step is as it
    /// was.
    fn area(&self, n: Vector3) -> Vector3 {
        let [x, y, z] = self.areas;
        Vector3::new(x.dot(n), y.dot(n), z.dot(n))
    }

    fn at(&self, surface: &dyn Surface, u: f64, v: f64) -> Result<Seen> {
        let Some((p, normal)) = normal_at(surface, u, v)? else {
            return Ok(Seen::default());
        };
        Ok(Seen {
            sum: Sum::volume(p, normal, self.about),
            moments: Moments::of(self.step(p - self.about), self.area(normal)),
        })
    }

    /// How far a point is from the origin of the model or along the shell, over
    /// the least side: how many times the rounding of a coordinate counts for
    /// more in units of the sides.
    fn steepness(&self) -> f64 {
        ((self.about - MODEL_ORIGIN).length() + self.sides[0]) / self.sides[2]
    }
}

/// The integrals of `x n`, `y n` and `z n` over a surface, for its points
/// `(x, y, z)` from some origin and its normals `n`.
#[derive(Clone, Copy)]
struct Moments {
    rows: [Vector3; 3],
    /// The integral of `|(x, y, z)| |n|`, from which rounding is bounded.
    size: f64,
}

impl Default for Moments {
    fn default() -> Self {
        Self {
            rows: [Vector3::ZERO; 3],
            size: 0.0,
        }
    }
}

impl Moments {
    fn of(p: Vector3, n: Vector3) -> Self {
        Self {
            rows: [n * p.x, n * p.y, n * p.z],
            size: p.length() * n.length(),
        }
    }

    fn add(&mut self, other: Self, weight: f64) {
        for (row, more) in self.rows.iter_mut().zip(other.rows) {
            *row = *row + more * weight;
        }
        self.size += weight.abs() * other.size;
    }

    /// How far these are from the moments of a closed surface. Those are its
    /// volume three times on the diagonal, being its volume measured along
    /// each axis, and zero elsewhere.
    fn skew(&self) -> f64 {
        let [x, y, z] = self.rows;
        let volume = (x.x + y.y + z.z) / 3.0;
        let off = [
            x - Vector3::new(volume, 0.0, 0.0),
            y - Vector3::new(0.0, volume, 0.0),
            z - Vector3::new(0.0, 0.0, volume),
        ];
        off.iter().map(|row| row.dot(*row)).sum::<f64>().sqrt()
    }
}

#[derive(Default)]
struct LoopPlan<'a> {
    /// The `u` that each inner integral starts from.
    origin: f64,
    pieces: Vec<Piece<'a>>,
    joins: Vec<Join>,
}

impl LoopPlan<'_> {
    /// The integral of `on(u, v)` over what the loop goes round.
    fn integrate<T: Terms>(
        &self,
        surface: &dyn Surface,
        rules: &Rules,
        rule: &Rule,
        on: impl Fn(f64, f64) -> Result<T>,
    ) -> Result<T> {
        let u_breaks = surface.u_breaks();
        let mut total = T::default();
        for piece in &self.pieces {
            for &(from, to) in &piece.ranges {
                let part = rule.integrate(from, to, |t| {
                    let dv = piece.pcurve.derivatives(t, 1)?.get(1).map_or(0.0, |d| d.v);
                    if dv == 0.0 {
                        return Ok(T::default());
                    }
                    let at = piece.pcurve.evaluate(t)?;
                    let (u, v) = clamp(surface, at.u, at.v);
                    let along = |s| {
                        let (s, v) = clamp(surface, s, v);
                        on(s, v)
                    };
                    let inner = self.inner(&u_breaks, rule, along, u)?;
                    let mut sum = T::default();
                    sum.add(inner, piece.sign * dv);
                    Ok(sum)
                })?;
                total.add(part, 1.0);
            }
        }
        for join in &self.joins {
            let tiny =
                |step: f64, domain: ParameterRange| step.abs() <= ROUNDING_STEP * domain.length();
            let rounding =
                tiny(join.step.u, surface.u_domain()) && tiny(join.step.v, surface.v_domain());
            let across = if rounding { rules.of(2) } else { rule };
            // Where the surface breaks along the way of an inner integral,
            // which ends outside the domain if the step goes round.
            let round_breaks = levels(surface.u_domain(), &u_breaks, join.turn.u);
            for &(from, to) in &join.ranges {
                let part = across.integrate(from, to, |t| {
                    let at = join.at(t);
                    // `u` is left past the domain, so that `F` goes on from
                    // where it was; the surface is taken a turn back.
                    let v = round(at.v, surface.v_domain(), join.turn.v);
                    let along = |s| {
                        let s = round(s, surface.u_domain(), join.turn.u);
                        let (s, v) = clamp(surface, s, v);
                        on(s, v)
                    };
                    let inner = self.inner(&round_breaks, rule, along, at.u)?;
                    let mut sum = T::default();
                    sum.add(inner, join.step.v);
                    Ok(sum)
                })?;
                total.add(part, 1.0);
            }
        }
        Ok(total)
    }

    /// Adds the moments of the cone from the shell's vertex over the loop, on
    /// the side that closes the face: `-p (p × dp) / 3` along it, for `p` its
    /// points from there.
    ///
    /// Returns how much of the loop the points miss, in units of the shell's
    /// sides: a length `d` of that has about `d` times the box's volume of the
    /// cone. On a piece it is `d = |b - a - ∑ dp|`, from its start `a` to its
    /// end `b`. It counts for `d² / (d + ∑ |dp|)`: for all of itself where the
    /// points see next to nothing of the piece, and for little where they see
    /// most of it, since there the moments show what is missed. For next to
    /// nothing where it is only rounding.
    fn close(
        &self,
        surface: &dyn Surface,
        rule: &Rule,
        shell: &Extent,
        moments: &mut Moments,
    ) -> Result<f64> {
        let volume = shell.volume();
        let mut missed = 0.0;
        for piece in &self.pieces {
            let point = |t: f64| -> Result<Vector3> {
                let at = piece.pcurve.evaluate(t)?;
                let (u, v) = clamp(surface, at.u, at.v);
                Ok(shell.step(surface.evaluate(u, v)? - shell.about))
            };
            for &(from, to) in &piece.ranges {
                let (mut left, mut seen) = (point(to)? - point(from)?, 0.0);
                for (t, weight) in rule.over(from, to) {
                    let along = piece.pcurve.derivatives(t, 1)?;
                    let (u, v) = clamp(surface, along.point().u, along.point().v);
                    let on = surface.derivatives(u, v, 1)?;
                    if let (Some(along), Some(du), Some(dv)) =
                        (along.get(1), on.get(1, 0), on.get(0, 1))
                    {
                        let step = shell.step((du * along.u + dv * along.v) * weight);
                        left = left - step;
                        seen += step.length();
                        let p = shell.step(on.point() - shell.about);
                        let mut cone = Moments::of(p, p.cross(step) * volume);
                        cone.size = p.length() * step.length() * volume;
                        moments.add(cone, -piece.sign / 3.0);
                    }
                }
                let left = left.length();
                if left > 0.0 {
                    missed += left * left / (left + seen);
                }
            }
        }
        Ok(missed)
    }

    /// The integral of `on` along `u` from the loop's origin to `u`, split at
    /// the surface's breaks in between.
    fn inner<T: Terms>(
        &self,
        u_breaks: &[f64],
        rule: &Rule,
        on: impl Fn(f64) -> Result<T>,
        u: f64,
    ) -> Result<T> {
        let direction = if u >= self.origin { 1.0 } else { -1.0 };
        let mut total = T::default();
        for (from, to) in self.spans(u_breaks, u) {
            let part = rule.integrate(from, to, &on)?;
            total.add(part, direction);
        }
        Ok(total)
    }

    /// The way from the loop's origin and `u`, the lesser first, in the parts
    /// that the surface's breaks between them cut it into.
    fn spans(&self, u_breaks: &[f64], u: f64) -> impl Iterator<Item = (f64, f64)> {
        let (low, high) = (self.origin.min(u), self.origin.max(u));
        let inside = u_breaks.iter().copied();
        let ends = inside.filter(move |&b| b > low && b < high).chain([high]);
        ends.scan(low, |from, to| Some((std::mem::replace(from, to), to)))
    }
}

/// One side of a loop: a p-curve or a marker's path, split where it breaks and
/// where it crosses a `u` or a `v` break of the surface. `F` bends at both.
struct Piece<'a> {
    pcurve: &'a (dyn Curve2 + Send + Sync),
    /// `-1` for a halfedge running against the p-curve's parameter.
    sign: f64,
    ranges: Vec<(f64, f64)>,
}

impl<'a> Piece<'a> {
    fn new(
        pcurve: &'a (dyn Curve2 + Send + Sync),
        forward: bool,
        u_breaks: &[f64],
        v_breaks: &[f64],
    ) -> Result<Self> {
        let domain = pcurve.domain();
        let mut cuts = vec![domain.start()];
        cuts.extend(
            pcurve
                .breaks()
                .into_iter()
                .filter(|&t| t > domain.start() && t < domain.end()),
        );
        cuts.push(domain.end());
        let mut ranges = Vec::new();
        for pair in cuts.windows(2) {
            let mut at = vec![pair[0]];
            at.extend(crossings(pcurve, pair[0], pair[1], u_breaks, |p| p.u)?);
            at.extend(crossings(pcurve, pair[0], pair[1], v_breaks, |p| p.v)?);
            at.push(pair[1]);
            at.sort_by(f64::total_cmp);
            ranges.extend(at.windows(2).filter(|w| w[1] > w[0]).map(|w| (w[0], w[1])));
        }
        Ok(Self {
            pcurve,
            sign: if forward { 1.0 } else { -1.0 },
            ranges,
        })
    }

    /// Where a halfedge on this piece starts in (u, v).
    fn start(&self) -> Result<Point2> {
        let domain = self.pcurve.domain();
        let at = if self.sign > 0.0 {
            domain.start()
        } else {
            domain.end()
        };
        Ok(self.pcurve.evaluate(at)?)
    }

    /// Where it ends.
    fn end(&self) -> Result<Point2> {
        let domain = self.pcurve.domain();
        let at = if self.sign > 0.0 {
            domain.end()
        } else {
            domain.start()
        };
        Ok(self.pcurve.evaluate(at)?)
    }
}

/// The straight segment from where one piece of a loop ends to where the next
/// one starts, split like a piece where it crosses a break of the surface.
struct Join {
    from: Point2,
    step: Vector2,
    /// The whole turn that was taken off the step in each parameter, or zero.
    turn: Vector2,
    /// Of the parameter that is 0 at `from` and 1 a whole `step` on.
    ranges: Vec<(f64, f64)>,
}

impl Join {
    fn at(&self, t: f64) -> Point2 {
        Point2::new(self.from.u + t * self.step.u, self.from.v + t * self.step.v)
    }
}

/// The joins of a loop that add to an integral `F dv`: those that step in `v`.
///
/// A step of more than half a domain that the surface is closed round in goes
/// round the surface, so what is integrated is what is left of it after a whole
/// turn, from where the first piece ends.
fn joins(surface: &dyn Surface, pieces: &[Piece<'_>]) -> Result<Vec<Join>> {
    let (u_breaks, v_breaks) = (surface.u_breaks(), surface.v_breaks());
    let (ud, vd) = (surface.u_domain(), surface.v_domain());
    let mut joins = Vec::new();
    for (piece, next) in pieces.iter().zip(pieces.iter().cycle().skip(1)) {
        let (from, to) = (piece.end()?, next.start()?);
        // Along the middle of the other domain: at the join the surface may be
        // collapsed, where every two places are one.
        let (u, v) = (middle(ud), middle(vd));
        let (du, turn_u) = short_way(to.u - from.u, ud, |u| surface.evaluate(u, v))?;
        let (dv, turn_v) = short_way(to.v - from.v, vd, |v| surface.evaluate(u, v))?;
        let (step, turn) = (Vector2::new(du, dv), Vector2::new(turn_u, turn_v));
        if step.v == 0.0 {
            continue;
        }
        let mut cuts = vec![0.0, 1.0];
        for (breaks, domain, start, step, turn) in [
            (&u_breaks, ud, from.u, step.u, turn.u),
            (&v_breaks, vd, from.v, step.v, turn.v),
        ] {
            let at = levels(domain, breaks, turn).into_iter();
            let at = at.map(|level| (level - start) / step);
            cuts.extend(at.filter(|&t| t > 0.0 && t < 1.0));
        }
        cuts.sort_by(f64::total_cmp);
        let parts = cuts.windows(2).filter(|w| w[1] > w[0]);
        let ranges = parts.map(|w| (w[0], w[1])).collect();
        joins.push(Join {
            from,
            step,
            turn,
            ranges,
        });
    }
    Ok(joins)
}

/// The ends of the `domain` and the breaks, in order, and each a `turn` to
/// either side.
fn levels(domain: ParameterRange, breaks: &[f64], turn: f64) -> Vec<f64> {
    let ends = [domain.start(), domain.end()];
    let all = ends.into_iter().chain(breaks.iter().copied());
    let mut found: Vec<f64> = all.flat_map(|x| [x - turn, x, x + turn]).collect();
    found.sort_by(f64::total_cmp);
    found.dedup();
    found
}

fn middle(domain: ParameterRange) -> f64 {
    domain.start() + 0.5 * domain.length()
}

/// `x` brought back into the `domain` by a `turn`, if there is one.
fn round(x: f64, domain: ParameterRange, turn: f64) -> f64 {
    if x > domain.end() {
        x - turn
    } else if x < domain.start() {
        x + turn
    } else {
        x
    }
}

/// A step in one parameter, less a whole turn if it is more than half of the
/// `domain` and the surface is closed round in that parameter. `at` is the
/// surface along it. Also returns the turn taken off, or zero.
fn short_way(
    step: f64,
    domain: ParameterRange,
    at: impl Fn(f64) -> std::result::Result<Point3, GeometryError>,
) -> Result<(f64, f64)> {
    let length = domain.length();
    if step.abs() <= 0.5 * length {
        return Ok((step, 0.0));
    }
    let start = at(domain.start())?;
    let apart = (at(domain.end())? - start).length();
    let across = (at(middle(domain))? - start).length();
    Ok(if apart <= CLOSED_ROUND * across {
        (step - length * (step / length).round(), length)
    } else {
        (step, 0.0)
    })
}

/// The parameters in `[from, to]` where a coordinate of the p-curve, taken by
/// `pick`, crosses one of the `breaks` or is on it. They are
/// looked for in 16 equal steps: by bisection in each whose ends are on
/// opposite sides, at each end that is exactly on the break, and on both sides
/// of a turn that is past the break. A turn on the break is not a crossing.
/// Of two turns inside one step at most one is found, so crossings beside them
/// can be missed. A p-curve on the break at every end is taken to lie along it,
/// and is not cut. `[from, to]` has no break of the p-curve inside it.
///
/// A spline is also asked for its own crossings, which miss none. Each of those
/// takes the place of what the steps found for the same break beside it.
fn crossings(
    pcurve: &dyn Curve2,
    from: f64,
    to: f64,
    breaks: &[f64],
    pick: fn(&Point2) -> f64,
) -> Result<Vec<f64>> {
    const STEPS: usize = 16;
    let mut found = Vec::new();
    if breaks.is_empty() {
        return Ok(found);
    }
    let spline = pcurve.as_any().downcast_ref::<NurbsCurve2>();
    let beside = 1e-9 * (to - from);
    let along = |t: f64| -> Result<f64> { Ok(pick(&pcurve.evaluate(t)?)) };
    let slope = |t: f64| -> Result<f64> {
        let side = if t < to { Side::After } else { Side::Before };
        let derivatives = pcurve.derivatives_from(t, 1, side)?;
        let slope = derivatives.get(1);
        Ok(slope.map_or(0.0, |d| pick(&Point2::new(d.u, d.v))))
    };
    let mut ends = Vec::with_capacity(STEPS + 1);
    for step in 0..STEPS {
        let t = from + (to - from) * step as f64 / STEPS as f64;
        ends.push((t, along(t)?, slope(t)?));
    }
    // Not by the formula, which rounding can take past the domain.
    ends.push((to, along(to)?, slope(to)?));
    let mut turns = Vec::with_capacity(STEPS);
    for pair in ends.windows(2) {
        let [(a, _, before), (b, _, after)] = [pair[0], pair[1]];
        turns.push(turn([a, b], [before, after], slope)?);
    }
    for &level in breaks {
        let own = spline.map(|s| spline_crossings(s, [from, to], level, pick));
        let own = own.unwrap_or_default();
        let before = found.len();
        if ends.iter().any(|&(_, at, _)| at - level != 0.0) {
            let crossing = |a: f64, b: f64, fa: f64| -> Result<f64> {
                let (lo, hi) = bisect(a, b, |t| Ok((along(t)? - level) * fa > 0.0))?;
                Ok(0.5 * (lo + hi))
            };
            for (pair, turn) in ends.windows(2).zip(&turns) {
                let [(a, fa), (b, fb)] = [pair[0], pair[1]].map(|(t, at, _)| (t, at - level));
                if fa * fb < 0.0 {
                    found.push(crossing(a, b, fa)?);
                } else if let Some(m) = *turn {
                    let fm = along(m)? - level;
                    if fa * fm < 0.0 {
                        found.push(crossing(a, m, fa)?);
                    }
                    if fm * fb < 0.0 {
                        found.push(crossing(m, b, fm)?);
                    }
                }
                if fb == 0.0 {
                    found.push(b);
                }
            }
        }
        let stepped = found.split_off(before);
        let apart = |t: &f64| own.iter().all(|o| (o - t).abs() > beside);
        found.extend(stepped.into_iter().filter(apart));
        found.extend(own);
    }
    Ok(found)
}

/// Where in `[a, b]` a slope changes sign, which is `before` at `a` and `after`
/// at `b`. A step that is level at one end can still have a turn inside it, and
/// if it has none the turn is that end. One level at both is taken to have none.
fn turn(
    [a, b]: [f64; 2],
    [before, after]: [f64; 2],
    slope: impl Fn(f64) -> Result<f64>,
) -> Result<Option<f64>> {
    let first = if after == 0.0 { before } else { -after };
    if first == 0.0 || before * after > 0.0 {
        return Ok(None);
    }
    let (_, at) = bisect(a, b, |t| Ok(slope(t)? * first > 0.0))?;
    Ok(Some(at))
}

/// The ends of an interval in `[a, b]` as short as rounding allows, with
/// `is_first` true at the one and false at the other, if it is so at `a` and
/// at `b`.
fn bisect(a: f64, b: f64, is_first: impl Fn(f64) -> Result<bool>) -> Result<(f64, f64)> {
    let (mut lo, mut hi) = (a, b);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if is_first(mid)? {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Ok((lo, hi))
}

/// The point clamped into the surface's domain: rounding can put the end of a
/// p-curve a few ulps outside it.
fn clamp(surface: &dyn Surface, u: f64, v: f64) -> (f64, f64) {
    let (ud, vd) = (surface.u_domain(), surface.v_domain());
    (u.clamp(ud.start(), ud.end()), v.clamp(vd.start(), vd.end()))
}

/// A Gauss-Legendre rule on `[-1, 1]`.
struct Rule {
    nodes: Vec<f64>,
    weights: Vec<f64>,
}

/// The rules that one measure has made, so that each is made once. A count of
/// points is a power of two, and is kept at its exponent.
struct Rules([OnceCell<Rule>; usize::BITS as usize]);

impl Rules {
    fn new() -> Self {
        Self([const { OnceCell::new() }; usize::BITS as usize])
    }

    fn of(&self, points: usize) -> &Rule {
        self.0[points.trailing_zeros() as usize].get_or_init(|| Rule::new(points))
    }
}

impl Rule {
    fn new(points: usize) -> Self {
        let n = points as f64;
        let mut nodes = Vec::with_capacity(points);
        let mut weights = Vec::with_capacity(points);
        for i in 0..points {
            let mut x = (std::f64::consts::PI * (i as f64 + 0.75) / (n + 0.5)).cos();
            let mut derivative = 1.0;
            for _ in 0..100 {
                let (mut previous, mut current) = (1.0, x);
                for k in 2..=points {
                    let k = k as f64;
                    (previous, current) = (
                        current,
                        ((2.0 * k - 1.0) * x * current - (k - 1.0) * previous) / k,
                    );
                }
                derivative = n * (x * current - previous) / (x * x - 1.0);
                let step = current / derivative;
                x -= step;
                if step.abs() < 1e-16 {
                    break;
                }
            }
            nodes.push(x);
            weights.push(2.0 / ((1.0 - x * x) * derivative * derivative));
        }
        Self { nodes, weights }
    }

    /// The relative rounding of a sum over a rule, or over one inside another.
    fn roundoff(&self) -> f64 {
        (2 * self.nodes.len() + 32) as f64 * UNIT_ROUNDOFF
    }

    /// The points and weights between two parameters.
    fn over(&self, from: f64, to: f64) -> impl Iterator<Item = (f64, f64)> {
        let (middle, half) = (0.5 * (from + to), 0.5 * (to - from));
        let both = self.nodes.iter().zip(&self.weights);
        both.map(move |(x, w)| (middle + half * x, w * half))
    }

    fn integrate<T: Terms>(
        &self,
        from: f64,
        to: f64,
        mut f: impl FnMut(f64) -> Result<T>,
    ) -> Result<T> {
        let mut total = T::default();
        for (t, weight) in self.over(from, to) {
            total.add(f(t)?, weight);
        }
        Ok(total)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use geometry::{Cone, Cylinder, Frame, Plane, Sphere, Torus};
    use numeric::Tolerance;
    use nurbs::{KnotVector, NurbsSurface};
    use std::f64::consts::TAU;

    fn missed(value: f64, error: f64) -> Result<Measure> {
        Err(MeasureError::ErrorNotReached(Measure::new(value, error)))
    }

    #[test]
    fn a_sum_that_overflows_is_not_finite() {
        let big = Ok(Measure::new(f64::MAX, 1.0));
        assert_eq!(
            total([big, big].into_iter(), 1.0),
            Err(MeasureError::NonFinite)
        );
        let wide = Ok(Measure::new(1.0, f64::MAX));
        assert_eq!(
            total([wide, wide].into_iter(), 1.0),
            Err(MeasureError::NonFinite)
        );
        let far = missed(f64::MAX, 1.0);
        assert_eq!(
            total([far, far].into_iter(), 1.0),
            Err(MeasureError::NonFinite)
        );
    }

    #[test]
    fn a_face_that_fails_after_one_that_missed_fails_the_whole() {
        for other in [
            MeasureError::Topology(TopologyError::StaleHandle),
            MeasureError::Geometry(GeometryError::UnsupportedDerivativeOrder {
                requested: 3,
                max: 2,
            }),
            MeasureError::NonFinite,
        ] {
            let faces = [missed(1.0, 1.0), Err(other), Ok(Measure::new(1.0, 0.0))];
            assert_eq!(total(faces.into_iter(), 1.0), Err(other));
        }
    }

    #[test]
    fn a_sign_needs_more_than_the_error() {
        for sign in [1.0, -1.0] {
            let of = |size: f64| Measure::new(sign * size, 0.5);
            for undecided in [0.0, 0.5_f64.next_down(), 0.5] {
                let measure = of(undecided);
                let missed = MeasureError::ErrorNotReached(measure);
                assert_eq!(with_a_sign(measure), Err(missed));
            }
            let over = of(0.5_f64.next_up());
            assert_eq!(with_a_sign(over), Ok(over));
        }
        let nothing = Measure::new(0.0, 0.0);
        let missed = MeasureError::ErrorNotReached(nothing);
        assert_eq!(with_a_sign(nothing), Err(missed));
    }

    #[test]
    fn a_rule_kept_is_the_rule_made_afresh() {
        let rules = Rules::new();
        for power in 1..=10 {
            let points = 1 << power;
            let (kept, fresh) = (rules.of(points), Rule::new(points));
            let bits = |values: &[f64]| values.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
            assert_eq!(bits(&kept.nodes), bits(&fresh.nodes), "{points}");
            assert_eq!(bits(&kept.weights), bits(&fresh.weights), "{points}");
            assert!(std::ptr::eq(kept, rules.of(points)), "{points}");
        }
    }

    /// The breaks of the surface between the origin and `u` cut the way; one at
    /// either end of it, or past it, does not.
    #[test]
    fn a_way_is_cut_at_the_breaks_strictly_inside_it() {
        let plan = LoopPlan {
            origin: 1.0,
            ..LoopPlan::default()
        };
        let (under, over) = (1.0_f64.next_down(), 1.0_f64.next_up());
        let (short, long) = (3.0_f64.next_down(), 3.0_f64.next_up());
        let breaks = [under, 1.0, over, 2.0, short, 3.0, long];
        let spans = |u| plan.spans(&breaks, u).collect::<Vec<_>>();
        let inside = [(1.0, over), (over, 2.0), (2.0, short), (short, 3.0)];
        assert_eq!(spans(3.0), inside);
        assert_eq!(spans(1.0), [(1.0, 1.0)]);
        assert_eq!(spans(over), [(1.0, over)]);
        assert_eq!(spans(under), [(under, 1.0)]);
        assert_eq!(spans(0.0), [(0.0, under), (under, 1.0)]);
        assert_eq!(plan.spans(&[], 3.0).collect::<Vec<_>>(), [(1.0, 3.0)]);
    }

    /// The point that comes with the derivatives stands for the surface's own
    /// only where the two are known to be one computation.
    #[test]
    fn a_shape_of_geometry_gives_its_point_with_its_derivatives() {
        let tolerance = Tolerance::default();
        let frame = Frame::new(
            Point3::new(0.3, -7.0, 11.0),
            Vector3::new(1.0, 2.0, 3.0),
            Vector3::new(3.0, 0.0, -1.0),
            tolerance,
        )
        .unwrap();
        let range = |from, to| ParameterRange::new(from, to).unwrap();
        let (turn, v) = (range(0.0, TAU), range(0.25, 1.25));
        let shapes: [&dyn Surface; 5] = [
            &Plane::new(frame, v, v, tolerance).unwrap(),
            &Cylinder::new(frame, 2.0, turn, v, tolerance).unwrap(),
            &Cone::new(frame, 2.0, 0.3, turn, v, tolerance).unwrap(),
            &Sphere::new(frame, 2.0, turn, v, tolerance).unwrap(),
            &Torus::new(frame, 5.0, 2.0, turn, v, tolerance).unwrap(),
        ];
        for surface in shapes {
            assert!(point_comes_with_derivatives(surface));
            let (ud, vd) = (surface.u_domain(), surface.v_domain());
            for step in 0..=16 {
                let part = f64::from(step) / 16.0;
                let u = (ud.start() + part * ud.length()).min(ud.end());
                let v = (vd.start() + part * vd.length()).min(vd.end());
                let with = surface.derivatives(u, v, 1).unwrap().point();
                let own = surface.evaluate(u, v).unwrap();
                let bits = |p: Point3| [p.x, p.y, p.z].map(f64::to_bits);
                assert_eq!(bits(with), bits(own));
            }
        }
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let corners = [(0.0, 0.0), (0.0, 1.0), (1.0, 0.0), (1.0, 1.0)];
        let points = corners.map(|(x, y)| Point3::new(x, y, 0.0)).to_vec();
        let spline = NurbsSurface::new(knots(), knots(), points, vec![1.0; 4]).unwrap();
        assert!(!point_comes_with_derivatives(&spline));
    }

    #[test]
    fn moments_are_skew_in_every_part_that_no_closed_surface_has() {
        let skew = |rows: [[f64; 3]; 3]| {
            let rows = rows.map(|[x, y, z]| Vector3::new(x, y, z));
            let moments = Moments {
                rows,
                ..Moments::default()
            };
            moments.skew()
        };
        for volume in [5.0, 0.0, -5.0] {
            let mut closed = [[0.0; 3]; 3];
            for (i, row) in closed.iter_mut().enumerate() {
                row[i] = volume;
            }
            assert_eq!(skew(closed), 0.0);
            for (i, j) in (0..9).map(|k| (k / 3, k % 3)) {
                for change in [3.0, -3.0] {
                    let mut open = closed;
                    open[i][j] += change;
                    // On the diagonal a third of it goes into the volume.
                    let expected = if i == j { 6.0_f64.sqrt() } else { 3.0 };
                    assert!((skew(open) - expected).abs() < 1e-12, "{open:?}");
                }
            }
        }
    }

    #[test]
    fn a_sum_over_the_target_carries_the_sum_and_otherwise_the_sum_is_returned() {
        let faces = || [Ok(Measure::new(1.0, 0.5)), missed(2.0, 0.25)];
        let sum = Measure::new(3.0, 0.75);
        assert_eq!(total(faces().into_iter(), 0.75), Ok(sum));
        assert_eq!(total(faces().into_iter(), 1.0), Ok(sum));
        assert_eq!(
            total(faces().into_iter(), 0.75_f64.next_down()),
            Err(MeasureError::ErrorNotReached(sum))
        );
        let faces = [Ok(Measure::new(1.0, 0.5)), Ok(Measure::new(2.0, 0.25))];
        assert_eq!(total(faces.into_iter(), 1.0), Ok(Measure::new(3.0, 0.75)));
    }
}
