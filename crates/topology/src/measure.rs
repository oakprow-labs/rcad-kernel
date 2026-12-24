//! Area and volume by integrals on the exact shapes. A face's area is the
//! integral of `|S_u × S_v|` over its region of (u, v), and its contribution
//! to the volume, by the divergence theorem, that of `S · (S_u × S_v) / 3`
//! (or of `(S - p) · (S_u × S_v) / 3` for a point `p`, over a closed shell);
//! by Green's theorem either is a sum
//! over the loops of the face, each an integral along its p-curves of
//! `F(u, v) dv`, where `F` is the integral of the integrand along `u` from a
//! reference `u₀` of the loop. Both integrals are Gauss-Legendre.
//!
//! A side that is collapsed to a point has no edge. The path of its marker is
//! one more side of the loop: it adds nothing at constant `v`, where `dv` is
//! zero, and what the loop would otherwise miss at constant `u`. A seam is two
//! sides that cancel or add as the loop says.

use crate::{Body, BodyKind, Face, HalfEdge, Handle, Loop, LoopBoundary, TopologyError};
use geometry::{Curve2, GeometryError, Point2, Point3, Side, Surface, Vector3};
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

/// The origin of the model, which every public volume is measured about but a
/// shell's sign.
const MODEL_ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);

/// A measured quantity and a bound on how far it can be from the exact one.
///
/// The error covers the quadrature, estimated from the change between a rule
/// and one of twice the points, and the rounding in the arithmetic. It does
/// not cover [`Curve2::evaluate`] or [`Surface::derivatives`] being a few ulps
/// off, and for an integrand that is not a polynomial the quadrature part is
/// an estimate and not a proof.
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
    /// Fails with [`MeasureError::ErrorNotReached`], carrying the best result,
    /// if no count of points up to [`MeasureOptions::max_points`] reaches the
    /// target error.
    pub fn face_area(&self, face: Handle<Face>, options: &MeasureOptions) -> Result<Measure> {
        options.check()?;
        self.face_measure(face, options, Integrand::Area)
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
        self.face_measure(face, options, Integrand::Volume(MODEL_ORIGIN))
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
    /// error is mostly rounding, or there are 128 a piece. Unlike
    /// [`shell_volume`](Self::shell_volume) it measures about a vertex of the
    /// shell, so that neither rounding nor p-curves that are off their edges by
    /// less than the tolerance count for more the farther the shell is from the
    /// origin of the model. The error does not cover such p-curves. They cannot
    /// turn the sign of a convex shell, but they can that of a ring much thinner
    /// than it is wide (see `docs/enhancements.md`).
    ///
    /// A rational face with uneven weights can have much of its extent within a
    /// small part of its parameters, where a few points miss it and agree. So
    /// the error here has a part that [`Measure`] does not speak of: how far
    /// each face, at the points taken, is from bounding a solid together with
    /// the cone over its loops, and how much of its loops the points miss. That
    /// is an estimate too. With weights more than about 1000 times apart, the
    /// 128 points can be too few, and the sign of a good solid not known.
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
        let mut faces = faces
            .iter()
            .map(|&face| {
                let mut integral = self.face_integral(face, Integrand::Sign(about))?;
                integral.double()?;
                Ok(integral)
            })
            .collect::<Result<Vec<_>>>()?;
        loop {
            let far = faces.iter().map(|face| face.far).fold(0.0, f64::max);
            let sum = total(faces.iter().map(|face| Ok(face.within(far))), f64::INFINITY)?;
            let target = sum.value.abs() / SIGN_MARGIN;
            let share = target / faces.len() as f64;
            let mut doubled = false;
            if sum.error > target {
                for face in &mut faces {
                    if face.within(far).error > share
                        && !face.settled
                        && 2 * face.points <= SIGN_MAX_POINTS
                    {
                        face.double()?;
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
        total(
            faces.map(|face| self.face_measure(face, &share, integrand)),
            options.error,
        )
    }

    fn face_measure(
        &self,
        face: Handle<Face>,
        options: &MeasureOptions,
        integrand: Integrand,
    ) -> Result<Measure> {
        let mut integral = self.face_integral(face, integrand)?;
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

    fn face_integral(&self, face: Handle<Face>, integrand: Integrand) -> Result<FaceIntegral<'_>> {
        let face = self.faces.get(face)?;
        let plans = [face.outer]
            .into_iter()
            .chain(face.inner.iter().copied())
            .map(|bound| self.plan(bound, face.surface()))
            .collect::<Result<Vec<_>>>()?;
        let sense = match integrand {
            Integrand::Area if !face.same_sense => -1.0,
            _ => 1.0,
        };
        let mut integral = FaceIntegral {
            surface: face.surface(),
            plans,
            integrand,
            sense,
            points: FIRST_POINTS,
            last: Measure::new(0.0, f64::INFINITY),
            settled: false,
            far: 0.0,
            missed: 0.0,
        };
        integral.last.value = integral.at(&Rule::new(FIRST_POINTS))?.value;
        Ok(integral)
    }

    /// The pieces of one loop to integrate along.
    fn plan<'a>(&'a self, bound: Handle<Loop>, surface: &dyn Surface) -> Result<LoopPlan<'a>> {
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
    plans: Vec<LoopPlan<'a>>,
    integrand: Integrand,
    sense: f64,
    /// The count that gave `last`.
    points: usize,
    last: Measure,
    /// Whether the last doubling changed no more than rounding can, so that
    /// another would not lower the error.
    settled: bool,
    /// For a sign, how far from its origin the last count saw the face.
    far: f64,
    /// For a sign, the length of the face's loops that the last count missed.
    missed: f64,
}

impl FaceIntegral<'_> {
    fn at(&self, rule: &Rule) -> Result<Sum> {
        let mut sum = Sum::default();
        for plan in &self.plans {
            sum.add(plan.integrate(self.surface, rule, self.integrand)?, 1.0);
        }
        sum.value *= self.sense;
        Ok(sum)
    }

    /// The measure with twice the points, whose error is the change from the
    /// last count, a bound on rounding and, for a sign, how far the face is from
    /// closing up with the cone from the origin over its loops. Together they
    /// bound a solid, however the face bends, so [`Moments::skew`] of both is
    /// zero but for what the points miss.
    fn double(&mut self) -> Result<Measure> {
        let points = 2 * self.points;
        let rule = Rule::new(points);
        let sum = self.at(&rule)?;
        let rounding =
            rule.roundoff() * sum.absolute + EVALUATION_ROUNDOFFS * UNIT_ROUNDOFF * sum.reach;
        let change = (sum.value - self.last.value).abs();
        let mut moments = sum.moments;
        self.missed = 0.0;
        if let Integrand::Sign(about) = self.integrand {
            for plan in &self.plans {
                self.missed += plan.close(self.surface, &rule, about, &mut moments)?;
            }
        }
        let gap = moments.skew();
        let error = change + gap + rounding;
        if !sum.value.is_finite() || !error.is_finite() {
            return Err(MeasureError::NonFinite);
        }
        self.points = points;
        self.last = Measure::new(sum.value, error);
        self.far = moments.far;
        self.settled = change <= rounding
            && gap <= rounding + rule.roundoff() * moments.size
            && self.missed == 0.0;
        Ok(self.last)
    }

    /// The last measure, of a face in a shell that reaches `far` from the
    /// origin. Points that miss a face and its loops alike see nothing that is
    /// open. A length `d` of the loops has at most `far² d / 3` of the cone, and
    /// that is taken for the volume that goes with it.
    fn within(&self, far: f64) -> Measure {
        let missed = far * far * self.missed / 3.0;
        Measure::new(self.last.value, self.last.error + missed)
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
    /// The same, with the moments that show whether the points see all of the
    /// face.
    Sign(Point3),
}

impl Integrand {
    fn at(self, surface: &dyn Surface, u: f64, v: f64) -> Result<Sum> {
        let derivatives = surface.derivatives(u, v, 1)?;
        let normal = match (derivatives.get(1, 0), derivatives.get(0, 1)) {
            (Some(du), Some(dv)) => du.cross(dv),
            _ => return Ok(Sum::default()),
        };
        Ok(match self {
            Self::Area => Sum {
                value: normal.length(),
                absolute: normal.length(),
                reach: 0.0,
                moments: Moments::default(),
            },
            Self::Volume(about) | Self::Sign(about) => {
                let p = surface.evaluate(u, v)?;
                let from = p - about;
                let terms = [from.x * normal.x, from.y * normal.y, from.z * normal.z];
                Sum {
                    value: terms.iter().sum::<f64>() / 3.0,
                    absolute: terms.iter().map(|t| t.abs()).sum::<f64>() / 3.0,
                    reach: (p.x.abs() * normal.x.abs()
                        + p.y.abs() * normal.y.abs()
                        + p.z.abs() * normal.z.abs())
                        / 3.0,
                    moments: match self {
                        Self::Sign(_) => Moments::of(from, normal),
                        _ => Moments::default(),
                    },
                }
            }
        })
    }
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
    moments: Moments,
}

impl Sum {
    fn add(&mut self, other: Self, weight: f64) {
        self.value += weight * other.value;
        self.absolute += weight.abs() * other.absolute;
        self.reach += weight.abs() * other.reach;
        self.moments.add(other.moments, weight);
    }
}

/// The integrals of `x n`, `y n` and `z n` over a surface, for its points
/// `(x, y, z)` from some origin and its normals `n`.
#[derive(Clone, Copy)]
struct Moments {
    rows: [Vector3; 3],
    /// The integral of `|(x, y, z)| |n|`, from which rounding is bounded.
    size: f64,
    /// The largest `|(x, y, z)|`.
    far: f64,
}

impl Default for Moments {
    fn default() -> Self {
        Self {
            rows: [Vector3::ZERO; 3],
            size: 0.0,
            far: 0.0,
        }
    }
}

impl Moments {
    fn of(p: Vector3, n: Vector3) -> Self {
        Self {
            rows: [n * p.x, n * p.y, n * p.z],
            size: p.length() * n.length(),
            far: p.length(),
        }
    }

    fn add(&mut self, other: Self, weight: f64) {
        for (row, more) in self.rows.iter_mut().zip(other.rows) {
            *row = *row + more * weight;
        }
        self.size += weight.abs() * other.size;
        self.far = self.far.max(other.far);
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
}

impl LoopPlan<'_> {
    fn integrate(&self, surface: &dyn Surface, rule: &Rule, integrand: Integrand) -> Result<Sum> {
        let u_breaks = surface.u_breaks();
        let mut total = Sum::default();
        for piece in &self.pieces {
            for &(from, to) in &piece.ranges {
                let part = rule.integrate(from, to, |t| {
                    let dv = piece.pcurve.derivatives(t, 1)?.get(1).map_or(0.0, |d| d.v);
                    if dv == 0.0 {
                        return Ok(Sum::default());
                    }
                    let at = piece.pcurve.evaluate(t)?;
                    let (u, v) = clamp(surface, at.u, at.v);
                    let inner = self.inner(surface, &u_breaks, rule, integrand, (u, v))?;
                    let mut sum = Sum::default();
                    sum.add(inner, piece.sign * dv);
                    Ok(sum)
                })?;
                total.add(part, 1.0);
            }
        }
        Ok(total)
    }

    /// Adds the moments of the cone from `about` over the loop, on the side
    /// that closes the face: `-p (p × dp) / 3` along it, for `p` its points from
    /// `about`.
    ///
    /// Returns how much of the loop the points miss. On a piece that is
    /// `d = |b - a - ∑ dp|`, from its start `a` to its end `b`, if that is more
    /// than rounding. It counts for `d² / (d + ∑ |dp|)`: for all of itself where
    /// the points see next to nothing of the piece, and for little where they
    /// see most of it, since there the moments show what is missed.
    fn close(
        &self,
        surface: &dyn Surface,
        rule: &Rule,
        about: Point3,
        moments: &mut Moments,
    ) -> Result<f64> {
        let mut missed = 0.0;
        for piece in &self.pieces {
            let point = |t: f64| -> Result<Vector3> {
                let at = piece.pcurve.evaluate(t)?;
                let (u, v) = clamp(surface, at.u, at.v);
                Ok(surface.evaluate(u, v)? - MODEL_ORIGIN)
            };
            for &(from, to) in &piece.ranges {
                let (start, end) = (point(from)?, point(to)?);
                let (mut left, mut seen) = (end - start, 0.0);
                for (t, weight) in rule.over(from, to) {
                    let along = piece.pcurve.derivatives(t, 1)?;
                    let (u, v) = clamp(surface, along.point().u, along.point().v);
                    let on = surface.derivatives(u, v, 1)?;
                    if let (Some(along), Some(du), Some(dv)) =
                        (along.get(1), on.get(1, 0), on.get(0, 1))
                    {
                        let step = (du * along.u + dv * along.v) * weight;
                        left = left - step;
                        seen += step.length();
                        let p = on.point() - about;
                        moments.add(Moments::of(p, p.cross(step)), -piece.sign / 3.0);
                    }
                }
                let left = left.length();
                if left > rule.roundoff() * (start.length() + end.length() + seen) {
                    missed += left * left / (left + seen);
                }
            }
        }
        Ok(missed)
    }

    /// The integral of the area element along `u` from the loop's origin to
    /// `u`, at this `v`, split at the surface's breaks in between.
    fn inner(
        &self,
        surface: &dyn Surface,
        u_breaks: &[f64],
        rule: &Rule,
        integrand: Integrand,
        (u, v): (f64, f64),
    ) -> Result<Sum> {
        let (low, high) = (self.origin.min(u), self.origin.max(u));
        let direction = if u >= self.origin { 1.0 } else { -1.0 };
        let mut cuts = vec![low];
        cuts.extend(u_breaks.iter().copied().filter(|&b| b > low && b < high));
        cuts.push(high);
        let mut total = Sum::default();
        for pair in cuts.windows(2) {
            let part = rule.integrate(pair[0], pair[1], |s| {
                let (s, v) = clamp(surface, s, v);
                integrand.at(surface, s, v)
            })?;
            total.add(part, direction);
        }
        Ok(total)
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
            at.extend(crossings(pcurve, pair[0], pair[1], u_breaks, |u, _| u)?);
            at.extend(crossings(pcurve, pair[0], pair[1], v_breaks, |_, v| v)?);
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
}

/// The parameters in `[from, to]` where a coordinate of the p-curve, taken by
/// `pick` from `u` and `v`, crosses one of the `breaks` or is on it. They are
/// looked for in 16 equal steps: by bisection in each whose ends are on
/// opposite sides, at each end that is exactly on the break, and on both sides
/// of a turn that is past the break. A turn on the break is not a crossing.
/// Of two turns inside one step at most one is found, so crossings beside them
/// can be missed. A p-curve on the break at every end is taken to lie along it,
/// and is not cut. `[from, to]` has no break of the p-curve inside it.
fn crossings(
    pcurve: &dyn Curve2,
    from: f64,
    to: f64,
    breaks: &[f64],
    pick: impl Fn(f64, f64) -> f64,
) -> Result<Vec<f64>> {
    const STEPS: usize = 16;
    let mut found = Vec::new();
    if breaks.is_empty() {
        return Ok(found);
    }
    let along = |t: f64| -> Result<f64> {
        let at = pcurve.evaluate(t)?;
        Ok(pick(at.u, at.v))
    };
    let slope = |t: f64| -> Result<f64> {
        let side = if t < to { Side::After } else { Side::Before };
        let derivatives = pcurve.derivatives_from(t, 1, side)?;
        Ok(derivatives.get(1).map_or(0.0, |d| pick(d.u, d.v)))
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
        if ends.iter().all(|&(_, at, _)| at - level == 0.0) {
            continue;
        }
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

    fn integrate(&self, from: f64, to: f64, mut f: impl FnMut(f64) -> Result<Sum>) -> Result<Sum> {
        let mut total = Sum::default();
        for (t, weight) in self.over(from, to) {
            total.add(f(t)?, weight);
        }
        Ok(total)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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
