//! Lofted bodies: a side face for each segment of a row of sections.

use crate::cap_crossing::{CapOutline, Crossing};
use crate::layered::{
    LayeredBody, LayeredError, LayeredGeometry, LayeredRing, LayeredSides, LayeredSurface,
    build_layered,
};
use crate::moved_profile::{SharedCurve2, straight};
use construct::{
    CompatibleCurve, ConstructError, LineUpOptions, Loft, LoftOptions, LoftPiece, LoftSection,
    Profile, ProfileCurve, line_up_sections, loft_sections,
};
use geometry::{
    GeometryError, NormalScale, ParameterRange, Plane, Point2, Point3, SignedArea, Vector2, Vector3,
};
use numeric::Tolerance;
use nurbs::{
    CreaseError, NurbsCurve, NurbsCurve2, NurbsError, NurbsSurface, SurfaceCrease,
    SurfaceDirection, find_surface_creases,
};
use std::f64::consts::PI;
use std::fmt;
use std::sync::Arc;
use topology::{
    Body, CollapsedSideMarker, EdgeGeometry, GeometricError, IdSource, Measure, MeasureError,
    MeasureOptions, TopologyError,
};

/// How a loft is made from its sections.
///
/// The default lines the sections up and fits a smooth surface through them.
#[derive(Debug, Clone, PartialEq, Default)]
#[non_exhaustive]
pub struct LoftBodyOptions {
    /// How the surfaces are fitted. At degree 1 the loft is
    /// [`ruled`](Self::ruled).
    pub fit: LoftOptions,
    /// What [`line_up_sections`] may do to the sections first.
    pub line_up: LineUpOptions,
}

impl LoftBodyOptions {
    /// Straight lines from each section to the next. Every section between the
    /// ends is a crease, so there is a layer of sides for each pair of
    /// neighbours. This is degree 1 across the sections.
    #[must_use]
    pub fn ruled() -> Self {
        Self::default().with_fit(LoftOptions::default().with_degree(1))
    }

    /// Sets how the surfaces are fitted.
    #[must_use]
    pub fn with_fit(mut self, fit: LoftOptions) -> Self {
        self.fit = fit;
        self
    }

    /// Sets how the sections are lined up.
    #[must_use]
    pub fn with_line_up(mut self, line_up: LineUpOptions) -> Self {
        self.line_up = line_up;
        self
    }
}

/// Why sections were not lofted. Sections are numbered from 0 in the order given,
/// and segments and corners as in the first section that is not a point.
///
/// A variant that a later task lifts stays defined and is no longer returned.
/// Matching on a variant with named fields needs `..`, so that fields can be
/// added.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum LoftError {
    /// The section is marked sharp and is the first or the last: there is nothing
    /// to split on one side of it.
    #[non_exhaustive]
    SharpSection { section: usize },
    /// The section is a point between the first and the last: only an end may be
    /// one.
    #[non_exhaustive]
    PointSection { section: usize },
    /// Every control point of a segment, counted as it was given, is less than
    /// the linear tolerance from the first. `extent` is the distance of the
    /// farthest.
    #[non_exhaustive]
    ShortSegment {
        section: usize,
        segment: usize,
        extent: f64,
    },
    /// The sections were refused, or the surfaces could not be made.
    Construct(ConstructError),
    /// The sections are not closed.
    OpenSections,
    /// The first and the last section are the same: no control point is the
    /// linear tolerance or more from its partner. The loft would be a closed
    /// ring, which is not built.
    #[non_exhaustive]
    EndsCoincide { distance: f64 },
    /// Corner `corner` of the sections at the two ends of layer `layer` is at the
    /// same place, `distance` apart.
    #[non_exhaustive]
    CornersMeet {
        layer: usize,
        corner: usize,
        distance: f64,
    },
    /// The side of `segment` in `layer` has a crease inside it.
    #[non_exhaustive]
    Crease {
        layer: usize,
        segment: usize,
        crease: SurfaceCrease,
    },
    /// The end section `section` cannot be closed with a flat cap. `error` counts
    /// its segments as curves of a profile.
    #[non_exhaustive]
    Cap {
        section: usize,
        error: ConstructError,
    },
    /// The side of `segment` in `layer` passes through the flat cap on the end
    /// section `section`, so the solid would cross itself.
    #[non_exhaustive]
    CrossesCap {
        section: usize,
        layer: usize,
        segment: usize,
    },
    /// Whether the side of `segment` in `layer` passes through the flat cap on
    /// the end section `section` was not decided within the work allowed, as
    /// along a curved outline very large next to the tolerance.
    #[non_exhaustive]
    CapUndecided {
        section: usize,
        layer: usize,
        segment: usize,
    },
    /// The faces could not be put together.
    Layered(LayeredError),
    /// The sides enclose a `volume` (mm³) smaller than their `area` (mm²) times
    /// the linear tolerance, so there is no telling the inside from the outside.
    #[non_exhaustive]
    NoInside { volume: f64, area: f64 },
    /// The finished body failed [`Body::validate_geometry`]. The entity that the
    /// error names was in that body, which is gone.
    #[non_exhaustive]
    Invalid { error: GeometricError },
}

impl fmt::Display for LoftError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::SharpSection { section } => {
                write!(f, "section {section} is sharp but is at an end of the loft")
            }
            Self::PointSection { section } => {
                write!(
                    f,
                    "section {section} is a point but is not at an end of the loft"
                )
            }
            Self::ShortSegment {
                section,
                segment,
                extent,
            } => write!(
                f,
                "segment {segment} of section {section} reaches only {extent} mm"
            ),
            Self::Construct(error) => error.fmt(f),
            Self::OpenSections => write!(f, "the sections are open"),
            Self::EndsCoincide { distance } => write!(
                f,
                "the first and last sections are only {distance} mm apart, and a closed ring is not supported"
            ),
            Self::CornersMeet {
                layer,
                corner,
                distance,
            } => write!(
                f,
                "corner {corner} moves only {distance} mm across layer {layer}"
            ),
            Self::Crease {
                layer,
                segment,
                crease,
            } => write!(
                f,
                "the side of segment {segment} in layer {layer} has a crease of {} rad",
                crease.angle
            ),
            Self::Cap { section, error } => write!(f, "cap at section {section}: {error}"),
            Self::CrossesCap {
                section,
                layer,
                segment,
            } => write!(
                f,
                "the side of segment {segment} in layer {layer} passes through the cap at section {section}"
            ),
            Self::CapUndecided {
                section,
                layer,
                segment,
            } => write!(
                f,
                "could not decide whether the side of segment {segment} in layer {layer} passes through the cap at section {section}"
            ),
            Self::Layered(error) => error.fmt(f),
            Self::NoInside { volume, area } => write!(
                f,
                "sides of {area} mm² with only {volume} mm³ between them have no inside"
            ),
            Self::Invalid { error } => write!(f, "the lofted body is not valid: {error}"),
        }
    }
}

impl std::error::Error for LoftError {}

impl From<ConstructError> for LoftError {
    fn from(error: ConstructError) -> Self {
        Self::Construct(error)
    }
}

impl From<GeometryError> for LoftError {
    fn from(error: GeometryError) -> Self {
        Self::Construct(error.into())
    }
}

impl From<NurbsError> for LoftError {
    fn from(error: NurbsError) -> Self {
        Self::Construct(error.into())
    }
}

impl From<LayeredError> for LoftError {
    fn from(error: LayeredError) -> Self {
        Self::Layered(error)
    }
}

impl From<TopologyError> for LoftError {
    fn from(error: TopologyError) -> Self {
        Self::Layered(error.into())
    }
}

/// Makes the solid between the first and the last of `sections`, with a side for
/// each segment, IDs from `ids` and its change report.
///
/// A section is a closed row of curves, one per segment, end to start. All
/// have the same number of segments: [`split_sections_at`] cuts sections that do
/// not. The first and the last one lie in a plane each and get a flat cap. The
/// planes may be tilted, and the sections between need not be flat.
///
/// By default the sections are first lined up with [`line_up_sections`], which
/// may turn a later section round or move its start. Call it yourself to see what
/// it changes. Segment `i` of the body is segment `i` of the first section that is
/// not a point, which it never changes. A section of one closed curve with a crease
/// where it closes, more than rounding can cause there, keeps its start: its side
/// twists by as much as the starts differ. That holds except for a start a rounding
/// length from a knot of its own curve: see `docs/enhancements.md`.
///
/// The surfaces are those of [`loft_sections`], each a `NurbsSurface`: smooth
/// across the sections by default, or straight from each section to the next with
/// [`LoftBodyOptions::ruled`]. A ruled loft has a layer of sides for each pair of
/// neighbouring sections, and a smooth one has one layer, so only its end
/// sections have edges. A section between the ends that is marked
/// [`sharp`](LoftSection::sharp) ends one layer and starts the next, as in
/// [`loft_sections`]: each layer is fitted on its own, smooth inside and with a
/// crease at that section, which has edges too. The edges are the sections' curves
/// as [`loft_sections`] made them compatible. The edge between two sides, where the segments' ends
/// run, is taken from the later side, and [`Body::validate_geometry`] confirms
/// that the other one meets it. With one segment it is the side's seam.
///
/// The first section or the last may be a [`LoftSection::point`], as the apex of a
/// cone, and so may both. The sides meet at one vertex there, with no edges and no
/// cap, and each has a [collapsed-side marker](topology::CollapsedSideMarker) at it.
/// That vertex is `RingVertex` of that ring in the report, made for every position,
/// and the ring has no `RingEdge`. A smooth loft from a point to a point, with no
/// sharp section between, has one layer, and neither end of it has edges: its sides
/// run from vertex to vertex. A point takes no part in lining up or in making the
/// segments compatible, so the `index` of an error from either counts the curve
/// sections only, which after a first point is one less than the section's place in
/// `sections`.
///
/// The sections may go either way round and from either end: every face's normal,
/// with its sense, points out of the solid. A loft that comes out inside out as a
/// whole is turned.
///
/// The report's roles are those of [`build_layered`](crate::build_layered). Their
/// request index is that of the segment, or of the segment that starts at the
/// corner.
///
/// # Errors
///
/// In this order:
/// - [`LoftError::SharpSection`] for a section that is marked sharp and is the first
///   or the last, or [`LoftError::PointSection`] for a section between the ends that
///   is a point, in the order of the sections, the first one being named;
/// - [`LoftError::ShortSegment`] for a segment whose control points are all less
///   than the linear tolerance from its first (`<`, so a distance equal to it is
///   accepted, as in all that follows);
/// - [`LoftError::Construct`] with what [`line_up_sections`] and then
///   [`loft_sections`] refuse, such as sections with different numbers of
///   segments, or fewer than two, or a degree that a layer between sharp
///   sections is too short for. The index of one from lining up, or of one of
///   [`make_compatible`](construct::make_compatible) that [`loft_sections`] passes on,
///   counts only the curve sections, so it is one less than the section's place after
///   a first point. The others, such as [`LoftError::ShortSegment`],
///   [`LoftError::Cap`] and [`ConstructError::SectionsTooClose`], name the section as
///   it was given;
/// - [`LoftError::OpenSections`] if the last segment ends the linear tolerance or
///   more from the start of the first;
/// - [`LoftError::EndsCoincide`] for a ring: every control point of the last
///   section is less than the linear tolerance from its partner in the first;
/// - [`LoftError::CornersMeet`] for a corner that moves less than the linear
///   tolerance across a layer;
/// - [`LoftError::Crease`] if a side has a crease inside it, of the angular
///   tolerance or more. More is allowed where rounding of the control points can
///   cause it: beside short legs of the control net, and far from the origin. See
///   [Creases](#creases);
/// - [`LoftError::Cap`] if a control point of an end section is
///   [`PLANARITY_FRACTION`](construct::PLANARITY_FRACTION) of the linear
///   tolerance or more out of its plane (`>=`), or if [`Profile`] refuses the
///   section otherwise;
/// - [`LoftError::CrossesCap`] if the sides pass through a cap: they go from
///   more than the linear tolerance on one side of the cap's plane to more than
///   that on the other, all the while more than that inside the cap's outline
///   (`>` in each), in one face or from one face to the next. A side that,
///   where it passes through the plane, is outside the outline or no more than
///   the tolerance inside it is kept, and so is one that comes to the plane and
///   goes back. Between the two, where the side is that far to one side of the
///   plane only outside the outline or near it, either can happen. It is decided
///   from the control points of parts of the sides, not from samples;
///   `docs/enhancements.md` says what that can miss. The first section's cap is
///   looked at first; `layer` and `segment` name a side where the crossing was
///   seen;
/// - [`LoftError::CapUndecided`] if that was not decided within the work
///   allowed, which takes a curved outline very large next to the tolerance: a
///   circle of radius 10 000 mm with the default tolerance, and a side that
///   passes through the cap's plane right at its rim;
/// - [`LoftError::Layered`] if the body has no IDs left;
/// - [`LoftError::NoInside`] if the volume, less its error, is smaller than the
///   area of the sides times the linear tolerance;
/// - [`LoftError::Invalid`] if the body fails `validate_geometry` with
///   `tolerance`.
///
/// Apart from the caps, a loft that crosses itself or folds back through itself
/// is not found. Its volume counts the parts that are turned the other way as
/// negative.
///
/// # Creases
///
/// A side is one face, which has no crease inside. One comes from:
/// - a crease in a section. It must be where two segments meet:
///   [`split_at_creases`](NurbsCurve::split_at_creases) finds it;
/// - a smooth joint inside a segment that the sections pass at different speeds;
/// - circles, or other sections with weights, in a smooth loft of three or more
///   sections, if their knots and weights are not at the same places.
///
/// Whole circles from [`NurbsCurve::from_circle`] have them at the same places until
/// lining up moves a start by other than whole quarters of a turn. It does so if the
/// circles start in different directions, and also if their planes are tilted to each
/// other, as along a bend. Start them in directions that match and take them
/// [`as_given`](LineUpOptions::as_given): then there is no crease, and the sides
/// twist by as much as the starts differ. A ruled loft of them has none either.
///
/// Any crease can be made an edge by cutting all sections there with
/// [`split_sections_at`], as long as each section has the same weight at its start and
/// at all its cuts. That is so if all its weights are equal, and for a circle at its own
/// quarters. Else [`loft_sections`] refuses the pieces with
/// [`UnequalEndWeights`](ConstructError::UnequalEndWeights). [`LoftError::Crease`] has
/// the parameter in the domain of the first section's segment.
///
/// [`split_sections_at`]: construct::split_sections_at
pub fn loft_solid(
    sections: &[LoftSection],
    options: LoftBodyOptions,
    tolerance: Tolerance,
    ids: IdSource,
) -> Result<LayeredBody, LoftError> {
    let loft = fit(sections, options, tolerance)?;
    let rings = rings(&loft);
    let (Some(first), Some(last)) = (rings.first(), rings.last()) else {
        return Err(ConstructError::NoSegments.into());
    };
    let end = sections.len().saturating_sub(1);
    // A point is closed by its sides alone.
    let [from_point, to_point] = points_at_ends(&loft);
    let caps = [
        (!from_point)
            .then(|| Cap::new(first, 0, false, tolerance))
            .transpose()?,
        (!to_point)
            .then(|| Cap::new(last, end, true, tolerance))
            .transpose()?,
    ];
    for (cap, section) in caps.iter().zip([0, end]) {
        if let Some(cap) = cap {
            keeps_off(&loft, cap, section, tolerance)?;
        }
    }
    finish(&loft, &rings, Some(&caps), tolerance, ids)
}

/// The sides of [`loft_solid`] without its caps: a sheet that is open at both
/// ends, whose front is the outside of the solid. An end at a point is not open: the
/// sides meet there.
///
/// No section has to be flat, so [`LoftError::Cap`] is never returned. Where an
/// end section is not flat, the outside is told by the cone from its first corner.
/// Everything else is as for the solid, errors included.
pub fn loft_sheet(
    sections: &[LoftSection],
    options: LoftBodyOptions,
    tolerance: Tolerance,
    ids: IdSource,
) -> Result<LayeredBody, LoftError> {
    let loft = fit(sections, options, tolerance)?;
    finish(&loft, &rings(&loft), None, tolerance, ids)
}

/// The surfaces, with one piece for each layer.
fn fit(
    sections: &[LoftSection],
    options: LoftBodyOptions,
    tolerance: Tolerance,
) -> Result<Loft, LoftError> {
    let last = sections.len().saturating_sub(1);
    let mut given = Vec::with_capacity(sections.len());
    for (section, shape) in sections.iter().enumerate() {
        if shape.is_sharp() && (section == 0 || section == last) {
            return Err(LoftError::SharpSection { section });
        }
        match shape.segments() {
            Some(segments) => given.push((section, segments.to_vec())),
            None if section == 0 || section == last => {}
            None => return Err(LoftError::PointSection { section }),
        }
    }
    for (section, segments) in &given {
        for (segment, curve) in segments.iter().enumerate() {
            let extent = extent(curve.control_points());
            if tolerance.is_zero(extent) {
                return Err(LoftError::ShortSegment {
                    section: *section,
                    segment,
                    extent,
                });
            }
        }
    }
    // A point takes no part in lining up, and goes back where it was.
    let curves: Vec<_> = given.iter().map(|(_, segments)| segments.clone()).collect();
    let lined_up = line_up_sections(&curves, options.line_up, tolerance)?;
    let ruled = options.fit.degree == Some(1);
    let inner = 1..last;
    let mut curves = lined_up.sections.into_iter();
    let mut lined = Vec::with_capacity(sections.len());
    for (k, shape) in sections.iter().enumerate() {
        let Some(segments) = shape.segments().and_then(|_| curves.next()) else {
            lined.push(shape.clone());
            continue;
        };
        let section = LoftSection::curves(segments);
        // A crease splits the loft, and no face may have one inside.
        let sharp = shape.is_sharp() || (ruled && inner.contains(&k));
        lined.push(if sharp { section.sharp() } else { section });
    }
    let loft = loft_sections(&lined, options.fit, tolerance)?;
    check_shape(&loft, tolerance)?;
    Ok(loft)
}

type Ring = [CompatibleCurve];

/// Whether the first section is a point, and whether the last one is.
fn points_at_ends(loft: &Loft) -> [bool; 2] {
    let first = loft.pieces().first();
    let last = loft.pieces().last();
    [
        first.is_some_and(|piece| piece.collapsed.v_start),
        last.is_some_and(|piece| piece.collapsed.v_end),
    ]
}

/// The first section of the first piece and the last of each piece: the rings of the
/// body, which a point makes one vertex of, with no edges.
fn rings(loft: &Loft) -> Vec<&Ring> {
    let start = loft.pieces().first();
    let start = start.and_then(|piece| piece.sections.first());
    let ends = loft.pieces().iter();
    let ends = ends.filter_map(|piece| piece.sections.last());
    start.into_iter().chain(ends).map(Vec::as_slice).collect()
}

/// Refuses what would make a body with a face, an edge or an opening missing.
fn check_shape(loft: &Loft, tolerance: Tolerance) -> Result<(), LoftError> {
    let rings = rings(loft);
    // A point is closed, so a first one must not hide that the others are not.
    let all = loft.pieces().iter().flat_map(|piece| &piece.sections);
    for section in all {
        let ends = section.first().zip(section.last());
        let gap = ends.map(|(first, last)| (end_of(&last.curve) - start_of(&first.curve)).length());
        if gap.is_some_and(|gap| !tolerance.is_zero(gap)) {
            return Err(LoftError::OpenSections);
        }
    }
    if let (Some(first), Some(last)) = (rings.first(), rings.last()) {
        let points = |ring: &Ring| -> Vec<Point3> {
            let points = ring.iter().map(|segment| segment.curve.control_points());
            points.flatten().copied().collect()
        };
        let pairs = points(first).into_iter().zip(points(last));
        let distance = pairs.map(|(a, b)| (b - a).length()).fold(0.0, f64::max);
        if tolerance.is_zero(distance) {
            return Err(LoftError::EndsCoincide { distance });
        }
    }
    for (layer, pair) in rings.windows(2).enumerate() {
        for (corner, (from, to)) in pair[0].iter().zip(pair[1]).enumerate() {
            let distance = (start_of(&to.curve) - start_of(&from.curve)).length();
            if tolerance.is_zero(distance) {
                return Err(LoftError::CornersMeet {
                    layer,
                    corner,
                    distance,
                });
            }
        }
    }
    for (layer, piece) in loft.pieces().iter().enumerate() {
        for (segment, side) in piece.surfaces.iter().enumerate() {
            if let Some(crease) = first_crease(side, tolerance)? {
                return Err(LoftError::Crease {
                    layer,
                    segment,
                    crease,
                });
            }
        }
    }
    Ok(())
}

fn start_of(curve: &NurbsCurve) -> Point3 {
    curve.control_points()[0]
}

fn end_of(curve: &NurbsCurve) -> Point3 {
    curve.control_points()[curve.control_points().len() - 1]
}

/// The distance of the farthest point from the first.
fn extent(points: &[Point3]) -> f64 {
    let far = |&point: &Point3| (point - points[0]).length();
    points.iter().map(far).fold(0.0, f64::max)
}

/// How many times the rounding of a control point a side's control points can be
/// off, after they were made compatible and interpolated. The author's own
/// estimate, not a proven bound.
const CREASE_ROUNDOFFS: f64 = 64.0;

/// Shorter legs of a control net count as none, in linear tolerances (`<`). Lining up
/// leaves no span shorter than an eighth, whose legs are that over the degree.
const SHORTEST_LEG: f64 = 0.01;

/// How many points on each axis tell how fast a surface moves with its
/// parameters.
const SCALE_SAMPLES: usize = 5;

/// The first crease of the surface that rounding cannot cause, ends of its domain
/// not counted.
fn first_crease(
    surface: &NurbsSurface,
    tolerance: Tolerance,
) -> Result<Option<SurfaceCrease>, LoftError> {
    let (u, v) = (surface.u_domain(), surface.v_domain());
    let extent = extent(surface.control_points());
    let scale = NormalScale::from_samples(surface, extent, u, v, SCALE_SAMPLES)?;
    let found = match find_surface_creases(surface, tolerance.angular(), &scale, tolerance) {
        Ok(found) => found,
        Err(CreaseError::Geometry(error)) => return Err(error.into()),
        Err(CreaseError::Nurbs(error)) => return Err(error.into()),
        Err(CreaseError::InvalidAngle { angle }) => {
            return Err(ConstructError::InvalidCreaseAngle { angle }.into());
        }
    };
    let mut creases = found.creases.into_iter();
    Ok(creases
        .find(|crease| is_beyond_rounding(crease.angle, rounding_at(surface, crease, tolerance))))
}

/// Rounding can cause only angles `<` the one it allows.
fn is_beyond_rounding(angle: f64, rounding: f64) -> bool {
    angle >= rounding
}

/// The angle that rounding can cause at a knot line. A leg of the control net between
/// two points that are each off by the rounding turns by that much over its length.
/// Only the legs of the two spans that meet at the line count.
fn rounding_at(surface: &NurbsSurface, crease: &SurfaceCrease, tolerance: Tolerance) -> f64 {
    let is_u = crease.direction == SurfaceDirection::U;
    let knots = if is_u {
        surface.u_knots()
    } else {
        surface.v_knots()
    };
    let at = crease.parameter;
    let first = knots.as_slice().partition_point(|&knot| knot < at);
    let end = knots.as_slice().partition_point(|&knot| knot <= at);
    let spans = first.saturating_sub(knots.degree() + 1)..end;

    let points = surface.control_points();
    let rows = surface.v_knots().control_point_count();
    let near = |k: usize| spans.contains(&if is_u { k / rows } else { k % rows });
    let along = (0..points.len()).filter(|k| k % rows + 1 < rows);
    let along = along.map(|k| (k, k + 1));
    let across = (rows..points.len()).map(|k| (k - rows, k));
    let legs = along.chain(across).filter(|&(a, b)| near(a) && near(b));
    let legs = legs.map(|(a, b)| (points[b] - points[a]).length());
    let shortest = legs
        .filter(|&leg| leg >= SHORTEST_LEG * tolerance.linear())
        .fold(f64::INFINITY, f64::min);
    let reach = points.iter().flat_map(|p| [p.x, p.y, p.z]);
    let reach = reach.map(f64::abs).fold(1.0, f64::max);
    CREASE_ROUNDOFFS * f64::EPSILON * reach / shortest
}

/// Refuses sides that pass through the cap on `section`.
fn keeps_off(
    loft: &Loft,
    cap: &Cap,
    section: usize,
    tolerance: Tolerance,
) -> Result<(), LoftError> {
    let layers: Vec<_> = loft
        .pieces()
        .iter()
        .map(|piece| piece.surfaces.as_slice())
        .collect();
    match cap.outline.crossed_by(&layers, tolerance)? {
        (Crossing::None, ..) => Ok(()),
        (Crossing::Found, layer, segment) => Err(LoftError::CrossesCap {
            section,
            layer,
            segment,
        }),
        (Crossing::Undecided, layer, segment) => Err(LoftError::CapUndecided {
            section,
            layer,
            segment,
        }),
    }
}

/// The flat face on an end section.
struct Cap {
    surface: LayeredSurface,
    /// The curves of the section on its plane.
    on_plane: Vec<SharedCurve2>,
    outline: CapOutline,
}

impl Cap {
    fn new(
        ring: &Ring,
        section: usize,
        is_end: bool,
        tolerance: Tolerance,
    ) -> Result<Self, LoftError> {
        let refused = |error| LoftError::Cap { section, error };
        let curves = ring.iter();
        let curves = curves.map(|segment| ProfileCurve::Spline(segment.curve.clone()));
        let profile = Profile::new(curves.collect(), Vec::new(), PI, tolerance).map_err(refused)?;
        let frame = profile.frame();
        let (mut low, mut high) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        let mut curves = Vec::with_capacity(ring.len());
        for segment in ring {
            let pcurve = segment.curve.pcurve_on_plane(frame, tolerance);
            let pcurve = pcurve.map_err(|error| refused(error.into()))?;
            for point in pcurve.control_points() {
                for (k, x) in [point.u, point.v].into_iter().enumerate() {
                    low[k] = low[k].min(x);
                    high[k] = high[k].max(x);
                }
            }
            curves.push(pcurve);
        }
        let outline = CapOutline::new(*frame, &curves)?;
        let shared = |curve| -> SharedCurve2 { Arc::new(curve) };
        let on_plane = curves.into_iter().map(shared).collect();
        // Wider than the section, so that rounding puts no p-curve outside.
        let widen = tolerance.linear();
        let side = |k: usize| ParameterRange::new(low[k] - widen, high[k] + widen);
        let plane = Plane::new(*frame, side(0)?, side(1)?, tolerance)?;
        // The plane's normal points to the end of the stack if the ring goes
        // anticlockwise about it.
        let forward = !profile.outer().reversed();
        Ok(Self {
            surface: LayeredSurface::new(Arc::new(plane), forward == is_end),
            on_plane,
            outline,
        })
    }
}

/// Builds the body, turns it the right way out and checks it.
fn finish(
    loft: &Loft,
    rings: &[&Ring],
    caps: Option<&[Option<Cap>; 2]>,
    tolerance: Tolerance,
    ids: IdSource,
) -> Result<LayeredBody, LoftError> {
    let last = rings.len().saturating_sub(1);
    let [from_point, to_point] = points_at_ends(loft);
    let edges = rings.iter().enumerate().map(|(k, ring)| {
        if from_point && k == 0 {
            return point_ring(loft, ring, At::Start);
        }
        if to_point && k == last {
            return point_ring(loft, ring, At::End);
        }
        let [start, end] = [(k == 0), (k == last)];
        let before = caps.filter(|_| start).and_then(|[cap, _]| cap.as_ref());
        let after = caps.filter(|_| end).and_then(|[_, cap]| cap.as_ref());
        Ok(layered_ring(ring, before, after)?)
    });
    let mut edges = edges.collect::<Result<Vec<_>, LoftError>>()?.into_iter();
    let mut sides = loft.pieces().iter().map(layered_sides);
    let (Some(start), Some(first), Some(end)) = (edges.next(), sides.next(), edges.next()) else {
        return Err(ConstructError::NoSegments.into());
    };
    let first = first?;
    let mut geometry = match caps {
        Some([from, to]) => {
            // The cap at a point is not read: a side's surface stands in for it.
            let side = loft
                .pieces()
                .first()
                .and_then(|piece| piece.surfaces.first());
            let side = side.ok_or(ConstructError::NoSegments)?;
            let unread = LayeredSurface::new(Arc::new(side.clone()), true);
            let surface = |cap: &Option<Cap>| {
                cap.as_ref()
                    .map_or_else(|| unread.clone(), |cap| cap.surface.clone())
            };
            LayeredGeometry::solid(start, surface(from), first, end, surface(to))
        }
        None => LayeredGeometry::sheet(start, first, end),
    };
    for (sides, end) in sides.zip(edges) {
        geometry = geometry.with_layer(sides?, end);
    }
    let mut built = build_layered(geometry, ids)?;
    if is_inside_out(built.body(), rings, tolerance)? {
        built.invert()?;
    }
    let checked = built.body().validate_geometry(tolerance);
    checked.map_err(|error| LoftError::Invalid { error })?;
    Ok(built)
}

/// A ring at `v = 1` on the sides before it, or on a cap, and at `v = 0` on those
/// after it, or on a cap. An open end of a sheet has no face there, and what is
/// given for one is not read.
fn layered_ring(
    ring: &Ring,
    before: Option<&Cap>,
    after: Option<&Cap>,
) -> Result<LayeredRing, GeometryError> {
    let on_cap = |cap: Option<&Cap>, i: usize| cap.and_then(|cap| cap.on_plane.get(i).cloned());
    let mut edges = Vec::with_capacity(ring.len());
    for (i, segment) in ring.iter().enumerate() {
        let on_side = |v| straight((0.0, v), Vector2::new(1.0, 0.0), segment.curve.domain());
        edges.push(EdgeGeometry {
            along: on_cap(after, i).map_or_else(|| on_side(0.0), Ok)?,
            against: on_cap(before, i).map_or_else(|| on_side(1.0), Ok)?,
            curve: Arc::new(segment.curve.clone()),
        });
    }
    let points = ring.iter().map(|segment| start_of(&segment.curve));
    Ok(LayeredRing::new(points.collect(), edges))
}

/// Which end of the loft a point is at.
#[derive(Clone, Copy)]
enum At {
    Start,
    End,
}

/// The ring at a point that the first or last section is: its vertex, and for each
/// side a marker for the path along `v = 0` at the start, which the loop of the side
/// runs along in the direction of `u`, or along `v = 1` at the end, which it runs
/// from its end to its start in `u`.
fn point_ring(loft: &Loft, ring: &Ring, at: At) -> Result<LayeredRing, LoftError> {
    let piece = match at {
        At::Start => loft.pieces().first(),
        At::End => loft.pieces().last(),
    };
    let sides = piece.map(|piece| piece.surfaces.as_slice());
    let mut markers = Vec::with_capacity(ring.len());
    for side in sides.unwrap_or_default() {
        let (v, reversed) = match at {
            At::Start => (side.v_domain().start(), false),
            At::End => (side.v_domain().end(), true),
        };
        let path = straight((0.0, v), Vector2::new(1.0, 0.0), side.u_domain())?;
        markers.push(CollapsedSideMarker::new(path, reversed));
    }
    let Some(point) = ring.first().map(|segment| start_of(&segment.curve)) else {
        return Err(ConstructError::NoSegments.into());
    };
    Ok(LayeredRing::apex(point, markers))
}

/// The sides of a piece with their uprights, cut from its surfaces.
pub(crate) fn layered_sides(piece: &LoftPiece) -> Result<LayeredSides, ConstructError> {
    let sides = &piece.surfaces;
    let before = sides.last().into_iter().chain(sides);
    let mut uprights = Vec::with_capacity(sides.len());
    for (before, side) in before.zip(sides) {
        let u = side.u_domain().start();
        let curve = side.curve_at_u(u)?;
        let up = |u| straight((u, 0.0), Vector2::new(0.0, 1.0), curve.domain());
        uprights.push(EdgeGeometry {
            along: up(before.u_domain().end())?,
            against: up(u)?,
            curve: Arc::new(curve),
        });
    }
    // `u` goes round with the ring and `v` to the end, so the normals point out
    // for a ring that goes anticlockwise seen from the end.
    let surfaces = sides
        .iter()
        .map(|side| LayeredSurface::new(Arc::new(side.clone()), true));
    Ok(LayeredSides::new(uprights, surfaces.collect()))
}

/// The most points per piece of a side to measure its area with, which only sets
/// the scale for the volume, and its volume.
const MEASURE_POINTS: [usize; 2] = [16, 64];

/// Whether the normals of the sides point in, from the sign of the volume between
/// them. Each open end is closed by the cone from the ring's first corner, which
/// for a flat ring is the flat cap.
fn is_inside_out(body: &Body, rings: &[&Ring], tolerance: Tolerance) -> Result<bool, LoftError> {
    let faces = body.faces().iter();
    let sides = faces.filter(|(_, face)| face.surface().as_any().is::<NurbsSurface>());
    let sides: Vec<_> = sides.map(|(side, _)| side).collect();
    let [for_area, for_volume] =
        MEASURE_POINTS.map(|points| MeasureOptions::default().with_max_points(points));
    let mut area = 0.0;
    for &side in &sides {
        area += best(body.face_area(side, &for_area))?.value();
    }
    let least = area * tolerance.linear();
    let options = for_volume.with_error(least / (4 * sides.len()) as f64);
    let (mut volume, mut error) = (0.0, 0.0);
    for &side in &sides {
        let part = best(body.face_volume(side, &options))?;
        volume += part.value();
        error += part.error();
    }
    for (ring, sign) in [(rings.first(), -1.0), (rings.last(), 1.0)] {
        let cone = ring.map_or(Ok((0.0, 0.0)), |ring| cone_volume(ring))?;
        volume += sign * cone.0;
        error += cone.1;
    }
    if has_inside(volume, error, least) {
        Ok(volume < 0.0)
    } else {
        let volume = volume.abs();
        Err(LoftError::NoInside { volume, area })
    }
}

/// Whether the volume is at least `least` even if it is off by its whole error.
fn has_inside(volume: f64, error: f64, least: f64) -> bool {
    volume.abs() - error >= least
}

/// What was measured, whether or not it is as accurate as was asked.
fn best(measured: Result<Measure, MeasureError>) -> Result<Measure, LoftError> {
    match measured {
        Ok(measure) | Err(MeasureError::ErrorNotReached(measure)) => Ok(measure),
        Err(MeasureError::Topology(error)) => Err(error.into()),
        Err(MeasureError::Geometry(error)) => Err(error.into()),
        Err(_) => Err(GeometryError::Overflow.into()),
    }
}

/// `(1/3) ∫ p · n dA` over the cone from the first corner to the ring, and its
/// error. The ring goes anticlockwise about `n`. On the cone `p · n` is the same as
/// at the corner, so this is a third of the corner times the ring's vector area.
fn cone_volume(ring: &Ring) -> Result<(f64, f64), LoftError> {
    let Some(corner) = ring.first().map(|segment| start_of(&segment.curve)) else {
        return Ok((0.0, 0.0));
    };
    let (mut volume, mut error) = (0.0, 0.0);
    for (axis, height) in [corner.x, corner.y, corner.z].into_iter().enumerate() {
        // Seen against the axis.
        let view = |p: Vector3| {
            let p = [p.x, p.y, p.z];
            Point2::new(p[(axis + 1) % 3], p[(axis + 2) % 3])
        };
        let mut corners = Vec::with_capacity(ring.len());
        let mut area = SignedArea::ZERO;
        for segment in ring {
            let curve = &segment.curve;
            let points = curve.control_points().iter();
            let points: Vec<_> = points.map(|&point| view(point - corner)).collect();
            corners.extend(points.first());
            let curve = NurbsCurve2::new(curve.knots().clone(), points, curve.weights().to_vec())?;
            area = area.plus(curve.chord_area()?);
        }
        area = area.plus(SignedArea::polygon(&corners));
        volume += height * area.value() / 3.0;
        error += height.abs() * (area.bound() + 4.0 * f64::EPSILON * area.value().abs()) / 3.0;
    }
    Ok((volume, error))
}

#[cfg(test)]
mod tests {
    use super::{has_inside, is_beyond_rounding};

    #[test]
    fn an_angle_equal_to_what_rounding_allows_is_a_crease() {
        let allowed = 1e-9_f64;
        assert!(!is_beyond_rounding(allowed.next_down(), allowed));
        assert!(is_beyond_rounding(allowed, allowed));
        assert!(is_beyond_rounding(allowed.next_up(), allowed));
    }

    #[test]
    fn the_error_of_a_volume_counts_against_it() {
        let (least, error) = (1.0, 0.25);
        for sign in [-1.0, 1.0] {
            assert!(!has_inside(sign * 1.25_f64.next_down(), error, least));
            assert!(has_inside(sign * 1.25, error, least));
            assert!(has_inside(sign * 1.25_f64.next_up(), error, least));
        }
    }
}
