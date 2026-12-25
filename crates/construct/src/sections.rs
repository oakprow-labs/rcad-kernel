//! Lining up the sections of a loft.
//!
//! Before a surface is fitted through several sections, each of them must run the same way
//! round and, if closed, start at the matching place. [`line_up_sections`] checks that the
//! sections can be paired up and then turns and moves the start of each one to the previous
//! one. The caller says which segments belong together by giving the same number of them in
//! each section; the kernel only chooses the direction and the start, and says what it did.
//!
//! A section is a list of segments, each a [`NurbsCurve`], one after the next. Its *joint* `j`
//! is the first control point of segment `j`, read as it is, with no evaluation. An open section
//! of `n` segments has `n + 1` joints (the last is the last control point of the last segment);
//! a closed one has `n`. A section is closed when the end of its last segment is strictly
//! closer to the start of its first than the linear tolerance.
//!
//! Section 0 is the reference and never changes. Each later section is compared with the one
//! before it *as already lined up*, so a loft may bend more than a right angle in all.
//! The twist between two sections is the sum of the squared distances between their
//! corresponding joints, compared exactly (see [`numeric::compare_dot_sums`]): the least twist
//! wins, and an exact tie keeps the section as given, or takes the smallest shift.
//!
//! * An open section is turned (its segments in the other order, each reversed) if that
//!   brings its joints nearer to the previous section's.
//! * A closed section is turned if its vector area points away from the previous one's (more
//!   than a right angle between them), and then its list of segments is rotated to the start
//!   of least twist.
//! * A closed section of one segment, which has no joint to choose, starts at the point of the
//!   curve nearest to the previous start, after moving the two sections' centres together. If
//!   a knot is closer to that point than an eighth of the linear tolerance, it starts there.
//!
//! [`LineUpOptions::as_given`] turns all of this off: the sections are checked and come back as
//! they are.

mod area;
mod smooth;
mod split;

pub use split::{MatchPoint, MatchPoints, split_sections_at};

use crate::ConstructError;
use geometry::GeometryError;
use numeric::{Tolerance, compare_dot_sums};
use nurbs::NurbsCurve;
use std::cmp::Ordering;

/// What [`line_up_sections`] may do.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub struct LineUpOptions {
    /// Use the sections exactly as given: no turn, no start move. Off by default. The sections
    /// are still checked for gaps, counts and closure.
    pub as_given: bool,
}

impl LineUpOptions {
    /// Sets [`as_given`](Self::as_given).
    #[must_use]
    pub const fn with_as_given(mut self, as_given: bool) -> Self {
        self.as_given = as_given;
        self
    }
}

/// Where the start of a section went.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum StartMove {
    /// The start was not moved.
    Unchanged,
    /// New segment `j` is segment `(j + k) % n` of the section (as turned, if it was turned),
    /// for this `k` in `1..n`. The segments themselves are untouched.
    Segment(usize),
    /// A section of one smooth closed segment now starts at this parameter of the section (as
    /// turned, if it was turned), through [`NurbsCurve::with_start`]. The domain is unchanged.
    Parameter(f64),
}

/// What was done to one section.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct SectionChange {
    /// The section's segments were put in the other order and each was reversed.
    pub turned: bool,
    /// Then the start was moved like this.
    pub start: StartMove,
}

impl SectionChange {
    /// A change that turned the section or not, then moved its start like this.
    #[must_use]
    pub const fn new(turned: bool, start: StartMove) -> Self {
        Self { turned, start }
    }
}

/// The lined-up sections, and what was done to each.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct LinedUp {
    /// The sections, in the order given.
    pub sections: Vec<Vec<NurbsCurve>>,
    /// One change per section, in order. The first is always `{ turned: false, start:
    /// Unchanged }`.
    pub changes: Vec<SectionChange>,
}

const UNCHANGED: SectionChange = SectionChange {
    turned: false,
    start: StartMove::Unchanged,
};

type Joint = [f64; 3];

/// Turns and starts each section like the one before it.
///
/// `sections` is the list of sections, each a list of segments. Nothing is changed in place:
/// the result holds new sections, and says for each what was done.
///
/// # What is checked, and in which order
///
/// Every section, in index order, is checked for the first of:
/// 1. [`ConstructError::EmptySection`]: no segments;
/// 2. [`ConstructError::SectionGap`]: the end of a segment is not strictly closer than
///    `tolerance.linear()` to the start of the next (the first such segment is named);
/// 3. [`ConstructError::SegmentCount`]: a count different from section 0's.
///
/// Then [`ConstructError::MixedSectionClosure`], unless all sections are open or all closed.
/// No sections give `Ok` with none; one section comes back as it is. With
/// [`LineUpOptions::as_given`] the sections come back as they are after these checks.
///
/// Otherwise, section 0 stays and each later one is lined up with its predecessor as lined up.
/// Closed sections must have an orientation: [`ConstructError::NoOrientation`] if the length of
/// the vector area is less than the perimeter times the linear tolerance (equal is accepted);
/// [`ConstructError::OrientationsAtRightAngles`] if two sections' vector areas are less than
/// `tolerance.angular()` from a right angle. The first section in index order that fails is
/// named, and a check of the structure in any section comes before all of these.
/// A section of one closed segment may also fail with [`ConstructError::AmbiguousStart`].
///
/// Errors of [`NurbsCurve::reversed`] and [`NurbsCurve::with_start`] come back as
/// [`ConstructError::Nurbs`], unchanged, except that a crease at the closing joint of a section
/// of one segment only leaves its start where it is, and that errors in evaluating a curve are
/// [`ConstructError::Geometry`].
///
/// The closing joint is a crease if its angle is `tolerance.angular()` or more (`>=`) and also
/// at least what rounding can cause: 64 roundings of the largest coordinate over the shorter
/// leg of the control polygon there, legs under a hundredth of `tolerance.linear()` (`<`) not
/// counted. A smaller angle, as a circle far from the origin has, does not keep the start.
/// A start a rounding length from a knot of the curve itself is the one case that is not
/// told from a crease: see `docs/enhancements.md`.
pub fn line_up_sections(
    sections: &[Vec<NurbsCurve>],
    options: LineUpOptions,
    tolerance: Tolerance,
) -> Result<LinedUp, ConstructError> {
    let Some(closed) = check_structure(sections, tolerance)? else {
        return Ok(LinedUp {
            sections: Vec::new(),
            changes: Vec::new(),
        });
    };
    if options.as_given || sections.len() == 1 {
        return Ok(LinedUp {
            sections: sections.to_vec(),
            changes: vec![UNCHANGED; sections.len()],
        });
    }

    let mut lined: Vec<Vec<NurbsCurve>> = Vec::with_capacity(sections.len());
    let mut changes = Vec::with_capacity(sections.len());
    lined.push(sections[0].clone());
    changes.push(UNCHANGED);
    if closed {
        let mut previous = area::measure(&lined[0])?;
        previous.check(0, tolerance)?;
        for (index, given) in sections.iter().enumerate().skip(1) {
            let (section, change, measure) =
                line_up_closed(index, &lined[index - 1], &previous, given, tolerance)?;
            lined.push(section);
            changes.push(change);
            previous = measure;
        }
    } else {
        for given in &sections[1..] {
            let (section, turned) = line_up_open(&lined[lined.len() - 1], given)?;
            lined.push(section);
            changes.push(SectionChange {
                turned,
                start: StartMove::Unchanged,
            });
        }
    }
    Ok(LinedUp {
        sections: lined,
        changes,
    })
}

/// `(a - b).length()` of two control points.
fn distance(a: geometry::Point3, b: geometry::Point3) -> f64 {
    (a - b).length()
}

fn first_point(curve: &NurbsCurve) -> geometry::Point3 {
    curve.control_points()[0]
}

fn last_point(curve: &NurbsCurve) -> geometry::Point3 {
    curve.control_points()[curve.control_points().len() - 1]
}

fn joint(p: geometry::Point3) -> Joint {
    [p.x, p.y, p.z]
}

/// Pass 1. `None` if there are no sections, else whether they are all closed.
fn check_structure(
    sections: &[Vec<NurbsCurve>],
    tolerance: Tolerance,
) -> Result<Option<bool>, ConstructError> {
    let linear = tolerance.linear();
    let expected = sections.first().map(Vec::len);
    for (section, segments) in sections.iter().enumerate() {
        if segments.is_empty() {
            return Err(ConstructError::EmptySection { section });
        }
        for (segment, pair) in segments.windows(2).enumerate() {
            let gap = distance(last_point(&pair[0]), first_point(&pair[1]));
            // Strictly under the tolerance joins; at it is a gap.
            if gap >= linear {
                return Err(ConstructError::SectionGap {
                    section,
                    segment,
                    distance: gap,
                });
            }
        }
        if let Some(expected) = expected
            && segments.len() != expected
        {
            return Err(ConstructError::SegmentCount {
                section,
                expected,
                found: segments.len(),
            });
        }
    }
    let is_closed = |segments: &Vec<NurbsCurve>| {
        distance(
            last_point(&segments[segments.len() - 1]),
            first_point(&segments[0]),
        ) < linear
    };
    let open = sections.iter().position(|s| !is_closed(s));
    let closed = sections.iter().position(is_closed);
    match (open, closed) {
        (Some(open), Some(closed)) => Err(ConstructError::MixedSectionClosure { open, closed }),
        (None, Some(_)) => Ok(Some(true)),
        (_, None) => Ok(sections.first().map(|_| false)),
    }
}

/// The section's segments in the other order, each reversed.
fn turn(section: &[NurbsCurve]) -> Result<Vec<NurbsCurve>, ConstructError> {
    let mut turned = Vec::with_capacity(section.len());
    for curve in section.iter().rev() {
        turned.push(curve.reversed()?);
    }
    Ok(turned)
}

/// The `n + 1` joints of an open section.
fn open_joints(section: &[NurbsCurve]) -> Vec<Joint> {
    let mut joints: Vec<Joint> = section.iter().map(|c| joint(first_point(c))).collect();
    joints.push(joint(last_point(&section[section.len() - 1])));
    joints
}

/// The `n + 1` joints of an open section once turned: each segment's end, last segment first,
/// and then the start of the first.
fn turned_open_joints(section: &[NurbsCurve]) -> Vec<Joint> {
    let mut joints: Vec<Joint> = section.iter().rev().map(|c| joint(last_point(c))).collect();
    joints.push(joint(first_point(&section[0])));
    joints
}

/// The `n` joints of a closed section.
fn closed_joints(section: &[NurbsCurve]) -> Vec<Joint> {
    section.iter().map(|c| joint(first_point(c))).collect()
}

fn not_finite() -> ConstructError {
    ConstructError::Geometry(GeometryError::NonFinitePoint)
}

/// Whether `candidate` has less twist than `best` against `reference`: whether
/// `sum reference_j . candidate_j` is greater, exactly.
fn nearer(
    reference: &[Joint],
    candidate: &[Joint],
    best: &[Joint],
) -> Result<bool, ConstructError> {
    match compare_dot_sums(reference, candidate, best) {
        Some(order) => Ok(order == Ordering::Greater),
        // Control points are finite, and the three lists have the length of the section.
        None => Err(not_finite()),
    }
}

/// An open section, turned if its joints are then strictly nearer to the previous section's.
fn line_up_open(
    previous: &[NurbsCurve],
    given: &[NurbsCurve],
) -> Result<(Vec<NurbsCurve>, bool), ConstructError> {
    let reference = open_joints(previous);
    if nearer(&reference, &turned_open_joints(given), &open_joints(given))? {
        Ok((turn(given)?, true))
    } else {
        Ok((given.to_vec(), false))
    }
}

/// A closed section: turned if its area points away from the previous section's, then started
/// where it has the least twist. Returns the section, what was done, and its measure.
fn line_up_closed(
    index: usize,
    previous: &[NurbsCurve],
    reference: &area::Measure,
    given: &[NurbsCurve],
    tolerance: Tolerance,
) -> Result<(Vec<NurbsCurve>, SectionChange, area::Measure), ConstructError> {
    let measure = area::measure(given)?;
    measure.check(index, tolerance)?;
    let turned = measure.is_opposite(index, reference, tolerance)?;
    let mut section = if turned { turn(given)? } else { given.to_vec() };
    let mut start = StartMove::Unchanged;
    if section.len() >= 2 {
        let shift = best_shift(&closed_joints(previous), &closed_joints(&section))?;
        if shift != 0 {
            section.rotate_left(shift);
            start = StartMove::Segment(shift);
        }
    } else if let Some((moved, parameter)) =
        smooth::line_up_start(index, &previous[0], &section[0], tolerance)?
    {
        section[0] = moved;
        start = StartMove::Parameter(parameter);
    }
    // The measure of what is returned, which a turn or a move changes in the last bits.
    let measure = if turned || start != StartMove::Unchanged {
        area::measure(&section)?
    } else {
        measure
    };
    Ok((section, SectionChange { turned, start }, measure))
}

/// The shift `k` in `0..n` with the greatest `sum_j a_j . b_{(j + k) % n}`; the smallest on a
/// tie.
fn best_shift(a: &[Joint], b: &[Joint]) -> Result<usize, ConstructError> {
    let n = b.len();
    let shifted = |k: usize| -> Vec<Joint> { (0..n).map(|j| b[(j + k) % n]).collect() };
    let mut best = 0;
    let mut best_joints = shifted(0);
    for k in 1..n {
        let candidate = shifted(k);
        if nearer(a, &candidate, &best_joints)? {
            best = k;
            best_joints = candidate;
        }
    }
    Ok(best)
}
