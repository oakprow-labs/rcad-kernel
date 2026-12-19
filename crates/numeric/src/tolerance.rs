use std::f64::consts::PI;
use std::fmt;

/// A per-entity linear/angular precision, not a global constant.
///
/// Individual edges and vertices may carry a looser linear value than the
/// session default (Parasolid/ACIS-style tolerant modeling) — see
/// docs/design.md's Tolerance model, Tier 2. Such a value is a plain `f64`,
/// and [`Tolerance::with_linear_at_least`] combines it with the session's
/// `Tolerance`. Keeping this a value rather than a constant means call sites
/// do not change.
///
/// # Dynamic range
///
/// The tolerance-to-model-size ratio is the real constraint, not the
/// absolute number. `f64` carries ~15-16 significant decimal digits.
/// [`Tolerance::default`] pairs `1e-5` mm linear precision with a maximum
/// model extent of roughly 1 km (`1e6` mm) before the ratio (`1e11`)
/// exhausts the available guard band — beyond that, two points meant to be
/// farther apart than the tolerance can round to the same `f64` and be
/// reported as coincident even though they shouldn't be. The exact predicates
/// ([`orient2d`](crate::orient2d), [`orient3d`](crate::orient3d) and
/// [`coincident`](crate::coincident)) do not lift this limit: the difference
/// is lost when the coordinates are rounded to `f64`, before any comparison
/// sees them.
///
/// # 100x guard band
///
/// Geometry that is not *intended* to be coincident should be kept more
/// than 100x the linear precision apart (100x the angular precision for
/// parallelism). Raw precision is a floor to stay away from, not a target
/// to design against — features spaced only a few multiples of tolerance
/// apart are one rounding error away from misclassification.
///
/// # Growth limit
///
/// The value stored on a vertex or an edge may be larger than the session's,
/// but not without bound: it must be at most
/// [`max_entity_linear`](Tolerance::max_entity_linear), which is
/// [`GROWTH_LIMIT`](Tolerance::GROWTH_LIMIT) times the session's linear value.
/// The limit sits well inside the 100x guard band above, so a loosened entity
/// does not reach geometry that was kept clear of it. The topology crate's
/// `validate` and `validate_structure` refuse a larger stored value.
///
/// The limit is the `f64` product, rounded to nearest, and a stored value is
/// compared with it as plain `f64`. For a decimal session value that
/// product can be one step under the decimal ten times: with a linear value
/// of `1e-6` the limit is `9.999999999999999e-6`, so the literal `1e-5` is
/// above it. With `1e-5` the product is exactly the literal `1e-4`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Tolerance {
    linear: f64,
    angular: f64,
}

/// Error returned by [`Tolerance::new`].
///
/// Local to `numeric` rather than a shared kernel-wide error type: this was
/// the first fallible API in the codebase, and each crate has since kept its
/// own error type (see docs/decisions/before-initial-commit-2.md).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ToleranceError {
    /// A linear or angular value was not a positive, finite number.
    NotPositiveFinite,
}

impl fmt::Display for ToleranceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotPositiveFinite => {
                write!(f, "tolerance values must be positive and finite")
            }
        }
    }
}

impl std::error::Error for ToleranceError {}

impl Tolerance {
    /// How many times the session's linear tolerance the value stored on a
    /// vertex or an edge may be. See
    /// [`max_entity_linear`](Self::max_entity_linear).
    pub const GROWTH_LIMIT: f64 = 10.0;

    /// The largest model extent, as a multiple of the linear tolerance: the
    /// dynamic range of docs/design.md.
    pub const DYNAMIC_RANGE: f64 = 1e11;

    /// How many times the linear tolerance apart geometry that is not meant
    /// to coincide must be kept, and more than that: exactly at it is too
    /// close.
    pub const GUARD_BAND: f64 = 100.0;

    /// Constructs a `Tolerance`, rejecting non-positive or non-finite
    /// values (negative, zero, NaN, or infinite) for either field.
    pub fn new(linear: f64, angular: f64) -> Result<Self, ToleranceError> {
        if is_positive_finite(linear) && is_positive_finite(angular) {
            Ok(Self { linear, angular })
        } else {
            Err(ToleranceError::NotPositiveFinite)
        }
    }

    /// This tolerance with its linear value raised to `linear`, if that is
    /// larger. The angular value is kept.
    ///
    /// The comparison is strict: a `linear` equal to or below this one gives
    /// back `self` bit for bit, and a larger one is used exactly as given. So
    /// the result's linear value is always one of the two inputs, and the
    /// order of several calls does not matter.
    ///
    /// Used to widen the session's tolerance by the stored value of a vertex
    /// or an edge.
    ///
    /// # Errors
    ///
    /// [`ToleranceError::NotPositiveFinite`] if `linear` is zero (either
    /// sign), negative, NaN or infinite. This is checked before the
    /// comparison, so an invalid value below this tolerance is still an error.
    pub fn with_linear_at_least(self, linear: f64) -> Result<Self, ToleranceError> {
        if !is_positive_finite(linear) {
            return Err(ToleranceError::NotPositiveFinite);
        }
        if linear > self.linear {
            Ok(Self { linear, ..self })
        } else {
            Ok(self)
        }
    }

    /// The largest linear tolerance a vertex or an edge may store under this
    /// session tolerance: [`GROWTH_LIMIT`](Self::GROWTH_LIMIT) times
    /// [`linear`](Self::linear), rounded to nearest in `f64`. A stored value
    /// passes when it is `<=` this, so one exactly equal to it does.
    ///
    /// The angular value does not matter. Where the product overflows the
    /// result is `+inf`, and then every finite value passes.
    pub fn max_entity_linear(&self) -> f64 {
        Self::GROWTH_LIMIT * self.linear
    }

    /// The largest extent a model may have under this tolerance:
    /// [`DYNAMIC_RANGE`](Self::DYNAMIC_RANGE) times
    /// [`linear`](Self::linear), rounded to nearest in `f64`. An extent passes
    /// when it is `<=` this, so one exactly equal to it does.
    ///
    /// With the default `1e-5` the product is `1000000.0000000001`. The angular
    /// value does not matter. Where the product overflows the result is
    /// `+inf`.
    pub fn max_extent(&self) -> f64 {
        Self::DYNAMIC_RANGE * self.linear
    }

    /// The distance that geometry not meant to coincide must exceed:
    /// [`GUARD_BAND`](Self::GUARD_BAND) times [`linear`](Self::linear),
    /// rounded to nearest in `f64`. A distance passes when it is `>` this, so
    /// one exactly equal to it does not; compare with
    /// [`within_or_at`](crate::within_or_at).
    ///
    /// The angular value does not matter. Where the product overflows the
    /// result is `+inf`.
    pub fn guard_band(&self) -> f64 {
        Self::GUARD_BAND * self.linear
    }

    /// The linear precision, in millimetres.
    pub fn linear(&self) -> f64 {
        self.linear
    }

    /// The angular precision, in radians.
    pub fn angular(&self) -> f64 {
        self.angular
    }

    /// True if `value` is within linear tolerance of zero.
    pub fn is_zero(&self, value: f64) -> bool {
        value.abs() < self.linear
    }

    /// True if `a` and `b` are within linear tolerance of each other.
    ///
    /// Not transitive: `eq_within(a, b)` and `eq_within(b, c)` do not imply
    /// `eq_within(a, c)`. Callers building a coincidence chain (e.g.
    /// `validate()`) must check transitivity explicitly rather than
    /// relying on this pairwise. Plain `f64`, not exact: vertex coincidence
    /// uses [`coincident`](crate::coincident) instead.
    pub fn eq_within(&self, a: f64, b: f64) -> bool {
        (a - b).abs() < self.linear
    }

    /// True if `angle` (radians between two directions, assumed already in
    /// `[-PI, PI]` — e.g. an `atan2` result — with no wraparound
    /// normalization) is within angular tolerance of parallel (`0`) or
    /// antiparallel (`PI`). A direction and its reverse are the same line
    /// for most CAD purposes (see docs/decisions/before-initial-commit-2.md).
    pub fn is_parallel(&self, angle: f64) -> bool {
        let magnitude = angle.abs();
        magnitude < self.angular || (magnitude - PI).abs() < self.angular
    }
}

impl Default for Tolerance {
    /// Parasolid-matching defaults: `1e-5` mm linear, `1e-11` rad angular.
    ///
    /// Chosen to match Parasolid's published precision conventions: for
    /// geometry produced to them, a tighter tolerance than the source kernel's
    /// turns valid bodies into leaky ones.
    fn default() -> Self {
        Self::new(1e-5, 1e-11).expect("default tolerance values are positive and finite")
    }
}

fn is_positive_finite(value: f64) -> bool {
    value.is_finite() && value > 0.0
}
