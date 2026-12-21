//! Numeric primitives for the rcad kernel.
//!
//! The orientation predicates ([`orient2d`], [`orient3d`]) and vertex coincidence
//! ([`coincident`]) are exact: they give the answer for the `f64` values passed in, with no
//! rounding. Coincidence is strict: points exactly a tolerance apart are apart.
//! [`within_or_at`] is its partner for "or exactly at".
//! [`compare_dot_sums`] orders two sums of dot products the same way. The comparisons on
//! [`Tolerance`] stay plain `f64`, by design (see docs/design.md).

mod coincidence;
mod dot_sums;
mod exact;
mod expansion;
mod orientation;
mod tolerance;

pub use coincidence::{coincident, within_or_at};
pub use dot_sums::compare_dot_sums;
pub use orientation::{Sign, orient2d, orient3d};
pub use tolerance::{Tolerance, ToleranceError};
