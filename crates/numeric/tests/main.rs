//! The integration tests of `numeric`, built as one test binary.
//!
//! Each module below was its own test binary; one binary per crate builds and
//! links far faster. A new file under `tests/` must be declared here, or it
//! does not run: CI checks that every file is.

mod coincidence;
mod degenerate;
mod dot_sums;
mod dot_sums_range;
mod growth_limit;
mod growth_limit_boundaries;
mod limits;
mod orientation;
mod tolerance;
mod tolerance_at_least;
mod tolerance_at_least_boundaries;
mod within_or_at;
