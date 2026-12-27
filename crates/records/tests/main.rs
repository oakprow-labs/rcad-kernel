//! The integration tests of `records`, built as one test binary.
//!
//! Each module below was its own test binary; one binary per crate builds and
//! links far faster. A new file under `tests/` must be declared here, or it
//! does not run: CI checks that every file is.

mod cone;
mod moved;
mod nurbs;
mod records;
mod sphere;
mod surface;
mod torus;
