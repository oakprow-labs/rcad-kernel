//! The integration tests of `test-bodies`, built as one test binary.
//!
//! Each module below was its own test binary; one binary per crate builds and
//! links far faster. A new file under `tests/` must be declared here, or it
//! does not run: CI checks that every file is.

// Helpers shared by several test modules, included once.
pub mod measure;

mod bodies;
mod cells;
mod closure;
mod dev_only;
mod diagonal_cells;
mod integrals;
mod membership;
mod open_loops;
mod partial_turns;
mod placements;
mod revolved_splines;
mod ring_cells;
mod same;
mod thin_bodies;
mod touching;
