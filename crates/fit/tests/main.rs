//! The integration tests of `fit`, built as one test binary.
//!
//! Each module below was its own test binary; one binary per crate builds and
//! links far faster. A new file under `tests/` must be declared here, or it
//! does not run: CI checks that every file is.

// Helpers shared by several test modules, included once.
pub mod support;

mod approximation;
mod corpus_hard_inputs;
mod grid_parameters;
mod grid_pole;
mod grid_surface;
mod interpolation;
mod least_squares;
mod local_interpolation;
mod parameters;
mod parameters_from_distances;
mod parameters_from_distances_boundaries;
mod pcurve_bound;
mod pcurve_boundaries;
mod pcurve_domain_edge;
mod pcurve_fit;
mod pcurve_fit_boundaries;
mod pcurve_later_shapes;
mod pcurve_rounding;
mod pcurve_without_a_map;
mod row_buffer;
mod sag_bound;
mod schoenberg_whitney;
mod shared_knots;
mod solver;
mod solver_size;
mod surface_approximation;
mod tolerance;
mod weighted_rows;
