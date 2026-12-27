//! The integration tests of `construct`, built as one test binary.
//!
//! Each module below was its own test binary; one binary per crate builds and
//! links far faster. A new file under `tests/` must be declared here, or it
//! does not run: CI checks that every file is.

// Helpers shared by several test modules, included once.
pub mod common;
#[path = "ends_common/mod.rs"]
pub mod ends_common;
#[path = "path_frames_support/mod.rs"]
pub mod path_frames_support;
#[path = "profile_support/mod.rs"]
pub mod profile_support;

mod circle;
mod collapsed_sides;
mod compatible;
mod compatible_errors;
mod errors;
mod frames_pointwise;
mod frames_pointwise_boundaries;
mod frames_pointwise_thresholds;
mod knot_limit;
mod knot_merge;
mod line;
mod line_up_api;
mod line_up_closed;
mod line_up_closed_boundaries;
mod line_up_counts;
mod line_up_open;
mod line_up_properties;
mod line_up_smooth;
mod line_up_smooth_boundaries;
mod loft;
mod loft_boundaries;
mod loft_ends;
mod loft_ends_boundaries;
mod loft_ends_sharp;
mod loft_errors;
mod loft_joints;
mod loft_neighbour;
mod loft_neighbour_boundaries;
mod loft_neighbour_ported;
mod loft_pieces;
mod loft_point;
mod loft_point_boundaries;
mod loft_properties;
mod loft_segments;
mod loft_sharp;
mod loft_sharp_boundaries;
mod loft_sharp_mismatch;
mod path_frames;
mod path_frames_boundaries;
mod path_frames_returning;
mod path_frames_rounding;
mod path_frames_sphere;
mod path_frames_steps;
mod profile;
mod profile_area;
mod profile_full_turn_reversal;
mod profile_full_turn_reversed_domain;
mod profile_limits;
mod profile_orientation;
mod revolve_arc;
mod revolve_boundaries;
mod revolve_circle;
mod revolve_cone;
mod revolve_line;
mod revolve_line_boundaries;
mod revolve_spline;
mod ruled;
mod spline;
mod split_sections;
mod split_sections_boundaries;
mod split_sections_errors;
mod sweep;
mod sweep_between_samples;
mod sweep_boundaries;
mod sweep_errors;
mod sweep_fold_boundaries;
mod sweep_folds;
mod sweep_long_turns;
mod sweep_loops;
mod sweep_rounding;
