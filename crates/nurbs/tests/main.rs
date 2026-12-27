//! The integration tests of `nurbs`, built as one test binary.
//!
//! Each module below was its own test binary; one binary per crate builds and
//! links far faster. A new file under `tests/` must be declared here, or it
//! does not run: CI checks that every file is.

// Helpers shared by several test modules, included once.
pub mod arcs;
// `remove_knot/extremes.rs` names `crate::fixtures` inside a test body, which
// was right when `remove_knot` was its own crate. Re-exported here so that
// body is unchanged.
use remove_knot::fixtures;

mod analytic;
mod angle_map;
mod basis;
mod chord_area;
mod chord_area_boundaries;
mod contract;
mod creases;
mod curvature_boundary;
mod curve;
mod curve2;
mod curve_part;
mod derivative_bounds;
mod derivative_bounds_boundaries;
mod derivatives;
mod elevate_degree;
mod first_knot;
mod insert_knot;
mod join;
mod knot_vector;
mod moved_curve;
mod moved_curve_boundaries;
mod moved_surface;
mod moved_surface_boundaries;
mod nearest_point;
mod nearest_point_surface;
mod pcurve_on_plane;
#[path = "remove_knot/main.rs"]
mod remove_knot;
mod reverse;
mod shift_and_scale;
mod sized_tables;
mod spline_circle_creases;
mod split_restrict;
#[path = "surface/main.rs"]
mod surface;
mod surface_creases;
mod surface_creases_nurbs;
mod surface_operations;
mod surface_split;
mod tangent_mismatch;
mod tiny_weights;
mod uneven_weights;
mod wide_derivatives;
mod with_start;
