//! The integration tests of `intersect`, built as one test binary.
//!
//! A new file under `tests/` must be declared here, or it does not run: CI
//! checks that every file is.

// The checker for results, and the cases the tests build for it.
pub mod curve_curve_support;
pub mod curve_roots;
pub mod fixtures;
pub mod splines;
pub mod support;

mod accepted;
mod boundaries;
mod curve_band_ends;
mod curve_conic;
mod curve_conic_cylinder;
mod curve_conic_cylinder_flat;
mod curve_curve_bends;
mod curve_curve_conics;
mod curve_curve_contacts;
mod curve_curve_cylinder;
mod curve_curve_ellipses;
mod curve_curve_ends;
mod curve_curve_lines;
mod curve_curve_random;
mod curve_curve_sections;
mod curve_curve_splines;
mod curve_curve_splines_random;
mod curve_curve_steps;
mod curve_curve_tips;
mod curve_curve_touches;
mod curve_curve_types;
mod curve_cylinder;
mod curve_plane;
mod curve_spline_band;
mod curve_spline_cylinder;
mod curve_spline_cylinder_oracle;
mod curve_spline_fitted;
mod curve_spline_oracle;
mod curve_spline_plane;
mod curve_surface_types;
mod damaged;
mod damaged_parts;
mod result_types;
mod surface_common;
mod surface_cylinder_branches;
mod surface_cylinder_limits;
mod surface_cylinder_loops;
mod surface_cylinder_sweeps;
mod surface_cylinders;
mod surface_moved_patches;
mod surface_plane_cylinder_conic_limits;
mod surface_plane_cylinder_conic_sweeps;
mod surface_plane_cylinder_conics;
mod surface_plane_cylinder_lines;
mod surface_planes;
mod types;
