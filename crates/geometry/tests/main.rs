//! The integration tests of `geometry`, built as one test binary.
//!
//! Each module below was its own test binary; one binary per crate builds and
//! links far faster. A new file under `tests/` must be declared here, or it
//! does not run: CI checks that every file is.

mod breaks;
mod chord_area;
mod closed_form_pcurve;
mod closed_form_pcurve_bits;
mod closed_form_pcurve_boundaries;
mod closed_form_pcurve_cone;
mod closed_form_pcurve_cone_boundaries;
mod closed_form_pcurve_sphere;
mod closed_form_pcurve_sphere_boundaries;
mod closed_form_pcurve_torus;
mod closed_form_pcurve_torus_boundaries;
mod curvature_boundary;
mod curve_part;
mod derivative_storage;
mod moved_curve_boundaries;
mod moved_curves;
mod moved_sphere_torus;
mod moved_surface_boundaries;
mod moved_surfaces;
mod nearest_point;
mod nearest_point_boundaries;
mod nearest_point_round;
mod nearest_point_round_boundaries;
mod nearest_point_seam;
mod normal_curvatures;
mod range_ends;
mod rigid;
mod rigid_boundaries;
#[path = "seams/main.rs"]
mod seams;
#[path = "shapes/main.rs"]
mod shapes;
mod signed_area;
mod signed_area_boundaries;
mod signed_area_edges;
mod support_types;
mod tangent;
mod tangent_mismatch;
mod tangent_mismatch_boundaries;
mod undefined_normal;
