//! The integration tests of `topology`, built as one test binary.
//!
//! Each module below was its own test binary; one binary per crate builds and
//! links far faster. A new file under `tests/` must be declared here, or it
//! does not run: CI checks that every file is.

mod area;
mod area_far_from_origin;
mod arena;
mod body;
mod body_kind;
mod body_kind_boundaries;
mod r#box;
mod cap_boundary;
mod cap_boundary_boundaries;
mod coincidence;
mod collapsed_side;
mod collapsed_side_invert;
mod collapsed_side_operators;
mod cut_edge;
mod cut_edge_boundaries;
mod cylinder;
mod degenerate;
mod entity_tolerance;
mod entity_tolerance_boundaries;
mod euler;
mod examples;
mod free_halfedges;
mod genus;
mod genus_boundaries;
mod geometric_edges;
mod geometric_edges_boundaries;
mod geometric_loops;
mod geometric_loops_boundaries;
mod geometric_rounding;
mod geometric_samples;
mod invert;
mod invert_free;
mod invert_operators;
mod mixed_coincidence;
mod mixed_coincidence_boundaries;
mod nurbs_records;
mod nurbs_surface_records;
mod parents;
mod parents_json;
mod progress_map;
mod records;
mod remove_face;
mod remove_face_boundaries;
mod remove_faces;
mod remove_faces_boundaries;
mod sew_cut_seeded;
mod sew_edges;
mod sew_edges_boundaries;
mod split_edge;
mod stable_ids;
mod tolerance_growth;
mod tolerance_growth_boundaries;
mod tolerance_growth_order_boundaries;
mod transform;
mod transform_boundaries;
mod two_bodies;
mod validate;
mod volume;
mod winding;
mod winding_arcs;
mod winding_splines;
