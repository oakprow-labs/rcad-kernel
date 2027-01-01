//! The integration tests of `kernel`, built as one test binary.
//!
//! Each module below was its own test binary; one binary per crate builds and
//! links far faster. A new file under `tests/` must be declared here, or it
//! does not run: CI checks that every file is.

mod boolean;
mod boolean_contract;
mod boolean_refusals;
mod box_pairs;
mod corpus_hard_inputs;
mod extrude;
mod extrude_boundaries;
mod extrude_holes;
mod extrude_holes_boundaries;
mod hard_cases;
mod layered;
mod layered_sheet;
mod layered_small;
mod layered_stack;
mod locate;
mod locate_corners;
mod locate_curved;
mod locate_spline;
mod loft;
mod loft_boundaries;
mod loft_cap;
mod loft_point;
mod loft_point_start;
mod loft_sharp;
mod measure_agrees;
mod oblique_cuts;
mod operands;
mod report_bodies;
mod report_check;
mod report_join;
mod revolve;
mod revolve_arcs;
mod revolve_boundaries;
mod revolve_cones;
mod revolve_on_axis;
mod revolve_poles;
mod revolve_poles_boundaries;
mod revolve_rims;
mod revolve_ring;
mod revolve_ring_boundaries;
mod revolve_spline_sides;
mod right_way_out;
mod round_trip;
mod sweep;
mod sweep_boundaries;
mod sweep_walls;
mod threads;
mod usage;
mod validation_case;
