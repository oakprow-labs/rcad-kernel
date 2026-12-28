//! Behavioural tests for `rcad_geometry::place_loops` (task G8), against the public
//! API only, on every periodic direction: a cylinder's, a cone's and a
//! sphere's `u`, and a torus's `u` and `v`. The loops are built by hand, so
//! every end is an exact number, and the surfaces are evaluated from their
//! definitions in plain `f64`. The private core, which the symmetry of the two
//! directions is tested on, is tested inline in `src/seam/tests.rs`.
//!
//! - `oracles.rs`: the plan's oracles: a patch across the seam against the
//!   same patch with the frame turned by hand, holes whole turns off, and a
//!   face of a full turn.
//! - `bounds.rs`: each threshold at, under and over.
//! - `closed_forms.rs`: the p-curves of `closed_form_pcurve` on each periodic
//!   surface are lines, and place as a turn.
//! - `errors.rs`: the errors, in order.
//! - `range.rs`: the same rules across the stated dynamic range of lengths.

mod bounds;
mod closed_forms;
mod errors;
mod fixtures;
mod oracles;
mod range;
