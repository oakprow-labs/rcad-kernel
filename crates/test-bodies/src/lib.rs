//! Small solids for tests of other crates, each with the facts a test compares
//! with: its counts, area and volume in closed form.
//!
//! This is test support and is never published. It is only for
//! `[dev-dependencies]`; `tests/dev_only.rs` fails if a crate uses it for
//! anything else. The bodies are built with the Euler operators alone.
//!
//! Each builder takes sizes and a placement:
//!
//! - **Sizes** are in millimetres, from the linear tolerance to [`MAX_MM`],
//!   both included.
//! - **A placement** is a [`Frame`]: where the body's own origin and axes are
//!   in the model. Each builder says where the body is in those axes, its
//!   *local* ones. [`world`] puts them on the model's own. Each coordinate of
//!   the frame's origin is at most [`MAX_MM`] from 0.
//!
//! A builder returns a body that passes `validate()` with the same tolerance,
//! or an error. An edge whose length is within rounding of the tolerance can
//! be refused once it is placed, with
//! [`GeometryError::ExtentBelowTolerance`].
//!
//! Rounding can put an end of a p-curve a few ulps outside its surface's domain,
//! so clamp to the domain before evaluating a surface at a point of a p-curve.

mod blind_hole;
mod block;
pub mod cells;
mod cylinder;
pub mod diagonal_cells;
mod half_cylinder;
pub mod measure;
pub mod membership;
mod place;
pub mod placements;
mod prism;
pub mod ring_cells;
pub mod same;
pub mod touching;

pub use blind_hole::{BlindHole, block_with_blind_hole};
pub use block::block;
pub use cylinder::cylinder;
pub use half_cylinder::half_cylinder;

use geometry::{Frame, GeometryError, Point3, Vector3};
use numeric::Tolerance;
use std::fmt;
use topology::{Body, TopologyError};

/// The largest size, and the largest coordinate of a placement's origin, in
/// millimetres: the 1 km model that the default [`Tolerance`] is meant for.
pub const MAX_MM: f64 = 1e6;

/// A body and what is known about it.
pub struct TestBody {
    pub body: Body,
    pub facts: Facts,
}

/// What a body must have, from its sizes and not from the body. Every body is
/// one shell.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Facts {
    pub vertices: usize,
    /// Half the number of halfedges.
    pub edges: usize,
    pub faces: usize,
    /// Outer loops and holes, of all faces.
    pub loops: usize,
    /// The number of holes right through the solid.
    pub genus: usize,
    /// In mm².
    pub area: f64,
    /// In mm³.
    pub volume: f64,
}

/// Why a body could not be built.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum BodyError {
    /// A size is under the linear tolerance, over [`MAX_MM`] or not finite.
    Size { what: &'static str, value: f64 },
    /// A coordinate of the placement's origin is over [`MAX_MM`] from 0.
    TooFar { origin: Point3 },
    /// A shape could not be made.
    Geometry(GeometryError),
    /// An Euler operator failed.
    Topology(TopologyError),
}

impl fmt::Display for BodyError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Size { what, value } => write!(
                f,
                "{what} is {value} mm, not from the linear tolerance to {MAX_MM}"
            ),
            Self::TooFar { origin } => write!(f, "{origin:?} is over {MAX_MM} mm away"),
            Self::Geometry(e) => e.fmt(f),
            Self::Topology(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for BodyError {}

impl From<GeometryError> for BodyError {
    fn from(e: GeometryError) -> Self {
        Self::Geometry(e)
    }
}

impl From<TopologyError> for BodyError {
    fn from(e: TopologyError) -> Self {
        Self::Topology(e)
    }
}

/// The placement that leaves a body at the origin, along the model's axes.
pub fn world() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        Tolerance::default(),
    )
    .expect("the model's own axes are a frame")
}
