//! Topology layer of the rcad kernel: how vertices, edges and faces connect,
//! independent of which curves and surfaces they lie on.
//!
//! A [`Body`] owns every entity, and its Euler operators are the only way to
//! change one. Entities refer to each other by [`Handle`];
//! anything that outlives a rebuild refers to them by [`StableId`].

mod arena;
mod body;
mod boundary;
mod collapsed;
mod cut;
mod entities;
mod error;
mod euler;
mod genus;
mod geometric;
mod handle;
mod invert;
mod measure;
mod record;
mod sew;
#[cfg(test)]
mod sew_or_count;
mod spline_crossings;
mod split;
mod stable_id;
mod store;
mod transform;
mod two_bodies;
mod validate;

pub use arena::Arena;
pub use body::{Body, BodyKind};
pub use entities::{CollapsedSideMarker, Edge, Face, HalfEdge, Loop, LoopBoundary, Shell, Vertex};
pub use error::TopologyError;
pub use euler::{Corner, EdgeGeometry, FaceGeometry};
pub use geometric::{GeometricError, Misfit, MisfitKind};
pub use handle::Handle;
pub use measure::{Measure, MeasureError, MeasureOptions};
pub use record::{
    BodyRecord, BoundaryRecord, CollapsedSideRecord, EdgeRecord, FaceRecord, HalfEdgeRecord,
    LoadError, LoopRecord, ParentsRecord, ShellRecord, VertexRecord,
};
pub use stable_id::{IdSource, StableId};
pub use store::Entities;
pub use two_bodies::IdMap;
pub use validate::{Entity, Fault, ValidationError};

// Runs the examples in docs/usage.md as doctests, so the guide cannot drift
// from the API.
#[cfg(doctest)]
#[doc = include_str!("../../../docs/usage.md")]
struct UsageGuide;

// Runs the example in the README as a doctest, for the same reason.
#[cfg(doctest)]
#[doc = include_str!("../../../README.md")]
struct Readme;
