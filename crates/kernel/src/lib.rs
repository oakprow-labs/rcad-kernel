//! Operations that build and change whole bodies.
//!
//! Construction from profiles (extrude, revolve, loft, sweep) comes first,
//! then booleans and the feature tree. Every operation returns its body with
//! one shared kind of change report, a [`Report`]: what became of each entity
//! of the operands, and where each entity of the result came from.
//! [`Report::check`] proves one complete, and [`Report::join`] makes one report
//! of two steps.
//!
//! # Example
//!
//! Two steps, joined into one report that is checked against the operand and the
//! final result.
//!
//! ```
//! use kernel::{EntityRef, Entry, Fate, Inventory, Report};
//! use topology::StableId;
//!
//! let face = |n| EntityRef::face(StableId::new(n).unwrap());
//! let inventory = |ids: &[u64]| {
//!     let mut inventory = Inventory::new();
//!     for &n in ids {
//!         inventory.insert(face(n));
//!     }
//!     inventory
//! };
//!
//! // Step 1 cuts face 1 in two, and keeps face 2.
//! let mut first: Report<&str> = Report::new();
//! first.set(face(2), Entry::Kept);
//! first.set(face(3), Entry::Piece(face(1)));
//! first.set(face(4), Entry::Piece(face(1)));
//! first.check(&[inventory(&[1, 2])], &inventory(&[2, 3, 4]), 0)?;
//!
//! // Step 2 drops face 4 and adds a cap.
//! let mut second: Report<&str> = Report::new();
//! second.set(face(2), Entry::Kept);
//! second.set(face(3), Entry::Kept);
//! second.set(
//!     face(5),
//!     Entry::Made { role: "cap", from: Default::default(), request: Default::default() },
//! );
//! second.mark_removed(face(4));
//! second.check(&[inventory(&[2, 3, 4])], &inventory(&[2, 3, 5]), 0)?;
//!
//! // One report from the original operand to the last result.
//! let both = Report::join(&first, &second)?;
//! both.check(&[inventory(&[1, 2])], &inventory(&[2, 3, 5]), 0)?;
//! assert_eq!(both.entry(face(3)), Some(&Entry::Piece(face(1))));
//! assert_eq!(both.fates()[&face(1)], [Fate::InPieces].into());
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! The crate is above [`topology`], which stores and checks a body and has the
//! Euler operators that these operations are made of. Mathematics on bare
//! curves and surfaces belongs in the crates below, so that it can be tested
//! without a body.

mod boolean;
mod check;
// Nothing calls this yet; new vertices (P5-22) do.
#[cfg_attr(not(test), expect(dead_code))]
mod face_pairs;
mod join;
mod layered;
mod locate;
mod locate_spline;
mod operands;
mod report;

pub use boolean::{
    BooleanError, BooleanFault, BooleanOptions, BooleanResult, InvalidOperandCause, Operand,
    Operation,
};
pub use check::{Inventory, ReportError};
pub use join::JoinError;
pub use layered::{
    LayeredBody, LayeredError, LayeredGeometry, LayeredPart, LayeredRing, LayeredRole,
    LayeredSides, LayeredSurface, build_layered,
};
pub use locate::{LocateError, PointInFace, locate_in_face};
pub use operands::check_operands;
pub use report::{EntityRef, Entry, Fate, Kind, Report};
