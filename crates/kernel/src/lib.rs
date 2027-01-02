//! Operations that build and change whole bodies.
//!
//! Construction from profiles (extrude, revolve, loft, sweep) comes first,
//! then booleans and the feature tree. [`boolean`] unites, intersects and
//! subtracts two solids, within the limits that it lists. So far [`extrude_solid`] and
//! [`extrude_sheet`] push a profile, with any holes, along a vector, and
//! [`revolve_solid`] turns one without holes about an axis in its plane, part of
//! the way or all of it. Every operation returns its body with one shared kind of
//! change report, a [`Report`]: what became of each entity of the operands, and
//! where each entity of the result came from. [`Report::check`] proves one
//! complete, and [`Report::join`] makes one report of two steps.
//!
//! [`loft_solid`] and [`loft_sheet`] put a side for each segment through a row of
//! closed sections, smooth across them or straight from each to the next. A section
//! between the ends can be sharp, which gives a layer of sides of its own, and the first
//! or the last, or both, can be a point, where the sides meet with no cap.
//!
//! [`sweep_solid`] and [`sweep_sheet`] carry a profile, with any holes, along an
//! open smooth path, to a tolerance.
//!
//! # Example
//!
//! Two steps, joined into one report that is checked against the operand and the
//! final result.
//!
//! ```
//! use rcad_kernel::{EntityRef, Entry, Fate, Inventory, Report};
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
//! # Example: an extruded solid
//!
//! The [`Profile`](construct::Profile) finds its own plane, and the vector may
//! lean.
//!
//! ```
//! use construct::{Profile, ProfileCurve};
//! use geometry::{GeometryError, Line, Point3, Vector3};
//! use rcad_kernel::{Entry, LayeredRole, extrude_solid};
//! use numeric::Tolerance;
//! use std::collections::BTreeSet;
//! use topology::{IdSource, MeasureOptions};
//!
//! let tolerance = Tolerance::default();
//! let rectangle = |low: [f64; 2], high: [f64; 2]| -> Result<Vec<_>, GeometryError> {
//!     let corners = [low, [high[0], low[1]], high, [low[0], high[1]]];
//!     let corners = corners.map(|[x, y]| Point3::new(x, y, 0.0));
//!     let edge = |i: usize| Line::between(corners[i], corners[(i + 1) % 4], tolerance);
//!     (0..4).map(|i| edge(i).map(ProfileCurve::Line)).collect()
//! };
//! // 4 by 3 mm, with a hole of 1 by 1 mm.
//! let outline = rectangle([0.0, 0.0], [4.0, 3.0])?;
//! let hole = rectangle([1.0, 1.0], [2.0, 2.0])?;
//! let profile = Profile::new(outline, vec![hole], tolerance.angular(), tolerance)?;
//!
//! // Down and to one side. The volume is the area, 11 mm², times the height, 5 mm.
//! let vector = Vector3::new(1.0, 0.0, -5.0);
//! let made = extrude_solid(&profile, vector, tolerance, IdSource::new())?;
//! let volume = made.body().volume(&MeasureOptions::default())?;
//! assert!((volume.value() - 55.0).abs() < 1e-9);
//!
//! // The report has a side for each edge of the profile: four of the outline, and
//! // then the four walls of the tunnel.
//! let mut sides = BTreeSet::<usize>::new();
//! for (_, entry) in made.report().entries() {
//!     if let Entry::Made { role: LayeredRole::Side { .. }, request, .. } = entry {
//!         sides.extend(request);
//!     }
//! }
//! assert!(sides.into_iter().eq(0..8));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Example: a revolved solid
//!
//! ```
//! use construct::{Profile, ProfileCurve};
//! use geometry::{Circle, Frame, GeometryError, Line, ParameterRange, Point3, Vector3};
//! use rcad_kernel::revolve_solid;
//! use numeric::Tolerance;
//! use nurbs::NurbsCurve;
//! use std::f64::consts::{FRAC_PI_2, PI, TAU};
//! use topology::{IdSource, MeasureOptions};
//!
//! let tolerance = Tolerance::default();
//! // 2 mm high, and from `near` to 3 mm away from the y axis.
//! let rectangle = |near: f64| -> Result<Vec<ProfileCurve>, GeometryError> {
//!     let corners = [(near, 0.0), (3.0, 0.0), (3.0, 2.0), (near, 2.0)];
//!     let corners = corners.map(|(x, y)| Point3::new(x, y, 0.0));
//!     let edge = |i: usize| Line::between(corners[i], corners[(i + 1) % 4], tolerance);
//!     (0..4).map(|i| edge(i).map(ProfileCurve::Line)).collect()
//! };
//! let (origin, up) = (Point3::new(0.0, 0.0, 0.0), Vector3::new(0.0, 1.0, 0.0));
//!
//! // A quarter turn about the y axis. By Pappus's theorem the volume is the area,
//! // 4 mm², times the way of its centre, which is 2 mm from the axis.
//! let profile = Profile::new(rectangle(1.0)?, vec![], tolerance.angular(), tolerance)?;
//! let made = revolve_solid(&profile, origin, up, FRAC_PI_2, tolerance, IdSource::new())?;
//! let volume = made.body().volume(&MeasureOptions::default())?;
//! assert!((volume.value() - 4.0 * PI).abs() < 1e-9);
//!
//! // All the way round it makes a ring: two flat faces and two walls.
//! let made = revolve_solid(&profile, origin, up, TAU, tolerance, IdSource::new())?;
//! let volume = made.body().volume(&MeasureOptions::default())?;
//! assert!((volume.value() - 16.0 * PI).abs() < 1e-9);
//! assert_eq!(made.body().faces().len(), 4);
//!
//! // With an edge on the axis it makes a cylinder.
//! let profile = Profile::new(rectangle(0.0)?, vec![], tolerance.angular(), tolerance)?;
//! let made = revolve_solid(&profile, origin, up, TAU, tolerance, IdSource::new())?;
//! let volume = made.body().volume(&MeasureOptions::default())?;
//! assert!((volume.value() - 18.0 * PI).abs() < 1e-9);
//! assert_eq!(made.body().faces().len(), 3);
//!
//! // Half a circle of radius 3 as a spline, with its ends on the axis, makes a ball. It
//! // has one face, a pole at each end and the seam between them.
//! let (x, z) = (Vector3::new(1.0, 0.0, 0.0), Vector3::new(0.0, 0.0, 1.0));
//! let half_turn = ParameterRange::new(-FRAC_PI_2, FRAC_PI_2)?;
//! let half = Circle::new(Frame::new(origin, z, x, tolerance)?, 3.0, half_turn, tolerance)?;
//! let half = ProfileCurve::Spline(NurbsCurve::from_circle(&half)?);
//! let ends = [3.0, -3.0].map(|y| Point3::new(0.0, y, 0.0));
//! let back = Line::between(ends[0], ends[1], tolerance)?;
//! let edges = vec![half, ProfileCurve::Line(back)];
//! let profile = Profile::new(edges, vec![], tolerance.angular(), tolerance)?;
//! let made = revolve_solid(&profile, origin, up, TAU, tolerance, IdSource::new())?;
//! let volume = made.body().volume(&MeasureOptions::default())?;
//! assert!((volume.value() - 36.0 * PI).abs() < 1e-9);
//! assert_eq!([made.body().vertices().len(), made.body().edges().len()], [2, 1]);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Example: a lofted solid
//!
//! ```
//! use construct::LoftSection;
//! use geometry::{Line, Point3};
//! use rcad_kernel::{LoftBodyOptions, loft_solid};
//! use numeric::Tolerance;
//! use nurbs::NurbsCurve;
//! use topology::{IdSource, MeasureOptions};
//!
//! let tolerance = Tolerance::default();
//! // A square of 2 `half` by 2 `half`, `z` up: one segment for each side.
//! let square = |half: f64, z: f64| -> Result<LoftSection, Box<dyn std::error::Error>> {
//!     let corners = [(-half, -half), (half, -half), (half, half), (-half, half)];
//!     let corners = corners.map(|(x, y)| Point3::new(x, y, z));
//!     let mut segments = Vec::new();
//!     for i in 0..4 {
//!         let side = Line::between(corners[i], corners[(i + 1) % 4], tolerance)?;
//!         segments.push(NurbsCurve::from_line(&side)?);
//!     }
//!     Ok(LoftSection::curves(segments))
//! };
//! let sections = [square(1.0, 0.0)?, square(2.0, 3.0)?, square(1.0, 6.0)?];
//!
//! // Straight between the sections: two frustums of 28 mm³, with a crease where they
//! // meet. There are four sides to each, and two caps.
//! let options = LoftBodyOptions::ruled();
//! let ruled = loft_solid(&sections, options, tolerance, IdSource::new())?;
//! assert_eq!(ruled.body().faces().len(), 10);
//! let volume = ruled.body().volume(&MeasureOptions::default())?;
//! assert!((volume.value() - 56.0).abs() < 1e-9);
//!
//! // Smooth across the middle section, it has one side for each segment and bulges.
//! let options = LoftBodyOptions::default();
//! let smooth = loft_solid(&sections, options, tolerance, IdSource::new())?;
//! assert_eq!(smooth.body().faces().len(), 6);
//! let volume = smooth.body().volume(&MeasureOptions::default())?;
//! assert!((volume.value() - 68.8).abs() < 1e-9);
//!
//! // A section between the ends can be marked sharp: each side of the smooth loft
//! // is then two, one in each layer, and the volume is the ruled loft's again.
//! let marked = [sections[0].clone(), sections[1].clone().sharp(), sections[2].clone()];
//! let options = LoftBodyOptions::default();
//! let sharp = loft_solid(&marked, options, tolerance, IdSource::new())?;
//! assert_eq!(sharp.body().faces().len(), 10);
//! let volume = sharp.body().volume(&MeasureOptions::default())?;
//! assert!((volume.value() - 56.0).abs() < 1e-9);
//!
//! // The last section can be a point. The first square and a point 3 mm above its
//! // middle make a pyramid of 4 mm³, with a side for each segment and the base.
//! let apex = LoftSection::point(Point3::new(0.0, 0.0, 3.0));
//! let pyramid = [sections[0].clone(), apex];
//! let options = LoftBodyOptions::default();
//! let pyramid = loft_solid(&pyramid, options, tolerance, IdSource::new())?;
//! assert_eq!(pyramid.body().faces().len(), 5);
//! let volume = pyramid.body().volume(&MeasureOptions::default())?;
//! assert!((volume.value() - 4.0).abs() < 1e-9);
//!
//! // The first section can be a point too, and both ends can be. The first square
//! // between two points, 3 mm above and below it, makes two pyramids of four sides
//! // each, and no cap at all.
//! let [above, below] = [3.0, -3.0].map(|z| LoftSection::point(Point3::new(0.0, 0.0, z)));
//! let double = [above, sections[0].clone(), below];
//! let options = LoftBodyOptions::ruled();
//! let double = loft_solid(&double, options, tolerance, IdSource::new())?;
//! assert_eq!(double.body().faces().len(), 8);
//! let volume = double.body().volume(&MeasureOptions::default())?;
//! assert!((volume.value() - 8.0).abs() < 1e-9);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Example: a swept solid
//!
//! ```
//! use construct::{FrameRule, Profile, ProfileCurve, SweepLimits};
//! use fit::FitTolerance;
//! use geometry::{Circle, Frame, GeometryError, ParameterRange, Point3, Vector3};
//! use rcad_kernel::{SweepBodyOptions, SweepPlacement, sweep_solid};
//! use numeric::Tolerance;
//! use std::f64::consts::{FRAC_PI_2, PI, TAU};
//! use topology::{IdSource, MeasureOptions};
//!
//! let tolerance = Tolerance::default();
//! let frame = Frame::new(
//!     Point3::new(0.0, 0.0, 0.0),
//!     Vector3::new(0.0, 0.0, 1.0),
//!     Vector3::new(1.0, 0.0, 0.0),
//!     tolerance,
//! )?;
//! // A pipe, drawn about the origin: 2 mm across with a bore of 1 mm.
//! let ring = |radius: f64| -> Result<Vec<ProfileCurve>, GeometryError> {
//!     let turn = ParameterRange::new(0.0, TAU)?;
//!     let circle = Circle::new(frame, radius, turn, tolerance)?;
//!     Ok(vec![ProfileCurve::Circle(circle)])
//! };
//! let profile = Profile::new(ring(1.0)?, vec![ring(0.5)?], tolerance.angular(), tolerance)?;
//!
//! // Along a quarter of a circle of radius 10, on the frame at its start.
//! let path = Circle::new(frame, 10.0, ParameterRange::new(0.0, FRAC_PI_2)?, tolerance)?;
//! let rule = FrameRule::RotationMinimising { start: Vector3::new(0.0, 0.0, 1.0) };
//! let limits = SweepLimits::new(FitTolerance::new(1e-4)?);
//! let options = SweepBodyOptions::new(rule, limits).with_placement(SweepPlacement::InFrame);
//! let pipe = sweep_solid(&profile, &path, options, tolerance, IdSource::new())?;
//!
//! // By Pappus and Guldin the volume is the area times the length of the path, here
//! // within the sweep's tolerance times the area of the surface.
//! let volume = pipe.body().volume(&MeasureOptions::default().with_error(1e-4))?;
//! assert!((volume.value() - 0.75 * PI * 10.0 * FRAC_PI_2).abs() < 0.05);
//! // Two caps, the outside and the bore.
//! assert_eq!(pipe.body().faces().len(), 4);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Example: a boolean
//!
//! What is not supported yet is under [`boolean`].
//!
//! ```
//! use construct::{Profile, ProfileCurve};
//! use geometry::{Circle, Frame, Line, ParameterRange, Point3, Vector3};
//! use rcad_kernel::{BooleanFault, BooleanOptions, Inventory, Operation, boolean, extrude_solid};
//! use numeric::Tolerance;
//! use std::f64::consts::{PI, TAU};
//! use topology::{IdSource, MeasureOptions};
//!
//! let tolerance = Tolerance::default();
//! let up = Vector3::new(0.0, 0.0, 1.0);
//! // Every body of a model takes its IDs from a clone of one source.
//! let ids = IdSource::new();
//! let extruded = |curves: Vec<ProfileCurve>, height: f64| -> Result<_, Box<dyn std::error::Error>> {
//!     let profile = Profile::new(curves, vec![], tolerance.angular(), tolerance)?;
//!     let made = extrude_solid(&profile, up * height, tolerance, ids.clone())?;
//!     Ok(made.body().duplicate())
//! };
//! // A plate of 10 by 10 by 2 mm, and a drill of radius 1 mm right through it.
//! let corners = [[-5.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-5.0, 5.0]];
//! let corners = corners.map(|[x, y]| Point3::new(x, y, 0.0));
//! let edge = |i: usize| Line::between(corners[i], corners[(i + 1) % 4], tolerance);
//! let outline = (0..4).map(|i| edge(i).map(ProfileCurve::Line));
//! let plate = extruded(outline.collect::<Result<_, _>>()?, 2.0)?;
//! let x = Vector3::new(1.0, 0.0, 0.0);
//! let below = Frame::new(Point3::new(0.0, 0.0, -1.0), up, x, tolerance)?;
//! let turn = ParameterRange::new(0.0, TAU)?;
//! let circle = Circle::new(below, 1.0, turn, tolerance)?;
//! let drill = extruded(vec![ProfileCurve::Circle(circle)], 4.0)?;
//!
//! // The plate is the target and the drill the tool.
//! let operands = [Inventory::of(&plate), Inventory::of(&drill)];
//! let kept = plate.duplicate();
//! let options = BooleanOptions::default();
//! let made = boolean(plate, drill, Operation::Subtraction, options.clone())?;
//! let volume = made.body().volume(&MeasureOptions::default())?;
//! assert!((volume.value() - (200.0 - 2.0 * PI)).abs() < 1e-9);
//! made.report().check(&operands, &Inventory::of(made.body()), 0)?;
//!
//! // A copy has the same numbers, so it is refused, and both come back.
//! let copy = kept.duplicate();
//! let error = boolean(kept, copy, Operation::Union, options).unwrap_err();
//! assert!(matches!(error.fault(), BooleanFault::InvalidOperand { .. }));
//! let (kept, _copy) = error.into_operands();
//! assert_eq!(kept.faces().len(), 6);
//!
//! // A drum of radius 1 mm from the height `z`, its seam turned by `seam`.
//! let drum = |z: f64, seam: f64, height: f64| -> Result<_, Box<dyn std::error::Error>> {
//!     let side = Vector3::new(seam.cos(), seam.sin(), 0.0);
//!     let frame = Frame::new(Point3::new(0.0, 0.0, z), up, side, tolerance)?;
//!     let circle = Circle::new(frame, 1.0, turn, tolerance)?;
//!     extruded(vec![ProfileCurve::Circle(circle)], height)
//! };
//! // A plug fills the drilled hole, and the walls that lay on one another go.
//! let plug = drum(0.0, 1.0, 2.0)?;
//! let filled = boolean(made.into_body(), plug, Operation::Union, BooleanOptions::default())?;
//! let volume = filled.body().volume(&MeasureOptions::default())?;
//! assert!((volume.value() - 200.0).abs() < 1e-9);
//! // A drum stands on an equal one, turned: the two rims are one.
//! let (low, high) = (drum(0.0, 0.0, 3.0)?, drum(3.0, 1.0, 2.0)?);
//! let stack = boolean(low, high, Operation::Union, BooleanOptions::default())?;
//! let volume = stack.body().volume(&MeasureOptions::default())?;
//! assert!((volume.value() - 5.0 * PI).abs() < 1e-9);
//! assert_eq!(stack.body().faces().len(), 4);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! The crate is above [`topology`], which stores and checks a body and has the
//! Euler operators that these operations are made of. Mathematics on bare
//! curves and surfaces belongs in the crates below, so that it can be tested
//! without a body.

// The corpus of hard cases, which a unit test includes, names this crate as an
// integration test does.
#[cfg(test)]
extern crate self as rcad_kernel;

#[cfg(test)]
mod test_lean;

mod arc_edges;
mod assemble;
mod boolean;
mod cap_crossing;
mod check;
mod edge_contacts;
mod extrude;
mod face_groups;
mod face_pairs;
mod join;
mod layered;
mod locate;
mod locate_solid;
mod locate_spline;
mod loft;
mod moved_profile;
mod new_arcs;
mod new_vertices;
mod on_axis;
mod operands;
mod poles;
mod report;
mod revolve;
mod rim;
mod ring;
mod split_edges;
mod split_faces;
mod sweep;
mod touch;

pub use boolean::{
    BooleanError, BooleanFault, BooleanOptions, BooleanResult, BooleanRole, InvalidOperandCause,
    Operand, Operation, boolean,
};
pub use check::{Inventory, ReportError};
pub use extrude::{ExtrudeError, extrude_sheet, extrude_solid};
pub use join::JoinError;
pub use layered::{
    LayeredBody, LayeredError, LayeredGeometry, LayeredPart, LayeredRing, LayeredRole,
    LayeredSides, LayeredSurface, build_layered,
};
pub use locate::{LocateError, PointInFace, locate_in_face};
pub use loft::{LoftBodyOptions, LoftError, loft_sheet, loft_solid};
pub use operands::check_operands;
pub use report::{EntityRef, Entry, Fate, Kind, Report};
pub use revolve::{RevolveError, revolve_solid};
pub use sweep::{SweepBodyOptions, SweepError, SweepPlacement, sweep_sheet, sweep_solid};
