//! Surfaces built from curves.
//!
//! [`extrude_line`], [`extrude_circle`] and [`extrude_spline`] push a profile
//! curve along a direction. The kind of surface follows the type of the
//! profile: a line gives a [`Plane`](geometry::Plane), a circle along its own
//! axis a [`Cylinder`](geometry::Cylinder), and anything else a
//! [`NurbsSurface`](nurbs::NurbsSurface). A spline that happens to be straight
//! or circular stays a spline. The result says how the profile's parameter and
//! the distance pushed map onto the surface's `(u, v)`, in a [`ParameterMap`].
//!
//! A [`Profile`] is one outer loop and any number of holes, each a closed ring
//! of lines, circles and splines in one plane. It finds the plane from the
//! outer loop, cuts splines at their creases, checks that each curve ends where
//! the next starts, and gives every curve its p-curve on the plane. Every
//! control point must be strictly within [`PLANARITY_FRACTION`] of the linear
//! tolerance of the plane. The outer loop is turned counterclockwise seen from
//! the plane's normal and each hole clockwise, by the sign of the area it
//! encloses; an area too small to have a sign is an error.
//!
//! [`revolve_line`], [`revolve_circle`] and [`revolve_spline`] turn a profile
//! about an axis. A line parallel to the axis gives a
//! [`Cylinder`](geometry::Cylinder), a perpendicular one a
//! [`Plane`](geometry::Plane) widened by the linear tolerance, and any other a
//! [`Cone`](geometry::Cone). An arc about a centre on the axis gives a
//! [`Sphere`](geometry::Sphere) and any other a [`Torus`](geometry::Torus). A
//! spline gives a [`NurbsSurface`](nurbs::NurbsSurface) with `u` round the axis,
//! the turn spline's own parameter (see `nurbs::AngleMap`), and `v` along the
//! profile. A [`RevolutionMap`] says where the turned profile lies, and
//! [`CollapsedSides`] which ends of the profile are on the axis.
//!
//! [`make_compatible`] gives several curves one domain, one degree and one knot
//! vector, and [`ruled_surface`] joins two of them with straight lines: the result is
//! always a [`NurbsSurface`](nurbs::NurbsSurface), whatever the curves are.
//!
//! [`line_up_sections`] comes before them: it checks that sections pair up, turns each to
//! the way of the one before it, and for closed sections moves the start to where the twist
//! is least. It says what it did, and can be told to leave the sections as given.
//!
//! [`split_sections_at`] cuts sections at matching points the caller gives ([`MatchPoints`], one
//! [`MatchPoint`] per place: a segment and a parameter), so that they have the same number of
//! pieces. Smooth joints not listed are joined up; a crease not listed is an error.
//!
//! # Frames along a path
//!
//! [`frenet_frame`], [`fixed_direction_frame`] and [`double_reflection`] give
//! the frames a sweep places its profile in: `z` along the path's unit tangent,
//! `x` the rule's normal and `y` their cross product. The first two are
//! pointwise. [`double_reflection`] is one step of the rotation-minimising
//! method of Wang, Juttler, Zheng and Liu (2008), from one frame to the next.
//! Their failures are the [`FrameError`]s.
//!
//! [`PathFrames`] gives the frame at any parameter of a smooth path by one of
//! the [`FrameRule`]s: rotation-minimising (the default), fixed direction or
//! Frenet. The rotation-minimising frames are carried by double reflection
//! between samples fixed by the path and the tolerance alone, so asking for
//! more frames never changes one already given. See [`PathFrames`] for the
//! sampling rule and [`STEP_ERROR`], [`INITIAL_STEPS_PER_PIECE`] and
//! [`MAX_STEPS`] for its constants.
//!
//! # Example
//!
//! An arc of radius 2 and 1.5 rad, pushed 3 mm along a slanted direction, is a
//! spline surface. Its point at `(u, v)` is the arc's point at `u` plus `v` along
//! the unit direction.
//!
//! ```
//! use rcad_construct::{ExtrudedSurface, extrude_circle};
//! use geometry::{Circle, Curve, Frame, ParameterRange, Point3, Surface, Vector3};
//! use numeric::Tolerance;
//!
//! let tolerance = Tolerance::default();
//! let frame = Frame::new(
//!     Point3::new(0.0, 0.0, 0.0),
//!     Vector3::new(0.0, 0.0, 1.0),
//!     Vector3::new(1.0, 0.0, 0.0),
//!     tolerance,
//! )?;
//! let arc = Circle::new(frame, 2.0, ParameterRange::new(0.0, 1.5)?, tolerance)?;
//! let direction = Vector3::new(0.0, 0.6, 0.8);
//! let extrusion = extrude_circle(&arc, direction, 3.0, tolerance)?;
//! assert!(matches!(extrusion.surface, ExtrudedSurface::Spline(_)));
//!
//! // The arc's start, pushed 3 mm, is the surface's point at the mapped parameters.
//! let (u, v) = extrusion.map.apply(0.0, 3.0);
//! let point = extrusion.surface.as_surface().evaluate(u, v)?;
//! assert!((point - Point3::new(2.0, 1.8, 2.4)).length() < 1e-12);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! A 4 by 3 rectangle with a square hole, in a plane 5 mm up the z axis. The
//! plane is found, the rectangle's edges are kept as lines, and each has a
//! p-curve on the plane. The hole was given counterclockwise, so it is
//! reversed.
//!
//! ```
//! use rcad_construct::{Profile, ProfileCurve, ProfileEdge};
//! use geometry::{Curve2, Line, Point3};
//! use numeric::Tolerance;
//!
//! let tolerance = Tolerance::default();
//! let ring = |corners: [(f64, f64); 4]| -> Result<Vec<ProfileCurve>, Box<dyn std::error::Error>> {
//!     (0..4)
//!         .map(|i| {
//!             let (a, b) = (corners[i], corners[(i + 1) % 4]);
//!             let line = Line::between(
//!                 Point3::new(a.0, a.1, 5.0),
//!                 Point3::new(b.0, b.1, 5.0),
//!                 tolerance,
//!             )?;
//!             Ok(ProfileCurve::Line(line))
//!         })
//!         .collect()
//! };
//! let outer = ring([(0.0, 0.0), (4.0, 0.0), (4.0, 3.0), (0.0, 3.0)])?;
//! let hole = ring([(1.0, 1.0), (2.0, 1.0), (2.0, 2.0), (1.0, 2.0)])?;
//! let profile = Profile::new(outer, vec![hole], tolerance.angular(), tolerance)?;
//!
//! // The normal is +z, whichever way round the loop goes.
//! let z = profile.frame().z_axis();
//! assert_eq!((z.x, z.y, z.z), (0.0, 0.0, 1.0));
//! assert_eq!(profile.outer().edges().len(), 4);
//! assert_eq!(profile.holes().len(), 1);
//! assert!(profile.holes()[0].reversed() && !profile.outer().reversed());
//! assert_eq!(profile.outer().area(), 12.0);
//! assert_eq!(profile.holes()[0].area(), -1.0);
//! assert_eq!(profile.area(), 11.0);
//!
//! // The first edge runs from (0, 0) to (4, 0): in the plane's axes, measured
//! // from the mean of the corners, (2, 1.5), it starts at (-2, -1.5).
//! if let ProfileEdge::Line { pcurve, .. } = &profile.outer().edges()[0] {
//!     let start = pcurve.evaluate(pcurve.domain().start())?;
//!     assert_eq!((start.u, start.v), (-2.0, -1.5));
//! }
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Example: a ruled surface
//!
//! Two lines on different domains are made compatible, and the surface between
//! them is linear in `v`. Here it is a flat strip: the point at `(u, v)` is
//! `4t` along x and `2v` along y, with `t` the fraction of the first line's
//! domain.
//!
//! ```
//! use rcad_construct::ruled_surface;
//! use geometry::Point3;
//! use nurbs::{KnotVector, NurbsCurve, NurbsError};
//! use numeric::Tolerance;
//!
//! fn line(p: Point3, q: Point3, start: f64, end: f64) -> Result<NurbsCurve, NurbsError> {
//!     NurbsCurve::new(
//!         KnotVector::new(1, vec![start, start, end, end])?,
//!         vec![p, q],
//!         vec![1.0, 1.0],
//!     )
//! }
//!
//! let a = line(Point3::new(0.0, 0.0, 0.0), Point3::new(4.0, 0.0, 0.0), 1.0, 3.0)?;
//! let b = line(Point3::new(0.0, 2.0, 0.0), Point3::new(4.0, 2.0, 0.0), 0.0, 1.0)?;
//! let strip = ruled_surface(&a, &b, Tolerance::default())?;
//!
//! // `u` is the first line's parameter; `v` runs from the first line to the second.
//! let point = strip.surface.point_at(2.5, 0.25)?;
//! assert!((point - Point3::new(3.0, 0.5, 0.0)).length() < 1e-12);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod compatible;
mod error;
mod extrude;
mod extrusion;
mod frames;
mod loft;
mod loft_ends;
mod loft_neighbour;
mod path_frames;
mod profile;
mod revolution;
mod revolve;
mod ruled;
mod sections;
mod sweep;

pub use compatible::{CompatibleCurve, DomainMap, KNOT_MERGE_FRACTION, make_compatible};
pub use error::ConstructError;
pub use extrude::{extrude_circle, extrude_line, extrude_spline};
pub use extrusion::{ExtrudedSurface, Extrusion, ParameterMap};
pub use frames::{FrameError, double_reflection, fixed_direction_frame, frenet_frame};
pub use loft::{Loft, LoftOptions, LoftPiece, LoftSection, loft, loft_sections};
pub use loft_ends::{EndDerivatives, LoftEnd, LoftEnds, loft_with_ends};
pub use loft_neighbour::{EndSurfaceOptions, end_derivatives_from_surface};
pub use path_frames::{FrameRule, INITIAL_STEPS_PER_PIECE, MAX_STEPS, PathFrames, STEP_ERROR};
pub use profile::{LoopIndex, PLANARITY_FRACTION, Profile, ProfileCurve, ProfileEdge, ProfileLoop};
pub use revolution::{CollapsedSides, Revolution, RevolutionMap, RevolvedSurface};
pub use revolve::{revolve_circle, revolve_line, revolve_spline};
pub use ruled::{RuledSurface, ruled_surface};
pub use sections::{
    LineUpOptions, LinedUp, MatchPoint, MatchPoints, SectionChange, StartMove, line_up_sections,
    split_sections_at,
};
pub use sweep::{Sweep, SweepLimits, SweepStop, sweep, sweep_loops};
