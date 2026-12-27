use crate::ConstructError;
use geometry::{Cone, Cylinder, ParameterRange, Plane, Sphere, Surface, Torus};
use nurbs::{AngleMap, NurbsSurface};

/// The surface a revolution made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum RevolvedSurface {
    Plane(Plane),
    Cylinder(Cylinder),
    Cone(Cone),
    Sphere(Sphere),
    Torus(Torus),
    Spline(NurbsSurface),
}

impl RevolvedSurface {
    /// The surface through its trait.
    pub fn as_surface(&self) -> &dyn Surface {
        match self {
            Self::Plane(surface) => surface,
            Self::Cylinder(surface) => surface,
            Self::Cone(surface) => surface,
            Self::Sphere(surface) => surface,
            Self::Torus(surface) => surface,
            Self::Spline(surface) => surface,
        }
    }
}

/// Which sides of a surface, along `v`, are a single point of model space.
///
/// For a revolved surface these are the profile's start and end when they lie
/// on the axis, however far round `u` goes. For a loft they are the first
/// section (`v = 0`) and the last (`v = 1`) when given as a point; every row of
/// control points of such a side is that one point.
///
/// A side is collapsed when its end of the profile is less than the linear
/// tolerance from the axis. A spline surface is not moved onto the axis: the row
/// at `u = 0` is still the profile. A cone's apex and a sphere's pole are on the axis,
/// and both also have one at an end past the axis in the profile's plane.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct CollapsedSides {
    /// The side at `v = 0` is a point.
    pub v_start: bool,
    /// The side at `v = 1` is a point.
    pub v_end: bool,
}

impl CollapsedSides {
    /// The sides at `v = 0` and `v = 1`, each collapsed or not.
    #[must_use]
    pub const fn new(v_start: bool, v_end: bool) -> Self {
        Self { v_start, v_end }
    }
}

/// How each surface kind follows the profile's parameter and the angle.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Kind {
    /// `u` is the turn spline's parameter and `v` the profile's own.
    Spline { angles: AngleMap },
    /// `u` is the angle, `v` is `rise * (t - t_start)`.
    Cylinder { t_start: f64, rise: f64 },
    /// `u` is the angle, or its negative for a cone whose frame is turned against
    /// the axis. `v` is `rise * (t - t_start)`.
    Cone {
        t_start: f64,
        rise: f64,
        reversed: bool,
    },
    /// Of an arc over `domain`. `u` is the angle, and `v` goes from the first of `ends`
    /// to the second.
    Arc {
        domain: ParameterRange,
        ends: [f64; 2],
    },
    /// The point at radius `rho_start + slope * (t - t_start)` and the angle,
    /// in the plane's axes.
    Plane {
        t_start: f64,
        rho_start: f64,
        slope: f64,
    },
}

/// Where a point of the revolution lies on its surface: the point of the
/// profile at parameter `t`, turned by `angle` radians about the axis.
///
/// What `(u, v)` is depends on the kind of surface. For a spline `u` is the turn
/// spline's own parameter, not the angle (see `nurbs::AngleMap`), and `v` is
/// the profile's parameter. For a cylinder `u` is the angle. For a cone it is the
/// angle, or its negative where the cone narrows along the axis, since a `Cone`
/// widens along its own `z` and `u` goes counter-clockwise about that. For both,
/// `v` is the height from the profile's start along the surface's `z`. For a sphere and
/// a torus `u` is the angle, and `v` goes with the arc's own angle or against it. For a
/// plane the map is polar. So it is a function, not an affine map as in an extrusion.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RevolutionMap {
    turn: ParameterRange,
    kind: Kind,
}

impl RevolutionMap {
    pub(crate) fn spline(turn: ParameterRange, angles: AngleMap) -> Self {
        Self {
            turn,
            kind: Kind::Spline { angles },
        }
    }

    pub(crate) fn arc(turn: ParameterRange, domain: ParameterRange, ends: [f64; 2]) -> Self {
        Self {
            turn,
            kind: Kind::Arc { domain, ends },
        }
    }

    pub(crate) fn cylinder(turn: ParameterRange, t_start: f64, rise: f64) -> Self {
        Self {
            turn,
            kind: Kind::Cylinder { t_start, rise },
        }
    }

    pub(crate) fn cone(turn: ParameterRange, t_start: f64, rise: f64, reversed: bool) -> Self {
        Self {
            turn,
            kind: Kind::Cone {
                t_start,
                rise,
                reversed,
            },
        }
    }

    pub(crate) fn plane(turn: ParameterRange, t_start: f64, rho_start: f64, slope: f64) -> Self {
        Self {
            turn,
            kind: Kind::Plane {
                t_start,
                rho_start,
                slope,
            },
        }
    }

    /// The surface's `(u, v)` for the profile's point at parameter `t`, turned
    /// by `angle` radians, from 0 (the profile) to the angle revolved.
    ///
    /// For a line or a spline `t` is not checked: it is the profile's
    /// parameter, and the surface refuses a `v` outside its domain when
    /// evaluated. For a circle `t` is its angle, and must be on the arc.
    ///
    /// Fails with `Geometry(ParameterOutOfDomain)`, whose domain is the turn,
    /// if `angle` is NaN or outside it; then, for a circle, with the same error,
    /// whose domain is the circle's, if `t` is NaN or off the arc. Both ends of
    /// each are inside.
    pub fn apply(&self, t: f64, angle: f64) -> Result<(f64, f64), ConstructError> {
        self.turn.check(angle)?;
        Ok(match self.kind {
            Kind::Spline { angles } => (angles.parameter_at(angle)?, t),
            Kind::Arc {
                domain,
                ends: [first, last],
            } => {
                domain.check(t)?;
                let share = (t - domain.start()) / domain.length();
                let v = first + (last - first) * share;
                // Rounding must not take it off the surface.
                (angle, v.clamp(first.min(last), first.max(last)))
            }
            Kind::Cylinder { t_start, rise } => (angle, rise * (t - t_start)),
            Kind::Cone {
                t_start,
                rise,
                reversed,
            } => (if reversed { -angle } else { angle }, rise * (t - t_start)),
            Kind::Plane {
                t_start,
                rho_start,
                slope,
            } => {
                let rho = rho_start + slope * (t - t_start);
                let (sin, cos) = angle.sin_cos();
                (rho * cos, rho * sin)
            }
        })
    }
}

/// A surface made by turning a profile about an axis, and how the profile and
/// the angle map onto its parameters.
#[derive(Debug, Clone, PartialEq)]
pub struct Revolution {
    pub surface: RevolvedSurface,
    pub map: RevolutionMap,
    pub collapsed: CollapsedSides,
    /// The most any point of the surface can be from the true revolution, in
    /// millimetres. Zero unless a line within the angular tolerance of parallel
    /// or perpendicular to the axis was taken as exactly so, an end of a cone's
    /// line was less than the linear tolerance from the axis and was taken to be
    /// its apex, an end of a cone's line was out of the profile's plane, or an arc was
    /// out of its plane or was moved to the axis by its centre or an end.
    pub deviation: f64,
}
