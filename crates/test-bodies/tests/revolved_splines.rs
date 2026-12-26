//! The oracle on round bodies with spline sides, about the z axis, built from a
//! point up. The first vertex is that point, so the volume is measured from the
//! axis, where the integrand of a side depends on `u` only through the speed of
//! the circle, which is the same at every knot.

use geometry::{
    Cone, Curve, Curve2, Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Vector2,
    Vector3,
};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, NurbsSurface};
use std::f64::consts::PI;
use std::sync::Arc;
use test_bodies::measure::{area, contains, face_integral, solid_angle, volume};
use test_bodies::{cylinder, world};
use topology::{Body, Corner, EdgeGeometry, FaceGeometry, IdSource};

/// A section at height `z`: a circle of radius `r` stretched by the builder's
/// `[a, b]` along x and y, or a point where `r` is 0.
#[derive(Clone, Copy)]
struct Level {
    r: f64,
    z: f64,
}

struct Round<'a> {
    levels: &'a [Level],
    stretch: [f64; 2],
    place: &'a Frame,
    /// Whether the one side is an analytic [`Cone`] and not a spline.
    analytic: bool,
}

impl Round<'_> {
    fn point(&self, x: f64, y: f64, z: f64) -> Point3 {
        let p = self.place;
        p.origin() + (p.x_axis() * x + p.y_axis() * y + p.z_axis() * z)
    }

    fn ring(&self, unit: &NurbsCurve, level: Level) -> Vec<Point3> {
        let [a, b] = self.stretch;
        let points = unit.control_points().iter();
        points
            .map(|p| self.point(a * level.r * p.x, b * level.r * p.y, level.z))
            .collect()
    }

    /// The side between two levels, `u` round and `v` up from 0.
    fn side(&self, unit: &NurbsCurve, k: usize) -> FaceGeometry {
        let (low, high) = (self.levels[k], self.levels[k + 1]);
        if self.analytic {
            let p = self.place;
            let apex = self.point(0.0, 0.0, low.z);
            let frame = Frame::new(apex, p.z_axis(), p.x_axis(), Tolerance::default()).unwrap();
            let (r, h) = (high.r, high.z - low.z);
            let height = ParameterRange::new(0.0, h).unwrap();
            let turn = ParameterRange::FULL_TURN;
            let cone = Cone::new(frame, 0.0, r.atan2(h), turn, height, Tolerance::default());
            return FaceGeometry {
                surface: Arc::new(cone.unwrap()),
                pcurves: Vec::new(),
            };
        }
        let (below, above) = (self.ring(unit, low), self.ring(unit, high));
        let points = below.iter().zip(&above).flat_map(|(&p, &q)| [p, q]);
        let weights = unit.weights().iter().flat_map(|&w| [w, w]);
        let h = high.z - low.z;
        let up = KnotVector::new(1, vec![0.0, 0.0, h, h]).unwrap();
        let surface = NurbsSurface::new(
            unit.knots().clone(),
            up,
            points.collect(),
            weights.collect(),
        );
        FaceGeometry {
            surface: Arc::new(surface.unwrap()),
            pcurves: Vec::new(),
        }
    }

    fn build(&self) -> Body {
        let tolerance = Tolerance::default();
        let origin = Point3::new(0.0, 0.0, 0.0);
        let z = Vector3::new(0.0, 0.0, 1.0);
        let x = Vector3::new(1.0, 0.0, 0.0);
        let flat = Frame::new(origin, z, x, tolerance).unwrap();
        let turn = ParameterRange::FULL_TURN;
        let circle = geometry::Circle::new(flat, 1.0, turn, tolerance).unwrap();
        let unit = NurbsCurve::from_circle(&circle).unwrap();
        let domain = unit.domain();
        let line = |at: Point2, way: Vector2, range: ParameterRange| {
            Arc::new(Line2::new(at, way, range).unwrap()) as Arc<dyn Curve2 + Send + Sync>
        };
        let round = Vector2::new(1.0, 0.0);

        let [first, .., last] = self.levels else {
            panic!("two levels or more");
        };
        assert_eq!(first.r, 0.0);
        let mut body = Body::new(IdSource::new());
        let apex = self.point(0.0, 0.0, first.z);
        let bound = body
            .make_vertex_face_shell(apex, self.side(&unit, 0).surface)
            .unwrap();
        let mut corner = Corner::LoneVertex(bound);
        for k in 0..self.levels.len() - 1 {
            let (low, high) = (self.levels[k], self.levels[k + 1]);
            let from = self.point(self.stretch[0] * low.r, 0.0, low.z);
            let to = self.point(self.stretch[0] * high.r, 0.0, high.z);
            let seam = Line::between(from, to, tolerance).unwrap();
            let range = seam.domain();
            let climb = Vector2::new(0.0, (high.z - low.z) / range.length());
            let edge = EdgeGeometry {
                curve: Arc::new(seam),
                along: line(Point2::new(domain.end(), 0.0), climb, range),
                against: line(Point2::new(domain.start(), 0.0), climb, range),
            };
            let rising = body.make_edge_vertex(corner, to, edge).unwrap();
            if high.r == 0.0 {
                break;
            }
            let at_top = Corner::Before(body.halfedges().get(rising).unwrap().twin());
            let under = line(Point2::new(0.0, high.z - low.z), round, domain);
            let ring = self.ring(&unit, high);
            let spline = NurbsCurve::new(unit.knots().clone(), ring, unit.weights().to_vec());
            let (face, along) = if k + 2 < self.levels.len() {
                (
                    self.side(&unit, k + 1),
                    line(Point2::new(0.0, 0.0), round, domain),
                )
            } else {
                assert_eq!(self.stretch, [1.0, 1.0], "a cap is round");
                let centre = self.point(0.0, 0.0, last.z);
                let p = self.place;
                let frame = Frame::new(centre, p.z_axis(), p.x_axis(), tolerance).unwrap();
                let rim = geometry::Circle::new(frame, last.r, turn, tolerance).unwrap();
                let (_, pcurve) =
                    NurbsCurve::from_circle_on_plane(&rim, &frame, tolerance).unwrap();
                let reach = ParameterRange::new(-2.0 * last.r, 2.0 * last.r).unwrap();
                let plane = Plane::new(frame, reach, reach, tolerance).unwrap();
                let face = FaceGeometry {
                    surface: Arc::new(plane),
                    pcurves: Vec::new(),
                };
                (face, Arc::new(pcurve) as Arc<dyn Curve2 + Send + Sync>)
            };
            let edge = EdgeGeometry {
                curve: Arc::new(spline.unwrap()),
                along,
                against: under,
            };
            corner = Corner::Before(
                body.make_edge_face(at_top, at_top, edge, Some(face))
                    .unwrap(),
            );
        }
        body
    }
}

/// A body of radius 2 with its volume and area, worked by hand.
struct Case {
    name: &'static str,
    levels: &'static [(f64, f64)],
    volume: f64,
    area: f64,
}

fn cases() -> [Case; 3] {
    let slant = 13.0_f64.sqrt();
    [
        // π 2² 3 / 3; the side π 2 √13 and the cap π 2².
        Case {
            name: "cone",
            levels: &[(0.0, 0.0), (2.0, 3.0)],
            volume: 4.0 * PI,
            area: (2.0 * slant + 4.0) * PI,
        },
        // Cone 2π and cylinder 6π; sides π 2 2.5 and 2π 2 1.5, and the cap.
        Case {
            name: "cone on a cylinder",
            levels: &[(0.0, 0.0), (2.0, 1.5), (2.0, 3.0)],
            volume: 8.0 * PI,
            area: 15.0 * PI,
        },
        // Two cones of 4π, with sides of 2√13 π.
        Case {
            name: "cones base to base",
            levels: &[(0.0, 0.0), (2.0, 3.0), (0.0, 6.0)],
            volume: 8.0 * PI,
            area: 4.0 * slant * PI,
        },
    ]
}

fn levels(of: &[(f64, f64)], scale: f64) -> Vec<Level> {
    let level = |&(r, z): &(f64, f64)| Level {
        r: r * scale,
        z: z * scale,
    };
    of.iter().map(level).collect()
}

pub(crate) const SCALES: [f64; 4] = [1e-2, 1.0, 1e2, 1e4];

/// The world, a tilt, and a tilt about a kilometre from the origin.
pub(crate) fn placements() -> [Frame; 3] {
    let at = |[x, y, z]: [f64; 3]| {
        Frame::new(
            Point3::new(x, y, z),
            Vector3::new(1.0, -2.0, 0.5),
            Vector3::new(0.3, 0.7, 2.0),
            Tolerance::default(),
        )
        .unwrap()
    };
    [world(), at([-4.0, 0.1, 7.0]), at([1e6, -7e5, 4e5])]
}

/// The relative error allowed: the oracle's own, and the rounding of the
/// coordinates of a body of this size this far out.
pub(crate) fn allowed(place: &Frame, scale: f64) -> f64 {
    let o = place.origin();
    let far = o.x.abs().max(o.y.abs()).max(o.z.abs());
    1e-9 + 16.0 * f64::EPSILON * far / scale
}

#[track_caller]
fn near(what: &str, found: f64, wanted: f64, relative: f64) {
    assert!(
        (found - wanted).abs() <= relative * wanted.abs(),
        "{what}: {found}, not {wanted}"
    );
}

#[test]
fn volume_and_area_of_round_bodies_equal_the_closed_forms() {
    for case in cases() {
        for (i, place) in placements().iter().enumerate() {
            for s in SCALES {
                let what = format!("{} {i} at {s}", case.name);
                let built = Round {
                    levels: &levels(case.levels, s),
                    stretch: [1.0, 1.0],
                    place,
                    analytic: false,
                };
                let body = built.build();
                let allowed = allowed(place, s);
                near(
                    &what,
                    volume(&body).unwrap(),
                    case.volume * s * s * s,
                    allowed,
                );
                near(&what, area(&body).unwrap(), case.area * s * s, allowed);
            }
        }
    }
}

/// Stretched by 1 along x and 0.5 along y, the flux through the sides still
/// depends on `u` only through the speed of the circle.
#[test]
fn volume_of_elliptic_cones_base_to_base_is_the_closed_form() {
    for place in &placements() {
        for s in SCALES {
            let built = Round {
                levels: &levels(&[(0.0, 0.0), (2.0, 3.0), (0.0, 6.0)], s),
                stretch: [1.0, 0.5],
                place,
                analytic: false,
            };
            let found = volume(&built.build()).unwrap();
            near("ellipse", found, 4.0 * PI * s * s * s, allowed(place, s));
        }
    }
}

/// `∫ z dA` over the side of a cone, `z` from its point along the axis: the
/// area π 2 √13 times the height of the centroid, 2.
#[test]
fn a_first_moment_over_a_spline_side_is_the_closed_form() {
    for place in &placements() {
        for s in SCALES {
            let built = Round {
                levels: &levels(&[(0.0, 0.0), (2.0, 3.0)], s),
                stretch: [1.0, 1.0],
                place,
                analytic: false,
            };
            let body = built.build();
            let side = body.faces().iter().next().unwrap().0;
            let height = |p: Point3| (p - place.origin()).dot(place.z_axis());
            let found = face_integral(&body, side, &|p, n| height(p) * n.length()).unwrap();
            let wanted = 4.0 * 13.0_f64.sqrt() * PI * s * s * s;
            near("moment", found, wanted, allowed(place, s));
        }
    }
}

/// From a point on the axis that is not near a side, the solid angle's
/// integrand is the same at every knot too.
#[test]
fn a_point_on_the_axis_of_cones_base_to_base_is_judged() {
    for place in &placements() {
        for s in SCALES {
            let built = Round {
                levels: &levels(&[(0.0, 0.0), (2.0, 3.0), (0.0, 6.0)], s),
                stretch: [1.0, 1.0],
                place,
                analytic: false,
            };
            let body = built.build();
            // A distance of the body's size, of rounding in the point's place.
            let allowed = 64.0 * allowed(place, s);
            let on_axis = |z: f64| place.origin() + place.z_axis() * (z * s);
            for z in [3.0, 2.0] {
                let angle = solid_angle(&body, &on_axis(z)).unwrap();
                near("inside", angle, 4.0 * PI, allowed);
                assert!(contains(&body, &on_axis(z)).unwrap(), "{z} at {s}");
            }
            for z in [-20.0, 20.0] {
                let angle = solid_angle(&body, &on_axis(z)).unwrap();
                assert!(angle.abs() <= allowed, "{angle} at {z}, {s}");
            }
        }
    }
}

/// The flux of `p - apex` through the side of a cone is 0: the field lies in
/// the surface. The integrand is then only rounding, so the face's own integral
/// gives no scale to converge to.
#[test]
fn the_flux_from_its_point_through_a_cone_side_is_zero() {
    for analytic in [false, true] {
        for (i, place) in placements().iter().enumerate() {
            for s in SCALES {
                let built = Round {
                    levels: &levels(&[(0.0, 0.0), (2.0, 3.0)], s),
                    stretch: [1.0, 1.0],
                    place,
                    analytic,
                };
                let body = built.build();
                let side = body.faces().iter().next().unwrap().0;
                let apex = place.origin();
                let found = face_integral(&body, side, &|p, n| (p - apex).dot(n));
                // The area times the longest distance from the point.
                let reach = 2.0 * 13.0_f64.sqrt() * PI * s * s * 13.0_f64.sqrt() * s;
                let bound = allowed(place, s) * reach;
                assert!(
                    found.is_ok_and(|x| x.abs() <= bound),
                    "{analytic} {i} at {s}: {found:?}"
                );
            }
        }
    }
}

/// `((x² - y²) / r²)² = cos² 2θ` is 1 at θ = π/2, π and 3π/2, where a midpoint
/// rule and its halves sample a full turn, and averages 1/2.
#[test]
fn a_function_with_the_symmetry_of_the_samples_integrates_over_a_cylinder() {
    for s in SCALES {
        let (r, h) = (2.0 * s, 3.0 * s);
        let built = cylinder(r, h, &world(), Tolerance::default()).unwrap();
        let side = built.body.faces().iter().next().unwrap().0;
        let f = |p: Point3, n: Vector3| {
            let g = (p.x * p.x - p.y * p.y) / (r * r);
            g * g * n.length()
        };
        let found = face_integral(&built.body, side, &f).unwrap();
        near("cos² 2θ", found, PI * r * h, 1e-9);
    }
}
