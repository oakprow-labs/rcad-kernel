//! Revolved solids (P4-24, P4-25). This file has part turns of a profile clear of
//! the axis, revolve_ring.rs has its full turns, and revolve_on_axis.rs has
//! profiles with an edge on the axis. Checked here: volumes by Pappus's
//! theorem, every point against the profile's own turned by Rodrigues' formula,
//! and which face, edge and vertex comes from which edge of the profile.

use crate::extrude::{
    Move, assert_at, assert_close, assert_volume, check_capped, edge_id, face, get, line, placed,
    profile,
};
use construct::{Profile, ProfileCurve, ProfileEdge};
use geometry::{
    Circle, Curve, Cylinder, Line, ParameterRange, Plane, Point3, RigidTransform, Vector3,
};
use numeric::Tolerance;
use rcad_kernel::{LayeredBody, LayeredRole, revolve_solid};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use test_bodies::measure;
use test_bodies::placements::{Placements, Rng};
use topology::{IdSource, MeasureOptions};

/// Corners at `[radius, height]`, anticlockwise with the radius to the right.
pub struct Section {
    pub name: &'static str,
    pub corners: Vec<[f64; 2]>,
    /// The area times the distance of its centre from the axis, by hand. By
    /// Pappus's theorem the volume is this times the angle.
    pub moment: f64,
}

pub fn washer() -> Section {
    Section {
        name: "washer",
        corners: vec![[1.0, 0.0], [3.0, 0.0], [3.0, 2.0], [1.0, 2.0]],
        moment: 4.0 * 2.0,
    }
}

/// A foot 1 high out to 4, and a wall 1 thick on its inside.
fn flange() -> Section {
    Section {
        name: "flange",
        corners: vec![
            [1.0, 0.0],
            [4.0, 0.0],
            [4.0, 1.0],
            [2.0, 1.0],
            [2.0, 3.0],
            [1.0, 3.0],
        ],
        moment: 3.0 * 2.5 + 2.0 * 1.5,
    }
}

/// A square of side 3 with a square of side 1 cut out of its outside.
fn pulley() -> Section {
    Section {
        name: "pulley",
        corners: vec![
            [1.0, -1.0],
            [4.0, -1.0],
            [4.0, 0.0],
            [3.0, 0.0],
            [3.0, 1.0],
            [4.0, 1.0],
            [4.0, 2.0],
            [1.0, 2.0],
        ],
        moment: 9.0 * 2.5 - 3.5,
    }
}

/// The same with the cut on the side of the axis.
fn grooved_bore() -> Section {
    Section {
        name: "grooved bore",
        corners: vec![
            [1.0, -1.0],
            [4.0, -1.0],
            [4.0, 2.0],
            [1.0, 2.0],
            [1.0, 1.0],
            [2.0, 1.0],
            [2.0, 0.0],
            [1.0, 0.0],
        ],
        moment: 9.0 * 2.5 - 1.5,
    }
}

/// The washer with a corner in the middle of two of its sides.
fn split_washer() -> Section {
    Section {
        name: "split washer",
        corners: vec![
            [1.0, 0.0],
            [2.5, 0.0],
            [3.0, 0.0],
            [3.0, 0.5],
            [3.0, 2.0],
            [1.0, 2.0],
        ],
        ..washer()
    }
}

pub fn sections() -> Vec<Section> {
    vec![washer(), flange(), pulley(), grooved_bore(), split_washer()]
}

/// From far less than a quarter turn to nearly a full one.
pub const ANGLES: [f64; 7] = [0.01, 1.0, FRAC_PI_2, PI, 4.0, 1.5 * PI, 6.2];

/// Where a section is: the axis, and the direction in which its radius grows.
#[derive(Debug, Clone, Copy)]
pub struct Axis {
    pub origin: Point3,
    pub direction: Vector3,
    pub out: Vector3,
}

/// Up the y axis, with the section on +x. Its corners then go anticlockwise
/// about the profile's normal, +z, and the profile leaves them in their order.
pub fn upright() -> Axis {
    Axis {
        origin: Point3::new(0.0, 0.0, 0.0),
        direction: Vector3::new(0.0, 1.0, 0.0),
        out: Vector3::new(1.0, 0.0, 0.0),
    }
}

impl Axis {
    /// The section stays where it is and turns the other way.
    pub fn reversed(self) -> Self {
        Self {
            direction: self.direction * -1.0,
            ..self
        }
    }

    pub fn moved(self, to: &RigidTransform) -> Self {
        Self {
            origin: to.apply_point(self.origin).unwrap(),
            direction: to.apply_vector(self.direction).unwrap(),
            out: to.apply_vector(self.out).unwrap(),
        }
    }

    fn at(&self, [radius, height]: [f64; 2]) -> Point3 {
        self.origin + self.out * radius + self.direction * height
    }

    pub fn profile(&self, corners: &[[f64; 2]]) -> Profile {
        profile(self.outline(corners))
    }

    pub fn outline(&self, corners: &[[f64; 2]]) -> Vec<ProfileCurve> {
        let next = corners.iter().cycle().skip(1);
        let sides = corners.iter().zip(next);
        sides
            .map(|(&from, &to)| line(self.at(from), self.at(to)))
            .collect()
    }

    /// Rodrigues' formula.
    pub fn turned(&self, v: Vector3, angle: f64) -> Vector3 {
        let (sin, cos) = angle.sin_cos();
        let k = self.direction;
        v * cos + k.cross(v) * sin + k * (k.dot(v) * (1.0 - cos))
    }

    pub fn turn(&self, p: Point3, angle: f64) -> Point3 {
        self.origin + self.turned(p - self.origin, angle)
    }

    /// How far along the axis a point is, and how far from it.
    pub fn place(&self, p: Point3) -> (f64, f64) {
        let height = (p - self.origin).dot(self.direction);
        let arm = p - (self.origin + self.direction * height);
        (height, arm.length())
    }

    pub fn solid(&self, profile: &Profile, angle: f64) -> LayeredBody {
        let tolerance = Tolerance::default();
        let ids = IdSource::new();
        revolve_solid(profile, self.origin, self.direction, angle, tolerance, ids).unwrap()
    }

    fn check(&self, profile: &Profile, angle: f64, what: &str) -> LayeredBody {
        let built = self.solid(profile, angle);
        let to = Move {
            point: &|p| self.turn(p, angle),
            vector: &|v| self.turned(v, angle),
            forward: self.direction.cross(self.out),
        };
        check_capped(profile, &to, &built, what);
        self.check_arcs(profile, angle, &built, what);
        check_kinds(self, profile, &built);
        built
    }

    /// Each corner goes round the axis on a circle, at the angle.
    fn check_arcs(&self, profile: &Profile, angle: f64, built: &LayeredBody, what: &str) {
        for (i, edge) in profile.outer().edges().iter().enumerate() {
            let start = edge.curve().domain().start();
            let start = edge.curve().evaluate(start).unwrap();
            let id = edge_id(built, LayeredRole::Upright { layer: 0 }, i);
            let arc = get(built.body().edges(), id).curve();
            let arc = arc.as_any().downcast_ref::<Circle>().unwrap();
            assert_eq!(arc.domain(), ParameterRange::new(0.0, angle).unwrap());
            for share in [0.0, 0.3, 0.7, 1.0] {
                let along = angle * share;
                assert_at(
                    arc.evaluate(along).unwrap(),
                    self.turn(start, along),
                    &format!("{what} arc {i} at {along}"),
                );
            }
        }
    }
}

/// A line along the axis sweeps a `Cylinder`, and one across it a `Plane`.
fn check_kinds(axis: &Axis, profile: &Profile, built: &LayeredBody) {
    for (i, edge) in profile.outer().edges().iter().enumerate() {
        let ProfileEdge::Line { curve, .. } = edge else {
            unreachable!("every section is made of lines")
        };
        let along = curve.direction().dot(axis.direction).abs() > 0.5;
        let side = face(built, LayeredRole::Side { layer: 0 }, Some(i));
        let surface = built.body().faces().get(side).unwrap().surface().as_any();
        assert_eq!(surface.is::<Cylinder>(), along);
        assert_eq!(surface.is::<Plane>(), !along);
    }
}

/// Worked by hand: the washer's section turned from +x to -z.
#[test]
fn a_rectangle_turned_a_quarter() {
    let profile = upright().profile(&washer().corners);
    let built = upright().solid(&profile, FRAC_PI_2);
    let body = built.body();
    let position = |ring, i| {
        let id = crate::layered::made(
            &built,
            rcad_kernel::Kind::Vertex,
            LayeredRole::RingVertex { ring },
            Some(i),
        );
        get(body.vertices(), id.id).position()
    };
    for (i, [radius, height]) in washer().corners.into_iter().enumerate() {
        assert_eq!(position(0, i), Point3::new(radius, height, 0.0));
        assert_at(position(1, i), Point3::new(0.0, height, -radius), "end");
    }
    // Side 1 is the outer wall, whose normal is that of its cylinder, and side 3
    // the inner one, which faces the axis.
    let radius_and_sense = |i| {
        let side = face(&built, LayeredRole::Side { layer: 0 }, Some(i));
        let side = body.faces().get(side).unwrap();
        let cylinder: &Cylinder = side.surface().as_any().downcast_ref().unwrap();
        (cylinder.radius(), side.same_sense())
    };
    assert_eq!(radius_and_sense(1), (3.0, true));
    assert_eq!(radius_and_sense(3), (1.0, false));

    assert_volume(&built, 4.0 * PI, "volume");
    // Two caps of 4, two quarter rings and two quarter walls 2 high.
    let area = 8.0 + 2.0 * (2.0 * PI) + 2.0 * FRAC_PI_2 * (3.0 + 1.0);
    assert_close(measure::area(body).unwrap(), area, "area");
}

/// The volume is checked by the test bodies' own measure and by the kernel's.
#[test]
fn every_section_by_every_angle() {
    for section in sections() {
        // Down the axis the same section is turned the other way, and is on the
        // other side of its plane's normal.
        for axis in [upright(), upright().reversed()] {
            let corners = &section.corners;
            let profile = axis.profile(corners);
            for angle in ANGLES {
                let what = format!("{} {axis:?} {angle}", section.name);
                let built = axis.check(&profile, angle, &what);
                assert_volume(&built, angle * section.moment, &what);
                let volume = built.body().volume(&MeasureOptions::default()).unwrap();
                assert_close(volume.value(), angle * section.moment, &what);
            }
        }
    }
}

/// Clockwise corners are turned round by the profile, and so is each line.
#[test]
fn a_clockwise_section_makes_the_same_solid() {
    for section in sections() {
        let mut corners = section.corners.clone();
        corners.reverse();
        for axis in [upright(), upright().reversed()] {
            let there = axis.profile(&section.corners);
            let back = axis.profile(&corners);
            assert_ne!(there.outer().reversed(), back.outer().reversed());
            let built = axis.check(&back, 2.0, section.name);
            assert_volume(&built, 2.0 * section.moment, section.name);
        }
    }
}

/// The length of the axis's direction does not matter, nor where on the axis its
/// origin is.
#[test]
fn an_axis_given_another_way() {
    let axis = upright();
    let profile = axis.profile(&flange().corners);
    let tolerance = Tolerance::default();
    let same = |height: f64, length: f64| {
        let origin = Point3::new(0.0, height, 0.0);
        let direction = Vector3::new(0.0, length, 0.0);
        revolve_solid(&profile, origin, direction, 2.0, tolerance, IdSource::new()).unwrap()
    };
    let expected = axis.solid(&profile, 2.0);
    for (height, length) in [(0.0, 1e-9), (-70.0, 1.0), (1e4, 1e9)] {
        let built = same(height, length);
        built.body().validate_geometry(tolerance).unwrap();
        let points = |built: &LayeredBody| -> Vec<Point3> {
            let vertices = built.body().vertices().iter();
            vertices.map(|(_, v)| v.position()).collect()
        };
        for (a, b) in points(&built).into_iter().zip(points(&expected)) {
            assert_at(a, b, "vertex");
        }
        assert_volume(&built, 2.0 * flange().moment, "volume");
    }
}

/// The same line with its domain from `start`.
pub fn starting_at(curve: &ProfileCurve, start: f64) -> ProfileCurve {
    let ProfileCurve::Line(line) = curve else {
        unreachable!("every section is made of lines")
    };
    let origin = line.origin() + line.direction() * -start;
    let domain = ParameterRange::new(start, start + line.domain().length()).unwrap();
    let line = Line::new(origin, line.direction(), domain, Tolerance::default());
    ProfileCurve::Line(line.unwrap())
}

/// A line may start at any parameter. The p-curve along a cylinder must stay in
/// its domain to the last bit, which takes care when the axis is not one of the
/// model's.
#[test]
fn lines_that_start_anywhere() {
    let mut random = Rng::new(24);
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    let mut places = Placements::new(24, 10.0, fine).unwrap();
    for _ in 0..200 {
        let axis = upright().moved(&RigidTransform::new(places.general()));
        let [low, thick, tall] = [0; 3].map(|_| 0.1 + 3.0 * random.unit());
        let corners = [
            [low, 0.0],
            [low + thick, 0.0],
            [low + thick, tall],
            [low, tall],
        ];
        let outline = axis.outline(&corners).into_iter();
        let outline = outline.map(|curve| starting_at(&curve, 20.0 * random.unit() - 10.0));
        let profile = profile(outline.collect());
        let built = axis.solid(&profile, 2.0);
        let moment = thick * tall * (low + thick / 2.0);
        let volume = built.body().volume(&MeasureOptions::default()).unwrap();
        assert_close(volume.value(), 2.0 * moment, &format!("{corners:?}"));
    }
}

/// The sections turned any way and moved, with every other one turned about the
/// reversed axis.
fn check_placed(mut places: Placements, volumes: bool) {
    let mut against = 0;
    let mut total = 0;
    for turn in 0..4 {
        let to = RigidTransform::new(places.general());
        let axis = if turn % 2 == 0 {
            upright()
        } else {
            upright().reversed()
        };
        let moved = axis.moved(&to);
        for section in sections() {
            let outline = axis.outline(&section.corners);
            let profile = profile(outline.iter().map(|curve| placed(curve, &to)).collect());
            let forward = moved.direction.cross(moved.out);
            against += usize::from(forward.dot(profile.frame().z_axis()) < 0.0);
            total += 1;
            for angle in [0.5, 3.0, 5.5] {
                let what = format!("{} {angle} at {to:?}", section.name);
                let built = moved.check(&profile, angle, &what);
                if volumes {
                    assert_volume(&built, angle * section.moment, &what);
                }
            }
        }
    }
    // Both ways round: along the profile's normal and against it.
    assert!((1..total).contains(&against), "{against} of {total}");
}

/// Up to 90 mm from the origin.
#[test]
fn sections_turned_any_way() {
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    check_placed(Placements::new(24, 10.0, fine).unwrap(), true);
}

/// Up to 1 km from the origin, where a coordinate is good to about 1e-10 mm.
#[test]
fn sections_far_from_the_origin() {
    let places = Placements::new(27, 100.0, Tolerance::default()).unwrap();
    check_placed(places, false);
}

/// Nothing is lost next to a full turn while the caps are apart.
#[test]
fn a_turn_that_leaves_a_thin_gap() {
    let axis = upright();
    let profile = axis.profile(&washer().corners);
    let angle = TAU - 1e-4;
    let built = axis.check(&profile, angle, "thin gap");
    assert_volume(&built, angle * washer().moment, "thin gap");
}
