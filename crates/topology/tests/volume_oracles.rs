//! The closed forms that task M1 names, beside those of `area` and `volume`: an
//! obliquely cut cylinder, the bodies with collapsed sides moved and inverted,
//! random boxes of whole millimetres, and an error that covers the true one at
//! the targets that a count of points just reaches.

use crate::collapsed_bodies::{line2, sound_bodies, tol, twin};
use geometry::{
    Circle, Circle2, Curve, Curve2, Curve2Derivatives, Cylinder, Ellipse, Ellipse2, Frame,
    GeometryError, Line, ParameterRange, Plane, Point2, Point3, RigidTransform, Vector2, Vector3,
    Winding,
};
use rcad_topology::{
    Body, Corner, EdgeGeometry, Face, FaceGeometry, Handle, IdSource, Measure, MeasureError,
    MeasureOptions,
};
use std::any::Any;
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;
use test_bodies::placements::{Rng, quarter_turn};
use test_bodies::{block, world};

type FaceMeasure = fn(&Body, Handle<Face>, &MeasureOptions) -> Result<Measure, MeasureError>;

fn options() -> MeasureOptions {
    MeasureOptions::default().with_error(1e-9)
}

fn moved() -> RigidTransform {
    let frame = Frame::new(
        Point3::new(3.0, -2.0, 5.0),
        Vector3::new(1.0, 2.0, 2.0),
        Vector3::new(2.0, 1.0, -2.0),
        tol(),
    );
    RigidTransform::new(frame.unwrap())
}

/// The area and the volume of `body` as built, moved, and each of those
/// inverted.
fn assert_measures_however_placed(body: &Body, [area, volume]: [f64; 2], what: &str) {
    let mut there = body.duplicate();
    for place in ["as built", "moved"] {
        let mut body = there.duplicate();
        for sign in [1.0, -1.0] {
            let found = [body.area(&options()), body.volume(&options())];
            for (found, exact) in found.into_iter().zip([area, sign * volume]) {
                let found = found.unwrap_or_else(|e| panic!("{what}, {place}: {e}"));
                let off = (found.value() - exact).abs();
                assert!(
                    off <= found.error(),
                    "{what}, {place}, {sign}: off by {off}, {found:?}"
                );
            }
            body.invert().unwrap();
        }
        there.transform(&moved(), tol()).unwrap();
    }
}

#[test]
fn the_bodies_with_collapsed_sides_have_their_closed_forms_however_placed() {
    // The cone has a radius of 3 and a height of 4, so a slant of 5.
    let cone = [24.0 * PI, 12.0 * PI];
    let half_ball = [3.0 * PI, 2.0 * PI / 3.0];
    let exact = [
        ("cone", cone),
        ("cone, rim in two arcs", cone),
        ("cone in two halves", cone),
        ("sphere", [4.0 * PI, 4.0 * PI / 3.0]),
        ("half ball", half_ball),
        ("dome", half_ball),
    ];
    for ((name, body), (same, exact)) in sound_bodies().into_iter().zip(exact) {
        assert_eq!(name, same);
        assert_measures_however_placed(&body, exact, name);
    }
}

/// `(t, height + rise cos t)`: where the plane `z = height + rise x / radius`
/// cuts a cylinder about the z axis, as seen on the cylinder.
struct Sinusoid {
    height: f64,
    rise: f64,
    domain: ParameterRange,
}

impl Curve2 for Sinusoid {
    fn domain(&self) -> ParameterRange {
        self.domain
    }

    fn evaluate(&self, t: f64) -> Result<Point2, GeometryError> {
        self.domain.check(t)?;
        Ok(Point2::new(t, self.height + self.rise * t.cos()))
    }

    fn derivatives(&self, t: f64, order: usize) -> Result<Curve2Derivatives, GeometryError> {
        let point = self.evaluate(t)?;
        Curve2Derivatives::from_fn(point, order, |k| {
            let u = if k == 1 { 1.0 } else { 0.0 };
            Vector2::new(u, self.rise * (t + k as f64 * FRAC_PI_2).cos())
        })
    }

    fn restricted(
        &self,
        range: ParameterRange,
    ) -> Result<Arc<dyn Curve2 + Send + Sync>, GeometryError> {
        Ok(Arc::new(Self {
            domain: range,
            ..*self
        }))
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

/// A cylinder about the z axis from `z = 0` to the plane
/// `z = height + rise x / radius`, which cuts it in an ellipse.
fn cut_cylinder(radius: f64, height: f64, rise: f64) -> Body {
    let turn = ParameterRange::FULL_TURN;
    let up = ParameterRange::new(0.0, height + rise.abs()).unwrap();
    let side = Cylinder::new(world(), radius, turn, up, tol()).unwrap();
    let reach = 2.0 * radius.hypot(rise);
    let wide = ParameterRange::new(-reach, reach).unwrap();
    let plane = |frame| Arc::new(Plane::new(frame, wide, wide, tol()).unwrap());
    let (x, z) = (Vector3::new(1.0, 0.0, 0.0), Vector3::new(0.0, 0.0, 1.0));
    let base = Frame::new(Point3::new(0.0, 0.0, 0.0), z * -1.0, x, tol()).unwrap();
    let long = radius.hypot(rise);
    let along = Vector3::new(radius / long, 0.0, rise / long);
    let slant = Vector3::new(-rise / long, 0.0, radius / long);
    let top = Frame::new(Point3::new(0.0, 0.0, height), slant, along, tol()).unwrap();

    let foot = Point3::new(radius, 0.0, 0.0);
    let head = Point3::new(radius, 0.0, height + rise);
    let seam = Line::between(foot, head, tol()).unwrap();
    let up_at = |u| line2([u, 0.0], [0.0, 1.0], seam.domain());
    let seam = EdgeGeometry {
        curve: Arc::new(seam),
        along: up_at(TAU),
        against: up_at(0.0),
    };
    let circle = |winding| {
        let start = Vector2::new(radius, 0.0);
        Arc::new(Circle2::new(Point2::new(0.0, 0.0), start, winding, turn).unwrap())
    };
    let bottom = EdgeGeometry {
        curve: Arc::new(Circle::new(base, radius, turn, tol()).unwrap()),
        along: circle(Winding::CounterClockwise),
        against: line2([TAU, 0.0], [-1.0, 0.0], turn),
    };
    let (start, quarter) = (Vector2::new(long, 0.0), Vector2::new(0.0, radius));
    let lid = Ellipse2::new(Point2::new(0.0, 0.0), start, quarter, turn, tol()).unwrap();
    let cut = EdgeGeometry {
        curve: Arc::new(Ellipse::new(top, long, radius, turn, tol()).unwrap()),
        along: Arc::new(lid),
        against: Arc::new(Sinusoid {
            height,
            rise,
            domain: turn,
        }),
    };

    let mut body = Body::new(IdSource::new());
    let outer = body.make_vertex_face_shell(foot, Arc::new(side)).unwrap();
    let lone = Corner::LoneVertex(outer);
    let face = |surface| FaceGeometry {
        surface,
        pcurves: Vec::new(),
    };
    let first = body
        .make_edge_face(lone, lone, bottom, Some(face(plane(base))))
        .unwrap();
    let on_side = Corner::Before(twin(&body, first));
    let rising = body.make_edge_vertex(on_side, head, seam).unwrap();
    let at_top = Corner::Before(twin(&body, rising));
    body.make_edge_face(at_top, at_top, cut, Some(face(plane(top))))
        .unwrap();
    body
}

#[test]
fn an_obliquely_cut_cylinder_has_the_volume_of_its_length_on_the_axis() {
    for [radius, height, rise] in [[1.0, 2.0, 1.0], [3.0, 5.0, -0.5], [0.25, 4.0, 2.0]] {
        let body = cut_cylinder(radius, height, rise);
        assert_eq!(body.validate(tol()), Ok(()), "{rise}");
        assert_eq!(body.validate_geometry(tol()), Ok(()), "{rise}");
        let side = TAU * radius * height;
        let ends = PI * radius * (radius + radius.hypot(rise));
        let exact = [side + ends, PI * radius * radius * height];
        assert_measures_however_placed(&body, exact, &format!("cut at {rise}"));
    }
}

#[test]
fn random_boxes_of_whole_millimetres_have_their_volumes_exactly() {
    let mut rng = Rng::new(0x5eed);
    let mut whole = |below: u32| (rng.next_u64() % u64::from(below)) as u32;
    for case in 0..16 {
        let [a, b, c] = [0; 3].map(|_| f64::from(1 + whole(40)));
        let shift = [0; 3].map(|_| whole(101) as i32 - 50);
        let place = quarter_turn(whole(24) as usize, shift).unwrap();
        let body = block([a, b, c], &place, tol()).unwrap().body;
        let area = 2.0 * (a * b + b * c + c * a);
        let what = format!("box {case}: {a} {b} {c} at {shift:?}");
        assert_measures_however_placed(&body, [area, a * b * c], &what);
        let found = body.volume(&options()).unwrap();
        assert_eq!(found.value().round(), a * b * c, "{what}");
    }
}

/// The cap of the cut cylinder is measured against its closed forms with the
/// target at, just over and just under what 8, 16 and 32 points a piece reach.
#[test]
fn the_error_covers_the_true_one_at_over_and_under_what_n_points_reach() {
    let [radius, height, rise] = [3.0, 5.0, -0.5];
    let body = cut_cylinder(radius, height, rise);
    let is_cap = |face: &Face| {
        let plane = face.surface().as_any().downcast_ref::<Plane>();
        plane.is_some_and(|plane| plane.frame().origin().z > 1.0)
    };
    let mut faces = body.faces().iter();
    let (cap, _) = faces.find(|(_, face)| is_cap(face)).unwrap();
    // On the cap `p · n` is the height of its plane over the origin.
    let area = PI * radius * radius.hypot(rise);
    let volume = PI * radius * radius * height / 3.0;
    let measures: [(&str, f64, FaceMeasure); 2] = [
        ("area", area, Body::face_area),
        ("volume", volume, Body::face_volume),
    ];
    for (name, exact, measure) in measures {
        let with = |target: f64, points: usize| {
            let options = MeasureOptions::default()
                .with_error(target)
                .with_max_points(points);
            match measure(&body, cap, &options) {
                Ok(found) => (true, found),
                Err(MeasureError::ErrorNotReached(best)) => (false, best),
                Err(other) => panic!("{name}, {points} points: {other}"),
            }
        };
        for points in [8, 16, 32] {
            let (_, best) = with(0.0, points);
            let reached = best.error();
            for (target, met) in [
                (reached.next_down(), false),
                (reached, true),
                (reached.next_up(), true),
            ] {
                let what = format!("{name}, {points} points, target {target:e}");
                let (ok, found) = with(target, points);
                assert_eq!(ok, met, "{what}");
                assert_eq!(found.error() <= target, met, "{what}");
                let off = (found.value() - exact).abs();
                assert!(off <= found.error(), "{what}: off by {off}, {found:?}");
            }
        }
    }
}
