//! M1 part 2: the volume of a face's contribution, a shell and a body, by
//! integrals on the exact shapes, through the public API only.

use geometry::{
    Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Surface, Vector2, Vector3,
};
use numeric::Tolerance;
use rcad_topology::{
    Body, BodyKind, Corner, EdgeGeometry, Face, FaceGeometry, Handle, IdSource, Measure,
    MeasureError, MeasureOptions,
};
use std::f64::consts::PI;
use std::sync::Arc;
use test_bodies::world;
use test_bodies::{BlindHole, TestBody, block, block_with_blind_hole, cylinder, half_cylinder};

fn tolerance() -> Tolerance {
    Tolerance::default()
}

fn moved() -> Frame {
    Frame::new(
        Point3::new(3.0, -2.0, 5.0),
        Vector3::new(1.0, 2.0, 2.0),
        Vector3::new(2.0, 1.0, -2.0),
        tolerance(),
    )
    .unwrap()
}

fn options() -> MeasureOptions {
    MeasureOptions::default().with_error(1e-9)
}

/// The volume is the closed form, and the error returned is at least how far
/// off it is.
fn assert_volume(body: &Body, expected: f64) {
    let measured = body.volume(&options()).unwrap();
    let off = (measured.value() - expected).abs();
    assert!(
        off <= measured.error(),
        "off by {off}, error {}",
        measured.error()
    );
    assert!(measured.error() <= 1e-9, "error {}", measured.error());
}

fn bodies() -> Vec<TestBody> {
    let mut all = Vec::new();
    for placement in [world(), moved()] {
        let t = tolerance();
        all.push(block([3.0, 4.0, 5.0], &placement, t).unwrap());
        all.push(cylinder(2.0, 7.0, &placement, t).unwrap());
        all.push(half_cylinder(2.0, 7.0, &placement, t).unwrap());
        let hole = BlindHole {
            centre: [5.0, 6.0],
            radius: 1.5,
            depth: 2.0,
        };
        all.push(block_with_blind_hole([10.0, 12.0, 6.0], hole, &placement, t).unwrap());
    }
    all
}

#[test]
fn the_volume_of_each_test_body_is_its_closed_form_in_either_placement() {
    for made in bodies() {
        assert_volume(&made.body, made.facts.volume);
    }
}

#[test]
fn moving_a_body_does_not_change_its_volume() {
    let t = tolerance();
    let pairs = [
        (
            block([3.0, 4.0, 5.0], &world(), t).unwrap(),
            block([3.0, 4.0, 5.0], &moved(), t).unwrap(),
        ),
        (
            cylinder(2.0, 7.0, &world(), t).unwrap(),
            cylinder(2.0, 7.0, &moved(), t).unwrap(),
        ),
    ];
    for (there, here) in pairs {
        let (a, b) = (
            there.body.volume(&options()).unwrap(),
            here.body.volume(&options()).unwrap(),
        );
        assert!((a.value() - b.value()).abs() <= a.error() + b.error());
    }
}

#[test]
fn a_body_has_the_volume_of_its_shells_and_a_shell_that_of_its_faces() {
    for made in bodies() {
        let body = &made.body;
        let (shell, _) = body.shells().iter().next().unwrap();
        let by_shell = body.shell_volume(shell, &options()).unwrap();
        let (mut by_faces, mut errors) = (0.0, 0.0);
        for (face, _) in body.faces().iter() {
            let part = body.face_volume(face, &options()).unwrap();
            by_faces += part.value();
            errors += part.error();
        }
        assert!((by_shell.value() - by_faces).abs() <= by_shell.error() + errors);
        let whole = body.volume(&options()).unwrap();
        assert!((whole.value() - by_shell.value()).abs() <= whole.error() + by_shell.error());
    }
}

#[test]
fn a_faces_contribution_is_measured_from_the_origin_of_the_model() {
    // A block at the origin: the three faces through it add nothing, and each
    // of the other three is a third of the volume.
    let made = block([3.0, 4.0, 5.0], &world(), tolerance()).unwrap();
    let mut contributions: Vec<f64> = made
        .body
        .faces()
        .iter()
        .map(|(face, _)| made.body.face_volume(face, &options()).unwrap().value())
        .collect();
    contributions.sort_by(f64::total_cmp);
    let third = made.facts.volume / 3.0;
    for (i, expected) in [0.0, 0.0, 0.0, third, third, third].into_iter().enumerate() {
        assert!(
            (contributions[i] - expected).abs() <= 1e-8,
            "{contributions:?}"
        );
    }
}

#[test]
fn turning_a_body_inside_out_changes_the_sign_of_its_volume() {
    for mut made in bodies() {
        let before = made.body.volume(&options()).unwrap();
        made.body.invert().unwrap();
        let after = made.body.volume(&options()).unwrap();
        assert!(before.value() > 0.0);
        assert!(after.value() < 0.0);
        assert!((before.value() + after.value()).abs() <= before.error() + after.error());
    }
}

#[test]
fn a_hole_takes_its_volume_off_the_block() {
    let hole = BlindHole {
        centre: [5.0, 6.0],
        radius: 1.5,
        depth: 2.0,
    };
    let made = block_with_blind_hole([10.0, 12.0, 6.0], hole, &world(), tolerance()).unwrap();
    assert_volume(&made.body, 10.0 * 12.0 * 6.0 - PI * 1.5 * 1.5 * 2.0);
}

#[test]
fn an_open_shell_has_no_volume() {
    let mut made = block([3.0, 4.0, 5.0], &world(), tolerance()).unwrap();
    let (shell, _) = made.body.shells().iter().next().unwrap();
    let (face, _) = made.body.faces().iter().next().unwrap();
    made.body.remove_face(face).unwrap();
    assert_eq!(made.body.volume(&options()), Err(MeasureError::NoVolume));
    assert_eq!(
        made.body.shell_volume(shell, &options()),
        Err(MeasureError::NoVolume)
    );
}

#[test]
fn a_sheet_has_no_volume_though_its_topology_is_closed() {
    let mut made = block([3.0, 4.0, 5.0], &world(), tolerance()).unwrap();
    made.body.set_kind(BodyKind::Sheet);
    let (shell, _) = made.body.shells().iter().next().unwrap();
    assert_eq!(made.body.volume(&options()), Err(MeasureError::NoVolume));
    assert_eq!(
        made.body.shell_volume(shell, &options()),
        Err(MeasureError::NoVolume)
    );
    assert!(made.body.area(&options()).is_ok());
}

#[test]
fn the_error_never_falls_below_the_true_one_over_a_range_of_sizes() {
    for radius in [1e-3, 0.5, 3.0, 250.0, 1e4] {
        let made = cylinder(radius, 2.0 * radius, &world(), tolerance()).unwrap();
        let measured = made
            .body
            .volume(&MeasureOptions::default().with_error(1e30))
            .unwrap();
        let off = (measured.value() - made.facts.volume).abs();
        assert!(
            off <= measured.error(),
            "radius {radius}: off {off}, error {}",
            measured.error()
        );
    }
}

/// The cylinder's top cap, a plane at its height, whose contribution is a third
/// of the height times its area.
fn top_cap(body: &Body) -> Handle<Face> {
    body.faces()
        .iter()
        .find(|(_, face)| {
            let surface: &dyn Surface = face.surface();
            surface
                .as_any()
                .downcast_ref::<Plane>()
                .is_some_and(|p| p.frame().origin().z > 1.0)
        })
        .unwrap()
        .0
}

#[test]
fn a_target_at_what_n_points_reach_stops_at_n_and_just_under_does_not() {
    let (radius, height) = (3.0, 2.0);
    let made = cylinder(radius, height, &world(), tolerance()).unwrap();
    let cap = top_cap(&made.body);
    let truth = PI * radius * radius * height / 3.0;
    let mut reached = Vec::new();
    for points in [8_usize, 16, 32] {
        let capped = MeasureOptions::default()
            .with_error(0.0)
            .with_max_points(points);
        let Err(MeasureError::ErrorNotReached(best)) = made.body.face_volume(cap, &capped) else {
            panic!("a target of 0 must not be reached with {points} points");
        };
        assert!(
            (best.value() - truth).abs() <= best.error(),
            "{points} points"
        );
        reached.push((points, best.error()));
    }
    assert!(reached[0].1 > reached[1].1, "{reached:?}");
    for (points, error) in reached {
        let with = |target: f64| {
            let o = MeasureOptions::default()
                .with_error(target)
                .with_max_points(points);
            made.body.face_volume(cap, &o)
        };
        let at = with(error).unwrap();
        assert_eq!(at.error(), error, "at, {points} points");
        assert!(with(error.next_up()).is_ok(), "just over, {points} points");
        assert!(
            matches!(
                with(error.next_down()),
                Err(MeasureError::ErrorNotReached(_))
            ),
            "just under, {points} points"
        );
    }
}

#[test]
fn a_target_just_under_what_the_cap_reaches_is_met_by_more_points() {
    let made = cylinder(3.0, 2.0, &world(), tolerance()).unwrap();
    let cap = top_cap(&made.body);
    let at = |points: usize| {
        let o = MeasureOptions::default()
            .with_error(0.0)
            .with_max_points(points);
        match made.body.face_volume(cap, &o) {
            Err(MeasureError::ErrorNotReached(best)) => best.error(),
            other => panic!("{other:?}"),
        }
    };
    let (e8, e16) = (at(8), at(16));
    let o = MeasureOptions::default()
        .with_error(e8.next_down())
        .with_max_points(16);
    assert_eq!(made.body.face_volume(cap, &o).unwrap().error(), e16);
}

#[test]
fn a_shells_target_is_shared_equally_between_its_faces() {
    let made = cylinder(3.0, 2.0, &world(), tolerance()).unwrap();
    let (shell, _) = made.body.shells().iter().next().unwrap();
    let faces = made.body.faces().len() as f64;
    let target = 1e-7;
    let measured = made
        .body
        .shell_volume(shell, &MeasureOptions::default().with_error(target))
        .unwrap();
    assert!(measured.error() <= target);
    let share = MeasureOptions::default().with_error(target / faces);
    let sum: f64 = made
        .body
        .faces()
        .iter()
        .map(|(face, _)| made.body.face_volume(face, &share).unwrap().error())
        .sum();
    assert_eq!(measured.error(), sum);
}

#[test]
fn options_are_checked() {
    let made = block([1.0, 1.0, 1.0], &world(), tolerance()).unwrap();
    let (shell, _) = made.body.shells().iter().next().unwrap();
    let (face, _) = made.body.faces().iter().next().unwrap();
    for bad in [
        MeasureOptions::default().with_error(-1.0),
        MeasureOptions::default().with_error(f64::NAN),
        MeasureOptions::default().with_max_points(7),
    ] {
        assert_eq!(made.body.volume(&bad), Err(MeasureError::InvalidOptions));
        assert_eq!(
            made.body.shell_volume(shell, &bad),
            Err(MeasureError::InvalidOptions)
        );
        assert_eq!(
            made.body.face_volume(face, &bad),
            Err(MeasureError::InvalidOptions)
        );
    }
    let boundary = MeasureOptions::default().with_error(1.0).with_max_points(8);
    assert!(made.body.volume(&boundary).is_ok());
}

#[test]
fn a_removed_face_is_a_stale_handle() {
    let mut made = block([1.0, 1.0, 1.0], &world(), tolerance()).unwrap();
    let (face, _) = made.body.faces().iter().next().unwrap();
    made.body.remove_face(face).unwrap();
    assert_eq!(
        made.body.face_volume(face, &options()),
        Err(MeasureError::Topology(
            rcad_topology::TopologyError::StaleHandle
        ))
    );
}

#[test]
fn the_error_of_having_no_volume_says_so() {
    let error = MeasureError::NoVolume;
    assert_eq!(format!("{error:?}"), "NoVolume");
    assert!(error.to_string().contains("volume"));
}

type P = [i64; 3];

fn point(p: P) -> Point3 {
    Point3::new(p[0] as f64, p[1] as f64, p[2] as f64)
}

fn determinant(p: [P; 4]) -> i64 {
    let d = |i: usize| [0, 1, 2].map(|k| p[i][k] - p[0][k]);
    let (a, b, c) = (d(1), d(2), d(3));
    a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
}

/// A plane through three corners, facing out, with the corner of a triangle's
/// loop going anticlockwise seen from outside.
struct Facet {
    surface: Arc<Plane>,
    frame: Frame,
}

impl Facet {
    fn new(a: Point3, b: Point3, c: Point3) -> Self {
        let centre = Point3::new(
            (a.x + b.x + c.x) / 3.0,
            (a.y + b.y + c.y) / 3.0,
            (a.z + b.z + c.z) / 3.0,
        );
        let frame = Frame::new(centre, (b - a).cross(c - a), b - a, tolerance()).unwrap();
        let reach = 4.0
            * [a, b, c]
                .iter()
                .map(|&p| (p - centre).length())
                .sum::<f64>()
            + 1.0;
        let range = ParameterRange::new(-reach, reach).unwrap();
        let surface = Arc::new(Plane::new(frame, range, range, tolerance()).unwrap());
        Self { surface, frame }
    }

    fn uv(&self, p: Point3) -> Point2 {
        let offset = p - self.frame.origin();
        Point2::new(
            offset.dot(self.frame.x_axis()),
            offset.dot(self.frame.y_axis()),
        )
    }

    /// The line from `from` to `to` on this plane, with the parameter of the
    /// 3D line between them.
    fn pcurve(&self, from: Point3, to: Point3) -> Arc<Line2> {
        let length = (to - from).length();
        let (a, b) = (self.uv(from), self.uv(to));
        let mut velocity = Vector2::new((b.u - a.u) / length, (b.v - a.v) / length);
        if velocity.length() < 1e-9 {
            // An edge square to this plane: the p-curve is a placeholder that
            // moves to a face it lies on before the body is finished.
            velocity = Vector2::new(1.0, 0.0);
        }
        Arc::new(Line2::new(a, velocity, ParameterRange::new(0.0, length).unwrap()).unwrap())
    }
}

/// A tetrahedron with integer corners, whose corner 3 is the apex over the
/// triangle of the first three. The body passes `validate()`.
fn tetrahedron(corners: [P; 4]) -> Body {
    let mut corners = corners;
    if determinant(corners) < 0 {
        corners.swap(1, 2);
    }
    let [p0, p1, p2, p3] = corners.map(point);
    let base = Facet::new(p0, p2, p1);
    let side01 = Facet::new(p0, p1, p3);
    let side12 = Facet::new(p1, p2, p3);
    let rest = Facet::new(p2, p0, p3);
    let edge = |from: Point3, to: Point3, along: &Facet, against: &Facet| EdgeGeometry {
        curve: Arc::new(Line::between(from, to, tolerance()).unwrap()),
        along: along.pcurve(from, to),
        against: against.pcurve(from, to),
    };

    let mut body = Body::new(IdSource::new());
    let bound = body
        .make_vertex_face_shell(p0, rest.surface.clone())
        .unwrap();
    let foot0 = body
        .make_edge_vertex(Corner::LoneVertex(bound), p1, edge(p0, p1, &rest, &rest))
        .unwrap();
    let twin = |body: &Body, h| body.halfedges().get(h).unwrap().twin();
    let foot1 = body
        .make_edge_vertex(
            Corner::Before(twin(&body, foot0)),
            p2,
            edge(p1, p2, &rest, &rest),
        )
        .unwrap();
    body.make_edge_face(
        Corner::Before(foot0),
        Corner::Before(twin(&body, foot1)),
        edge(p0, p2, &base, &rest),
        Some(FaceGeometry {
            surface: base.surface.clone(),
            pcurves: vec![base.pcurve(p1, p2), base.pcurve(p0, p1)],
        }),
    )
    .unwrap();
    let spike = body
        .make_edge_vertex(Corner::Before(foot0), p3, edge(p0, p3, &rest, &rest))
        .unwrap();
    let spike_back = twin(&body, spike);
    body.make_edge_face(
        Corner::Before(foot1),
        Corner::Before(spike_back),
        edge(p1, p3, &side01, &rest),
        Some(FaceGeometry {
            surface: side01.surface.clone(),
            pcurves: vec![side01.pcurve(p0, p3), side01.pcurve(p0, p1)],
        }),
    )
    .unwrap();
    let closing = body.halfedges().get(foot1).unwrap().next();
    let back = body.halfedges().get(closing).unwrap().next();
    let back = body.halfedges().get(back).unwrap().next();
    body.make_edge_face(
        Corner::Before(closing),
        Corner::Before(back),
        edge(p2, p3, &side12, &rest),
        Some(FaceGeometry {
            surface: side12.surface.clone(),
            pcurves: vec![side12.pcurve(p1, p3), side12.pcurve(p1, p2)],
        }),
    )
    .unwrap();
    body
}

/// A small generator, so that the tetrahedra are the same on every run.
struct Lcg(u64);

impl Lcg {
    fn next(&mut self, range: i64) -> i64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((self.0 >> 33) % (2 * range as u64 + 1)) as i64 - range
    }
}

fn random_tetrahedra(count: usize) -> Vec<[P; 4]> {
    let mut rng = Lcg(0x5eed);
    let mut found = Vec::new();
    while found.len() < count {
        let corners = [0; 4].map(|_| [0; 3].map(|_| rng.next(20)));
        if determinant(corners).abs() >= 12 {
            found.push(corners);
        }
    }
    found
}

/// The volume is `|determinant| / 6`, so six times it is an integer.
fn assert_exact(body: &Body, determinant: i64) {
    assert_exact_within(body, determinant, 1e-9);
}

fn assert_exact_within(body: &Body, determinant: i64, target: f64) {
    let measured = body
        .volume(&MeasureOptions::default().with_error(target))
        .unwrap();
    let six = 6.0 * measured.value();
    assert!(
        (six - determinant as f64).abs() <= 6.0 * measured.error(),
        "{six} against {determinant}"
    );
    assert!(measured.error() <= target);
    assert_eq!(six.round() as i64, determinant);
}

#[test]
fn the_corner_tetrahedron_is_a_sixth() {
    let body = tetrahedron([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]]);
    assert_eq!(body.validate(tolerance()), Ok(()));
    assert_exact(&body, 1);
}

#[test]
fn a_tetrahedron_with_integer_corners_has_a_volume_of_the_determinant_over_six() {
    for corners in random_tetrahedra(24) {
        let body = tetrahedron(corners);
        assert_eq!(body.validate(tolerance()), Ok(()), "{corners:?}");
        assert_exact(&body, determinant(corners).abs());
    }
}

#[test]
fn a_tetrahedron_given_the_other_way_round_is_the_same_body() {
    let corners = [[1, 2, 3], [7, 2, 4], [2, 9, -3], [-4, 1, 8]];
    let swapped = [corners[0], corners[2], corners[1], corners[3]];
    assert_ne!(determinant(corners).signum(), determinant(swapped).signum());
    assert_exact(&tetrahedron(corners), determinant(corners).abs());
    assert_exact(&tetrahedron(swapped), determinant(swapped).abs());
}

#[test]
fn moving_a_tetrahedron_by_whole_millimetres_leaves_its_volume() {
    // Rounding grows with the distance from the origin, so the target here is
    // 1e-7, not the 1e-9 used near it (see docs/enhancements.md).
    for corners in random_tetrahedra(6) {
        let far = corners.map(|p| [p[0] + 1000, p[1] - 700, p[2] + 30]);
        assert_exact_within(&tetrahedron(far), determinant(corners).abs(), 1e-7);
    }
}

#[test]
fn turning_a_tetrahedron_inside_out_changes_the_sign_of_its_volume() {
    for corners in random_tetrahedra(6) {
        let mut body = tetrahedron(corners);
        body.invert().unwrap();
        let measured = body.volume(&options()).unwrap();
        let six = 6.0 * measured.value();
        assert!(
            (six + determinant(corners).abs() as f64).abs() <= 6.0 * measured.error(),
            "{six}"
        );
    }
}

#[test]
fn a_tetrahedron_with_a_face_removed_has_no_volume() {
    let mut body = tetrahedron([[0, 0, 0], [4, 0, 0], [0, 3, 0], [0, 0, 5]]);
    let (face, _) = body.faces().iter().next().unwrap();
    body.remove_face(face).unwrap();
    assert_eq!(body.volume(&options()), Err(MeasureError::NoVolume));
}

#[test]
fn the_error_never_falls_below_the_true_one_far_from_the_origin() {
    let corners = [[1, 2, 3], [7, 2, 4], [2, 9, -3], [-4, 1, 8]];
    let exact = determinant(corners).abs() as f64 / 6.0;
    for far in [1_000_000_i64, 1_000_000_000] {
        let moved = corners.map(|p| [p[0] + far, p[1] - far, p[2] + far]);
        let body = tetrahedron(moved);
        for target in [1e-9, 1e30] {
            match body.volume(&MeasureOptions::default().with_error(target)) {
                Ok(measured) => assert!(
                    (measured.value() - exact).abs() <= measured.error(),
                    "moved {far}, target {target}: value {}, error {}",
                    measured.value(),
                    measured.error()
                ),
                Err(MeasureError::ErrorNotReached(_)) => {}
                Err(other) => panic!("moved {far}, target {target}: {other:?}"),
            }
        }
    }
}

/// What a face reaches at a share of the target, whether or not it is enough.
fn reached(result: Result<Measure, MeasureError>) -> Measure {
    match result {
        Ok(measured) | Err(MeasureError::ErrorNotReached(measured)) => measured,
        Err(other) => panic!("{other:?}"),
    }
}

/// The faces' best measures added in order, as the whole is, and whether
/// any of them missed its share.
fn sum_of_faces(body: &Body, faces: &[Handle<Face>], share: &MeasureOptions) -> (f64, f64, bool) {
    faces
        .iter()
        .fold((0.0, 0.0, false), |(value, error, missed), &face| {
            let best = reached(body.face_volume(face, share));
            (
                value + best.value(),
                error + best.error(),
                missed || best.error() > share.error(),
            )
        })
}

/// A tetrahedron of volume 3 about 800 mm from the origin, some of whose
/// faces cannot reach a share of 3e-9 or 1e-9 mm³.
fn small_and_far() -> Body {
    let corners = [
        [419, 764, -88],
        [451, 838, -79],
        [422, 763, -71],
        [422, 765, -75],
    ];
    assert_eq!(determinant(corners).abs(), 18);
    tetrahedron(corners)
}

/// The payload is the faces' best summed and brackets the exact value. Its
/// error is above the whole target when the faces' errors add up past it; at
/// 3e-9 they do not, so the sum is returned though a face missed its share.
fn assert_whole_best(
    result: Result<Measure, MeasureError>,
    exact: f64,
    target: f64,
    faces: (f64, f64, bool),
) {
    let (value, error, missed) = faces;
    assert!(missed, "no face missed its share of {target}");
    if error <= target {
        let met = result.unwrap();
        assert_eq!((met.value(), met.error()), (value, error));
        assert!(met.error() <= target);
        return;
    }
    let Err(MeasureError::ErrorNotReached(best)) = result else {
        panic!("{result:?}");
    };
    assert!(
        (best.value() - exact).abs() <= best.error(),
        "value {}, error {}",
        best.value(),
        best.error()
    );
    assert_eq!((best.value(), best.error()), (value, error));
    if target == 1e-9 {
        assert!(best.error() > target, "error {}", best.error());
    }
}

#[test]
fn a_volume_that_misses_its_target_carries_the_best_of_the_whole_body() {
    for target in [3e-9, 1e-9] {
        for (inverted, exact) in [(false, 3.0), (true, -3.0)] {
            let mut body = small_and_far();
            if inverted {
                body.invert().unwrap();
            }
            let faces: Vec<_> = body.faces().iter().map(|(face, _)| face).collect();
            let share = MeasureOptions::default().with_error(target / faces.len() as f64);
            let expected = sum_of_faces(&body, &faces, &share);
            let whole = MeasureOptions::default().with_error(target);
            assert_whole_best(body.volume(&whole), exact, target, expected);
        }
    }
}

#[test]
fn a_shell_volume_that_misses_its_target_carries_the_best_of_the_whole_shell() {
    let body = small_and_far();
    let (shell, faces) = body.shells().iter().next().unwrap();
    let faces = faces.faces().to_vec();
    for target in [3e-9, 1e-9] {
        let share = MeasureOptions::default().with_error(target / faces.len() as f64);
        let expected = sum_of_faces(&body, &faces, &share);
        let whole = MeasureOptions::default().with_error(target);
        assert_whole_best(body.shell_volume(shell, &whole), 3.0, target, expected);
    }
}

fn whole(target: f64) -> MeasureOptions {
    MeasureOptions::default().with_error(target)
}

fn assert_met(result: Result<Measure, MeasureError>, exact: f64, target: f64) {
    let measured = result.unwrap_or_else(|e| panic!("target {target}: {e:?}"));
    assert!(measured.error() <= target, "error {}", measured.error());
    assert!(
        (measured.value() - exact).abs() <= measured.error(),
        "value {}, error {}",
        measured.value(),
        measured.error()
    );
}

/// The neighbouring targets in `[under, met]` where the call goes from failing
/// to met, with what it returned at each. The sum that the failing call at
/// `under` carries is tried first, then the floats beside it, and a bisection
/// takes over if the flip is at none of them.
fn flip(
    call: impl Fn(f64) -> Result<Measure, MeasureError>,
    under: f64,
    met: f64,
) -> (f64, Measure, f64, Measure) {
    let Err(MeasureError::ErrorNotReached(mut best)) = call(under) else {
        panic!("{under} should fail");
    };
    let mut measured = call(met).unwrap_or_else(|e| panic!("target {met}: {e:?}"));
    let sum = best.error();
    let mut guesses = [sum, sum.next_down(), sum.next_up()].into_iter();
    let (mut under, mut met) = (under, met);
    while under.next_up() < met {
        let at = guesses
            .find(|&guess| under < guess && guess < met)
            .unwrap_or(under + (met - under) / 2.0);
        match call(at) {
            Ok(found) => (met, measured) = (at, found),
            Err(MeasureError::ErrorNotReached(found)) => (under, best) = (at, found),
            Err(other) => panic!("target {at}: {other:?}"),
        }
    }
    (under, best, met, measured)
}

fn assert_flip(call: impl Fn(f64) -> Result<Measure, MeasureError>, exact: f64) {
    assert_flip_between(call, exact, 1e-9, 3e-9);
}

fn assert_flip_between(
    call: impl Fn(f64) -> Result<Measure, MeasureError>,
    exact: f64,
    failing: f64,
    meeting: f64,
) {
    let (under, best, met, measured) = flip(call, failing, meeting);
    assert_met(Ok(measured), exact, met);
    assert!(best.error() > under, "payload {} at {under}", best.error());
}

#[test]
fn a_volume_whose_summed_error_meets_the_whole_target_is_returned() {
    let body = small_and_far();
    assert_met(body.volume(&whole(3e-9)), 3.0, 3e-9);
    let (shell, _) = body.shells().iter().next().unwrap();
    assert_met(body.shell_volume(shell, &whole(3e-9)), 3.0, 3e-9);
}

#[test]
fn a_volume_target_flips_from_failing_to_met_where_the_sum_meets_it() {
    let body = small_and_far();
    assert_flip(|target| body.volume(&whole(target)), 3.0);
    let (shell, _) = body.shells().iter().next().unwrap();
    assert_flip(|target| body.shell_volume(shell, &whole(target)), 3.0);
}

#[test]
fn faces_converging_at_different_rates_meet_a_target_their_sum_meets() {
    let made = cylinder(3.0, 2.0, &world(), tolerance()).unwrap();
    let capped = |target: f64| whole(target).with_max_points(16);
    let faces: Vec<_> = made.body.faces().iter().map(|(face, _)| face).collect();
    let best_sum: f64 = faces
        .iter()
        .map(|&face| reached(made.body.face_volume(face, &capped(0.0))).error())
        .sum();
    let target = best_sum * 1.05;
    let share = capped(target / faces.len() as f64);
    let (_, error, missed) = sum_of_faces(&made.body, &faces, &share);
    assert!(missed, "every face met its share");
    assert!(error <= target, "the faces add up to {error}");
    let exact = PI * 9.0 * 2.0;
    let volume = made.body.volume(&capped(target)).unwrap();
    assert!(volume.error() <= target);
    assert!((volume.value() - exact).abs() <= volume.error());
    let (shell, _) = made.body.shells().iter().next().unwrap();
    assert!(made.body.shell_volume(shell, &capped(target)).is_ok());
    let under = made.body.volume(&capped(best_sum / 2.0));
    assert!(matches!(
        under,
        Err(MeasureError::ErrorNotReached(best)) if best.error() > best_sum / 2.0
    ));
}

fn inverted_small_and_far() -> Body {
    let mut body = small_and_far();
    body.invert().unwrap();
    body
}

#[test]
fn an_inverted_volume_whose_summed_error_meets_the_whole_target_is_returned() {
    let body = inverted_small_and_far();
    for target in [1e-8, 1e-7] {
        assert_met(body.volume(&whole(target)), -3.0, target);
        let (shell, _) = body.shells().iter().next().unwrap();
        assert_met(body.shell_volume(shell, &whole(target)), -3.0, target);
    }
}

/// The inverted body's faces add up to about 5.6e-9, so 3e-9 fails (as
/// `assert_whole_best` has it) and 1e-8 is met. The target is met when the
/// summed error is `<=` it, so the two bounds returned by the search are
/// neighbouring floats with the sum at the upper one.
#[test]
fn an_inverted_volume_target_flips_from_failing_to_met_where_the_sum_meets_it() {
    let body = inverted_small_and_far();
    assert_flip_between(|target| body.volume(&whole(target)), -3.0, 3e-9, 1e-8);
    let (shell, _) = body.shells().iter().next().unwrap();
    assert_flip_between(
        |target| body.shell_volume(shell, &whole(target)),
        -3.0,
        3e-9,
        1e-8,
    );
}
