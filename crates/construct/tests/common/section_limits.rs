//! Helpers for the boundary tests of `line_up_sections` (`line_up_counts`,
//! `line_up_closed_boundaries`, `line_up_smooth_boundaries`).
//!
//! Everything here is built from the public API only. Degree-1 segments are exact: the control
//! points are the joints, bit for bit, so joints and distances can be made exact dyadic numbers
//! and a threshold can be set to the very bit.
//!
//! A section is a `Vec<NurbsCurve>`, each curve one segment. `Point3` has no `distance` in the
//! public API; `dist` is `(a - b).length()`, the same expression `nurbs` uses for the distances
//! in its own errors.

use geometry::Point3;
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};
use rcad_construct::{
    ConstructError, LineUpOptions, LinedUp, SectionChange, StartMove, line_up_sections,
};

pub type Section = Vec<NurbsCurve>;
pub type Xyz = [f64; 3];

/// `2^-17`, the linear tolerance of most of the boundary tests: an exact power of two, so a
/// distance can be set equal to it.
pub const LINEAR: f64 = 1.0 / 131072.0;
pub const ANGULAR: f64 = 1e-11;
/// `2^-1074`, the least subnormal.
pub const TINY: f64 = 5e-324;

/// Linear tolerances the thresholds are tried at: three exact powers of two, far apart.
pub const LINEARS: [f64; 3] = [LINEAR, 1.0 / 1_099_511_627_776.0, 0.5];

pub const UNCHANGED: SectionChange = SectionChange::new(false, StartMove::Unchanged);

// ---- floating point ---------------------------------------------------------------------

/// The next `f64` above a positive finite `x`.
pub fn up(x: f64) -> f64 {
    assert!(x > 0.0 && x.is_finite());
    f64::from_bits(x.to_bits() + 1)
}

/// The next `f64` below a positive finite `x`.
pub fn down(x: f64) -> f64 {
    assert!(x > 0.0 && x.is_finite());
    f64::from_bits(x.to_bits() - 1)
}

/// `[next_down(x), x, next_up(x)]`: under, at and over a threshold `x`.
pub fn around(x: f64) -> [f64; 3] {
    [down(x), x, up(x)]
}

/// `2^e` exactly, for `e` in the normal range.
pub fn pow2(e: i32) -> f64 {
    assert!((-1022..=1023).contains(&e));
    f64::from_bits(((e + 1023) as u64) << 52)
}

pub fn tol(linear: f64, angular: f64) -> Tolerance {
    Tolerance::new(linear, angular).unwrap()
}

pub fn dist(a: Point3, b: Point3) -> f64 {
    (a - b).length()
}

pub fn pt(a: Xyz) -> Point3 {
    Point3::new(a[0], a[1], a[2])
}

pub fn xyz(q: Point3) -> Xyz {
    [q.x, q.y, q.z]
}

// ---- running ----------------------------------------------------------------------------

pub fn run(sections: &[Section], linear: f64, angular: f64) -> Result<LinedUp, ConstructError> {
    line_up_sections(sections, LineUpOptions::default(), tol(linear, angular))
}

/// At `LINEAR` and `ANGULAR`.
pub fn run_default(sections: &[Section]) -> Result<LinedUp, ConstructError> {
    run(sections, LINEAR, ANGULAR)
}

pub fn run_as_given(
    sections: &[Section],
    linear: f64,
    angular: f64,
) -> Result<LinedUp, ConstructError> {
    line_up_sections(
        sections,
        LineUpOptions::default().with_as_given(true),
        tol(linear, angular),
    )
}

// ---- degree-1 sections ------------------------------------------------------------------

/// A degree-1 segment over `[0, 1]`.
pub fn segment(a: Xyz, b: Xyz) -> NurbsCurve {
    NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![pt(a), pt(b)],
        vec![1.0, 1.0],
    )
    .unwrap()
}

/// `joints.len() - 1` segments through the joints.
pub fn open_polyline(joints: &[Xyz]) -> Section {
    joints.windows(2).map(|w| segment(w[0], w[1])).collect()
}

/// `joints.len()` segments; the last returns to the first joint, bit for bit.
pub fn closed_polygon(joints: &[Xyz]) -> Section {
    let n = joints.len();
    (0..n)
        .map(|i| segment(joints[i], joints[(i + 1) % n]))
        .collect()
}

/// `n` open segments zig-zagging along x in the plane `z`: `n + 1` joints, the first and the last
/// more than 1 apart, so the section is open at any linear tolerance up to 1.
pub fn zigzag(n: usize, z: f64) -> Section {
    let joints: Vec<Xyz> = (0..=n).map(|i| [i as f64, (i % 2) as f64, z]).collect();
    open_polyline(&joints)
}

/// A regular `n`-gon of radius 1, counter-clockwise seen from +z, joint 0 at `(1, 0)`.
pub fn regular_polygon(n: usize, z: f64) -> Section {
    let joints: Vec<Xyz> = (0..n)
        .map(|i| {
            let a = std::f64::consts::TAU * i as f64 / n as f64;
            [a.cos(), a.sin(), z]
        })
        .collect();
    closed_polygon(&joints)
}

/// The square with corners `(+-h, +-h, z)`, four segments, joint 0 at `(h, h)`, counter-clockwise
/// seen from +z. Its vector area is `(0, 0, 4 h^2)`, its perimeter `8 h`.
pub fn square_of(h: f64, z: f64) -> Section {
    closed_polygon(&[[h, h, z], [-h, h, z], [-h, -h, z], [h, -h, z]])
}

/// The unit-half-width square, `square_of(1.0, z)`.
pub fn square(z: f64) -> Section {
    square_of(1.0, z)
}

/// A closed section of one segment: the square of half-width 1 as one degree-1 curve that starts
/// in the middle of its top leg, `(0, 1, z)`, so that the closing joint is smooth.
pub fn closed_one(z: f64) -> Section {
    polyline_segment(&[
        [0.0, 1.0, z],
        [-1.0, 1.0, z],
        [-1.0, -1.0, z],
        [1.0, -1.0, z],
        [1.0, 1.0, z],
        [0.0, 1.0, z],
    ])
}

/// One degree-1 segment through `points` (a closed one repeats the first point at the end), with
/// knots `0, 0, 1, 2, ..., m-1, m-1` for `m` points: span `i` is the leg from point `i` to point
/// `i + 1`, and parameter `i + u` is `(1 - u) p_i + u p_{i+1}`.
pub fn polyline_segment(points: &[Xyz]) -> Section {
    let m = points.len();
    let mut knots = vec![0.0, 0.0];
    knots.extend((1..m - 1).map(|i| i as f64));
    knots.extend([(m - 1) as f64, (m - 1) as f64]);
    curve_section(1, knots, points, vec![1.0; m])
}

/// One segment of any degree, with the knots and weights given.
pub fn curve_section(degree: usize, knots: Vec<f64>, points: &[Xyz], weights: Vec<f64>) -> Section {
    vec![
        NurbsCurve::new(
            KnotVector::new(degree, knots).unwrap(),
            points.iter().map(|&q| pt(q)).collect(),
            weights,
        )
        .unwrap(),
    ]
}

/// The first control point of the first segment.
pub fn start_of(section: &Section) -> Xyz {
    xyz(section[0].control_points()[0])
}

/// The list rotated left by `k`: new segment `i` is old segment `(i + k) % n`.
pub fn rotate_list(section: &Section, k: usize) -> Section {
    let n = section.len();
    (0..n).map(|i| section[(i + k) % n].clone()).collect()
}

/// `section` turned the way the kernel turns one: the segments in the opposite order, each one
/// reversed by `NurbsCurve::reversed`.
pub fn turned(section: &Section) -> Section {
    section
        .iter()
        .rev()
        .map(|c| c.reversed().unwrap())
        .collect()
}

/// The same section with every control point mapped; knots and weights are kept.
pub fn map_points(section: &Section, f: impl Fn(Xyz) -> Xyz) -> Section {
    section
        .iter()
        .map(|c| {
            NurbsCurve::new(
                c.knots().clone(),
                c.control_points().iter().map(|&q| pt(f(xyz(q)))).collect(),
                c.weights().to_vec(),
            )
            .unwrap()
        })
        .collect()
}

/// Every coordinate times `f`; exact when `f` is a power of two.
pub fn scaled(section: &Section, f: f64) -> Section {
    map_points(section, |q| [q[0] * f, q[1] * f, q[2] * f])
}

/// A tilt about the x axis by `phi`, then a lift of `z`: `(x, y, 0)` goes to
/// `(x, y cos phi, y sin phi + z)`. For a square in the plane `z = 0` the vector area turns from
/// `+z` by `phi` (about x).
pub fn tilt_x(section: &Section, phi: f64, z: f64) -> Section {
    let (s, c) = phi.sin_cos();
    map_points(section, |q| [q[0], q[1] * c, q[1] * s + z])
}

/// `(x, y, z)` goes to `(x, offset + z, y)`: a section in the plane `z = 0` stands up in the plane
/// `y = offset`. Every coordinate stays exact, and the vector area of the result is exactly at a
/// right angle to the original's.
pub fn stand_up(section: &Section, offset: f64) -> Section {
    map_points(section, |q| [q[0], offset + q[2], q[1]])
}

// ---- the vector area, read from the library's own error ----------------------------------

/// A square so large that it is accepted whenever `S` is refused: used as section 0 to read the
/// `(area, perimeter)` the library computes for a small section at index 1.
pub fn huge_reference() -> Section {
    square_of(pow2(60), 0.0)
}

/// Linear tolerance for the reading: refuses any section with `area / perimeter < 2^40`, accepts
/// `huge_reference` (ratio `2^59`).
const PROBE: f64 = 1_099_511_627_776.0;

/// The `(area, perimeter)` of `NoOrientation` for `section` at index 1 (four segments, ratio of
/// area to perimeter below `2^40`), after a huge section 0 that is accepted.
pub fn read_area_at_1(section: &Section) -> (f64, f64) {
    match run(&[huge_reference(), section.clone()], PROBE, ANGULAR) {
        Err(ConstructError::NoOrientation {
            section: 1,
            area,
            perimeter,
        }) => (area, perimeter),
        other => panic!("expected NoOrientation at 1, got {other:?}"),
    }
}

/// As `read_area_at_1`, for `section` at index 0 (another section after it, anything with the
/// same count).
pub fn read_area_at_0(section: &Section) -> (f64, f64) {
    match run(&[section.clone(), section.clone()], PROBE, ANGULAR) {
        Err(ConstructError::NoOrientation {
            section: 0,
            area,
            perimeter,
        }) => (area, perimeter),
        other => panic!("expected NoOrientation at 0, got {other:?}"),
    }
}

/// The largest `linear` that the rule `area < perimeter * linear` (refused) still accepts: the
/// `L` with `perimeter * L <= area < perimeter * next_up(L)`, in `f64` arithmetic. If
/// `perimeter * L == area` exactly, "equal is accepted" is what is being tried.
pub fn largest_accepted_linear(area: f64, perimeter: f64) -> f64 {
    assert!(area > 0.0 && perimeter > 0.0 && (area / perimeter).is_finite());
    let mut l = area / perimeter;
    while perimeter * l > area {
        l = down(l);
    }
    while perimeter * up(l) <= area {
        l = up(l);
    }
    l
}
