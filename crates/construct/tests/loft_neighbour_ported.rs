//! P4-15 part b: cases of `end_derivatives_from_surface` that an earlier branch
//! (`aws/loft-end-neighbour`) tested and `loft_neighbour*.rs` does not:
//! non-finite partials, the sign of a zero `across`, the side of the
//! neighbour in `u` and at both ends of its `v` domain, a loft through the
//! helper's vectors at both ends, and the mirror in `z`.

use crate::common;
use crate::ends_common;

use common::*;
use ends_common::*;
use geometry::{
    BoundingBox, Curve2, GeometryError, Line2, ParameterRange, Plane, Point2, Point3, Side,
    Surface, SurfaceDerivatives, Vector2, Vector3,
};
use nurbs::NurbsCurve;
use rcad_construct::{
    ConstructError, EndDerivatives, EndSurfaceOptions, LoftEnd, LoftOptions,
    end_derivatives_from_surface,
};
use std::f64::consts::TAU;

const ENDS: [LoftEnd; 2] = [LoftEnd::First, LoftEnd::Last];

fn with_curvature(curvature: bool) -> EndSurfaceOptions {
    EndSurfaceOptions::default().with_curvature(curvature)
}

fn plane() -> Plane {
    Plane::new(
        unit_frame_at(0.0),
        range(-1.0, 3.0),
        range(-1.0, 3.0),
        tolerance(),
    )
    .unwrap()
}

fn path() -> Line2 {
    Line2::new(
        Point2::new(0.0, 0.0),
        Vector2::new(1.0, 0.0),
        range(0.0, 1.0),
    )
    .unwrap()
}

fn raised_line(z0: f64, z1: f64) -> NurbsCurve {
    line_curve(p(0.0, 0.0, z0), p(1.0, 0.0, z1), 0.0, 1.0)
}

fn up() -> Vector2 {
    Vector2::new(0.0, 1.0)
}

fn same_vectors(a: &[Vector3], b: &[Vector3]) -> bool {
    a.len() == b.len()
        && a.iter()
            .zip(b)
            .all(|(x, y)| x.x == y.x && x.y == y.y && x.z == y.z)
}

fn mirror(t: Vector3) -> Vector3 {
    v(t.x, t.y, -t.z)
}

// ---- the sphere's sides ----

fn on_sphere(
    end: LoftEnd,
    domain: (f64, f64),
    phi0: f64,
    across: Vector2,
) -> Result<EndDerivatives, ConstructError> {
    let eq = equator();
    let dom = eq.domain();
    let path = Line2::new(Point2::new(dom.start(), phi0), Vector2::new(1.0, 0.0), dom).unwrap();
    let sphere = Sphere::new(eq.clone(), p(0.0, 0.0, 0.0), R, range(domain.0, domain.1));
    end_derivatives_from_surface(
        end,
        &[at_latitude(&eq, phi0)],
        &sphere,
        &[&path as &dyn Curve2],
        across,
        with_curvature(true),
        tolerance(),
    )
}

/// The neighbour's `v` domain that touches the section at `v = 0` from
/// below (`First`) or above (`Last`), the loft going up.
fn inside_domain(end: LoftEnd) -> (f64, f64) {
    match end {
        LoftEnd::First => (-1.0, 0.0),
        _ => (0.0, 1.0),
    }
}

#[test]
fn the_side_of_the_neighbour_in_v_follows_across_and_the_end() {
    let cases = [
        (LoftEnd::First, (0.0, 1.0), -LAMBDA, true),
        (LoftEnd::First, (0.0, 1.0), LAMBDA, false),
        (LoftEnd::First, (-1.0, 0.0), LAMBDA, true),
        (LoftEnd::First, (-1.0, 0.0), -LAMBDA, false),
        (LoftEnd::Last, (0.0, 1.0), LAMBDA, true),
        (LoftEnd::Last, (0.0, 1.0), -LAMBDA, false),
        (LoftEnd::Last, (-1.0, 0.0), -LAMBDA, true),
        (LoftEnd::Last, (-1.0, 0.0), LAMBDA, false),
    ];
    for (end, domain, across_v, ok) in cases {
        let got = on_sphere(end, domain, 0.0, Vector2::new(0.0, across_v));
        if ok {
            assert!(
                got.is_ok(),
                "{end:?} {domain:?} {across_v}: {:?}",
                got.err()
            );
        } else {
            match got {
                Err(ConstructError::Geometry(GeometryError::SideOutOfDomain { .. })) => {}
                other => panic!("{end:?} {domain:?} {across_v}: {other:?}"),
            }
        }
    }
}

#[test]
fn the_side_in_u_follows_across_and_the_end_and_a_zero_takes_the_plain_side() {
    let cases = [
        (LoftEnd::First, 0.5, Some((0.0, Side::Before))),
        (LoftEnd::First, -0.5, Some((TAU, Side::After))),
        (LoftEnd::Last, 0.5, Some((TAU, Side::After))),
        (LoftEnd::Last, -0.5, Some((0.0, Side::Before))),
        (LoftEnd::First, 0.0, None),
        (LoftEnd::First, -0.0, None),
        (LoftEnd::Last, 0.0, None),
        (LoftEnd::Last, -0.0, None),
    ];
    for (end, a, fails) in cases {
        let got = on_sphere(end, inside_domain(end), 0.0, Vector2::new(a, LAMBDA));
        match (fails, got) {
            (None, Ok(_)) => {}
            (
                Some((at, side)),
                Err(ConstructError::Geometry(GeometryError::SideOutOfDomain {
                    parameter,
                    side: s,
                })),
            ) => {
                assert_eq!(parameter, at, "{end:?} a {a}");
                assert_eq!(s, side, "{end:?} a {a}");
            }
            (want, got) => panic!("{end:?} a {a}: wanted {want:?}, got {got:?}"),
        }
    }
}

#[test]
fn a_zero_component_of_either_sign_gives_the_same_vectors() {
    for end in ENDS {
        let domain = inside_domain(end);
        let a = on_sphere(end, domain, 0.0, Vector2::new(0.0, LAMBDA)).unwrap();
        let b = on_sphere(end, domain, 0.0, Vector2::new(-0.0, LAMBDA)).unwrap();
        assert!(same_vectors(&a.first[0], &b.first[0]), "{end:?}: T1");
        assert!(
            same_vectors(&a.second.unwrap()[0], &b.second.unwrap()[0]),
            "{end:?}: T2"
        );
    }
}

#[test]
fn the_case_mirrored_in_z_gives_the_mirrored_vectors() {
    for end in ENDS {
        for phi0 in [0.3, -0.7, 1.2] {
            let up = on_sphere_at(end, phi0, LAMBDA);
            let down = on_sphere_at(end, -phi0, -LAMBDA);
            for (x, y) in up.first[0].iter().zip(&down.first[0]) {
                assert!(
                    diff_length(mirror(*x), *y) <= 4e-12 * R,
                    "{end:?} at {phi0}: T1 {x:?} vs {y:?}"
                );
            }
            for (x, y) in up.second.as_ref().unwrap()[0]
                .iter()
                .zip(&down.second.as_ref().unwrap()[0])
            {
                assert!(
                    diff_length(mirror(*x), *y) <= 4e-12 * R,
                    "{end:?} at {phi0}: T2 {x:?} vs {y:?}"
                );
            }
        }
    }
}

/// The helper beside the sphere at latitude `phi0`, the loft going along
/// `across_v` in `v`, so the neighbour lies on the other side of the section.
fn on_sphere_at(end: LoftEnd, phi0: f64, across_v: f64) -> EndDerivatives {
    let below = (end == LoftEnd::First) == (across_v > 0.0);
    let domain = if below {
        (phi0 - 1.0, phi0)
    } else {
        (phi0, phi0 + 1.0)
    };
    on_sphere(end, domain, phi0, Vector2::new(0.0, across_v)).unwrap()
}

// ---- end to end: the fewest sections ----

fn both_ends() -> (Vec<Vec<NurbsCurve>>, rcad_construct::LoftEnds) {
    let eq = equator();
    let dom = eq.domain();
    let path_at =
        |phi: f64| Line2::new(Point2::new(dom.start(), phi), Vector2::new(1.0, 0.0), dom).unwrap();
    let (s0, s1) = (at_latitude(&eq, 0.0), at_latitude(&eq, 1.0));
    let below = Sphere::new(eq.clone(), p(0.0, 0.0, 0.0), R, range(-1.0, 0.0));
    let above = Sphere::new(eq.clone(), p(0.0, 0.0, 0.0), R, range(1.0, 2.0));
    let across = Vector2::new(0.0, LAMBDA);
    let (p0, p1) = (path_at(0.0), path_at(1.0));
    let first = end_derivatives_from_surface(
        LoftEnd::First,
        std::slice::from_ref(&s0),
        &below,
        &[&p0 as &dyn Curve2],
        across,
        with_curvature(true),
        tolerance(),
    )
    .unwrap();
    let last = end_derivatives_from_surface(
        LoftEnd::Last,
        std::slice::from_ref(&s1),
        &above,
        &[&p1 as &dyn Curve2],
        across,
        with_curvature(true),
        tolerance(),
    )
    .unwrap();
    (vec![vec![s0], vec![s1]], loft_ends(Some(first), Some(last)))
}

#[test]
fn two_sections_with_the_helpers_tangent_and_curvature_at_both_ends_make_a_loft() {
    let (sections, ends) = both_ends();
    let l = ends_loft(&sections, &ends, LoftOptions::default(), tolerance()).unwrap();
    assert_eq!(l.pieces().len(), 1);
    assert_eq!(l.pieces()[0].surfaces.len(), 1);
    let surface = &l.pieces()[0].surfaces[0];
    let dom = surface.u_domain();
    let eq = equator();
    for (v, phi) in [
        (surface.v_domain().start(), 0.0),
        (surface.v_domain().end(), 1.0),
    ] {
        let want = at_latitude(&eq, phi);
        for u in spaced(dom.start(), dom.end(), 8) {
            let got = surface.evaluate(u, v).unwrap();
            let there = want.point_at(u).unwrap();
            assert!((got - there).length() <= 1e-12 * 4.0, "u {u}, v {v}");
        }
    }
}

#[test]
fn one_section_is_too_few_sections_even_with_the_helpers_vectors() {
    let (sections, ends) = both_ends();
    match ends_loft(&sections[..1], &ends, LoftOptions::default(), tolerance()) {
        Err(ConstructError::TooFewSections { count: 1 }) => {}
        other => panic!("{:?}", other.err()),
    }
}

// ---- a partial that is not finite ----

/// The plane `z = 0`, except that one partial, `S_v` or `S_vv`, has a `z`
/// component that is not finite while its `x` and `y` are.
struct BadZ {
    plane: Plane,
    j: usize,
    z: f64,
}

impl BadZ {
    fn spoil(&self, d: SurfaceDerivatives) -> Result<SurfaceDerivatives, GeometryError> {
        let order = if d.get(2, 0).is_some() { 2 } else { 1 };
        SurfaceDerivatives::from_fn(d.point(), order, |i, j| {
            let v = d.get(i, j).unwrap_or(Vector3::new(0.0, 0.0, 0.0));
            if (i, j) == (0, self.j) {
                Vector3::new(v.x, v.y, self.z)
            } else {
                v
            }
        })
    }
}

impl Surface for BadZ {
    fn u_domain(&self) -> ParameterRange {
        self.plane.u_domain()
    }
    fn v_domain(&self) -> ParameterRange {
        self.plane.v_domain()
    }
    fn evaluate(&self, u: f64, v: f64) -> Result<Point3, GeometryError> {
        self.plane.evaluate(u, v)
    }
    fn derivatives(
        &self,
        u: f64,
        v: f64,
        order: usize,
    ) -> Result<SurfaceDerivatives, GeometryError> {
        self.spoil(self.plane.derivatives(u, v, order)?)
    }
    fn normal(&self, u: f64, v: f64) -> Result<Vector3, GeometryError> {
        self.plane.normal(u, v)
    }
    fn derivatives_from(
        &self,
        u: f64,
        v: f64,
        order: usize,
        u_side: Side,
        v_side: Side,
    ) -> Result<SurfaceDerivatives, GeometryError> {
        self.spoil(self.plane.derivatives_from(u, v, order, u_side, v_side)?)
    }
    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        self.plane.bounding_box()
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn moved(
        &self,
        _: &geometry::RigidTransform,
    ) -> Result<std::sync::Arc<dyn Surface + Send + Sync>, GeometryError> {
        unimplemented!("not moved in this test")
    }
}

#[test]
fn a_first_derivative_with_only_its_z_not_finite_is_overflow() {
    let path = path();
    for end in ENDS {
        for z in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
            for curvature in [false, true] {
                let neighbour = BadZ {
                    plane: plane(),
                    j: 1,
                    z,
                };
                let got = end_derivatives_from_surface(
                    end,
                    &[raised_line(0.0, 0.0)],
                    &neighbour,
                    &[&path],
                    up(),
                    with_curvature(curvature),
                    tolerance(),
                );
                assert!(
                    matches!(got, Err(ConstructError::Geometry(GeometryError::Overflow))),
                    "{end:?} z = {z} curvature {curvature}: {got:?}"
                );
            }
        }
    }
}

#[test]
fn a_second_derivative_with_only_its_z_not_finite_is_overflow() {
    let path = path();
    for end in ENDS {
        for z in [f64::INFINITY, f64::NAN] {
            let neighbour = BadZ {
                plane: plane(),
                j: 2,
                z,
            };
            let section = [raised_line(0.0, 0.0)];
            let got = end_derivatives_from_surface(
                end,
                &section,
                &neighbour,
                &[&path],
                up(),
                with_curvature(true),
                tolerance(),
            );
            assert!(
                matches!(got, Err(ConstructError::Geometry(GeometryError::Overflow))),
                "{end:?} z = {z}: {got:?}"
            );
            let got = end_derivatives_from_surface(
                end,
                &section,
                &neighbour,
                &[&path],
                up(),
                with_curvature(false),
                tolerance(),
            );
            assert!(got.is_ok(), "{end:?} z = {z}: {got:?}");
        }
    }
}
