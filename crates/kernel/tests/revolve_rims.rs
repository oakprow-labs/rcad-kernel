//! A spline side next to a `Cylinder` (P4-26a). The edge between them is an exact
//! `Circle` whose parameter is the angle, and the p-curve on the spline side is fitted
//! to the inverse angle map. Volumes by Pappus's theorem.

use crate::extrude::{at, counts, line, placed, profile};
use crate::extrude_holes::genus;
use crate::revolve::{Axis, upright};
use crate::revolve_boundaries::revolve;
use crate::revolve_on_axis::check_valid_with;
use crate::revolve_poles::{assert_flux, bezier};
use construct::ProfileCurve;
use geometry::{Circle, Curve, Cylinder, RigidTransform, Surface};
use numeric::Tolerance;
use nurbs::{AngleMap, NurbsCurve2, NurbsSurface};
use rcad_kernel::LayeredBody;
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use test_bodies::placements::Placements;
use topology::Body;

/// Part turns and a full one, of 1 to 4 arcs.
const ANGLES: [f64; 8] = [0.3, FRAC_PI_2, 1.6, PI, 4.0, 5.5, TAU - 0.01, TAU];

/// A flat base, a wall of radius 3 and height 2, and a parabola to the axis.
fn domed_cylinder() -> Vec<ProfileCurve> {
    domed(1.0)
}

/// The domed cylinder, `size` times as large.
fn domed(size: f64) -> Vec<ProfileCurve> {
    let [r, low, high] = [3.0 * size, 2.0 * size, 4.0 * size];
    vec![
        line(at(0.0, 0.0), at(r, 0.0)),
        line(at(r, 0.0), at(r, low)),
        bezier(&[[r, low], [r, high], [0.0, high]]),
        line(at(0.0, high), at(0.0, 0.0)),
    ]
}

/// The integral of `x^2 / 2` over `y`: 9 for the cylinder, and for the dome
/// `x = 3 (1 - t^2)`, `y = 2 + 4t - 2t^2`.
const DOMED_MOMENT: f64 = 9.0 + 6.6;

/// A spline with a wall at each of its ends, clear of the axis.
fn barrel() -> Vec<ProfileCurve> {
    vec![
        line(at(1.0, 0.0), at(3.0, 0.0)),
        line(at(3.0, 0.0), at(3.0, 1.0)),
        bezier(&[[3.0, 1.0], [4.0, 2.0], [3.0, 3.0]]),
        line(at(3.0, 3.0), at(3.0, 4.0)),
        line(at(3.0, 4.0), at(1.0, 4.0)),
        line(at(1.0, 4.0), at(1.0, 0.0)),
    ]
}

/// The rectangle of area 8 with its centre at 2, and the bulge of area 2/3 whose
/// centre is at 3.2.
const BARREL_MOMENT: f64 = 16.0 + 2.0 / 3.0 * 3.2;

/// One circle of the body that lies on a spline side, with that side's p-curve.
pub struct Rim<'a> {
    circle: &'a Circle,
    pcurve: &'a NurbsCurve2,
    surface: &'a NurbsSurface,
    pub tolerance: Option<f64>,
}

pub fn rims(body: &Body) -> Vec<Rim<'_>> {
    let halfedges = body.halfedges().iter();
    let rim = halfedges.filter_map(|(_, halfedge)| {
        let bound = body.loops().get(halfedge.parent_loop()?).unwrap();
        let face = body.faces().get(bound.face()).unwrap();
        let surface = face.surface().as_any().downcast_ref::<NurbsSurface>()?;
        let edge = body.edges().get(halfedge.edge()).unwrap();
        let circle = edge.curve().as_any().downcast_ref::<Circle>()?;
        let pcurve = halfedge.pcurve()?.as_any().downcast_ref::<NurbsCurve2>();
        Some(Rim {
            circle,
            pcurve: pcurve.expect("the p-curve of a circle on a spline side is fitted"),
            surface,
            tolerance: edge.tolerance(),
        })
    });
    rim.collect()
}

/// The largest distance between the circle and the surface along the p-curve, at
/// equal angles, far more densely than the fit.
fn distance(rim: &Rim<'_>) -> f64 {
    let domain = rim.circle.domain();
    let at = |k: u32| {
        let t = (domain.start() + domain.length() * f64::from(k) / 20_000.0).min(domain.end());
        let p = rim.pcurve.point_at(t).unwrap();
        let found = rim.surface.evaluate(p.u, p.v).unwrap();
        (found - rim.circle.evaluate(t).unwrap()).length()
    };
    (0..=20_000).map(at).fold(0.0, f64::max)
}

/// Each rim is the circle of `angle`, has a knot of the degree's multiplicity at each
/// join of the angle map, and is far inside the linear tolerance.
pub fn assert_rims(body: &Body, angle: f64, count: usize, scale: f64, what: &str) {
    let rims = rims(body);
    assert_eq!(rims.len(), count, "{what}");
    for rim in rims {
        assert_eq!(rim.circle.domain().start(), 0.0, "{what}");
        assert_eq!(rim.circle.domain().end(), angle, "{what}");
        assert_eq!(rim.tolerance, None, "{what}");
        let joins = AngleMap::from_circle(rim.circle);
        let joins = joins.joins();
        for &join in &joins[1..joins.len() - 1] {
            let knots = rim.pcurve.knots().as_slice();
            let found = knots.iter().filter(|&&knot| knot == join).count();
            assert_eq!(found, rim.pcurve.degree(), "{what}: at {join}");
        }
        // The fit aims at a hundredth; the rest is rounding.
        let off = distance(&rim);
        let limit = Tolerance::default().linear() / 50.0 + 1e-13 * scale;
        assert!(off <= limit, "{what}: {off}");
    }
}

pub fn cylinder_radii(body: &Body) -> Vec<f64> {
    let surfaces = body.faces().iter();
    let surfaces = surfaces.map(|(_, face)| face.surface().as_any().downcast_ref::<Cylinder>());
    surfaces.flatten().map(Cylinder::radius).collect()
}

fn built(axis: &Axis, curves: Vec<ProfileCurve>, angle: f64) -> LayeredBody {
    axis.solid(&profile(curves), angle)
}

#[test]
fn a_cylinder_with_a_domed_spline_end_passes_the_geometric_check() {
    for angle in ANGLES {
        let what = format!("{angle}");
        let built = built(&upright(), domed_cylinder(), angle);
        let body = built.body();
        let expected = if angle == TAU {
            [3, 4, 3, 3, 1]
        } else {
            [6, 9, 5, 5, 1]
        };
        assert_eq!(counts(body), expected, "{what}");
        check_valid_with(&built, 4, 1);
        assert_eq!(cylinder_radii(body), [3.0], "{what}");
        assert_rims(body, angle, 1, 3.0, &what);
        assert_flux(body, angle * DOMED_MOMENT, &what);
    }
}

#[test]
fn a_spline_between_two_cylinders_is_fitted_at_both_its_ends() {
    for angle in ANGLES {
        let what = format!("{angle}");
        let built = built(&upright(), barrel(), angle);
        let body = built.body();
        assert_eq!(genus(body), usize::from(angle == TAU), "{what}");
        assert_eq!(cylinder_radii(body).len(), 3, "{what}");
        assert_rims(body, angle, 2, 4.0, &what);
        assert_flux(body, angle * BARREL_MOMENT, &what);
    }
}

#[test]
fn a_spline_beside_a_cylinder_is_built_moved_and_turned_either_way() {
    let mut places = Placements::new(26, 20.0, Tolerance::default()).unwrap();
    let to = RigidTransform::new(places.general());
    let moved = domed_cylinder()
        .iter()
        .map(|curve| placed(curve, &to))
        .collect();
    let cases = [
        (upright().reversed(), domed_cylinder()),
        (upright().moved(&to), moved),
    ];
    for (i, (axis, curves)) in cases.into_iter().enumerate() {
        let what = format!("{i}");
        let built = built(&axis, curves, 4.0);
        assert_rims(built.body(), 4.0, 1, 20.0, &what);
    }
}

/// Sizes from small to large against the linear tolerance.
#[test]
fn rims_of_small_and_large_radius_are_fitted() {
    for size in [1e-3, 1.0, 100.0] {
        for angle in [1.6, TAU] {
            let built = built(&upright(), domed(size), angle);
            assert_rims(
                built.body(),
                angle,
                1,
                3.0 * size,
                &format!("{size:e} {angle}"),
            );
        }
    }
}

/// On a radius of 1.5e5, 1.5e10 times the tolerance, the aim takes minutes to reach.
/// It is given up, and the edge stores the bound of a looser fit.
#[test]
fn a_rim_on_a_very_large_radius_gives_up_its_aim_and_holds_its_bound() {
    let tolerance = Tolerance::default();
    let built = built(&upright(), domed(5e4), TAU);
    built.body().validate_geometry(tolerance).unwrap();
    let found = rims(built.body());
    let [rim] = &found[..] else {
        panic!("{} rims", found.len())
    };
    let Some(stored) = rim.tolerance else {
        panic!("no tolerance is stored")
    };
    let off = distance(rim);
    assert!(off <= stored, "{off} {stored}");
    assert!(stored > tolerance.linear(), "{stored}");
    assert!(stored <= tolerance.max_entity_linear(), "{stored}");
}

/// The wall starts `gap` outside the end of the spline, which is strictly under the
/// linear tolerance. No fit can come nearer than that.
fn gapped(gap: f64) -> Vec<ProfileCurve> {
    vec![
        bezier(&[[0.0, -2.0], [3.0, -2.0], [3.0, 0.0]]),
        line(at(3.0 + gap, 0.0), at(3.0 + gap, 2.0)),
        line(at(3.0 + gap, 2.0), at(0.0, 2.0)),
        line(at(0.0, 2.0), at(0.0, -2.0)),
    ]
}

/// A bound under the linear tolerance is not stored, and one at it or over it is, so
/// that the strict geometric check passes. Over a gap of a quarter of the tolerance
/// the fit may aim above it, so either can happen, and which one can differ between
/// platforms.
#[test]
fn a_rim_beside_a_gap_holds_its_bound_when_that_is_not_inside_the_tolerance() {
    let limit = Tolerance::default().linear();
    let most = Tolerance::default().max_entity_linear();
    for gap in [0.0, limit / 5.0, 0.6 * limit, 0.999 * limit] {
        for angle in [2.0, TAU] {
            let what = format!("{gap:e} {angle}");
            let made = profile(gapped(gap));
            let built = revolve(&made, angle, Tolerance::default()).unwrap();
            built
                .body()
                .validate_geometry(Tolerance::default())
                .unwrap();
            let found = rims(built.body());
            let [rim] = &found[..] else {
                panic!("{what}: {} rims", found.len())
            };
            let off = distance(rim);
            assert!(off >= gap - 1e-12, "{what}: {off}");
            match rim.tolerance {
                None => assert!(off < limit, "{what}: {off}"),
                Some(stored) => {
                    assert!(stored > limit && stored >= off, "{what}: {stored} {off}");
                    assert!(stored <= most, "{what}: {stored}");
                }
            }
            // The fit aims under the tolerance, and its bound is within its aim.
            if gap <= limit / 5.0 {
                assert_eq!(rim.tolerance, None, "{what}");
            }
        }
    }
}
