//! S9 at its boundaries: a plate so thin that its volume is just above, then
//! just below, its error; thin plates far from the origin; and p-curves that
//! are off their edges by less than the tolerance. Through the public API
//! only. Written before the code.

use crate::collapsed_bodies::tol;
use crate::right_way_out::{
    Probe, between, lens, looks, patch, placements, shells, signed_volume, undecided,
};
use geometry::{Frame, Point2, Point3, RigidTransform, Vector2, Vector3};
use numeric::Tolerance;
use rcad_topology::{Body, GeometricError, IdSource, Measure, MeasureOptions};
use records::Curve2Record;
use test_bodies::{block, cylinder, half_cylinder};

/// A thickness of 2^-40, about 1e-12 mm.
const THIN: f64 = 1.0 / 1_099_511_627_776.0;

/// Half of `THIN`, so that a plate's two sides do not coincide.
fn fine() -> Tolerance {
    Tolerance::new(THIN / 2.0, 1e-11).unwrap()
}

/// A plate 8 by 8, `THIN` thick, standing on `z = height`.
fn plate(height: f64) -> Body {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, height),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        fine(),
    );
    block([8.0, 8.0, THIN], &frame.unwrap(), fine())
        .unwrap()
        .body
}

/// The plate, turned inside out if asked, and the sign of its volume.
fn turned(height: f64, inverted: bool) -> (Body, f64) {
    let mut body = plate(height);
    if inverted {
        body.invert().unwrap();
        return (body, -1.0);
    }
    (body, 1.0)
}

/// The heights, one step apart, between which the plate stops being decided:
/// the error grows with the distance from the origin and the volume does not.
/// Each way round has its own, as the roundings differ.
fn flip(inverted: bool) -> (f64, f64) {
    let decided = |height: f64| signed_volume(&turned(height, inverted).0).is_ok();
    let (mut near, mut far) = (1024.0, 2047.0);
    assert!(decided(near) && !decided(far));
    while near.next_up() < far {
        let middle = f64::midpoint(near, far);
        if decided(middle) {
            near = middle;
        } else {
            far = middle;
        }
    }
    (near, far)
}

#[test]
fn a_plate_is_decided_until_its_volume_is_no_more_than_its_error() {
    let volume = 64.0 * THIN;
    for inverted in [false, true] {
        let (near, far) = flip(inverted);
        let (above, sign) = turned(near, inverted);
        let over = signed_volume(&above).unwrap();
        assert!(sign * over.value() > over.error());
        match above.validate_geometry(fine()) {
            Ok(()) => assert!(!inverted),
            Err(GeometricError::ShellInsideOut { volume, .. }) => {
                assert!(inverted);
                assert_eq!(volume, over);
            }
            other => panic!("{other:?}"),
        }

        let (below, _) = turned(far, inverted);
        let under = undecided(&below, fine());
        assert!(sign * under.value() <= under.error());
        for measured in [over, under] {
            assert!((sign * measured.value() / volume - 1.0).abs() < 1e-3);
            assert!((measured.error() / volume - 1.0).abs() < 1e-3);
        }
    }
}

/// The volume between two domes of a spline, the upper one 1000 high and `thick`
/// over the lower, and how often it looked at the upper.
fn measured_between_domes(thick: f64) -> (Measure, usize) {
    let over = Probe::new(patch(9, 1000.0), 0.0..0.0);
    let body = between(patch(9, 1000.0 - thick), over.clone());
    (signed_volume(&body).unwrap(), over.calls())
}

// A third count of points is taken where the error of the second is over an
// eighth of the volume, though that of either face alone is not.
#[test]
fn points_are_added_until_the_volume_is_8_times_its_error() {
    let two_counts = looks(&[4, 8]);
    let (mut thin, mut thick) = (0.0, 2000.0);
    assert_eq!(measured_between_domes(thick).1, two_counts);
    while thick - thin > 1e-9 {
        let middle = f64::midpoint(thin, thick);
        if measured_between_domes(middle).1 == two_counts {
            thick = middle;
        } else {
            thin = middle;
        }
    }
    let ratio = |thick: f64| {
        let volume = measured_between_domes(thick).0;
        volume.value() / volume.error()
    };
    assert!((8.0..8.001).contains(&ratio(thick)), "{}", ratio(thick));
    assert!(ratio(thin) > 12.0, "{}", ratio(thin));
}

// The thinnest plate that the kernel can work on is a tolerance thick, and the
// farthest is `Tolerance::max_extent` away.
#[test]
fn a_plate_as_thin_as_the_tolerance_is_decided_all_over_the_model() {
    for frame in placements() {
        for size in [1.0, 1000.0, 100_000.0] {
            let thick = tol().linear() * (1.0 + 1e-3);
            let made = block([size, size, thick], &frame, tol()).unwrap();
            assert_right(made.body, made.facts.volume);
        }
    }
}

// Up to 5e10 times as long as thick. The rounding of the length alone, across
// the length and along it again, is many times such a body's volume.
#[test]
fn a_long_thin_solid_is_decided_all_over_the_model() {
    let thick = tol().linear() * 2.0;
    for (frame, longest) in placements().iter().zip([1e6, 1e6, 9e5, 2e5]) {
        for long in [1e3, 1e5, longest] {
            for [wide, thick] in [[thick; 2], [1e-3; 2], [1.0, thick], [long, thick]] {
                for made in [
                    block([long, wide, thick], frame, tol()),
                    block([thick, wide, long], frame, tol()),
                    cylinder(thick, long, frame, tol()),
                    half_cylinder(thick, long, frame, tol()),
                ] {
                    let made = made.unwrap();
                    assert_right(made.body, made.facts.volume);
                }
            }
        }
    }
}

// Each spline face alone is 640 mm³ from the plane, so 4 points a piece are not
// enough to see the volume between them.
#[test]
fn a_thin_solid_between_two_splines_is_decided() {
    for thick in [1.0, 1e-3, 2e-5] {
        for frame in placements() {
            let (mut body, volume) = lens(1000.0, thick);
            body.transform(&RigidTransform::new(frame), tol()).unwrap();
            assert_right(body, volume);
        }
    }
}

/// That the solid passes, and that turned inside out it is found to be so.
fn assert_right(mut body: Body, volume: f64) {
    let measured = signed_volume(&body).unwrap();
    let off = (measured.value() - volume).abs();
    assert!(off <= measured.error(), "off by {off}, {measured:?}");
    assert_eq!(body.validate_geometry(tol()), Ok(()));
    body.invert().unwrap();
    assert!(matches!(
        body.validate_geometry(tol()),
        Err(GeometricError::ShellInsideOut { .. })
    ));
}

/// A plate 10 by 10 whose foot has a corner at `(far, 0, 0)`, `thick` high. Its
/// ends at the least and the greatest x are drawn taller than that by twice
/// `stretch`, half of it at the top and half at the bottom.
fn slack_plate(far: f64, thick: f64, stretch: [f64; 2]) -> Body {
    let frame = Frame::new(
        Point3::new(far, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tol(),
    );
    let made = block([10.0, 10.0, thick], &frame.unwrap(), tol()).unwrap();
    let body = made.body;
    let mut record = body.record().unwrap();
    let mut drawn = 0;
    for (halfedge, saved) in body.halfedges().iter().zip(&mut record.halfedges) {
        let (handle, halfedge) = halfedge;
        assert_eq!(body.halfedges().id(handle).unwrap(), saved.id);
        let bound = body.loops().get(halfedge.parent_loop().unwrap()).unwrap();
        let surface = body.faces().get(bound.face()).unwrap().surface();
        if surface.normal(0.0, 0.0).unwrap().x == 0.0 {
            continue;
        }
        let end = usize::from(surface.evaluate(0.0, 0.0).unwrap().x > far);
        let by = (thick + 2.0 * stretch[end]) / thick;
        // `u` is along y and `v` along z, from the middle of the face.
        let Some(Curve2Record::Line2 {
            origin, velocity, ..
        }) = &mut saved.pcurve
        else {
            panic!("a side of a block is straight");
        };
        *origin = Point2::new(origin.u, origin.v * by);
        *velocity = Vector2::new(velocity.u, velocity.v * by);
        drawn += 1;
    }
    assert_eq!(drawn, 8);
    Body::from_record(&record, IdSource::new(), tol()).unwrap()
}

/// Just under the default tolerance, 1e-5.
const SLACK: f64 = 9e-6;

// The ends of the plate differ in area by `40 SLACK`. About the origin of the
// model that counts `far` times over, so the volume comes out negative, with an
// error that does not show it.
#[test]
fn a_plate_with_slack_p_curves_is_negative_about_the_origin_of_the_model() {
    let body = slack_plate(1000.0, 1e-3, [SLACK, -SLACK]);
    let shell = shells(&body)[0];
    let about_the_origin = body.shell_volume(shell, &MeasureOptions::default());
    let about_the_origin = about_the_origin.unwrap();
    assert!(about_the_origin.value() < -about_the_origin.error());
}

// The thinner plate is just over `2 SLACK`, so that an end that is too short
// still has a height.
#[test]
fn slack_p_curves_do_not_turn_a_plate_inside_out() {
    for far in [0.0, 1000.0, 500_000.0] {
        for thick in [1e-3, 1.9e-5] {
            for stretch in [[1.0, 1.0], [1.0, -1.0], [-1.0, 1.0], [-1.0, -1.0]] {
                let mut body = slack_plate(far, thick, stretch.map(|s| s * SLACK));
                let volume = signed_volume(&body).unwrap().value();
                assert!(volume > 0.0, "{far} {thick} {stretch:?}");
                assert_eq!(body.validate_geometry(tol()), Ok(()));
                body.invert().unwrap();
                let volume = signed_volume(&body).unwrap().value();
                assert!(volume < 0.0, "{far} {thick} {stretch:?}");
                assert!(matches!(
                    body.validate_geometry(tol()),
                    Err(GeometricError::ShellInsideOut { .. })
                ));
            }
        }
    }
}
