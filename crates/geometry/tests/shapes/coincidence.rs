//! Task 18: `Point3::coincides_with` and `Line::between` decide coincidence
//! exactly, through `numeric::coincident`, and always agree.

use numeric::Tolerance;
use rcad_geometry::{Curve, GeometryError, Line, Point3};

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);

fn tol(linear: f64) -> Tolerance {
    Tolerance::new(linear, Tolerance::default().angular()).unwrap()
}

/// Whether `Line::between` refuses the pair as coincident.
fn refused(p: Point3, q: Point3, t: Tolerance) -> bool {
    match Line::between(p, q, t) {
        Ok(_) => false,
        Err(GeometryError::ExtentBelowTolerance { .. }) => true,
        Err(other) => panic!("unexpected {other:?}"),
    }
}

/// 6e-6 and 8e-6 are stored a little under their decimal values, so exactly
/// they are less than 1e-5 from the origin, though f64 computes 1e-5.
#[test]
fn the_rounded_three_four_five_case_coincides() {
    let corner = Point3::new(6e-6, 8e-6, 0.0);
    let t = Tolerance::default();
    assert!(ORIGIN.coincides_with(corner, t));
    assert!(corner.coincides_with(ORIGIN, t));
    assert!(refused(ORIGIN, corner, t));
}

/// Strict at the tolerance: a 3-4-5 triangle with tolerance 5 is apart; one
/// ulp inside is within, although f64 rounds the length back up to 5.
#[test]
fn strict_at_the_tolerance() {
    let five = tol(5.0);
    let at = Point3::new(3.0, 4.0, 0.0);
    let inside = Point3::new(3.0, 4.0f64.next_down(), 0.0);
    let outside = Point3::new(3.0, 4.0f64.next_up(), 0.0);
    assert!(!ORIGIN.coincides_with(at, five));
    assert!(ORIGIN.coincides_with(inside, five));
    assert!(!ORIGIN.coincides_with(outside, five));
    assert!(!refused(ORIGIN, at, five));
    assert!(refused(ORIGIN, inside, five));
    assert!(!refused(ORIGIN, outside, five));
}

/// Exactly apart, but f64 computes a length below the tolerance. The line
/// must still be made: `between` may not re-check the rounded length.
#[test]
fn a_line_is_made_when_exactly_apart_but_rounded_short() {
    let t = tol(0.1);
    let a = Point3::new(
        0.009992713681503052,
        -0.1565545434014448,
        -0.03218430096538403,
    );
    let b = Point3::new(
        -0.07322303050084074,
        -0.19895541420182852,
        0.003555118105830389,
    );
    assert!(!a.coincides_with(b, t));
    let line = Line::between(a, b, t).expect("exactly apart");
    assert_eq!(line.domain().start(), 0.0);
    assert!(line.domain().end() > 0.0);
    assert!(Line::between(b, a, t).is_ok());
}

/// Exactly within, but f64 computes a length at or above the tolerance.
#[test]
fn a_line_is_refused_when_exactly_within_but_rounded_long() {
    let t = tol(0.001);
    let a = Point3::new(
        -0.0005831411388805408,
        0.0005971454617832159,
        0.00025615590867739927,
    );
    let b = Point3::new(
        -0.00018440025441639695,
        0.00032899740014569943,
        -0.0006208288825800062,
    );
    assert!(a.coincides_with(b, t));
    assert!(refused(a, b, t));
    assert!(refused(b, a, t));
}

/// Non-finite points never coincide with anything, themselves included.
#[test]
fn non_finite_points_do_not_coincide() {
    let t = Tolerance::default();
    let nan = Point3::new(f64::NAN, 0.0, 0.0);
    let inf = Point3::new(f64::INFINITY, 0.0, 0.0);
    assert!(!nan.coincides_with(nan, t));
    assert!(!inf.coincides_with(inf, t));
    assert!(!ORIGIN.coincides_with(nan, t));
}

/// Over many pairs near the tolerance, in every direction and at several
/// scales, `between` refuses exactly the pairs `coincides_with` accepts.
#[test]
fn between_and_coincides_with_agree() {
    let mut state = 0x2545_f491_4f6c_dd1du64;
    let mut unit = move || {
        state ^= state >> 12;
        state ^= state << 25;
        state ^= state >> 27;
        let bits = state.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 11;
        bits as f64 / (1u64 << 53) as f64 * 2.0 - 1.0
    };
    let (mut within, mut apart) = (0, 0);
    for linear in [1e-170, 1e-5, 1e-3, 1.0, 5.0, 1e40] {
        let t = tol(linear);
        for _ in 0..2000 {
            let p = Point3::new(unit() * linear, unit() * linear, unit() * linear);
            let d = [unit(), unit(), unit()];
            let n = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            let r = linear * (1.0 + unit() * 1e-12);
            let q = Point3::new(p.x + r * d[0] / n, p.y + r * d[1] / n, p.z + r * d[2] / n);
            let coincide = p.coincides_with(q, t);
            assert_eq!(coincide, q.coincides_with(p, t), "{p:?} {q:?}");
            assert_eq!(refused(p, q, t), coincide, "{p:?} {q:?} {linear}");
            if coincide {
                within += 1;
            } else {
                apart += 1;
            }
        }
    }
    // Both sides are exercised.
    assert!(within > 1000 && apart > 1000, "{within} {apart}");
}
