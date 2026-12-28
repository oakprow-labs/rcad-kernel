//! Task 14b: the near-coincident corpus.
//!
//! As in numeric's `tests/degenerate.rs`, each case keeps the `exact` answer,
//! worked out here in integer arithmetic, and the `kernel` answer, which is
//! what the tests assert.
//!
//! Two points are coincident when the distance between them is below the
//! linear tolerance. In phase 1 the kernel computed that distance in `f64`,
//! rounding the sum of squares and its square root, so right at the tolerance
//! it could answer either way. Since task 18 it decides coincidence exactly
//! (`numeric::coincident`), so here the two answers are always the same.
//!
//! Far from the origin the picture changes: the distance is computed right,
//! but an offset near the tolerance cannot be stored exactly, so what was
//! meant is lost before any comparison. No predicate fixes that; it is the
//! dynamic-range limit `Tolerance` documents.

use geometry::{GeometryError, Line, Point3, Surface};
use numeric::Tolerance;
use rcad_topology::{Body, IdSource};

fn tolerance() -> Tolerance {
    Tolerance::default()
}

/// `x` as `m * 2^e` exactly, with `m` odd, or `None` for zero.
fn parts(x: f64) -> Option<(i128, i32)> {
    assert!(x.is_finite());
    if x == 0.0 {
        return None;
    }
    let bits = x.to_bits();
    let biased = ((bits >> 52) & 0x7ff) as i32;
    let fraction = (bits & ((1 << 52) - 1)) as i128;
    let (mantissa, exponent) = match biased {
        0 => (fraction, -1074),
        _ => (fraction | 1 << 52, biased - 1075),
    };
    let zeros = mantissa.trailing_zeros();
    let sign = if x < 0.0 { -1 } else { 1 };
    Some((sign * (mantissa >> zeros), exponent + zeros as i32))
}

/// Whether `p` and `q` are less than the tolerance apart, decided exactly.
///
/// Every coordinate and the tolerance are written as integers times the one
/// power of two that makes all of them integers, which is exact. The gaps are
/// then exact, and only gaps shorter than the tolerance are squared, so
/// nothing overflows across the model's range. Fails rather than round.
fn exactly_coincident(p: Point3, q: Point3) -> bool {
    exactly_within(p, q, tolerance().linear())
}

/// [`exactly_coincident`] for any tolerance `tol`.
fn exactly_within(p: Point3, q: Point3, tol: f64) -> bool {
    let values = [p.x, p.y, p.z, q.x, q.y, q.z, tol];
    let lowest = values
        .iter()
        .filter_map(|&x| parts(x).map(|(_, e)| e))
        .min()
        .unwrap();
    let scaled = |x: f64| match parts(x) {
        None => 0,
        Some((m, e)) => {
            let shift = (e - lowest) as u32;
            let width = 128 - m.unsigned_abs().leading_zeros();
            assert!(
                width + shift <= 126,
                "{x} is too far from the tolerance's scale"
            );
            m << shift
        }
    };
    let tol = scaled(tol);
    assert!(tol < 1 << 62, "squares of gaps could overflow");
    let mut sum = 0;
    for (a, b) in [(p.x, q.x), (p.y, q.y), (p.z, q.z)] {
        let gap: i128 = scaled(a) - scaled(b);
        if gap.abs() >= tol {
            return false;
        }
        sum += gap * gap;
    }
    sum < tol * tol
}

/// The exact test is strict, as the kernel is: a 3-4-5 triangle with a
/// tolerance of 5, where every value is exact. Exactly at the tolerance is
/// apart. One unit in the last place inside, it is within, although `f64`
/// rounds the square root of 25 - 2^-48 up to 5.
#[test]
fn the_exact_test_is_strict_at_the_tolerance() {
    let five = Tolerance::new(5.0, tolerance().angular()).unwrap();
    let below_four = f64::from_bits(4.0f64.to_bits() - 1);
    for (q, exact, kernel) in [
        (Point3::new(3.0, 4.0, 0.0), false, false),
        (Point3::new(3.0, below_four, 0.0), true, true),
    ] {
        assert_eq!(exactly_within(ORIGIN, q, 5.0), exact, "{q:?}");
        assert_eq!(Line::between(ORIGIN, q, five).is_err(), kernel, "{q:?}");
    }
}

/// Whether the kernel finds them coincident: [`Line::between`] refuses to join
/// them, by the same test `validate()` uses.
fn kernel_coincident(p: Point3, q: Point3) -> bool {
    match Line::between(p, q, tolerance()) {
        Ok(_) => false,
        Err(GeometryError::ExtentBelowTolerance { .. }) => true,
        Err(other) => panic!("unexpected {other:?}"),
    }
}

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);

/// The 3-4-5 triangle scaled to the tolerance: 6e-6 and 8e-6 as `f64` are
/// a little under their decimal values, so exactly they are less than 1e-5
/// apart. `f64` computes the distance as 1e-5; the kernel no longer does.
const CORNER: Point3 = Point3::new(6e-6, 8e-6, 0.0);

#[test]
fn just_under_the_tolerance_is_coincident() {
    let (exact, kernel) = (true, true);
    assert_eq!(exactly_coincident(ORIGIN, CORNER), exact);
    assert_eq!(kernel_coincident(ORIGIN, CORNER), kernel);
    // So no line is made between them: exactly, it is too short.
    assert!(Line::between(ORIGIN, CORNER, tolerance()).is_err());
}

/// The exact answers agree with the kernel where it cannot round: far
/// apart, well inside the tolerance, and along one axis, where the length is
/// the gap itself. Near the origin and a kilometre from it.
#[test]
fn the_exact_test_agrees_where_the_kernel_cannot_be_wrong() {
    let tol = tolerance().linear();
    let below = f64::from_bits(tol.to_bits() - 1);
    let far = Point3::new(1e6, -1e6, 5e5);
    let next = |x: f64| f64::from_bits(x.to_bits() + 1);
    for (p, q, coincident) in [
        (ORIGIN, Point3::new(1e-3, 0.0, 0.0), false),
        (ORIGIN, Point3::new(1e-7, 1e-7, 0.0), true),
        (ORIGIN, Point3::new(tol, 0.0, 0.0), false),
        (ORIGIN, Point3::new(below, 0.0, 0.0), true),
        (far, far, true),
        (far, Point3::new(far.x, far.y, far.z + 1.0), false),
        (far, Point3::new(next(far.x), far.y, far.z), true),
        (far, Point3::new(-far.x, -far.y, -far.z), false),
    ] {
        assert_eq!(exactly_coincident(p, q), coincident, "{p:?} {q:?}");
        if p != q {
            assert_eq!(kernel_coincident(p, q), coincident, "{p:?} {q:?}");
        }
    }
}

/// A vertex halfway between the two of the 3-4-5 case is coincident with
/// both. Exactly, the two are coincident too, so the body is valid. Phase 1
/// found them apart and rejected it as not transitive.
#[test]
fn the_three_four_five_body_validates() {
    let middle = Point3::new(3e-6, 4e-6, 0.0);
    let points = [ORIGIN, middle, CORNER];
    for (i, &p) in points.iter().enumerate() {
        for &q in &points[i + 1..] {
            assert!(exactly_coincident(p, q), "{p:?} {q:?}");
        }
    }

    let mut body = Body::new(IdSource::new());
    let plane: std::sync::Arc<dyn Surface + Send + Sync> = {
        use geometry::{Frame, ParameterRange, Plane, Vector3};
        let frame = Frame::new(
            ORIGIN,
            Vector3::new(0.0, 0.0, 1.0),
            Vector3::new(1.0, 0.0, 0.0),
            tolerance(),
        );
        let side = ParameterRange::new(-1.0, 1.0).unwrap();
        std::sync::Arc::new(Plane::new(frame.unwrap(), side, side, tolerance()).unwrap())
    };
    for p in points {
        body.make_vertex_face_shell(p, plane.clone()).unwrap();
    }
    assert_eq!(
        body.validate(tolerance()).map_err(|error| error.fault),
        Ok(())
    );
}

/// `dy` stepped up to 40 units in the last place either side of 8e-6, with
/// `dx` at 6e-6: `table[exact][kernel]`, false then true. Phase 1 misread
/// 8e-6 itself; now nothing is.
#[test]
fn near_coincident_sweep() {
    let mut table = [[0; 2]; 2];
    for k in -40i64..=40 {
        let bits = 8e-6f64.to_bits().checked_add_signed(k).unwrap();
        let q = Point3::new(6e-6, f64::from_bits(bits), 0.0);
        let (exact, kernel) = (exactly_coincident(ORIGIN, q), kernel_coincident(ORIGIN, q));
        table[usize::from(exact)][usize::from(kernel)] += 1;
    }
    assert_eq!(table, [[40, 0], [0, 41]]);
}

// Far from the origin.

/// The 3-4-5 sweep again, a millimetre, a metre and a kilometre from the
/// origin along both axes: `table[exact][kernel]`. Out there no stored
/// offset lands within rounding of the tolerance, so the kernel is always
/// right. The coordinates are coarser than the rounding in the distance.
#[test]
fn far_from_the_origin_the_kernel_agrees() {
    for origin in [1.0, 1e3, 1e6] {
        let p = Point3::new(origin, origin, 0.0);
        let mut table = [[0; 2]; 2];
        for k in -40i64..=40 {
            let y = origin + 8e-6;
            let y = f64::from_bits(y.to_bits().checked_add_signed(k).unwrap());
            let q = Point3::new(origin + 6e-6, y, 0.0);
            let (exact, kernel) = (exactly_coincident(p, q), kernel_coincident(p, q));
            table[usize::from(exact)][usize::from(kernel)] += 1;
        }
        assert_eq!(table, [[40, 0], [0, 41]], "{origin}");
    }
}

/// A point meant to be exactly the tolerance away, so not coincident, is
/// stored nearer once its coordinate is far from the origin, because the
/// coordinate cannot hold the offset. The kernel and the exact test agree on
/// what is stored; what was meant is lost before either sees it, and no
/// predicate can recover it.
#[test]
fn an_offset_of_the_tolerance_is_lost_far_from_the_origin() {
    let tol = tolerance().linear();
    for (origin, stored_coincident) in [(1.0, false), (1e3, true), (1e6, true)] {
        let p = Point3::new(origin, origin, 0.0);
        let q = Point3::new(origin + tol, origin, 0.0);
        // Meant: not coincident, since coincidence is strictly below the
        // tolerance.
        let (exact, kernel) = (stored_coincident, stored_coincident);
        assert_eq!(exactly_coincident(p, q), exact, "{origin}");
        assert_eq!(kernel_coincident(p, q), kernel, "{origin}");
    }
    // A kilometre out, offsets meant to be on either side of the tolerance
    // are stored as the same number.
    let (inside, outside) = (1e6 + 9.99999e-6, 1e6 + 1e-5);
    assert_eq!(inside, outside);
}

/// With a tolerance far below 1e-154, squaring the gap used to flush it to
/// zero, so points well apart read as coincident. The exact and kernel
/// answers now agree at each side of a tiny tolerance.
#[test]
fn a_tolerance_too_small_to_square_still_separates_points() {
    let tiny = Tolerance::new(1e-170, tolerance().angular()).unwrap();
    for (gap, exact) in [(1e-165, false), (1e-170, false), (1e-171, true)] {
        let q = Point3::new(0.0, gap, 0.0);
        assert_eq!(exactly_within(ORIGIN, q, 1e-170), exact, "{gap}");
        let kernel = matches!(
            Line::between(ORIGIN, q, tiny),
            Err(GeometryError::ExtentBelowTolerance { .. })
        );
        assert_eq!(kernel, exact, "{gap}");
    }
    // The same through validate(): two vertices 1e-165 apart are distinct.
    let plane: std::sync::Arc<dyn Surface + Send + Sync> = {
        use geometry::{Frame, ParameterRange, Plane, Vector3};
        let frame = Frame::new(
            ORIGIN,
            Vector3::new(0.0, 0.0, 1.0),
            Vector3::new(1.0, 0.0, 0.0),
            tiny,
        );
        let side = ParameterRange::new(-1.0, 1.0).unwrap();
        std::sync::Arc::new(Plane::new(frame.unwrap(), side, side, tiny).unwrap())
    };
    let mut body = Body::new(IdSource::new());
    for p in [ORIGIN, Point3::new(0.0, 1e-165, 0.0)] {
        body.make_vertex_face_shell(p, plane.clone()).unwrap();
    }
    assert_eq!(body.validate(tiny).map_err(|error| error.fault), Ok(()));
}
