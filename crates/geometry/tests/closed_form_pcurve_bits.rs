//! `closed_form_pcurve` pinned bit for bit, on a table of lines and circles
//! on planes and cylinders, to the p-curves an earlier copy of the arithmetic worked out before it moved
//! into this function. Other code rests on these bits, so a change here is a
//! change to them.

use numeric::Tolerance;
use rcad_geometry::{
    Circle, Circle2, Curve, Curve2, Cylinder, Frame, Line, Line2, ParameterRange, Plane, Point3,
    Surface, Vector3, Winding, closed_form_pcurve,
};
use std::f64::consts::TAU;

fn at(origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let [a, b, c] = origin;
    Frame::new(
        Point3::new(a, b, c),
        Vector3::new(z[0], z[1], z[2]),
        Vector3::new(x[0], x[1], x[2]),
        Tolerance::default(),
    )
    .unwrap()
}

fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

/// Three planes, then three cylinders: one along `z`, one skew, and one
/// whose x axis is `-x`, on which a ruling's `atan2` is negative zero.
fn surfaces() -> Vec<Box<dyn Surface>> {
    let t = Tolerance::default();
    let wide = range(-1e3, 1e3);
    let mut all: Vec<Box<dyn Surface>> = Vec::new();
    for p in [
        at([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        at([10.0, -20.0, 30.0], [1.0, 2.0, 3.0], [1.0, 0.0, 0.0]),
        at([-3.5, 7.25, 0.125], [-2.0, 1.0, 0.5], [0.3, 0.4, -0.2]),
    ] {
        all.push(Box::new(Plane::new(p, wide, wide, t).unwrap()));
    }
    for (c, radius) in [
        (at([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), 1.0),
        (at([1.0, 2.0, 3.0], [0.3, -0.5, 0.8], [1.0, 1.0, 0.0]), 2.5),
        (at([0.0; 3], [0.0, 0.0, 1.0], [-1.0, 0.0, 0.0]), 1.0),
    ] {
        let cylinder = Cylinder::new(c, radius, ParameterRange::FULL_TURN, wide, t).unwrap();
        all.push(Box::new(cylinder));
    }
    all
}

/// Seven lines, with directions not of unit length, then five circles.
fn curves() -> Vec<Box<dyn Curve>> {
    let t = Tolerance::default();
    let mut all: Vec<Box<dyn Curve>> = Vec::new();
    for ([a, b, c], [x, y, z]) in [
        ([1.5, -2.25, 4.0], [3.0, -1.0, 2.0]),
        ([12.0, -19.0, 29.5], [2.0, -1.0, 0.0]),
        ([0.1, 0.2, 0.3], [0.0, 0.0, -7.0]),
        ([-1.0, 0.0, -0.0], [0.0, 0.0, 1.0]),
        ([2.0, 0.0, 0.0], [1.0, 1.0, 0.0]),
        ([1.1, -0.7, 2.0], [0.9, -1.5, 2.4]),
        ([-0.5, 1.25, 2.0], [0.8, -2.1, 3.6]),
    ] {
        let origin = Point3::new(a, b, c);
        let line = Line::new(origin, Vector3::new(x, y, z), range(-5.0, 5.0), t).unwrap();
        all.push(Box::new(line));
    }
    for (frame, radius) in circles() {
        let circle = Circle::new(frame, radius, ParameterRange::FULL_TURN, t).unwrap();
        all.push(Box::new(circle));
    }
    all
}

fn circles() -> [(Frame, f64); 5] {
    [
        (at([1.0, 2.0, 3.0], [1.0, 2.0, 3.0], [1.0, 0.0, 0.0]), 2.5),
        (at([0.0, 0.0, 5.0], [0.0, 0.0, -1.0], [0.6, 0.8, 0.0]), 1.0),
        (at([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]), 1.0),
        (at([1.0, 2.0, 3.0], [0.3, -0.5, 0.8], [0.2, 0.7, 1.0]), 2.5),
        (
            at(
                [0.0, 0.0, 1.0],
                [0.0, 0.0, 1.0],
                [0.5403023058681398, 0.8414709848078965, 0.0],
            ),
            1.0,
        ),
    ]
}

/// A line's origin and velocity, or a circle's centre and start and whether
/// it turns counter-clockwise, as bits.
type Bits = ([u64; 4], Option<bool>);

fn bits(p: &(dyn Curve2 + Send + Sync)) -> Bits {
    let p = p.as_any();
    if let Some(l) = p.downcast_ref::<Line2>() {
        let (o, v) = (l.origin(), l.velocity());
        return ([o.u, o.v, v.u, v.v].map(f64::to_bits), None);
    }
    let c = p.downcast_ref::<Circle2>().expect("a Line2 or a Circle2");
    let (o, s) = (c.centre(), c.start());
    let ccw = c.winding() == Winding::CounterClockwise;
    ([o.u, o.v, s.u, s.v].map(f64::to_bits), Some(ccw))
}

/// Stands for a ruling's `u` on a cylinder, which comes from `atan2`: the
/// platforms' libms may differ in its last bit, so it is checked against
/// `atan2` worked out here, not against bits taken on one of them. Every
/// other value is from `+`, `-`, `*`, `/` and `sqrt`, the same on every
/// platform, or rounded to the angle grid, which a last-bit difference
/// moves only within a hair of half a step.
const RULING_U: u64 = u64::MAX;

/// (curve, surface, p-curve) for every pair; `None` where import refused.
#[rustfmt::skip]
const EXPECTED: [(usize, usize, Option<Bits>); 72] = [
    (0, 0, Some(([0x3ff8000000000000, 0xc002000000000000, 0x3fe9a8365810363f, 0xbfd11acee560242a], None))),
    (0, 1, Some(([0xc01429779d282d26, 0x403d30ebc982857f, 0x3fe63021484ae2bb, 0xbfe09a9ebda89da6], None))),
    (0, 2, Some(([0xc01f3b67333461ac, 0xc009fc032181f59a, 0xbfbfcf468a61c33a, 0xbfe682360a409718], None))),
    (0, 3, Some(([RULING_U, 0x4010000000000000, 0x0000000000000000, 0x3fe11acee560242a], None))),
    (0, 4, Some(([RULING_U, 0x4008d98962d971ac, 0x0000000000000000, 0x3fe9eae57721ae2e], None))),
    (0, 5, Some(([RULING_U, 0x4010000000000000, 0x0000000000000000, 0x3fe11acee560242a], None))),
    (1, 0, Some(([0x4028000000000000, 0xc033000000000000, 0x3fec9f25c5bfedd9, 0xbfdc9f25c5bfedd9], None))),
    (1, 1, Some(([0x3ffe3e336bbc43b8, 0x3ff1c01aa03be896, 0x3fedb3bd8829d531, 0xbfd7d08e2678b563], None))),
    (1, 2, Some(([0xc03b1a37b48111f5, 0xc03ab1d1d3d001aa, 0xbfb2c948d9662dec, 0xbfca4e1c8f5b33da], None))),
    (1, 3, None),
    (1, 4, Some(([RULING_U, 0x4041ad7bc01366b8, 0x0000000000000000, 0x3fdfcdb0bf03e085], None))),
    (1, 5, None),
    (2, 0, None),
    (2, 1, Some(([0xc017b8507ca7bca4, 0x4040a418f6382a0c, 0x3fcc76c6fbfc7bf8, 0x3fe1c01aa03be896], None))),
    (2, 2, Some(([0xc013ca16cc562f01, 0x3fbbce4b75592f92, 0x3fd500f1904717fe, 0x3fed68f73245b752], None))),
    (2, 3, Some(([RULING_U, 0x3fd3333333333333, 0x0000000000000000, 0xbff0000000000000], None))),
    (2, 4, Some(([RULING_U, 0xbff8ba8139284e26, 0x0000000000000000, 0xbfe9dc22be484457], None))),
    (2, 5, Some(([RULING_U, 0x3fd3333333333333, 0x0000000000000000, 0xbff0000000000000], None))),
    (3, 0, None),
    (3, 1, Some(([0xc01b9310c41c9818, 0x4040a418f6382a0d, 0xbfcc76c6fbfc7bf8, 0xbfe1c01aa03be896], None))),
    (3, 2, Some(([0xc015a8f91cc950bd, 0x3fe96649d9f66422, 0xbfd500f1904717fe, 0xbfed68f73245b752], None))),
    (3, 3, Some(([RULING_U, 0x0000000000000000, 0x0000000000000000, 0x3ff0000000000000], None))),
    (3, 4, Some(([RULING_U, 0xc0002995b6ed2ab6, 0x0000000000000000, 0x3fe9dc22be484457], None))),
    (3, 5, Some(([RULING_U, 0x0000000000000000, 0x0000000000000000, 0x3ff0000000000000], None))),
    (4, 0, Some(([0x4000000000000000, 0x0000000000000000, 0x3fe6a09e667f3bcc, 0x3fe6a09e667f3bcc], None))),
    (4, 1, Some(([0xc01002cfedbe05bc, 0x4040a418f6382a0d, 0x3fe27326f3facb75, 0x3fe2d3c008fd1894], None))),
    (4, 2, Some(([0xc01164c80b7adfde, 0xbfcabc83a210d537, 0x3febd8e32d84d276, 0xbfd893be3d03f1a4], None))),
    (4, 3, None),
    (4, 4, Some(([RULING_U, 0xbff1c757e2d1aefb, 0x0000000000000000, 0xbfc2492492492494], None))),
    (4, 5, None),
    (5, 0, Some(([0x3ff199999999999a, 0xbfe6666666666666, 0x3fd3651a0eb63342, 0xbfe02995b6ed2ab7], None))),
    (5, 1, Some(([0xc014d80bd90f8f0d, 0x403f9715c92a9e54, 0x3fc7f5f6be84e058, 0xbfebcade872c799e], None))),
    (5, 2, Some(([0xc017bfddf167daba, 0xbff9999f5193f51a, 0xbfe32f02e677f1b2, 0xbfe7a1c0c483cacf], None))),
    (5, 3, Some(([RULING_U, 0x4000000000000000, 0x0000000000000000, 0x3fe9dc22be484457], None))),
    (5, 4, Some(([RULING_U, 0x3fe2bf99305acb29, 0x0000000000000000, 0x3ff0000000000000], None))),
    (5, 5, Some(([RULING_U, 0x4000000000000000, 0x0000000000000000, 0x3fe9dc22be484457], None))),
    (6, 0, Some(([0xbfe0000000000000, 0x3ff4000000000000, 0x3fc82113e557a84f, 0xbfdfab6a1d030ce8], None))),
    (6, 1, Some(([0xc01c2adf94073003, 0x40409b38e8e80c18, 0x3fb0fdd120bbd002, 0xbfec3b9e28fc38e2], None))),
    (6, 2, Some(([0xc01332dccde0fbee, 0xbff78fba66d208af, 0xbfe49f30ec3f1faf, 0xbfe7a82326b0e75c], None))),
    (6, 3, Some(([RULING_U, 0x4000000000000000, 0x0000000000000000, 0x3feb253662029d59], None))),
    (6, 4, Some(([RULING_U, 0xbfec48c6001f0abf, 0x0000000000000000, 0x3fefc33a33d919d4], None))),
    (6, 5, Some(([RULING_U, 0x4000000000000000, 0x0000000000000000, 0x3feb253662029d59], None))),
    (7, 0, Some(([0x3ff0000000000000, 0x4000000000000000, 0x400345c165484945, 0xbfd7b8507ca7bca5], Some(true)))),
    (7, 1, Some(([0xc017b8507ca7bca5, 0x4040a418f6382a0d, 0x4004000000000000, 0x0000000000000000], Some(true)))),
    (7, 2, Some(([0xc00f816a586aa3fc, 0xc008659e83e28f59, 0x3fe6ddee9246966e, 0xbfcbbee357892d5e], Some(true)))),
    (7, 3, Some(([0xbfc38a03609b6500, 0x4008000000000000, 0x3ff0000000000000, 0x0000000000000000], None))),
    (7, 4, Some(([0xbfecd832a2c5c4c0, 0x0000000000000000, 0x3ff0000000000000, 0x0000000000000000], None))),
    (7, 5, Some(([0x4007e95b1e3a76c0, 0x4008000000000000, 0x3ff0000000000000, 0x0000000000000000], None))),
    (8, 0, Some(([0x0000000000000000, 0x0000000000000000, 0x3fe3333333333333, 0x3fe999999999999b], Some(false)))),
    (8, 1, Some(([0xc01c2adf94073002, 0x403e822dc366f7c2, 0x3fdd69ab7bda3bd4, 0x3fe54cecc047e3e8], Some(false)))),
    (8, 2, Some(([0xc01acd343ec5629e, 0xc0108b0b0c47371e, 0x3fed3ae9c6a73498, 0xbfd7872c2837c5dc], Some(false)))),
    (8, 3, Some(([0x3fedac670561bb40, 0x4014000000000000, 0xbff0000000000000, 0x0000000000000000], None))),
    (8, 4, Some(([0x3fbe63cb443c4e00, 0x40029638f8c3f11f, 0xbff0000000000000, 0x0000000000000000], None))),
    (8, 5, Some(([0xc001b6e192ebbe40, 0x4014000000000000, 0xbff0000000000000, 0x0000000000000000], None))),
    (9, 0, None),
    (9, 1, Some(([0xc017b8507ca7bca4, 0x4040a418f6382a0d, 0xbfc2f9d9fd52fd51, 0x3feaa027f059dce1], Some(true)))),
    (9, 2, Some(([0xc0143ce8c1af2b1e, 0x3fdd68f73245b750, 0x3fec014215b41ffd, 0xbfcabc83a210d533], Some(false)))),
    (9, 3, None),
    (9, 4, Some(([0x3fe7730374bc2d40, 0xbffb79e4ea2cc89b, 0x3ff0000000000000, 0x0000000000000000], None))),
    (9, 5, None),
    (10, 0, Some(([0x3ff0000000000000, 0x4000000000000000, 0x3fb8f8bdc81397ba, 0x400113c7bd1acb46], Some(true)))),
    (10, 1, Some(([0xc017b8507ca7bca5, 0x4040a418f6382a0d, 0xbfe05a3c62a24f4f, 0x3ff0e6e8951e4715], Some(true)))),
    (10, 2, Some(([0xc00f816a586aa3fc, 0xc008659e83e28f59, 0x3ff7a1c0d5a74384, 0xbffabc97a7469ea8], Some(false)))),
    (10, 3, Some(([0x3ff866f0d6b5e540, 0x4008000000000000, 0x3ff0000000000000, 0x0000000000000000], None))),
    (10, 4, Some(([0x3fec20f0b43900c0, 0x0000000000000000, 0x3ff0000000000000, 0x0000000000000000], None))),
    (10, 5, Some(([0xbff9dd05d1d274e0, 0x4008000000000000, 0x3ff0000000000000, 0x0000000000000000], None))),
    (11, 0, Some(([0x0000000000000000, 0x0000000000000000, 0x3fe14a280fb5068c, 0x3feaed548f090cee], Some(true)))),
    (11, 1, Some(([0xc0189c06b487a083, 0x40405d188bb73a6a, 0x3fd9566e82816922, 0x3fe66798f6812e36], Some(true)))),
    (11, 2, Some(([0xc0158cf7dab39c9e, 0xbfdd68f73245b754, 0x3fedb65bf38bc832, 0xbfd6ce372a48a644], Some(true)))),
    (11, 3, Some(([0x3ff0000000000000, 0x3ff0000000000000, 0x3ff0000000000000, 0x0000000000000000], None))),
    (11, 4, Some(([0x3fc72f1ebb97a500, 0xbfed17a716114ce0, 0x3ff0000000000000, 0x0000000000000000], None))),
    (11, 5, Some(([0xc00121fb54442d20, 0x3ff0000000000000, 0x3ff0000000000000, 0x0000000000000000], None))),
];

#[test]
fn every_pair_gives_the_bits_import_gave() {
    let (curves, surfaces) = (curves(), surfaces());
    for &(i, j, expected) in &EXPECTED {
        let p = closed_form_pcurve(
            curves[i].as_ref(),
            surfaces[j].as_ref(),
            Tolerance::default(),
        );
        let expected = expected.map(|(mut b, ccw)| {
            if b[0] == RULING_U {
                b[0] = ruling_u(curves[i].as_ref(), surfaces[j].as_ref()).to_bits();
            }
            (b, ccw)
        });
        assert_eq!(p.as_deref().map(bits), expected, "curve {i} on surface {j}");
    }
}

/// The angle of a line's origin about a cylinder's axis, as import worked
/// it out: `atan2` of its offset along the frame's y and x axes, with
/// negative zero made zero.
fn ruling_u(curve: &dyn Curve, surface: &dyn Surface) -> f64 {
    let line = curve.as_any().downcast_ref::<Line>().unwrap();
    let frame = surface.as_any().downcast_ref::<Cylinder>().unwrap().frame();
    let offset = line.origin() - frame.origin();
    offset.dot(frame.y_axis()).atan2(offset.dot(frame.x_axis())) + 0.0
}

#[test]
fn the_ruling_whose_atan2_is_negative_zero_starts_at_positive_zero() {
    let (curves, surfaces) = (curves(), surfaces());
    let p = closed_form_pcurve(
        curves[3].as_ref(),
        surfaces[5].as_ref(),
        Tolerance::default(),
    );
    let u = p
        .unwrap()
        .as_any()
        .downcast_ref::<Line2>()
        .unwrap()
        .origin()
        .u;
    assert_eq!(u.to_bits(), 0.0f64.to_bits());
}

// A whole circle about the skew cylinder, at an angle off the grid, spans
// exactly one turn, and fits a cylinder whose `u` domain is exactly the turn
// from where it starts.
#[test]
fn a_whole_circle_fits_a_u_domain_of_exactly_one_turn() {
    let t = Tolerance::default();
    let (frame, radius) = circles()[3];
    let axis = at([1.0, 2.0, 3.0], [0.3, -0.5, 0.8], [1.0, 1.0, 0.0]);
    let circle = Circle::new(frame, radius, ParameterRange::FULL_TURN, t).unwrap();
    let wide = range(-1e3, 1e3);
    let probe = Cylinder::new(axis, 2.5, ParameterRange::FULL_TURN, wide, t).unwrap();
    let p = closed_form_pcurve(&circle, &probe, t).unwrap();
    let start = p.evaluate(0.0).unwrap();
    let end = p.evaluate(TAU).unwrap();
    assert_eq!(end.u - start.u, TAU);
    let u = range(start.u, start.u + TAU);
    assert_eq!(u.length(), TAU);
    let cylinder = Cylinder::new(axis, 2.5, u, wide, t).unwrap();
    for q in [start, end] {
        assert!(cylinder.evaluate(q.u, q.v).is_ok(), "{q:?}");
    }
}
