//! What a boolean of two bodies that touch must give, for upright prisms: a
//! disc or a polygon times a range of heights, and unions, intersections and
//! differences of these. Nothing here uses the modeller.
//!
//! - **The volume** is, between two heights at which a prism starts or ends,
//!   the area of the cross-section times the height. The area is the integral
//!   round its boundary, of segments and arcs of circles, each in closed form.
//! - **Whether it is a body** is asked at every point of the plane where two
//!   sides or circles meet. A small circle about it reaches no other curve.
//!   Each surface through the point cuts it at angles known in closed form,
//!   and the middle of each arc tells solid from empty. Two arcs of each, or
//!   more, is a line that four faces share. At a height where a prism starts or
//!   ends, the arcs just below and just above that overlap are one part.
//!
//! Both are for scenes worked out by hand, a few millimetres to some tens
//! across. What is within 1e-11 is the same. What is not must be 1e-6 apart or
//! more: a scene where a corner or a crossing is nearer to a side or a circle,
//! or one height to another, or one circle to another, or a circle to where it
//! would touch a side or a circle, is refused by a panic. Whether it is a body
//! is also refused where the radius of a circle is under 100 times or over 1e7
//! times that of the probe circle, and where two curves through a point part so
//! slowly that no probe circle tells them apart: it has to pass further from
//! both, between them, than rounding or what is taken as the same has moved
//! them. Two sides are one curve there if both ends of one are within 1e-11 of
//! the line of the other.
//!
//! Crossings within 5e-7 of each other, or of a corner, are one point.
//!
//! Volumes are off by what is taken as the same, up to 1e-11 for each face, each
//! end of a side and each height that is taken as another, and by what rounding
//! moves the sides, which grows with the distance from the origin and is far less.
//! Both count by size. With coordinates up to 1000 mm a volume is off by at most
//! 2e-11 times the sum of
//! - the area of every face of every prism, and
//! - for every upright edge, and every line where two walls cross or touch, its
//!   height times the greatest distance between two points of a cross-section of
//!   the whole scene.
//!
//! For two boxes of 100 by 100 by 64 that is 3.3e-6, where the most that was
//! measured is 2.8e-7. At a tenth of the size it is a hundredth of that.
//!
//! Contact along a level circle is not seen: a drum of radius 2 that stands on
//! a plate with a hole of radius 2 shares only the rim with it, and the two are
//! said to be a body.

use std::f64::consts::{PI, TAU};

type P = [f64; 2];

/// The radius of the small circle about a point where curves meet, at most.
const PROBE: f64 = 1e-4;
/// How far to each side of a boundary piece the solid is asked about. Pieces
/// whose middles are nearer than this are one: the same ones are off by a few
/// times [`SAME`], and others by a good part of [`NEAR`].
const SIDE: f64 = 1e-9;
/// Points and angles this close are one: what rounding leaves, and no more.
const SAME: f64 = 1e-11;
/// The nearest that two features which are not the same may be.
const NEAR: f64 = 1e-6;
/// The least radius of the small circle, as a part of the radius of a circle
/// through its centre: under it the two cannot be told apart.
const SHARP: f64 = 1e-7;
/// The most, as the same part: two circles that overlap by [`NEAR`] or more then
/// cross at points about twice its radius apart, and it holds only one of them.
const SMALL: f64 = 0.01;

#[derive(Debug, Clone, PartialEq)]
enum Node {
    Disc(P, f64, [f64; 2]),
    Polygon(Vec<P>, [f64; 2]),
    Union(Box<Node>, Box<Node>),
    Intersection(Box<Node>, Box<Node>),
    Less(Box<Node>, Box<Node>),
}

/// A side of a polygon or the circle of a disc.
#[derive(Debug, Clone, Copy)]
enum Curve {
    Segment(P, P),
    Circle(P, f64),
}

fn plus([x, y]: P, [u, v]: P, t: f64) -> P {
    [x + u * t, y + v * t]
}

fn minus([x, y]: P, [u, v]: P) -> P {
    [x - u, y - v]
}

fn dot([x, y]: P, [u, v]: P) -> f64 {
    x * u + y * v
}

fn cross([x, y]: P, [u, v]: P) -> f64 {
    x * v - y * u
}

fn length(v: P) -> f64 {
    dot(v, v).sqrt()
}

fn polar(angle: f64) -> P {
    let (sin, cos) = angle.sin_cos();
    [cos, sin]
}

fn angle_of([x, y]: P) -> f64 {
    y.atan2(x).rem_euclid(TAU)
}

/// Refuses two features that are nearly the same.
fn clear(distance: f64) {
    assert!(
        distance <= SAME || distance >= NEAR,
        "the oracle refuses two features {distance} apart: the same is within {SAME}, \
         and others are {NEAR} or more"
    );
}

/// In order, those within `same` of the one before once.
fn sorted(mut values: Vec<f64>, same: f64) -> Vec<f64> {
    values.sort_by(f64::total_cmp);
    values.dedup_by(|next, last| *next - *last <= same);
    values
}

/// Angles in order round the circle, each once.
fn round(angles: Vec<f64>, same: f64) -> Vec<f64> {
    let mut angles = sorted(
        angles.into_iter().map(|a| a.rem_euclid(TAU)).collect(),
        same,
    );
    if angles.len() > 1 && angles[0] + TAU - angles[angles.len() - 1] <= same {
        angles.pop();
    }
    angles
}

impl Curve {
    fn distance(self, point: P) -> f64 {
        match self {
            Self::Segment(a, b) => {
                let d = minus(b, a);
                let t = dot(minus(point, a), d) / dot(d, d);
                length(minus(point, plus(a, d, t.clamp(0.0, 1.0))))
            }
            Self::Circle(centre, r) => (length(minus(point, centre)) - r).abs(),
        }
    }

    fn holds(self, point: P) -> bool {
        self.distance(point) <= SAME
    }

    /// The length of a side or the radius of a circle.
    fn size(self) -> f64 {
        match self {
            Self::Segment(a, b) => length(minus(b, a)),
            Self::Circle(_, r) => r,
        }
    }

    /// Whether the two are along one line or are one circle, so that nothing
    /// lies between them.
    fn runs_with(self, other: Self) -> bool {
        match (self, other) {
            (Self::Segment(a, b), Self::Segment(c, d)) => {
                let off_line = |p: P, from: P, to: P| {
                    let way = minus(to, from);
                    (cross(minus(p, from), way) / length(way)).abs()
                };
                off_line(c, a, b).max(off_line(d, a, b)) <= SAME
                    || off_line(a, c, d).max(off_line(b, c, d)) <= SAME
            }
            (Self::Circle(c, r), Self::Circle(e, s)) => length(minus(c, e)) + (r - s).abs() <= SAME,
            _ => false,
        }
    }

    /// The unit normal at a point that it holds, and how fast it bends towards
    /// that side.
    fn bend(self, point: P) -> (P, f64) {
        match self {
            Self::Segment(..) => (self.at(0.0).1, 0.0),
            Self::Circle(centre, r) => {
                let inward = minus(centre, point);
                (plus([0.0; 2], inward, 1.0 / length(inward)), 1.0 / r)
            }
        }
    }

    /// The points where two curves cross or touch. Sides that run along each
    /// other give none: a stretch that two share ends at corners of one or the
    /// other, which [`meeting`] has in any case.
    fn meets(self, other: Self) -> Vec<P> {
        use Curve::{Circle, Segment};
        let found: Vec<P> = match (self, other) {
            (Segment(a, b), Segment(c, d)) => {
                let (u, v) = (minus(b, a), minus(d, c));
                let turn = cross(u, v);
                if turn.abs() <= SAME * length(u) * length(v) {
                    Vec::new()
                } else {
                    vec![plus(a, u, cross(minus(c, a), v) / turn)]
                }
            }
            (Segment(a, b), Circle(centre, r)) => {
                let d = minus(b, a);
                let along = plus([0.0; 2], d, 1.0 / length(d));
                let foot = plus(a, along, dot(minus(centre, a), along));
                let off = length(minus(centre, foot));
                let gap = (off - r).abs();
                if self.distance(foot) <= NEAR {
                    clear(gap);
                }
                chord(foot, along, r * r - off * off, gap)
            }
            (Circle(..), Segment(..)) => return other.meets(self),
            (Circle(c, r), Circle(e, s)) => {
                let d = minus(e, c);
                let apart = length(d);
                // Circles that are nearly one may cross where no point is found.
                clear(apart + (r - s).abs());
                if apart <= SAME {
                    Vec::new()
                } else {
                    let along = plus([0.0; 2], d, 1.0 / apart);
                    let a = (apart * apart + r * r - s * s) / (2.0 * apart);
                    let gap = (apart - (r + s)).abs().min((apart - (r - s).abs()).abs());
                    clear(gap);
                    // Where they touch, the point of the first circle.
                    let a = if gap <= SAME { r.copysign(a) } else { a };
                    chord(plus(c, along, a), [-along[1], along[0]], r * r - a * a, gap)
                }
            }
        };
        // Each is on the line or circle of both: only a side may end before it. A
        // circle is not asked again, as `parts_of` refuses what is off it.
        let reaches = |curve: Self, p| matches!(curve, Circle(..)) || curve.holds(p);
        found
            .into_iter()
            .filter(|&p| reaches(self, p) && reaches(other, p))
            .collect()
    }

    /// The angles at which it cuts the circle of radius `probe` about a point
    /// that it holds.
    fn cuts(self, point: P, probe: f64) -> [f64; 2] {
        match self {
            Self::Segment(a, b) => {
                let along = angle_of(minus(b, a));
                [along, along + PI]
            }
            Self::Circle(centre, r) => {
                assert!(
                    (SHARP * r..=SMALL * r).contains(&probe),
                    "the oracle refuses a circle of radius {r} for a probe circle of radius {probe}"
                );
                let turn = (-probe / (2.0 * r)).acos();
                let middle = angle_of(minus(point, centre));
                [middle - turn, middle + turn]
            }
        }
    }

    /// The pieces between the points where others meet it, each from one
    /// parameter to another: a fraction of a side, or an angle of a circle.
    fn pieces(self, points: &[P]) -> Vec<[f64; 2]> {
        let on = points.iter().copied().filter(|&p| self.holds(p));
        // As a length, or the ends of a long side would be off by far more.
        let same = SAME / self.size();
        let ends = match self {
            Self::Segment(a, b) => {
                let d = minus(b, a);
                let along = on.map(|p| dot(minus(p, a), d) / dot(d, d));
                sorted(along.chain([0.0, 1.0]).collect(), same)
            }
            Self::Circle(centre, _) => {
                let mut ends = round(on.map(|p| angle_of(minus(p, centre))).collect(), same);
                if ends.is_empty() {
                    ends.push(0.0);
                }
                ends.push(ends[0] + TAU);
                ends
            }
        };
        ends.windows(2).map(|w| [w[0], w[1]]).collect()
    }

    /// The point at `t`, and the unit normal to the left of the way there.
    fn at(self, t: f64) -> (P, P) {
        match self {
            Self::Segment(a, b) => {
                let d = minus(b, a);
                let normal = plus([0.0; 2], [-d[1], d[0]], 1.0 / length(d));
                (plus(a, d, t), normal)
            }
            Self::Circle(centre, r) => (plus(centre, polar(t), r), plus([0.0; 2], polar(t), -1.0)),
        }
    }

    /// Half the integral of `x dy - y dx` over a piece, with `x` and `y` from `near`.
    fn integral(self, [from, to]: [f64; 2], near: P) -> f64 {
        match self {
            Self::Segment(..) => {
                cross(minus(self.at(from).0, near), minus(self.at(to).0, near)) / 2.0
            }
            Self::Circle(centre, r) => {
                let [x, y] = minus(centre, near);
                let ([c0, s0], [c1, s1]) = (polar(from), polar(to));
                (r * r * (to - from) + r * x * (s1 - s0) - r * y * (c1 - c0)) / 2.0
            }
        }
    }
}

/// The points at `half` to each side of `foot` along `way`, where `squared` is
/// `half` squared: `foot` alone where the two curves are `gap` from touching
/// there and that is nothing.
fn chord(foot: P, way: P, squared: f64, gap: f64) -> Vec<P> {
    if gap <= SAME {
        vec![foot]
    } else if squared < 0.0 {
        Vec::new()
    } else {
        let half = squared.sqrt();
        vec![plus(foot, way, -half), plus(foot, way, half)]
    }
}

/// Every corner of a polygon, and every other point that two of the curves
/// share. A corner where the side runs straight on is one that no two sides
/// cross at.
///
/// A crossing within half of [`NEAR`] of a point found before is that point. A
/// curve through the crossing is then well within [`NEAR`] of the point, so it is
/// taken to hold the point or refused, never passed by as clear of it. Sides
/// along one line each have their own crossing with a circle that they meet at a
/// small angle, which rounding sets apart by far more than [`SAME`].
fn meeting(curves: &[Curve]) -> Vec<P> {
    let corners = curves.iter().filter_map(|curve| match *curve {
        Curve::Segment(from, _) => Some(from),
        Curve::Circle(..) => None,
    });
    let met = curves
        .iter()
        .enumerate()
        .flat_map(|(i, curve)| curves[i + 1..].iter().flat_map(|o| curve.meets(*o)));
    let mut points: Vec<P> = Vec::new();
    let found = corners
        .map(|p| (p, SAME))
        .chain(met.map(|p| (p, NEAR / 2.0)));
    for (p, one) in found {
        if points.iter().all(|&q| length(minus(p, q)) > one) {
            points.push(p);
        }
    }
    points
}

/// The curves through `point`, those along one line or on one circle once.
/// Refuses a probe circle that is too small to tell two of them apart: where it
/// cuts them, on either side of the point, it must pass further from each than
/// rounding, or what is taken as the same, has moved them.
fn through(curves: &[Curve], point: P, probe: f64) -> Vec<Curve> {
    let mut found: Vec<Curve> = Vec::new();
    let mut off = 0.0_f64;
    // The longest first: a short side can be one with two that part further on.
    let mut held: Vec<Curve> = curves.iter().copied().filter(|c| c.holds(point)).collect();
    held.sort_by(|a, b| b.size().total_cmp(&a.size()));
    for curve in held {
        off = off.max(curve.distance(point));
        if !found.iter().any(|c| c.runs_with(curve)) {
            found.push(curve);
        }
    }
    for (i, &curve) in found.iter().enumerate() {
        for &other in &found[i + 1..] {
            let ((normal, bend), (across, other_bend)) = (curve.bend(point), other.bend(point));
            let turn = cross(normal, across).abs();
            let apart = (bend - other_bend * dot(normal, across).signum()).abs();
            let between = probe * (turn - probe * apart / 2.0).abs();
            let size = length(point) + curve.size().max(other.size());
            assert!(
                between / 2.0 > 2.0 * off + 4.0 * f64::EPSILON * size,
                "the oracle refuses two curves that part too slowly for a probe circle of \
                 radius {probe}"
            );
        }
    }
    found
}

/// How many parts the solid and the empty make of the arcs of these layers,
/// one above the other.
fn parts(layers: &[&[bool]]) -> [usize; 2] {
    let n = layers[0].len();
    let mut seen = vec![false; n * layers.len()];
    let mut count = [0; 2];
    for start in 0..seen.len() {
        if seen[start] {
            continue;
        }
        let solid = layers[start / n][start % n];
        count[usize::from(!solid)] += 1;
        let mut open = vec![start];
        while let Some(node) = open.pop() {
            let (layer, k) = (node / n, node % n);
            if seen[node] || layers[layer][k] != solid {
                continue;
            }
            seen[node] = true;
            open.extend([k + 1, k + n - 1].map(|beside| layer * n + beside % n));
            open.extend((0..layers.len()).map(|other| other * n + k));
        }
    }
    count
}

impl Node {
    fn contains(&self, p: P, z: f64) -> bool {
        match self {
            Self::Disc(centre, r, [low, high]) => {
                *low < z && z < *high && length(minus(p, *centre)) < *r
            }
            Self::Polygon(corners, [low, high]) => {
                let crossed = sides(corners).filter(|&(a, b)| {
                    (a[1] > p[1]) != (b[1] > p[1])
                        && p[0] < a[0] + (b[0] - a[0]) * (p[1] - a[1]) / (b[1] - a[1])
                });
                *low < z && z < *high && crossed.count() % 2 == 1
            }
            Self::Union(a, b) => a.contains(p, z) || b.contains(p, z),
            Self::Intersection(a, b) => a.contains(p, z) && b.contains(p, z),
            Self::Less(a, b) => a.contains(p, z) && !b.contains(p, z),
        }
    }

    /// Adds the curves of every prism, and the heights at which it starts and
    /// ends.
    fn collect(&self, curves: &mut Vec<Curve>, heights: &mut Vec<f64>) {
        match self {
            Self::Disc(centre, r, ends) => {
                curves.push(Curve::Circle(*centre, *r));
                heights.extend(ends);
            }
            Self::Polygon(corners, ends) => {
                curves.extend(sides(corners).map(|(a, b)| Curve::Segment(a, b)));
                heights.extend(ends);
            }
            Self::Union(a, b) | Self::Intersection(a, b) | Self::Less(a, b) => {
                a.collect(curves, heights);
                b.collect(curves, heights);
            }
        }
    }

    fn area(&self, curves: &[Curve], points: &[P], z: f64) -> f64 {
        // Pieces that two curves share are taken once.
        let mut taken: Vec<P> = Vec::new();
        let mut area = 0.0;
        // About a point of the scene: far from the origin the products of
        // coordinates would round to more than the coordinates do.
        let near = points.first().copied().unwrap_or_default();
        for &curve in curves {
            for [from, to] in curve.pieces(points) {
                let (middle, left) = curve.at((from + to) / 2.0);
                if taken.iter().any(|&p| length(minus(p, middle)) <= SIDE) {
                    continue;
                }
                let [on_left, on_right] =
                    [SIDE, -SIDE].map(|side| self.contains(plus(middle, left, side), z));
                if on_left != on_right {
                    taken.push(middle);
                    let way = if on_left { 1.0 } else { -1.0 };
                    area += way * curve.integral([from, to], near);
                }
            }
        }
        area
    }
}

fn sides(corners: &[P]) -> impl Iterator<Item = (P, P)> + '_ {
    let next = corners.iter().cycle().skip(1);
    corners.iter().copied().zip(next.copied())
}

/// A solid of upright prisms.
#[derive(Debug, Clone, PartialEq)]
pub struct Upright(Node);

impl Upright {
    /// The drum on the disc of `radius` about `centre`, between two heights,
    /// the lower first.
    pub fn disc(centre: [f64; 2], radius: f64, heights: [f64; 2]) -> Self {
        Self(Node::Disc(centre, radius, heights))
    }

    /// The prism on the simple polygon with these corners, between two
    /// heights, the lower first.
    pub fn polygon(corners: &[[f64; 2]], heights: [f64; 2]) -> Self {
        Self(Node::Polygon(corners.to_vec(), heights))
    }

    pub fn union(self, other: Self) -> Self {
        Self(Node::Union(Box::new(self.0), Box::new(other.0)))
    }

    pub fn intersection(self, other: Self) -> Self {
        Self(Node::Intersection(Box::new(self.0), Box::new(other.0)))
    }

    /// `self` less `other`.
    pub fn less(self, other: Self) -> Self {
        Self(Node::Less(Box::new(self.0), Box::new(other.0)))
    }

    /// In closed form.
    pub fn volume(&self) -> f64 {
        let (curves, heights, points) = self.parts_of();
        heights
            .windows(2)
            .map(|w| self.0.area(&curves, &points, (w[0] + w[1]) / 2.0) * (w[1] - w[0]))
            .sum()
    }

    /// Whether the solid is a body: nowhere do two parts of it, or two parts
    /// of what is outside it, meet only along an upright or a straight level
    /// line, or at a point. Contact along a level circle is not seen.
    pub fn is_manifold(&self) -> bool {
        let (curves, heights, points) = self.parts_of();
        // One height under the lowest prism, one between each two, one over
        // the highest.
        let between = heights.windows(2).map(|w| (w[0] + w[1]) / 2.0);
        let mut levels = vec![heights[0] - 1.0];
        levels.extend(between);
        levels.push(heights[heights.len() - 1] + 1.0);
        points.into_iter().all(|point| {
            // Half the way to the nearest curve that passes the point by.
            let probe = curves
                .iter()
                .map(|c| c.distance(point))
                .filter(|&distance| distance > SAME)
                .fold(2.0 * PROBE, f64::min)
                / 2.0;
            let through = through(&curves, point, probe);
            let cuts = through.iter().flat_map(|c| c.cuts(point, probe));
            let mut cuts: Vec<f64> = cuts.map(|a| a.rem_euclid(TAU)).collect();
            cuts.sort_by(f64::total_cmp);
            let next = cuts.iter().skip(1).copied().chain([cuts[0] + TAU]);
            let middles: Vec<P> = (cuts.iter().zip(next))
                .map(|(from, to)| plus(point, polar((from + to) / 2.0), probe))
                .collect();
            let layers: Vec<Vec<bool>> = levels
                .iter()
                .map(|&z| middles.iter().map(|&m| self.0.contains(m, z)).collect())
                .collect();
            // Each height is asked with its neighbour: two that are one part
            // each are one part each on their own.
            layers
                .windows(2)
                .all(|w| parts(&[&w[0], &w[1]]).into_iter().all(|n| n <= 1))
        })
    }

    /// The curves of the cross-sections, the heights in order, and the points
    /// where curves meet.
    fn parts_of(&self) -> (Vec<Curve>, Vec<f64>, Vec<P>) {
        let (mut curves, mut heights) = (Vec::new(), Vec::new());
        self.0.collect(&mut curves, &mut heights);
        let heights = sorted(heights, SAME);
        heights.windows(2).for_each(|w| clear(w[1] - w[0]));
        let points = meeting(&curves);
        for &point in &points {
            curves.iter().for_each(|c| clear(c.distance(point)));
        }
        (curves, heights, points)
    }
}
