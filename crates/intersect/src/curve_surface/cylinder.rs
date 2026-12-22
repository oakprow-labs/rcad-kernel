//! A line, circle or ellipse with a cylinder. Seen along the axis a line is a
//! straight line at speed `s` past a circle: its distance from the axis is
//! `hypot(s (t - t0), m)`, with `m` its closest approach to the axis. A
//! circle or an ellipse is an ellipse, and the square of its distance is a
//! trigonometric polynomial of degree 2, with up to four stationary points
//! and four roots.

use super::{Conic, Found, Root, finite, shift_between, trig, within};
use crate::{Contact, IntersectError};
use geometry::{Curve, Cylinder, Line, ParameterRange, Vector3};
use numeric::Tolerance;
use std::f64::consts::TAU;

pub(super) fn line<'a>(
    line: &'a Line,
    cylinder: &'a Cylinder,
    tolerance: Tolerance,
) -> Result<Found<'a>, IntersectError> {
    let (frame, radius) = (cylinder.frame(), cylinder.radius());
    let axis = frame.z_axis();
    let start = line.origin() - frame.origin();
    let from_axis = axis.cross(start.cross(axis));
    let across = axis.cross(line.direction().cross(axis));
    let speed = across.length();
    let domain = line.domain();
    let distance = move |t: f64| (from_axis + across * t).length();
    finite(distance(domain.start()))?;
    finite(distance(domain.end()))?;
    let mut roots = Vec::new();
    let (mut foot, mut closest) = (f64::NAN, distance(domain.start()));
    if speed > 0.0 {
        let unit = Vector3::new(across.x / speed, across.y / speed, across.z / speed);
        foot = -from_axis.dot(unit) / speed;
        closest = unit.cross(from_axis).length();
    }
    let reach = radius - closest;
    let touch = within(foot, foot.abs(), domain).filter(|_| tolerance.is_zero(reach));
    if let (true, Some(parameter)) = (speed > 0.0, touch) {
        let contact = Contact::Tangent;
        roots.push(Root { parameter, contact });
    } else if speed > 0.0 && reach > 0.0 {
        let half = (reach * (radius + closest)).sqrt() / speed;
        let scale = foot.abs() + half;
        for parameter in [foot - half, foot + half] {
            if let Some(parameter) = within(parameter, scale, domain) {
                let contact = Contact::Transversal;
                roots.push(Root { parameter, contact });
            }
        }
    }
    let deviation = move |from: f64, to: f64| {
        let (a, b) = (distance(from), distance(to));
        let nearest = if (from..=to).contains(&foot) {
            closest
        } else {
            a.min(b)
        };
        (a.max(b) - radius).max(radius - nearest)
    };
    Ok(Found {
        deviation: Box::new(deviation),
        roots,
    })
}

/// A circle or an ellipse with a cylinder.
pub(super) fn conic<'a>(
    conic: &Conic<'a>,
    cylinder: &Cylinder,
    tolerance: Tolerance,
) -> Result<Found<'a>, IntersectError> {
    let (frame, radius) = (cylinder.frame(), cylinder.radius());
    let axis = frame.z_axis();
    let flat = |v: Vector3| axis.cross(v.cross(axis));
    let centre = flat(conic.frame.origin() - frame.origin());
    let x = flat(conic.frame.x_axis()) * conic.x_radius;
    let y = flat(conic.frame.y_axis()) * conic.y_radius;
    let distance = move |t: f64| (centre + x * t.cos() + y * t.sin()).length();
    // The square of the distance is `a + b cos t + c sin t + d cos 2t +
    // e sin 2t`.
    let (b, c) = (2.0 * centre.dot(x), 2.0 * centre.dot(y));
    let (d, e) = (0.5 * (x.dot(x) - y.dot(y)), x.dot(y));
    for coefficient in [b, c, d, e] {
        finite(coefficient)?;
    }
    let domain = conic.domain;
    let start = domain.start();
    finite(distance(start))?;
    let stationary = trig::zeros(c, -b, 2.0 * e, -2.0 * d);
    let gap = move |t: f64| distance(t) - radius;
    // The stationary points of one turn from the start, in order. Between
    // two the distance is monotone, and the last stretch runs on to the first
    // point of the next turn.
    let mut cuts: Vec<f64> = stationary
        .iter()
        .map(|&s| start + (s - start).rem_euclid(TAU))
        .collect();
    cuts.sort_by(f64::total_cmp);
    let deviation = move |from: f64, to: f64| {
        let ends = gap(from).abs().max(gap(to).abs());
        stationary
            .iter()
            .filter_map(|&s| shift_between(s, from, to))
            .fold(ends, |most, t| most.max(gap(t).abs()))
    };
    let roots = meetings(&gap, &cuts, tolerance, conic);
    Ok(Found {
        deviation: Box::new(deviation),
        roots,
    })
}

/// The crossings and touches in the domain of a conic that is `gap` outside its
/// carrier and whose stationary points in one turn are `cuts`, in order.
///
/// Neighbouring stationary points that are all within the tolerance have only
/// points within it between them, so they are judged together, by the sides
/// the curve is on at the stationary points before and after them: a crossing
/// if those are opposite, and a touch if not.
fn meetings(
    gap: &impl Fn(f64) -> f64,
    cuts: &[f64],
    tolerance: Tolerance,
    conic: &Conic,
) -> Vec<Root> {
    let (domain, closed) = (conic.domain, conic.is_closed(tolerance));
    let turn: Vec<(f64, f64)> = cuts.iter().map(|&t| (t, gap(t))).collect();
    let apart = |&(_, g): &(f64, f64)| !tolerance.is_zero(g);
    let Some(first) = turn.iter().position(apart) else {
        // Only rounding keeps such a curve from lying in the carrier.
        let nearest = turn.iter().min_by(|a, b| a.1.abs().total_cmp(&b.1.abs()));
        let parameter = nearest.and_then(|&(t, _)| placed(t, domain));
        let contact = Contact::Tangent;
        return parameter
            .map(|(parameter, _)| Root { parameter, contact })
            .into_iter()
            .collect();
    };
    let next_turn = turn[..=first].iter().map(|&(t, g)| (t + TAU, g));
    let around: Vec<_> = turn[first..].iter().copied().chain(next_turn).collect();
    let mut roots = Vec::new();
    let mut from = 0;
    for to in 1..around.len() {
        if apart(&around[to]) {
            roots.extend(meeting(gap, &around[from..=to], domain, closed));
            from = to;
        }
    }
    roots
}

/// The points in `domain` where the curve meets its carrier on a stretch
/// between two stationary points outside the tolerance, the first and last of
/// `stretch`, with every one between them, if any, within it.
///
/// The domain of an arc that starts on the stretch may hold a part of it at
/// each end; each part has its own point. A `closed` curve has one point for
/// the stretch wherever its seam is.
fn meeting(
    gap: &impl Fn(f64) -> f64,
    stretch: &[(f64, f64)],
    domain: ParameterRange,
    closed: bool,
) -> Vec<Root> {
    let (before, after) = (stretch[0].1, stretch[stretch.len() - 1].1);
    let touches = (before > 0.0) == (after > 0.0);
    let cuts: Vec<f64> = stretch.iter().map(|&(t, _)| t).collect();
    let part_of = |t: f64| {
        let (parameter, turn) = placed(t, domain)?;
        Some((parameter, if closed { 0.0 } else { turn }))
    };
    let changes: Vec<_> = trig::sign_changes(gap, &cuts)
        .into_iter()
        .filter_map(part_of)
        .collect();
    // The points where the curve turns back: how far outside the carrier each
    // is, and where it is in the domain.
    let turning: Vec<_> = stretch[1..stretch.len() - 1]
        .iter()
        .map(|&(t, g)| (g, part_of(t)))
        .collect();
    let nearest = furthest(turning.iter(), before).filter(|_| touches);
    let mut roots = Vec::new();
    // The part a turn on begins at the start of the domain, which may be on
    // the stretch; the other begins where the stretch does.
    let first = if touches { before } else { gap(domain.start()) };
    for (turn, side) in [(TAU, first), (0.0, before)] {
        let here: Vec<f64> = changes
            .iter()
            .filter(|(_, part)| *part == turn)
            .map(|&(parameter, _)| parameter)
            .collect();
        let on_part = |at: &Option<(f64, f64)>| at.is_some_and(|(_, part)| part == turn);
        let beside = turning.iter().filter(|(_, at)| on_part(at));
        // Several changes of sign within the tolerance are one crossing, and
        // an even number of them, beside an end, are a touch.
        if here.len() % 2 == 1 && !on_part(&nearest) {
            let (parameter, contact) = (here[here.len() / 2], Contact::Transversal);
            roots.push(Root { parameter, contact });
        } else if let Some((parameter, _)) = furthest(beside, side) {
            let contact = Contact::Tangent;
            roots.push(Root { parameter, contact });
        }
    }
    roots
}

/// Where, of `points`, the curve is furthest towards the carrier or past it,
/// for one that comes from `side` of it, if that is in the domain.
fn furthest<'a>(
    points: impl Iterator<Item = &'a (f64, Option<(f64, f64)>)>,
    side: f64,
) -> Option<(f64, f64)> {
    let towards = |outside: f64| outside * side.signum();
    points
        .min_by(|a, b| towards(a.0).total_cmp(&towards(b.0)))
        .and_then(|&(_, at)| at)
}

const TURNS: [f64; 2] = [TAU, 0.0];

/// Where `t` less a turn, or `t`, is in `domain`, and the turn dropped.
fn placed(t: f64, domain: ParameterRange) -> Option<(f64, f64)> {
    TURNS
        .into_iter()
        .find_map(|turn| within(t - turn, t.abs() + TAU, domain).map(|at| (at, turn)))
}
