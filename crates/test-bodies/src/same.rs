//! Whether a loaded body is the body that was saved. The rule is that of
//! docs/adr for PR #89, with what phase 4 adds: the same entities under the
//! same stable IDs, with the same links, parents, tolerances, kind and face
//! senses; no ID free to be given out again; vertex positions, splines of edges
//! and faces, and markers of collapsed sides bit for bit; other curves,
//! surfaces and p-curves within rounding of the body's largest length; and
//! spline p-curves, which may have been fitted, as paths on their surface within
//! the import tolerance.
//!
//! Each check fails with the first difference it finds.

use crate::measure;
use geometry::{Curve, Curve2, ParameterRange, Point2, Point3, Surface};
use numeric::Tolerance;
use records::{Curve2Record, CurveRecord, RangeRecord, SurfaceRecord};
use std::fmt::Debug;
use std::mem::discriminant;
use topology::{Body, BodyKind, Entities, Entity, Face, HalfEdge, Handle, LoopBoundary};

/// How far apart two points of analytic geometry may be, relative to the
/// [`extent`] of the body (`<=`): loading rebuilds these shapes, which can move
/// their last bits, and by more the further the numbers reach.
const ROUNDING: f64 = 1e-12;
const SAMPLES: u32 = 4;
const MEASURE_RELATIVE: f64 = 1e-9;

/// The first way in which `loaded` differs from `saved`, with their volume and
/// area. `tolerance` is the one the bodies were built with: the paths of two
/// spline p-curves may be less than [`Tolerance::max_entity_linear`] of it apart
/// (`<`), which at the default is the 1e-4 mm that files are imported at.
pub fn compare(saved: &Body, loaded: &Body, tolerance: Tolerance) -> Result<(), String> {
    compare_shapes(saved, loaded, tolerance)?;
    compare_measures(saved, loaded)
}

/// [`compare`] without the volume and area, for bodies that the independent
/// measure takes too long on.
pub fn compare_shapes(saved: &Body, loaded: &Body, tolerance: Tolerance) -> Result<(), String> {
    check(saved.kind() == loaded.kind(), || "body kind".to_string())?;
    compare_counts(saved, loaded)?;
    compare_vertices(saved, loaded, tolerance)?;
    compare_halfedges(saved, loaded, tolerance)?;
    compare_edges(saved, loaded, tolerance)?;
    compare_loops(saved, loaded)?;
    compare_faces(saved, loaded, tolerance)?;
    compare_shells(saved, loaded)?;
    compare_last_ids(saved, loaded)
}

/// Whether `a` and `b` are less than the linear tolerance apart.
pub fn close(a: Point3, b: Point3, tolerance: Tolerance) -> bool {
    tolerance.is_zero((a - b).length())
}

fn check(same: bool, what: impl FnOnce() -> String) -> Result<(), String> {
    if same { Ok(()) } else { Err(what()) }
}

/// Equal to the last bit: `Debug` writes each `f64` so that it reads back as
/// itself, the sign of a zero included.
fn exact<T: Debug>(a: &T, b: &T) -> bool {
    format!("{a:?}") == format!("{b:?}")
}

fn rounded(a: &[Point3], b: &[Point3], extent: f64) -> bool {
    a.iter()
        .zip(b)
        .all(|(a, b)| (*a - *b).length() <= ROUNDING * extent)
}

fn largest(p: Point3) -> f64 {
    p.x.abs().max(p.y.abs()).max(p.z.abs())
}

fn ends(range: RangeRecord) -> f64 {
    range.start.abs().max(range.end.abs())
}

/// The largest length in the numbers of a body, and no less than 1 mm: the
/// coordinates of its vertices and of the origins of its analytic shapes, their
/// radii and their domains in mm. A point near the origin of the model can be
/// computed from numbers as large as these. Splines are compared bit for bit.
fn extent(body: &Body) -> Result<f64, String> {
    let mut extent: f64 = 1.0;
    for (_, vertex) in body.vertices().iter() {
        extent = extent.max(largest(vertex.position()));
    }
    for (_, edge) in body.edges().iter() {
        let record = CurveRecord::of(edge.curve()).ok_or("a curve with no record")?;
        let reach = match record {
            CurveRecord::Line { origin, domain, .. } => largest(origin).max(ends(domain)),
            CurveRecord::Circle { frame, radius, .. } => largest(frame.origin).max(radius),
            CurveRecord::Ellipse {
                frame,
                x_radius,
                y_radius,
                ..
            } => largest(frame.origin).max(x_radius).max(y_radius),
            CurveRecord::NurbsCurve { .. } => 0.0,
        };
        extent = extent.max(reach);
    }
    for (_, face) in body.faces().iter() {
        let record = SurfaceRecord::of(face.surface()).ok_or("a surface with no record")?;
        let reach = match record {
            SurfaceRecord::Plane {
                frame,
                u_domain,
                v_domain,
            } => largest(frame.origin)
                .max(ends(u_domain))
                .max(ends(v_domain)),
            SurfaceRecord::Cylinder {
                frame,
                radius,
                v_domain,
                ..
            }
            | SurfaceRecord::Cone {
                frame,
                radius,
                v_domain,
                ..
            } => largest(frame.origin).max(radius).max(ends(v_domain)),
            SurfaceRecord::Torus {
                frame,
                major_radius,
                minor_radius,
                ..
            } => largest(frame.origin).max(major_radius + minor_radius),
            SurfaceRecord::Sphere { frame, radius, .. } => largest(frame.origin).max(radius),
            SurfaceRecord::NurbsSurface { .. } => 0.0,
        };
        extent = extent.max(reach);
    }
    Ok(extent)
}

fn same_range(a: ParameterRange, b: ParameterRange) -> bool {
    let near = |a: f64, b: f64| (a - b).abs() <= ROUNDING * a.abs().max(1.0);
    near(a.start(), b.start()) && near(a.end(), b.end())
}

fn compare_counts(saved: &Body, loaded: &Body) -> Result<(), String> {
    for (kind, a, b) in [
        ("vertex", saved.vertices().len(), loaded.vertices().len()),
        ("edge", saved.edges().len(), loaded.edges().len()),
        (
            "halfedge",
            saved.halfedges().len(),
            loaded.halfedges().len(),
        ),
        ("face", saved.faces().len(), loaded.faces().len()),
        ("loop", saved.loops().len(), loaded.loops().len()),
        ("shell", saved.shells().len(), loaded.shells().len()),
    ] {
        check(a == b, || format!("{kind} count: {a} and {b}"))?;
    }
    Ok(())
}

/// The same entity of the two bodies: its handle and value in each.
type Pair<'a, T> = (Handle<T>, &'a T, Handle<T>, &'a T);

fn matched<'a, T>(
    saved: &'a Entities<T>,
    loaded: &'a Entities<T>,
    kind: &str,
) -> Result<Vec<Pair<'a, T>>, String> {
    check(saved.len() == loaded.len(), || {
        format!("{kind} count: {} and {}", saved.len(), loaded.len())
    })?;
    saved
        .iter()
        .map(|(handle, value)| {
            let id = saved.id(handle).map_err(|e| e.to_string())?;
            let missing = |_| format!("{kind} ID {} is missing", id.get());
            let there = loaded.handle(id).map_err(missing)?;
            let value_there = loaded.get(there).map_err(|e| e.to_string())?;
            Ok((handle, value, there, value_there))
        })
        .collect()
}

/// The stable ID, or 0, which no entity has.
fn ids<T>(entities: &Entities<T>, handle: Handle<T>) -> u64 {
    entities.id(handle).map_or(0, |id| id.get())
}

fn parameters(start: f64, end: f64) -> impl Iterator<Item = f64> {
    (0..=SAMPLES).map(move |i| {
        if i == SAMPLES {
            end
        } else {
            start + (end - start) * f64::from(i) / f64::from(SAMPLES)
        }
    })
}

fn surface_of<'a>(body: &'a Body, halfedge: &HalfEdge) -> Result<&'a dyn Surface, String> {
    let l = halfedge.parent_loop().ok_or("a p-curve with no loop")?;
    let face = body.loops().get(l).map_err(|e| e.to_string())?.face();
    let face = body.faces().get(face).map_err(|e| e.to_string())?;
    Ok(face.surface())
}

/// The nearest point of the surface's domain, since an end of a p-curve can be
/// a few ulps outside it.
fn clamped(surface: &dyn Surface, p: Point2) -> (f64, f64) {
    let (u, v) = (surface.u_domain(), surface.v_domain());
    (p.u.clamp(u.start(), u.end()), p.v.clamp(v.start(), v.end()))
}

/// The points of the surfaces at two (u, v) points. What is outside the domain,
/// where a surface cannot be evaluated, moves the second point by its
/// derivatives at the edge.
fn on_surfaces(
    a: &dyn Surface,
    b: &dyn Surface,
    p: Point2,
    q: Point2,
) -> Result<(Point3, Point3), String> {
    let ((pu, pv), (qu, qv)) = (clamped(a, p), clamped(b, q));
    let at = a.evaluate(pu, pv).map_err(|e| e.to_string())?;
    let there = b.derivatives(qu, qv, 1).map_err(|e| e.to_string())?;
    let along = |i, j| there.get(i, j).ok_or("no first derivative");
    let beyond =
        along(1, 0)? * ((q.u - qu) - (p.u - pu)) + along(0, 1)? * ((q.v - qv) - (p.v - pv));
    Ok((at, there.point() + beyond))
}

/// The fractions of its domain at which to sample a spline p-curve: several in
/// each span.
fn spans(record: &Curve2Record) -> Vec<f64> {
    let Curve2Record::NurbsCurve2 { knots, .. } = record else {
        return Vec::new();
    };
    let (Some(&start), Some(&end)) = (knots.values.first(), knots.values.last()) else {
        return Vec::new();
    };
    let fraction = |knot: f64| (knot - start) / (end - start);
    knots
        .values
        .windows(2)
        .flat_map(|span| parameters(fraction(span[0]), fraction(span[1])))
        .collect()
}

fn compare_paths(
    (a, p): (&dyn Surface, &dyn Curve2),
    (b, q): (&dyn Surface, &dyn Curve2),
    tolerance: Tolerance,
    extent: f64,
) -> Result<bool, String> {
    let record = |pcurve| Curve2Record::of(pcurve).ok_or("a p-curve with no record");
    let (first, second) = (record(p)?, record(q)?);
    if discriminant(&first) != discriminant(&second) || !same_range(p.domain(), q.domain()) {
        return Ok(false);
    }
    let fitted = matches!(first, Curve2Record::NurbsCurve2 { .. });
    let import = Tolerance::new(tolerance.max_entity_linear(), tolerance.angular())
        .map_err(|e| e.to_string())?;
    let at = |pcurve: &dyn Curve2, fraction: f64| {
        let range = pcurve.domain();
        let t = if fraction >= 1.0 {
            range.end()
        } else {
            range.start() + (range.end() - range.start()) * fraction
        };
        pcurve.evaluate(t).map_err(|e| e.to_string())
    };
    let fractions = parameters(0.0, 1.0)
        .chain(spans(&first))
        .chain(spans(&second));
    for fraction in fractions {
        let (here, there) = on_surfaces(a, b, at(p, fraction)?, at(q, fraction)?)?;
        let same = if fitted {
            close(here, there, import)
        } else {
            rounded(&[here], &[there], extent)
        };
        if !same {
            return Ok(false);
        }
    }
    Ok(true)
}

/// A grid over the (u, v) box round the loops of a face.
fn grid(body: &Body, face: Handle<Face>) -> Result<Vec<(f64, f64)>, String> {
    let mut at = Vec::new();
    for (_, halfedge) in body.halfedges().iter() {
        let Some(l) = halfedge.parent_loop() else {
            continue;
        };
        if body.loops().get(l).map_err(|e| e.to_string())?.face() == face
            && let Some(pcurve) = halfedge.pcurve()
        {
            let surface = surface_of(body, halfedge)?;
            let range = pcurve.domain();
            for t in parameters(range.start(), range.end()) {
                let p = pcurve.evaluate(t).map_err(|e| e.to_string())?;
                at.push(clamped(surface, p));
            }
        }
    }
    let span = |values: Vec<f64>| {
        let low = values.iter().copied().fold(f64::INFINITY, f64::min);
        let high = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        parameters(low, high).collect::<Vec<_>>()
    };
    if at.is_empty() {
        return Ok(at);
    }
    let us = span(at.iter().map(|p| p.0).collect());
    let vs = span(at.iter().map(|p| p.1).collect());
    Ok(us
        .iter()
        .flat_map(|&u| vs.iter().map(move |&v| (u, v)))
        .collect())
}

fn compare_parents(
    saved: &Body,
    loaded: &Body,
    entity: Entity,
    there: Entity,
    what: &str,
) -> Result<(), String> {
    let of = |body: &Body, e| body.parents(e).map(<[_]>::to_vec);
    check(of(saved, entity) == of(loaded, there), || {
        format!("parents of a {what}")
    })
}

/// Positions to the last bit, stored tolerances, links and parents. The
/// tolerance is not used.
pub fn compare_vertices(saved: &Body, loaded: &Body, _: Tolerance) -> Result<(), String> {
    for (a, x, b, y) in matched(saved.vertices(), loaded.vertices(), "vertex")? {
        let id = ids(saved.vertices(), a);
        check(exact(&x.position(), &y.position()), || {
            format!("position of vertex {id}")
        })?;
        check(x.tolerance() == y.tolerance(), || {
            format!("tolerance of vertex {id}")
        })?;
        let out = |body: &Body, h: Option<_>| h.map(|h| ids(body.halfedges(), h));
        check(
            out(saved, x.outgoing()) == out(loaded, y.outgoing()),
            || format!("links of vertex {id}"),
        )?;
        compare_parents(
            saved,
            loaded,
            Entity::Vertex(a),
            Entity::Vertex(b),
            "vertex",
        )?;
    }
    Ok(())
}

/// Links, parents, p-curves and the markers of collapsed sides.
pub fn compare_halfedges(saved: &Body, loaded: &Body, tolerance: Tolerance) -> Result<(), String> {
    let extent = extent(saved)?;
    for (a, x, b, y) in matched(saved.halfedges(), loaded.halfedges(), "halfedge")? {
        let id = ids(saved.halfedges(), a);
        let links = |body: &Body, h: &HalfEdge| {
            (
                ids(body.vertices(), h.origin()),
                ids(body.halfedges(), h.twin()),
                ids(body.halfedges(), h.next()),
                ids(body.halfedges(), h.prev()),
                ids(body.edges(), h.edge()),
                h.parent_loop().map(|l| ids(body.loops(), l)),
            )
        };
        check(links(saved, x) == links(loaded, y), || {
            format!("links of halfedge {id}")
        })?;
        compare_parents(
            saved,
            loaded,
            Entity::HalfEdge(a),
            Entity::HalfEdge(b),
            "halfedge",
        )?;
        let marker = |h: &HalfEdge| {
            h.collapsed_side()
                .map(|m| (Curve2Record::of(m.pcurve()), m.is_reversed()))
        };
        check(exact(&marker(x), &marker(y)), || {
            format!("marker of halfedge {id}")
        })?;
        check(x.pcurve().is_some() == y.pcurve().is_some(), || {
            format!("p-curve of halfedge {id}")
        })?;
        if let (Some(p), Some(q)) = (x.pcurve(), y.pcurve()) {
            let here = (surface_of(saved, x)?, p as &dyn Curve2);
            let there = (surface_of(loaded, y)?, q as &dyn Curve2);
            let same = compare_paths(here, there, tolerance, extent)
                .map_err(|e| format!("p-curve of halfedge {id}: {e}"))?;
            check(same, || format!("p-curve of halfedge {id}"))?;
        }
    }
    Ok(())
}

fn same_curve(a: &dyn Curve, b: &dyn Curve, extent: f64) -> Result<bool, String> {
    let record = |curve| CurveRecord::of(curve).ok_or("a curve with no record");
    let (first, second) = (record(a)?, record(b)?);
    if matches!(first, CurveRecord::NurbsCurve { .. }) {
        return Ok(exact(&first, &second));
    }
    let points = |curve: &dyn Curve| -> Result<Vec<Point3>, String> {
        let range = curve.domain();
        parameters(range.start(), range.end())
            .map(|t| curve.evaluate(t).map_err(|e| e.to_string()))
            .collect()
    };
    Ok(discriminant(&first) == discriminant(&second)
        && same_range(a.domain(), b.domain())
        && rounded(&points(a)?, &points(b)?, extent))
}

/// Curves, stored tolerances, links and parents. The tolerance is not used.
pub fn compare_edges(saved: &Body, loaded: &Body, _: Tolerance) -> Result<(), String> {
    let extent = extent(saved)?;
    for (a, x, b, y) in matched(saved.edges(), loaded.edges(), "edge")? {
        let id = ids(saved.edges(), a);
        check(
            ids(saved.halfedges(), x.halfedge()) == ids(loaded.halfedges(), y.halfedge()),
            || format!("links of edge {id}"),
        )?;
        check(x.tolerance() == y.tolerance(), || {
            format!("tolerance of edge {id}")
        })?;
        check(same_curve(x.curve(), y.curve(), extent)?, || {
            format!("curve of edge {id}")
        })?;
        compare_parents(saved, loaded, Entity::Edge(a), Entity::Edge(b), "edge")?;
    }
    Ok(())
}

fn compare_loops(saved: &Body, loaded: &Body) -> Result<(), String> {
    for (a, x, b, y) in matched(saved.loops(), loaded.loops(), "loop")? {
        let links = |body: &Body, l: &topology::Loop| {
            let boundary = match l.boundary() {
                LoopBoundary::Vertex(v) => (true, ids(body.vertices(), v)),
                LoopBoundary::HalfEdges(h) => (false, ids(body.halfedges(), h)),
            };
            (ids(body.faces(), l.face()), boundary)
        };
        check(links(saved, x) == links(loaded, y), || {
            format!("links of loop {}", ids(saved.loops(), a))
        })?;
        compare_parents(saved, loaded, Entity::Loop(a), Entity::Loop(b), "loop")?;
    }
    Ok(())
}

/// `at` is where to sample an analytic surface.
fn same_surface(
    a: &dyn Surface,
    b: &dyn Surface,
    at: &[(f64, f64)],
    extent: f64,
) -> Result<bool, String> {
    let record = |surface| SurfaceRecord::of(surface).ok_or("a surface with no record");
    let (first, second) = (record(a)?, record(b)?);
    if matches!(first, SurfaceRecord::NurbsSurface { .. }) {
        return Ok(exact(&first, &second));
    }
    let points = |surface: &dyn Surface| -> Result<Vec<Point3>, String> {
        at.iter()
            .map(|&(u, v)| surface.evaluate(u, v).map_err(|e| e.to_string()))
            .collect()
    };
    Ok(discriminant(&first) == discriminant(&second)
        && same_range(a.u_domain(), b.u_domain())
        && same_range(a.v_domain(), b.v_domain())
        && rounded(&points(a)?, &points(b)?, extent))
}

/// Surfaces, senses, links and parents. The tolerance is not used.
pub fn compare_faces(saved: &Body, loaded: &Body, _: Tolerance) -> Result<(), String> {
    let extent = extent(saved)?;
    for (a, x, b, y) in matched(saved.faces(), loaded.faces(), "face")? {
        let id = ids(saved.faces(), a);
        let links = |body: &Body, f: &Face| {
            let inner: Vec<u64> = f
                .inner_loops()
                .iter()
                .map(|&l| ids(body.loops(), l))
                .collect();
            (
                ids(body.shells(), f.shell()),
                ids(body.loops(), f.outer_loop()),
                inner,
            )
        };
        check(links(saved, x) == links(loaded, y), || {
            format!("links of face {id}")
        })?;
        check(x.same_sense() == y.same_sense(), || {
            format!("sense of face {id}")
        })?;
        let at = grid(saved, a)?;
        check(same_surface(x.surface(), y.surface(), &at, extent)?, || {
            format!("surface of face {id}")
        })?;
        compare_parents(saved, loaded, Entity::Face(a), Entity::Face(b), "face")?;
    }
    Ok(())
}

fn compare_shells(saved: &Body, loaded: &Body) -> Result<(), String> {
    for (a, x, b, y) in matched(saved.shells(), loaded.shells(), "shell")? {
        let faces = |body: &Body, s: &topology::Shell| -> Vec<u64> {
            s.faces().iter().map(|&f| ids(body.faces(), f)).collect()
        };
        check(faces(saved, x) == faces(loaded, y), || {
            format!("links of shell {}", ids(saved.shells(), a))
        })?;
        compare_parents(saved, loaded, Entity::Shell(a), Entity::Shell(b), "shell")?;
    }
    Ok(())
}

/// Loading must not give out again an ID that the saved body had given out. It
/// may be further on, where the loaded body shares its source of IDs.
fn compare_last_ids(saved: &Body, loaded: &Body) -> Result<(), String> {
    let last = |body: &Body| {
        let record = body.record().map_err(|e| e.to_string())?;
        Ok::<_, String>(record.last_id.map_or(0, |id| id.get()))
    };
    let (a, b) = (last(saved)?, last(loaded)?);
    check(b >= a, || format!("last ID: {a} and {b}"))
}

/// Area and, of a solid, volume. A sheet has no volume, and a body with no face,
/// which the shapes have shown both to be, has nothing to measure.
pub fn compare_measures(saved: &Body, loaded: &Body) -> Result<(), String> {
    if saved.faces().is_empty() {
        return Ok(());
    }
    let agree = |a: f64, b: f64| (a - b).abs() <= MEASURE_RELATIVE * a.abs().max(1.0);
    let area = |body| measure::area(body).map_err(|e| e.to_string());
    let (a, b) = (area(saved)?, area(loaded)?);
    check(agree(a, b), || format!("area: {a} and {b}"))?;
    if saved.kind() == BodyKind::Solid {
        let volume = |body| measure::volume(body).map_err(|e| e.to_string());
        let (a, b) = (volume(saved)?, volume(loaded)?);
        check(agree(a, b), || format!("volume: {a} and {b}"))?;
    }
    Ok(())
}
