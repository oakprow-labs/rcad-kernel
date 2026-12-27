# 460. Curved marker paths are added to a loop's area

Status: accepted, 2026-12-27.

## Context

S8 asks for the path along a collapsed side to be one more piece of the loop, of any type. Only `Line2` markers were followed; a loop with another marker was skipped and passed.

## Decision

A marker path that is a `Circle2`, `Ellipse2` or `NurbsCurve2` adds the area between it and its chord, with that curve's bound, negated if the marker is reversed. Such a loop is judged by its signed area. A loop whose markers and edges are all `Line2` keeps the exact rule. A spline area that cannot be had is `LoopTooThin`. A p-curve of a type with no record still leaves its loop skipped, and the docs say so. S8 is ticked.

## Rejected

- Replacing a marker path by its chord: it can give the wrong sign (S8's own rejection of chords, docs/plan.md).
- Refusing a loop with a p-curve of an outside type, with a new fault: it adds public API and changes what edges' p-curves already do (the author's own).

## Consequences

A badly wound body with a curved marker path, which passed before, is refused.

Revisit: if outside p-curve types must be certified or refused; add a fault to `Fault`, or a bounded area to `Curve2`, in `crates/topology/src/validate.rs`.

## Sources

docs/plan.md (S8); docs/adr/0247-arc-loops-judged-by-signed-area.md; docs/adr/0266-spline-loops-judged-by-signed-area.md; crates/topology/src/validate.rs (`winding`, `chord_area`).
