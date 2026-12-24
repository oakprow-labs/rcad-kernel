## PR #4 — 2026-12-11

Seams are explicit, as in OpenCascade: a full `Cylinder` has an ordinary
closed `u` domain, parameters never wrap, and a face going all the way round
has a seam edge used once from each side. Rejected: avoiding seams, as ACIS
does, which gives the lateral face two boundary loops with neither of them
the outer one, and makes every parameter-space operation handle wrapping.
Both halfedges of a seam lie on one face, so p-curves must be per halfedge.

There is no `Arc` type. An arc is a `Circle` whose domain is shorter than a
full turn, as a `Line` is a bounded segment, so code that needs to know
whether a circle is closed must look at its domain, not its type. Rejected: a
separate `Arc`, which would duplicate every method to differ only in its
domain. Cheap to reverse: an `Arc` wrapping a `Circle` can be added without
changing existing callers.

`Circle`'s parameter, and `Cylinder`'s `u`, is an angle in radians. Rejected:
arc length in mm, as `Line` uses, which makes a full turn depend on the
radius. Expensive to reverse once p-curves are written in these parameters.

A radius, arc length or height below linear tolerance is rejected at
construction, and exactly at it is accepted, as for `Line` and `Plane`.
Rejected: a minimum angle for arcs, since whether an arc's ends are distinct
points depends on its length.

Angular domains may start anywhere but cover at most one turn, checked as
`end > start + TAU`. Rejected: `length() > TAU`, where rounding rejects some
full turns, and a tolerance on the angle.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/4; explicit seam and closed u domain: crates/geometry/src/cylinder.rs:15-21 (Cylinder seam section) and docs/design.md:395-397; p-curves per halfedge: docs/design.md:260-262, with OpenCascade's p-curves named at docs/design.md:254; Circle covers arcs, domain checked at construction: crates/geometry/src/circle.rs:30-41; angular domain default TAU: crates/geometry/src/parameter_range.rs:19; full-turn check end > start + TAU: crates/geometry/src/parameter_range.rs:65-67; tolerance check at construction: crates/geometry/src/parameter_range.rs:92-93 and circle.rs:40-41. Rejected options with no source in the repo, so the author's own: ACIS-style seam avoidance (design.md:110 names ACIS only for tolerant modeling), separate Arc type, arc-length parameter, minimum angle for arcs, length() > TAU, and a tolerance on the angle.

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/4; explicit seam and closed u domain: crates/geometry/src/cylinder.rs:15-21 (Cylinder seam section) and docs/design.md:395-397; p-curves per halfedge: docs/design.md:260-262, with OpenCascade's p-curves named at docs/design.md:254; Circle covers arcs, domain checked at construction: crates/geometry/src/circle.rs:30-41; angular domain default TAU: crates/geometry/src/parameter_range.rs:19; full-turn check end > start + TAU: crates/geometry/src/parameter_range.rs:65-67; tolerance check at construction: crates/geometry/src/parameter_range.rs:92-93 and crates/geometry/src/circle.rs:40-41. Rejected options with no source in the repo, so the author's own: ACIS-style seam avoidance (design.md:110 names ACIS only for tolerant modeling), separate Arc type, arc-length parameter, minimum angle for arcs, length() > TAU, and a tolerance on the angle.
