## PR #11 — 2026-12-11

A p-curve shares its edge curve's parameter: equal domains, and the same point
within tolerance at every `t`. Both halfedges' p-curves therefore run the way
the edge's curve does. Rejected: independent parameters, as OpenCascade allows
with a flag on the edge, where matching a point on an edge to its faces needs
a search. The cost is that p-curves of free-form intersections must be fitted
to the 3D parameter. Expensive to reverse once operators rely on it.

`Line2` keeps its velocity as given. Rejected: normalizing it, as `Line` does,
which breaks the shared parameter and mixes units where `u` is an angle.

`Circle2` has an explicit winding. Rejected: always counter-clockwise, which
cannot share a parameter with a circle on a plane facing against its axis.

Parameter-space shapes take no tolerance. Rejected: the linear tolerance,
which is a length in model space.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/11; docs/design.md:260-262 (a p-curve shares its edge curve's parameter); crates/geometry/src/curve2.rs:8-9 (same rule in the trait doc); crates/topology/src/entities.rs:36-39 (the halfedge's p-curve field); crates/geometry/src/line2.rs:4-6 (velocity not normalized); crates/geometry/src/circle2.rs:11 (the Winding enum) and :69-72 (winding passed to new); crates/geometry/src/parameter_space.rs:5-7 (no tolerance applies). The rejected alternatives are the author's own, no source: the OpenCascade-style edge flag, normalizing Line2, always-counter-clockwise Circle2, and a linear tolerance on parameter space. docs/design.md:254-255 names OpenCascade for p-curves only.
