## PR #337 — 2026-12-19

P5-18, cone, sphere and torus faces. Chosen: `locate_in_face` takes the foot from the `nearest_point` of each surface (crates/geometry/src/nearest_point.rs, Cone, Sphere and Torus impls from #336), then applies the plane and cylinder rules unchanged (decisions/PR-335.md). Distance to the boundary is in 3D, the vertex first, then the edge, each strictly `<` the widened tolerance. Inside is ray-crossing parity in (u, v) over all loops.

- **Poles and apexes.** Where `nearest_point` gives `AmbiguousNearest` (the axis, the centre, the tube-centre circle), the point is `Outside` unless a vertex or an edge is near it, as for the cylinder (locate.rs:125 before this PR). A face reaching a pole or apex is on a point there only as a vertex. Marker loops stay unjudged until P4-18 (enhancements.md).
- **Flattening speed.** It is the largest step in space per unit of u or v over the face's domain: the cone's larger end radius or 1/cos of the half-angle, the sphere's radius, the torus's R+r. Safe because u and v are orthogonal on all three.

Rejected (author's own): a hole or pole special case in `locate`; a new error variant for ambiguity; searching the cone's other nappe.

Revisit: if GP wants an axis point on a cone near its apex to be judged by the apex vertex, one branch in `foot_on_surface` plus tests.

Sources: crates/geometry/src/{cone,sphere,torus}.rs, nearest_point.rs, decisions/PR-335.md and PR-336.md, docs/enhancements.md.

Edit (2026-12-23): loops with a collapsed-side marker are judged since PR #365: the step across the collapsed side counts as part of the loop.
