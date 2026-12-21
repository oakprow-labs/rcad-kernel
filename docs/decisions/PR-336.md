## PR #336 — 2026-12-19

Nearest point on cone, sphere and torus (P5-4, second half). Chosen: inherent `nearest_point(p, tolerance)` methods returning `SurfaceNearest`, as PR #258 did (docs/decisions/PR-258.md:3, nearest_point.rs `Cylinder`). Every convention is as P5-4's:
- Clamping and angles shifted by whole turns: nearest_point.rs `clamp`, `shift_into`, `best_angle`.
- `<=` ambiguity at the axis, centre or tube-centre circle: PR-258.md:7, `nearest_on_circle`.
- Seam tie goes to the foot, then the start: `best_angle`.

Method, derived from first principles, no source:
- For a rotational surface with a positive radius at every height, the best angle does not depend on the height. The cone's section radius, the sphere's cos v and the torus's `R + r*cos v` (kept above the tolerance by torus.rs `Torus::new`, rule 5) all qualify.
- So u comes from the unit circle (`nearest_on_circle` reused). The second parameter is then a one-dimensional problem. The cone is a closed-form clamp. The sphere and torus are nearest on a meridian circle, again reusing `nearest_on_circle`.
- This is exact for patches, and no new search code was needed.

Rejected, all the author's own:
- A grid or Newton search.
- A trait method (PR-258.md:3).
- A new error variant for the tube-centre circle.
- Treating the sphere's axis as always ambiguous. The pole is a single point, and cone.rs and sphere.rs already define "undefined normal" as radius `<=` tolerance.
- Searching both nappes of the cone.

Revisit:
- The sphere's axis rule would go to always-ambiguous if GP wants strictly P5-4's cylinder behaviour. That is one branch in `Sphere::nearest_point` plus tests.
- The cone sliver past the apex is in enhancements.md, option 2.
- `<=` vs `<` follows PR-258.md:8-9 and stays one comparison each.

Sources: docs/plan.md P5-4 (line 1672), crates/geometry/src/cone.rs:87-140 (PastApex rule, slope), sphere.rs:74-115, torus.rs:82-117, docs/enhancements.md (the #335 entry, now narrowed).
