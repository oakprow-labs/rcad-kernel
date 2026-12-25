# 397. A solid is the right way out if each shell's volume is positive

Status: accepted, 2026-12-24.

## Context

Task S9. Nothing found a solid that is inside out: with every face reversed it passed `validate` and `validate_geometry`. The plan decides the method (the signed volume of each shell, from M1's face integral with its error), that a volume `<=` its error is undecided, that sheets are not judged, and that every shell counts as an outer one until voids are modelled (V1). Phase 5 (P5-30) needs the signed volume of each shell from a function of its own.

Left open were how accurate the volume has to be, where it is measured from, and the names.

M1 takes the error of its quadrature from the change between two counts of points. On a rational piece with weights 1, `W`, 1 most of the way lies within about `1 / W` of the parameters, beside an end. Both counts can miss it and agree on a volume of the wrong sign. The first review of this PR found solids judged wrongly both ways at weights from 300. The second found that the remedy refused good long thin solids.

## Decision

1. `Body::signed_shell_volume(shell)` returns a `Measure`. It is `Ok` only if the volume is strictly larger than its error, and otherwise `MeasureError::ErrorNotReached` with that measure. The error is an estimate, not a certified bound. The value is for its sign only.
2. The target is an eighth of the volume found, shared equally between the faces, so it shrinks with the volume. The sign needs a margin of 1 only; the rest is for an estimate that is somewhat low. Each face starts at 4 and 8 points a piece. Then only the faces over their share are doubled, until the sum meets the target, more points cannot lower a face's error, or it has 128 points.
3. The error counts what the points miss, in two parts for each face:
   - The face and the cone from the point measured from over its loops bound a solid. For a closed surface the integral of `x_i n_j` is the volume if `i = j` and 0 otherwise. The size of what the two are off by is added. For a flat part that is missed, that is at least √6 times its volume.
   - Along each piece of a loop the steps must add up to the way from its start to its end. Being short by `d`, with steps of total length `s`, counts as a missed length of `d² / (d + s)`, times the volume of the box of point 4.
4. Both parts are taken in a box turned to fit the shell, in units of its sides. The axes come from the points farthest from a vertex of the shell, among some points of every piece that the integral looks at. The volume itself does not depend on the box. The √6 of point 3 holds along any axes and in any units, so a box that fits badly can only make a shell undecided.
5. It measures about a vertex of the shell. P-curves off their edges by less than the tolerance then do not count for more the farther the shell is from the origin. The rounding of the coordinates does grow with that distance and with the length of the shell, and the error covers it.
6. `validate_geometry` runs it last, on every shell of a solid, and reports the first bad shell in storage order.
7. Two new variants of `GeometricError`, each `#[non_exhaustive]`: `ShellInsideOut { shell, volume }` and `ShellUndecided { shell, error }`. A surface that cannot be evaluated gives `ShellUndecided` with that error.

## Rejected

- **A ray from outside.** The plan's own alternative. It needs phase 5's intersections and can hit an edge. P5-30 may keep it as a second opinion in tests.
- **New kinds of `Misfit`.** Its distance and parameter mean nothing for a shell. The author's own.
- **One variant that holds a `Result`, or three variants.** The author's own.
- **A function that returns the volumes of all shells in a list.** One shell that cannot be measured would hide the others, or need a new result type. The author's own.
- **Taking `MeasureOptions`, or a target relative to the body's size.** No target is right for every shell. The author's own.
- **Measuring about the origin of the model,** as `shell_volume` does. A plate 10 mm wide and 1e-3 mm thick, 1 m away, with p-curves off by 9e-6 mm comes out negative (`a_plate_with_slack_p_curves_is_negative_about_the_origin_of_the_model`). The author's own.
- **Doubling the points on every face, or up to 1024 points.** The author's own.
- **A larger margin than 8, and nothing else.** Wrong volumes were up to over 1e5 times their error. From the first review.
- **Closing the vector area over the whole shell.** The missed walls of a box cancel, and slack p-curves open it. Suggested in the first review, tried by the author.
- **Only the first of the two parts in point 3.** Up to 15 of 45 solids were still wrong. The author's own.
- **Counting the missed length `d` in full.** On the same 1,591 random extruded solids 246 were undecided, against 165. The author's own.
- **The moments along the axes of the model.** This PR did that at first. A long shell's length counts in every axis, and the rounding of it was charged as missed volume, so good needles were undecided. And of 2,100 random stretched solids 12 got the wrong sign, all thin columns with weights of 10,000 and more.
- **Leaving out of the moments what rounding can explain.** The second review's trial. It decides the needles, but on the same 2,100 solids 14 got the wrong sign and 44 volumes were off by more than their error: in a thin body the allowance hides real misses.
- **A box from the loops alone.** It misses a face that rises only inside its loop (`a_solid_that_is_flat_but_in_one_place_is_decided`). The author's own.
- **Points that crowd towards the ends of a piece (the tanh rule) in place of Gauss points.** It failed on thin domes of degree 16 and more with equal weights. The author's own experiment. It is the recommended next step in docs/enhancements.md, with a rule for when to use which.
- **The same two parts in the error of `volume` and the other public measures.** That changes what they return, so it is the owner's decision.

## Consequences

- `validate_geometry` refuses solids it accepted before, and through it so do `extrude_solid`, `revolve_solid` and `check_operands`. A cavity is refused until V1.
- A good solid can be undecided if a spline has weights far apart. It depends on the shape: among random solids, none up to 300 times and 1 or 2 in 60 at 1000. For a prism with a base 1000 times as long as wide it is 8 of 60 at 300, and for one 100,000 times as long 11 of 60 at 100.
- A solid with next to no thickness is undecided: blocks under 2 to 64 roundings (2^-53) of their distance from the origin plus their length, at most 7e-12 mm at 1 m. Solids between bicubic patches need up to 260. A spline needle whose parameter lines all run nearly along it needs a few billionths of its length.
- `validate_geometry` takes about 4.5 to 5 times as long on blocks, cylinders and prisms, 7 times on a sphere of one spline face and 10 to 11 times on extruded splines. On a spline face with knots in both directions the time goes with the number of cells: 18 ms for two bicubic faces of 10 by 10 spans, 0.40 s for 50 by 50 and 1.6 s for 100 by 100, against 0.05 ms before. Weights far apart multiply that by at most 273: 2.3 s was measured at 10 by 10 with weights up to 1000 on one face. That is one example: the time depends on how the weights are laid out, and another layout took 0.59 s.
- `volume` and `area` take 3 to 8 % longer. Their values are the same bit for bit.
- The error does not cover p-curves that are off their edges by less than the tolerance. They cannot turn a convex shell, but they can turn a ring thinner than about `4/3 s R / w`, for a slack `s`, a radius `R` and a width `w`.
- It does not show that shells are apart, or that a cavity is inside its outer shell. P5-47 does.

Revisit: V1, when a void's shell must be negative; in `check_way_out`, cheap.
Revisit: P5-30 gives edges that are fitted; add what lies between each p-curve and its edge to the volume or its error, with no API change.
Revisit: a real spline with weights far apart is undecided or slow; the tanh rule from 32 points on, with no API change.
Revisit: a long thin prism with uneven weights is undecided; on a plane, integrate along the short way of the loop, with no API change.
Revisit: a real model with large freeform faces is too slow to check; the options are in docs/enhancements.md, with no API change.
Revisit: the margin of 8 or the limit of 128 points is wrong for a real body; two constants. The names of the method and the variants are not cheap to change once released.

## Sources

- docs/plan.md, S9 and P5-30.
- docs/adr/0249-measure-area-on-exact-shapes.md and docs/adr/0263-volume-measured-about-model-origin.md. This PR appends an Edit paragraph to 0263.
- The divergence theorem: https://en.wikipedia.org/wiki/Divergence_theorem.
- The name of the tanh rule: S. Haber, "The Tanh Rule for Numerical Integration", SIAM J. Numer. Anal. 14(4), 1977, 668-685, https://epubs.siam.org/doi/10.1137/0714045. Only the bibliographic record was checked; nothing is taken from it.
- crates/topology/src/measure.rs (`signed_shell_volume`, `FaceIntegral`, `Extent`, `Moments`) and crates/topology/src/geometric.rs (`check_way_out`).
- crates/topology/tests/right_way_out.rs, right_way_out_boundaries.rs and right_way_out_weights.rs.
