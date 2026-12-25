# 402. Lofted bodies take loft sections and always face out

Status: accepted, 2026-12-25.

## Context

P4-28 makes bodies from sections: one side face per segment, with flat caps or none, and a layer for each pair of sections when the loft is ruled. The surfaces come from `loft_sections` and the body from `build_layered`. docs/plan.md gives the oracles and the planarity boundary, but no names, no rule for which way is out, and nothing on a loft that crosses itself. Sharp sections and point ends are P4-29. This is the whole task.

## Decision

- **Two functions, `loft_solid` and `loft_sheet`,** as for extrusions. Both take the sections, `LoftBodyOptions`, the tolerance and the ID source, and return a `LayeredBody`.
- **Ruled is degree 1 across the sections,** with `LoftBodyOptions::ruled()` as its short form. Every section between the ends is then marked sharp before the fit, so there is one layer per pair and no face has a crease inside.
- **Sections are `LoftSection`s.** Sharp ones and points are refused by name (`SharpSection`, `PointSection`) until P4-29, which can accept them without a new function. `LoftSection` gets two readers for this, `segments()` and `is_sharp()`. It has no holes, so a loft with holes cannot be asked for.
- **Sections are lined up with `line_up_sections` by default.** `LoftBodyOptions::line_up` can turn that off. The report's index is the position of the segment in the first section, which lining up never changes. A caller who wants to know what was changed calls `line_up_sections` first.
- **`LoftBodyOptions` is not `Copy`,** so that it can later hold a list, such as the tangents at the ends.
- **An edge between two sides is the start of the later side,** and `validate_geometry` confirms the earlier one. The ring edges are the sections' curves after they were made compatible.
- **Normals always point out,** whichever end comes first and whichever way round the sections go. The sign of the volume between the sides decides, and `Body::invert` turns the body if needed, keeping every ID. Each end is closed for this by the cone from its first corner, which for a flat section is the cap. So a sheet follows the same rule, also with ends that are not flat.
- **A volume, less its error, under the area of the sides times the linear tolerance is `NoInside`,** for a solid and a sheet. This is the rule that `Profile` has for area and perimeter.
- **A crease inside a side, at the angular tolerance or more (`>=`), is `Crease`.** It is not cut by itself. The documentation says where creases come from and when a cut helps: each section needs the same weight at its start and at every cut.
- **Smooth lofts of three or more circles are refused with `Crease` unless their arcs meet at the same parameters.** The fit is in weighted coordinates (PR 238), where a circle has a corner at each joint of two arcs, so the surface really has a crease if the joints differ. Lining up moves them apart if the circles start in different directions, and also if their planes are tilted to each other. The way out is starts that match, taken `as_given`; a ruled loft has no such crease.
- **At a knot line the crease limit is raised to 64 roundings of the largest coordinate over the shortest leg** of the control net in the two spans that meet there, if that is more. Legs under a hundredth of the linear tolerance (`<`) do not count. Without this, circles 1 km away show about 5e-11 rad, and a start that was moved to just beside a joint leaves a short span whose ends look creased.
- **The closing joint of a section of one curve is judged the same way,** by its two control legs, when lining up decides whether its start may move. Without this, a circle far from the origin keeps its start and the loft twists with no error. The rule and what was rejected are in the edit to [PR 236](0236-loft-sections-lined-up-by-exact-twist.md).
- **A cap's plane and its limit are those of `Profile`:** a control point a tenth of the linear tolerance or more (`>=`) from the plane is `Cap` with `NotPlanar`. A sheet has no such limit.
- **Refused by name, all below the linear tolerance (`<`):** a segment that stays at one point (`ShortSegment`), a corner that does not move across a layer (`CornersMeet`), and a last section that is the first one again (`EndsCoincide`), which would be a ring. Open sections are `OpenSections`.
- **A loft that crosses itself or folds back is built.** The documentation says so.
- **`line_up_sections` starts a section of one curve at a knot next to the nearest point.** The rule and what was rejected for it are in the edit to [PR 236](0236-loft-sections-lined-up-by-exact-twist.md).

## Rejected

All are the author's own; no source gives them.

- `ruled_solid` and `ruled_sheet`, four functions where one setting does it; a `ruled` flag, which could contradict the degree; and putting the setting in `LoftOptions` of `construct`, which has no bodies.
- Sections as `Profile`s: sections between the ends and those of a sheet need not be flat, and a `Profile` turns each loop by its own normal. As lists of curves: P4-29 would need new functions. As typed lines and circles: the sides are splines either way (PR 211).
- `LineUpOptions` and `LoftOptions` as two parameters, which leaves no room for a third.
- For the front of a sheet, the right-hand rule about the first section. Turning the sections round would turn the sheet over, and a solid and a sheet of the same sections would disagree.
- Telling the outside from one point or one section, which goes wrong where a loft bends back.
- Refusing a layer with a volume of the other sign. A cup, whose wall goes down inside, is a valid loft that does that.
- Cutting every section by itself at a crease. The report would name segments that the caller did not give, and circles cannot be cut at any place.
- Making the weights of circles smooth before the fit, so that they can start anywhere. It raises their degree from 2 to 4 and changes what `loft_sections` returns. It is an option in docs/enhancements.md, not tried.
- Taking sections as given by default. Polygons that start at different corners would then twist.
- The angular tolerance alone for creases, which refuses smooth circles far from the origin. One raised limit for the whole side, from its shortest leg: one short leg then hides a crease anywhere in the side.
- Letting a ring-shaped loft through as a solid with two caps on top of each other.

## Consequences

- The refusals can be lifted later without breaking a caller.
- docs/enhancements.md has the limits: lofts that cross themselves or end on their own first section with the corners moved round, open sections, flat sheets, smooth joints that sections pass at different speeds, circles that start apart, and creases beside very short legs.
- A crease beside a leg of 1e-4 mm that is 1 km from the origin is let through up to 1.4e-4 rad, and beside the shortest leg that counts up to 0.14 rad. A corner beside a leg so short that the normal there is undefined is not seen.
- A section with a real crease at its closing joint, more than rounding can cause, keeps its start, and its side twists by as much as the starts differ. The one case that is not told from a crease: a circle started a rounding length from one of its own knots has a closing leg under a hundredth of the linear tolerance, which is not counted, so its start is kept and the loft twists with no error. Counting it would let a real corner on a short leg through, as `a_leg_under_a_hundredth_of_the_linear_tolerance_allows_no_rounding` pins. In docs/enhancements.md.
- A section of one curve keeps a gap smaller than the linear tolerance at its seam. Within rounding of the tolerance the solid can fail its last check, with `Invalid`.
- The tangents at the ends (`loft_with_ends`) are not offered for bodies yet.

Revisit: the front of a flat sheet, if a caller needs one; `is_inside_out` in `loft.rs`. Cheap: accepting more breaks no caller.

Revisit: the factor of 64 and the hundredth, if a smooth loft far away is refused or a real crease is missed; `CREASE_ROUNDOFFS` and `SHORTEST_LEG` in `loft.rs`, with `JOINT_ROUNDOFFS` and `SHORTEST_LEG` in `smooth.rs`. Allowing more is cheap. Allowing less refuses more, which can break callers.

Revisit: circles that start apart, if callers often meet `Crease` with them; smooth weights in `make_compatible` or `loft_sections`. It breaks no caller of the bodies, but changes the surfaces of lofts that are built today.

Revisit: lofts that cross themselves, when a check for that exists (S3 in docs/plan.md). Not cheap after a release: refusing what was built breaks callers.

Revisit: cutting at creases automatically, if callers often meet `Crease`; `fit` in `loft.rs`. It needs a map from the new segments to the given ones.

## Sources

Lines are as of [7b851d9](https://github.com/oakprow-labs/rcad-kernel/tree/7b851d9), the commit this branch started from.

- docs/plan.md:1542-1553 (P4-28) and 1555-1562 (P4-29); docs/design.md:557-561 (no crease inside a face).
- [PR 211](0211-ruled-surfaces-are-always-splines.md) (sides are always splines); [PR 236](0236-loft-sections-lined-up-by-exact-twist.md) (lining up); [PR 238](0238-loft-interpolates-in-weighted-coordinates.md) (the fit); [PR 243](0243-loft-match-points-are-segment-parameters.md) (cutting sections).
- [PR 350](0350-one-builder-for-layered-bodies.md), [PR 356](0356-layered-sheets-by-second-constructor.md) and [PR 357](0357-layers-added-one-at-a-time.md) (the builder); [PR 384](0384-extrude-with-one-function-for-solids-and-one-for-sheets.md) (the form of the functions and errors).
- crates/construct/src/loft.rs:224 (`loft_sections`); crates/construct/src/sections.rs:141 (`line_up_sections`); crates/construct/src/sections/smooth.rs:200 (`line_up_start`); crates/construct/src/sections/split.rs:115 (`split_sections_at`); crates/construct/src/compatible.rs:156 (equal end weights) and 258 (`KnotAtEnd`); crates/construct/src/profile.rs:23 (`PLANARITY_FRACTION`) and 238 (`AreaTooSmall`); crates/nurbs/src/crease.rs:224 (`find_surface_creases`); crates/kernel/src/layered.rs:335 (`build_layered`) and 301 (`invert`).
- Tests: crates/kernel/tests/loft.rs, crates/kernel/tests/loft_boundaries.rs, crates/construct/tests/line_up_smooth.rs and crates/construct/tests/line_up_smooth_boundaries.rs.
- No other kernel was consulted.

Edit (2026-12-25): PR #408. `SharpSection` and `PointSection` now refuse only a sharp first or last section and a point that is not the last section; a sharp section between the ends and a point at the last section are built. A point at the first section is still refused until the second part of P4-29.

Edit (2026-12-25): PR #PRNUM. `PointSection` is now returned only for a point between the ends of the loft: the first section may be a point as well as the last. A point at the first section and a point at each end are built.
