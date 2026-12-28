# 439. Refuse a loft whose sides pass through a cap, not one that passes its plane

Status: accepted, 2026-12-26.

## Context
A smooth loft through nearly coincident sections can overshoot an end section, and any loft can be given sections that double back over an end. `loft_solid` built the result also when the sides passed through their own flat cap, giving a self-crossing solid. P4-33 recorded circles of radius 1, 1.01, 1 at z = 0, 0.001, 2. There the radius is over 1 wherever z is under 0, so the side passes outside the cap and the solid is simple. With 0.99 in the middle it passes through the cap.

## Decision
- `loft_solid` checks the sides against both caps, where the caps are built (`kernel`). `construct` does not know which ends are capped.
- Refused: sides that go from more than the linear tolerance (`>`) under a cap's plane to more than that over it, all the while more than the tolerance inside the cap's outline. Kept: sides that, where they pass through the plane, are outside the outline or no more than the tolerance inside it. Between the two, either.
- Sides are cut into Bezier patches, bounded by their control points. A patch that is not inside the outline and straddles the plane by more than a sixteenth of the tolerance is cut in two, across the parameter its height changes along.
- A crossing is found in a patch inside the outline, or across edges inside it from a patch with points under to one with points over, through patches that keep to the plane.
- All layers and segments are searched as one surface, since a section in the cap's plane puts the crossing on their joint.
- A patch is clear inside only by more than the tolerance, and clear outside by any amount.
- New variants `LoftError::CrossesCap` and `LoftError::CapUndecided` (work limit of 100000 patches per side and cap, and as much again per side for the edges).
- The recorded case is still built.

## Rejected
- Refusing any side whose control net or points go past a cap's plane: it refuses good lofts, such as the recorded one. The author's own.
- Checking by sampling the surface: gives no bound. The author's own.
- Using only patches wholly inside the outline: where the two sides of a crossing fall in different patches it is missed. The author's own.
- Cutting every patch in four: on large parts the work limit ran out on good lofts. The author's own.
- Counting a part as under or over the plane only from points inside the outline: the search for such points did not end within the limit where the height and the outline run side by side. The author's own.
- Checking each face by itself: a crossing along the joint of two layers was missed. The author's own.
- Changing the interpolation or its parameterization: changes surfaces that are good today. The author's own.
- Reusing `LoftError::Cap`: it says the end section cannot be closed, and carries a `ConstructError`. The author's own.
- Putting the check in `construct`: the caps are not known there. The author's own.

## Consequences
- Some lofts that were built are refused.
- Along a curved outline the work grows as `sqrt(radius / tolerance)`. A side through the plane right at the rim of a circle is `CapUndecided` from a radius of about 10000 mm with the default tolerance.
- Other self-crossings are not looked for.
- Revisit: when phase 5 gives surface intersection; replace `crates/kernel/src/cap_crossing.rs` with a check of the faces against each other. Cheap to reverse; removing the two error variants after release would break callers. Sooner, if large round parts need it: compare concentric arcs by centre and radius in the same file.

## Sources
- The convex hull property of rational Bezier patches with positive weights, and de Casteljau subdivision (L. Piegl and W. Tiller, The NURBS Book, 2nd ed., chapters 1 and 4).
- `crates/kernel/tests/loft_cap.rs`, `crates/kernel/tests/corpus_hard_inputs.rs`.
