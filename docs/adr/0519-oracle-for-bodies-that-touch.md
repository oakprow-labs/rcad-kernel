# 519. The oracle for touching bodies works on upright prisms and refuses near misses

Status: accepted, 2027-01-01.

## Context

P5-41 answers bodies that touch along a line or at a point. Its tests need the volume of each result, and whether the result is a body at all, from something that shares no code with the kernel. Later parts need gaps of half a tolerance, at tolerances down to 1e-5.

## Decision

- `test_bodies::touching` takes discs and simple polygons, each times a range of heights, with their unions, intersections and differences.
- A volume is the area of each cross-section times its height. The area is the integral round the boundary, of segments and arcs in closed form.
- That integral is taken with coordinates from a point of the scene: its first corner, or its first crossing where it has no polygon. Any point of the scene would do.
- Whether a result is a body is asked at every corner of a polygon and every point where two sides or circles meet. A small circle about the point is cut by the curves through it, at angles known in closed form. Its radius is at most 1e-4 and at most half the way to the nearest other curve. Solid and empty must each be one part, across each two neighbouring heights.
- The oracle finds those points itself. A scene does not tell it where the touch is.
- What is within 1e-11 is the same. A corner or crossing and a side or circle, two heights, two circles, or a circle and where it would touch, that are further than that and nearer than 1e-6, are refused by a panic. Heights that drift apart in steps, each within 1e-11 of the next, are refused once one is over 1e-11 from the first.
- A crossing within 5e-7 of a corner or of a crossing found before is that point. That is half of the 1e-6 from which a curve counts as clear of a point. A curve through the crossing is then always nearer to the point kept than that, so it is taken to hold the point or the scene is refused. Two crossings of the same two curves are further apart than 5e-7, as curves that overlap by less than 1e-6 are refused. Two corners are one only within 1e-11.
- A point where two curves meet is left out only where a side ends before it, or where it is one with a point found before. If rounding puts a point that is kept over 1e-11 from one of its own circles, the scene is refused.
- The ends of pieces along one side or circle are one within 1e-11 as a length, not as a fraction of the side or an angle.
- Two pieces of boundary are one if their middles are within 1e-9. The same piece on two curves can be off by a few times 1e-11, and different pieces are off by a good part of 1e-6.
- At a point, two sides are one curve if both ends of one are within 1e-11 of the line of the other, whatever the angle between them. Two circles are one if their centres and radii differ by 1e-11 or less in all. The longest is taken first, so that a short side never stands for two long ones that part further on.
- Whether it is a body is refused for a circle through the point with a radius under 100 times or over 1e7 times that of the small circle. Under the first, two circles could cross twice inside the small circle.
- Where two curves through a point are not one, the small circle must pass between them further from each than twice their offset at the point plus the rounding of the coordinates. Otherwise whether it is a body is refused.
- The volume error is stated by the faces and edges it counts on, not as one number: see Consequences.
- The sweep records today's refusals by name, so each later part changes the scenes it answers.

## Rejected

- "A touch means the union is refused": it gets a drum inside a drum, and a block against the hole of a plate, wrong (the author's own).
- Taking features within 1e-8 as the same: walls that far apart gave wrong volumes and wrong answers (the author's own, found by random scenes).
- One bound of 1e-11 for points, pieces and angles alike: a piece that two curves share was counted twice, and two sides of 0.5 or less along one line left an empty sliver between them (the author's own, found in review).
- Telling crossings apart at 1e-11, as corners are: two sides on one line that cross a circle at a small angle then give two points, and the boundary is left open between them. The error grew with the width of the scene, up to 4.4e-6 in volume for a step 100 mm across and 64 mm high (the author's own, found in review).
- Taking crossings within 1e-6 as one point, the same distance from which a curve counts as clear: with two crossings 1e-6 apart, rounding let one be dropped while its curve passed as clear of the other. The volume was then wrong by 8e-6 with no sign of it (the author's own, found in review).
- Comparing the ends of pieces as a fraction of the side: on a side 50 long that took ends 5e-10 apart as one, and a volume was off by 8e-7 (the author's own, found by checking each pair of bounds).
- Taking the sides through a point in the order they are listed: whether a scene was a body then depended on that order (the author's own, found in the same check).
- Keeping the openings between such crossings and only stating the error by width: it was over what the sweep allows, and the numbers held only for the scenes measured (offered in review).
- Stating the volume error as the largest one measured, 2e-7: three boxes that are nearly copies of each other, each off to the same side everywhere, are off by 3.5e-7 (the author's own, found in review).
- Stating it as 1e-11 times the area of the walls and level faces taken as others: where two walls end up to about 1e-11 apart, the boundary is open there, and that counts by the width of the scene and not by the area of the walls (offered in review).
- Measuring a touch of two circles a second time before it is kept: a gap of 1e-11 can round to either side of the bound, and the touch was then lost with no sign of it (the author's own, found in review).
- Taking the area about the origin: 1000 mm out the products of coordinates round to far more than the coordinates do (the author's own, found in review).
- Lowering what is the same to what rounding leaves, and refusing all above it: the bound would depend on how far out the scene is (the author's own).
- A probe circle of one size: it reads two features nearer than its radius as touching (the author's own).
- Limiting the small circle by the distance to other points as well, to answer for drums under 0.01 mm: no part needs them (the author's own).
- Points only where curves cross: a corner where a side runs straight on is then missed, and a shared side is counted twice (the author's own, found in review).
- Only stating that a small probe circle can misread a touch that is off by less than 1e-11: the answer would be wrong with no sign of it (the author's own).
- Computing scenes with features between 1e-11 and 1e-6 apart: every comparison would need its own tolerance, for scenes no part needs (the author's own).
- Volumes by inclusion and exclusion over lens and segment formulas: a plate with a hole against a block needs the area that three shapes share (the author's own).
- Volumes by sampling points: too coarse to tell an error of the size of the tolerance (the author's own).
- Taking the expected answers from the kernel's own measure of its results: it would share the fault it looks for (the author's own).

## Consequences

- Only upright prisms: a drum lying down or leaning has no oracle here. A scene is turned as a whole.
- A gap under 1e-6 cannot be asked, so a tolerance under 2e-6 has no half-tolerance case here.
- Some scenes with a wider gap are refused too, where two of their crossings are nearer than 1e-6 to each other's curves: a drum 5e-6 past a sharp corner, for example.
- Contact along a straight level line is seen only where the sides of the cross-sections meet, and along a level circle not at all.
- Drums under 0.01 mm in radius, small features far from the origin, and two curves that part very slowly are refused for the question of a body even though the volume is computed.
- Volumes are off by what is taken as the same, up to 1e-11 for each face, each end of a side and each height that is taken as another, and by what rounding moves the sides, which grows with the distance from the origin and is far less. With coordinates up to 1000 mm a volume is off by at most 2e-11 times the sum of the area of every face of every prism and, for every upright edge and every line where two walls cross or touch, its height times the greatest distance between two points of a cross-section of the whole scene.
  - The faces count because coinciding walls or level faces are at most 2e-11 apart. The edges count because the ends of pieces that meet at a point are at most about 1.4e-11 off it, and the integral takes that gap times the distance across the scene.
  - For two boxes of 100 by 100 by 64 mm this is 3.3e-6, where the most that was measured is 2.8e-7. At a tenth of the size it is a hundredth of that. A test that needs a large scene to better than this has to work out its own error.
- Revisit: a later part needs walls that lean, a smaller gap, or one of the refused scenes; add the cut of the probe circle by the new cross-sections, or lower `NEAR` with the probe's bounds, in `touching.rs`. It is test code, so changing it is cheap.

## Sources

- docs/plan.md, P5-41.
- crates/test-bodies/src/touching.rs.
- crates/test-bodies/tests/touching.rs.
- crates/kernel/src/assemble/tests/tangent_oracle.rs.
