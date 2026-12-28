# 424. A path's frame goes round a step whose ends do not fix the turn

Status: accepted, 2026-12-26.

## Context

A double-reflection step reflects the frame in the plane square to the chord, then in the plane square to the difference of the new tangent and the reflected old one (the second mirror). It is exact in a plane and on a sphere for any step length, as long as both mirrors have a direction. To a parameter just past a sample, across breaks a few ulps apart, or where the path comes back to a sample, the chord is zero or rounding. Where the chord is square to the sum of the tangents, the second mirror is rounding, however long the chord. Both turned `x` by up to radians. The two ends then do not say how far the frame turns, so no rule that looks only at them can be right on every path.

## Decision

- A step has a direction when its chord, and its chord times the length of its second mirror, are longer (`>`) than the linear tolerance. This is how a step that is only rounding is recognised. An end that is off by some distance turns the frame by up to four times that distance over the product, so a step with a direction is good to four times the rounding of a point over the tolerance.
- A step is firm when it has a direction and its second mirror is longer (`>`) than 0.1, of at most 2.
- The sampling halves a step that is not firm. It accepts one only if the points at its end and at both probes are within (`<=`) the linear tolerance of its start.
- `frame_at` takes the step from the sample before if it is firm. If not, it compares four ways: that step, the step from the sample after, and the two steps through each of the two probes between the sample before and the parameter. Of the ways whose steps have a direction, the one with the longest second mirror wins, the shorter of a probe's two counting, and the first on a tie.
- Where no way has a direction, the frame takes the smallest rotation from the tangent of the sample before to the new one, however long the chord. Where the length of the sum of the two tangents is at most (`<=`) the angular tolerance, the tangents are reversed and `x` stays.
- A chord without a direction is still used where it lies along the sum of the tangents: the tangent of the angle between them is below (`<`) the length of the tangents' difference. That difference must be at most (`<=`) 0.1, or the chord longer (`>`) than 1000 times the machine epsilon times the largest coordinate of the point it goes to. The farther apart the tangents are, the more often a chord that is only rounding lies along them by chance, and the more it twists the frame.
- The public `double_reflection` is unchanged. Its documentation now says when a single step can turn `x` by any angle.

## Rejected

- Using every chord along the sum of the tangents, however short (an earlier version of this branch). Where a plane spline goes round a corner between knots a few ulps apart, a chord of 1e-16 to 1e-14 mm passed by chance, and every later frame was up to 1.2 rad off.
- Asking a chord longer than its rounding of every step, however close the tangents (the author's own). It makes corners taken in small steps right to 1e-4 rad. But at 1 km the frames of 117 of 400 helices moved, by up to 7e-6 rad, and one plane curve and one plane spline of 400 each had a frame go from under 1e-6 rad off to over.
- Taking the step from the sample before whenever no way is firm (an earlier version of this branch). Its second mirror can be only rounding while another way has one of 0.004 to 0.09. Closed plane figures and curves on a sphere were then up to 3 rad off.
- Starting the comparison at the length of that step's own mirror, but only where its chord is longer than the tolerance (the review of this branch). A plane figure that is back at a sample, with the tangent reversed and one other way with a mirror of 0.004, stayed 2.5 rad off.
- A fixed least mirror of 1e-3 or less, whatever the chord (the author's own). Next to a cusp the chords are near the tolerance, and from 10 m out their rounding turned frames of plane cusps that were right.
- The product of chord and mirror alone, without a limit on the chord (the author's own). Paths with details near the tolerance took up to twice the samples at 1 km, and more frames there that were right became wrong.
- The smallest rotation for every step with a short second mirror (an earlier version of this branch). It is right only in a plane. On spirals and Viviani's curve on a sphere it turned frames that were right by up to 3.1 rad.
- Going through the point farthest from the sample (an earlier version of this branch). A far point can still have a short second mirror.
- Seven points at eighths of the way (the review of this branch). In the random comparison the sample after and the two probes already in use left no wrong frame on plane, sphere and space curves without a cusp or a bend under 1e-4 mm.
- Only the sample after, without the probes (the author's own). Figures of eight passed about eight times were then up to 2.9 rad off.
- Changing what the public `double_reflection` returns (an earlier version of this branch). It changes behaviour for callers and cannot be right from two ends alone.
- Replacing every chord within the tolerance (the author's own). The smallest rotation is less accurate than the double reflection, and the helix of radius 1e-3 went from 1024 steps to 2048.
- Trusting every short chord that is well above the rounding of the coordinates, not only one along the tangents, or every one that turns the frame only a little (the author's own). It keeps cusps near the origin right, but plane cusps from 100 mm out, right before, became wrong.
- Making the old `x` square to the new tangent (option 1 of the entry "A rotation-minimising frame just past a sample can be turned" in docs/enhancements.md, which this change removes). It agrees with the smallest rotation to second order only, and replaces every short chord.
- Returning the sample's frame for a parameter within a few ulps of it (option 2 of the same entry). It leaves longer noisy chords, and steps between samples ulps apart.

## Consequences

- Of 22,455 random paths without a cusp, a retraced stretch or a bend under 1e-4 mm, those with a wrong frame went from 20,952 to 23. Of these, 21 are coils of about 1e-4 mm radius, wrong before too. Two are splines with nearly equal knots that hold a much tighter bend; one of them was just inside the bound before (9.6e-7 rad) and is now 7.4e-6 rad off. This was counted before the condition on chords along the tangents was added, which left every frame of 11,200 other ordinary paths the same bit for bit.
- The frames of a plane path are right but for rounding, also after a cusp or a bend tighter than the tolerance. After such a bend the worst of 400 random paths at each place was 3e-10 rad off at the origin, 9e-6 at 100 mm, 5e-4 at 10 m and 1.2e-3 at 1 km. There are two exceptions. Where the tangent is reversed from one sample to the next within the tolerance, `x` stays, where in the plane it would turn half round; if it is reversed but for rounding, `x` can end on either side. And between knots a few ulps apart, each step between tangents at most 0.1 apart can turn every later frame by up to 0.01 rad; the worst measured was 1.5e-2 rad, against 3 rad before.
- On any other path, what happens inside the linear tolerance is not followed. After a cusp, or a bend tighter than the tolerance, every later frame is off, by any angle where the bend is all but a cusp, and it can be far worse than before, or better. After a bend of radius 5e-8 mm it is 1.1e-2 rad (3.5e-3 before), after one of 5e-12 mm 1.0 rad (0.38 before). Of 2000 random bends of radius 1e-14 to 1e-5 mm, 1002 leave the frames off by over 0.1 rad (936 before); 449 are more than three times worse and 239 more than three times better. After a cusp on a sphere the frames of 1600 random paths were off by up to 0.94 rad, the most where the path goes back almost along itself: 27 by over 0.04 rad (148 before, none of them at the origin or 100 mm from it), and 109 paths had a frame that was right before. The review's own run, from other seeds, found up to 2.39 rad at the origin and 2.06 rad at 10 m, one path at the origin going from 1.2e-3 to 1.36 rad, and of 4000 cusps at the origin 45 over 0.04 rad and 16 over 0.1, none over 0.04 before (docs/enhancements.md).
- Some paths get more samples. A closed curve over four whole periods was accepted in four steps, each ending where it began, with frames up to 3.1 rad off. In 500 random closed curves the 127 of this kind went from 635 samples to 985,880, and the others kept their counts. At 1 km rounding alone fails the estimate of a short step, so one halving there can lead to many more: a plane curve with a bend of 1.7e-5 mm went from 5 samples to 44,936, and its frames from 9e-12 to 1.5e-6 rad off (measured in the review of this branch). Helices, splines and polynomials keep their counts.
- A path that was accepted before can now be refused with `FrameError::TooManySteps`. In the review of this branch it was 2 of about 90 random curves on a sphere at 1 km, both with a bend of radius under 1e-8 mm. The frames of the one followed up were wrong before (1.3 rad in the median).

Revisit: a path in use needs more than twenty times the rounding of an ordinary step ruled out, or gets too many samples; change `SHORT_MIRROR` in crates/construct/src/path_frames.rs. Cheap, with no name or format change, but frames move in their last bits.

Revisit: a spline with a corner between knots a few ulps apart is met in use, and 0.01 rad for a step is too much; drop the exception for close tangents (`CLOSE_TANGENTS` in crates/construct/src/frames.rs). Cheap, with no name or format change, but some frames far from the origin move by up to about 1e-5 rad.

Revisit: a sweep along a path with a cusp or a bend under the tolerance is wanted; halve the steps inside the tolerance by an estimate from the tangents alone, or step across the cusp from samples farther off, in `accept_step` and `carried_frames`. No name or format change.

## Sources

- Wang, Juttler, Zheng and Liu, Computation of rotation minimizing frames, ACM Transactions on Graphics 27 (2008).
- docs/adr/0182-adaptive-frame-sampling-with-two-probes.md.
- `carry`, `is_along`, `mirror_length` and `double_reflection` in crates/construct/src/frames.rs; `accept_step` and `carried_from` in crates/construct/src/path_frames.rs.
- crates/construct/tests/path_frames_steps.rs, path_frames_sphere.rs, path_frames_returning.rs, path_frames_rounding.rs and sweep_rounding.rs.
- The limits of 0.1 and 1000 for a chord along the tangents: the review of this branch.
