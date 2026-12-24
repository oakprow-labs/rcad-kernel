## PR #69 — 2026-12-12

Task 19, the audit of `f64` comparisons in `geometry` and `topology`. Task 15's line: orientation and vertex coincidence are exact; extent, parallel-axes, vanishing-derivative and undefined-normal checks are tolerant. Nothing needed to move. `orient2d` and `orient3d` have no caller in either crate yet (task 20 is the first), and the only coincidence decision, `Point3::coincides_with`, is already exact.

**Exact predicate (3 sites that decide).**

| Where | Decides | Why |
|---|---|---|
| geometry/src/vector.rs:45 | two points coincide | Delegates to `numeric::coincident`. The one decision point. |
| geometry/src/line.rs:62 | `Line::between` rejects coincident ends | Calls `coincides_with`; agrees with `validate()` (PR #67). |
| topology/src/validate.rs:357, 360, 367 | vertex coincidence and its transitivity | Calls `coincides_with`. The grid in `candidate_pairs` (:433, :456) only narrows which pairs get asked and decides nothing. |

**Tolerant modeling (4 rules, 8 sites).** Each compares a value that is already rounded, or a length with no coordinates behind it, so no exact predicate applies. Rejected for all: exactness behind `Tolerance`, as in PR #54.

| Where | Decides | Why tolerant |
|---|---|---|
| geometry/src/parameter_range.rs:93 (`check_extent`), called from plane.rs:26-27, cylinder.rs:42, circle.rs:39-40 | a range or radius is zero within linear tolerance | A parameter range or arc length is not a pair of model points; the arc length `radius * length` is rounded before it is seen. PR #51 keeps extent tolerant. |
| geometry/src/frame.rs:34 | axes parallel within angular tolerance | An angle from `atan2`, which is not exact; PR #54 keeps it tolerant. |
| geometry/src/side.rs:73 | a derivative vanishes, so the tangent comes from a higher one | Magnitude against linear tolerance of a transcendental result (PR #64). |
| geometry/src/normal_rule.rs:95 | normal undefined | Magnitude test against a relative tolerance (PR #64), with `<=`. |

**Exact `f64` by construction (9 sites).** They compare two stored values or a constructed one against its source, with no rounding step and no tolerance in the question.
- parameter_range.rs:33 (`start < end`), :62 and :67 (full-turn; PR #44 bounds the angles so `start + TAU` is accurate), :80 (`contains` for parameter in domain, exact on purpose per its doc).
- side.rs:19 (`u == domain.end()`, picks the side at the end).
- circle.rs:124 (`u <= end`, selects bounding-box extrema; a misplaced one at an end is already covered by the end points).
- circle2.rs:71 (reads the winding back from the `quarter` that `new` built).
- parameter_space.rs:73 (`!= ZERO`) and vector.rs:91 (`largest == 0.0`): zero vector has no direction.

**Guards, not decisions (grouped by reason).**
- Not NaN or infinite, so later arithmetic means something: `is_finite` at bounding_box.rs:14, circle.rs:34, circle2.rs:42, frame.rs:26, line.rs:51 and :56, line2.rs:23, parameter_range.rs:33, parameter_space.rs:29-34 and :73, vector.rs:32 and :50, normal_rule.rs:24 and :92; the `.finite()` overflow checks in cylinder.rs:103-104 and circle.rs; topology euler.rs:65 and :152, validate.rs:346.
- No direction from a zero or non-finite vector (NaN length after scaling): vector.rs:110, parameter_space.rs:65 and :73, circle2.rs:45, line2.rs:26. No tolerance, by `normalized`'s contract.
- Sign and range of an input: circle.rs:34 (`radius < 0.0`), normal_rule.rs:24 and :92 (`> 0.0`), derivatives.rs:11 and :136 (order caps, integers).
- Bookkeeping, no geometric meaning: min and max for box corners (bounding_box.rs:49, :53), running maxima and grid indices (normal_rule.rs:49, :58, :61, :71), scale by the largest component (vector.rs:90 and :104, parameter_space.rs:60).

**Not `f64`.** Handle, index and count comparisons in topology (euler.rs, handle.rs, arena.rs, validate.rs, including the Euler-Poincare integer check at validate.rs:286) decide structure, not geometry.

Totals: 3 exact predicate, 4 tolerant rules (8 sites), 9 exact by construction, about 30 guards and bookkeeping sites. Fixes made: none, so no new tests.

Edit (2026-12-12): Revisit: if extent checks should be exact too, add a 1-D "difference below tolerance" predicate in `numeric` and call it from `check_extent`; #51 and #54 kept them tolerant on purpose.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/69; crates/geometry/src/vector.rs:42 (`coincides_with`, calls `numeric::coincident` at :45); crates/geometry/src/line.rs:72 (`Line::between` uses it); crates/topology/src/validate.rs:629 (vertex coincidence); crates/geometry/src/parameter_range.rs:92 (`check_extent`, tolerant); crates/geometry/src/frame.rs:33 (`atan2` angle, tolerant); crates/geometry/src/side.rs:73 (vanishing derivative, tolerant); crates/geometry/src/normal_rule.rs:95 (normal undefined, `<=`); crates/numeric/src/orientation.rs:4 (Shewchuk predicates); docs/design.md:44 (tolerance comparisons stay f64); https://github.com/oakprow-labs/rcad-kernel/pull/51, https://github.com/oakprow-labs/rcad-kernel/pull/54 and https://github.com/oakprow-labs/rcad-kernel/pull/64 (earlier tolerant decisions). The rejected option is the author's own.
