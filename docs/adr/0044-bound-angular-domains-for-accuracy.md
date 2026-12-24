## PR #44 — 2026-12-12

Angular domains must lie within ±2^13 rad, where an angle is stored to under
1e-12 rad, so the full-turn check and the points it places stay well inside
tolerance for a 1 km model. Rejected: an angular tolerance on the full-turn
check, already rejected in PR #4. An exact length check is not ruled out, but
a bound is needed for accuracy either way.

Edit (2026-12-12): Prior art, from public docs and source browsing, not code.
OpenCascade treats a circle as periodic with period 2π, wraps trimmed ranges
back into one period with a caller's tolerance, and bounds magnitude only at
its 1e100 "infinite" threshold. truck and fornjot do not check angular ranges
at all. CGAL's circular kernel avoids angles by storing exact arc endpoints. None
checks the length exactly. An exact check would differ from ours only by under
1e-12 rad inside the bound, and TAU is itself 2.4e-16 off 2π, so we keep the
bound and no exact check.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/44; crates/geometry/src/parameter_range.rs:29 (MAX_ANGLE) and :59-63 (check_at_most_full_turn); crates/geometry/src/error.rs:37 (AngleOutOfRange); crates/geometry/tests/shapes/angle_bound.rs (bound tests); docs/design.md:148-150 (about 1 km model extent); docs/design.md:396 (finite domains of at most one turn); https://github.com/oakprow-labs/rcad-kernel/pull/4 (angular tolerance on the full-turn check rejected there). Rejected options not cited above are the author's own, no source.

Edit (2026-12-15): Corrected sources (lines as of ebcd628), replacing the Sources paragraph above after a line-by-line check: https://github.com/oakprow-labs/rcad-kernel/pull/44; crates/geometry/src/parameter_range.rs:29 (MAX_ANGLE) and :59-63 (check_at_most_full_turn); crates/geometry/src/error.rs:37 (AngleOutOfRange); crates/geometry/tests/shapes/angle_bound.rs (bound tests); docs/design.md:148-150 (about 1 km model extent); docs/design.md:396 (finite domains of at most one turn); https://github.com/oakprow-labs/rcad-kernel/pull/4 (angular tolerance on the full-turn check rejected there); the Prior art Edit in this entry (OpenCascade, truck, fornjot and CGAL, none of which checks the length exactly). The rejected exact length check is the author's own, no source.
