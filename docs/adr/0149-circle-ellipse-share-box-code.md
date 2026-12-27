## PR #149 — 2026-12-13

G3, part 1: the box code of `Circle`.
- It is shared with the ellipses as one function. Rejected: a copy per shape, and building `Circle` on `Ellipse`, which would change `Circle`'s results in the last bit.
- A checker found that the claim "a misplaced extreme changes the box by far less than rounding" does not hold for an arc that starts many turns out: the box can be too big by about `radius * ulp(start)`, never too small, as `Circle` was before. Logged in enhancements.md, not fixed.
  Revisit: if a caller needs a tight box for such arcs; clamp with `u.max(start)` before evaluating.

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/149; `arc_bounding_box` at crates/geometry/src/circle.rs:134 (the shared function) and its use at crates/geometry/src/ellipse.rs:162; the entry "The box of an arc many turns from zero" at docs/enhancements.md:520 (the logged limit). The rejected copy per shape and building `Circle` on `Ellipse` are the author's own, no source.
