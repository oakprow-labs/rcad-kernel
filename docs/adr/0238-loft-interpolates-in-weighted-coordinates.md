## PR #238 — 2026-12-14

P4-13, lofted surfaces. Each column of control points is interpolated in
weighted coordinates `(w x, w y, w z, w)`. Rejected: interpolating positions and
weights separately, which does not reproduce circles.
- A section distance is the largest distance between corresponding control
  points. Rejected: sampling the curves, which costs evaluations and a choice of
  sample count.
  Revisit: if sections of very different weights give poor parameters; change
  `section_distances` in crates/construct/src/loft.rs, cheap.
- A loft scales every section with `make_compatible`, so its end weights are
  exactly 1 and neighbouring faces share a boundary bit for bit. Rejected: keeping
  the caller's scale of each section, which gives up the exact end weights.
- Errors from `make_compatible` and `fit` are passed on as they are. Rejected:
  wrapping them with the segment or column, a new variant for little gain.
  Revisit: if callers cannot find the failing segment of a large loft; add a
  variant or field and a `map_err` in crates/construct/src/loft.rs.

A loft is one `Loft` made of `LoftPiece`s, read with `Loft::pieces()` (owner,
2026-12-14). Rejected: returning `Vec<Loft>`, which pushes stitching and
end-condition bookkeeping onto every caller. Also rejected: giving the four
`LoftPiece` fields a whole-loft meaning (concatenated surfaces, one global `v`,
only the outer ends collapsed), which breaks the per-piece 0..1 `v` that the
tests assert; and keeping the first piece's values in those fields next to
`pieces()`, which is ambiguous and misleading.
Revisit: if callers mostly want one flat surface list; add an accessor over the
pieces, which breaks nobody.

`LoftOptions`, `Loft` and `LoftPiece` are `#[non_exhaustive]`; `LoftOptions` is
built with `Default` plus `with_degree` and `with_parameterization`. Rejected:
public fields with struct literals, because a public type that may grow must not
break its callers.

P4-14, sharp sections and points. A sharp flag on the first or last section is
`SharpEndSection`, and a point anywhere but the ends is `InnerPointSection`.
Rejected: ignoring the flag at an end, which hides a mistake.
- The curves of each segment are made compatible once across every piece, so a
  sharp section is one curve for both neighbours and the shared row is equal bit
  for bit. Each piece then carries the knots of the others. Rejected: removing the
  surplus knots after fitting, which loses the equality unless both sides are
  reduced together.
  Revisit: if a loft with very different pieces is too large; knot removal after
  `fit_piece` in crates/construct/src/loft.rs, with both sides of a shared row
  reduced together.
- A point end is marked with `LoftSection::point` and is not detected from a
  curve whose control points lie within tolerance of one point. Rejected:
  detection, which gives two ways to say one thing and a tolerance to choose.
- After a first point, the `index` in a `make_compatible` error counts curve
  sections, one less than the row index. Rejected for now: mapping it with a
  `map_err`, which changes the number a caller sees.
  Revisit: if callers are confused by it; one `map_err` in `loft_sections`.
- `InvalidDegree` and `NonPositiveWeight` do not name the piece. Rejected: a
  piece index field on both, breaking for a `match` that lists the fields.


Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/238; docs/design.md:1090 (Piegl & Tiller, The NURBS Book) and crates/construct/src/loft.rs:178 (weighted coordinates); crates/construct/src/loft.rs:628 (`section_distances`), :147 (`loft`), :61 (`Loft::pieces`), :34 (`LoftOptions::with_degree`), :126 (`LoftSection::point`); crates/construct/src/compatible.rs:96 (`make_compatible`); crates/construct/src/error.rs:108 and :111 (`SharpEndSection`, `InnerPointSection`); docs/design.md:535-536 (lofts exact at their sections) and :547 (sharp section); the PR body (owner decision, one `Loft`). The rejected separate weights, sampling, caller's scale, error wrapping, knot removal, point detection, public fields and ignoring the end flag are the author's own, no source.
