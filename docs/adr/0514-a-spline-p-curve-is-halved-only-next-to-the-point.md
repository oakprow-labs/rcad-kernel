# 514. A spline p-curve is halved only next to the point

Status: accepted, 2026-12-31.

## Context

ADR 0512 left spline p-curves halved all round, as not measured. On obliquely cut drums and drums drilled across at 1000 mm per unit, that halving was 55 of 58.5 s of point queries (8.3 of 9.5 s at 30 mm, 0.9 of 1.5 s at 1 mm), about 22,700 points a query at 1000 mm.

## Decision

`locate_in_face` uses the test of ADR 0512 for a spline piece too: it stays a chord if the point's distances to its ends add to strictly more than `speed * (t1 - t0) + slack`. A piece lies in one knot span, since flattening cuts at the interior knots, so `speed` is found once for each span, from its `degree + 1` control points and weights: the largest, over the legs of that control polygon, of `p / (knot difference) * (|P1 - P0| + |w1 - w0| / min(w0, w1) * D)`, with `D` the diagonal of the box of the points. This holds because `A' - C W'` is a sum over the legs with the derivative's basis, `W` is the same basis times a mean of the two weights of each leg, and `C` is in the box. `slack` is `8 * MAX_DEGREE * EPSILON` of the coordinates' size plus `speed` times the sum of the span's largest knot and the largest knot difference of the legs, plus `MIN_POSITIVE`. The knot difference is there because de Boor's `1 - alpha` rounds by an ulp of the difference that alpha is a share of, which can be far longer than the span's knots are large. The shortcut is off for coordinates of 1e300 or more.

## Rejected

- Leaving a piece whole where the point is clear of the box of its control points over the piece's range (the option in docs/enhancements.md): the box of a part of a span needs knot insertion at every halving, and the box of the whole span does not shrink as the piece is halved.
- One bound for the whole curve (excluded by the task): on a long spline one fast or unevenly weighted span slows every other.
- The least weight of the whole span under every leg (the author's own): looser by the spread of the weights, without being safer.
- A nearest-point search (excluded by the task).

## Consequences

- Point queries on the compared bodies took 447 s before and 36 s after at 1000 mm per unit, 173 and 35 s at 30 mm, 62 and 32 s at 1 mm, with the same answers byte for byte (measured before the knot difference was added to `slack`).
- Booleans gain less (646 to 466 s at 1000 mm): they also flatten p-curves with no point, where the shortcut cannot apply.
- With very unequal weights the bound is loose, which costs a few more halvings and never an answer.
- A new p-curve type gets no shortcut until `bound_of` knows it.
- Revisit: flattening without a point shows up as the cost of booleans; change `Region` and `loops_cross` in crates/kernel/src/locate.rs. Cheap to reverse: no public name or format depends on it.

## Sources

- crates/kernel/src/locate.rs: `refine`, `bound_of`, `span_of`.
- crates/nurbs/src/deboor.rs and knots.rs (`MAX_DEGREE`).
- The B-spline derivative formula of Piegl and Tiller, The NURBS Book; the bound drawn from it is the author's own.
- docs/adr/0512-a-circle-or-an-ellipse-p-curve-is-halved-only-next-to-the.md.
