## PR #176 — 2026-12-13

B2, rules.
- Three new `Fault`s, one per rule: `BoundaryNotClosed`, `WireEdge`, `PinchedBoundary`. Rejected: `LoopNotClosed` (a free halfedge is in no loop; B1 used it as a stand-in), `TwinNotReciprocal` for a wire (the twins are reciprocal), `NonManifoldVertex` for a pinch (true, but it does not name the free halfedges).
- Closure is checked locally: `next` is free and `next.prev` is the halfedge. Rejected: walking each cycle, which needs a visited set to stop on a lasso. The local rule makes `next` a permutation of the free halfedges, so every cycle closes.
- `B` is counted per shell: a free halfedge in the shell of its twin's face, a cycle in the shell of its first halfedge. Rejected: one count for the body, which lets a boundary in one shell hide an error in another. A cycle beside two shells is refused as `EulerPoincare`, not by name (docs/enhancements.md).
- A wire is refused (`WireEdge`), not read as a lone edge. design.md has no wires.
  Revisit: if wires are wanted; they need their own type, and the rule in `check_edges` in `topology/src/validate.rs` goes.
- `PinchedBoundary` is its own check, before `check_fans`. Rejected: leaving it to the fan check, which passes a pinch whose cycles link across the vertex.
- No rule on whether `Vertex::outgoing` or `Edge::halfedge` refers to a free halfedge. Rejected: preferring a free one, so that boundary vertices are quick to find, which every operator would have to keep up with nothing needing it yet.
  Revisit: when B3 or B4 needs to find boundary vertices fast; add the preference in the operators. Cheap: no record changes.
- No rule about geometry: where a free halfedge lies, or what a cycle bounds. Left to `validate()` (B4).

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/176; `BoundaryNotClosed` at crates/topology/src/validate.rs:50, `WireEdge` at :52 and `PinchedBoundary` at :55; the local closure rule at :334; `check_edges` at :347 with the `WireEdge` check at :355; `check_euler_poincare` at :389; `check_pinched_boundaries` at :448 (the pinch check at :457), before `check_fans` at :462; the count with B at docs/design.md:274-282; the shell counting limit at docs/enhancements.md:76. The rejected `LoopNotClosed`, `TwinNotReciprocal`, `NonManifoldVertex`, cycle walking, one body-wide count, leaving the pinch to the fan check, and preferring a free `outgoing` are the author's own, no source.
