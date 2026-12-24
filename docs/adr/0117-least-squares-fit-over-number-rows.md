## PR #117 — 2026-12-13

Task 31, first half.
- The core fits rows of `K` numbers, and the 2D and 3D functions wrap it. Rejected: a 4D point type or weights in `fit`, which would put rational meaning into a linear problem; and one solve with any number of right-hand sides, which needs a second solver interface.
  Revisit: if a loft's profile shows the repeated work.
- End conditions are met by elimination: they give the control points beside the ends, and only the others are solved for. Rejected: extra equations, which meet them only approximately; and multipliers, which lose the band.
- A derivative is a vector with respect to the parameter. Rejected: a tangent direction and a curvature, which leave the speed to a guess.
- A fixed end carries its own position. Rejected: taking the first data point, since an edge ends at its vertex and not at a noisy sample.
- Data is taken relative to the fixed start, or to the first row if the start is free, so constant columns stay exact. Rejected: the data as given, which keeps them only to rounding; and always the first row, which can touch only fixed control points and then spoils the fit if it is very large.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/117; crates/fit/src/least_squares.rs:92 (least_squares_control_points, rows of K numbers), :186 and :210 (curve and 2D wrappers); :11-16 (EndCondition, derivative with respect to the parameter), :26 (Fixed carries its own position); :112-125 (fixed ends give the control points beside the ends, only the others solved for); :130-132 (data taken relative to the fixed start, or the first row if the start is free). Rejected options not cited above are the author's own, no source.
