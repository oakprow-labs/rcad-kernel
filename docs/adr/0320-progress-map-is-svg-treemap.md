## PR #320 — 2026-12-16

The README's emoji progress map from #319 becomes a score badge and a treemap, as GP asked on 2026-12-16 ("the progress bars thing isnt great"), with the layout modelled on another project's README (layout only; no text, images or code taken).
- Treemap: squarified layout (Bruls, Huizing and van Wijk, "Squarified Treemaps", 2000), written here from the paper's description, std only. Every area gets the same space and its features share it equally, matching the score's weighting. Rejected (author's own): sizing tiles by each feature's share of the overall score, which makes missing features vanish (weight 0); and a plain grid of squares, which is the layout GP did not like.
- Light and dark SVGs in a `<picture>`, and a badge drawn as SVG in `docs/progress/`. Rejected: a shields.io badge, because readme-guide.md allows no image hosted outside the repository.
- The progress test writes the pictures when `RCAD_UPDATE_PROGRESS` is set and otherwise compares them byte for byte. Rejected (author's own): printing the SVG in the failure message to paste, as #319 did for the text map: a 17 KB picture is not something to paste. Coordinates are printed to one decimal; the layout uses only `+ - * /` on `f64`, so every platform CI runs gives the same bytes.
- The README table's middle column is now headed "State", and its words still come from the area score (85 / 60 / 0 thresholds from #319).
- Correction to #319: the enhancements entry and an `Edit` paragraph in docs/decisions/PR-319.md now say that `dev-protect` requires only `check` and `deny`, so the merge queue does not yet wait for the progress test.

Revisit: the canvas size, colours and label placement are cheap to change, all in `crates/topology/tests/progress_map.rs`. Revisit: sizing areas by importance instead of equally, if GP wants weights per area; that changes the score too.

Sources: Bruls, Huizing, van Wijk, "Squarified Treemaps", Proc. Joint Eurographics and IEEE TCVG Symposium on Visualization, 2000 (the worst-aspect-ratio rule, and its 6, 6, 4, 3, 2, 2, 1 example, used as a test); docs/readme-guide.md ("No images that need hosting outside the repository"); GitHub's `<picture>` support for light and dark images in Markdown.
