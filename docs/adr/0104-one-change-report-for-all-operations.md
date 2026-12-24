## PR #104 — 2026-12-12

design.md takes the wording for phases 4 and 5, from docs/drafts/design-changes.md, groups 1 to 3.
- Where the draft blocks left an accepted decision unsaid, the text adds it: an imported body's growth limit is measured from its import tolerance, import stores the gap it measured on each entity, a boolean consumes its operands, and a collapsed side is not written to STEP. Rejected: the import tolerance on every entity, which makes every imported edge look as loose as the worst one could be.
  Revisit: the measured gaps, when real files are tried; the change is in STEP import only.
- Every operation returns one shared kind of change report, with one entry for each entity of the result and one fate for each entity of the operands. The owner's choice. Rejected: a report type for each operation, which the feature tree would have to know one by one; and adding the shared one after phase 4 starts, which reopens every operation.
  Revisit: cheap until P4-21 is merged; after that it changes every operation's return type.
- Groups 4 and 5 (import repair, file formats, rendering) are left for their own PR. Rejected: one PR for all five, which is too long to review and mixes in questions still open.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/104; docs/design.md:121-127 for the growth limit and the import tolerance as the imported body's model tolerance; docs/design.md:672 for the gap import stores on each entity; docs/design.md:794-795 for a boolean consuming its operands; docs/design.md:213-214 for the one change report; docs/design.md:686 for the collapsed side not being written; docs/drafts/design-changes.md:525 for the growth limit draft wording; docs/plan.md:1134 for the rejected import tolerance on every entity. The rejected report type per operation and the rejected single PR for all five groups have no source and are the author's own.
