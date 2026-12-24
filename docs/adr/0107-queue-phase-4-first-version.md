## PR #107 — 2026-12-12

plan.md takes phase 4's tasks from docs/drafts/phase-4.md.
- Only the first version goes in. Rejected: adding the later tasks (`P4-L*`) as well, which depend on code that doesn't exist and can't be sized.
  Revisit: when P4-32 is done.
- P4-21 depends on P6-1, so every operation returns the shared change report from the start. Rejected: adding the report afterwards, which reopens every operation.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/107; docs/plan.md:1667 and :1674 (P4-21 returns its change report); docs/plan.md:777 and :793 (P6-1, one change report for every operation, ahead of P4-21); docs/plan.md:1818 (P4-32, the phase finish line, the Revisit point); docs/drafts/phase-4.md:25 (P4-L1 to P4-L16 as later work). The rejected options (adding P4-L* now; adding the report afterwards) are the author's own, no source.
