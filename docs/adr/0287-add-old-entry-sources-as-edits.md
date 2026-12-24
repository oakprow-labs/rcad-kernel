## PR #287 — 2026-12-15

Chose to add sources to old decisions entries as an appended `Edit (date): Sources` paragraph with line numbers pinned to one commit (ebcd628). Rejected editing each entry's text to inline the links, since entries are append-only, and rejected unpinned path:line references, which drift without notice. Line numbers stay as of that commit (the author's own choice, no source).

Revisit: if pinned lines prove hard to follow, switch to permalinks (https://github.com/oakprow-labs/rcad-kernel/blob/<sha>/<path>#L<n>) in a later Edit paragraph. Cheap: docs only.

Sources: the append-only rule in CLAUDE.md, "Decisions log"; docs/decisions/PR-283.md (the Sources paragraph form this follows).
