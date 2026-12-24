## PR #346 — 2026-12-20

`main` is merged back into `gpullela/dev` after release 6 (#344), so dev contains main's merge commit. No file differs between the two, and no conflict came up. Rejected: leaving dev behind `main` by one merge commit (the next PR into `main` would then list it again).

The merge was run by hand (`git merge`, then `guard.sh`) and not through the conflict team's fast path: no file was changed on both sides, the diff against dev is empty and the guard passed. Next time `fastpath.sh` and `openpr.sh` do it.
