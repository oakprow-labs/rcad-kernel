## PR #370 — 2026-12-23

`main` is merged back into `gpullela/dev` after 0.7.0 (#369), so dev contains main's merge commit. No file differs between the two, and no conflict came up. Rejected: leaving dev behind `main` by one merge commit (the next PR into `main` would then list it again).

The merge was run by hand (`git merge --no-ff`, then `guard.sh`), as in PR #346: no file was changed on both sides and the diff against dev is empty.
