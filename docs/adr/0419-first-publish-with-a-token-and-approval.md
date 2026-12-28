# 419. A new crate's first publish uses a token and an approval

Status: accepted, 2026-12-26.

## Context
crates.io [trusted publishing](https://crates.io/docs/trusted-publishing) needs a crate that already exists: the [crates.io publish code](https://github.com/rust-lang/crates.io/blob/main/src/controllers/krate/publish.rs) refuses a trusted publishing token for a new name, and [RFC 3691](https://rust-lang.github.io/rfcs/3691-trusted-publishing-cratesio.html) leaves first publishes to API tokens. So a new crate needs a token once.

Two facts about GitHub shape the design. A job that names a missing environment [creates it with no protection](https://docs.github.com/en/actions/how-tos/deploy/configure-and-manage-deployments/manage-environments). And an organisation or repository secret is [readable by workflows of anyone with write access](https://docs.github.com/en/actions/reference/security/secure-use), whatever any environment says.

Every crate here is `publish = false`, so the workflow publishes nothing until the owner changes that.

## Decision
- A workflow, `first-publish.yml`, run by hand with one crate name, publishes that crate only if it is a workspace member that may be published and crates.io answers 404 for it.
- The upload job runs on the environment `crates-io-first-publish`: the owner as only required reviewer, deployments from the branch `main` only. The owner makes it by hand.
- A job that does not name the environment reads it through the API first and fails unless it is set up that way. The upload job reads it again, because a re-run of failed jobs skips the first job.
- The workflow reads `secrets.CARGO_REGISTRY_TOKEN` in the upload step only. We advise storing it as a secret of that environment, with the `publish-new` scope only ([token scopes](https://rust-lang.github.io/rfcs/2947-crates-io-token-scopes.html)).
- The package is built by [`cargo publish --dry-run`](https://doc.rust-lang.org/cargo/commands/cargo-publish.html) in a job without the secret. The upload uses `--no-verify`, so no build script runs beside the token.
- No `--locked`: `Cargo.lock` is not committed.
- CI is proved by a successful `ci.yml` run for a push of the commit to `main`.
- The checks are in `.github/workflows/scripts/first_publish.py`, with tests that the workflow runs before it uses the script.
- The file is self-contained, so that the same design can be used in other repositories.
- Setting up and the steps of a first publish are in [RELEASING.md](../RELEASING.md).

## Rejected
The reasons are the author's own unless a source is linked.
- Publishing the first version from a laptop: no CI proof and no recorded approval.
- One reusable workflow called from each repository: the token would pass through code held in another repository.
- Relying on the environment being there: GitHub makes a missing one without protection.
- Building in the upload step: build scripts would see the token.
- Making a lock file in each job so as to pass `--locked`: the two jobs would each make their own, so it would pin nothing between them.
- Committing `Cargo.lock`: a change to how the whole repository builds, for one rarely run workflow.

## Consequences
- The approval protects the token only if the token is an environment secret. With an organisation or repository secret it protects only runs of this file as it is on `main`.
- The checks in the file can be removed on another branch. The environment's `main` rule, set on the server, is what stops that branch from using the environment.
- An administrator can change the environment between the check and the approval.
- The dry run and the upload may resolve different dependency versions.
- There is no `release.yml` here, so later versions cannot be published until one is added.
- CI does not run the new tests until it is changed to.
- Publishing is still the owner's decision: every crate stays `publish = false`, several names are taken ([ADR 0348](0348-crate-metadata-for-crates-io.md)), and crates with versioned development dependencies on the test support crates cannot be published as they are.

Revisit: if crates.io lets trusted publishing create a crate (RFC 3691 names this as a possible later step), remove `first-publish.yml`, the two `first_publish` scripts, the environment and the token. If `Cargo.lock` is committed, add `--locked` to the `cargo` commands in `first-publish.yml`.

Edit (2026-12-28): PR #477 names the nine published crates `rcad-<crate>`, sets `publish = true` on them and names the test support by path only ([ADR 0477](0477-published-crates-are-named-rcad.md)). So the last point under Consequences and the sentence on `publish = false` no longer hold. Publishing is still the owner's decision.

Edit (2026-12-28): PR #PRNUM adds `release.yml` for later versions, and CI's `check` job now runs `test_first_publish.py`. So the two points under Consequences that say otherwise no longer hold. `release.py` uses parts of `first_publish.py`: if the first publish workflow is ever removed, move them.
