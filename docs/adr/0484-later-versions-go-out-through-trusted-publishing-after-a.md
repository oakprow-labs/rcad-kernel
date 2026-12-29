# 484. Later versions go out through trusted publishing after a dry run

Status: proposed, 2026-12-28.

## Context
`first-publish.yml` ([ADR 0419](0419-first-publish-with-a-token-and-approval.md)) publishes only crates that crates.io does not have yet, so no second version could go out from this repository. The owner asked for a `release.yml`, and for a publish to be impossible unless the dry run of the same commit passed in the same run.

## Decision
- A pushed tag `v*` starts `release.yml`. Run by hand on `main`, it is a rehearsal: the publish job runs only for a pushed tag.
- The run refuses unless the tag is `v` and the one version that the crates share, the commit is on `main`, and `ci.yml` passed on it for a push to `main`.
- The environment `crates-io` must have the owner as its only reviewer, allow only tags `v*` and not let administrators bypass its rules. This is read through the API before the wait and again after it. In a rehearsal a failure is shown and the run goes on, because it cannot publish and is there to find such faults early.
- The crates to release are the workspace members that may be published, in an order worked out from `cargo metadata`.
- crates.io is asked about each crate. A missing crate stops the run before any upload and names `First publish`. So does a crate without the owner among its owners. A version that is out is left out. Any answer but a readable 200 or a 404 stops the run.
- If nothing is left, the run ends green and never reaches the environment.
- `cargo publish --dry-run` with `-p` for each crate that is left builds them together, in a job without a token. The publish job needs it and takes the same list.
- The publish job gets a token through OIDC and uploads crate by crate with `--no-verify`. It asks crates.io again before each one, so a re-run of the failed job finishes a release that stopped half way.
- CI's `check` job runs the tests of both publish scripts. They compare the commands of the guard, plan and publish steps word for word, so changing one means changing its test.
- `release.py` shares the name check, the owner's name and the refusal of redirects with `first_publish.py`.

## Rejected
The reasons are the author's own unless a source is linked.
- `cargo publish --workspace` for the upload. Cargo refuses the whole workspace once one crate has that version, so a second run could not finish the job (harbormaster's `docs/RELEASING.md`).
- `cargo publish --workspace --dry-run`. It also takes crates that are out already, and so checks something other than what is uploaded.
- The dry run as a step of the publish job. The approval comes before the first step of that job.
- Trusting a rehearsal in place of a dry run on the tag. Somebody would have to compare two runs by hand.
- Refusing a rehearsal when the environment is wrong. It would hide the results of the checks after it.
- Telling our crates by the `repository` field. Its author writes it, so anyone can put ours there.
- Building in the upload step. Build scripts would run beside the token.
- Committing `Cargo.lock`. It changes how the whole repository builds, and the upload does not build.
- Programs on a release page, attestations and a GitHub release. The crates are libraries, and nobody asked for these.

## Consequences
- Every release waits for the owner's approval, and only after a dry run that passed.
- The dry run and the upload may pick different dependency versions.
- The workflow cannot see whether a crate has its trusted publisher set. A crate without one fails at its upload.
- A new crate that arrives with a raised version blocks both workflows, and needs two steps (docs/RELEASING.md, docs/enhancements.md).
  Revisit: new crates become frequent; let `release.py` publish the crates before the missing one and stop there. Cheap.
- Nothing checks for breaking changes before a release.
  Revisit: the first patch release is near; add a workflow with cargo-semver-checks. Cheap.
- If `Cargo.lock` is ever committed, add `--locked` to the `cargo publish` commands in `release.yml` and `release.py`.

## Sources
- crates.io on [trusted publishing](https://crates.io/docs/trusted-publishing) and its [data access policy](https://crates.io/data-access) (one request a second).
- [rust-lang/crates-io-auth-action](https://github.com/rust-lang/crates-io-auth-action), v1.0.6, MIT or Apache-2.0.
- Cargo on [`cargo publish`](https://doc.rust-lang.org/cargo/commands/cargo-publish.html).
- GitHub on [environments](https://docs.github.com/en/actions/how-tos/deploy/configure-and-manage-deployments/manage-environments) and on [re-running jobs](https://docs.github.com/en/actions/how-tos/manage-workflow-runs/re-run-workflows-and-jobs).
- harbormaster's `release.yml` and its ADRs 0029, 0036 and 0126, our own.
