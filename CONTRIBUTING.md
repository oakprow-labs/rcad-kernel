# Contributing

Thank you for your interest in rcad.

For now, pull requests are only accepted from repository collaborators. Pull
requests from anyone else will be closed without review.

Every contributor other than the project owner must agree to the
[Contributor License Agreement](CLA.md) before a contribution can be merged.

## Reporting a bug or asking for a feature

Open a [GitHub issue](https://github.com/oakprow-labs/rcad-kernel/issues). For
a bug, say what you did, what you expected and what happened, and include the
commit you tested and, if you can, a small input or test that reproduces it.
For a feature, say what you want to do and cannot do today.

Do not report a security problem in an issue. Report it privately, as
[SECURITY.md](SECURITY.md) says.

## Working on the code

The rules for working in the repository, for people and for coding agents, are
in [CLAUDE.md](CLAUDE.md), which [AGENTS.md](AGENTS.md) points to. How the
README is laid out is in [docs/readme-guide.md](docs/readme-guide.md). Progress
is in [docs/STATUS.md](docs/STATUS.md), and what each feature does and how
well it is checked is in [docs/PROGRESS.md](docs/PROGRESS.md).

Before you open a pull request, run the checks CI runs:

```bash
cargo fmt --all --check
cargo clippy --all-targets --all-features -- -D warnings
cargo nextest run --workspace --all-features --profile ci
cargo test --doc --workspace --all-features
```

Without [cargo-nextest](https://nexte.st), `cargo test --all-features
--workspace` runs the same tests. Each crate's integration tests are one test
binary built from `tests/main.rs`: declare a new test file there with `mod`,
or it does not run, and CI fails.

The rules for writing tests are in the "Tests" section of
[CLAUDE.md](CLAUDE.md#tests).

Work is picked from [docs/plan.md](docs/plan.md), and design choices are
recorded in [docs/adr/](docs/adr/) (one file per PR). Dependencies must be under
a licence that `deny.toml` allows, and the kernel aims to have almost none.

## Proof in pull requests

A pull request that claims something works shows the evidence, not just the
code: the test that checks it against an independent reference (a closed
form, exact arithmetic, values worked by hand, or a file from another tool),
and what that test printed. If nothing outside rcad checks a claim yet, say so, and mark the feature
unchecked in [docs/PROGRESS.md](docs/PROGRESS.md).

A pull request that changes what a feature does, or how it is tested, updates
its row in [docs/PROGRESS.md](docs/PROGRESS.md) and reruns the progress test
with `RCAD_UPDATE_PROGRESS=1` to redraw the pictures; the test fails until
they agree.

## Versions

Every crate shares the workspace version in the root `Cargo.toml`. Each release
into `main` is numbered `0.N.0`, where N is the release number (Release 4 is
0.4.0), and `main` is tagged `v0.N.0`; fixes between releases are `0.N.1` and
so on. Versions stay below 1.0 until the public API is settled. Nothing is
published to a registry. A crate's first publish, when the owner decides on
one, is described in [docs/RELEASING.md](docs/RELEASING.md).

Outside contributions are not open yet: only collaborators can open pull requests here.
