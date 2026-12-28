# Releasing

This file covers one thing: a crate's first publish to crates.io.

Nothing is published today. Nine crates are set so that they may be published: `rcad-numeric`, `rcad-geometry`, `rcad-records`, `rcad-nurbs`, `rcad-topology`, `rcad-fit`, `rcad-construct`, `rcad-intersect` and `rcad-kernel`. `shape-checks` and `test-bodies` set `publish = false`, so the `First publish` workflow refuses them. When to publish is the project owner's decision ([CLAUDE.md](../CLAUDE.md), "Publishing"). Anyone with write access can start the workflow, but only the owner can approve the upload.

## The order for the nine
Each crate comes after the ones it needs:

1. `rcad-numeric`
2. `rcad-geometry`
3. `rcad-nurbs`
4. `rcad-records`
5. `rcad-fit`
6. `rcad-construct`
7. `rcad-topology` (needs `rcad-construct` and `rcad-fit` for its tests and examples)
8. `rcad-intersect`
9. `rcad-kernel`

The dev-dependencies on `shape-checks` and `test-bodies` name a path and no version, so `cargo publish` leaves them out. The tests in a published package that use them, or that read files outside the crate's folder, do not build there.

Before the first publish, `cargo package --workspace --exclude shape-checks --exclude test-bodies` packages the nine and builds each against the others' packages, without crates.io.

Each published crate's folder has `LICENSE` and `NOTICE` links to the root files, so both are in its package. A new crate needs both. All packages carry the root `README.md`, so its links are absolute. The `rcad-topology` package leaves out the `make_bodies` example, which builds with `test-bodies`. `crates/topology/tests/package_contents.rs` checks the files, the links and the example.

## A new crate's first publish
crates.io only takes [trusted publishing](https://crates.io/docs/trusted-publishing) for a crate it already has, so a new crate needs a token once. The `First publish` workflow uses it for that one publish. It never adds a version to a crate that is already there.

### Set up once
Do this before the first run.

1. In the repository settings, under Environments, make `crates-io-first-publish`:
   - Required reviewers: `gpullela` and nobody else. Leave "Prevent self-review" off.
   - Deployment branches and tags: "Selected branches and tags", with one branch rule, `main`.
   - Turn off "Allow administrators to bypass configured protection rules".
2. Make a new crates.io token with the `publish-new` scope only, a short expiry and, if you can, a crate name pattern.
3. Save it as the secret `CARGO_REGISTRY_TOKEN` of that environment. An organisation or repository secret of the same name also works, but the environment does not hold it back: any workflow on any branch can read it without an approval ([GitHub on secrets](https://docs.github.com/en/actions/reference/security/secure-use)).

The workflow refuses to go on if the environment is missing or set up otherwise, because GitHub [creates a missing environment without any protection](https://docs.github.com/en/actions/how-tos/deploy/configure-and-manage-deployments/manage-environments). It does not check the bypass setting.

### For each new crate
1. Check the name. A crate of ours is named `rcad-` and its folder's name.
2. Get the crate into `main`, set so that it may be published, with CI green.
3. Every crate of ours that it depends on, also for development with a version, must already be ours on crates.io at that version. So publish in dependency order. The new crate is built against those published crates, not against the code on `main`.
4. Run `First publish` by hand on `main` and give the crate's name. It checks everything, does a dry run and then waits for approval. Approve it.
5. If the run fails at or after the upload, look on crates.io before you run it again: the crate may be there.
6. This repository has no `release.yml` yet, so there is no way here to publish later versions. That workflow is separate work. Once it exists, do this for every crate that is on crates.io: open the crate's settings there, add it as a trusted publisher (owner `oakprow-labs`, repository `rcad-kernel`, its file name and environment), turn on the setting that allows trusted publishing only, and add the crate to the release list.

crates.io lets one user create five new crates at once, then [one every ten minutes](https://github.com/rust-lang/crates.io/blob/main/src/rate_limiter.rs).
