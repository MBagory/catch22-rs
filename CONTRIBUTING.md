# Contributing to catch22-rs

Thank you for your interest! Be kind: see the [Code of Conduct](CODE_OF_CONDUCT.md). For anything bigger than a small fix, open an issue first.

## Development

```sh
cargo fmt --all
cargo clippy --all-targets -- -D warnings
cargo test
cargo doc --no-deps
cargo deny check
```

- No `unsafe` code (forbidden by the crate's lints), no `unwrap`, `todo!` or `dbg!` outside tests; clippy's pedantic lints stay clean.
- Every public item is documented, with an example when it helps; examples are doctests.
- No dependency without a reason in the pull request, and only permissively licensed ones (`deny.toml`).
- The minimum supported Rust version is 1.85 (`rust-version` in `Cargo.toml`, `clippy.toml`); raising it is a minor version bump, noted in `CHANGELOG.md`.

CI runs the same checks on Linux and macOS, on the stable toolchain and on the minimum supported Rust version (1.85), plus a spell check.

## Pull requests

- One feature, or one family of features, per pull request, with its tests.
- Update `CHANGELOG.md` (Unreleased).
- Contributions are licensed under the [Apache License 2.0](LICENSE), as its section 5 states.

## Continuous integration

- `CI` runs on every push to `main`, every pull request, and weekly: fmt, clippy, tests, docs and `cargo package` on Linux, macOS and Windows; tests on the minimum Rust version; spell check; `cargo deny`; and [zizmor](https://docs.zizmor.sh) on the workflows.
- Workflows follow these rules, checked by zizmor: actions pinned to a full commit SHA (with the version in a comment; Dependabot updates both), no token permissions by default and the fewest per job, `persist-credentials: false` on every checkout, a timeout on every job.
- `Scorecard` runs the [OpenSSF Scorecard](https://scorecard.dev) on `main` and weekly.

## Releases

1. Move the `Unreleased` entries of `CHANGELOG.md` under `## [X.Y.Z] - YYYY-MM-DD`, add its link at the bottom, and set `version` in `Cargo.toml` (and `version`, `date-released` in `CITATION.cff`).
2. Commit on `main`, wait for CI, then push the tag: `git tag -s vX.Y.Z -m vX.Y.Z && git push origin vX.Y.Z`.
3. The `Release` workflow checks that the tag matches `Cargo.toml` and the changelog, runs the tests and `cargo package`, and creates the GitHub release with that changelog section as notes.
4. **crates.io:** publish the first version by hand (`cargo publish`), then set up [trusted publishing](https://crates.io/docs/trusted-publishing) for this repository and workflow (`release.yml`, environment `crates-io`) and set the repository variable `PUBLISH_CRATES_IO` to `true`: later releases are published by the workflow, with no stored token.
