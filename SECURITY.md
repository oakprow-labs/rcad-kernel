# Security policy

## Reporting a vulnerability

Please report vulnerabilities privately through GitHub's private vulnerability
reporting:
[open a private advisory](https://github.com/oakprow-labs/rcad-kernel/security/advisories/new)
(Security tab, "Report a vulnerability"). Do not open a public issue, pull
request or discussion for a security problem.

Include what you found, the input or call sequence that triggers it, and the
crate version or commit you tested. A minimal reproducing input or test is the
most useful thing you can send.

## Supported versions

rcad is pre-1.0. These are supported:

- the latest version, if any, of each of our `rcad-` crates on crates.io
- the latest commit on `main`

Earlier versions get no patches. A fix for a published crate comes out as a new
version, and we may yank a version with a serious vulnerability.

## What is in scope

rcad is a CAD kernel meant to be consumed over FFI, so we care most about:

- Malformed or hostile input to the loaders that causes a panic, a hang or
  unbounded memory use.
- Memory safety at the FFI boundary: invalid pointers, lengths or handles that
  can corrupt memory instead of returning an error.
- Any `unsafe` code that is unsound.
- Operations that panic on valid public API input instead of returning a
  `Result`.

Ordinary wrong geometry, tolerance questions and missing features are not
security issues. Report those as public issues on this repository.

## What to expect

We aim to acknowledge reports and to tell you what we decide, but this is a
small project and we make no promise about response or fix times. We will
credit you in the fix if you want that.
