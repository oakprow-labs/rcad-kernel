//! docs/usage.md is doctested from the `topology` crate, which does not
//! depend on `kernel`, so its "Change reports", "Extruded bodies",
//! "Revolved bodies", "Lofted bodies", "Swept bodies" and "Booleans" examples are `text`
//! blocks there and run as doctests in this crate's `//!` docs instead. This keeps
//! the two copies of each the same.

const USAGE: &str = include_str!("../../../docs/usage.md");
const LIB: &str = include_str!("../src/lib.rs");

/// The lines of the first `text` block after a heading.
fn guide_example(heading: &str) -> Vec<&'static str> {
    let section = &USAGE[USAGE.find(heading).expect("the section")..];
    let start = section.find("```text\n").expect("the example") + "```text\n".len();
    let end = start
        + section[start..]
            .find("```")
            .expect("the end of the example");
    section[start..end].lines().collect()
}

/// The crate docs, without their `//!` markers.
fn crate_docs() -> Vec<&'static str> {
    LIB.lines()
        .filter_map(|line| line.strip_prefix("//!"))
        .map(|line| line.strip_prefix(' ').unwrap_or(line))
        .collect()
}

#[test]
fn the_guides_report_example_is_the_crates_doctest() {
    let example = guide_example("\n## Change reports\n");
    assert!(example.len() > 10);
    let docs = crate_docs();
    assert!(
        docs.windows(example.len()).any(|w| w == example.as_slice()),
        "docs/usage.md's Change reports example differs from the doctest in crates/kernel/src/lib.rs"
    );
}

#[test]
fn the_guides_extrusion_example_is_the_crates_doctest() {
    let example = guide_example("\n## Extruded bodies\n");
    assert!(example.len() > 10);
    let docs = crate_docs();
    assert!(
        docs.windows(example.len()).any(|w| w == example.as_slice()),
        "docs/usage.md's Extruded bodies example differs from the doctest in crates/kernel/src/lib.rs"
    );
}

#[test]
fn the_guides_revolution_example_is_the_crates_doctest() {
    let example = guide_example("\n## Revolved bodies\n");
    assert!(example.len() > 10);
    let docs = crate_docs();
    assert!(
        docs.windows(example.len()).any(|w| w == example.as_slice()),
        "docs/usage.md's Revolved bodies example differs from the doctest in crates/kernel/src/lib.rs"
    );
}

#[test]
fn the_guides_loft_example_is_the_crates_doctest() {
    let example = guide_example("\n## Lofted bodies\n");
    assert!(example.len() > 10);
    let docs = crate_docs();
    assert!(
        docs.windows(example.len()).any(|w| w == example.as_slice()),
        "docs/usage.md's Lofted bodies example differs from the doctest in crates/kernel/src/lib.rs"
    );
}

#[test]
fn the_guides_sweep_example_is_the_crates_doctest() {
    let example = guide_example("\n## Swept bodies\n");
    assert!(example.len() > 10);
    let docs = crate_docs();
    assert!(
        docs.windows(example.len()).any(|w| w == example.as_slice()),
        "docs/usage.md's Swept bodies example differs from the doctest in crates/kernel/src/lib.rs"
    );
}

#[test]
fn the_guides_boolean_example_is_the_crates_doctest() {
    let example = guide_example("\n## Booleans\n");
    assert!(example.len() > 10);
    let docs = crate_docs();
    assert!(
        docs.windows(example.len()).any(|w| w == example.as_slice()),
        "docs/usage.md's Booleans example differs from the doctest in crates/kernel/src/lib.rs"
    );
}
