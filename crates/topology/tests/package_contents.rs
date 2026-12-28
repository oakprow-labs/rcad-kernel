//! What the published packages carry from the repository: the licence and
//! notice files, a README whose links work away from the repository, and no
//! example that cannot build from the package.

use std::path::{Path, PathBuf};

const REPOSITORY: &str = "https://github.com/oakprow-labs/rcad-kernel/";
const RAW: &str = "https://raw.githubusercontent.com/oakprow-labs/rcad-kernel/";

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn read(path: &Path) -> String {
    std::fs::read_to_string(path)
        .unwrap_or_else(|e| panic!("cannot read {}: {e}", path.display()))
        .replace("\r\n", "\n")
}

fn published() -> Vec<PathBuf> {
    let crates: Vec<PathBuf> = std::fs::read_dir(root().join("crates"))
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| read(&path.join("Cargo.toml")).contains("\npublish = true\n"))
        .collect();
    assert!(crates.len() >= 9, "published crates: {crates:?}");
    crates
}

/// The targets of the Markdown and HTML links and images in `text`.
fn targets(text: &str) -> Vec<&str> {
    [
        ("](", ')'),
        ("href=\"", '"'),
        ("src=\"", '"'),
        ("srcset=\"", '"'),
    ]
    .into_iter()
    .flat_map(|(open, close)| {
        text.split(open)
            .skip(1)
            .filter_map(move |rest| rest.split_once(close))
            .map(|(target, _)| target)
    })
    .collect()
}

#[test]
fn published_crates_carry_the_licence_and_the_notice() {
    for folder in published() {
        for name in ["LICENSE", "NOTICE"] {
            let found = read(&folder.join(name));
            // A Windows checkout without symlinks holds the link's target.
            let unresolved = cfg!(windows) && found == format!("../../{name}");
            assert!(
                unresolved || found == read(&root().join(name)),
                "{} is not the repository's {name}",
                folder.join(name).display()
            );
        }
    }
}

#[test]
fn readme_links_work_from_a_package_page() {
    let readme = read(&root().join("README.md"));
    for target in targets(&readme) {
        assert!(
            target.starts_with("https://") || target.starts_with('#'),
            "README.md links to {target}, which a package page cannot follow"
        );
    }
}

#[test]
fn readme_links_into_the_repository_name_files_that_exist() {
    let readme = read(&root().join("README.md"));
    let prefixes = [
        format!("{REPOSITORY}blob/main/"),
        format!("{REPOSITORY}tree/main/"),
        format!("{RAW}main/"),
    ];
    let mut found = 0;
    for target in targets(&readme) {
        for prefix in &prefixes {
            if let Some(path) = target.strip_prefix(prefix.as_str()) {
                let path = path.split('#').next().unwrap_or(path);
                assert!(root().join(path).exists(), "README.md links to {path}");
                found += 1;
            }
        }
    }
    assert!(found > 0, "no link into the repository was checked");
}

#[test]
fn published_crates_leave_out_examples_that_need_test_support() {
    for folder in published() {
        let manifest = read(&folder.join("Cargo.toml"));
        let Ok(examples) = std::fs::read_dir(folder.join("examples")) else {
            continue;
        };
        for example in examples.map(|entry| entry.unwrap().path()) {
            if example.extension().is_none_or(|e| e != "rs") {
                continue;
            }
            let file = example.file_name().unwrap().to_str().unwrap();
            let mut files = vec![format!("examples/{file}")];
            files.extend(
                read(&example)
                    .split("#[path = \"")
                    .skip(1)
                    .filter_map(|rest| rest.split_once('"'))
                    .map(|(path, _)| format!("examples/{path}")),
            );
            let needing: Vec<&String> = files
                .iter()
                .filter(|path| read(&folder.join(path)).contains("test_bodies::"))
                .collect();
            if needing.is_empty() {
                continue;
            }
            for path in needing.into_iter().chain([&files[0]]) {
                assert!(
                    manifest.contains(&format!("\"{path}\"")),
                    "{}: exclude {path} from the package",
                    folder.display()
                );
            }
        }
    }
}
