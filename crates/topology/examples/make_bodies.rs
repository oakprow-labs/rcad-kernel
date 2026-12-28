//! Builds a few small bodies with the Euler operators and writes each as
//! pretty JSON into a directory:
//!
//! ```text
//! cargo run -p rcad-topology --features serde --example make_bodies -- <directory>
//! ```
//!
//! It writes `square_sheet.json`, `box.json`, `cylinder.json` and
//! `two_sided_square.json`. The bodies
//! are built in `shared/bodies.rs`; `tests/examples.rs` builds them with the
//! same code and checks they match the copies in `examples/data/`.

#[path = "shared/bodies.rs"]
mod bodies;
#[path = "shared/json.rs"]
mod json;

use numeric::Tolerance;
use std::error::Error;
use std::path::PathBuf;

fn main() -> Result<(), Box<dyn Error>> {
    let Some(directory) = std::env::args_os().nth(1).map(PathBuf::from) else {
        return Err("usage: make_bodies <directory>".into());
    };
    std::fs::create_dir_all(&directory)?;

    for (name, build) in bodies::ALL.into_iter().chain(bodies::TWO_SIDED) {
        let body = build()?;
        // The operators keep the structure sound, but checking costs little.
        body.validate(Tolerance::default())?;
        let path = directory.join(format!("{name}.json"));
        std::fs::write(&path, json::to_json(&body)?)?;
        println!(
            "{}: {} vertices, {} edges, {} faces",
            path.display(),
            body.vertices().len(),
            body.edges().len(),
            body.faces().len(),
        );
    }
    Ok(())
}
