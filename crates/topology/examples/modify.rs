//! Loads a body from JSON, splits one of its faces with a new edge, checks
//! the result and writes it back out:
//!
//! ```text
//! cargo run -p rcad-topology --features serde --example modify -- <input.json> <output.json>
//! ```
//!
//! The change is one MEF, in `shared/split.rs`: the first face that is a
//! quadrilateral on a plane is cut along a diagonal, which adds an edge and a
//! face. Try it on `examples/data/square_sheet.json` or `box.json`. The
//! cylinder has no such face, so it is refused.

#[path = "shared/json.rs"]
mod json;
#[path = "shared/split.rs"]
mod split;

use numeric::Tolerance;
use rcad_topology::{Body, BodyRecord, IdSource};
use std::error::Error;

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    let [input, output] = args.as_slice() else {
        return Err("usage: modify <input.json> <output.json>".into());
    };
    let tolerance = Tolerance::default();

    // Load: JSON to a record, and the record to a body. `from_record` checks
    // the links and validates the body, so a bad file is refused here.
    let record: BodyRecord = serde_json::from_str(&std::fs::read_to_string(input)?)?;
    let mut body = Body::from_record(&record, IdSource::new(), tolerance)?;
    let counts = |body: &Body| {
        format!(
            "{} vertices, {} edges, {} faces",
            body.vertices().len(),
            body.edges().len(),
            body.faces().len(),
        )
    };
    println!("before: {}", counts(&body));

    // Change it. An Euler operator either succeeds or leaves the body as it
    // was, so on failure there is nothing to undo.
    split::split_a_square_face(&mut body, tolerance)?;
    println!("after:  {}", counts(&body));

    // The operators keep the structure sound, but validate before saving
    // anyway: it is cheap, and it also checks positions.
    body.validate(tolerance)?;
    println!("validation passed");

    std::fs::write(output, json::to_json(&body)?)?;
    println!("wrote {}", output.to_string_lossy());
    Ok(())
}
