//! Writing a body as JSON, the same way everywhere.
//!
//! Shared by the examples and `tests/examples.rs`, so that what the examples
//! write is what the tests compare.

use rcad_topology::Body;

/// `body` as pretty JSON, ending in a newline.
pub fn to_json(body: &Body) -> Result<String, Box<dyn std::error::Error>> {
    let record = body.record()?;
    Ok(serde_json::to_string_pretty(&record)? + "\n")
}
