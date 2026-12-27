//! Operands that each have an ID source of their own, so that one number can be
//! given to something of each.

use super::history::{Told, history, recorded, share_an_id, told};
use super::touching::ridge;
use super::*;
use crate::{BooleanOptions, Inventory, ReportError, check_operands};
use topology::{BodyRecord, Entity};

/// A body saved and loaded on its own, from a source that has given out the
/// numbers up to `last`.
fn loaded(body: &Body, last: Option<u64>) -> Body {
    let mut saved = serde_json::to_value(body.record().unwrap()).unwrap();
    if let Some(last) = last {
        saved["last_id"] = last.into();
    }
    let saved: BodyRecord = serde_json::from_value(saved).unwrap();
    Body::from_record(&saved, IdSource::new(), tolerance()).unwrap()
}

/// How many numbers the body and all that shares its source have taken.
fn last_of(body: &Body) -> u64 {
    let saved = serde_json::to_value(body.record().unwrap()).unwrap();
    saved["last_id"].as_u64().unwrap()
}

/// The body with the numbers that follow `base`.
pub(super) fn numbered_after(body: &Body, base: u64) -> Body {
    let ids = IdSource::new();
    let mut before = Body::new(ids.clone());
    before.copy_from_with_new_ids(body).unwrap();
    let count = last_of(&before);
    if base == 0 {
        return before;
    }
    assert!(base >= count);
    let source = loaded(&before, Some(base));
    let mut numbered = source.duplicate();
    let faces: Vec<_> = numbered.faces().iter().map(|(face, _)| face).collect();
    numbered.remove_faces(&faces).unwrap();
    numbered.copy_from_with_new_ids(body).unwrap();
    assert_eq!(last_of(&numbered), base + count);
    numbered
}

/// The body with new numbers for all but the vertex at `at`, after its others.
fn renewed_but(mut body: Body, at: Point3) -> Body {
    let vertices = body.vertices().iter();
    let others = vertices.filter(|(_, vertex)| (vertex.position() - at).length() > T);
    let mut others: Vec<_> = others.map(|(v, _)| Entity::Vertex(v)).collect();
    assert_eq!(others.len() + 1, body.vertices().len());
    others.extend(body.edges().iter().map(|(e, _)| Entity::Edge(e)));
    others.extend(body.faces().iter().map(|(f, _)| Entity::Face(f)));
    for entity in others {
        body.renew_id(entity).unwrap();
    }
    body
}

// One model is saved and its two bodies are loaded each on its own. No number is
// in both, but both sources go on from the same one.
#[test]
fn a_number_given_to_a_piece_of_each_operand_is_refused() {
    let (low, high) = (ridge(false, 10.0, 0.0), ridge(true, 9.0, 6.0));
    for solids in [[&low, &high], [&high, &low]] {
        let bodies = on_one_source(solids.map(|s| &s.body), 0).map(|body| loaded(&body, None));
        assert!(!share_an_id(&bodies));
        let options = BooleanOptions::default().with_tolerance(tolerance());
        let [first, second] = bodies;
        let (first, second) = check_operands(first, second, options).unwrap();
        let case = Case::build([first, second], None).unwrap();
        let made = case.make(Operation::Subtraction).unwrap();
        let error = recorded(&case, &made).map(|_| ()).unwrap_err();
        let AssembleError::SharedNewId { entity } = error else {
            panic!("{error:?}");
        };
        for (body, split) in case.bodies.iter().zip(&case.splits) {
            let has = |body| Inventory::of(body).iter().any(|of| of.id == entity.id);
            assert!(has(&split.body) && !has(body));
        }
    }
}

// The numbers of the second go past those that splitting gives to the first, one
// by one, and at last share none with them.
#[test]
fn a_history_with_unrelated_ids_is_right_or_refused() {
    let low = ridge(false, 10.0, 0.0);
    // Its lowest edge rests on the top edge of the first, off the middle of both.
    let s = 0.5_f64.sqrt();
    let place = frame(&world(), [1.0, -8.0, 6.0], [0.0, 1.0, 0.0], [s, 0.0, s]);
    let w = 3.0 * s;
    let bar = boxed(&place, [-w, -w, 0.0], [w, w, 18.0]);
    // Its lowest corner does.
    let [z, x] = [[3.0, -6.0, 2.0], [2.0, 3.0, 6.0]].map(|way| way.map(|c| c / 7.0));
    let place = frame(&world(), [1.0, 0.0, 3.0], z, x);
    let tip = boxed(&place, [0.0; 3], [1.0, 2.0, 3.0]);
    // With the last, the new vertex on the edge gets the number of the corner that
    // rests there, and nothing else gets one of the second.
    for (other, renew) in [(&bar, false), (&tip, false), (&tip, true)] {
        for swapped in [false, true] {
            let operation = Operation::Subtraction;
            let mut sites = same::Sites::default();
            let mut of = |mut bodies: [Body; 2]| -> Result<Told, AssembleError> {
                if swapped {
                    bodies.reverse();
                }
                let case = Case::build(bodies, None).unwrap();
                let found = recorded(&case, &case.make(operation)?)?;
                Ok(told(&mut sites, &case, &found))
            };
            let want = of(on_one_source([&low.body, &other.body], 0)).unwrap();
            let count = last_of(&numbered_after(&low.body, 0));
            let mut refused = 0;
            for base in count..=2 * count + 10 {
                let first = loaded(&numbered_after(&low.body, 0), Some(2 * count));
                let mut second = numbered_after(&other.body, base);
                if renew {
                    second = renewed_but(second, p([1.0, 0.0, 3.0]));
                }
                match of([first, second]) {
                    Ok(found) => assert_eq!(found, want, "{base}"),
                    Err(
                        AssembleError::SharedNewId { .. }
                        | AssembleError::History(ReportError::NewEntityReusesId { .. }),
                    ) => refused += 1,
                    Err(error) => panic!("{base}: {error:?}"),
                }
            }
            assert!(refused > 0);
            let first = numbered_after(&low.body, 0);
            let far = numbered_after(&other.body, 100 * count);
            assert_eq!(of([first, far]).unwrap(), want);
        }
    }
}

#[test]
fn unrelated_ids_that_do_not_meet_give_the_same_history() {
    let [a, b] = &boxes::corner(&world(), 1.0).solids;
    let mut sites = same::Sites::default();
    let mut of = |bodies, operation| {
        let case = Case::build(bodies, None).unwrap();
        told(&mut sites, &case, &history(&case, operation))
    };
    for operation in OPERATIONS {
        let want = of(on_one_source([&a.body, &b.body], 0), operation);
        // Joining the two moves the source of the first on past the second's.
        let far = [numbered_after(&a.body, 0), numbered_after(&b.body, 10_000)];
        assert_eq!(of(far, operation), want);
    }
}
