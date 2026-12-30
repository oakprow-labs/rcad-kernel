//! The public boolean: what comes back. What it refuses is in
//! `boolean_refusals`.

use construct::{Profile, ProfileCurve};
use geometry::{Frame, Line, Point3, RigidTransform, Vector3};
use numeric::Tolerance;
use rcad_kernel::{
    BooleanError, BooleanFault, BooleanOptions, BooleanResult, BooleanRole, Entry, Fate, Inventory,
    Kind, Operand, Operation, boolean, extrude_solid,
};
use test_bodies::placements::Placements;
use test_bodies::{block, cylinder};
use topology::{Body, IdSource, MeasureOptions};

const OPERATIONS: [Operation; 3] = [
    Operation::Union,
    Operation::Intersection,
    Operation::Subtraction,
];

pub(crate) fn tolerance() -> Tolerance {
    Tolerance::default()
}

pub(crate) fn frame(origin: [f64; 3], axis: [f64; 3], side: [f64; 3], t: Tolerance) -> Frame {
    Frame::new(
        Point3::new(origin[0], origin[1], origin[2]),
        Vector3::new(axis[0], axis[1], axis[2]),
        Vector3::new(side[0], side[1], side[2]),
        t,
    )
    .unwrap()
}

/// The body with its numbers from `ids`, as every body of one model has them.
pub(crate) fn of_model(ids: &IdSource, body: &Body) -> Body {
    let mut made = Body::new(ids.clone());
    made.copy_from_with_new_ids(body).unwrap();
    made
}

/// A box from `low` to `high`, along the axes.
pub(crate) fn boxed_at(ids: &IdSource, low: [f64; 3], high: [f64; 3], t: Tolerance) -> Body {
    let size = [0, 1, 2].map(|i| high[i] - low[i]);
    let place = frame(low, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], t);
    of_model(ids, &block(size, &place, t).unwrap().body)
}

pub(crate) fn boxed(ids: &IdSource, low: [f64; 3], high: [f64; 3]) -> Body {
    boxed_at(ids, low, high, tolerance())
}

/// A cylinder standing on `foot`, its seam towards `side`.
pub(crate) fn drum(
    ids: &IdSource,
    radius: f64,
    height: f64,
    foot: [f64; 3],
    axis: [f64; 3],
    side: [f64; 3],
) -> Body {
    let place = frame(foot, axis, side, tolerance());
    of_model(
        ids,
        &cylinder(radius, height, &place, tolerance()).unwrap().body,
    )
}

pub(crate) fn upright(ids: &IdSource, radius: f64, height: f64, foot: [f64; 3]) -> Body {
    drum(ids, radius, height, foot, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn run(a: Body, b: Body, operation: Operation) -> Result<BooleanResult, BooleanError> {
    boolean(a, b, operation, BooleanOptions::default())
}

fn made(a: &Body, b: &Body, operation: Operation) -> BooleanResult {
    match run(a.duplicate(), b.duplicate(), operation) {
        Ok(result) => result,
        Err(error) => panic!("{operation:?}: {error:?}"),
    }
}

fn volume(body: &Body) -> f64 {
    body.volume(&MeasureOptions::default()).unwrap().value()
}

fn assert_volume(result: &BooleanResult, want: f64, shells: usize) {
    assert_eq!(result.body().shells().len(), shells);
    if shells == 0 {
        assert_eq!(result.body().faces().len(), 0);
    } else {
        let found = volume(result.body());
        assert!((found - want).abs() < 1e-6, "{found}, not {want}");
    }
}

/// The polygon with these corners at `z`, pushed `height` up.
fn prism(ids: &IdSource, corners: &[[f64; 2]], z: f64, height: f64) -> Body {
    let at = |i: usize| {
        let [x, y] = corners[i % corners.len()];
        Point3::new(x, y, z)
    };
    let curves = (0..corners.len())
        .map(|i| Line::between(at(i), at(i + 1), tolerance()).unwrap())
        .map(ProfileCurve::Line)
        .collect();
    let profile = Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
    let up = Vector3::new(0.0, 0.0, height);
    let made = extrude_solid(&profile, up, tolerance(), IdSource::new()).unwrap();
    of_model(ids, made.body())
}

/// The faces, shells and volume of what comes back, or the kind of fault.
fn answer(a: Body, b: Body, operation: Operation) -> String {
    match run(a, b, operation) {
        Ok(result) => {
            let body = result.body();
            let held = if body.shells().is_empty() {
                0.0
            } else {
                volume(body)
            };
            let [faces, shells] = [body.faces().len(), body.shells().len()];
            format!("{faces} faces, {shells} shells, {held:.6}")
        }
        Err(error) => {
            let fault = format!("{:?}", error.fault());
            fault.split([' ', '(']).next().unwrap().to_owned()
        }
    }
}

// The two touch along the line y = 2, z = 3 only, with faces at right angles
// there.
#[test]
fn prisms_that_touch_along_a_line_answer_alike_however_they_are_turned() {
    let ids = IdSource::new();
    let notched = [[7.0, 6.0], [7.0, 2.0], [3.0, 2.0], [5.0, 4.0], [3.0, 6.0]];
    let trapezium = [[4.0, 2.0], [6.0, 2.0], [8.0, 0.0], [2.0, 0.0]];
    let a = prism(&ids, &notched, 3.0, 2.0);
    let b = prism(&ids, &trapezium, 0.0, 3.0);
    // Areas 12 and 8 by hand, heights 2 and 3: a volume of 24 each, which
    // neither loses to the other.
    for (a, b, faces) in [(&a, &b, 7), (&b, &a, 6)] {
        let [union, both, less] =
            OPERATIONS.map(|operation| answer(a.duplicate(), b.duplicate(), operation));
        assert_eq!(union, "NonManifoldResult");
        assert_eq!(both, "0 faces, 0 shells, 0.000000");
        assert_eq!(less, format!("{faces} faces, 1 shells, 24.000000"));
    }
    let mut places = Placements::new(31, 1.0, tolerance()).unwrap();
    for number in 0..24 {
        let at = places.general();
        let (z, x) = (at.z_axis(), at.x_axis());
        let turn = frame([0.0; 3], [z.x, z.y, z.z], [x.x, x.y, x.z], tolerance());
        let turn = RigidTransform::new(turn);
        let moved = |body: &Body| {
            let mut body = body.duplicate();
            body.transform(&turn, tolerance()).unwrap();
            body
        };
        for operation in OPERATIONS {
            for (a, b) in [(&a, &b), (&b, &a)] {
                let upright = answer(a.duplicate(), b.duplicate(), operation);
                let turned = answer(moved(a), moved(b), operation);
                assert_eq!(turned, upright, "turn {number}, {operation:?}");
            }
        }
    }
}

/// What a saved body holds, but for the counter that the two operands share.
pub(crate) fn saved(body: &Body) -> serde_json::Value {
    let mut saved = serde_json::to_value(body.record().unwrap()).unwrap();
    saved.as_object_mut().unwrap().remove("last_id");
    saved
}

pub(crate) fn corner_boxes() -> [Body; 2] {
    let ids = IdSource::new();
    [
        boxed(&ids, [0.0; 3], [10.0; 3]),
        boxed(&ids, [5.0; 3], [15.0; 3]),
    ]
}

pub(crate) fn apart_boxes() -> [Body; 2] {
    let ids = IdSource::new();
    [
        boxed(&ids, [0.0; 3], [2.0; 3]),
        boxed(&ids, [5.0; 3], [8.0; 3]),
    ]
}

#[test]
fn each_operation_on_two_boxes_gives_the_volume_of_its_closed_form() {
    let [a, b] = corner_boxes();
    let cases = [
        (Operation::Union, 1875.0),
        (Operation::Intersection, 125.0),
        (Operation::Subtraction, 875.0),
    ];
    for (operation, want) in cases {
        assert_volume(&made(&a, &b, operation), want, 1);
        assert_volume(&made(&b, &a, operation), want, 1);
    }
}

#[test]
fn a_drill_through_a_plate_leaves_a_hole() {
    let ids = IdSource::new();
    let plate = boxed(&ids, [-10.0, -10.0, 0.0], [10.0, 10.0, 4.0]);
    let drill = upright(&ids, 3.0, 8.0, [0.0, 0.0, -2.0]);
    let result = made(&plate, &drill, Operation::Subtraction);
    assert_volume(&result, 1600.0 - 36.0 * std::f64::consts::PI, 1);
    // The plate's six faces and the wall of the hole.
    assert_eq!(result.body().faces().len(), 7);
}

#[test]
fn separate_pieces_are_one_body_with_a_shell_each() {
    let [a, b] = apart_boxes();
    assert_volume(&made(&a, &b, Operation::Union), 35.0, 2);
    let ids = IdSource::new();
    let bar = boxed(&ids, [0.0; 3], [10.0; 3]);
    let slab = boxed(&ids, [4.0, -1.0, -1.0], [6.0, 11.0, 11.0]);
    assert_volume(&made(&bar, &slab, Operation::Subtraction), 800.0, 2);
}

#[test]
fn an_empty_result_is_a_body_with_no_shells() {
    let [a, b] = apart_boxes();
    assert_volume(&made(&a, &b, Operation::Intersection), 0.0, 0);
    let ids = IdSource::new();
    let small = boxed(&ids, [1.0; 3], [2.0; 3]);
    let large = boxed(&ids, [0.0; 3], [3.0; 3]);
    assert_volume(&made(&small, &large, Operation::Subtraction), 0.0, 0);
}

/// Unit boxes that each rest with a corner on the top of a plate of 16 by 16 by
/// 4, in a grid of 3 by 3 about its middle: above the top, or else under it.
fn resting_grid(ids: &IdSource, rises: bool) -> Body {
    let up = if rises { 1.0 } else { -1.0 } / 3.0_f64.sqrt();
    let (a, b) = (6.0_f64.sqrt().recip(), up.signum() / 2.0_f64.sqrt());
    let mut grid = Body::new(ids.clone());
    for x in [4.0, 8.0, 12.0] {
        for y in [4.0, 8.0, 12.0] {
            let place = frame([x, y, 4.0], [-a, -b, up], [2.0 * a, 0.0, up], tolerance());
            let corner = block([1.0; 3], &place, tolerance()).unwrap().body;
            grid.copy_from_with_new_ids(&corner).unwrap();
        }
    }
    grid
}

// Nine places of one face are touched: the middle, where a point is looked for
// first, and those where it is looked for next.
#[test]
fn corners_that_rest_on_many_places_of_a_face_are_all_kept_away_from() {
    let ids = IdSource::new();
    let plate = boxed(&ids, [0.0; 3], [16.0, 16.0, 4.0]);
    let above = resting_grid(&ids, true);
    let under = resting_grid(&ids, false);
    // The volume and the shells, or `None` where the result would come to the
    // touched points twice. Union, intersection, plate less grid, grid less plate.
    for (grid, wanted) in [
        (
            &above,
            [None, Some((0.0, 0)), Some((1024.0, 1)), Some((9.0, 9))],
        ),
        (
            &under,
            [Some((1024.0, 1)), Some((9.0, 9)), None, Some((0.0, 0))],
        ),
    ] {
        let pairs = [
            (&plate, grid, Operation::Union),
            (&plate, grid, Operation::Intersection),
            (&plate, grid, Operation::Subtraction),
            (grid, &plate, Operation::Subtraction),
            (grid, &plate, Operation::Union),
            (grid, &plate, Operation::Intersection),
        ];
        for ((a, b, operation), want) in pairs.into_iter().zip(wanted.into_iter().chain(wanted)) {
            match (run(a.duplicate(), b.duplicate(), operation), want) {
                (Ok(result), Some((volume, shells))) => assert_volume(&result, volume, shells),
                (Err(error), None) => assert!(
                    matches!(error.fault(), BooleanFault::NonManifoldResult { .. }),
                    "{error:?}"
                ),
                (found, want) => panic!("{operation:?}, not {want:?}: {found:?}"),
            }
        }
    }
}

#[test]
fn a_tool_that_misses_leaves_the_target_and_is_reported_removed() {
    let [a, b] = apart_boxes();
    let result = made(&a, &b, Operation::Subtraction);
    assert_eq!(saved(result.body())["faces"], saved(&a)["faces"]);
    assert_volume(&result, 8.0, 1);
    for entity in Inventory::of(&b).iter() {
        assert!(result.report().fates()[&entity].contains(&Fate::Removed));
    }
}

#[test]
fn an_empty_body_is_taken_as_either_operand() {
    let [a, b] = apart_boxes();
    let empty = made(&a, &b, Operation::Intersection).into_body();
    let ids = IdSource::new();
    let full = boxed(&ids, [0.0; 3], [2.0; 3]);
    let fresh = Body::new(ids.clone());
    let cases = [
        (Operation::Union, [8.0, 8.0]),
        (Operation::Intersection, [0.0, 0.0]),
        // The box minus nothing, and nothing minus the box.
        (Operation::Subtraction, [8.0, 0.0]),
    ];
    let again = boxed(&IdSource::new(), [0.0; 3], [2.0; 3]);
    let used = of_model(&IdSource::new(), &empty);
    for (operation, wanted) in cases {
        for (nothing, full) in [(&fresh, &full), (&used, &again)] {
            for (order, want) in wanted.into_iter().enumerate() {
                let result = match order {
                    0 => made(full, nothing, operation),
                    _ => made(nothing, full, operation),
                };
                assert_volume(&result, want, usize::from(want > 0.0));
            }
        }
        assert_volume(&made(&fresh, &used, operation), 0.0, 0);
    }
}

#[test]
fn the_report_accounts_for_every_entity_with_its_role() {
    let [a, b] = corner_boxes();
    let operands = [Inventory::of(&a), Inventory::of(&b)];
    for operation in OPERATIONS {
        let result = made(&a, &b, operation);
        let report = result.report();
        report
            .check(&operands, &Inventory::of(result.body()), 0)
            .unwrap();
        let mut roles = [0; 2];
        for (entity, entry) in report.entries() {
            if let Entry::Made { role, from, .. } = entry {
                assert!(!from.is_empty());
                match role {
                    BooleanRole::IntersectionEdge { .. } => {
                        assert_eq!(entity.kind, Kind::Edge);
                        assert_eq!(from.len(), 2);
                        roles[0] += 1;
                    }
                    BooleanRole::IntersectionVertex { .. } => {
                        assert_eq!(entity.kind, Kind::Vertex);
                        roles[1] += 1;
                    }
                    _ => panic!("a role that is not known: {role:?}"),
                }
            }
        }
        // Where two corners overlap, the surfaces meet in a skew hexagon.
        assert_eq!(roles, [6, 6], "{operation:?}");
        for operand in &operands {
            for entity in operand.iter() {
                assert!(report.fates().contains_key(&entity), "{entity:?}");
            }
        }
    }
}

#[test]
fn the_result_hands_over_its_body_and_prints() {
    let [a, b] = corner_boxes();
    let result = made(&a, &b, Operation::Union);
    let faces = result.body().faces().len();
    assert!(format!("{result:?}").contains(&format!("{faces} faces")));
    assert_eq!(result.into_body().faces().len(), faces);
}

#[test]
fn the_options_are_cloned_to_be_used_again() {
    let options = BooleanOptions::default().with_tolerance(Tolerance::new(1e-6, 1e-11).unwrap());
    let [a, b] = corner_boxes();
    let kept = options.clone();
    boolean(a, b, Operation::Union, options).unwrap();
    assert_eq!(kept.tolerance().linear(), 1e-6);
}

/// Compiles only for a type that threads can hand over and share.
fn crosses_threads<T: Send + Sync>() {}

#[test]
fn what_a_boolean_takes_and_gives_crosses_threads() {
    crosses_threads::<Operation>();
    crosses_threads::<Operand>();
    crosses_threads::<BooleanOptions>();
    crosses_threads::<BooleanResult>();
    crosses_threads::<BooleanRole>();
    crosses_threads::<BooleanError>();
    crosses_threads::<BooleanFault>();
}
