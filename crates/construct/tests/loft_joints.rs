//! Part c of P4-13: the joints between the segments of a section, and the
//! seam of a section that closes on itself.
//!
//! - A joint is the gap between segment `s`'s last control point and segment
//!   `s + 1`'s first. `gap < linear` is joined (and snapped), `gap >= linear`
//!   is `SectionNotJoined { section, joint, gap }`: the first section, then the
//!   first joint in it.
//! - For two or more segments a section is closed iff its seam gap (last
//!   segment's last point to segment 0's first) is `< linear`; an open and a
//!   closed section are `MixedClosure { open, closed }` with the lowest of each.
//! - Order: `make_compatible`'s errors, `SectionNotJoined`, `MixedClosure`,
//!   `SectionsTooClose`.
//! - A joined joint is snapped: segment `s + 1`'s first control point becomes
//!   segment `s`'s last, bit for bit; a closed section's last point becomes
//!   segment 0's first. `Loft::sections` holds the snapped curves.
//!
//! The sections are built so that every gap is exactly representable: a joint
//! gap runs along y from a point whose y is 0, a seam gap along x from a point
//! whose x is 0, so `hypot` returns the offset itself.
//!
//! Written before the implementation. Helpers are local to this file.

use geometry::Point3;
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};
use rcad_construct::{ConstructError, Loft, LoftOptions, loft};

// ---- helpers ---------------------------------------------------------------

fn tol() -> Tolerance {
    Tolerance::default()
}

fn linear() -> f64 {
    tol().linear()
}

fn next_up(x: f64) -> f64 {
    f64::from_bits(x.to_bits() + 1)
}

fn next_down(x: f64) -> f64 {
    f64::from_bits(x.to_bits() - 1)
}

/// A degree-1 segment from `a` to `b`, weights 1.
fn seg(a: [f64; 3], b: [f64; 3]) -> NurbsCurve {
    NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![Point3::new(a[0], a[1], a[2]), Point3::new(b[0], b[1], b[2])],
        vec![1.0, 1.0],
    )
    .unwrap()
}

/// Two segments at height `z`:
///
/// - segment 0 from `(0, 0, z)` to `(5, 0, z)`;
/// - segment 1 from `(5, joint, z)` to `(seam, 0, z)`.
///
/// Joint gap: `joint` (along y, from y = 0). Seam gap: `seam` (along x, from
/// x = 0). A `seam` of 1 or more is open.
fn two(z: f64, joint: f64, seam: f64) -> Vec<NurbsCurve> {
    vec![
        seg([0.0, 0.0, z], [5.0, 0.0, z]),
        seg([5.0, joint, z], [seam, 0.0, z]),
    ]
}

/// Three segments at height `z`: `(0,0) -> (5,0)`, `(5, j0) -> (10, 0)`,
/// `(10, j1) -> (seam, 0)`. Joint gaps `j0`, `j1`; seam gap `seam`.
fn three(z: f64, j0: f64, j1: f64, seam: f64) -> Vec<NurbsCurve> {
    vec![
        seg([0.0, 0.0, z], [5.0, 0.0, z]),
        seg([5.0, j0, z], [10.0, 0.0, z]),
        seg([10.0, j1, z], [seam, 0.0, z]),
    ]
}

fn run(sections: &[Vec<NurbsCurve>]) -> Result<Loft, ConstructError> {
    loft(sections, LoftOptions::default(), tol())
}

fn bits(p: Point3) -> [u64; 3] {
    [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]
}

fn first_point(l: &Loft, section: usize, segment: usize) -> Point3 {
    l.pieces()[0].sections[section][segment]
        .curve
        .control_points()[0]
}

fn last_point(l: &Loft, section: usize, segment: usize) -> Point3 {
    *l.pieces()[0].sections[section][segment]
        .curve
        .control_points()
        .last()
        .unwrap()
}

/// Three sections of two segments at z = 0, 1, 2 with the given joints and
/// seams.
fn stack2(joints: [f64; 3], seams: [f64; 3]) -> Vec<Vec<NurbsCurve>> {
    (0..3).map(|k| two(k as f64, joints[k], seams[k])).collect()
}

// ---- joint gap: gap < linear joined, gap >= linear refused ------------------------

#[test]
fn a_joint_gap_of_next_down_of_linear_is_joined() {
    let g = next_down(linear());
    assert!(g < linear());
    let l = run(&stack2([g, g, g], [1.0; 3])).unwrap();
    assert_eq!(l.pieces()[0].surfaces.len(), 2);
}

#[test]
fn a_joint_gap_of_exactly_linear_is_not_joined() {
    // `gap >= linear` refuses: equal counts as not joined.
    assert_eq!(
        run(&stack2([linear(), 0.0, 0.0], [1.0; 3])).unwrap_err(),
        ConstructError::SectionNotJoined {
            section: 0,
            joint: 0,
            gap: linear()
        }
    );
}

#[test]
fn a_joint_gap_of_next_up_of_linear_is_not_joined() {
    let g = next_up(linear());
    assert_eq!(
        run(&stack2([0.0, 0.0, g], [1.0; 3])).unwrap_err(),
        ConstructError::SectionNotJoined {
            section: 2,
            joint: 0,
            gap: g
        }
    );
}

#[test]
fn a_joint_gap_of_zero_is_joined() {
    assert!(run(&stack2([0.0; 3], [1.0; 3])).is_ok());
}

#[test]
fn the_threshold_follows_the_tolerance_given() {
    let t = Tolerance::new(0.5, tol().angular()).unwrap();
    let make = |g: f64| stack2([g, g, g], [10.0; 3]);
    assert!(loft(&make(next_down(0.5)), LoftOptions::default(), t).is_ok());
    assert_eq!(
        loft(&make(0.5), LoftOptions::default(), t).unwrap_err(),
        ConstructError::SectionNotJoined {
            section: 0,
            joint: 0,
            gap: 0.5
        }
    );
}

#[test]
fn a_gap_in_the_last_section_is_found_there() {
    // Each section in turn carries the bad joint.
    for k in 0..3 {
        let mut joints = [0.0; 3];
        joints[k] = linear();
        assert_eq!(
            run(&stack2(joints, [1.0; 3])).unwrap_err(),
            ConstructError::SectionNotJoined {
                section: k,
                joint: 0,
                gap: linear()
            },
            "section {k}"
        );
    }
}

// ---- order: by section first, then by joint -----------------------------------------

fn three_stack(joints: [[f64; 2]; 3]) -> Vec<Vec<NurbsCurve>> {
    (0..3)
        .map(|k| three(k as f64, joints[k][0], joints[k][1], 40.0))
        .collect()
}

#[test]
fn the_first_section_comes_before_the_first_joint() {
    // Section 0's joint 1 is bad, and section 1's joint 0 is bad. By section
    // first: (0, 1). By joint first it would be (1, 0).
    let bad = linear();
    assert_eq!(
        run(&three_stack([[0.0, bad], [bad, 0.0], [0.0, 0.0]])).unwrap_err(),
        ConstructError::SectionNotJoined {
            section: 0,
            joint: 1,
            gap: bad
        }
    );
}

#[test]
fn within_a_section_the_first_joint_is_named() {
    let (a, b) = (linear(), next_up(linear()));
    assert_eq!(
        run(&three_stack([[a, b], [0.0, 0.0], [0.0, 0.0]])).unwrap_err(),
        ConstructError::SectionNotJoined {
            section: 0,
            joint: 0,
            gap: a
        }
    );
    assert_eq!(
        run(&three_stack([[0.0, 0.0], [0.0, b], [0.0, 0.0]])).unwrap_err(),
        ConstructError::SectionNotJoined {
            section: 1,
            joint: 1,
            gap: b
        }
    );
}

#[test]
fn of_two_sections_with_the_same_bad_joint_the_lower_is_named() {
    let bad = linear();
    assert_eq!(
        run(&three_stack([[0.0, 0.0], [0.0, bad], [0.0, bad]])).unwrap_err(),
        ConstructError::SectionNotJoined {
            section: 1,
            joint: 1,
            gap: bad
        }
    );
}

#[test]
fn three_segments_joined_just_under_the_limit_are_accepted() {
    let g = next_down(linear());
    let l = run(&three_stack([[g, g]; 3])).unwrap();
    assert_eq!(l.pieces()[0].surfaces.len(), 3);
}

// ---- snapping: the joint's first point becomes the earlier segment's last ----------------

#[test]
fn a_joined_joint_is_snapped_bit_for_bit_to_the_earlier_segment() {
    let g = next_down(linear());
    let l = run(&stack2([g, g, g], [1.0; 3])).unwrap();
    for k in 0..3 {
        assert_eq!(
            bits(first_point(&l, k, 1)),
            bits(last_point(&l, k, 0)),
            "section {k}"
        );
        // The earlier segment's own end is where it was.
        assert_eq!(
            bits(last_point(&l, k, 0)),
            bits(Point3::new(5.0, 0.0, k as f64))
        );
        // The seam is open: the last point is not moved.
        assert_eq!(
            bits(last_point(&l, k, 1)),
            bits(Point3::new(1.0, 0.0, k as f64))
        );
    }
}

#[test]
fn a_gap_below_the_limit_on_either_side_is_snapped_the_same_way() {
    // The later segment's start is below the joint (negative y) this time.
    let g = -next_down(linear());
    let l = run(&stack2([g, g, g], [1.0; 3])).unwrap();
    for k in 0..3 {
        assert_eq!(bits(first_point(&l, k, 1)), bits(last_point(&l, k, 0)));
    }
}

#[test]
fn neighbouring_surfaces_share_the_snapped_boundary_bit_for_bit() {
    // Surface 0's last u column equals surface 1's first u column: net index
    // i * n_v + j, with n_u = 2 for these degree-1 segments.
    let g = next_down(linear());
    let l = run(&stack2([g, -g, g], [1.0; 3])).unwrap();
    let (a, b) = (&l.pieces()[0].surfaces[0], &l.pieces()[0].surfaces[1]);
    let n_v = a.v_knots().control_point_count();
    assert_eq!(a.v_knots(), b.v_knots());
    for j in 0..n_v {
        let (p, q) = (a.control_points()[n_v + j], b.control_points()[j]);
        assert_eq!(bits(p), bits(q), "row {j}");
        assert_eq!(a.weights()[n_v + j].to_bits(), b.weights()[j].to_bits());
    }
}

#[test]
fn a_joint_at_zero_gap_changes_nothing() {
    let l = run(&stack2([0.0; 3], [1.0; 3])).unwrap();
    for k in 0..3 {
        assert_eq!(
            bits(first_point(&l, k, 1)),
            bits(Point3::new(5.0, 0.0, k as f64))
        );
    }
}

#[test]
fn the_snapped_curves_decide_the_section_distance() {
    // Both sections are the same curves but for the joint: section 0's second
    // segment starts at y = -g, section 1's at y = +g, g = next_down(linear).
    // Before snapping they are 2g >= linear apart; after it, both start at
    // y = 0 and the sections coincide: SectionsTooClose with distance 0 (the
    // spec snaps in step 4, before the distances of step 5).
    let g = next_down(linear());
    assert!(2.0 * g >= linear());
    let sections = vec![two(0.0, -g, 1.0), two(0.0, g, 1.0)];
    assert_eq!(
        run(&sections).unwrap_err(),
        ConstructError::SectionsTooClose {
            first: 0,
            distance: 0.0
        }
    );
}

// ---- the seam: closed iff gap < linear -------------------------------------------------

#[test]
fn a_seam_gap_of_next_down_of_linear_is_closed_and_snapped() {
    let g = next_down(linear());
    let l = run(&stack2([0.0; 3], [g; 3])).unwrap();
    for k in 0..3 {
        assert_eq!(
            bits(last_point(&l, k, 1)),
            bits(first_point(&l, k, 0)),
            "section {k}: the last point is segment 0's first"
        );
        assert_eq!(
            bits(first_point(&l, k, 0)),
            bits(Point3::new(0.0, 0.0, k as f64))
        );
    }
}

#[test]
fn a_seam_gap_of_exactly_linear_is_open_and_not_snapped() {
    // `seam < linear` is closed; equal is open.
    let l = run(&stack2([0.0; 3], [linear(); 3])).unwrap();
    for k in 0..3 {
        assert_eq!(
            bits(last_point(&l, k, 1)),
            bits(Point3::new(linear(), 0.0, k as f64)),
            "section {k}"
        );
    }
}

#[test]
fn a_seam_gap_of_next_up_of_linear_is_open() {
    let g = next_up(linear());
    let l = run(&stack2([0.0; 3], [g; 3])).unwrap();
    assert_eq!(bits(last_point(&l, 0, 1)), bits(Point3::new(g, 0.0, 0.0)));
}

#[test]
fn a_closed_loft_shares_its_last_boundary_with_its_first() {
    // The last surface's last u column equals the first surface's first.
    let g = next_down(linear());
    let l = run(&stack2([0.0; 3], [g; 3])).unwrap();
    let (first, last) = (
        &l.pieces()[0].surfaces[0],
        l.pieces()[0].surfaces.last().unwrap(),
    );
    let n_v = first.v_knots().control_point_count();
    let n_u = last.u_knots().control_point_count();
    for j in 0..n_v {
        let p = last.control_points()[(n_u - 1) * n_v + j];
        let q = first.control_points()[j];
        assert_eq!(bits(p), bits(q), "row {j}");
        assert_eq!(
            last.weights()[(n_u - 1) * n_v + j].to_bits(),
            first.weights()[j].to_bits()
        );
    }
}

#[test]
fn three_segments_close_by_the_last_segments_end() {
    let g = next_down(linear());
    let closed: Vec<_> = (0..3).map(|k| three(k as f64, 0.0, 0.0, g)).collect();
    let l = run(&closed).unwrap();
    for k in 0..3 {
        assert_eq!(bits(last_point(&l, k, 2)), bits(first_point(&l, k, 0)));
    }
    let open: Vec<_> = (0..3)
        .map(|k| three(k as f64, 0.0, 0.0, linear()))
        .collect();
    let l = run(&open).unwrap();
    assert_eq!(
        bits(last_point(&l, 0, 2)),
        bits(Point3::new(linear(), 0.0, 0.0))
    );
}

// ---- mixing closed and open sections -------------------------------------------------------

#[test]
fn a_closed_section_beside_an_open_one_is_mixed_at_the_threshold() {
    let g = next_down(linear());
    // [closed, open at the threshold].
    assert_eq!(
        run(&[two(0.0, 0.0, g), two(1.0, 0.0, linear())]).unwrap_err(),
        ConstructError::MixedClosure { open: 1, closed: 0 }
    );
    // [open at the threshold, closed].
    assert_eq!(
        run(&[two(0.0, 0.0, linear()), two(1.0, 0.0, g)]).unwrap_err(),
        ConstructError::MixedClosure { open: 0, closed: 1 }
    );
}

#[test]
fn mixed_closure_names_the_lowest_open_and_the_lowest_closed() {
    let c = next_down(linear());
    let o = linear();
    let make = |seams: &[f64]| -> Vec<Vec<NurbsCurve>> {
        seams
            .iter()
            .enumerate()
            .map(|(k, &s)| two(k as f64, 0.0, s))
            .collect()
    };
    assert_eq!(
        run(&make(&[c, c, o, o, c])).unwrap_err(),
        ConstructError::MixedClosure { open: 2, closed: 0 }
    );
    assert_eq!(
        run(&make(&[o, o, c, c, o])).unwrap_err(),
        ConstructError::MixedClosure { open: 0, closed: 2 }
    );
    assert_eq!(
        run(&make(&[c, o, o, c])).unwrap_err(),
        ConstructError::MixedClosure { open: 1, closed: 0 }
    );
}

#[test]
fn all_closed_and_all_open_stacks_are_not_mixed() {
    assert!(run(&stack2([0.0; 3], [0.0; 3])).is_ok());
    assert!(run(&stack2([0.0; 3], [linear(); 3])).is_ok());
    assert!(run(&stack2([0.0; 3], [100.0; 3])).is_ok());
}

// ---- the order of the checks -------------------------------------------------------------------

#[test]
fn make_compatible_errors_come_before_a_joint_error() {
    // Section 0's joint is bad; section 2's second segment has unequal end
    // weights. make_compatible runs first, on each segment.
    let bad = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![Point3::new(5.0, 0.0, 2.0), Point3::new(1.0, 0.0, 2.0)],
        vec![1.0, 2.0],
    )
    .unwrap();
    let sections = vec![
        two(0.0, linear(), 1.0),
        two(1.0, 0.0, 1.0),
        vec![seg([0.0, 0.0, 2.0], [5.0, 0.0, 2.0]), bad],
    ];
    assert_eq!(
        run(&sections).unwrap_err(),
        ConstructError::UnequalEndWeights {
            index: 2,
            first: 1.0,
            last: 2.0
        }
    );
}

#[test]
fn a_joint_error_comes_before_mixed_closure_whichever_section_it_is_in() {
    // Sections 0 (closed) and 1 (open) are mixed; section 2 has a bad joint.
    // The joints of all sections are checked before any seam.
    let g = next_down(linear());
    let sections = vec![
        two(0.0, 0.0, g),
        two(1.0, 0.0, 1.0),
        two(2.0, linear(), 1.0),
    ];
    assert_eq!(
        run(&sections).unwrap_err(),
        ConstructError::SectionNotJoined {
            section: 2,
            joint: 0,
            gap: linear()
        }
    );
}

#[test]
fn mixed_closure_comes_before_sections_too_close() {
    // Sections 1 and 2 coincide (too close); sections 0 and 1 are mixed.
    let g = next_down(linear());
    let sections = vec![two(0.0, 0.0, g), two(1.0, 0.0, 1.0), two(1.0, 0.0, 1.0)];
    assert_eq!(
        run(&sections).unwrap_err(),
        ConstructError::MixedClosure { open: 1, closed: 0 }
    );
    // Without the mix, the same coincident pair is what is reported.
    let sections = vec![two(0.0, 0.0, 1.0), two(1.0, 0.0, 1.0), two(1.0, 0.0, 1.0)];
    assert_eq!(
        run(&sections).unwrap_err(),
        ConstructError::SectionsTooClose {
            first: 1,
            distance: 0.0
        }
    );
}

#[test]
fn a_joint_error_comes_before_sections_too_close() {
    let sections = vec![two(0.0, 0.0, 1.0), two(0.0, linear(), 1.0)];
    assert_eq!(
        run(&sections).unwrap_err(),
        ConstructError::SectionNotJoined {
            section: 1,
            joint: 0,
            gap: linear()
        }
    );
}

#[test]
fn single_segment_sections_have_no_joints_to_refuse() {
    // m = 1: no joint, and closure is make_compatible's business.
    let far = |z: f64| vec![seg([0.0, 0.0, z], [100.0, 0.0, z])];
    assert!(run(&[far(0.0), far(1.0)]).is_ok());
}
