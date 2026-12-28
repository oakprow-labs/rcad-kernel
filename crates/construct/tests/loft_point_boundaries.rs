//! Part 2 of P4-14 (boundaries): a section that is one point.
//!
//! Thresholds (the comparison is named in each test):
//!
//! - a point is allowed at section `0` and `n - 1` only; at any inner index
//!   `1 <= k <= n - 2` it is `InnerPointSection { section: k }` (the lowest),
//!   sharp or not; a point at an end that is marked sharp is
//!   `SharpEndSection`, which comes first;
//! - two point sections and nothing else is `NoSegments`;
//! - a point row is too close to its neighbour iff `d < linear` (`<`), where
//!   `d` is the neighbour's farthest control point from the point; the pair
//!   is named with the global index (`first = 0` for a first point,
//!   `first = n - 2` for a last point);
//! - point rows are left out of the joint and closure checks;
//! - segment count and joint errors use global section indices; the errors
//!   of `make_compatible` use the position among the curve sections;
//! - a weight is accepted iff `w > 0 && finite`, also with a point end.
//!
//! Written before the implementation (the dev adds `LoftSection::point`,
//! `CollapsedSides`, `Loft::collapsed` and `ConstructError::InnerPointSection`).
//! The names are provisional. Helpers are local to this file.

use geometry::Point3;
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};
use rcad_construct::{
    CollapsedSides, ConstructError, LoftOptions, LoftPiece, LoftSection, loft_sections,
};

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

fn bezier(points: &[[f64; 3]], weights: &[f64]) -> NurbsCurve {
    let degree = points.len() - 1;
    let mut knots = vec![0.0; degree + 1];
    knots.extend(vec![1.0; degree + 1]);
    NurbsCurve::new(
        KnotVector::new(degree, knots).unwrap(),
        points
            .iter()
            .map(|p| Point3::new(p[0], p[1], p[2]))
            .collect(),
        weights.to_vec(),
    )
    .unwrap()
}

fn line(x0: f64, z: f64) -> NurbsCurve {
    bezier(&[[x0, 0.0, z], [x0 + 1.0, 0.0, z]], &[1.0, 1.0])
}

fn chain(m: usize, z: f64) -> Vec<NurbsCurve> {
    (0..m).map(|s| line(s as f64, z)).collect()
}

fn loop_at(x0: f64, z: f64) -> NurbsCurve {
    bezier(
        &[[x0, 0.0, z], [x0 + 1.0, 1.0, z], [x0, 0.0, z]],
        &[1.0, 1.0, 1.0],
    )
}

/// A one-segment curve section at height `z`.
fn at(z: f64) -> LoftSection {
    LoftSection::curves(vec![line(0.0, z)])
}

/// The origin as a point section.
fn origin() -> LoftSection {
    LoftSection::point(Point3::new(0.0, 0.0, 0.0))
}

fn point_at(x: f64, y: f64, z: f64) -> LoftSection {
    LoftSection::point(Point3::new(x, y, z))
}

/// A line along x through `(+-d, 0, z)`: its control points are exactly `d`
/// from the origin (when `z = 0`), and its ends `2 d` apart (open for
/// `d >= linear / 2`).
fn spread(z: f64, d: f64) -> LoftSection {
    LoftSection::curves(vec![bezier(&[[-d, 0.0, z], [d, 0.0, z]], &[1.0, 1.0])])
}

/// A quadratic through `(+-0.75 linear, 0, 0)` with its middle control point
/// at `(0, d, 0)`: the middle one is the farthest from the origin.
fn middle_far(d: f64) -> LoftSection {
    let e = 0.75 * linear();
    LoftSection::curves(vec![bezier(
        &[[-e, 0.0, 0.0], [0.0, d, 0.0], [e, 0.0, 0.0]],
        &[1.0, 1.0, 1.0],
    )])
}

/// Two segments at height `z`: `(0,0) -> (5,0)` and `(5, joint) -> (seam, 0)`.
/// Joint gap `joint`, seam gap `seam` (closed iff `seam < linear`).
fn two(z: f64, joint: f64, seam: f64) -> LoftSection {
    LoftSection::curves(vec![
        bezier(&[[0.0, 0.0, z], [5.0, 0.0, z]], &[1.0, 1.0]),
        bezier(&[[5.0, joint, z], [seam, 0.0, z]], &[1.0, 1.0]),
    ])
}

fn run(sections: &[LoftSection]) -> Result<Vec<LoftPiece>, ConstructError> {
    loft_sections(sections, LoftOptions::default(), tol()).map(|l| l.pieces().to_vec())
}

fn run_degree(sections: &[LoftSection], degree: usize) -> Result<Vec<LoftPiece>, ConstructError> {
    loft_sections(sections, LoftOptions::default().with_degree(degree), tol())
        .map(|l| l.pieces().to_vec())
}

fn collapsed(v_start: bool, v_end: bool) -> CollapsedSides {
    CollapsedSides::new(v_start, v_end)
}

fn bad_weights(z: f64) -> LoftSection {
    LoftSection::curves(vec![bezier(&[[0.0, 0.0, z], [1.0, 0.0, z]], &[1.0, 2.0])])
}

// ---- a point as an inner section: `1 <= k <= n - 2` ---------------------------------

#[test]
fn a_point_at_1_of_3_is_inner() {
    assert_eq!(
        run(&[at(0.0), origin(), at(2.0)]).unwrap_err(),
        ConstructError::InnerPointSection { section: 1 }
    );
}

#[test]
fn a_point_at_1_or_2_of_4_is_inner() {
    // 1 and n - 2 are the two inner extremes for n = 4.
    assert_eq!(
        run(&[at(0.0), origin(), at(2.0), at(3.0)]).unwrap_err(),
        ConstructError::InnerPointSection { section: 1 }
    );
    assert_eq!(
        run(&[at(0.0), at(1.0), origin(), at(3.0)]).unwrap_err(),
        ConstructError::InnerPointSection { section: 2 }
    );
}

#[test]
fn points_at_both_inner_sections_of_4_report_the_lowest() {
    assert_eq!(
        run(&[at(0.0), origin(), point_at(0.0, 0.0, 2.0), at(3.0)]).unwrap_err(),
        ConstructError::InnerPointSection { section: 1 }
    );
}

#[test]
fn an_inner_point_marked_sharp_is_still_inner_not_a_sharp_end() {
    assert_eq!(
        run(&[at(0.0), origin().sharp(), at(2.0)]).unwrap_err(),
        ConstructError::InnerPointSection { section: 1 }
    );
    assert_eq!(
        run(&[at(0.0), at(1.0), origin().sharp(), at(3.0)]).unwrap_err(),
        ConstructError::InnerPointSection { section: 2 }
    );
}

#[test]
fn an_inner_point_is_refused_beside_points_at_the_ends() {
    // [point, point, curve]: the point at 0 is an end (fine); the one at 1
    // is inner.
    assert_eq!(
        run(&[origin(), point_at(0.0, 0.0, 1.0), at(2.0)]).unwrap_err(),
        ConstructError::InnerPointSection { section: 1 }
    );
    assert_eq!(
        run(&[at(0.0), point_at(0.0, 0.0, 1.0), origin()]).unwrap_err(),
        ConstructError::InnerPointSection { section: 1 }
    );
}

// ---- a sharp point at an end: SharpEndSection -------------------------------------------

#[test]
fn a_sharp_point_at_the_first_end_is_a_sharp_end_section() {
    assert_eq!(
        run(&[origin().sharp(), at(1.0)]).unwrap_err(),
        ConstructError::SharpEndSection { section: 0 }
    );
    assert_eq!(
        run(&[origin().sharp(), at(1.0), at(2.0)]).unwrap_err(),
        ConstructError::SharpEndSection { section: 0 }
    );
}

#[test]
fn a_sharp_point_at_the_last_end_is_a_sharp_end_section() {
    assert_eq!(
        run(&[at(0.0), origin().sharp()]).unwrap_err(),
        ConstructError::SharpEndSection { section: 1 }
    );
    assert_eq!(
        run(&[at(0.0), at(1.0), origin().sharp()]).unwrap_err(),
        ConstructError::SharpEndSection { section: 2 }
    );
}

#[test]
fn sharp_points_at_both_ends_report_section_0() {
    assert_eq!(
        run(&[origin().sharp(), at(1.0), point_at(0.0, 0.0, 2.0).sharp()]).unwrap_err(),
        ConstructError::SharpEndSection { section: 0 }
    );
}

#[test]
fn a_sharp_end_point_comes_before_an_inner_point() {
    // The flag on section 0 is found before the point at 1 is looked at.
    assert_eq!(
        run(&[origin().sharp(), point_at(0.0, 0.0, 1.0), at(2.0)]).unwrap_err(),
        ConstructError::SharpEndSection { section: 0 }
    );
    assert_eq!(
        run(&[at(0.0), point_at(0.0, 0.0, 1.0), origin().sharp()]).unwrap_err(),
        ConstructError::SharpEndSection { section: 2 }
    );
}

// ---- two points only: NoSegments ---------------------------------------------------------

#[test]
fn two_point_sections_have_no_segments() {
    assert_eq!(
        run(&[origin(), point_at(0.0, 0.0, 1.0)]).unwrap_err(),
        ConstructError::NoSegments
    );
}

#[test]
fn two_points_marked_sharp_are_a_sharp_end_section_first() {
    assert_eq!(
        run(&[origin().sharp(), point_at(0.0, 0.0, 1.0)]).unwrap_err(),
        ConstructError::SharpEndSection { section: 0 }
    );
}

#[test]
fn one_point_alone_is_too_few_sections() {
    assert_eq!(
        run(&[origin()]).unwrap_err(),
        ConstructError::TooFewSections { count: 1 }
    );
    assert_eq!(
        run(&[origin().sharp()]).unwrap_err(),
        ConstructError::TooFewSections { count: 1 }
    );
}

// ---- points at the ends: accepted, with the collapsed flags ----------------------------

#[test]
fn a_point_first_or_last_of_two_sections_is_accepted() {
    let first = run(&[origin(), spread(1.0, 1.0)]).unwrap();
    assert_eq!(first.len(), 1);
    assert_eq!(first[0].collapsed, collapsed(true, false));
    assert_eq!(first[0].surfaces[0].v_degree(), 1);
    let last = run(&[spread(1.0, 1.0), origin()]).unwrap();
    assert_eq!(last[0].collapsed, collapsed(false, true));
    assert_eq!(last[0].surfaces[0].v_degree(), 1);
}

#[test]
fn points_at_both_ends_of_three_and_four_are_accepted() {
    for n in [3, 4] {
        let mut sections = vec![origin()];
        sections.extend((1..n - 1).map(|k| spread(k as f64, 1.0)));
        sections.push(point_at(0.0, 0.0, n as f64 - 1.0));
        let pieces = run(&sections).unwrap();
        assert_eq!(pieces.len(), 1, "n = {n}");
        assert_eq!(pieces[0].collapsed, collapsed(true, true), "n = {n}");
        assert_eq!(pieces[0].sections.len(), n);
    }
}

#[test]
fn a_loft_without_points_has_no_collapsed_side() {
    let pieces = run(&[at(0.0), at(1.0), at(2.0)]).unwrap();
    assert_eq!(pieces[0].collapsed, collapsed(false, false));
}

#[test]
fn the_point_row_is_the_point_bit_for_bit() {
    let p = Point3::new(0.25, -0.5, 3.0);
    let pieces = run(&[spread(0.0, 1.0), LoftSection::point(p)]).unwrap();
    let s = &pieces[0].surfaces[0];
    // Net index i * n_v + j, n_v = 2: the last row (j = 1) is the point.
    let n_u = s.weights().len() / 2;
    for i in 0..n_u {
        let q = s.control_points()[i * 2 + 1];
        assert_eq!(
            [q.x.to_bits(), q.y.to_bits(), q.z.to_bits()],
            [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()],
            "column {i}"
        );
    }
}

#[test]
fn flags_beside_points_split_the_pieces_with_collapsed_ends_on_the_outer_ones() {
    // [P, C, C(sharp), C, P]: pieces [P, C, C] and [C, C, P].
    let pieces = run(&[
        point_at(0.5, 0.0, 0.0),
        at(1.0),
        at(2.0).sharp(),
        at(3.0),
        point_at(0.5, 0.0, 4.0),
    ])
    .unwrap();
    assert_eq!(pieces.len(), 2);
    assert_eq!(pieces[0].collapsed, collapsed(true, false));
    assert_eq!(pieces[1].collapsed, collapsed(false, true));
    assert_eq!(pieces[0].sections.len(), 3);
    assert_eq!(pieces[1].sections.len(), 3);
}

#[test]
fn a_flag_at_1_beside_a_first_point_and_at_n_minus_2_beside_a_last_point() {
    // [P, C(sharp), C, C]: pieces of 2 and 3, the first collapsed.
    let pieces = run(&[point_at(0.5, 0.0, 0.0), at(1.0).sharp(), at(2.0), at(3.0)]).unwrap();
    assert_eq!(pieces.len(), 2);
    assert_eq!(pieces[0].collapsed, collapsed(true, false));
    assert_eq!(pieces[1].collapsed, collapsed(false, false));
    assert_eq!(pieces[0].sections.len(), 2);
    assert_eq!(pieces[1].sections.len(), 3);
    // [C, C, C(sharp), P]: pieces of 3 and 2, the last collapsed.
    let pieces = run(&[at(0.0), at(1.0), at(2.0).sharp(), point_at(0.5, 0.0, 3.0)]).unwrap();
    assert_eq!(pieces.len(), 2);
    assert_eq!(pieces[0].collapsed, collapsed(false, false));
    assert_eq!(pieces[1].collapsed, collapsed(false, true));
    assert_eq!(pieces[0].sections.len(), 3);
    assert_eq!(pieces[1].sections.len(), 2);
}

#[test]
fn one_sharp_curve_between_two_points_gives_two_collapsed_pieces() {
    // n = 3 with the flag at 1 = n - 2: [P, C] and [C, P].
    let pieces = run(&[
        point_at(0.5, 0.0, 0.0),
        at(1.0).sharp(),
        point_at(0.5, 0.0, 2.0),
    ])
    .unwrap();
    assert_eq!(pieces.len(), 2);
    assert_eq!(pieces[0].collapsed, collapsed(true, false));
    assert_eq!(pieces[1].collapsed, collapsed(false, true));
    assert_eq!(pieces[0].surfaces[0].v_degree(), 1);
    assert_eq!(pieces[1].surfaces[0].v_degree(), 1);
}

// ---- degree counts the point as a section ----------------------------------------------

#[test]
fn a_point_counts_as_a_section_for_the_degree_limit() {
    // [P, C]: m = 2, so `q <= 1`.
    assert_eq!(
        run_degree(&[origin(), spread(1.0, 1.0)], 2).unwrap_err(),
        ConstructError::InvalidDegree {
            degree: 2,
            sections: 2
        }
    );
    // [P, C, C]: m = 3, `2 <= 2` accepted, `3 <= 2` refused.
    let three = [origin(), spread(1.0, 1.0), spread(2.0, 1.0)];
    assert!(run_degree(&three, 2).is_ok());
    assert_eq!(
        run_degree(&three, 3).unwrap_err(),
        ConstructError::InvalidDegree {
            degree: 3,
            sections: 3
        }
    );
}

#[test]
fn a_piece_with_a_point_end_uses_its_own_default_degree() {
    // [P, C(sharp), C, C]: pieces of 2 and 3 sections, degrees 1 and 2.
    let pieces = run(&[point_at(0.5, 0.0, 0.0), at(1.0).sharp(), at(2.0), at(3.0)]).unwrap();
    assert_eq!(pieces[0].surfaces[0].v_degree(), 1);
    assert_eq!(pieces[1].surfaces[0].v_degree(), 2);
}

// ---- point against its neighbour: d < linear refused, d == linear accepted -------------------

#[test]
fn a_first_point_next_down_of_linear_from_its_neighbour_is_too_close() {
    let d = next_down(linear());
    assert!(d < linear());
    assert_eq!(
        run(&[origin(), spread(0.0, d)]).unwrap_err(),
        ConstructError::SectionsTooClose {
            first: 0,
            distance: d
        }
    );
}

#[test]
fn a_first_point_exactly_linear_from_its_neighbour_is_accepted() {
    // `d < linear` refuses; `d == linear` does not.
    assert!(run(&[origin(), spread(0.0, linear())]).is_ok());
}

#[test]
fn a_first_point_next_up_of_linear_from_its_neighbour_is_accepted() {
    assert!(run(&[origin(), spread(0.0, next_up(linear()))]).is_ok());
}

#[test]
fn a_last_point_has_the_same_threshold_with_the_global_index() {
    let d = next_down(linear());
    // [C, C, P]: the pair is (1, 2): `first = n - 2 = 1`.
    assert_eq!(
        run(&[spread(-1.0, d), spread(0.0, d), origin()]).unwrap_err(),
        ConstructError::SectionsTooClose {
            first: 1,
            distance: d
        }
    );
    assert!(run(&[spread(-1.0, linear()), spread(0.0, linear()), origin()]).is_ok());
    let up = next_up(linear());
    assert!(run(&[spread(-1.0, up), spread(0.0, up), origin()]).is_ok());
    // [C, P] alone: first = 0.
    assert_eq!(
        run(&[spread(0.0, d), origin()]).unwrap_err(),
        ConstructError::SectionsTooClose {
            first: 0,
            distance: d
        }
    );
}

#[test]
fn a_first_point_names_global_pair_0_not_a_later_pair() {
    let d = next_down(linear());
    // [P, C, C]: the point's pair is (0, 1); the curves are 1 apart.
    assert_eq!(
        run(&[origin(), spread(0.0, d), spread(1.0, d)]).unwrap_err(),
        ConstructError::SectionsTooClose {
            first: 0,
            distance: d
        }
    );
}

#[test]
fn the_farthest_control_point_of_the_neighbour_decides() {
    // Neighbour control points at 0.75 linear (twice) and at `d` (the middle
    // one): the largest, `d`, is the distance.
    let d = next_down(linear());
    assert_eq!(
        run(&[origin(), middle_far(d)]).unwrap_err(),
        ConstructError::SectionsTooClose {
            first: 0,
            distance: d
        }
    );
    assert!(run(&[origin(), middle_far(linear())]).is_ok());
    assert!(run(&[origin(), middle_far(next_up(linear()))]).is_ok());
}

#[test]
fn the_threshold_follows_the_tolerance_given() {
    // A linear tolerance of 0.25: `d = next_down(0.25)` refused, 0.25 and
    // next_up(0.25) accepted.
    let t = Tolerance::new(0.25, tol().angular()).unwrap();
    let go = |d: f64| loft_sections(&[origin(), spread(0.0, d)], LoftOptions::default(), t);
    assert_eq!(
        go(next_down(0.25)).unwrap_err(),
        ConstructError::SectionsTooClose {
            first: 0,
            distance: next_down(0.25)
        }
    );
    assert!(go(0.25).is_ok());
    assert!(go(next_up(0.25)).is_ok());
}

// ---- a point beside a closed neighbour or open curves: no MixedClosure ----------------------

#[test]
fn a_point_beside_a_closed_loop_is_not_mixed() {
    let p = point_at(0.5, 0.0, 0.0);
    let first = run(&[p, LoftSection::curves(vec![loop_at(0.0, 1.0)])]).unwrap();
    assert_eq!(first[0].collapsed, collapsed(true, false));
    let last = run(&[
        LoftSection::curves(vec![loop_at(0.0, 0.0)]),
        LoftSection::curves(vec![loop_at(0.0, 1.0)]),
        point_at(0.5, 0.0, 2.0),
    ])
    .unwrap();
    assert_eq!(last[0].collapsed, collapsed(false, true));
}

#[test]
fn a_point_beside_open_curves_is_not_mixed() {
    assert!(run(&[point_at(0.5, 0.0, 0.0), at(1.0), at(2.0)]).is_ok());
    assert!(run(&[at(0.0), at(1.0), point_at(0.5, 0.0, 2.0)]).is_ok());
}

#[test]
fn a_point_beside_two_segment_closed_or_open_sections_is_not_mixed() {
    let closed = next_down(linear());
    assert!(run(&[origin(), two(1.0, 0.0, closed), two(2.0, 0.0, closed)]).is_ok());
    assert!(run(&[origin(), two(1.0, 0.0, 1.0), two(2.0, 0.0, 1.0)]).is_ok());
}

#[test]
fn curves_that_are_mixed_are_still_refused_with_a_point_present() {
    // One segment: make_compatible sees [line, loop] with positions 0 and 1
    // (among curve sections), not the global 1 and 2.
    assert_eq!(
        run(&[
            origin(),
            at(1.0),
            LoftSection::curves(vec![loop_at(0.0, 2.0)])
        ])
        .unwrap_err(),
        ConstructError::MixedClosure { open: 0, closed: 1 }
    );
    // Two segments: the seams are checked by the loft, with global indices:
    // section 1 closed, section 2 open.
    let closed = next_down(linear());
    assert_eq!(
        run(&[
            origin(),
            two(1.0, 0.0, closed),
            two(2.0, 0.0, 1.0),
            two(3.0, 0.0, 1.0)
        ])
        .unwrap_err(),
        ConstructError::MixedClosure { open: 2, closed: 1 }
    );
}

// ---- global indices: counts and joints; curve positions: make_compatible ---------------------

#[test]
fn a_count_mismatch_after_a_first_point_has_the_global_index() {
    // [P, 2, 1]: section 2 has one segment; the first curve section has 2.
    assert_eq!(
        run(&[origin(), LoftSection::curves(chain(2, 1.0)), at(2.0)]).unwrap_err(),
        ConstructError::SegmentCountMismatch {
            section: 2,
            expected: 2,
            found: 1
        }
    );
    // [P, 2, 2, 3]: section 3.
    assert_eq!(
        run(&[
            origin(),
            LoftSection::curves(chain(2, 1.0)),
            LoftSection::curves(chain(2, 2.0)),
            LoftSection::curves(chain(3, 3.0)),
        ])
        .unwrap_err(),
        ConstructError::SegmentCountMismatch {
            section: 3,
            expected: 2,
            found: 3
        }
    );
}

#[test]
fn a_count_mismatch_before_a_last_point_has_the_global_index() {
    assert_eq!(
        run(&[
            LoftSection::curves(chain(2, 0.0)),
            LoftSection::curves(chain(3, 1.0)),
            point_at(0.0, 0.0, 2.0)
        ])
        .unwrap_err(),
        ConstructError::SegmentCountMismatch {
            section: 1,
            expected: 2,
            found: 3
        }
    );
}

#[test]
fn a_joint_error_after_a_first_point_has_the_global_index() {
    // `gap < linear` joins, `gap == linear` is refused: gap = linear, global
    // section 1 (the first curve section).
    assert_eq!(
        run(&[origin(), two(1.0, linear(), 1.0), two(2.0, 0.0, 1.0)]).unwrap_err(),
        ConstructError::SectionNotJoined {
            section: 1,
            joint: 0,
            gap: linear()
        }
    );
    // Just under: accepted.
    assert!(
        run(&[
            origin(),
            two(1.0, next_down(linear()), 1.0),
            two(2.0, 0.0, 1.0)
        ])
        .is_ok()
    );
}

#[test]
fn make_compatible_errors_after_a_first_point_count_curve_sections_only() {
    // [P, line, bad]: the bad curve is global 2, position 1 among the curves.
    assert_eq!(
        run(&[origin(), at(1.0), bad_weights(2.0)]).unwrap_err(),
        ConstructError::UnequalEndWeights {
            index: 1,
            first: 1.0,
            last: 2.0
        }
    );
    // [P, bad, line]: global 1, position 0.
    assert_eq!(
        run(&[origin(), bad_weights(1.0), at(2.0)]).unwrap_err(),
        ConstructError::UnequalEndWeights {
            index: 0,
            first: 1.0,
            last: 2.0
        }
    );
    // [P, line, line, bad]: global 3, position 2.
    assert_eq!(
        run(&[origin(), at(1.0), at(2.0), bad_weights(3.0)]).unwrap_err(),
        ConstructError::UnequalEndWeights {
            index: 2,
            first: 1.0,
            last: 2.0
        }
    );
}

#[test]
fn make_compatible_errors_before_a_last_point_are_the_global_index() {
    // [line, bad, P]: no point before it, so position = global = 1.
    assert_eq!(
        run(&[at(0.0), bad_weights(1.0), origin()]).unwrap_err(),
        ConstructError::UnequalEndWeights {
            index: 1,
            first: 1.0,
            last: 2.0
        }
    );
}

// ---- the order of the checks ---------------------------------------------------------------

#[test]
fn an_inner_point_comes_before_no_segments_and_a_count_mismatch() {
    // Section 0 has no segments (NoSegments would follow) and the point is
    // inner.
    assert_eq!(
        run(&[LoftSection::curves(vec![]), origin(), at(2.0)]).unwrap_err(),
        ConstructError::InnerPointSection { section: 1 }
    );
    // Section 2 has a different count (SegmentCountMismatch would follow).
    assert_eq!(
        run(&[
            LoftSection::curves(chain(2, 0.0)),
            origin(),
            LoftSection::curves(chain(3, 2.0))
        ])
        .unwrap_err(),
        ConstructError::InnerPointSection { section: 1 }
    );
}

#[test]
fn no_segments_names_the_first_curve_section_not_the_point() {
    // The first curve section (global 1) is empty.
    assert_eq!(
        run(&[origin(), LoftSection::curves(vec![]), at(2.0)]).unwrap_err(),
        ConstructError::NoSegments
    );
}

#[test]
fn a_count_mismatch_comes_before_an_invalid_degree_with_a_point() {
    assert_eq!(
        run_degree(&[origin(), at(1.0), LoftSection::curves(chain(2, 2.0))], 9).unwrap_err(),
        ConstructError::SegmentCountMismatch {
            section: 2,
            expected: 1,
            found: 2
        }
    );
}

#[test]
fn an_invalid_degree_comes_before_make_compatible_errors_with_a_point() {
    // [P, bad, line]: m = 3, degree 5 is refused first; degree 2 reaches the
    // weights.
    let sections = [origin(), bad_weights(1.0), at(2.0)];
    assert_eq!(
        run_degree(&sections, 5).unwrap_err(),
        ConstructError::InvalidDegree {
            degree: 5,
            sections: 3
        }
    );
    assert_eq!(
        run_degree(&sections, 2).unwrap_err(),
        ConstructError::UnequalEndWeights {
            index: 0,
            first: 1.0,
            last: 2.0
        }
    );
}

#[test]
fn a_joint_error_comes_before_a_too_close_pair_with_a_point() {
    // Sections 1 and 2 are identical (distance 0) and both have the bad
    // joint; the joint of section 1 is named.
    assert_eq!(
        run(&[origin(), two(1.0, linear(), 1.0), two(1.0, linear(), 1.0)]).unwrap_err(),
        ConstructError::SectionNotJoined {
            section: 1,
            joint: 0,
            gap: linear()
        }
    );
}

#[test]
fn mixed_closure_comes_before_a_too_close_pair_with_a_point() {
    // Section 1 closed, sections 2 and 3 open and coincident.
    let closed = next_down(linear());
    assert_eq!(
        run(&[
            origin(),
            two(1.0, 0.0, closed),
            two(2.0, 0.0, 1.0),
            two(2.0, 0.0, 1.0)
        ])
        .unwrap_err(),
        ConstructError::MixedClosure { open: 2, closed: 1 }
    );
    // Without the mix the coincident pair is named, with its global index.
    assert_eq!(
        run(&[
            origin(),
            two(1.0, 0.0, 1.0),
            two(2.0, 0.0, 1.0),
            two(2.0, 0.0, 1.0)
        ])
        .unwrap_err(),
        ConstructError::SectionsTooClose {
            first: 2,
            distance: 0.0
        }
    );
}

// ---- an existing threshold must not move: weight > 0 && finite through a point end ---------

/// Three sections: a point and two curves (point first), or two curves and a
/// point (point last). The curve next to the point is the middle row of the
/// weight check and has middle weight `e`, the other curve has weight 1. The
/// point row copies its neighbour's weights, so with degree 2 and UNIFORM
/// parameters (t = 0, 1/2, 1) the rows' middle weights are `(e, e, 1)` or
/// `(1, e, e)`, and the middle control weight of the middle column is
/// `2 e - (e + 1) / 2 = (3 e - 1) / 2`. Derived exactly with Python
/// fractions: for `e = 1/3 + 2^-30` it is `3 * 2^-31`, for `e = 1/3 - 2^-30`
/// it is `-3 * 2^-31`.
fn weighted_with_point(first: bool, e: f64) -> Vec<LoftSection> {
    let curve = |z: f64, w: f64| {
        LoftSection::curves(vec![bezier(
            &[[0.0, 0.0, z], [1.0, 1.0, z], [2.0, 0.0, z]],
            &[1.0, w, 1.0],
        )])
    };
    if first {
        vec![point_at(1.0, 0.5, 0.0), curve(1.0, e), curve(2.0, 1.0)]
    } else {
        vec![curve(0.0, 1.0), curve(1.0, e), point_at(1.0, 0.5, 2.0)]
    }
}

fn uniform2() -> LoftOptions {
    LoftOptions::default()
        .with_degree(2)
        .with_parameterization(fit::Parameterization::UNIFORM)
}

#[test]
fn a_weight_just_above_zero_is_accepted_with_a_point_end() {
    // `w > 0.0`: 3 * 2^-31 passes. (1/3 is not a double; the error of
    // 1.0 / 3.0 is about 2e-17, far inside the 1e-12 allowed.)
    let e = 1.0 / 3.0 + 2.0f64.powi(-30);
    for first in [true, false] {
        let pieces = loft_sections(&weighted_with_point(first, e), uniform2(), tol())
            .unwrap()
            .pieces()
            .to_vec();
        let w = pieces[0].surfaces[0].weights()[3 + 1];
        assert!(
            (w - 3.0 * 2.0f64.powi(-31)).abs() <= 1e-12,
            "first {first}: {w:e}"
        );
    }
}

#[test]
fn a_weight_just_below_zero_is_refused_with_a_point_end() {
    // `w > 0.0` fails for -3 * 2^-31; index `i * n_v + j` = 4.
    let e = 1.0 / 3.0 - 2.0f64.powi(-30);
    for first in [true, false] {
        match loft_sections(&weighted_with_point(first, e), uniform2(), tol()).unwrap_err() {
            ConstructError::NonPositiveWeight {
                segment,
                index,
                weight,
            } => {
                assert_eq!(segment, 0, "first {first}");
                assert_eq!(index, 4, "first {first}");
                assert!(
                    (weight + 3.0 * 2.0f64.powi(-31)).abs() <= 1e-12,
                    "first {first}: {weight:e}"
                );
            }
            other => panic!("first {first}: {other:?}"),
        }
    }
}
