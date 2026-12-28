//! Part 1 of P4-14 (boundaries): where a sharp flag is allowed, how the row
//! splits into pieces, the degree of each piece, and the order of the checks.
//!
//! Thresholds (the comparison is named in each test):
//!
//! - a flag is refused at `section == 0` and at `section == n - 1`
//!   (`SharpEndSection`; the lower index wins when both are flagged); it is
//!   accepted at every `1 <= section <= n - 2` (so `1` and `n - 2` are the
//!   two inner extremes);
//! - a piece of `m` sections has default degree `min(3, m - 1)`; a caller's
//!   degree is accepted iff `1 <= q` and `q <= m - 1` (`<=`) for every piece
//!   (and `q <= MAX_DEGREE`); `InvalidDegree` names the first failing piece's
//!   `m`;
//! - a weight is accepted iff `w > 0 && finite` (unchanged by pieces).
//!
//! Order of errors: `TooFewSections`, `SharpEndSection`, `NoSegments`,
//! `SegmentCountMismatch`, `InvalidDegree`, `make_compatible`'s errors,
//! `SectionNotJoined`, `MixedClosure`, `SectionsTooClose`, then the fits.
//!
//! Written before the implementation (the dev adds `LoftSection`,
//! `loft_sections` and `ConstructError::SharpEndSection`). The names are
//! provisional. Helpers are local to this file.

use geometry::Point3;
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};
use rcad_construct::{ConstructError, LoftOptions, LoftPiece, LoftSection, loft_sections};

// ---- helpers ---------------------------------------------------------------

fn tol() -> Tolerance {
    Tolerance::default()
}

fn linear() -> f64 {
    tol().linear()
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

/// A unit line along x at height `z`.
fn line(x0: f64, z: f64) -> NurbsCurve {
    bezier(&[[x0, 0.0, z], [x0 + 1.0, 0.0, z]], &[1.0, 1.0])
}

/// `m` unit lines joined bit for bit at height `z`.
fn chain(m: usize, z: f64) -> Vec<NurbsCurve> {
    (0..m).map(|s| line(s as f64, z)).collect()
}

/// A closed quadratic loop starting and ending at `(x0, 0, z)`.
fn loop_at(x0: f64, z: f64) -> NurbsCurve {
    bezier(
        &[[x0, 0.0, z], [x0 + 1.0, 1.0, z], [x0, 0.0, z]],
        &[1.0, 1.0, 1.0],
    )
}

/// A one-segment section at height `z`.
fn at(z: f64) -> LoftSection {
    LoftSection::curves(vec![line(0.0, z)])
}

/// `n` one-segment sections one apart along z; those in `sharp` are flagged.
fn stack(n: usize, sharp: &[usize]) -> Vec<LoftSection> {
    (0..n)
        .map(|k| {
            let s = at(k as f64);
            if sharp.contains(&k) { s.sharp() } else { s }
        })
        .collect()
}

fn with_degree(degree: usize) -> LoftOptions {
    LoftOptions::default().with_degree(degree)
}

fn run(sections: &[LoftSection]) -> Result<Vec<LoftPiece>, ConstructError> {
    loft_sections(sections, LoftOptions::default(), tol()).map(|l| l.pieces().to_vec())
}

fn run_degree(sections: &[LoftSection], degree: usize) -> Result<Vec<LoftPiece>, ConstructError> {
    loft_sections(sections, with_degree(degree), tol()).map(|l| l.pieces().to_vec())
}

/// Section counts of the pieces.
fn counts(pieces: &[LoftPiece]) -> Vec<usize> {
    pieces.iter().map(|l| l.sections.len()).collect()
}

/// The `v` degrees of the first surface of each piece.
fn degrees(pieces: &[LoftPiece]) -> Vec<usize> {
    pieces.iter().map(|l| l.surfaces[0].v_degree()).collect()
}

fn bits(p: Point3) -> [u64; 3] {
    [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]
}

/// The last section of piece `k` equals the first of piece `k + 1`, points
/// and weights bit for bit, every segment.
#[track_caller]
fn assert_shared(pieces: &[LoftPiece]) {
    for pair in pieces.windows(2) {
        let last = pair[0].sections.last().unwrap();
        let first = pair[1].sections.first().unwrap();
        assert_eq!(last.len(), first.len());
        for (a, b) in last.iter().zip(first) {
            let pa: Vec<_> = a.curve.control_points().iter().map(|&p| bits(p)).collect();
            let pb: Vec<_> = b.curve.control_points().iter().map(|&p| bits(p)).collect();
            assert_eq!(pa, pb);
            let wa: Vec<_> = a.curve.weights().iter().map(|w| w.to_bits()).collect();
            let wb: Vec<_> = b.curve.weights().iter().map(|w| w.to_bits()).collect();
            assert_eq!(wa, wb);
        }
    }
}

// ---- a flag at 1 and at n - 2 (both `1 <= section <= n - 2`): accepted ----------

#[test]
fn flag_at_1_of_3_gives_two_pieces_of_two_sections() {
    // n = 3: 1 is both the lowest and the highest inner index.
    let pieces = run(&stack(3, &[1])).unwrap();
    assert_eq!(pieces.len(), 2);
    assert_eq!(counts(&pieces), vec![2, 2]);
    // Default degree min(3, m - 1) = 1 for m = 2.
    assert_eq!(degrees(&pieces), vec![1, 1]);
    assert_eq!(pieces[0].parameters, vec![0.0, 1.0]);
    assert_eq!(pieces[1].parameters, vec![0.0, 1.0]);
    assert_shared(&pieces);
}

#[test]
fn flag_at_1_of_4_gives_pieces_of_two_and_three_sections() {
    let pieces = run(&stack(4, &[1])).unwrap();
    assert_eq!(counts(&pieces), vec![2, 3]);
    // m = 2 gives 1, m = 3 gives 2.
    assert_eq!(degrees(&pieces), vec![1, 2]);
    assert_eq!(pieces[1].parameters.len(), 3);
    assert_shared(&pieces);
}

#[test]
fn flag_at_n_minus_2_of_4_gives_pieces_of_three_and_two_sections() {
    // n - 2 = 2.
    let pieces = run(&stack(4, &[2])).unwrap();
    assert_eq!(counts(&pieces), vec![3, 2]);
    assert_eq!(degrees(&pieces), vec![2, 1]);
    assert_eq!(pieces[0].parameters.len(), 3);
    assert_shared(&pieces);
}

#[test]
fn flag_at_1_and_at_n_minus_2_of_5_and_6() {
    // n = 5: 1 -> [2, 4], 3 -> [4, 2]; n = 6: 1 -> [2, 5], 4 -> [5, 2].
    for (n, flag, expected) in [
        (5, 1, vec![2, 4]),
        (5, 3, vec![4, 2]),
        (6, 1, vec![2, 5]),
        (6, 4, vec![5, 2]),
    ] {
        let pieces = run(&stack(n, &[flag])).unwrap();
        assert_eq!(counts(&pieces), expected, "n = {n}, flag {flag}");
        // Sections are shared once: the counts add to n + 1.
        assert_eq!(counts(&pieces).iter().sum::<usize>(), n + 1);
    }
}

#[test]
fn a_flag_in_the_middle_of_five_gives_two_pieces_of_three() {
    let pieces = run(&stack(5, &[2])).unwrap();
    assert_eq!(counts(&pieces), vec![3, 3]);
    assert_eq!(degrees(&pieces), vec![2, 2]);
    assert_shared(&pieces);
}

#[test]
fn no_flag_is_one_piece() {
    let pieces = run(&stack(4, &[])).unwrap();
    assert_eq!(counts(&pieces), vec![4]);
    assert_eq!(degrees(&pieces), vec![3]);
}

// ---- a flag at 0 or n - 1 (`section == 0 || section == n - 1`) ---------------------

#[test]
fn a_flag_on_section_0_is_refused_for_n_2_3_4() {
    for n in 2..=4 {
        assert_eq!(
            run(&stack(n, &[0])).unwrap_err(),
            ConstructError::SharpEndSection { section: 0 },
            "n = {n}"
        );
    }
}

#[test]
fn a_flag_on_the_last_section_is_refused_for_n_2_3_4() {
    for n in 2..=4 {
        assert_eq!(
            run(&stack(n, &[n - 1])).unwrap_err(),
            ConstructError::SharpEndSection { section: n - 1 },
            "n = {n}"
        );
    }
}

#[test]
fn flags_on_both_ends_report_section_0() {
    // The lower index wins; for n = 2 the two ends are the only sections.
    for n in 2..=4 {
        assert_eq!(
            run(&stack(n, &[0, n - 1])).unwrap_err(),
            ConstructError::SharpEndSection { section: 0 },
            "n = {n}"
        );
    }
}

#[test]
fn an_end_flag_is_refused_beside_valid_inner_flags() {
    // n = 4, flags at 1, 2 (fine) and 3 (end): the end one is named.
    assert_eq!(
        run(&stack(4, &[1, 2, 3])).unwrap_err(),
        ConstructError::SharpEndSection { section: 3 }
    );
    assert_eq!(
        run(&stack(4, &[0, 1, 2])).unwrap_err(),
        ConstructError::SharpEndSection { section: 0 }
    );
}

#[test]
fn the_end_flag_is_refused_whatever_the_options() {
    // Even a degree that would be accepted (1) does not help.
    assert_eq!(
        run_degree(&stack(3, &[2]), 1).unwrap_err(),
        ConstructError::SharpEndSection { section: 2 }
    );
}

// ---- adjacent flags and every inner section flagged ----------------------------------

#[test]
fn two_adjacent_flags_give_three_pieces_of_two_sections_each_degree_1() {
    // n = 4, flags at 1 and 2: pieces [0,1], [1,2], [2,3].
    let pieces = run(&stack(4, &[1, 2])).unwrap();
    assert_eq!(pieces.len(), 3);
    assert_eq!(counts(&pieces), vec![2, 2, 2]);
    assert_eq!(degrees(&pieces), vec![1, 1, 1]);
    assert_shared(&pieces);
}

#[test]
fn every_inner_section_flagged_gives_one_ruled_piece_per_pair() {
    for n in 3..=7 {
        let inner: Vec<usize> = (1..n - 1).collect();
        let pieces = run(&stack(n, &inner)).unwrap();
        assert_eq!(pieces.len(), n - 1, "n = {n}");
        assert!(counts(&pieces).iter().all(|&m| m == 2));
        assert!(degrees(&pieces).iter().all(|&q| q == 1));
        assert_shared(&pieces);
    }
}

// ---- caller degree with pieces: 1 <= q <= m - 1 for every piece --------------------

#[test]
fn degree_2_with_a_flag_at_1_of_4_is_refused_for_the_piece_of_two() {
    // Piece 0 has m = 2: `q <= m - 1` is `2 <= 1`, false.
    assert_eq!(
        run_degree(&stack(4, &[1]), 2).unwrap_err(),
        ConstructError::InvalidDegree {
            degree: 2,
            sections: 2
        }
    );
}

#[test]
fn degree_1_with_a_flag_at_1_of_4_is_accepted_in_both_pieces() {
    // `q <= m - 1` with q = 1 holds for m = 2 (at the limit) and m = 3.
    let pieces = run_degree(&stack(4, &[1]), 1).unwrap();
    assert_eq!(counts(&pieces), vec![2, 3]);
    assert_eq!(degrees(&pieces), vec![1, 1]);
}

#[test]
fn degree_2_with_a_flag_at_2_of_5_is_accepted() {
    // Pieces of 3 and 3: `2 <= 3 - 1` at the limit, in both.
    let pieces = run_degree(&stack(5, &[2]), 2).unwrap();
    assert_eq!(counts(&pieces), vec![3, 3]);
    assert_eq!(degrees(&pieces), vec![2, 2]);
}

#[test]
fn degree_3_with_a_flag_at_2_of_5_is_one_over_the_limit() {
    // `3 <= 3 - 1` is false for piece 0 (m = 3): one over the limit.
    assert_eq!(
        run_degree(&stack(5, &[2]), 3).unwrap_err(),
        ConstructError::InvalidDegree {
            degree: 3,
            sections: 3
        }
    );
    // Without the flag, 5 sections take degree 3 (and 4).
    assert!(run_degree(&stack(5, &[]), 3).is_ok());
    assert!(run_degree(&stack(5, &[]), 4).is_ok());
}

#[test]
fn the_second_piece_can_be_the_failing_one_and_names_its_size() {
    // n = 4, flag at 2: pieces of 3 and 2. Degree 2 is fine for piece 0
    // (`2 <= 2`) and refused for piece 1 (`2 <= 1` false), sections = 2.
    assert_eq!(
        run_degree(&stack(4, &[2]), 2).unwrap_err(),
        ConstructError::InvalidDegree {
            degree: 2,
            sections: 2
        }
    );
    // n = 6, flag at 3: pieces of 4 and 3. Degree 3 passes piece 0 and fails
    // piece 1 (`3 <= 2` false).
    assert_eq!(
        run_degree(&stack(6, &[3]), 3).unwrap_err(),
        ConstructError::InvalidDegree {
            degree: 3,
            sections: 3
        }
    );
}

#[test]
fn the_first_failing_piece_is_named_when_several_fail() {
    // n = 5, flags 1 and 3: pieces of 2, 3, 2. Degree 2 fails piece 0 first
    // (sections = 2); the piece of 3 would pass.
    assert_eq!(
        run_degree(&stack(5, &[1, 3]), 2).unwrap_err(),
        ConstructError::InvalidDegree {
            degree: 2,
            sections: 2
        }
    );
    // n = 7, flags 2 and 4: pieces of 3, 3, 3 -> degree 3 fails the first.
    assert_eq!(
        run_degree(&stack(7, &[2, 4]), 3).unwrap_err(),
        ConstructError::InvalidDegree {
            degree: 3,
            sections: 3
        }
    );
}

#[test]
fn degree_0_is_refused_for_the_first_piece_with_a_flag() {
    // `1 <= q` fails; piece 0 has 2 sections.
    assert_eq!(
        run_degree(&stack(3, &[1]), 0).unwrap_err(),
        ConstructError::InvalidDegree {
            degree: 0,
            sections: 2
        }
    );
}

// ---- default degree per piece: min(3, m - 1) --------------------------------------------

#[test]
fn the_default_degree_of_each_piece_is_min_3_m_minus_1() {
    // Pieces of 2, 3, 4 and 5 sections in one row: n = 11, flags at 1, 3, 6
    // (pieces [0,1], [1,3], [3,6], [6,10]).
    let pieces = run(&stack(11, &[1, 3, 6])).unwrap();
    assert_eq!(counts(&pieces), vec![2, 3, 4, 5]);
    // min(3, 1) = 1, min(3, 2) = 2, min(3, 3) = 3, min(3, 4) = 3.
    assert_eq!(degrees(&pieces), vec![1, 2, 3, 3]);
    // m = 5 at degree 3 has one interior knot: 4 + 4 + 1 knots.
    assert_eq!(pieces[3].surfaces[0].v_knots().as_slice().len(), 9);
    // m = 4 and m = 3 are Bezier in v: 2 * (q + 1) knots.
    assert_eq!(pieces[2].surfaces[0].v_knots().as_slice().len(), 8);
    assert_eq!(pieces[1].surfaces[0].v_knots().as_slice().len(), 6);
    assert_shared(&pieces);
}

#[test]
fn each_default_size_alone_with_one_flag() {
    // A flag at 1 leaves a piece of 2 and a piece of n - 1 sections, so the
    // second piece's degree is min(3, n - 2) for n = 3, 4, 5, 6.
    for (n, q) in [(3, 1), (4, 2), (5, 3), (6, 3)] {
        let pieces = run(&stack(n, &[1])).unwrap();
        assert_eq!(degrees(&pieces), vec![1, q], "n = {n}");
        assert_eq!(counts(&pieces), vec![2, n - 1], "n = {n}");
    }
}

#[test]
fn every_piece_has_its_own_parameters_from_zero_to_one() {
    let pieces = run(&stack(5, &[2])).unwrap();
    for l in &pieces {
        assert_eq!(l.parameters.first().copied(), Some(0.0));
        assert_eq!(l.parameters.last().copied(), Some(1.0));
    }
}

// ---- error order: the first fault in the stated order wins ----------------------------------

#[test]
fn too_few_sections_comes_before_a_sharp_end_section() {
    // One section, flagged: it is both the first and the last.
    assert_eq!(
        run(&[at(0.0).sharp()]).unwrap_err(),
        ConstructError::TooFewSections { count: 1 }
    );
    assert_eq!(
        run(&[]).unwrap_err(),
        ConstructError::TooFewSections { count: 0 }
    );
}

#[test]
fn a_sharp_end_section_comes_before_no_segments() {
    let sections = vec![LoftSection::curves(vec![]).sharp(), at(1.0), at(2.0)];
    assert_eq!(
        run(&sections).unwrap_err(),
        ConstructError::SharpEndSection { section: 0 }
    );
}

#[test]
fn a_sharp_end_section_comes_before_a_segment_count_mismatch() {
    let sections = vec![at(0.0), LoftSection::curves(chain(2, 1.0)), at(2.0).sharp()];
    assert_eq!(
        run(&sections).unwrap_err(),
        ConstructError::SharpEndSection { section: 2 }
    );
}

#[test]
fn a_sharp_end_section_comes_before_an_invalid_degree() {
    assert_eq!(
        run_degree(&stack(3, &[0]), 9).unwrap_err(),
        ConstructError::SharpEndSection { section: 0 }
    );
}

#[test]
fn no_segments_comes_before_a_count_mismatch_with_flags() {
    let sections = vec![
        LoftSection::curves(vec![]),
        LoftSection::curves(chain(2, 1.0)).sharp(),
        at(2.0),
    ];
    assert_eq!(run(&sections).unwrap_err(), ConstructError::NoSegments);
}

#[test]
fn a_count_mismatch_comes_before_an_invalid_degree_with_flags() {
    // Section 2 has 2 segments, the first has 1; the degree 5 is also bad.
    let sections = vec![
        at(0.0),
        at(1.0).sharp(),
        LoftSection::curves(chain(2, 2.0)),
        at(3.0),
    ];
    assert_eq!(
        run_degree(&sections, 5).unwrap_err(),
        ConstructError::SegmentCountMismatch {
            section: 2,
            expected: 1,
            found: 2
        }
    );
}

#[test]
fn an_invalid_degree_comes_before_make_compatible_errors_with_flags() {
    // Section 2 has unequal end weights (make_compatible would refuse it);
    // the degree 2 is too high for piece 0 (m = 2).
    let bad = bezier(&[[0.0, 0.0, 2.0], [1.0, 0.0, 2.0]], &[1.0, 2.0]);
    let sections = vec![
        at(0.0),
        at(1.0).sharp(),
        LoftSection::curves(vec![bad]),
        at(3.0),
    ];
    assert_eq!(
        run_degree(&sections, 2).unwrap_err(),
        ConstructError::InvalidDegree {
            degree: 2,
            sections: 2
        }
    );
    // With a degree that is fine for every piece, the weights are reported:
    // `index` is the position among the sections given to make_compatible
    // (no points here, so it is the global index 2).
    assert_eq!(
        run_degree(&sections, 1).unwrap_err(),
        ConstructError::UnequalEndWeights {
            index: 2,
            first: 1.0,
            last: 2.0
        }
    );
}

#[test]
fn make_compatible_errors_come_before_a_joint_error_with_flags() {
    let g = linear();
    let joint_bad = |z: f64| {
        LoftSection::curves(vec![
            bezier(&[[0.0, 0.0, z], [5.0, 0.0, z]], &[1.0, 1.0]),
            bezier(&[[5.0, g, z], [9.0, 0.0, z]], &[1.0, 1.0]),
        ])
    };
    let good = |z: f64| {
        LoftSection::curves(vec![
            bezier(&[[0.0, 0.0, z], [5.0, 0.0, z]], &[1.0, 1.0]),
            bezier(&[[5.0, 0.0, z], [9.0, 0.0, z]], &[1.0, 1.0]),
        ])
    };
    let bad_weights = LoftSection::curves(vec![
        bezier(&[[0.0, 0.0, 2.0], [5.0, 0.0, 2.0]], &[1.0, 1.0]),
        bezier(&[[5.0, 0.0, 2.0], [9.0, 0.0, 2.0]], &[1.0, 2.0]),
    ]);
    let sections = vec![joint_bad(0.0), good(1.0).sharp(), bad_weights, good(3.0)];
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
fn a_joint_error_comes_before_mixed_closure_and_too_close_with_flags() {
    // `gap < linear` joins, `gap == linear` does not: the joint error is
    // SectionNotJoined with gap exactly linear. Section 1 is closed and
    // section 2 open (mixed), and sections 2 and 3 coincide (too close).
    let two = |z: f64, joint: f64, seam: f64| {
        LoftSection::curves(vec![
            bezier(&[[0.0, 0.0, z], [5.0, 0.0, z]], &[1.0, 1.0]),
            bezier(&[[5.0, joint, z], [seam, 0.0, z]], &[1.0, 1.0]),
        ])
    };
    let closed = f64::from_bits(linear().to_bits() - 1);
    let sections = vec![
        two(0.0, linear(), 1.0),
        two(1.0, 0.0, closed).sharp(),
        two(2.0, 0.0, 1.0),
        two(2.0, 0.0, 1.0),
    ];
    assert_eq!(
        run(&sections).unwrap_err(),
        ConstructError::SectionNotJoined {
            section: 0,
            joint: 0,
            gap: linear()
        }
    );
}

#[test]
fn mixed_closure_comes_before_sections_too_close_with_flags() {
    let two = |z: f64, seam: f64| {
        LoftSection::curves(vec![
            bezier(&[[0.0, 0.0, z], [5.0, 0.0, z]], &[1.0, 1.0]),
            bezier(&[[5.0, 0.0, z], [seam, 0.0, z]], &[1.0, 1.0]),
        ])
    };
    let closed = f64::from_bits(linear().to_bits() - 1);
    // Sections 2 and 3 coincide; section 1 (closed) and 2 (open) are mixed.
    let sections = vec![
        two(0.0, 1.0),
        two(1.0, closed).sharp(),
        two(2.0, 1.0),
        two(2.0, 1.0),
    ];
    assert_eq!(
        run(&sections).unwrap_err(),
        ConstructError::MixedClosure { open: 0, closed: 1 }
    );
    // Without the mix, the coincident pair is reported, with its global index
    // (`first` = 2), even though it lies in the second piece.
    let sections = vec![
        two(0.0, 1.0),
        two(1.0, 1.0).sharp(),
        two(2.0, 1.0),
        two(2.0, 1.0),
    ];
    assert_eq!(
        run(&sections).unwrap_err(),
        ConstructError::SectionsTooClose {
            first: 2,
            distance: 0.0
        }
    );
}

#[test]
fn a_closed_loop_beside_open_lines_is_mixed_with_the_curve_position() {
    // One segment per section: make_compatible sees the mix; with no points
    // the position is the global index.
    let sections = vec![
        at(0.0),
        LoftSection::curves(vec![loop_at(0.0, 1.0)]).sharp(),
        at(2.0),
    ];
    assert_eq!(
        run(&sections).unwrap_err(),
        ConstructError::MixedClosure { open: 0, closed: 1 }
    );
}

// ---- section distances are global: `d < linear` refuses, `d == linear` accepts ---------------

#[test]
fn the_too_close_pair_is_named_with_its_global_index_across_pieces() {
    let g = f64::from_bits(linear().to_bits() - 1);
    // Heights are chosen so the differences are exact: the last pair is
    // (0.0, d), whose distance is d itself. The flag at 2 puts that pair in
    // the second piece; `first` is the global index 2.
    let make = |d: f64| -> Vec<LoftSection> {
        [-2.0, -1.0, 0.0, d]
            .iter()
            .enumerate()
            .map(|(k, &z)| {
                let s = at(z);
                if k == 2 { s.sharp() } else { s }
            })
            .collect()
    };
    // `d < linear` is refused.
    assert_eq!(
        run(&make(g)).unwrap_err(),
        ConstructError::SectionsTooClose {
            first: 2,
            distance: g
        }
    );
    // `d == linear` and next_up(linear) are accepted.
    assert!(run(&make(linear())).is_ok());
    assert!(run(&make(f64::from_bits(linear().to_bits() + 1))).is_ok());
}

// ---- an existing threshold must not move: weight > 0 && finite inside a sharp piece ---------

/// Five sections one apart along z, each a quadratic Bezier; section `bad`
/// has middle weight `e`, the others 1. Flag at 2.
///
/// With degree 2 and UNIFORM parameters over a piece of three sections
/// (t = 0, 1/2, 1) the middle control weight of the middle column is
/// `2 e - 1` (derived exactly with Python fractions: for
/// `e = 1/2 + 2^-30` it is `2^-29`, for `e = 1/2 - 2^-30` it is `-2^-29`).
fn weighted(bad: usize, e: f64) -> Vec<LoftSection> {
    (0..5)
        .map(|k| {
            let z = k as f64;
            let w = if k == bad { e } else { 1.0 };
            let s = LoftSection::curves(vec![bezier(
                &[[0.0, 0.0, z], [1.0, 1.0, z], [2.0, 0.0, z]],
                &[1.0, w, 1.0],
            )]);
            if k == 2 { s.sharp() } else { s }
        })
        .collect()
}

fn uniform2() -> LoftOptions {
    LoftOptions::default()
        .with_degree(2)
        .with_parameterization(fit::Parameterization::UNIFORM)
}

#[test]
fn a_weight_just_above_zero_is_accepted_in_either_piece() {
    // `w > 0.0`: 2^-29 passes.
    let e = 0.5 + 2.0f64.powi(-30);
    for bad in [1, 3] {
        let pieces = loft_sections(&weighted(bad, e), uniform2(), tol())
            .unwrap()
            .pieces()
            .to_vec();
        assert_eq!(pieces.len(), 2);
        let piece = usize::from(bad == 3);
        let w = pieces[piece].surfaces[0].weights()[3 + 1];
        assert!((w - 2.0f64.powi(-29)).abs() <= 1e-12, "bad {bad}: {w:e}");
    }
}

#[test]
fn a_weight_just_below_zero_is_refused_in_either_piece() {
    // `w > 0.0` fails for -2^-29; the index is `i * n_v + j` = 4.
    let e = 0.5 - 2.0f64.powi(-30);
    for bad in [1, 3] {
        match loft_sections(&weighted(bad, e), uniform2(), tol()).unwrap_err() {
            ConstructError::NonPositiveWeight {
                segment,
                index,
                weight,
            } => {
                assert_eq!(segment, 0, "bad {bad}");
                assert_eq!(index, 4, "bad {bad}");
                assert!(
                    (weight + 2.0f64.powi(-29)).abs() <= 1e-12,
                    "bad {bad}: {weight:e}"
                );
            }
            other => panic!("bad {bad}: {other:?}"),
        }
    }
}

#[test]
fn a_sharp_flag_does_not_move_the_weight_threshold_of_an_unflagged_loft() {
    // The same three sections without any flag: same refusal and acceptance.
    let make = |e: f64| -> Vec<LoftSection> {
        (0..3)
            .map(|k| {
                let z = k as f64;
                let w = if k == 1 { e } else { 1.0 };
                LoftSection::curves(vec![bezier(
                    &[[0.0, 0.0, z], [1.0, 1.0, z], [2.0, 0.0, z]],
                    &[1.0, w, 1.0],
                )])
            })
            .collect()
    };
    assert!(loft_sections(&make(0.5 + 2.0f64.powi(-30)), uniform2(), tol()).is_ok());
    assert!(matches!(
        loft_sections(&make(0.5 - 2.0f64.powi(-30)), uniform2(), tol()),
        Err(ConstructError::NonPositiveWeight { index: 4, .. })
    ));
}
