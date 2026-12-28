//! Sizes the solver cannot hold are an error, not a panic or a wrapped
//! multiply; and which column `RankDeficient` names when the smallest
//! diagonals tie (the first of them).

use rcad_fit::{BandedLeastSquares, FitError};

#[test]
fn a_shape_whose_size_overflows_is_an_error() {
    for (columns, bandwidth) in [
        (usize::MAX / 8, 3),
        (usize::MAX, 1),
        (1, usize::MAX),
        (usize::MAX, usize::MAX),
        (1 << (usize::BITS / 2), 1 << (usize::BITS / 2)),
        // The product wraps to exactly 0 in a plain multiply.
        (1 << (usize::BITS - 1), 2),
        (usize::MAX / 2 + 1, 2),
        (usize::MAX / 8 + 1, 8),
    ] {
        assert_eq!(
            BandedLeastSquares::<1>::new(columns, bandwidth).err(),
            Some(FitError::ShapeTooLarge { columns, bandwidth }),
            "{columns} x {bandwidth}"
        );
    }
}

#[test]
fn a_shape_that_fits_in_usize_but_cannot_be_allocated_is_an_error() {
    // Written from `usize::BITS` so every target refuses them for certain:
    // each needs at least `2^(BITS-2)` f64s, past `isize::MAX` bytes, so the
    // result never depends on how much memory the machine has.
    let big = 1usize << (usize::BITS - 3);
    let (wide, deep) = (
        1usize << (usize::BITS / 2 + 8),
        1usize << (usize::BITS / 2 - 10),
    );
    for (columns, bandwidth) in [(big, 1usize), (1, big), (wide, deep)] {
        assert_eq!(
            BandedLeastSquares::<3>::new(columns, bandwidth).err(),
            Some(FitError::ShapeTooLarge { columns, bandwidth }),
            "{columns} x {bandwidth}"
        );
    }
}

#[test]
fn zero_is_still_an_invalid_shape_whatever_the_other_size() {
    for (columns, bandwidth) in [(0, 1), (1, 0), (0, 0), (0, usize::MAX), (usize::MAX, 0)] {
        assert_eq!(
            BandedLeastSquares::<1>::new(columns, bandwidth).err(),
            Some(FitError::InvalidShape { columns, bandwidth })
        );
    }
}

#[test]
fn ordinary_shapes_are_still_accepted() {
    assert!(BandedLeastSquares::<3>::new(1000, 4).is_ok());
    assert!(BandedLeastSquares::<1>::new(1, 1).is_ok());
}

#[test]
fn the_error_message_names_the_shape() {
    let e = FitError::ShapeTooLarge {
        columns: 7,
        bandwidth: 9,
    };
    let text = e.to_string();
    assert!(text.contains('7') && text.contains('9'), "{text}");
}

fn diagonal(values: &[f64]) -> BandedLeastSquares<1> {
    let mut ls = BandedLeastSquares::<1>::new(values.len(), 1).unwrap();
    for (j, &v) in values.iter().enumerate() {
        ls.add_row(j, &[v], [v]).unwrap();
    }
    ls
}

#[test]
fn tied_smallest_diagonals_name_the_first_column() {
    for (diag, first) in [
        (vec![1.0, 1e-13, 1e-13], 1),
        (vec![1e-13, 1.0, 1e-13], 0),
        (vec![1.0, 1e-13, 0.5, 1e-13, 1e-13], 1),
        (vec![1.0, 0.0, 0.0], 1),
        (vec![0.0, 0.0], 0),
    ] {
        match diagonal(&diag).solve() {
            Err(FitError::RankDeficient { column, .. }) => {
                assert_eq!(column, first, "{diag:?}")
            }
            other => panic!("{diag:?}: unexpected {other:?}"),
        }
    }
}
