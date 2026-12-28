use super::super::segments_meet;
use super::*;
use std::f64::consts::TAU;

/// Every pair, one after another: what `any_meet` must answer.
fn every_pair(
    ones: &[Segment],
    others: &[Segment],
    mut meet: impl FnMut(Segment, Segment) -> Result<bool, LocateError>,
) -> Result<bool, LocateError> {
    for &one in ones {
        for &other in others {
            if meet(one, other)? {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

fn boxes_apart((a, b): Segment, (c, d): Segment) -> bool {
    let apart = |a: f64, b: f64, c: f64, d: f64| a.max(b) < c.min(d) || c.max(d) < a.min(b);
    apart(a.u, b.u, c.u, d.u) || apart(a.v, b.v, c.v, d.v)
}

fn bits((a, b): Segment) -> [u64; 4] {
    [a.u, a.v, b.u, b.v].map(f64::to_bits)
}

/// The pairs with boxes that are not apart, in the order that `search` hands
/// them over, when none of them meets.
fn close_pairs(
    search: impl FnOnce(&mut dyn FnMut(Segment, Segment) -> Result<bool, LocateError>),
) -> Vec<([u64; 4], [u64; 4])> {
    let mut found = Vec::new();
    search(&mut |one, other| {
        if !boxes_apart(one, other) {
            found.push((bits(one), bits(other)));
        }
        Ok(false)
    });
    found
}

fn agrees(ones: &[Segment], others: &[Segment]) {
    for (ones, others) in [(ones, others), (others, ones)] {
        assert_eq!(
            any_meet(ones, others, &mut 0, segments_meet),
            every_pair(ones, others, segments_meet),
            "{ones:?} against {others:?}"
        );
        let new = close_pairs(|meet| {
            assert_eq!(any_meet(ones, others, &mut 0, meet), Ok(false));
        });
        let old = close_pairs(|meet| {
            assert_eq!(every_pair(ones, others, meet), Ok(false));
        });
        assert_eq!(new, old, "{ones:?} against {others:?}");
    }
}

struct Random(u64);

impl Random {
    fn below(&mut self, n: u64) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0 % n
    }

    /// Small whole numbers, so that corners and sides coincide often, or
    /// numbers a bit beside them.
    fn coordinate(&mut self, about: u64) -> f64 {
        let whole = self.below(about) as f64;
        match self.below(8) {
            0 => whole.next_up(),
            1 => whole.next_down(),
            2 => whole + self.below(1000) as f64 / 1000.0,
            _ => whole,
        }
    }

    fn point(&mut self, about: u64) -> Point2 {
        Point2::new(self.coordinate(about), self.coordinate(about))
    }

    fn walk(&mut self, about: u64) -> Vec<Segment> {
        let length = self.below(40) as usize;
        let mut at = self.point(about);
        (0..length)
            .map(|_| {
                let to = if self.below(10) == 0 {
                    self.point(about)
                } else {
                    let step = |x: f64, r: &mut Random| x + r.below(3) as f64 - 1.0;
                    Point2::new(step(at.u, self), step(at.v, self))
                };
                let segment = (at, to);
                at = to;
                segment
            })
            .collect()
    }
}

fn closed(points: &[Point2]) -> Vec<Segment> {
    (0..points.len())
        .map(|i| (points[i], points[(i + 1) % points.len()]))
        .collect()
}

/// The same segments with `u` and `v` swapped.
fn turned(of: &[Segment]) -> Vec<Segment> {
    let turn = |p: Point2| Point2::new(p.v, p.u);
    of.iter().map(|&(a, b)| (turn(a), turn(b))).collect()
}

/// `n` segments in level runs of ten, one above another, each run two above the
/// last and the first at `v = from`.
fn level_runs(from: f64, n: usize) -> Vec<Segment> {
    (0..n)
        .map(|i| {
            let (u, v) = ((i % 10) as f64, from + 2.0 * (i / 10) as f64);
            (Point2::new(u, v), Point2::new(u + 1.0, v))
        })
        .collect()
}

fn ring(centre: [f64; 2], radius: f64, n: usize) -> Vec<Segment> {
    let points: Vec<_> = (0..n)
        .map(|i| {
            let (sin, cos) = (TAU * i as f64 / n as f64).sin_cos();
            Point2::new(centre[0] + radius * cos, centre[1] + radius * sin)
        })
        .collect();
    closed(&points)
}

#[test]
fn random_polylines_get_the_answer_of_every_pair() {
    let mut random = Random(0x9e37_79b9_7f4a_7c15);
    let mut met = [0, 0];
    for _ in 0..4000 {
        let about = 2 + random.below(60);
        let (ones, others) = (random.walk(about), random.walk(about));
        met[usize::from(every_pair(&ones, &others, segments_meet).unwrap())] += 1;
        agrees(&ones, &others);
    }
    assert!(met.iter().all(|&of| of > 500), "{met:?}");
}

#[test]
fn polylines_that_touch_at_one_place_or_just_miss_get_the_answer_of_every_pair() {
    // A comb of `n` teeth under a flat line, with one tooth raised to it.
    for n in [1, 2, 3, 7, 16, 33] {
        let line: Vec<_> = (0..n)
            .map(|i| {
                let u = f64::from(i);
                (Point2::new(u, 1.0), Point2::new(u + 1.0, 1.0))
            })
            .collect();
        for raised in 0..n {
            for (top, want) in [
                (1.0_f64.next_down(), false),
                (1.0, true),
                (1.0_f64.next_up(), true),
            ] {
                let teeth: Vec<_> = (0..n)
                    .map(|i| {
                        let u = f64::from(i) + 0.5;
                        let tip = if i == raised { top } else { 0.5 };
                        (Point2::new(u, 0.0), Point2::new(u, tip))
                    })
                    .collect();
                assert_eq!(any_meet(&teeth, &line, &mut 0, segments_meet), Ok(want));
                agrees(&teeth, &line);
                // The same on its side, so that the threshold is in `u`.
                agrees(&turned(&teeth), &turned(&line));
            }
        }
    }
}

#[test]
fn rings_and_long_sides_get_the_answer_of_every_pair() {
    let square = closed(&[
        Point2::new(-1.0, -1.0),
        Point2::new(1.0, -1.0),
        Point2::new(1.0, 1.0),
        Point2::new(-1.0, 1.0),
    ]);
    for n in [3, 4, 5, 64, 101] {
        let one = ring([0.0, 0.0], 1.0, n);
        for radius in [0.5, 1.0_f64.next_down(), 1.0, 1.0_f64.next_up(), 1.5] {
            agrees(&one, &ring([0.0, 0.0], radius, n));
            agrees(&one, &ring([2.0, 0.0], radius, n));
        }
        agrees(&one, &square);
    }
    agrees(&[], &square);
}

#[test]
fn what_is_not_finite_stops_the_search_where_every_pair_does() {
    let mut random = Random(0x2545_f491_4f6c_dd1d);
    let mut refused = 0;
    for _ in 0..4000 {
        let (mut ones, others) = (random.walk(12), random.walk(12));
        for _ in 0..random.below(4) {
            if ones.is_empty() {
                break;
            }
            let at = random.below(ones.len() as u64) as usize;
            let bad = [f64::NAN, f64::INFINITY, f64::NEG_INFINITY][random.below(3) as usize];
            let (a, b) = &mut ones[at];
            match random.below(6) {
                0 => a.u = bad,
                1 => a.v = bad,
                2 => b.u = bad,
                3 => b.v = bad,
                4 => (a.u, b.u) = (bad, bad),
                _ => (a.v, b.v) = (bad, bad),
            }
        }
        // Not `agrees`: the pairs after the first error are never looked at.
        for (ones, others) in [(&ones, &others), (&others, &ones)] {
            let want = every_pair(ones, others, segments_meet);
            refused += u32::from(want.is_err());
            assert_eq!(
                any_meet(ones, others, &mut 0, segments_meet),
                want,
                "{ones:?} against {others:?}"
            );
        }
    }
    assert!(refused > 500, "{refused}");
}

/// Two loops of about the given number of segments each.
type Loops = fn(usize) -> [Vec<Segment>; 2];

/// The boxes looked at and the pairs handed over, for loops of `n` segments
/// that nowhere meet.
fn work(loops: Loops, n: usize) -> (usize, usize) {
    let [ones, others] = loops(n);
    let (mut looked, mut met) = (0, 0);
    let answer = any_meet(&ones, &others, &mut looked, |one, other| {
        met += 1;
        segments_meet(one, other)
    });
    assert_eq!(answer, Ok(false));
    (looked, met)
}

#[test]
fn the_work_of_a_search_grows_nearly_linearly_with_the_segments() {
    let cases: [(&str, Loops); 5] = [
        ("rings within one another", |n| {
            [ring([0.0, 0.0], 1.0, n), ring([0.0, 0.0], 0.999, n)]
        }),
        ("rings apart", |n| {
            [ring([0.0, 0.0], 1.0, n), ring([3.0, 0.0], 1.0, n)]
        }),
        ("waves side by side", |n| {
            [0.0, 0.01].map(|up| {
                let points: Vec<_> = (0..=n)
                    .map(|i| {
                        let u = TAU * i as f64 / n as f64;
                        Point2::new(u, u.sin() + up)
                    })
                    .collect();
                points.windows(2).map(|p| (p[0], p[1])).collect()
            })
        }),
        // Only `v` tells a run of one from the runs of the other.
        ("level runs, one above another", |n| {
            [level_runs(1.0, n), level_runs(0.0, n)]
        }),
        // Only `u` does.
        ("upright runs, side by side", |n| {
            [1.0, 0.0].map(|from| turned(&level_runs(from, n)))
        }),
    ];
    for (name, loops) in cases {
        let (small, large) = (work(loops, 2000), work(loops, 8000));
        // Four times the segments: `n log n` is under 5 times the work, and
        // all pairs are 16 times it.
        assert!(large.0 <= 6 * small.0, "{name}: {small:?}, {large:?}");
        assert!(large.1 <= 6 * small.1, "{name}: {small:?}, {large:?}");
        assert!(large.0 <= 100 * 8000, "{name}: {large:?}");
    }
}
