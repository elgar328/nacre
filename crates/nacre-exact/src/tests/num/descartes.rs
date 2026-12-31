//! Gates for the roots told apart by intervals: the counting of signs that are not all known, and
//! what an interval polynomial is not said to have.

use super::*;

const PREC: usize = 128;

fn int(v: i64) -> HpBounded {
    HpBounded::of_bigint(&v.into(), PREC)
}

/// An interval about zero.
fn unknown() -> HpBounded {
    let mut x = int(0);
    x.error = crate::Mag::above(&int(1).value);
    x
}

/// The sign changes along signs that are known or zero, as Descartes counts them.
fn counted(signs: &[i8]) -> usize {
    let signs: Vec<i8> = signs.iter().copied().filter(|&s| s != 0).collect();
    signs.windows(2).filter(|w| w[0] != w[1]).count()
}

#[test]
fn sign_changes_are_the_fewest_and_the_most_there_may_be() {
    let known = [None, Some(false), Some(true)];
    let mut rows = 0;
    for len in 0..=5u32 {
        for k in 0..3usize.pow(len) {
            let signs: Vec<_> = (0..len).map(|i| known[k / 3usize.pow(i) % 3]).collect();
            // Every way to give the unknown ones a sign, or none.
            let ways = (0..3usize.pow(len)).map(|w| {
                (0..len)
                    .map(|i| match signs[i as usize] {
                        Some(s) => i8::from(s) * 2 - 1,
                        None => (w / 3usize.pow(i) % 3) as i8 - 1,
                    })
                    .collect::<Vec<_>>()
            });
            let all: Vec<usize> = ways.map(|w| counted(&w)).collect();
            let want = (all.iter().min(), all.iter().max());
            let got = changes(&signs);
            assert_eq!((Some(&got.0), Some(&got.1)), want, "{signs:?}");
            rows += 1;
        }
    }
    assert_eq!(rows, 364);
}

/// `x` less a number about zero, on `(0, 1)`: whether the root is in the interval is not known.
#[test]
fn a_root_that_may_be_at_the_end_is_not_said_to_be_inside() {
    let coeffs = [unknown(), int(4)];
    let near = Near {
        coeffs: &coeffs,
        prec: PREC,
    };
    assert_eq!(near.over(&Q::zero(), &Q::one()), Some((0, 1)));
}

/// Nothing tells `4x² + e` from having two roots, one or none where `e` is about zero.
#[test]
fn a_root_no_interval_tells_ends_the_halving() {
    let coeffs = [unknown(), int(0), int(4)];
    assert!(isolated(&coeffs, false, PREC, &|_| false).is_none());
    // Nothing bounds the roots where the leading coefficient may be none.
    assert!(isolated(&[int(-1), int(1), unknown()], false, PREC, &|_| false).is_none());
    // With zero a root beside them, what is about it cannot be cleared.
    assert!(isolated(&coeffs, true, PREC, &|_| false).is_none());
}
