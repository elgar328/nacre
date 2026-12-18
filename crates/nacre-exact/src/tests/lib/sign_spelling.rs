//! A sign's spellings — `Orient`, `i8`, `Ordering`, a definite `bool` — and the one place each
//! conversion is written (`Orient`'s methods and its `Neg`/`From`), checked over every value; and
//! the one reading of a number's sign (`Rat::sign`, `big_orient`).

use super::*;
use core::cmp::Ordering;

const ALL: [Orient; 3] = [Orient::Positive, Orient::Negative, Orient::Zero];

#[test]
fn signum_is_the_sign_as_an_integer() {
    assert_eq!(Orient::Positive.signum(), 1);
    assert_eq!(Orient::Negative.signum(), -1);
    assert_eq!(Orient::Zero.signum(), 0);
}

#[test]
fn negation_turns_the_integer_sign() {
    for o in ALL {
        assert_eq!((-o).signum(), -o.signum(), "{o:?}");
        assert_eq!(-(-o), o, "{o:?}");
    }
}

#[test]
fn ordering_round_trips_and_greater_is_positive() {
    for o in ALL {
        assert_eq!(Orient::from(Ordering::from(o)), o, "{o:?}");
    }
    for ord in [Ordering::Less, Ordering::Equal, Ordering::Greater] {
        assert_eq!(Ordering::from(Orient::from(ord)), ord, "{ord:?}");
    }
    // The sign of `a − b` is `a.cmp(&b)`: an integer read through `cmp(&0)` keeps its sign.
    for s in [-1i8, 0, 1] {
        assert_eq!(Orient::from(s.cmp(&0)).signum(), s);
    }
}

#[test]
fn a_definite_bool_is_positive_or_negative() {
    assert_eq!(Orient::from_positive(true), Orient::Positive);
    assert_eq!(Orient::from_positive(false), Orient::Negative);
}

#[test]
fn a_bigint_sign_reads_alike_in_both_spellings() {
    for n in [-7i64, -1, 0, 1, 42] {
        let x = num_bigint::BigInt::from(n);
        assert_eq!(big_orient(&x).signum(), big_sign(&x), "{n}");
        assert_eq!(big_orient(&x), Orient::from(n.cmp(&0)), "{n}");
    }
}

#[test]
fn a_rat_sign_is_its_numerators() {
    // The denominator is positive in lowest terms, so the numerator carries the sign — read here
    // apart from `Rat::sign`'s comparison with zero.
    let third = |n| Rat::new(n, 3).expect("in range");
    let values = [
        Rat::from_int(i128::MIN),
        Rat::from_int(-2),
        Rat::from_int(-1),
        third(-1),
        Rat::from_int(0),
        Rat::new(1, i128::MAX).expect("in range"),
        third(1),
        Rat::from_int(1),
        Rat::from_int(2),
        Rat::from_int(i128::MAX),
    ];
    for r in values {
        assert!(r.denom() > 0, "{r:?}");
        assert_eq!(r.sign().signum(), r.numer().signum() as i8, "{r:?}");
    }
}
