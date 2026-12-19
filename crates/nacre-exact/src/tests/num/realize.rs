//! Gates for a [`NumDef`]'s realizations: an `f64` end is on its side of the value **exactly**
//! (asked of [`NumDef::cmp_value`], which shares nothing with the interval arithmetic), and the
//! arbitrary-precision interval holds the value and is formed wherever the value exists.

use super::*;
use crate::{BigRat, Rat};
use core::cmp::Ordering;
use num_bigint::BigInt;

fn int(v: i128) -> NumDef {
    NumDef::from(Rat::from_int(v))
}

fn frac(n: i128, d: i128) -> NumDef {
    NumDef::from(Rat::new(n, d).expect("a test rational"))
}

fn root(x: &NumDef) -> NumDef {
    x.sqrt().expect("a non-negative radicand")
}

/// `2ᵉ`, at any `e`.
fn pow2(e: i64) -> NumDef {
    let p = BigInt::from(1) << e.unsigned_abs();
    let one = BigInt::from(1);
    let r = if e >= 0 {
        num_rational::Ratio::new(p, one)
    } else {
        num_rational::Ratio::new(one, p)
    };
    NumDef::rat(BigRat(r))
}

/// A finite `f64` as the number it is.
fn of_f64(x: f64) -> NumDef {
    let (m, e) = (
        x.to_bits() & ((1 << 52) - 1),
        ((x.to_bits() >> 52) & 0x7ff) as i64,
    );
    let (m, e) = if e == 0 {
        (m, -1074)
    } else {
        (m | (1 << 52), e - 1075)
    };
    let v = int(i128::from(m)).mul(&pow2(e));
    if x.is_sign_negative() { v.neg() } else { v }
}

/// Both ends are on their sides, exactly; an infinite end is on its side of anything.
fn ends_hold(x: &NumDef) -> (f64, f64) {
    let (lo, hi) = (x.lower_f64(), x.upper_f64());
    assert!(!lo.is_nan() && !hi.is_nan());
    assert!(lo < f64::INFINITY && hi > f64::NEG_INFINITY, "{lo} {hi}");
    if lo.is_finite() {
        assert_ne!(of_f64(lo).cmp_value(x), Ordering::Greater, "lower {lo:e}");
    }
    if hi.is_finite() {
        assert_ne!(of_f64(hi).cmp_value(x), Ordering::Less, "upper {hi:e}");
    }
    (lo, hi)
}

/// The two ends, and that they are within `ulps` steps of each other.
fn ends_are_close(x: &NumDef, ulps: u64) {
    let (lo, hi) = ends_hold(x);
    assert!(lo.is_finite() && hi.is_finite());
    let steps = (hi.to_bits() as i64 - lo.to_bits() as i64).unsigned_abs();
    assert!(
        lo.signum() == hi.signum() && steps <= ulps,
        "{lo:e} .. {hi:e}: {steps} steps"
    );
}

#[test]
fn a_rational_that_is_an_f64_is_returned_as_it_stands() {
    for x in [0.0, 1.0, -0.375, 0.1, 2.5e30] {
        let n = NumDef::from(Rat::try_from_f64(x).expect("an f64 a Rat holds"));
        assert_eq!((n.lower_f64(), n.upper_f64()), (x, x));
    }
}

#[test]
fn the_ends_hold_at_the_edges_of_f64() {
    let max = of_f64(f64::MAX);
    // Past the largest f64: the outward end is infinite, the inward one finite.
    let twice = max.add(&max);
    assert_eq!(ends_hold(&twice), (f64::MAX, f64::INFINITY));
    assert_eq!(ends_hold(&twice.neg()), (f64::NEG_INFINITY, -f64::MAX));
    ends_hold(&max);
    ends_hold(&max.neg());
    // Below the normal range: zero inward, the smallest normal outward.
    let tiny = pow2(-1050);
    assert_eq!(ends_hold(&tiny), (0.0, f64::MIN_POSITIVE));
    assert_eq!(ends_hold(&tiny.neg()), (-f64::MIN_POSITIVE, 0.0));
    // Between two f64s.
    let (lo, hi) = ends_hold(&int(1).add(&pow2(-53)));
    assert!(lo <= 1.0 && hi >= 1.0_f64.next_up());
}

/// A product or a quotient too small for an `f64` is not zero: its ends are zero and the smallest
/// normal value, and a factor that brings it back to size finds it whole. The parts are products
/// of `Rat` leaves, each inside the `f64` range on its own.
#[test]
fn a_product_below_the_f64_range_keeps_its_ends() {
    let s2 = root(&int(2));
    let (mut a, mut b) = (s2.clone(), s2.clone());
    for _ in 0..7 {
        a = a.mul(&pow2(-100));
        b = b.mul(&pow2(100));
    }
    // (√2·2⁻⁷⁰⁰)² = 2⁻¹³⁹⁹.
    let y = a.mul(&a);
    assert_eq!(y.cmp_value(&pow2(-1399)), Ordering::Equal);
    assert_eq!(ends_hold(&y), (0.0, f64::MIN_POSITIVE));
    // … times (√2·2⁷⁰⁰)², one factor at a time, is 4.
    let w = y.mul(&b).mul(&b);
    assert_eq!(w.cmp_value(&int(4)), Ordering::Equal);
    ends_are_close(&w, 8);
    // (√2·2⁻⁷⁰⁰) ÷ (√2·2⁷⁰⁰) = 2⁻¹⁴⁰⁰.
    let z = a.div(&b).expect("a divisor off zero");
    assert_eq!(ends_hold(&z), (0.0, f64::MIN_POSITIVE));
    // A cancelled difference, scaled down and squared: 2⁻¹³²⁰.
    let mut d = s2.add(&pow2(-60)).sub(&s2);
    for _ in 0..6 {
        d = d.mul(&pow2(-100));
    }
    let d2 = d.mul(&d);
    assert_eq!(ends_hold(&d2), (0.0, f64::MIN_POSITIVE));
    let (lo, hi) = ends_hold(&d2.neg());
    assert_eq!((lo, hi), (-f64::MIN_POSITIVE, 0.0));
    assert!(hi.is_sign_positive());
}

/// A precision of zero bits is raised like any other that realizes nothing.
#[test]
fn the_precision_is_raised_from_zero() {
    let x = root(&int(2));
    let v = x.hp(0).expect("realized");
    let (lo, hi) = crate::realize::interval_ends(&v.value, v.error).expect("ends");
    let (lo, hi) = (beside(&lo, false), beside(&hi, true));
    assert_ne!(of_f64(lo).cmp_value(&x), Ordering::Greater);
    assert_ne!(of_f64(hi).cmp_value(&x), Ordering::Less);
}

#[test]
fn everyday_values_come_back_within_a_few_steps() {
    let s2 = root(&int(2));
    ends_are_close(&s2, 8);
    ends_are_close(&frac(1, 3).sub(&root(&frac(7, 5))), 32);
    ends_are_close(
        &int(1).div(&int(1).add(&s2)).expect("a divisor off zero"),
        32,
    );
    ends_are_close(&root(&int(3).add(&int(2).mul(&s2))), 32);
    // A leaf wider than a `Rat`.
    ends_are_close(&root(&pow2(301)), 4);
}

/// A radicand and a divisor that are small differences of large parts carry a radius far above
/// their own rounding, and the root and the quotient must carry it on.
#[test]
fn a_cancelled_part_keeps_its_radius() {
    let s2 = root(&int(2));
    // 3⁻⁶³ is no multiple of √2's last place at 128 bits, so the sum and the difference both
    // round, and some hundred of those bits cancel.
    let small = s2.add(&frac(1, 3i128.pow(63))).sub(&s2);
    let (lo, hi) = ends_hold(&root(&small));
    assert!(lo > 9.3e-16 && hi < 9.4e-16, "{lo:e} .. {hi:e}");
    let (lo, hi) = ends_hold(&int(1).div(&small).expect("not zero"));
    assert!(lo > 1.14e30 && hi < 1.15e30, "{lo:e} .. {hi:e}");
}

#[test]
fn a_value_that_is_zero_with_radicals_is_straddled() {
    let s2 = root(&int(2));
    let zero = int(1).add(&s2).sub(&root(&int(3).add(&int(2).mul(&s2))));
    let (lo, hi) = ends_hold(&zero);
    assert!(
        lo <= 0.0 && hi >= 0.0 && hi - lo < 1e-14,
        "{lo:e} .. {hi:e}"
    );
}

/// A divisor and a radicand that 128 bits cannot tell from zero, each known not to be: the wide
/// realization raises its precision until the interval clears.
#[test]
fn a_part_nearly_zero_is_realized_by_raising_the_precision() {
    let s2 = root(&int(2));
    let near = int(1)
        .add(&s2)
        .sub(&root(&int(3).add(&int(2).mul(&s2))))
        .add(&pow2(-300));
    assert_eq!(near.cmp_value(&pow2(-300)), Ordering::Equal);
    // 1/near = 2³⁰⁰.
    let inv = int(1).div(&near).expect("near is not zero");
    let v = inv.hp(128).expect("the quotient is realized");
    assert_eq!(v.sign(), Some(true));
    assert_eq!(inv.cmp_value(&pow2(300)), Ordering::Equal);
    ends_are_close(&inv, 8);
    // √near = 2⁻¹⁵⁰.
    let r = root(&near);
    assert_eq!(r.hp(128).expect("the root is realized").sign(), Some(true));
    ends_are_close(&r, 8);
    // The root of a zero that folded to a leaf.
    let folded = root(&s2.mul(&s2).sub(&int(2)));
    assert_eq!((folded.lower_f64(), folded.upper_f64()), (0.0, 0.0));
    assert!(folded.hp(128).is_some());
}

#[test]
fn a_shared_expression_is_realized_once() {
    let mut x = root(&int(2));
    for _ in 0..30 {
        x = x.add(&x);
    }
    ends_are_close(&x, 200);
    assert_eq!(x.hp(128).expect("realized").sign(), Some(true));
}

/// The interval at `prec` bits holds the value: a rational strictly between the value and a
/// neighbour is on the same side of the interval's two ends as of the value.
#[test]
fn the_wide_interval_holds_the_value() {
    let x = frac(1, 3).sub(&root(&frac(7, 5)));
    for prec in [64, 128, 512] {
        let v = x.hp(prec).expect("realized");
        let (lo, hi) = crate::realize::interval_ends(&v.value, v.error).expect("ends");
        let (lo, hi) = (beside(&lo, false), beside(&hi, true));
        assert_ne!(of_f64(lo).cmp_value(&x), Ordering::Greater);
        assert_ne!(of_f64(hi).cmp_value(&x), Ordering::Less);
        assert!(hi - lo < 1e-15);
    }
}

/// The nearest `f64` by the definition: no `f64` is closer, exactly, and a tie went to the even
/// one.
fn is_nearest(x: &NumDef, got: f64) {
    let dist = |f: f64| {
        let d = x.sub(&of_f64(f));
        if d.sign() == crate::Orient::Negative {
            d.neg()
        } else {
            d
        }
    };
    for other in [got.next_down(), got.next_up()] {
        match dist(got).cmp_value(&dist(other)) {
            Ordering::Less => {}
            Ordering::Equal => assert_eq!(got.to_bits() & 1, 0, "a tie at {got:e} went odd"),
            Ordering::Greater => panic!("{other:e} is nearer than {got:e}"),
        }
    }
}

/// A statement that is exactly zero, exactly an `f64`, or exactly between two has no interval
/// that says so; the nearest `f64` is decided all the same.
#[test]
fn the_nearest_f64_is_decided_where_no_interval_decides() {
    let s2 = root(&int(2));
    assert_eq!(root(&int(8)).sub(&int(2).mul(&s2)).nearest_f64(), Some(0.0));
    assert_eq!(s2.mul(&s2).nearest_f64(), Some(2.0));
    assert_eq!(s2.mul(&s2).neg().nearest_f64(), Some(-2.0));
    // Halfway between 2 and its neighbour above, stated with a radical: the even one, which is 2.
    let up = 2.0f64.next_up();
    let half = s2.mul(&s2).add(&of_f64(up).sub(&int(2)).mul(&frac(1, 2)));
    assert!(half.as_rat().is_none());
    assert_eq!(half.nearest_f64(), Some(2.0));
    // Halfway between that neighbour and the next: the even one is the upper.
    let upper = up.next_up();
    let half = s2.mul(&s2).add(&of_f64(up).sub(&int(2)).mul(&frac(3, 2)));
    assert_eq!(half.nearest_f64(), Some(upper));
    assert_eq!(half.neg().nearest_f64(), Some(-upper));
    // A hair either side of a midpoint, far below any interval's reach at the first rung.
    let hair = pow2(-900);
    let mid = s2.mul(&s2).add(&of_f64(up).sub(&int(2)).mul(&frac(1, 2)));
    assert_eq!(mid.add(&hair).nearest_f64(), Some(up));
    assert_eq!(mid.sub(&hair).nearest_f64(), Some(2.0));
}

/// The range's edges are a leaf's: a value whose nearest `f64` is not normal has none, and the
/// last value that rounds into the range still does.
#[test]
fn the_nearest_f64_keeps_the_normal_range_of_a_leaf() {
    let s2 = root(&int(2));
    let one = s2.mul(&s2).sub(&int(1));
    assert!(one.as_rat().is_none());
    let stated = |x: &NumDef| x.mul(&one);
    let (mp, max) = (f64::MIN_POSITIVE, f64::MAX);
    // The bottom edge is the subnormal grid's midpoint under `MIN_POSITIVE`.
    let edge = of_f64(mp).sub(&of_f64(f64::from_bits(1)).mul(&frac(1, 2)));
    let hair = pow2(-1200);
    assert_eq!(stated(&edge).nearest_f64(), Some(mp));
    assert_eq!(stated(&edge).neg().nearest_f64(), Some(-mp));
    assert_eq!(stated(&edge.sub(&hair)).nearest_f64(), None);
    assert_eq!(stated(&pow2(-1100)).nearest_f64(), None);
    assert_eq!(stated(&pow2(-5000)).nearest_f64(), None);
    // The top edge is half a step past `MAX`.
    let edge = of_f64(max).add(&of_f64(max).sub(&of_f64(max.next_down())).mul(&frac(1, 2)));
    assert_eq!(stated(&edge.sub(&hair)).nearest_f64(), Some(max));
    assert_eq!(stated(&edge).nearest_f64(), None);
    assert_eq!(stated(&edge).neg().nearest_f64(), None);
    assert_eq!(stated(&pow2(5000)).nearest_f64(), None);
    // Each agrees with the same value as a leaf.
    for x in [
        edge.clone(),
        edge.sub(&hair),
        pow2(-1100),
        of_f64(mp),
        of_f64(max),
    ] {
        assert_eq!(stated(&x).nearest_f64(), x.nearest_f64());
    }
}

fn small() -> impl proptest::strategy::Strategy<Value = Rat> {
    use proptest::prelude::*;
    (-2000i128..2000, 1i128..300).prop_map(|(n, d)| Rat::new(n, d).expect("a test rational"))
}

fn positive() -> impl proptest::strategy::Strategy<Value = Rat> {
    use proptest::prelude::*;
    (1i128..2000, 1i128..300).prop_map(|(n, d)| Rat::new(n, d).expect("a test rational"))
}

proptest::proptest! {
    #![proptest_config(proptest::test_runner::Config::with_failure_persistence(
        proptest::test_runner::FileFailurePersistence::WithSource("proptest-regressions")
    ))]

    /// Sums, products, quotients and nested roots: each end is on its side, exactly — and at
    /// scales from 10⁻³⁰ to 10³⁰.
    #[test]
    fn each_end_is_on_its_side(
        v in proptest::collection::vec(small(), 5), w in proptest::collection::vec(positive(), 4),
        scale in -100i64..100,
    ) {
        let n = |r: Rat| NumDef::from(r);
        let k = pow2(scale);
        let d = root(&n(w[0]));
        let c = n(v[0]).add(&n(v[1]).mul(&d));
        let t = n(v[2]).sub(&root(&n(w[1]).add(&n(w[2]).mul(&d))));
        let end = n(v[3]).mul(&k).sub(&root(&n(w[3]).mul(&k).mul(&k)));
        let mut all = vec![c.clone(), t.clone(), c.mul(&t).mul(&k), end, c.sub(&t).mul(&c.add(&t))];
        if let Some(q) = t.div(&c) {
            all.push(q);
        }
        for x in &all {
            ends_hold(x);
        }
    }

    /// The nearest `f64` of sums, products, quotients and nested roots is the nearest, exactly,
    /// and lies between the two ends.
    #[test]
    fn the_nearest_f64_is_the_nearest(
        v in proptest::collection::vec(small(), 4), w in proptest::collection::vec(positive(), 3),
        scale in -100i64..100,
    ) {
        let n = |r: Rat| NumDef::from(r);
        let k = pow2(scale);
        let d = root(&n(w[0]));
        let c = n(v[0]).add(&n(v[1]).mul(&d));
        let t = n(v[2]).sub(&root(&n(w[1]).add(&n(w[2]).mul(&d))));
        for x in [c.clone(), t.clone(), c.mul(&t).mul(&k), n(v[3]).mul(&k).sub(&t)] {
            let got = x.nearest_f64().expect("in the normal range");
            if got == 0.0 {
                proptest::prop_assert_eq!(x.sign(), crate::Orient::Zero);
            } else {
                is_nearest(&x, got);
                proptest::prop_assert!(x.lower_f64() <= got && got <= x.upper_f64());
            }
        }
    }

    /// A leaf's nearest `f64` is its rational's.
    #[test]
    fn a_leafs_nearest_f64_is_the_rationals(r in small(), scale in -60i64..60) {
        let x = NumDef::from(r).mul(&pow2(scale));
        let leaf = x.as_rat().expect("a leaf");
        proptest::prop_assert_eq!(
            x.nearest_f64(),
            crate::realize::nearest_normal_f64(leaf.numer(), leaf.denom())
        );
    }
}
