//! Gates for the tower's sign: the ladder arm by arm on elements whose value is
//! known by construction, and agreement with an interval realization wherever that decides.

use super::*;
use crate::HpBounded;
use num_traits::Zero;

fn ints(v: &[i64]) -> El {
    v.iter().map(|&c| BigInt::from(c)).collect()
}

/// A tower over the integer radicands `r`, each independent of the ones before.
fn over(r: &[i64]) -> Tower {
    let mut t = Tower::default();
    for &c in r {
        t.root(ints(&[c]));
    }
    t
}

/// The generator `k` as an element.
fn generator(k: usize) -> El {
    let mut g = vec![BigInt::zero(); 2 << k];
    g[1 << k] = BigInt::from(1);
    g
}

/// The element as an interval at `prec` bits — the oracle, which shares nothing with the
/// recursion but the definition of an element.
fn realize(t: &Tower, x: &[BigInt], prec: usize) -> HpBounded {
    let x = trim(t, x);
    if x.len() == 1 {
        return HpBounded::of_bigint(&x[0], prec);
    }
    let (k, h) = t.top(x.len());
    let (p, q) = x.split_at(h);
    let Storey::Radical { rad, .. } = t.storey(k) else {
        panic!("the oracle reads radicals");
    };
    let r = realize(t, rad, prec);
    let root = r.mul(&r.inv_sqrt(prec).expect("a radicand off zero"), prec);
    realize(t, p, prec).add(&root.mul(&realize(t, q, prec), prec), prec)
}

fn interval_sign(t: &Tower, x: &[BigInt]) -> Option<Orient> {
    realize(t, x, 512).sign().map(Orient::from_positive)
}

#[test]
fn a_zero_radicand_silences_its_coefficient() {
    // 0 + 5·√0: the coefficient's sign is not the answer.
    let t = over(&[0]);
    assert_eq!(t.sign(&ints(&[0, 5])), Orient::Zero);
    assert_eq!(t.sign(&ints(&[-3, 5])), Orient::Negative);
    // The same with a radicand that is zero without a zero coefficient: √8 − 2√2.
    let mut t = over(&[2, 8]);
    let mut x = t.root(ints(&[0, -2, 1, 0]));
    assert_eq!(t.sign(&x), Orient::Zero);
    x[0] = BigInt::from(-7);
    assert_eq!(t.sign(&x), Orient::Negative);
}

#[test]
fn a_part_that_is_zero_by_value_is_read_as_zero() {
    // P = √8 − 2√2 (no zero coefficient, value 0), Q = 1, r = 3: the value is √3.
    let t = over(&[2, 8, 3]);
    assert_eq!(t.sign(&ints(&[0, -2, 1, 0, 1, 0, 0, 0])), Orient::Positive);
    assert_eq!(t.sign(&ints(&[0, 2, -1, 0, -1, 0, 0, 0])), Orient::Negative);
    // P = 1, Q = √8 − 2√2: the value is 1.
    assert_eq!(t.sign(&ints(&[1, 0, 0, 0, 0, -2, 1, 0])), Orient::Positive);
    assert_eq!(t.sign(&ints(&[-1, 0, 0, 0, 0, 2, -1, 0])), Orient::Negative);
}

#[test]
fn identities_are_zero() {
    // 3·√5 − √45.
    let t = over(&[5, 45]);
    assert_eq!(t.sign(&ints(&[0, 3, -1, 0])), Orient::Zero);
    // √2·√3 − √6.
    let t = over(&[2, 3, 6]);
    let x = sub(&t.mul(&generator(0), &generator(1)), &generator(2));
    assert_eq!(t.sign(&x), Orient::Zero);
    // (√(3 + 2√2))² − (3 + 2√2), and √(3 + 2√2) − (1 + √2).
    let mut t = over(&[2]);
    let r = ints(&[3, 2]);
    let g = t.root(r.clone());
    assert_eq!(t.sign(&sub(&t.mul(&g, &g), &r)), Orient::Zero);
    assert_eq!(t.sign(&sub(&g, &ints(&[1, 1]))), Orient::Zero);
    assert_eq!(t.sign(&sub(&g, &ints(&[1, 2]))), Orient::Negative);
}

#[test]
fn opposite_signs_take_the_sign_of_the_rational_part() {
    // −3 + 2√3 > 0 while 9 − 12 < 0; 3 − 2√3 < 0.
    let t = over(&[3]);
    assert_eq!(t.sign(&ints(&[-3, 2])), Orient::Positive);
    assert_eq!(t.sign(&ints(&[3, -2])), Orient::Negative);
    // 7 − 4√3 > 0 (49 > 48), −7 + 4√3 < 0.
    assert_eq!(t.sign(&ints(&[7, -4])), Orient::Positive);
    assert_eq!(t.sign(&ints(&[-7, 4])), Orient::Negative);
}

#[test]
fn a_product_is_the_product() {
    // (1 + √2)(3 − √2) = 1 + 2√2.
    let t = over(&[2]);
    assert_eq!(t.mul(&ints(&[1, 1]), &ints(&[3, -1])), ints(&[1, 2]));
    // An element of a lower storey times one of a higher.
    let t = over(&[2, 3]);
    assert_eq!(
        t.mul(&ints(&[0, 1]), &ints(&[0, 0, 1, 0])),
        ints(&[0, 0, 0, 1])
    );
}

proptest::proptest! {
    #![proptest_config(proptest::test_runner::Config::with_failure_persistence(
        proptest::test_runner::FileFailurePersistence::WithSource("proptest-regressions")
    ))]

    /// Three generators, the second's radicand nested in the first: wherever the interval decides,
    /// the recursion says the same; where it cannot, the recursion says zero or the element is
    /// closer to zero than 512 bits show.
    #[test]
    fn the_recursion_agrees_with_the_interval(
        r0 in 1i64..50, p in 1i64..50, q in 1i64..50, r2 in 1i64..50,
        x in proptest::collection::vec(-40i64..40, 8),
    ) {
        proptest::prop_assume!(r0 != r2);
        let mut t = over(&[r0]);
        t.root(ints(&[p, q]));
        t.root(ints(&[r2]));
        let x = ints(&x);
        if let Some(want) = interval_sign(&t, &x) {
            proptest::prop_assert_eq!(t.sign(&x), want);
        }
    }

    /// `x·x` is never negative, and `x·x − x·x` is zero however it is spelled.
    #[test]
    fn a_square_is_not_negative(
        r0 in 0i64..50, r1 in 0i64..50,
        x in proptest::collection::vec(-40i64..40, 4),
        y in proptest::collection::vec(-40i64..40, 4),
    ) {
        proptest::prop_assume!(r0 != r1);
        let t = over(&[r0, r1]);
        let (x, y) = (ints(&x), ints(&y));
        proptest::prop_assert_ne!(t.sign(&t.mul(&x, &x)), Orient::Negative);
        // (x + y)(x − y) − (x·x − y·y)
        let lhs = t.mul(&add(&x, &y), &sub(&x, &y));
        let rhs = sub(&t.mul(&x, &x), &t.mul(&y, &y));
        proptest::prop_assert_eq!(t.sign(&sub(&lhs, &rhs)), Orient::Zero);
    }
}

#[test]
fn one_radicand_is_one_generator() {
    let mut t = over(&[2]);
    let r = ints(&[3, 2]);
    let g = t.root(r.clone());
    // The same radicand written a storey higher is the same generator.
    let mut padded = r;
    padded.resize(4, BigInt::zero());
    assert_eq!(t.root(padded), g);
    assert_eq!(t.height(), 2);
}

/// A tower of degrees 3, 2 and 4: `∛2`, `√3`, and the positive fourth root of 5.
fn mixed() -> (Tower, [El; 3]) {
    let mut t = Tower::default();
    let one = |n: i64, d: i64| num_rational::Ratio::new(BigInt::from(n), BigInt::from(d));
    let lift = |v: &[i64]| -> Vec<El> { v.iter().map(|&c| ints(&[c])).collect() };
    let a = t.real_root(
        lift(&[-2, 0, 0]),
        0,
        lift(&[-2, 0, 0, 1]),
        (one(1, 1), one(2, 1)),
    );
    let b = t.root(ints(&[3]));
    let c = t.real_root(
        lift(&[-5, 0, 0, 0]),
        1,
        lift(&[-5, 0, 0, 0, 1]),
        (one(1, 1), one(2, 1)),
    );
    (t, [a, b, c])
}

#[test]
fn storeys_of_different_degrees_keep_their_bounds() {
    let (t, [a, b, c]) = mixed();
    assert_eq!((a.len(), b.len(), c.len()), (3, 6, 24));
    // Each generator's own power comes down to its storey's floor.
    let cube = t.mul(&a, &t.mul(&a, &a));
    assert!(same(&cube, &ints(&[2])));
    assert!(same(&t.mul(&b, &b), &ints(&[3])));
    let fourth = t.mul(&t.mul(&c, &c), &t.mul(&c, &c));
    assert!(same(&fourth, &ints(&[5])));
    // A product across storeys lands on the one monomial: index 1 + 3 + 6.
    let abc = t.mul(&a, &t.mul(&b, &c));
    let mut want = vec![BigInt::zero(); 24];
    want[10] = BigInt::from(1);
    assert_eq!(abc, want);
    // A lower element times a higher, in either order.
    let mut ac = vec![BigInt::zero(); 24];
    ac[7] = BigInt::from(1);
    assert_eq!(t.mul(&a, &c), ac);
    assert_eq!(t.mul(&c, &a), ac);
    // ∛2 < ⁴√5 < √3, and (∛2·√3·⁴√5)¹² = 2⁴·3⁶·5³.
    assert_eq!(t.sign(&sub(&a, &c)), Orient::Negative);
    assert_eq!(t.sign(&sub(&b, &c)), Orient::Positive);
    let mut pw = ints(&[1]);
    for _ in 0..12 {
        pw = t.mul(&pw, &abc);
    }
    assert_eq!(t.sign(&sub(&pw, &ints(&[16 * 729 * 125]))), Orient::Zero);
    assert_eq!(
        t.sign(&sub(&pw, &ints(&[16 * 729 * 125 + 1]))),
        Orient::Negative
    );
    // An element is trimmed to a storey's length, never between two.
    let lower = add(&a, &ints(&[0, 0, 0, 0, 0, 0]));
    assert_eq!(lower.len(), 6);
    assert_eq!(t.sign(&sub(&lower, &a)), Orient::Zero);
    assert_eq!(t.mul(&lower, &lower), t.mul(&a, &a));
}

#[test]
fn elements_are_the_same_up_to_a_zero_tail() {
    assert!(same(&ints(&[1, 2]), &ints(&[1, 2, 0, 0, 0, 0])));
    assert!(same(&ints(&[1, 2, 0, 0, 0, 0]), &ints(&[1, 2])));
    assert!(!same(&ints(&[1, 2]), &ints(&[1, 2, 0, 0, 0, 1])));
    assert!(!same(&ints(&[1, 2]), &ints(&[1, 3, 0, 0])));
    assert!(same(&ints(&[0]), &ints(&[0, 0, 0])));
}

#[test]
fn one_monic_and_index_is_one_generator() {
    let (mut t, [a, _, c]) = mixed();
    let one = |n: i64, d: i64| num_rational::Ratio::new(BigInt::from(n), BigInt::from(d));
    let lift = |v: &[i64]| -> Vec<El> { v.iter().map(|&c| ints(&[c])).collect() };
    // The same root stated in another interval, under storeys added since.
    let again = t.real_root(
        lift(&[-2, 0, 0]),
        0,
        lift(&[-2, 0, 0, 1]),
        (one(5, 4), one(3, 2)),
    );
    assert_eq!((t.height(), &again), (3, &a));
    // The other root of the same monic is another generator.
    let other = t.real_root(
        lift(&[-5, 0, 0, 0]),
        0,
        lift(&[-5, 0, 0, 0, 1]),
        (one(-2, 1), one(-1, 1)),
    );
    assert_eq!(t.height(), 4);
    assert_eq!(t.sign(&add(&other, &c)), Orient::Zero);
    assert_eq!(t.sign(&other), Orient::Negative);
}
