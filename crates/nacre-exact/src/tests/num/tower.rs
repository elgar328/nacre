//! Gates for the square-root tower's sign: the ladder arm by arm on elements whose value is
//! known by construction, and agreement with an interval realization wherever that decides.

use super::*;
use crate::HpBounded;

/// A tower built a generator at a time: the radicands, each an element over the generators below it, and whether each is
/// zero — asked once, when the generator is added.
#[derive(Default)]
struct Tower {
    rad: Vec<El>,
    zero: Vec<bool>,
}

impl Tower {
    /// Adds the generator `√r`, `r` an element over the generators already there and not
    /// negative, and returns its index.
    fn push_nonnegative(&mut self, r: El) -> usize {
        debug_assert!(trim(&r).len() <= 1 << self.rad.len());
        let s = self.sign(&r);
        debug_assert!(s != Orient::Negative, "radicand must be ≥ 0");
        self.rad.push(r);
        self.zero.push(s == Orient::Zero);
        self.rad.len() - 1
    }

    fn mul(&self, x: &[BigInt], y: &[BigInt]) -> El {
        mul_in(&self.rad, &self.zero, x, y)
    }

    /// The sign of `x`, exactly.
    fn sign(&self, x: &[BigInt]) -> Orient {
        sign_in(&self.rad, &self.zero, x)
    }
}

fn ints(v: &[i64]) -> El {
    v.iter().map(|&c| BigInt::from(c)).collect()
}

/// A tower over the integer radicands `r`, each independent of the ones before.
fn over(r: &[i64]) -> Tower {
    let mut t = Tower::default();
    for &c in r {
        t.push_nonnegative(ints(&[c]));
    }
    t
}

/// The generator `k` as an element.
fn generator(k: usize) -> El {
    let mut g = vec![BigInt::zero(); 2 << k];
    g[1 << k] = BigInt::from(1);
    g
}

fn add(x: &[BigInt], y: &[BigInt]) -> El {
    sub(x, &y.iter().map(|c| -c).collect::<El>())
}

/// The element as an interval at `prec` bits — the oracle, which shares nothing with the
/// recursion but the definition of an element.
fn realize(t: &Tower, x: &[BigInt], prec: usize) -> HpBounded {
    let x = trim(x);
    if x.len() == 1 {
        return HpBounded::of_bigint(&x[0], prec);
    }
    let k = x.len().trailing_zeros() as usize - 1;
    let (p, q) = x.split_at(x.len() / 2);
    let r = realize(t, &t.rad[k], prec);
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
    let k = t.push_nonnegative(ints(&[0, -2, 1, 0]));
    let mut x = generator(k);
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
    let k = t.push_nonnegative(r.clone());
    let g = generator(k);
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
        let mut t = over(&[r0]);
        t.push_nonnegative(ints(&[p, q]));
        t.push_nonnegative(ints(&[r2]));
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
        let t = over(&[r0, r1]);
        let (x, y) = (ints(&x), ints(&y));
        proptest::prop_assert_ne!(t.sign(&t.mul(&x, &x)), Orient::Negative);
        // (x + y)(x − y) − (x·x − y·y)
        let lhs = t.mul(&add(&x, &y), &sub(&x, &y));
        let rhs = sub(&t.mul(&x, &x), &t.mul(&y, &y));
        proptest::prop_assert_eq!(t.sign(&sub(&lhs, &rhs)), Orient::Zero);
    }
}
