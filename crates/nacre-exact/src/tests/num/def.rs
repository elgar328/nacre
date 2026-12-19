//! Gates for [`NumDef`]: what its constructors fold and refuse, and its sign against values known
//! by construction, against [`QuadVal`], and against an interval realization where that decides.

use super::compile::Compiler;
use super::*;
use crate::HpBounded;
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

fn quot(a: &NumDef, b: &NumDef) -> NumDef {
    a.div(b).expect("a divisor off zero")
}

fn is_leaf(x: &NumDef, n: i128, d: i128) -> bool {
    x.as_rat() == Some(&BigRat::from_rat(Rat::new(n, d).expect("a test rational")))
}

/// The expression as an interval at `prec` bits, straight from the definition — the oracle.
fn realize(e: &NumDef, prec: usize) -> Option<HpBounded> {
    Some(match &*e.0 {
        Node::Rat(r) => HpBounded::of_bigint(r.numer(), prec)
            .div_exact(&HpBounded::of_bigint(r.denom(), prec), prec)?,
        Node::Add(a, b) => realize(a, prec)?.add(&realize(b, prec)?, prec),
        Node::Sub(a, b) => realize(a, prec)?.sub(&realize(b, prec)?, prec),
        Node::Mul(a, b) => realize(a, prec)?.mul(&realize(b, prec)?, prec),
        Node::Div(a, b) => realize(a, prec)?.div(&realize(b, prec)?, prec)?,
        Node::Sqrt(a) => {
            let x = realize(a, prec)?;
            x.mul(&x.inv_sqrt(prec)?, prec)
        }
    })
}

fn interval_sign(e: &NumDef) -> Option<Orient> {
    [256, 2048]
        .into_iter()
        .find_map(|prec| realize(e, prec)?.sign())
        .map(Orient::from_positive)
}

fn generators(e: &NumDef) -> usize {
    let mut c = Compiler::default();
    c.frac(e);
    c.tower.height()
}

#[test]
fn rational_operands_fold_to_a_leaf() {
    assert!(is_leaf(&frac(1, 2).add(&frac(1, 3)), 5, 6));
    assert!(is_leaf(&frac(1, 2).sub(&frac(1, 3)), 1, 6));
    assert!(is_leaf(&frac(2, 3).mul(&frac(3, 4)), 1, 2));
    assert!(is_leaf(&quot(&frac(2, 3), &frac(4, 3)), 1, 2));
    assert!(is_leaf(&int(5).neg(), -5, 1));
    assert!(is_leaf(&root(&frac(9, 4)), 3, 2));
    assert!(root(&int(2)).as_rat().is_none());
    assert!(root(&frac(9, 2)).as_rat().is_none());
}

#[test]
fn a_square_wider_than_a_rat_has_its_root() {
    let big = BigRat(num_rational::Ratio::from_integer(BigInt::from(1) << 130));
    let sq = NumDef::rat(BigRat(&big.0 * &big.0));
    assert_eq!(root(&sq).as_rat(), Some(&big));
}

#[test]
fn the_root_of_a_zero_that_is_no_leaf_is_the_leaf_zero() {
    let s2 = root(&int(2));
    let zero = BigRat::zero();
    // √2·√2 − 2
    let a = s2.mul(&s2).sub(&int(2));
    assert!(a.as_rat().is_none());
    assert_eq!(root(&a).as_rat(), Some(&zero));
    // (1 + √2) − √(3 + 2√2)
    let b = int(1).add(&s2).sub(&root(&int(3).add(&int(2).mul(&s2))));
    assert_eq!(root(&b).as_rat(), Some(&zero));
}

#[test]
fn a_negative_radicand_and_a_zero_divisor_are_refused() {
    let s2 = root(&int(2));
    assert!(int(-1).sqrt().is_none());
    assert!(int(1).sub(&s2).sqrt().is_none(), "1 − √2 is negative");
    assert!(int(1).div(&int(0)).is_none());
    assert!(
        int(1).div(&s2.mul(&s2).sub(&int(2))).is_none(),
        "√2·√2 − 2 is zero"
    );
    assert!(s2.div(&int(1).sub(&s2)).is_some());
}

#[test]
fn identities_are_zero_and_neighbours_are_not() {
    let s2 = root(&int(2));
    // √(3 + 2√2) − (1 + √2)
    let denest = root(&int(3).add(&int(2).mul(&s2))).sub(&int(1).add(&s2));
    assert_eq!(denest.sign(), Orient::Zero);
    // 1/(1 + √2) − (√2 − 1)
    let inv = quot(&int(1), &int(1).add(&s2)).sub(&s2.sub(&int(1)));
    assert_eq!(inv.sign(), Orient::Zero);
    // √8 − 2√2, and the order it gives.
    assert_eq!(root(&int(8)).cmp_value(&int(2).mul(&s2)), Ordering::Equal);
    assert_eq!(root(&int(8)).cmp_value(&frac(283, 100)), Ordering::Less);
    assert_eq!(root(&int(8)).cmp_value(&frac(282, 100)), Ordering::Greater);
    // √2 + √3 against √(5 + 2√6): equal; against √10: less.
    let sum = s2.add(&root(&int(3)));
    assert_eq!(
        sum.cmp_value(&root(&int(5).add(&int(2).mul(&root(&int(6)))))),
        Ordering::Equal
    );
    assert_eq!(sum.cmp_value(&root(&int(10))), Ordering::Less);
}

#[test]
fn a_negative_divisor_keeps_the_quotients_sign() {
    let s2 = root(&int(2));
    let neg = int(1).sub(&s2); // 1 − √2 < 0
    assert_eq!(quot(&s2, &neg).sign(), Orient::Negative);
    assert_eq!(quot(&neg, &neg).sign(), Orient::Positive);
    assert_eq!(quot(&s2.neg(), &neg).sign(), Orient::Positive);
    // A root over a quotient whose denominator went through a flip: √(√2 / (√2 − 1)) > 1.
    let r = root(&quot(&s2.neg(), &neg));
    assert_eq!(r.cmp_value(&int(1)), Ordering::Greater);
    assert_eq!(
        r.mul(&r).cmp_value(&quot(&s2, &s2.sub(&int(1)))),
        Ordering::Equal
    );
}

#[test]
fn one_radical_written_twice_is_one_generator() {
    let (a, b) = (
        root(&int(2)),
        root(&int(1).add(&int(1)).add(&root(&int(3)))),
    );
    assert_eq!(generators(&a.add(&root(&int(2)))), 1);
    // √(2 + √3) twice, built apart: two generators in all, not three.
    let again = root(&int(2).add(&root(&int(3))));
    assert_eq!(generators(&b.mul(&again)), 2);
    assert_eq!(b.cmp_value(&again), Ordering::Equal);
}

#[test]
fn a_shared_expression_is_compiled_once() {
    // x ← x + x thirty times over: 2³⁰·√2 as a chain of thirty nodes.
    let mut x = root(&int(2));
    for _ in 0..30 {
        x = x.add(&x);
    }
    assert_eq!(x.sign(), Orient::Positive);
    assert_eq!(
        x.cmp_value(&int(1 << 30).mul(&root(&int(2)))),
        Ordering::Equal
    );
}

fn statement_hash(x: &NumDef) -> u64 {
    use std::hash::Hasher;
    let mut h = std::collections::hash_map::DefaultHasher::new();
    x.hash_statement(&mut h);
    h.finish()
}

/// The same statement is the same spelling, built twice; one value spelled two ways is two
/// statements, and the order of the operands is part of the spelling.
#[test]
fn a_statement_is_its_spelling() {
    let make = || root(&int(2)).add(&int(3).mul(&root(&int(5))));
    let (a, b) = (make(), make());
    assert!(a.same_statement(&b) && a.same_statement(&a));
    assert_eq!(statement_hash(&a), statement_hash(&b));
    // √8 and 2√2: one value, two statements.
    let (r8, two_r2) = (root(&int(8)), int(2).mul(&root(&int(2))));
    assert_eq!(r8.cmp_value(&two_r2), Ordering::Equal);
    assert!(!r8.same_statement(&two_r2));
    // Each way two statements can differ: a leaf, an operand's place, the operation.
    let (s2, s3) = (root(&int(2)), root(&int(3)));
    let pairs = [
        (s2.add(&int(1)), s2.add(&int(2))),
        (s2.add(&s3), s3.add(&s2)),
        (s2.add(&s3), s2.sub(&s3)),
        (s2.add(&s3), s2.mul(&s3)),
        (quot(&s2, &s3), s2.mul(&s3)),
        (root(&s2.add(&int(1))), s2.add(&int(1))),
        (s2.add(&s3), s2.add(&root(&int(5)))),
        (s2.clone(), int(2)),
    ];
    for (x, y) in &pairs {
        assert!(!x.same_statement(y), "{x:?} / {y:?}");
        assert_ne!(statement_hash(x), statement_hash(y), "{x:?} / {y:?}");
    }
    // Leaves are compared as rationals, which are in lowest terms.
    assert!(frac(2, 4).same_statement(&frac(1, 2)));
    assert_eq!(statement_hash(&frac(2, 4)), statement_hash(&frac(1, 2)));
}

/// A statement that reuses its parts is compared and hashed by its size, not its unfolding.
#[test]
fn a_shared_statement_is_compared_once() {
    let chain = || {
        let mut x = root(&int(2));
        for _ in 0..200 {
            x = x.add(&x);
        }
        x
    };
    let (a, b) = (chain(), chain());
    assert!(a.same_statement(&b));
    assert_eq!(statement_hash(&a), statement_hash(&b));
}

fn small() -> impl proptest::strategy::Strategy<Value = Rat> {
    use proptest::prelude::*;
    (-60i128..60, 1i128..30).prop_map(|(n, d)| Rat::new(n, d).expect("a test rational"))
}

fn positive() -> impl proptest::strategy::Strategy<Value = Rat> {
    use proptest::prelude::*;
    (1i128..60, 1i128..30).prop_map(|(n, d)| Rat::new(n, d).expect("a test rational"))
}

fn wide() -> impl proptest::strategy::Strategy<Value = Rat> {
    use proptest::prelude::*;
    (any::<i64>(), 1i64..i64::MAX)
        .prop_map(|(n, d)| Rat::new(i128::from(n) << 40, i128::from(d)).expect("a test rational"))
}

proptest::proptest! {
    #![proptest_config(proptest::test_runner::Config::with_failure_persistence(
        proptest::test_runner::FileFailurePersistence::WithSource("proptest-regressions")
    ))]

    /// The value a `QuadVal` spells has the sign the `QuadVal` reports, and two of them order as
    /// `QuadVal::cmp_value` says wherever that does not overflow.
    #[test]
    fn a_quadval_keeps_its_sign_and_order(
        a in wide(), b in wide(), c in positive(), d in small(), e in small(), f in positive(),
    ) {
        let q = QuadVal::new(a, b, c).expect("c ≥ 0");
        proptest::prop_assert_eq!(NumDef::from(&q).sign(), q.sign());
        let (p, r) = (QuadVal::new(d, e, c).expect("c ≥ 0"), QuadVal::new(e, d, f).expect("f ≥ 0"));
        if let Some(want) = p.cmp_value(&r) {
            proptest::prop_assert_eq!(NumDef::from(&p).cmp_value(&NumDef::from(&r)), want);
        }
    }

    /// The shapes depth-one geometry makes — a fillet centre `a + b√d`, a point of a rational line
    /// on that circle `m ± √(p + q√d)`, the determinant two of them form — agree with the interval
    /// wherever it decides.
    #[test]
    fn nested_shapes_agree_with_the_interval(
        v in proptest::collection::vec(small(), 6), w in proptest::collection::vec(positive(), 6),
    ) {
        let n = |r: Rat| NumDef::from(r);
        let (d1, d2) = (root(&n(w[0])), root(&n(w[1])));
        let c1 = n(v[0]).add(&n(v[1]).mul(&d1));
        let c2 = n(v[2]).add(&n(v[3]).mul(&d2));
        let t1 = n(v[4]).add(&root(&n(w[2]).add(&n(w[3]).mul(&d1))));
        let t2 = n(v[5]).sub(&root(&n(w[4]).add(&n(w[5]).mul(&d2))));
        let det = t1.sub(&c2).mul(&c1.sub(&n(v[5]))).sub(&t2.sub(&c1).mul(&c2.sub(&n(v[4]))));
        for e in [c1.clone(), t1.sub(&n(v[0])), det] {
            if let Some(want) = interval_sign(&e) {
                proptest::prop_assert_eq!(e.sign(), want);
            }
        }
        // Zero by construction, each through a different arm.
        let nest = n(w[2]).add(&n(w[3]).mul(&d1));
        let r = root(&nest);
        proptest::prop_assert_eq!(r.mul(&r).sub(&nest).sign(), Orient::Zero);
        proptest::prop_assert_eq!(root(&nest.mul(&nest)).sub(&nest).sign(), Orient::Zero);
        let den = t2.add(&c1);
        if den.sign() != Orient::Zero && c2.sign() != Orient::Zero {
            let lhs = quot(&t1, &c2);
            let rhs = quot(&t1.mul(&den), &c2.mul(&den));
            proptest::prop_assert_eq!(lhs.cmp_value(&rhs), Ordering::Equal);
        }
        let k = n(v[0]);
        proptest::prop_assert_eq!(
            t1.mul(&k.mul(&c2)).sub(&k.mul(&t1).mul(&c2)).sign(),
            Orient::Zero
        );
    }
}
