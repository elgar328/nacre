//! Gates for [`NumDef`]: what its constructors fold and refuse, and its sign against values known
//! by construction, against [`QuadVal`], and against an interval realization where that decides.

use super::compile::{Compiler, exact_sign};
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

/// What `make` states, on a thread of its own: the same statement and another node.
fn apart(make: impl FnOnce() -> NumDef + Send) -> NumDef {
    std::thread::scope(|s| s.spawn(make).join().expect("a statement"))
}

/// The node itself, where the thread may have another of its statement.
fn alone(n: Node) -> NumDef {
    NumDef(Arc::new(Held::of(n)))
}

/// The expression as an interval at `prec` bits, straight from the definition — the oracle.
fn realize(e: &NumDef, prec: usize) -> Option<HpBounded> {
    Some(match &e.0.node {
        Node::Rat(r) => HpBounded::of_bigint(r.numer(), prec)
            .div_exact(&HpBounded::of_bigint(r.denom(), prec), prec)?,
        Node::Cos(angle) => angle.cos_sin_hp(prec).0,
        Node::Add(a, b) => realize(a, prec)?.add(&realize(b, prec)?, prec),
        Node::Sub(a, b) => realize(a, prec)?.sub(&realize(b, prec)?, prec),
        Node::Mul(a, b) => realize(a, prec)?.mul(&realize(b, prec)?, prec),
        Node::Div(a, b) => realize(a, prec)?.div(&realize(b, prec)?, prec)?,
        Node::Sqrt(a) => {
            let x = realize(a, prec)?;
            x.mul(&x.inv_sqrt(prec)?, prec)
        }
        // A root that the polynomial changes sign across, found by that change alone: the
        // coefficients are intervals, the polynomial is Horner on them, and a half is chosen
        // only where the interval at the midpoint decides — the halving stops where it does
        // not, which near the root it never does at the precision it is evaluated in.
        Node::Root { coeffs, at, .. } => {
            let cs = coeffs
                .iter()
                .map(|c| realize(c, prec))
                .collect::<Option<Vec<_>>>()?;
            let hp = |q: &num_rational::Ratio<BigInt>| {
                HpBounded::of_bigint(q.numer(), prec)
                    .div_exact(&HpBounded::of_bigint(q.denom(), prec), prec)
            };
            let side = |q: &num_rational::Ratio<BigInt>| {
                let x = hp(q)?;
                let mut acc = cs.last()?.clone();
                for c in cs.iter().rev().skip(1) {
                    acc = acc.mul(&x, prec).add(c, prec);
                }
                acc.sign()
            };
            let (mut lo, mut hi) = (at.0.0.clone(), at.1.0.clone());
            let below = side(&lo)?;
            if side(&hi)? == below {
                return None;
            }
            for _ in 0..prec {
                let mid = (&lo + &hi) / BigInt::from(2);
                match side(&mid) {
                    Some(s) if s == below => lo = mid,
                    Some(_) => hi = mid,
                    None => break,
                }
            }
            let (v, w) = (hp(&lo)?, hp(&(&hi - &lo))?);
            let error = v.error.plus(crate::Mag::above(&w.value)).plus(w.error);
            HpBounded::new(v.value, error)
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
    let mut c = Compiler::<BigInt>::default();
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

/// No operation in `e` has a rational leaf that makes it the other operand or zero.
fn idle_free(e: &NumDef) -> bool {
    fn walk(e: &NumDef, seen: &mut std::collections::HashSet<*const Held>) -> bool {
        if !seen.insert(std::sync::Arc::as_ptr(&e.0)) {
            return true;
        }
        let (zero, one) = (|x: &NumDef| is_leaf(x, 0, 1), |x: &NumDef| is_leaf(x, 1, 1));
        let (idle, operands): (bool, Vec<&NumDef>) = match &e.0.node {
            Node::Rat(_) | Node::Cos(_) => (false, vec![]),
            Node::Add(a, b) => (zero(a) || zero(b), vec![a, b]),
            Node::Sub(a, b) => (zero(b), vec![a, b]),
            Node::Mul(a, b) => (zero(a) || zero(b) || one(a) || one(b), vec![a, b]),
            Node::Div(a, b) => (zero(a) || one(b), vec![a, b]),
            Node::Sqrt(a) => (false, vec![a]),
            Node::Root { coeffs, .. } => (false, coeffs.iter().collect()),
        };
        !idle && operands.into_iter().all(|x| walk(x, seen))
    }
    walk(e, &mut std::collections::HashSet::new())
}

/// **An operation that changes nothing is not in the statement.** With a zero or a one beside it
/// a number is that number, as written, or the leaf zero; what a leaf only turns — `0 − x`, `1/x`
/// — is stated. A zero divisor is refused before any of it.
#[test]
fn an_operation_that_changes_nothing_is_not_stated() {
    let (zero, one) = (int(0), int(1));
    let (s2, s3) = (root(&int(2)), root(&int(3)));
    for x in [s2.clone(), nth(&[-2, 0, 0, 1], 0), s2.add(&s3)] {
        for same in [
            x.add(&zero),
            zero.add(&x),
            x.sub(&zero),
            x.mul(&one),
            one.mul(&x),
            quot(&x, &one),
        ] {
            assert!(same.same_statement(&x), "{same:?}");
            assert_eq!(statement_hash(&same), statement_hash(&x));
        }
        for none in [x.mul(&zero), zero.mul(&x), quot(&zero, &x)] {
            assert!(is_leaf(&none, 0, 1), "{none:?}");
        }
        let (minus, over) = (zero.sub(&x), quot(&one, &x));
        assert!(!minus.same_statement(&x) && minus.as_rat().is_none());
        assert!(!over.same_statement(&x) && over.as_rat().is_none());
        assert_eq!(minus.add(&x).sign(), Orient::Zero);
        assert_eq!(over.mul(&x).cmp_value(&one), Ordering::Equal);
        assert!(x.div(&zero).is_none());
    }
    assert!(zero.div(&zero).is_none());
    assert!(zero.div(&s2.mul(&s2).sub(&int(2))).is_none());
}

/// A polynomial's coefficient written with an idle radical is the rational it is, so its rational
/// roots are leaves: `x³ − 1` and `(x − 1)(x − 2)(x − 3)`.
#[test]
fn a_coefficient_with_an_idle_radical_keeps_the_rational_roots() {
    let idle = |k: i128| int(k).add(&int(0).mul(&root(&int(2))));
    let one = NumDef::root_of(&[int(-1), idle(0), idle(0), idle(1)], 0).expect("one real root");
    assert!(is_leaf(&one, 1, 1));
    let roots = NumDef::real_roots(&[idle(-6), int(11), int(-6), int(1)]);
    assert_eq!(roots.len(), 3);
    for (r, k) in roots.iter().zip(1..) {
        assert!(is_leaf(r, k, 1), "{r:?}");
    }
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

/// What `e`'s denominator is made of — the integer, and each factor with its exponent — once its
/// value has been held to an interval realization and the denominator found positive.
fn stands_on(e: &NumDef) -> (u64, Vec<(Vec<i64>, u64)>) {
    // The value beside a rational on each side of it, compiled and realized.
    let near = crate::bigfloat_to_f64(&realize(e, 256).expect("a value").value);
    let steps = near.expect("a value a double holds") * (1i64 << 40) as f64;
    let (near, gap) = (frac(steps.round() as i128, 1 << 40), frac(1, 1 << 40));
    for by in [&near, &near.add(&gap), &near.sub(&gap)] {
        let at = e.sub(by);
        if let Some(want) = interval_sign(&at) {
            assert_eq!(exact_sign::<BigInt>(&at), Some(want), "{e:?}");
        }
    }
    let mut c = Compiler::<BigInt>::default();
    let d = c.frac(e).1;
    let small = |x: &BigInt| i64::try_from(x).expect("a small coefficient");
    let factor = |k: usize| {
        let mut x: Vec<i64> = c.factors[k].iter().map(small).collect();
        while x.last() == Some(&0) {
            x.pop();
        }
        assert_eq!(c.tower.sign(&c.factors[k]), Orient::Positive, "{e:?}");
        x
    };
    assert!(d.of.is_sorted_by(|a, b| a.0 < b.0), "{d:?}");
    let of = d.of.iter().map(|&(k, e)| (factor(k), e)).collect();
    (d.whole.try_into().expect("a small integer"), of)
}

/// **A denominator is multiplied by nothing it has already**: a sum stands on the least common
/// multiple of two lists, a product adds exponents, a quotient drops what both parts have, and a
/// radical takes out of the radicand what is squared.
#[test]
fn a_denominator_is_a_list_of_factors() {
    let s2 = root(&int(2));
    let one = int(1);
    let over = |n: i128, x: &NumDef| quot(&one, &int(n).mul(x));
    let (u, v, w) = (
        one.add(&s2),
        one.add(&int(2).mul(&s2)),
        one.add(&int(3).mul(&s2)),
    );
    let down = int(2).sub(&s2);
    let (iu, iv, iw) = (over(1, &u), over(1, &v), over(1, &w));
    let square = iu.mul(&iu);
    let lists = |of: &[(&[i64], u64)]| -> Vec<(Vec<i64>, u64)> {
        of.iter().map(|(x, e)| (x.to_vec(), *e)).collect()
    };
    // The elements over 1 and √2.
    let [cu, cv, cw, cdown]: [&[i64]; 4] = [&[1, 1], &[1, 2], &[1, 3], &[2, -1]];
    let cases = [
        // One element at two integers, √2 itself and one whose last coefficient is negative.
        (over(6, &u).add(&over(4, &u)), 12, lists(&[(cu, 1)])),
        (
            over(6, &down).sub(&over(4, &down)),
            12,
            lists(&[(cdown, 1)]),
        ),
        (over(6, &s2).add(&over(4, &s2)), 12, lists(&[(&[0, 1], 1)])),
        (over(3, &u).sub(&iu), 3, lists(&[(cu, 1)])),
        // Two elements that are not proportional share the integer.
        (
            over(6, &u).add(&over(4, &v)),
            12,
            lists(&[(cu, 1), (cv, 1)]),
        ),
        // Powers and products of one element.
        (square.add(&iu), 1, lists(&[(cu, 2)])),
        (iu.sub(&square.mul(&iu)), 1, lists(&[(cu, 3)])),
        (
            iu.mul(&iv).add(&iv.mul(&iw)),
            1,
            lists(&[(cu, 1), (cv, 1), (cw, 1)]),
        ),
        // A quotient: v goes from both, w comes up, and the divisor's numerator goes down.
        (quot(&iu.mul(&iv), &iv.mul(&iw)), 1, lists(&[(cu, 1)])),
        (quot(&iu, &quot(&v, &u)), 1, lists(&[(cv, 1)])),
        (
            quot(&iv, &one.sub(&s2)),
            1,
            lists(&[(cv, 1), (&[-1, 1], 1)]),
        ),
        // A radical takes a pair out whole, and of an odd power leaves one inside.
        (root(&int(3).mul(&square)), 1, lists(&[(cu, 1)])),
        (root(&int(3).mul(&square).mul(&iu)), 1, lists(&[(cu, 2)])),
        (root(&over(6, &u)), 6, lists(&[(cu, 1)])),
        // √2/6 + √3/4.
        (
            quot(&s2, &int(6)).add(&quot(&root(&int(3)), &int(4))),
            12,
            vec![],
        ),
    ];
    for (e, whole, of) in cases {
        assert_eq!(stands_on(&e), (whole, of), "{e:?}");
    }
}

/// **The square of a radical in a denominator is its radicand**, however the product that made it
/// was grouped and however deep.
#[test]
fn a_radical_squared_in_a_denominator_is_its_radicand() {
    let one = int(1);
    // (a/ℓ)² + 1/ℓ² for ℓ = √(a² + 5), a = 1 + √2: ℓ² = 8 + 2√2.
    let a = one.add(&root(&int(2)));
    let square = a.mul(&a).add(&int(5));
    let unit = quot(&a, &root(&square));
    let e = unit.mul(&unit).add(&quot(&one, &square));
    assert_eq!(stands_on(&e), (2, vec![(vec![4, 1], 1)]));
    // An odd power leaves the radical once.
    let e = quot(&unit.mul(&unit), &root(&square));
    assert_eq!(
        stands_on(&e),
        (2, vec![(vec![0, 0, 1], 1), (vec![4, 1], 1)])
    );
    // √√2 twice is √2, which is then there twice.
    let s = quot(&one, &root(&int(2)));
    let q = quot(&one, &root(&root(&int(2))));
    for e in [s.mul(&q).mul(&q), s.mul(&q.mul(&q))] {
        assert_eq!(stands_on(&e), (2, vec![]), "{e:?}");
    }
    // Two radicals over √2: folded, they leave it there three times and four.
    let r = quot(&one, &root(&int(3).mul(&root(&int(2)))));
    let (qr, all) = (q.mul(&r), s.mul(&q).mul(&r));
    assert_eq!(stands_on(&all.mul(&qr)), (6, vec![(vec![0, 1], 1)]));
    assert_eq!(stands_on(&all.mul(&all)), (12, vec![]));
    // The same over 1 + √2, which is no integer: √u is there four times, and u twice.
    let u = one.add(&root(&int(2)));
    let v = root(&root(&u));
    let all = quot(&one, &root(&u)).mul(&quot(&one, &v));
    let all = all.mul(&quot(&one, &root(&int(3).mul(&root(&u)))));
    assert_eq!(stands_on(&all.mul(&all)), (3, vec![(vec![1, 1], 2)]));
}

/// The coefficients of a polynomial stand on one least common multiple.
#[test]
fn a_polynomial_stands_on_the_least_common_multiple() {
    let u = int(1).add(&root(&int(2)));
    let iu = quot(&int(1), &u);
    let mut c = Compiler::<BigInt>::default();
    let poly = c.poly(&[iu.clone(), iu.mul(&iu), int(1), int(1)]);
    // (1 + √2)² = 3 + 2√2.
    let want: [&[i64]; 4] = [&[1, 1], &[1], &[3, 2], &[3, 2]];
    assert_eq!(poly.len(), 4);
    for (x, want) in poly.iter().zip(want) {
        let want: Vec<BigInt> = want.iter().map(|&c| c.into()).collect();
        assert!(tower::same(x, &want), "{poly:?}");
    }
}

/// `1/(1 + √2)` squared `n` times.
fn squared(n: u32) -> NumDef {
    let x = quot(&int(1), &int(1).add(&root(&int(2))));
    (0..n).fold(x, |x, _| x.mul(&x))
}

#[test]
fn an_exponent_is_as_wide_as_the_powers_that_are_written() {
    let mut c = Compiler::<BigInt>::default();
    assert_eq!(c.frac(&squared(40)).1.of, [(0, 1 << 40)]);
}

#[test]
#[should_panic(expected = "an exponent that fits")]
fn an_exponent_past_its_width_is_named() {
    Compiler::<BigInt>::default().frac(&squared(64));
}

/// Two questions whose digests agree are still two questions.
#[test]
fn a_digest_does_not_make_two_statements_one() {
    let (up, down) = (root(&int(2)), int(0).sub(&root(&int(2))));
    let as_if = |x: &NumDef, digest| {
        let Node::Sub(a, b) = &x.0.node else {
            panic!("a difference");
        };
        NumDef(Arc::new(Held {
            digest,
            ..Held::of(Node::Sub(a.clone(), b.clone()))
        }))
    };
    let forged = as_if(&down, up.0.digest);
    assert_eq!(statement_hash(&up), statement_hash(&forged));
    assert!(Statement(up.clone()) != Statement(forged.clone()));
    assert_eq!(up.sign(), Orient::Positive);
    assert_eq!(forged.sign(), Orient::Negative);
}

/// The interval beside a root is a function of its statement: whether the coefficients share their
/// parts, and what intervals their own roots carry, leaves it where it was. So a remembered root
/// reads the same whoever asked first.
#[test]
fn a_roots_interval_follows_from_its_statement() {
    let inner = || nth(&[-3, 0, 0, 1], 0).add(&root(&int(2)));
    let coeffs = |a: &NumDef, b: &NumDef| [a.neg(), int(-1), b.clone(), int(0), int(1)];
    let one = inner();
    let (shared, apart) = (coeffs(&one, &one), coeffs(&apart(inner), &apart(inner)));
    let cbrt = nth(&[-3, 0, 0, 1], 0);
    let Node::Root {
        coeffs: c, index, ..
    } = &cbrt.0.node
    else {
        panic!("a root");
    };
    let narrow = [(1442, 1000), (1443, 1000)]
        .map(|(n, d)| BigRat::from_rat(Rat::new(n, d).expect("a rational")));
    let hand = alone(Node::Root {
        coeffs: c.clone(),
        index: *index,
        at: narrow.into(),
    })
    .add(&root(&int(2)));
    let intervals = |co: &[NumDef]| -> Vec<String> {
        let roots = NumDef::real_roots_uncached(co);
        let read = roots.iter().map(|r| match &r.0.node {
            Node::Root { at, .. } => format!("{at:?}"),
            _ => panic!("a root"),
        });
        read.collect()
    };
    let want = intervals(&shared);
    assert!(!want.is_empty());
    assert_eq!(intervals(&apart), want);
    assert_eq!(intervals(&coeffs(&hand, &hand)), want);
    // Rational coefficients, whose roots are narrowed further to show the rational ones: the same
    // on a thread that has asked nothing and on one that has asked of other roots.
    let quartic = move || intervals(&[-1, -3, 0, 1, 2].map(int));
    let want = quartic();
    assert!(!want.is_empty());
    assert_eq!(intervals(&[-3, 0, 0, 1].map(int)).len(), 1);
    assert_eq!(quartic(), want);
    let fresh = std::thread::spawn(quartic).join();
    assert_eq!(fresh.expect("the roots are read"), want);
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
    let (a, b) = (make(), apart(make));
    assert!(!Arc::ptr_eq(&a.0, &b.0));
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
        (s2.add(&s3), root(&int(5)).add(&s3)),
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
    let (a, b) = (chain(), apart(chain));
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

/// **A point of a meet line and the same point as stated coordinates are on one side of every plane
/// and on one ruling of every wall** — over the lattice points of three cylinders, one with a slanted
/// axis and one stated against it.
#[test]
fn a_stated_point_is_sided_as_the_point_of_its_meet_line() {
    use crate::quad::{CylinderMeet, plane_plane_cylinder, plane_side, ruling_side_signed};
    use crate::{BigRat, CylinderRat};
    let v = |x: [i128; 3]| x.map(Rat::from_int);
    let mut planes = Vec::new();
    for n in [[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 2, -2], [-3, 1, 4]] {
        for d in [-3, 0, 2] {
            planes.push([n[0], n[1], n[2], d].map(Rat::from_int));
        }
    }
    let mut seen = [0usize; 3];
    for (dir, rf) in [
        ([0, 0, 1], [1, 0, 0]),
        ([1, 2, 2], [2, -1, 0]),
        ([-1, -2, -2], [0, 0, 1]),
    ] {
        let c = CylinderRat::new(v([1, 0, -1]), v(dir), v(rf), BigRat::from(Rat::from_int(5)))
            .expect("a cylinder");
        for p in &planes {
            for q in &planes {
                let Some(CylinderMeet::Pair { line, s }) =
                    plane_plane_cylinder(p, q, &c.origin(), &c.dir(), c.r2())
                else {
                    continue;
                };
                for root in &s {
                    let at = line.stated_at(root);
                    for w in &planes {
                        let side = plane_side(w, &line, root);
                        assert_eq!(super::plane_side(w, &at), side, "{w:?}");
                        let ruling = ruling_side_signed(w, &c, (&line, root)).expect("fits");
                        assert_eq!(super::ruling_side(w, &c, &at).signum(), ruling, "{w:?}");
                        seen[usize::try_from(ruling + 1).unwrap()] += 1;
                    }
                }
            }
        }
    }
    assert!(seen.iter().all(|&n| n > 50), "{seen:?}");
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

proptest::proptest! {
    #![proptest_config(proptest::test_runner::Config::with_failure_persistence(
        proptest::test_runner::FileFailurePersistence::WithSource("proptest-regressions")
    ))]

    /// Sums, products and quotients drawn at random over small integers, `√2`, `√3` and `∛2`: the
    /// value is the one carried beside the expression, operation by operation, and no operation in
    /// the statement is idle.
    #[test]
    fn a_random_expression_keeps_its_value_and_states_no_idle_operation(
        steps in proptest::collection::vec((0u8..4, 0usize..16, 0usize..16), 1..6),
    ) {
        const PREC: usize = 256;
        static DRAWN_FROM: std::sync::LazyLock<Vec<(NumDef, HpBounded)>> =
            std::sync::LazyLock::new(|| {
                (-2..=2)
                    .map(int)
                    .chain([root(&int(2)), root(&int(3)), nth(&[-2, 0, 0, 1], 0)])
                    .map(|x| (x.clone(), realize(&x, PREC).expect("a leaf or a root")))
                    .collect()
            });
        let mut made = DRAWN_FROM.clone();
        for (op, i, j) in steps {
            let ((a, va), (b, vb)) = (&made[i % made.len()], &made[j % made.len()]);
            let next = match op {
                0 => (a.add(b), va.add(vb, PREC)),
                1 => (a.sub(b), va.sub(vb, PREC)),
                2 => (a.mul(b), va.mul(vb, PREC)),
                _ => {
                    let (q, v) = (a.div(b), va.div(vb, PREC));
                    proptest::prop_assert_eq!(q.is_none(), b.sign() == Orient::Zero);
                    let Some(next) = q.zip(v) else { continue };
                    next
                }
            };
            made.push(next);
        }
        for (x, v) in &made[DRAWN_FROM.len()..] {
            proptest::prop_assert!(idle_free(x), "{:?}", x);
            let again = x.hp(PREC).expect("its divisors are off zero");
            proptest::prop_assert_eq!(again.sub(v, PREC).sign(), None, "{:?}", x);
            if let Some(s) = v.sign() {
                proptest::prop_assert_eq!(x.sign(), Orient::from_positive(s), "{:?}", x);
            }
        }
    }
}

fn ints_of(v: &[i128]) -> Vec<NumDef> {
    v.iter().map(|&c| int(c)).collect()
}

/// The `j`-th root of the integer polynomial `v`.
fn nth(v: &[i128], j: usize) -> NumDef {
    NumDef::root_of(&ints_of(v), j).expect("a root")
}

fn equal(a: &NumDef, b: &NumDef) -> bool {
    a.cmp_value(b) == Ordering::Equal
}

fn is_root_node(x: &NumDef) -> bool {
    matches!(&x.0.node, Node::Root { .. })
}

/// `Π (x − rᵢ)`, low degree first.
fn from_roots(roots: &[NumDef]) -> Vec<NumDef> {
    let mut p = vec![int(1)];
    for r in roots {
        let mut next = vec![int(0); p.len() + 1];
        for (i, c) in p.iter().enumerate() {
            next[i + 1] = next[i + 1].add(c);
            next[i] = next[i].sub(&c.mul(r));
        }
        p = next;
    }
    p
}

#[test]
fn a_polynomial_without_that_root_states_no_number() {
    let s2 = root(&int(2));
    // √8 − 2√2: zero with no zero leaf in it.
    let z = root(&int(8)).sub(&int(2).mul(&s2));
    assert!(NumDef::root_of(&[], 0).is_none());
    assert!(NumDef::root_of(&ints_of(&[0]), 0).is_none());
    assert!(NumDef::root_of(&ints_of(&[5]), 0).is_none());
    assert!(NumDef::root_of(&ints_of(&[0, 0]), 0).is_none());
    assert!(NumDef::root_of(&[z.clone(), z.clone()], 0).is_none());
    assert!(NumDef::root_of(&[int(5), z.clone(), z.clone()], 0).is_none());
    // x² + 1 has no real root; x² − 2 has two; a degree-one polynomial has one.
    assert!(NumDef::root_of(&ints_of(&[1, 0, 1]), 0).is_none());
    assert!(NumDef::root_of(&ints_of(&[-2, 0, 1]), 2).is_none());
    assert!(NumDef::root_of(&ints_of(&[-2, 0, 1]), usize::MAX).is_none());
    assert!(NumDef::root_of(&ints_of(&[3, -2]), 1).is_none());
    assert!(NumDef::root_of(&[s2.neg(), s2.clone(), z], 1).is_none());
    // A double root is one root.
    assert!(NumDef::root_of(&ints_of(&[1, -4, 4]), 1).is_none());
}

#[test]
fn a_root_that_shows_itself_rational_is_a_leaf() {
    assert!(is_leaf(&nth(&[-4, 0, 1], 0), -2, 1));
    assert!(is_leaf(&nth(&[-4, 0, 1], 1), 2, 1));
    assert!(is_leaf(&nth(&[-1, 2], 0), 1, 2));
    assert!(is_leaf(&nth(&[3, -2], 0), 3, 2));
    assert!(is_leaf(&nth(&[1, -4, 4], 0), 1, 2));
    // Rational roots no halving lands on: the integer `k` of `k/Aₙ` is tried.
    assert!(is_leaf(&nth(&[-1, 0, 9], 0), -1, 3));
    assert!(is_leaf(&nth(&[-1, 0, 9], 1), 1, 3));
    assert!(is_leaf(&nth(&[-8, 0, 0, 27], 0), 2, 3));
    assert!(is_leaf(&nth(&[1, -6, 9], 0), 1, 3));
    // Irrational roots are not: a radical at degree two, a root's statement past it.
    assert!(nth(&[-2, 0, 1], 1).same_statement(&root(&int(2))));
    assert!(is_root_node(&nth(&[-7, 0, 0, 216], 0)));
    assert!(is_root_node(&nth(&[1, 0, -8, 0, 8], 0)));
    // (x² − 2)²: a repeated root is stated by the factor it is a simple root of.
    assert!(nth(&[4, 0, -4, 0, 1], 0).same_statement(&root(&int(2)).neg()));
}

#[test]
fn zero_is_a_leaf_wherever_it_is_a_root() {
    let s2 = root(&int(2));
    // x² − √2·x: zero beside another root.
    assert!(is_leaf(
        &NumDef::root_of(&[int(0), s2.neg(), int(1)], 0).expect("a root"),
        0,
        1
    ));
    // x³ + √2·x: zero alone, in an interval no halving has to land on it to isolate.
    assert!(is_leaf(
        &NumDef::root_of(&[int(0), s2.clone(), int(0), int(1)], 0).expect("a root"),
        0,
        1
    ));
    // x³ + x with a constant term that is zero in value only.
    let z = root(&int(8)).sub(&int(2).mul(&s2));
    assert!(is_leaf(
        &NumDef::root_of(&[z, int(1), int(0), int(1)], 0).expect("a root"),
        0,
        1
    ));
}

#[test]
fn a_polynomial_of_degree_one_in_value_is_its_quotient() {
    let s2 = root(&int(2));
    let z = root(&int(8)).sub(&int(2).mul(&s2));
    // √2·x − √2.
    let x = NumDef::root_of(&[s2.neg(), s2.clone()], 0).expect("a root");
    assert!(!is_root_node(&x) && equal(&x, &int(1)));
    // 3 − 2x under leading coefficients that are zero in value.
    let x = NumDef::root_of(&[int(3), int(-2), z.clone(), z], 0).expect("a root");
    assert!(is_leaf(&x, 3, 2));
}

#[test]
fn a_rational_root_of_stated_coefficients_stays_a_statement() {
    // √2·x³ − √2: the root is 1, and nothing but the tower says so.
    let s2 = root(&int(2));
    let one = NumDef::root_of(&[s2.neg(), int(0), int(0), s2.clone()], 0).expect("a root");
    assert!(is_root_node(&one) && equal(&one, &int(1)));
    // √2·x² − √2: the roots are ±1, as radicals over the quotient of the coefficients.
    let p = [s2.neg(), int(0), s2];
    let (lo, hi) = (
        NumDef::root_of(&p, 0).expect("a root"),
        NumDef::root_of(&p, 1).expect("a root"),
    );
    assert!(lo.as_rat().is_none() && hi.as_rat().is_none());
    assert!(!is_root_node(&lo) && !is_root_node(&hi));
    assert!(equal(&lo, &int(-1)) && equal(&hi, &int(1)));
}

#[test]
fn a_root_is_the_radical_it_equals() {
    let s2 = root(&int(2));
    assert!(equal(&nth(&[-2, 0, 1], 1), &s2));
    assert!(equal(&nth(&[-2, 0, 1], 0), &s2.neg()));
    // x⁴ − 4 = (x² − 2)(x² + 2), and (x² − 2)².
    assert!(equal(&nth(&[-4, 0, 0, 0, 1], 1), &s2));
    assert!(equal(&nth(&[4, 0, -4, 0, 1], 1), &s2));
    // x² − √2, and a root whose coefficient is a root: x² − ∛2.
    let nested = NumDef::root_of(&[s2.neg(), int(0), int(1)], 1).expect("a root");
    assert!(equal(&nested, &root(&s2)));
    let cbrt = nth(&[-2, 0, 0, 1], 0);
    let sixth = NumDef::root_of(&[cbrt.neg(), int(0), int(1)], 1).expect("a root");
    let cube = sixth.mul(&sixth).mul(&sixth);
    assert!(equal(&cube.mul(&cube), &int(2)));
    assert_eq!(generators(&cube.mul(&cube).sub(&int(2))), 2);
    // The same over a root's statement: x⁴ − 2 beside √√2, and x³ − ∛2.
    let fourth = nth(&[-2, 0, 0, 0, 1], 1);
    assert!(is_root_node(&fourth) && equal(&fourth, &root(&s2)));
    let ninth = NumDef::root_of(&[cbrt.neg(), int(0), int(0), int(1)], 0).expect("a root");
    assert!(is_root_node(&ninth));
    let cube = ninth.mul(&ninth).mul(&ninth);
    assert!(equal(&cube.mul(&cube).mul(&cube), &int(2)));
    assert_eq!(generators(&cube.mul(&cube).mul(&cube).sub(&int(2))), 2);
}

#[test]
fn one_monic_and_index_is_one_generator_whatever_the_leading_coefficient() {
    let (a, b) = (nth(&[1, -3, 0, 1], 2), nth(&[-1, 3, 0, -1], 2));
    assert!(is_root_node(&a) && is_root_node(&b));
    // x³ − 3x + 1 and −x³ + 3x − 1 have the same roots in the same order.
    assert_eq!(generators(&a.sub(&b)), 1);
    assert!(equal(&a, &b));
    // The roots of one polynomial are a generator apiece, and the three sum to zero here.
    let (low, mid) = (nth(&[1, -3, 0, 1], 0), nth(&[1, -3, 0, 1], 1));
    assert_eq!(generators(&a.add(&low)), 2);
    assert_eq!(a.add(&low).add(&mid).sign(), Orient::Zero);
    assert_eq!(a.sub(&low).sign(), Orient::Positive);
    // 4x³ − 1 and x³ − 16: one generator `y`, `y³ = 16`, read as `y/4` and as `y`.
    let (quarter, whole) = (nth(&[-1, 0, 0, 4], 0), nth(&[-16, 0, 0, 1], 0));
    assert!(is_root_node(&quarter) && is_root_node(&whole));
    assert_eq!(generators(&quarter.mul(&whole)), 1);
    assert!(equal(&quarter.mul(&int(4)), &whole));
}

/// **A quadratic's roots are radicals, written one way**: the polynomial times a constant, or
/// under a zero written on top, states the same numbers the same way.
#[test]
fn a_quadratics_root_is_stated_as_its_radical() {
    let s2 = root(&int(2));
    for p in [
        ints_of(&[-2, 0, 1]),
        ints_of(&[2, 0, -1]),
        ints_of(&[-4, 0, 2]),
        ints_of(&[-2, 0, 1, 0]),
    ] {
        let r = NumDef::real_roots(&p);
        assert_eq!(r.len(), 2);
        assert!(r[1].same_statement(&s2) && r[0].same_statement(&s2.neg()));
        assert!(!is_root_node(&r[0]) && !is_root_node(&r[1]));
    }
    // x² − x − 1: one radical under both roots.
    let r = NumDef::real_roots(&ints_of(&[-1, -1, 1]));
    assert_eq!(r.len(), 2);
    assert_eq!(generators(&r[0].add(&r[1])), 1);
    assert!(equal(&r[0].add(&r[1]), &int(1)) && equal(&r[0].mul(&r[1]), &int(-1)));
    assert_eq!(r[0].cmp_value(&r[1]), Ordering::Less);
    // A constant term that is zero in value only, over coefficients that are no rationals:
    // x² − √3·x + (√8 − 2√2) has the leaf zero and one radical.
    let (s3, z) = (root(&int(3)), root(&int(8)).sub(&int(2).mul(&s2)));
    for (lead, want) in [
        (int(1), [int(0), s3.clone()]),
        (int(-1), [s3.neg(), int(0)]),
    ] {
        let r = NumDef::real_roots(&[z.clone(), s3.neg(), lead]);
        assert_eq!(r.len(), 2);
        assert!(is_leaf(&r[0], 0, 1) || is_leaf(&r[1], 0, 1));
        assert!(equal(&r[0], &want[0]) && equal(&r[1], &want[1]));
    }
    // A double root is there once, and a negative discriminant leaves none.
    let r = NumDef::real_roots(&[int(3), s3.mul(&int(-2)), int(1)]);
    assert!(r.len() == 1 && equal(&r[0], &s3));
    assert!(NumDef::real_roots(&[int(4), s3.mul(&int(-2)), int(1)]).is_empty());
}

#[test]
fn every_root_of_a_polynomial_at_once() {
    // T₄ = 8x⁴ − 8x² + 1: four real roots, four dependent generators.
    let t4 = [1, 0, -8, 0, 8];
    let r: Vec<NumDef> = (0..4).map(|j| nth(&t4, j)).collect();
    let sum = r[0].add(&r[1]).add(&r[2]).add(&r[3]);
    let product = r[0].mul(&r[1]).mul(&r[2]).mul(&r[3]);
    assert_eq!(generators(&sum), 4);
    assert_eq!(sum.sign(), Orient::Zero);
    assert!(equal(&product, &frac(1, 8)));
    for pair in r.windows(2) {
        assert_eq!(pair[0].cmp_value(&pair[1]), Ordering::Less);
    }
    assert!(NumDef::root_of(&ints_of(&t4), 4).is_none());
    // T₃ = 4x³ − 3x: −√3/2, 0, √3/2.
    let half_root3 = quot(&root(&int(3)), &int(2));
    assert!(equal(&nth(&[0, -3, 0, 4], 0), &half_root3.neg()));
    assert!(is_leaf(&nth(&[0, -3, 0, 4], 1), 0, 1));
    assert!(equal(&nth(&[0, -3, 0, 4], 2), &half_root3));
}

#[test]
fn the_roots_of_a_product_are_its_factors_in_order() {
    let (s2, s3) = (root(&int(2)), root(&int(3)));
    // (x − 1)(x − √2)(x + √3)(x − √2): −√3 < 1 < √2, the last twice.
    let p = from_roots(&[int(1), s2.clone(), s3.neg(), s2.clone()]);
    let want = [s3.neg(), int(1), s2];
    for (j, w) in want.iter().enumerate() {
        assert!(
            equal(&NumDef::root_of(&p, j).expect("a root"), w),
            "root {j}"
        );
    }
    assert!(NumDef::root_of(&p, 3).is_none());
}

#[test]
fn two_independent_roots_are_compared() {
    let (a, b) = (nth(&[-2, 0, 0, 1], 0), nth(&[-3, 0, 0, 1], 0));
    assert_eq!(a.cmp_value(&b), Ordering::Less);
    let ab = a.mul(&b);
    assert!(equal(&ab.mul(&ab).mul(&ab), &int(6)));
    // ∛2 + ∛3 is a root of x⁹ − 15x⁶ − 87x³ − 125.
    let s = a.add(&b);
    let s3 = s.mul(&s).mul(&s);
    let at_s = s3
        .mul(&s3)
        .mul(&s3)
        .sub(&int(15).mul(&s3).mul(&s3))
        .sub(&int(87).mul(&s3))
        .sub(&int(125));
    assert_eq!(at_s.sign(), Orient::Zero);
    assert_eq!(at_s.add(&frac(1, 1_000_000)).sign(), Orient::Positive);
}

#[test]
fn a_roots_statement_is_its_coefficients_and_its_index() {
    let (a, b) = (nth(&[1, -3, 0, 1], 2), apart(|| nth(&[1, -3, 0, 1], 2)));
    assert!(a.same_statement(&b));
    assert_eq!(statement_hash(&a), statement_hash(&b));
    // The interval is a cache: the same statement under a narrower one.
    let Node::Root { coeffs, index, .. } = &a.0.node else {
        panic!("a root");
    };
    let narrow = (
        BigRat::from_rat(Rat::new(3, 2).expect("a rational")),
        BigRat::from_rat(Rat::new(8, 5).expect("a rational")),
    );
    let c = alone(Node::Root {
        coeffs: coeffs.clone(),
        index: *index,
        at: narrow,
    });
    assert!(a.same_statement(&c) && equal(&a, &c));
    assert_eq!(statement_hash(&a), statement_hash(&c));
    assert_eq!(generators(&a.sub(&c)), 1);
    // The index is the statement.
    let low = nth(&[1, -3, 0, 1], 0);
    assert!(!a.same_statement(&low));
    assert_ne!(statement_hash(&a), statement_hash(&low));
    // So are the coefficients as written: a zero written on top is another statement of the
    // same value, and so is the polynomial times two.
    for other in [nth(&[1, -3, 0, 1, 0], 2), nth(&[2, -6, 0, 2], 2)] {
        assert!(!a.same_statement(&other) && equal(&a, &other));
        assert_ne!(statement_hash(&a), statement_hash(&other));
    }
    // A root is not the radical it equals: x⁴ − 4 beside √2.
    let fourth = nth(&[-4, 0, 0, 0, 1], 1);
    assert!(is_root_node(&fourth));
    assert!(!fourth.same_statement(&root(&int(2))) && equal(&fourth, &root(&int(2))));
}

/// `real_roots` against `root_of` index by index: the same statements, and as many.
fn roots_at_once(p: &[NumDef]) -> Vec<NumDef> {
    let all = NumDef::real_roots(p);
    for (j, r) in all.iter().enumerate() {
        let one = NumDef::root_of(p, j).expect("a root at each index of the list");
        assert!(r.same_statement(&one), "root {j} is stated another way");
    }
    assert!(
        NumDef::root_of(p, all.len()).is_none(),
        "a root was left out"
    );
    all
}

#[test]
fn all_the_roots_are_the_roots_one_by_one() {
    let s2 = root(&int(2));
    let z = root(&int(8)).sub(&int(2).mul(&s2));
    // Constant in value, the zero polynomial included: no root.
    for p in [
        vec![],
        ints_of(&[0]),
        ints_of(&[5]),
        ints_of(&[0, 0]),
        vec![int(5), z.clone(), z.clone()],
    ] {
        assert!(roots_at_once(&p).is_empty());
    }
    // Degree one in value under leading coefficients that are zero in value: the quotient.
    let one = roots_at_once(&[int(1), int(-2), z.clone()]);
    assert!(one.len() == 1 && is_leaf(&one[0], 1, 2));
    let one = roots_at_once(&ints_of(&[1, -2, 0]));
    assert!(one.len() == 1 && is_leaf(&one[0], 1, 2));
    // A repeated root is there once: (x − 1)²(x + 2), (x² − 2)², x²(x − 1).
    let r = roots_at_once(&ints_of(&[2, -3, 0, 1]));
    assert!(r.len() == 2 && is_leaf(&r[0], -2, 1) && is_leaf(&r[1], 1, 1));
    let r = roots_at_once(&ints_of(&[4, 0, -4, 0, 1]));
    assert!(r.len() == 2 && r[0].same_statement(&s2.neg()) && r[1].same_statement(&s2));
    let r = roots_at_once(&ints_of(&[0, 0, -1, 1]));
    assert!(r.len() == 2 && is_leaf(&r[0], 0, 1) && is_leaf(&r[1], 1, 1));
    // Rational roots no halving lands on are leaves, irrational ones statements.
    let r = roots_at_once(&ints_of(&[-1, 0, 9]));
    assert!(r.len() == 2 && is_leaf(&r[0], -1, 3) && is_leaf(&r[1], 1, 3));
    let r = roots_at_once(&ints_of(&[-2, 0, 1]));
    assert!(r.len() == 2 && r[0].same_statement(&s2.neg()) && r[1].same_statement(&s2));
    let r = roots_at_once(&ints_of(&[-2, 0, 0, 1]));
    assert!(r.len() == 1 && is_root_node(&r[0]));
    assert!(roots_at_once(&ints_of(&[1, 0, 1])).is_empty());
    // Coefficients that are statements: zero is a leaf, a rational root stays a statement.
    let r = roots_at_once(&[int(0), s2.neg(), int(1)]);
    assert!(r.len() == 2 && is_leaf(&r[0], 0, 1) && equal(&r[1], &s2));
    let r = roots_at_once(&[int(0), s2.clone(), int(0), int(1)]);
    assert!(r.len() == 1 && is_leaf(&r[0], 0, 1));
    let r = roots_at_once(&[z, int(1), int(0), int(1)]);
    assert!(r.len() == 1 && is_leaf(&r[0], 0, 1));
    let r = roots_at_once(&[s2.neg(), int(0), s2.clone()]);
    assert!(r.len() == 2 && r.iter().all(|x| x.as_rat().is_none()));
    assert!(equal(&r[0], &int(-1)) && equal(&r[1], &int(1)));
    let r = roots_at_once(&[s2.neg(), int(0), int(0), s2.clone()]);
    assert!(r.len() == 1 && is_root_node(&r[0]) && equal(&r[0], &int(1)));
    // A product of factors, one of them twice: ascending, each once.
    let s3 = root(&int(3));
    let r = roots_at_once(&from_roots(&[int(1), s2.clone(), s3.neg(), s2.clone()]));
    assert_eq!(r.len(), 3);
    for (got, want) in r.iter().zip([s3.neg(), int(1), s2]) {
        assert!(equal(got, &want));
    }
    // T₄ = 8x⁴ − 8x² + 1: four roots, strictly ascending.
    let r = roots_at_once(&ints_of(&[1, 0, -8, 0, 8]));
    assert_eq!(r.len(), 4);
    for pair in r.windows(2) {
        assert_eq!(pair[0].cmp_value(&pair[1]), Ordering::Less);
    }
}

#[test]
fn the_models_corpus_has_all_its_roots_at_once() {
    let mut polys = std::collections::BTreeSet::new();
    for line in include_str!("root_corpus.txt").lines() {
        for spec in line.split(" ; ").next().expect("polynomials").split('|') {
            let (co, _) = spec.split_once(':').expect("coefficients and an index");
            polys.insert(co.to_string());
        }
    }
    let mut roots = 0;
    for co in &polys {
        let co: Vec<i128> = co
            .split(',')
            .map(|c| c.parse().expect("an integer"))
            .collect();
        roots += roots_at_once(&ints_of(&co)).len();
    }
    assert!(
        polys.len() > 20 && roots > polys.len(),
        "{} polynomials, {roots} roots",
        polys.len()
    );
}

/// One line of the model's corpus: the roots it states, an expression over them in reverse
/// Polish, and the expression's sign.
fn corpus_sign(line: &str) -> (Orient, Orient) {
    let mut parts = line.split(" ; ");
    let (polys, rpn, sign) = (
        parts.next().expect("polynomials"),
        parts.next().expect("an expression"),
        parts.next().expect("a sign"),
    );
    let roots: Vec<NumDef> = polys
        .split('|')
        .map(|spec| {
            let (co, j) = spec.split_once(':').expect("coefficients and an index");
            let co: Vec<i128> = co
                .split(',')
                .map(|c| c.parse().expect("an integer"))
                .collect();
            nth(&co, j.parse().expect("an index"))
        })
        .collect();
    let mut stack: Vec<NumDef> = Vec::new();
    for tok in rpn.split(' ') {
        let mut two = |f: fn(&NumDef, &NumDef) -> NumDef| {
            let (b, a) = (stack.pop().expect("an operand"), stack.pop().expect("one"));
            stack.push(f(&a, &b));
        };
        match tok {
            "+" => two(NumDef::add),
            "-" => two(NumDef::sub),
            "*" => two(NumDef::mul),
            _ => match tok.strip_prefix('r') {
                Some(i) => stack.push(roots[i.parse::<usize>().expect("a root")].clone()),
                None => stack.push(int(tok.parse().expect("an integer"))),
            },
        }
    }
    let want = match sign.trim() {
        "1" => Orient::Positive,
        "-1" => Orient::Negative,
        _ => Orient::Zero,
    };
    (stack.pop().expect("a value").sign(), want)
}

#[test]
fn the_models_corpus_keeps_its_signs() {
    let corpus = include_str!("root_corpus.txt");
    let mut zeros = 0;
    for (n, line) in corpus.lines().enumerate() {
        let (got, want) = corpus_sign(line);
        assert_eq!(got, want, "line {}: {line}", n + 1);
        zeros += usize::from(want == Orient::Zero);
    }
    assert_eq!((corpus.lines().count(), zeros), (140, 36));
}

/// The real roots of `x⁴ + bx² + c` by radicals, ascending.
fn biquadratic_roots(b: &NumDef, c: &NumDef) -> Vec<NumDef> {
    let disc = b.mul(b).sub(&int(4).mul(c));
    let Some(sd) = disc.sqrt() else {
        return Vec::new();
    };
    let mut out: Vec<NumDef> = Vec::new();
    for s in [b.neg().sub(&sd), b.neg().add(&sd)] {
        let Some(r) = quot(&s, &int(2)).sqrt() else {
            continue;
        };
        out.push(r.neg());
        out.push(r);
    }
    out.sort_by(NumDef::cmp_value);
    out.dedup_by(|a, b| equal(a, b));
    out
}

proptest::proptest! {
    #![proptest_config(proptest::test_runner::Config {
        cases: 96,
        failure_persistence: Some(Box::new(
            proptest::test_runner::FileFailurePersistence::WithSource("proptest-regressions"),
        )),
        ..proptest::test_runner::Config::default()
    })]

    /// A quadratic's roots are the formula's, in order and in number — and the same for the
    /// polynomial times −1.
    #[test]
    fn a_quadratics_roots_are_the_formulas(a in small(), b in small(), c in small()) {
        proptest::prop_assume!(a != Rat::from_int(0));
        let (a, b, c) = (NumDef::from(a), NumDef::from(b), NumDef::from(c));
        let disc = b.mul(&b).sub(&int(4).mul(&a).mul(&c));
        let mut want: Vec<NumDef> = match disc.sqrt() {
            None => Vec::new(),
            Some(sd) => {
                let two_a = int(2).mul(&a);
                vec![quot(&b.neg().sub(&sd), &two_a), quot(&b.neg().add(&sd), &two_a)]
            }
        };
        want.sort_by(NumDef::cmp_value);
        want.dedup_by(|x, y| equal(x, y));
        for p in [[c.clone(), b.clone(), a.clone()], [c.neg(), b.neg(), a.neg()]] {
            for (j, w) in want.iter().enumerate() {
                let got = NumDef::root_of(&p, j);
                proptest::prop_assert!(got.is_some_and(|g| equal(&g, w)), "root {}", j);
            }
            proptest::prop_assert!(NumDef::root_of(&p, want.len()).is_none());
        }
    }

    /// A quadratic over `ℚ(√2)`: every root is a root, they ascend, and their number is the
    /// discriminant's sign — a leading coefficient of either sign, a middle or a constant term
    /// that is zero included.
    #[test]
    fn a_quadratic_over_a_radical_has_its_roots(
        a in (small(), small()), b in (small(), small()), c in (small(), small()),
        drop_b in proptest::bool::ANY, drop_c in proptest::bool::ANY,
    ) {
        let s2 = root(&int(2));
        let over = |(p, q): (Rat, Rat)| NumDef::from(p).add(&NumDef::from(q).mul(&s2));
        let zero = root(&int(8)).sub(&int(2).mul(&s2));
        let (a, b, c) = (
            over(a),
            if drop_b { zero.clone() } else { over(b) },
            if drop_c { zero } else { over(c) },
        );
        proptest::prop_assume!(a.sign() != Orient::Zero);
        let disc = b.mul(&b).sub(&int(4).mul(&a).mul(&c));
        let want = match disc.sign() {
            Orient::Negative => 0,
            Orient::Zero => 1,
            Orient::Positive => 2,
        };
        let p = [c.clone(), b.clone(), a.clone()];
        let roots = roots_at_once(&p);
        proptest::prop_assert_eq!(roots.len(), want);
        for r in &roots {
            proptest::prop_assert!(!is_root_node(r));
            let value = a.mul(r).add(&b).mul(r).add(&c);
            proptest::prop_assert_eq!(value.sign(), Orient::Zero);
        }
        for pair in roots.windows(2) {
            proptest::prop_assert_eq!(pair[0].cmp_value(&pair[1]), Ordering::Less);
        }
    }

    /// A biquadratic's roots are its nested radicals, in order and in number.
    #[test]
    fn a_biquadratics_roots_are_its_nested_radicals(b in small(), c in small()) {
        let (b, c) = (NumDef::from(b), NumDef::from(c));
        let want = biquadratic_roots(&b, &c);
        let p = [c, int(0), b, int(0), int(1)];
        for (j, w) in want.iter().enumerate() {
            let got = NumDef::root_of(&p, j);
            proptest::prop_assert!(got.is_some_and(|g| equal(&g, w)), "root {}", j);
        }
        proptest::prop_assert!(NumDef::root_of(&p, want.len()).is_none());
    }

    /// An expression over a root of a random polynomial of degree three to eight: wherever the
    /// interval oracle decides, the sign is its sign.
    #[test]
    fn a_roots_expression_agrees_with_the_interval(
        co in proptest::collection::vec(-9i128..10, 4..=9),
        j in 0usize..3,
        k in proptest::collection::vec(-9i128..10, 4),
        r in 2i128..20,
    ) {
        let Some(x) = NumDef::root_of(&ints_of(&co), j) else {
            return Ok(());
        };
        // ((k₀·x + k₁)·x + k₂)·x + k₃·√r
        let e = int(k[0]).mul(&x).add(&int(k[1])).mul(&x).add(&int(k[2])).mul(&x)
            .add(&int(k[3]).mul(&root(&int(r))));
        if let Some(want) = interval_sign(&e) {
            proptest::prop_assert_eq!(e.sign(), want);
        }
    }
}

/// **The interval oracle decides over a root**: it is what the differential test above compares
/// the sign with, and an oracle that answered nothing would leave that test asserting nothing.
#[test]
fn the_interval_oracle_decides_a_sign_over_a_root() {
    let x = nth(&[-2, 0, 0, 1], 0);
    let y = nth(&[-1, -1, 0, 0, 0, 1], 0);
    assert!(is_root_node(&x) && is_root_node(&y));
    for (e, want) in [
        (x.sub(&frac(5, 4)), Orient::Positive),
        (x.mul(&x).sub(&root(&int(3))), Orient::Negative),
        (x.sub(&y), Orient::Positive),
    ] {
        assert_eq!(interval_sign(&e), Some(want));
        assert_eq!(e.sign(), want);
    }
}

/// **A remainder's leading coefficient is zero by value, not by letters.** Over `√2` and `√8`,
/// `z = √8 − 2√2` is zero with no zero coefficient; a polynomial in a root of `T₄` whose
/// coefficients carry multiples of `z` has remainders that lead with such a zero. Read by letters
/// they stay in the sequence as terms of a degree they do not have, and the count is another
/// number — the model says zero for both of these. With `y = 8·cos(3π/8)` the values are `y³`
/// and `y − 2y³`.
#[test]
fn a_remainder_that_leads_with_a_zero_value_is_trimmed() {
    // The two radicals are stated as roots — of `x⁴ − 4` and `x⁴ − 64` — `√2` first, so every
    // storey takes the root step.
    let (s2, s8) = (nth(&[-4, 0, 0, 0, 1], 1), nth(&[-64, 0, 0, 0, 1], 1));
    assert!(is_root_node(&s2) && is_root_node(&s8));
    let z = int(-2).mul(&s2).add(&s8);
    let y = int(8).mul(&nth(&[1, 0, -8, 0, 8], 2));
    let y3 = y.mul(&y).mul(&y);
    for (want, value, co) in [
        (
            Orient::Positive,
            y3.clone(),
            [(0, 3), (0, -1), (0, -2), (1, 0)],
        ),
        (
            Orient::Negative,
            y.sub(&int(2).mul(&y3)),
            [(0, 0), (1, 3), (0, -3), (-2, 1)],
        ),
    ] {
        let (mut e, mut pw) = (int(0), int(1));
        for (a, b) in co {
            e = e.add(&int(a).add(&int(b).mul(&z)).mul(&pw));
            pw = pw.mul(&y);
        }
        assert_eq!(generators(&e), 3);
        assert_eq!(e.sign(), want);
        assert_eq!(e.sub(&value).sign(), Orient::Zero);
    }
}
