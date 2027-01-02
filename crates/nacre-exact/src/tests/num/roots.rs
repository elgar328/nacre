//! Gates for the roots of a polynomial over a tower: counting and isolating them, narrowing one
//! by intervals and by counts, closing its magnitude in to a binade, and the root storey's sign step against the
//! radical step it is the general form of.

use super::super::ASKED;
use super::super::tower::Tower;
use super::*;
use crate::{Angle, Rat};
use std::cell::Cell;

thread_local! {
    /// How many remainder sequences this thread has worked out to count roots by.
    pub(super) static SEQUENCES: Cell<usize> = const { Cell::new(0) };
}

fn ints(v: &[i64]) -> El {
    v.iter().map(|&c| BigInt::from(c)).collect()
}

/// A polynomial with integer coefficients, low degree first.
fn poly(v: &[i64]) -> Poly {
    v.iter().map(|&c| ints(&[c])).collect()
}

fn q(n: i64, d: i64) -> Q {
    Q::new(BigInt::from(n), BigInt::from(d))
}

fn open(p: Place) -> (Q, Q) {
    match p {
        Place::Open(lo, hi) => (lo, hi),
        Place::Point(c) => panic!("a point, {c}"),
    }
}

fn point(p: Place) -> Q {
    match p {
        Place::Point(c) => c,
        Place::Open(lo, hi) => panic!("an interval, ({lo}, {hi})"),
    }
}

/// The `index`-th root of an integer polynomial as the rational it is.
fn rational_root(v: &[i64], index: usize) -> Q {
    let (t, p) = (Tower::default(), poly(v));
    let r = Rooted::new(&t, &p);
    match r.isolate(index).expect("a root") {
        Place::Point(c) => c,
        Place::Open(lo, hi) => point(r.rational(lo, hi)),
    }
}

#[test]
fn roots_are_counted_without_multiplicity() {
    let t = Tower::default();
    let count = |v: &[i64]| Rooted::new(&t, &poly(v)).total();
    // (x − 1)²(x + 2) = x³ − 3x + 2.
    assert_eq!(count(&[2, -3, 0, 1]), 2);
    // (x² − 2)².
    assert_eq!(count(&[4, 0, -4, 0, 1]), 2);
    // x(x − 1)(x − 3), and the same times −1.
    assert_eq!(count(&[0, 3, -4, 1]), 3);
    assert_eq!(count(&[0, -3, 4, -1]), 3);
    assert_eq!(count(&[1, 0, 1]), 0);
    assert_eq!(count(&[1, 0, 0, 1]), 1);
}

#[test]
fn a_root_past_the_last_is_not_there() {
    let (t, p) = (Tower::default(), poly(&[1, 0, 1]));
    assert!(Rooted::new(&t, &p).isolate(0).is_none());
    let p = poly(&[-2, 0, 1]);
    let r = Rooted::new(&t, &p);
    assert!(r.isolate(1).is_some());
    assert!(r.isolate(2).is_none());
    assert!(r.isolate(usize::MAX).is_none());
}

#[test]
fn rational_roots_are_found_in_order() {
    // x(x − 1)(x − 3): a root on the first midpoint, and two beside it.
    assert_eq!(rational_root(&[0, 3, -4, 1], 0), q(0, 1));
    assert_eq!(rational_root(&[0, 3, -4, 1], 1), q(1, 1));
    assert_eq!(rational_root(&[0, 3, -4, 1], 2), q(3, 1));
    // (x − 1)²(x + 2): the double root is one root.
    assert_eq!(rational_root(&[2, -3, 0, 1], 0), q(-2, 1));
    assert_eq!(rational_root(&[2, -3, 0, 1], 1), q(1, 1));
    // Roots no halving lands on: ±1/3, 2/3, and 1/3 twice.
    assert_eq!(rational_root(&[-1, 0, 9], 0), q(-1, 3));
    assert_eq!(rational_root(&[-1, 0, 9], 1), q(1, 3));
    assert_eq!(rational_root(&[-8, 0, 0, 27], 0), q(2, 3));
    assert_eq!(rational_root(&[1, -6, 9], 0), q(1, 3));
}

#[test]
fn an_irrational_root_is_not_taken_for_a_rational() {
    let t = Tower::default();
    for v in [&[-2, 0, 1][..], &[-7, 0, 0, 216], &[4, 0, -4, 0, 1]] {
        let p = poly(v);
        let r = Rooted::new(&t, &p);
        let last = r.total() - 1;
        let (lo, hi) = open(r.isolate(last).expect("a root"));
        let (lo, hi) = open(r.rational(lo, hi));
        assert_eq!(r.count(&lo, &hi), 1);
    }
}

#[test]
fn a_root_of_even_multiplicity_is_narrowed_by_counts() {
    // (x² − 2)² does not change sign at √2.
    let (t, p) = (Tower::default(), poly(&[4, 0, -4, 0, 1]));
    let r = Rooted::new(&t, &p);
    let (mut lo, mut hi) = open(r.isolate(1).expect("the upper root"));
    for _ in 0..60 {
        (lo, hi) = open(r.halve(lo, hi));
    }
    let two = q(2, 1);
    assert!(&lo * &lo < two && two < &hi * &hi && lo.is_positive());
    assert!(&hi - &lo < q(1, 1 << 50));
}

/// The binade of root `index` of `v`, from the interval `at` or the isolated one, found in
/// `counts` Sturm counts at most.
fn binade_of(
    v: &[BigInt],
    index: usize,
    at: Option<(Q, Q)>,
    cap: i64,
    counts: usize,
) -> Option<Place> {
    let t = Tower::default();
    let p: Poly = v.iter().map(|c| vec![c.clone()]).collect();
    let r = Rooted::new(&t, &p);
    let (lo, hi) = at.unwrap_or_else(|| open(r.isolate(index).expect("a root")));
    r.asked.set(0);
    let found = r.binade(&lo, &hi, cap);
    assert!(r.asked.get() <= counts, "{} counts", r.asked.get());
    let found = found?;
    r.asked.set(0);
    if let Place::Open(lo, hi) = &found {
        assert_eq!(r.count(lo, hi), 1);
        assert!(lo.is_positive() == hi.is_positive() && !lo.is_zero() && !hi.is_zero());
        let (near, far) = (lo.abs().min(hi.abs()), lo.abs().max(hi.abs()));
        assert!(far <= near * BigInt::from(2), "wider than a binade");
    }
    Some(found)
}

fn big(v: &[i64]) -> Vec<BigInt> {
    v.iter().map(|&c| BigInt::from(c)).collect()
}

#[test]
fn a_root_is_closed_in_to_a_binade_whatever_its_interval() {
    let w = BigInt::from(1) << 200u32;
    // (x² − 2)(x − 2²⁰⁰) = x³ − 2²⁰⁰x² − 2x + 2²⁰¹: √2 alone in an interval 2¹⁹⁹ wide or more.
    let wide = [&w * 2, BigInt::from(-2), -&w, BigInt::from(1)];
    let (lo, hi) = open(binade_of(&wide, 1, None, 1 << 20, 3).expect("a root"));
    assert!(lo == q(1, 1) && hi == q(2, 1));
    // The same root from an interval whose near end is not zero.
    let at = Some((q(1, 1), Q::from_integer(w.clone())));
    let (lo, hi) = open(binade_of(&wide, 1, at, 1 << 20, 3).expect("a root"));
    assert!(lo == q(1, 1) && hi == q(2, 1));
    // (x² − 2)(x + 2²⁰⁰): −√2 from the negative side.
    let mirrored = [-&w * 2, BigInt::from(-2), w.clone(), BigInt::from(1)];
    let (lo, hi) = open(binade_of(&mirrored, 1, None, 1 << 20, 3).expect("a root"));
    assert!(lo == q(-2, 1) && hi == q(-1, 1));
}

#[test]
fn a_small_root_and_a_large_one_are_closed_in() {
    let n = BigInt::from(1) << 4096u32;
    // x² + 2⁴⁰⁹⁶x − 1: the positive root is just under 2⁻⁴⁰⁹⁶ — found by doubling the exponent
    // and halving back, a few dozen counts where a walk down the exponents takes thousands.
    let small = [BigInt::from(-1), n.clone(), BigInt::from(1)];
    let (lo, hi) = open(binade_of(&small, 1, None, 1 << 20, 30).expect("above the floor"));
    assert!(lo == pow2(-4097) && hi == pow2(-4096));
    // Under a floor of 2⁻¹⁰²⁴ it is not followed.
    assert!(binade_of(&small, 1, None, 1024, 30).is_none());
    // Under a floor of 2⁻⁴⁰⁹⁶, the power of two just over it, the refusal is the count that
    // finds the root under the floor: nothing is closed in past it.
    assert!(binade_of(&small, 1, None, 4096, 14).is_none());
    // x² − 2⁴⁰⁹⁶x − 1: the large root is just over 2⁴⁰⁹⁶, the other its negative reciprocal.
    let large = [BigInt::from(-1), -&n, BigInt::from(1)];
    let (lo, hi) = open(binade_of(&large, 1, None, 1 << 20, 30).expect("a root"));
    assert!(lo == pow2(4096) && hi == pow2(4097));
    let (lo, hi) = open(binade_of(&large, 0, None, 1 << 20, 30).expect("above the floor"));
    assert!(lo == -pow2(-4096) && hi == -pow2(-4097));
}

#[test]
fn a_root_that_is_a_power_of_two_is_that_point_with_its_sign() {
    // (2x + 1)(x + 3) from an interval the isolation would not have stopped at.
    let found = binade_of(&big(&[3, 7, 2]), 1, Some((q(-2, 1), q(0, 1))), 64, 3);
    assert_eq!(point(found.expect("a root")), q(-1, 2));
    // A root that is the floor itself is followed.
    let found = binade_of(&big(&[3, 7, 2]), 1, Some((q(-2, 1), q(0, 1))), 1, 3);
    assert_eq!(point(found.expect("a root")), q(-1, 2));
    // (x − 4)(x − 5).
    let found = binade_of(&big(&[20, -9, 1]), 0, Some((q(0, 1), q(9, 2))), 64, 3);
    assert_eq!(point(found.expect("a root")), q(4, 1));
}

/// A tower of root storeys whose generators are the positive roots of `y² − r`, `r` the same
/// elements a radical tower is given — the two towers then lay an element out alike.
fn as_roots(radicands: &[El]) -> Tower {
    let mut t = Tower::default();
    for r in radicands {
        let poly = vec![neg(r), ints(&[0]), ints(&[1])];
        // A positive radicand has two roots; not finding the upper one is a failure, not a skip.
        // The isolation's first midpoint is zero, which leaves the upper root alone in an open
        // interval — a radicand that is a square is a root storey like any other.
        let at = open(Rooted::new(&t, &poly).isolate(1).expect("the upper root"));
        t.real_root(vec![neg(r), ints(&[0])], 1, poly, at);
    }
    t
}

fn as_radicals(radicands: &[El]) -> Tower {
    let mut t = Tower::default();
    for r in radicands {
        t.root(r.clone());
    }
    t
}

#[test]
fn the_root_step_reads_a_zero_the_radical_step_reads() {
    // √8 − 2√2 over roots of y² − 2 and y² − 8.
    let rads = [ints(&[2]), ints(&[8])];
    let (a, b) = (as_radicals(&rads), as_roots(&rads));
    for x in [
        ints(&[0, -2, 1, 0]),
        ints(&[1, -2, 1, 0]),
        ints(&[-1, -2, 1, 0]),
    ] {
        assert_eq!(a.sign(&x), b.sign(&x));
    }
    assert_eq!(b.sign(&ints(&[0, -2, 1, 0])), Orient::Zero);
}

proptest::proptest! {
    #![proptest_config(proptest::test_runner::Config {
        cases: 64,
        failure_persistence: Some(Box::new(
            proptest::test_runner::FileFailurePersistence::WithSource("proptest-regressions"),
        )),
        ..proptest::test_runner::Config::default()
    })]

    /// Two implementations of one sign: an element of a tower of radicals, and the same
    /// coefficients over the tower that states each radical as the upper root of `y² − r`. The
    /// second radicand is nested in the first; products agree coefficient for coefficient, and an
    /// identity is zero in both.
    #[test]
    fn the_root_step_agrees_with_the_radical_step(
        r0 in 2i64..40, p in 1i64..20, q in 1i64..20, r2 in 2i64..40,
        x in proptest::collection::vec(-30i64..30, 8),
        y in proptest::collection::vec(-30i64..30, 8),
    ) {
        let rads = [ints(&[r0]), ints(&[p, q]), ints(&[r2])];
        let a = as_radicals(&rads);
        let b = as_roots(&rads);
        proptest::prop_assume!(a.height() == 3 && b.height() == 3);
        let (x, y) = (ints(&x), ints(&y));
        proptest::prop_assert_eq!(a.sign(&x), b.sign(&x));
        proptest::prop_assert_eq!(a.mul(&x, &y), b.mul(&x, &y));
        // (x + y)(x − y) − (x² − y²)
        let lhs = b.mul(&add(&x, &y), &sub(&x, &y));
        let rhs = sub(&b.mul(&x, &x), &b.mul(&y, &y));
        proptest::prop_assert_eq!(b.sign(&sub(&lhs, &rhs)), Orient::Zero);
        // x·y − x·y spelled through a value that is zero without a zero coefficient.
        let d = sub(&b.mul(&x, &y), &a.mul(&y, &x));
        proptest::prop_assert_eq!(b.sign(&d), Orient::Zero);
    }
}

fn num(n: i64, d: i64) -> NumDef {
    NumDef::rat(crate::BigRat(q(n, d)))
}

/// `2^-k·x`.
fn down(k: u32, x: &NumDef) -> NumDef {
    x.mul(&NumDef::rat(crate::BigRat(Q::new(
        BigInt::one(),
        BigInt::one() << k,
    ))))
}

/// The coefficients of `p·q`.
fn times(p: &[NumDef], q: &[NumDef]) -> Vec<NumDef> {
    let mut out = vec![num(0, 1); p.len() + q.len() - 1];
    for (i, a) in p.iter().enumerate() {
        for (j, b) in q.iter().enumerate() {
            out[i + j] = out[i + j].add(&a.mul(b));
        }
    }
    out
}

/// `lead·Π(x − root)`.
fn with_roots(lead: &NumDef, roots: &[NumDef]) -> Vec<NumDef> {
    let one = num(1, 1);
    (roots.iter()).fold(vec![lead.clone()], |p, r| {
        times(&p, &[r.neg(), one.clone()])
    })
}

fn cos_sin(deg: i128) -> (NumDef, NumDef) {
    let angle = Angle::from_deg(Rat::from_int(deg)).expect("an angle");
    NumDef::cos_sin(angle).expect("an angle the door takes")
}

/// The cosine and the sine of 50°, and a pair of radicals in their place.
fn turned_and_not() -> [(NumDef, NumDef); 2] {
    let side = |v| num(v, 5).sqrt().expect("a length");
    [cos_sin(50), (side(2), side(3))]
}

/// **Roots are counted first only where every coefficient is a rational leaf**: a radical, a cosine
/// or a root among them and the intervals are asked, and both state the same roots.
#[test]
fn whole_numbers_are_counted_and_the_rest_told_apart_by_intervals() {
    let i = |v| num(v, 1);
    let root = NumDef::root_of(&[i(-2), i(0), i(0), i(1)], 0).expect("a root");
    let [(cos, _), (radical, _)] = turned_and_not();
    for (k, sequences) in [(num(2, 3), 1), (cos, 0), (radical, 0), (root, 0)] {
        // k·(x³ − 3x + 1), three simple roots no arithmetic states.
        let p = [i(1), i(-3), i(0), i(1)].map(|c| c.mul(&k));
        SEQUENCES.set(0);
        let got = NumDef::real_roots_uncached(&p);
        assert_eq!((got.len(), SEQUENCES.get()), (3, sequences), "{k:?}");
        SEQUENCES.set(0);
        let second = NumDef::root_of(&p, 1).expect("a root");
        assert_eq!(SEQUENCES.get(), sequences, "{k:?}");
        assert!(second.same_statement(&got[1]), "{k:?}");
        let counted = Stated::<Int>::roots(&p);
        assert!(got.iter().zip(&counted).all(|(x, y)| x.same_statement(y)));
    }
}

/// **Where intervals tell the roots apart, they are the ones the remainder sequence counts**: as
/// many, one to an interval, no end a root, every point one.
#[test]
fn the_roots_intervals_tell_apart_are_the_ones_that_are_counted() {
    for (c, s) in turned_and_not() {
        let i = |v| num(v, 1);
        let third = num(1, 3);
        let deep = down(300, &third);
        let beside = |k| c.add(&down(k, &i(1)));
        let polys = [
            with_roots(&c, &[third.clone(), i(-2), i(5)]),
            with_roots(&i(1), &[c.clone(), c.neg(), i(2)]),
            with_roots(&c.neg(), &[s.clone(), c.clone(), third.neg(), i(7)]),
            with_roots(&down(200, &c), &[third.clone(), i(-7), i(2)]),
            with_roots(&c, &[i(1 << 40), i(-(1 << 40)).add(&third), i(2)]),
            // Beside one another, 2⁻⁶⁰ apart.
            with_roots(&i(1), &[c.clone(), beside(60), i(2)]),
            with_roots(&i(3), &[beside(60), beside(59), c.clone(), i(-1)]),
            // Pairs that are not real, near the axis and not.
            times(
                &with_roots(&c, &[third.clone(), i(-2)]),
                &[i(1), i(1), i(1)],
            ),
            times(&[c.clone(), i(0), i(1)], &[down(40, &i(1)), i(0), i(1)]),
            // A root halving lands on: 1/2, and it with others about it.
            with_roots(&c, &[num(1, 2), i(2), i(-3)]),
            with_roots(&c, &[num(1, 2), beside(8), i(1), i(-1), num(3, 4)]),
            // A root nearer the halving point 2 than the precision, and not on it.
            with_roots(&c, &[i(2).add(&down(250, &i(1))), num(1, 2), i(-3)]),
            // Zero and nothing else, or one more.
            with_roots(&c, &[i(0), i(0), i(0)]),
            with_roots(&c, &[i(0), i(0), i(-5)]),
            // Zero, once and twice, with roots about it.
            with_roots(&c, &[i(0), i(-7), i(2)]),
            with_roots(&c, &[i(0), i(0), third.clone()]),
            with_roots(&c, &[i(0), down(130, &i(1)), down(130, &i(-1)), i(1)]),
            // Two nearer zero and one another than the precision, on one side.
            with_roots(&c, &[down(250, &third), down(250, &i(1)), i(2)]),
            // A root nearer zero than the precision, zero no root.
            with_roots(&c, &[deep.clone(), i(-7), i(2)]),
        ];
        // Zero with others nearer it than the precision, real and not: nothing clears what is
        // about it.
        for p in [
            with_roots(&c, &[i(0), deep, i(2)]),
            times(&[i(0), c.clone()], &[down(900, &i(1)), i(0), i(1)]),
        ] {
            let stated = Stated::<Int>::new(&p);
            assert!(near_places(&p).is_none());
            assert_eq!(
                NumDef::real_roots_uncached(&p).len(),
                stated.rooted().total()
            );
        }
        for (row, p) in polys.iter().enumerate() {
            let stated = Stated::<Int>::new(p);
            SEQUENCES.set(0);
            let near = near_places(p);
            let near = near.unwrap_or_else(|| panic!("row {row}: the intervals tell nothing"));
            assert_eq!(SEQUENCES.get(), 0, "row {row}");
            let rooted = stated.rooted();
            assert_eq!(near.len(), rooted.total(), "row {row}: the count");
            // A point is after what is before it and before what is after it; two intervals may share
            // an end.
            let mut past: Option<(Q, bool)> = None;
            for place in near {
                let (lo, hi, point) = match place {
                    Place::Point(x) => {
                        assert!(rooted.is_root(&x), "row {row}: {x}");
                        (x.clone(), x, true)
                    }
                    Place::Open(lo, hi) => {
                        for end in [&lo, &hi] {
                            assert!(!rooted.is_root(end), "row {row}: {end} is an end");
                        }
                        assert_eq!(rooted.count(&lo, &hi), 1, "row {row}: ({lo}, {hi})");
                        (lo, hi, false)
                    }
                };
                let apart = |(past, was): (Q, bool)| past < lo || (past == lo && !was && !point);
                assert!(past.is_none_or(apart), "row {row}: the order");
                past = Some((hi, point));
            }
        }
    }
}

/// A remainder sequence is for a root of higher multiplicity off zero, and simple roots ask for none:
/// the sequence tells of the repeated root, and each root is stated by the factor it is a simple
/// root of.
#[test]
fn a_repeated_root_is_a_root_of_its_factor() {
    for (c, s) in turned_and_not() {
        let i = |v| num(v, 1);
        let twice = |x: &NumDef, n| vec![x.clone(); n];
        let e = s.add(&i(1)).sqrt().expect("a length");
        for (roots, distinct, sequences, leaf) in [
            (vec![c.clone(), c.neg(), i(2)], 3, 0, 0),
            (vec![i(0), i(0), c.clone()], 2, 0, 1),
            (vec![i(0), i(0), c.clone(), s.clone()], 3, 0, 1),
            (vec![i(0), i(0), i(0), c.neg()], 2, 0, 1),
            (vec![num(1, 2), i(2), i(-3)], 3, 0, 1),
            (vec![c.clone(), c.clone(), i(-2)], 2, 1, 0),
            (vec![num(1, 2), num(1, 2), c.clone()], 2, 1, 0),
            (vec![c.clone(), c.clone(), c.clone(), i(3)], 2, 1, 0),
            (vec![c.clone(), c.clone(), s.clone(), i(3)], 3, 1, 0),
            ([twice(&s, 2), twice(&c, 2)].concat(), 2, 1, 0),
            ([twice(&e, 2), twice(&c, 2)].concat(), 2, 1, 0),
            (twice(&c, 3), 1, 1, 0),
            (twice(&s, 4), 1, 1, 0),
            (
                [twice(&s, 2), twice(&c, 3), twice(&i(2), 1)].concat(),
                3,
                1,
                0,
            ),
        ] {
            let p = with_roots(&c, &roots);
            SEQUENCES.set(0);
            let got = NumDef::real_roots_uncached(&p);
            assert_eq!(SEQUENCES.get(), sequences, "{roots:?}");
            assert_eq!(got.len(), distinct, "{roots:?}");
            for (k, x) in got.iter().enumerate() {
                let one = NumDef::root_of(&p, k).expect("a root");
                assert!(one.same_statement(x), "{roots:?}: {k}");
                let same = |r: &&NumDef| r.cmp_value(x) == core::cmp::Ordering::Equal;
                let times = roots.iter().filter(same).count();
                assert!(times > 0, "{roots:?}: {k}");
                // A repeated root of a quartic or below, and every root beside one, is a quotient or a
                // radical.
                let low = roots.len() <= 4 && distinct < roots.len();
                assert!(
                    !low || !matches!(x.0.node, Node::Root { .. }),
                    "{roots:?}: {k}"
                );
            }
            // A root the halving lands on is the leaf it is.
            let leaves = got.iter().filter(|x| x.as_rat().is_some()).count();
            assert!(leaves >= leaf, "{roots:?}: {leaves}");
            assert!(NumDef::root_of(&p, distinct).is_none(), "{roots:?}");
            assert!(got.windows(2).all(|w| w[0].cmp_value(&w[1]).is_lt()));
        }
    }
}

/// A repeated pair of complex roots is factored out and leaves the real ones, and a polynomial
/// whose roots are only near each other is left whole.
#[test]
fn a_factor_is_for_a_repeated_root_and_for_no_near_one() {
    for (c, _) in turned_and_not() {
        let i = |v| num(v, 1);
        // c·(x² + 1)²·(x − c).
        let round = [i(1), i(0), i(1)];
        let p = times(
            &times(&round, &round),
            &with_roots(&c, std::slice::from_ref(&c)),
        );
        let got = NumDef::real_roots_uncached(&p);
        assert!(got.len() == 1 && got[0].cmp_value(&c).is_eq());
        assert!(
            NumDef::real_roots_uncached(
                &times(&round, &round)
                    .iter()
                    .map(|x| x.mul(&c))
                    .collect::<Vec<_>>()
            )
            .is_empty()
        );
        // (x − c)²(x² + 2cx + 3c²) = x⁴ − 4c³x + 3c⁴, whose remainder by its slope is of degree one.
        let cube = c.mul(&c).mul(&c);
        let p = [i(3).mul(&cube).mul(&c), i(-4).mul(&cube), i(0), i(0), i(1)];
        let got = NumDef::real_roots_uncached(&p);
        assert!(got.len() == 1 && got[0].cmp_value(&c).is_eq());
        assert!(!matches!(got[0].0.node, Node::Root { .. }));
        let near = [c.clone(), c.add(&down(200, &i(1))), i(3), c.neg()];
        let p = with_roots(&c, &near);
        assert!(Stated::<Int>::new(&p).rooted().factors(&p).is_none());
        SEQUENCES.set(0);
        let got = NumDef::real_roots_uncached(&p);
        assert_eq!((got.len(), SEQUENCES.get()), (4, 1));
        for (x, k) in got.iter().zip([3, 0, 1, 2]) {
            assert!(x.cmp_value(&near[k]).is_eq(), "{k}");
        }
    }
}

/// A simple root on a point halving asks at is narrowed as any other is.
#[test]
fn a_root_at_a_halving_point_is_narrowed() {
    let (c, _) = cos_sin(50);
    let p = with_roots(&c, &[num(3, 1)]);
    let p = times(&p, &[c.clone(), num(1, 1), num(1, 1)]);
    let coeffs: Vec<HpBounded> = (p.iter())
        .map(|x| x.hp(128 + GUARD).expect("a value"))
        .collect();
    for at in [(q(0, 1), q(6, 1)), (q(2, 1), q(4, 1)), (q(-1, 1), q(5, 1))] {
        let x = near_root(&coeffs, &at, 128).expect("a simple root");
        let gap = |far: i64| {
            let past = Q::new(BigInt::from(far), BigInt::one() << 120);
            x.sub(
                &descartes::read(&(q(3, 1) + past), 192).expect("a value"),
                192,
            )
        };
        assert_eq!((gap(1).sign(), gap(-1).sign()), (Some(false), Some(true)));
    }
}

/// The bits a step gives double, so a root of eight times as many bits takes a few steps more, where
/// halving takes eight times as many; and the interval holds the root, whatever the denominators of
/// the interval it was sought in and wherever in it the root is.
#[test]
fn a_root_is_narrowed_in_a_few_steps() {
    // `∛c`, and the cube of a point against `c`.
    for (c, at) in [
        (2, [q(1, 1), q(2, 1)]),
        (2, [q(1, 3), q(5, 3)]),
        (2, [q(-7, 5), q(9, 7)]),
        (2, [q(1, 1), q(1000, 7)]),
        (-5, [q(-12, 7), q(-17, 10)]),
        (-5, [q(-2, 1), q(0, 1)]),
    ] {
        let at = at.into();
        let mut asked = vec![];
        for prec in [64, 128, 1024] {
            let coeffs = [-c, 0, 0, 1].map(|v: i64| HpBounded::of_bigint(&v.into(), prec));
            ASKED.set(0);
            let x = near_root(&coeffs, &at, prec).expect("a simple root");
            asked.push(ASKED.get());
            let end = |up: bool| {
                let rad = HpBounded::new(x.value.clone(), x.error);
                let (lo, hi) = crate::realize::interval_ends(&rad.value, rad.error).expect("ends");
                let (n, d) = crate::realize::big_to_ratio(if up { &hi } else { &lo }).expect("one");
                Q::new(n, d)
            };
            let (lo, hi, c) = (end(false), end(true), q(c, 1));
            assert!(&lo * &lo * &lo < c && c < &hi * &hi * &hi, "{c} {at:?}");
            assert!((&hi - &lo) * (BigInt::one() << (prec - 3)) < hi.abs());
        }
        assert!(
            asked[2] <= asked[1] + 12 && asked[1] <= 45,
            "{at:?}: {asked:?}"
        );
    }
}

/// An interval already as narrow as is asked for is the answer, though its ends are nearer the root
/// than the coefficients tell.
#[test]
fn an_interval_as_narrow_as_is_asked_is_the_root() {
    let big = BigInt::one() << 2000;
    // `x³ − 2` beside its root, the coefficients known to 64 bits.
    let (mut lo, mut hi) = (q(1, 1), q(2, 1));
    for _ in 0..200 {
        let mid = (&lo + &hi) / q(2, 1);
        let below = &mid * &mid * &mid < q(2, 1);
        *(if below { &mut lo } else { &mut hi }) = mid;
    }
    let coeffs = [-2, 0, 0, 1].map(|v: i64| {
        let v = HpBounded::of_bigint(&(BigInt::from(v) * &big), 128);
        let error = Mag::above(&v.value).times(Mag::pow2(-64));
        HpBounded::new(v.value, error)
    });
    ASKED.set(0);
    assert!(near_root(&coeffs, &(lo.clone(), hi.clone()), 128).is_some());
    assert_eq!(ASKED.get(), 0);
    assert!(near_root(&coeffs, &(lo, hi), 256).is_none());
}

/// A root near zero beside the interval it is sought in is come to, however many steps miss it, and
/// one further down than four times the bits asked for is left to the exact counts.
#[test]
fn a_root_far_down_its_interval_is_narrowed() {
    // `2ⁿx³ − 1`.
    let sought = |n: usize| {
        let coeffs = [BigInt::from(-1), 0.into(), 0.into(), BigInt::one() << n]
            .map(|v| HpBounded::of_bigint(&v, 192));
        near_root(&coeffs, &(q(-1, 1), q(1, 1)), 128)
    };
    assert!(sought(1200).is_none());
    for n in [30, 129, 900, 1080] {
        let x = sought(n).expect("a simple root");
        let want = halved(&BigInt::one(), n / 3, 192).expect("a power");
        assert_eq!(x.sub(&want, 192).sign(), None, "{n}");
        assert!(
            x.error.lt(Mag::above(&x.value).times(Mag::pow2(-125))),
            "{n}"
        );
    }
}

/// Coefficients known to `2^-bits` tell a root about so far, and what is told holds it, wherever in
/// their intervals they are.
#[test]
fn a_root_is_told_as_far_as_its_coefficients_are() {
    // (x − 1/3)(x − 1)(x² + 1).
    let (root, prec) = (q(1, 3), 128);
    let exact = [q(1, 3), q(-4, 3), q(4, 3), q(-4, 3), q(1, 1)];
    let at = (q(-1, 2), q(3, 4));
    for bits in [20, 60, 100, 300] {
        let unit = Q::new(BigInt::one(), BigInt::one() << bits);
        let value = |v: &Q| descartes::read(v, 400).expect("a value");
        // Which end of its interval each coefficient is at.
        for ends in 0..32 {
            let blurred: Vec<HpBounded> = (exact.iter().enumerate())
                .map(|(i, v)| {
                    let off = if ends >> i & 1 == 0 {
                        -&unit
                    } else {
                        unit.clone()
                    };
                    let error = Mag::above(&value(&(&unit * q(2, 1))).value);
                    HpBounded::new(value(&(v + off)).value, error)
                })
                .collect();
            let (x, narrow) = nearest_to_root(&blurred, &at, prec).expect("a simple root");
            assert_eq!(narrow, bits == 300);
            assert_eq!(near_root(&blurred, &at, prec).is_some(), narrow);
            assert_eq!(x.sub(&value(&root), 400).sign(), None, "{bits} {ends}");
            let past = &root + &unit * q(1024, 1) + Q::new(BigInt::one(), BigInt::one() << 120);
            assert_eq!(
                x.sub(&value(&past), 400).sign(),
                Some(false),
                "{bits} {ends}"
            );
        }
    }
}
