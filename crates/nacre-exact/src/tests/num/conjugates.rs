//! What tells a zero at a root from a number beside it: the conjugates' polynomial, and that the one
//! asked about is not one of the others.

use super::super::compile::exact_sign;
use super::super::modular::tests::by_every_conjugate;
use super::super::tower::Tower;
use super::super::{Node, NumDef};
use super::*;
use crate::turn::Int;
use crate::{Angle, Rat};
use num_bigint::BigInt;
use num_traits::{One, Zero};

fn int(v: i64) -> NumDef {
    NumDef::from(Rat::from_int(v.into()))
}

fn two_cos(n: i128, d: i128) -> NumDef {
    let angle = Angle::from_deg(Rat::new(n, d).expect("a fraction")).expect("an angle");
    int(2).mul(&NumDef::cos_sin(angle).expect("a decimal angle").0)
}

/// `10^-k`.
fn tenth_to(k: u32) -> NumDef {
    let down = BigInt::from(10).pow(k);
    NumDef::rat(crate::BigRat(num_rational::Ratio::new(BigInt::one(), down)))
}

/// `Π` of polynomials, low degree first.
fn product(of: &[&[NumDef]]) -> Vec<NumDef> {
    of.iter().fold(vec![int(1)], |p, q| {
        let mut out = vec![int(0); p.len() + q.len() - 1];
        for (i, a) in p.iter().enumerate() {
            for (j, b) in q.iter().enumerate() {
                out[i + j] = out[i + j].add(&a.mul(b));
            }
        }
        out
    })
}

fn root(coeffs: &[NumDef], index: usize) -> NumDef {
    let y = NumDef::root_of(coeffs, index).expect("a root");
    assert!(
        matches!(&y.0.node, Node::Root { .. }),
        "a root and nothing simpler"
    );
    y
}

/// The determinant of `t − a`, by its first row.
fn apart(a: &[Vec<BigInt>], t: &BigInt) -> BigInt {
    fn det(m: &[Vec<BigInt>]) -> BigInt {
        let Some((first, rest)) = m.split_first() else {
            return BigInt::one();
        };
        let minor = |k: usize| -> Vec<Vec<BigInt>> {
            let without = |r: &Vec<BigInt>| [&r[..k], &r[k + 1..]].concat();
            rest.iter().map(without).collect()
        };
        let sign = |k: usize| BigInt::from(if k.is_multiple_of(2) { 1 } else { -1 });
        (first.iter().enumerate())
            .map(|(k, v)| sign(k) * v * det(&minor(k)))
            .sum()
    }
    let mut m: Vec<Vec<BigInt>> = a.iter().map(|r| r.iter().map(|v| -v).collect()).collect();
    for (k, row) in m.iter_mut().enumerate() {
        row[k] += t;
    }
    det(&m)
}

#[test]
fn a_matrix_has_its_characteristic_polynomial() {
    let t = Tower::<BigInt>::default();
    let mut seed = 5i64;
    for n in 1..=5 {
        let mut next = || {
            seed = (seed * 1103 + 977) % 10_007;
            BigInt::from(seed % 19 - 9)
        };
        let a: Vec<Vec<BigInt>> = (0..n).map(|_| (0..n).map(|_| next()).collect()).collect();
        let elements: Vec<Vec<El<BigInt>>> = (a.iter())
            .map(|r| r.iter().map(|v| vec![v.clone()]).collect())
            .collect();
        let chi = characteristic(&t, &elements);
        assert_eq!((chi.len(), &chi[n]), (n + 1, &vec![BigInt::one()]));
        for at in -3..=3 {
            let at = BigInt::from(at);
            let value = (chi.iter().rev()).fold(BigInt::zero(), |sum, c| sum * &at + &c[0]);
            assert_eq!(value, apart(&a, &at), "{n} at {at}");
        }
    }
}

/// Each is zero at the root and says how many of the conjugates are, which the proof does not need to
/// know: one, two, all of a factor's, one beside a factor that repeats.
#[test]
fn a_zero_at_a_root_is_told() {
    let (a, b) = (two_cos(123, 10), two_cos(37, 1));
    // y³ − 3y − a, and the same number and one.
    let cubic = [a.neg(), int(-3), int(0), int(1)];
    let past = [a.neg().add(&int(2)), int(0), int(-3), int(1)];
    let (y, next) = (root(&cubic, 2), root(&past, 2));
    // y⁴ − 5y² + b + 3: what is said of y² is so of −y as well.
    let even = [b.add(&int(3)), int(0), int(-5), int(0), int(1)];
    let under = int(25).sub(&int(4).mul(&b.add(&int(3))));
    let square = int(5)
        .add(&under.sqrt().expect("positive"))
        .div(&int(2))
        .expect("two");
    let z = root(&even, 3);
    // (x² − a)(x² + x − b − 3) at √a.
    let parts = product(&[
        &[a.neg(), int(0), int(1)],
        &[b.neg().sub(&int(3)), int(1), int(1)],
    ]);
    let roots = NumDef::real_roots(&parts);
    let side = a.sqrt().expect("positive");
    let at = (roots.iter()).find(|x| x.cmp_value(&side) == core::cmp::Ordering::Equal);
    // (x² + 1)²(x³ − 3x − a).
    let one: &[NumDef] = &[int(1), int(0), int(1)];
    let again = root(&product(&[one, one, &cubic]), 2);
    for e in [
        next.sub(&y).sub(&int(1)),
        z.mul(&z).sub(&square),
        at.expect("one of them").sub(&side),
        again.sub(&y),
    ] {
        assert_eq!(by_every_conjugate(&e), Some(Orient::Zero), "{e:?}");
        assert_eq!(exact_sign::<Int>(&e), Some(Orient::Zero), "{e:?}");
    }
}

/// A number that no interval tells from zero, and is not zero: alone, and where what it is multiplied
/// by is zero at another conjugate. At `1e-165` the coefficients of the conjugates' polynomial are told
/// from zero and the number is not; at `1e-200` neither is.
#[test]
fn a_number_beside_zero_is_not_told() {
    let cubic = [two_cos(123, 10).neg(), int(-3), int(0), int(1)];
    let y = root(&cubic, 2);
    let [here, there] = [41, 1241].map(|tenths| y.sub(&two_cos(tenths, 10)));
    let zero = by_every_conjugate(&here.mul(&there));
    assert_eq!(zero, Some(Orient::Zero));
    for away in [165, 200] {
        let beside = here.add(&tenth_to(away));
        for e in [beside.mul(&there), beside] {
            assert_eq!(by_every_conjugate(&e), None, "{away} {e:?}");
        }
    }
}

/// A root of a polynomial over a root, and one over that: each is its own statement of a number of the
/// storeys below.
#[test]
fn a_zero_at_a_root_over_roots_is_told() {
    let one: &[NumDef] = &[int(1), int(0), int(1)];
    let mut y = root(&[two_cos(123, 10).neg(), int(-3), int(0), int(1)], 2);
    for _ in 0..2 {
        let past = y.add(&int(1));
        let over = root(
            &product(&[&[past.neg(), int(1)], &[y.add(&int(9)), int(1)], one]),
            1,
        );
        let e = over.sub(&past);
        assert_eq!(by_every_conjugate(&e), Some(Orient::Zero));
        assert_eq!(by_every_conjugate(&e.add(&tenth_to(200))), None);
        // A sign other than zero is read from the same intervals.
        for (e, sign) in [
            (e.add(&tenth_to(12)), Orient::Positive),
            (e.sub(&tenth_to(12)), Orient::Negative),
        ] {
            assert_eq!(by_every_conjugate(&e), Some(sign));
        }
        y = over;
    }
}

/// `c` and a root `1e-100` from it: their difference is zero at the other conjugate, and the intervals
/// do not hold the root apart from it. What is zero is then a conjugate, and not said to be this number.
#[test]
fn another_conjugates_zero_is_not_this_ones() {
    let c = two_cos(123, 10);
    let above = c.add(&tenth_to(100));
    let coeffs = product(&[
        &[c.neg(), int(1)],
        &[above.neg(), int(1)],
        &[int(1), int(0), int(1)],
    ]);
    let [low, high] = [0, 1].map(|k| root(&coeffs, k));
    assert_eq!(by_every_conjugate(&high.sub(&c)), None);
    assert_eq!(exact_sign::<Int>(&high.sub(&c)), Some(Orient::Positive));
    assert_eq!(exact_sign::<Int>(&low.sub(&c)), Some(Orient::Zero));
    // Zero at every conjugate, so that it does not matter which this one is.
    let two = int(2).sqrt().expect("positive");
    let none = int(8).sqrt().expect("positive").sub(&int(2).mul(&two));
    let every = none.mul(&high).add(&none);
    assert_eq!(by_every_conjugate(&every), Some(Orient::Zero));
}

/// Lengths of many digits make a number large and no harder.
#[test]
fn a_zero_of_long_coefficients_is_told() {
    let (a, b) = (two_cos(123, 10), two_cos(37, 1));
    let long = |n: i128| NumDef::from(Rat::new(n, 10_000_000_000_000).expect("a fraction"));
    let (p, q) = (
        long(31_415_926_535_897).mul(&a),
        long(27_182_818_284_590).mul(&b),
    );
    // x⁴ − 5x² + px + q and the same a step along, whose difference is that step.
    let step = long(14_142_135_623_731);
    let back = [step.neg(), int(1)];
    let coeffs = [q, p, int(-5), int(0), int(1)];
    let mut moved = vec![int(0); 5];
    for c in coeffs.iter().rev() {
        let mut next = product(&[&moved[..4], &back]);
        next[0] = next[0].add(c);
        moved = next;
    }
    let roots = [NumDef::real_roots(&coeffs), NumDef::real_roots(&moved)];
    assert_eq!(roots[0].len(), roots[1].len());
    assert!(!roots[0].is_empty());
    for (x, y) in roots[0].iter().zip(&roots[1]) {
        // Cubed, so that more than a term of the other root is left in it.
        let [x, y] = [x.clone(), y.sub(&step)].map(|v| v.mul(&v).mul(&v));
        assert_eq!(by_every_conjugate(&y.sub(&x)), Some(Orient::Zero));
    }
}
