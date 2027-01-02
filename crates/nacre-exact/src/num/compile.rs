//! **An expression as a fraction over a tower** — a numerator, which is an element, and a
//! denominator that is always positive, so the expression's sign is the numerator's.
//!
//! **A denominator is a list of factors** ([`Den`]): a positive integer times powers of elements
//! that were divided by, each positive. What was divided by once is not multiplied in again: a sum
//! stands on the least common multiple of two lists, where a product of the two would square what
//! they share, sum after sum. The factors are those the statement divides by and none is factored
//! further, so one denominator spelled two ways (`1/(u·v)` and `1/u · 1/v`) is two lists; that costs
//! size and changes no answer.
//!
//! - a rational leaf `p/q` is `p` over the integer `q > 0`;
//! - `±` multiplies each numerator by what its own list lacks; `×` adds the exponents;
//! - `÷` drops what the two denominators share, and the divisor's numerator becomes a factor. It
//!   alone asks a sign — that numerator's — and flips both parts when it is negative;
//! - `√(n/d)` takes an even power of a factor out by half and an odd one by the half above it: the
//!   radicand is `n` times the integer and one of each factor whose exponent is odd;
//! - a radical twice in a list is its radicand once ([`Compiler::folded`]);
//! - a root of `Σ cᵢxⁱ` is `y / Aₙ`: the coefficients' denominators are cleared to `Σ Aᵢxⁱ` with
//!   `Aₙ > 0`, and `y = Aₙ·x` is the generator — a root, of the same index, of the monic
//!   `yⁿ + Σ Aᵢ·Aₙⁿ⁻¹⁻ⁱ·yⁱ`.
//!
//! Each node is compiled once (the memo is the node's address), so a shared sub-expression costs
//! what one costs. A generator is found by its *compiled definition* — a radical's radicand, a
//! root's monic polynomial and index: `√2` written twice, or `√2` and `√(1+1)`, are one
//! generator, and so are the roots of `x³ − 2` and of `−x³ + 2`. Definitions that are equal
//! or dependent as values under different elements (`√2` and `√8`, `√2` and the root of
//! `x⁴ − 4`) become two generators, which costs a storey and changes no answer.

use super::modular;
use super::realize::near_sign;
use super::ring::Ring;
use super::roots::{Poly, pprim, ptrim};
use super::tower::{El, Tower, add, neg, same, sub};
use super::{Held, Node, NumDef};
use crate::Orient;
use crate::turn::{self, Int};
use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{One, Pow, Zero};
use std::collections::HashMap;

/// A numerator and its denominator.
pub(super) type Frac<N> = (El<N>, Den);

/// **A positive denominator**: a positive integer times powers of the compiler's factors — each
/// factor's place in [`Compiler::factors`] and its exponent, ascending and none zero.
#[derive(Clone, Debug, PartialEq)]
pub(super) struct Den {
    pub(super) whole: BigInt,
    pub(super) of: Vec<(usize, u64)>,
}

impl Den {
    fn whole(whole: BigInt) -> Den {
        Den { whole, of: vec![] }
    }

    fn times(&self, o: &Den) -> Den {
        // An exponent is past `u64` after 64 squarings of a quotient.
        let sum = |a: u64, b| a.checked_add(b).expect("an exponent that fits");
        Den {
            whole: &self.whole * &o.whole,
            of: paired(&self.of, &o.of, sum),
        }
    }

    /// What `self` has and `o` lacks, and what `o` has and `self` lacks: the first times `o` is
    /// the least common multiple, and so is the second times `self`.
    fn lacks(&self, o: &Den) -> (Den, Den) {
        let both = self.whole.gcd(&o.whole);
        let left = |x: &Den, y: &Den| Den {
            whole: &x.whole / &both,
            of: paired(&x.of, &y.of, u64::saturating_sub),
        };
        (left(self, o), left(o, self))
    }
}

/// Each factor either list has, with `f` of its two exponents where that is not zero.
fn paired(
    a: &[(usize, u64)],
    b: &[(usize, u64)],
    f: impl Fn(u64, u64) -> u64,
) -> Vec<(usize, u64)> {
    let (mut a, mut b) = (a.iter().peekable(), b.iter().peekable());
    let mut out = vec![];
    while let Some(k) = (a.peek().into_iter().chain(b.peek())).map(|x| x.0).min() {
        let [x, y] = [&mut a, &mut b].map(|v| v.next_if(|x| x.0 == k).map_or(0, |x| x.1));
        let e = f(x, y);
        if e > 0 {
            out.push((k, e));
        }
    }
    out
}

fn scaled<N: Ring>(x: &El<N>, k: &BigInt) -> El<N> {
    x.iter().map(|c| c.scaled(k)).collect()
}

pub(super) struct Compiler<N: Ring = BigInt> {
    pub(super) tower: Tower<N>,
    /// What denominators are made of: positive elements, no integer dividing one whole, none there
    /// twice.
    pub(super) factors: Vec<El<N>>,
    pub(super) memo: HashMap<*const Held, Frac<N>>,
}

impl<N: Ring> Default for Compiler<N> {
    fn default() -> Self {
        Compiler {
            tower: Tower::default(),
            factors: vec![],
            memo: HashMap::new(),
        }
    }
}

impl<N: Ring> Compiler<N> {
    pub(super) fn frac(&mut self, e: &NumDef) -> Frac<N> {
        let key = std::sync::Arc::as_ptr(&e.0);
        if let Some(f) = self.memo.get(&key) {
            return f.clone();
        }
        // What is left of a statement over a ring that stopped costs nothing.
        let stopped = || (vec![N::unit()], Den::whole(1.into()));
        if N::stopped() {
            return stopped();
        }
        let (n, d) = match &e.0.node {
            Node::Rat(r) => (vec![N::of(r.numer())], Den::whole(r.denom().clone())),
            Node::Cos(angle) => (vec![N::two_cos(*angle)], Den::whole(2.into())),
            Node::Add(a, b) | Node::Sub(a, b) => {
                let ((an, ad), (bn, bd)) = (self.frac(a), self.frac(b));
                let op = if matches!(&e.0.node, Node::Add(..)) {
                    add
                } else {
                    sub
                };
                let (for_b, for_a) = ad.lacks(&bd);
                let (an, bn) = (self.times(&an, &for_a), self.times(&bn, &for_b));
                (op(&an, &bn), ad.times(&for_a))
            }
            Node::Mul(a, b) => {
                let ((an, ad), (bn, bd)) = (self.frac(a), self.frac(b));
                (self.tower.mul(&an, &bn), ad.times(&bd))
            }
            Node::Div(a, b) => {
                let ((an, ad), (bn, bd)) = (self.frac(a), self.frac(b));
                let (down, up) = ad.lacks(&bd);
                let n = self.times(&an, &up);
                // The divisor is not zero (`NumDef::div`); its sign is the new denominator's.
                let (n, by) = match self.tower.sign(&bn) {
                    Orient::Negative => (neg(&n), neg(&bn)),
                    Orient::Zero if N::halt() => return stopped(),
                    _ => (n, bn),
                };
                (n, down.times(&self.den(&by)))
            }
            Node::Sqrt(a) => {
                let (n, d) = self.frac(a);
                let odd = |&(k, e): &(usize, u64)| (e % 2 == 1).then_some((k, 1));
                let under = Den {
                    whole: d.whole.clone(),
                    of: d.of.iter().filter_map(odd).collect(),
                };
                let r = self.times(&n, &under);
                let half = d.of.iter().map(|&(k, e)| (k, e.div_ceil(2)));
                let of = half.collect();
                (self.tower.root(r), Den { of, ..d })
            }
            Node::Root { coeffs, index, at } => {
                // The storey takes a polynomial of degree two at least in value.
                let poly = self.poly(coeffs);
                if poly.len() < 3 && N::halt() {
                    return stopped();
                }
                let lead = poly.last().cloned().unwrap_or_else(|| vec![N::unit()]);
                // monic[i] = Aᵢ·Aₙⁿ⁻¹⁻ⁱ, built from the top down.
                let mut monic = Vec::with_capacity(poly.len());
                let mut pw: El<N> = vec![N::unit()];
                for c in poly.iter().rev().skip(1) {
                    monic.push(self.tower.mul(c, &pw));
                    pw = self.tower.mul(&pw, &lead);
                }
                monic.reverse();
                let at = (at.0.0.clone(), at.1.0.clone());
                let y = self.tower.real_root(monic, *index, poly, at);
                (y, self.den(&lead))
            }
        };
        let f = (n, self.folded(d));
        self.memo.insert(key, f.clone());
        f
    }

    /// A positive element as a denominator: the integer that divides it, and the rest a factor.
    fn den(&mut self, x: &El<N>) -> Den {
        let whole = x.iter().fold(BigInt::zero(), |g, c| c.common(&g));
        let mut rest = x.clone();
        if !whole.is_one() {
            rest.iter_mut().for_each(|c| c.shrink(&whole));
        }
        if same(&rest, &[N::unit()]) {
            return Den::whole(whole);
        }
        let k = (self.factors.iter().position(|f| same(f, &rest))).unwrap_or_else(|| {
            self.factors.push(rest);
            self.factors.len() - 1
        });
        Den {
            whole,
            of: vec![(k, 1)],
        }
    }

    /// `d` with no radical in it twice: `(√r)²` is `r`. A length divided by twice and the sum of
    /// squares it is the root of are then one factor. The radicand is of storeys below the
    /// radical's, so the folding ends.
    fn folded(&mut self, mut d: Den) -> Den {
        let twice = |c: &Self, &(k, e): &(usize, u64)| {
            (e > 1).then(|| c.tower.radicand(&c.factors[k])).flatten()
        };
        while let Some((i, r)) =
            (d.of.iter().enumerate().rev()).find_map(|(i, x)| Some((i, twice(self, x)?)))
        {
            let (k, e) = d.of.remove(i);
            let r = self.den(&r);
            let once = Den {
                whole: BigInt::one(),
                of: (e % 2 == 1).then_some((k, 1)).into_iter().collect(),
            };
            let half = Den {
                whole: Pow::pow(&r.whole, e / 2),
                of: r.of.iter().map(|&(k, one)| (k, one * (e / 2))).collect(),
            };
            d = d.times(&once).times(&half);
        }
        d
    }

    /// `d·x`: one factor after another into `x`, which is short oftener than their product is.
    pub(super) fn times(&self, x: &El<N>, d: &Den) -> El<N> {
        let whole = if d.whole.is_one() {
            x.clone()
        } else {
            scaled(x, &d.whole)
        };
        (d.of.iter()).fold(whole, |x, &(k, e)| match e {
            1 => self.tower.mul(&x, &self.factors[k]),
            _ => self.tower.mul(&x, &self.power(k, e)),
        })
    }

    /// Factor `k` to the power `e`, one at least.
    fn power(&self, k: usize, e: u64) -> El<N> {
        if e == 1 {
            return self.factors[k].clone();
        }
        let half = self.power(k, e / 2);
        let even = self.tower.mul(&half, &half);
        if e % 2 == 1 {
            self.tower.mul(&even, &self.factors[k])
        } else {
            even
        }
    }

    /// **`Σ coeffs[i]·xⁱ` as a polynomial over this tower**, scaled by a positive element so its
    /// coefficients are elements: stood on the least common multiple of its denominators, the
    /// leading coefficients whose value is zero dropped, the leading coefficient made positive (the
    /// roots and their order are those of the stated polynomial), the integer content divided out.
    /// Empty for the zero polynomial.
    pub(super) fn poly(&mut self, coeffs: &[NumDef]) -> Poly<N> {
        let fracs: Vec<Frac<N>> = coeffs.iter().map(|c| self.frac(c)).collect();
        let all = (fracs.iter()).fold(Den::whole(BigInt::one()), |all, (_, d)| {
            d.lacks(&all).0.times(&all)
        });
        let poly = (fracs.iter())
            .map(|(n, d)| self.times(n, &all.lacks(d).0))
            .collect();
        let t = &self.tower;
        let mut poly = ptrim(t, poly);
        if poly.last().is_some_and(|c| t.sign(c) == Orient::Negative) {
            poly = poly.iter().map(|c| neg(c)).collect();
        }
        pprim(poly)
    }
}

/// The products of two terms a statement is first written out with at most. Where the terms cancel
/// as they come, a thousand or two is all there is to it, and the proof by points costs several
/// times that; where they do not, this is nothing beside what either costs.
pub(super) const SHORT: u64 = 3000;

/// How the sign of a statement with a turn is asked, what costs least first: its interval, which
/// tells most of what is not zero; the integers with turns, as far as a short statement goes; the
/// proof by points ([`modular`]), which tells most of what is zero, and writes out as many products as
/// it has points to look at before it looks at many; and for what is left — a zero among
/// more conjugates than are asked or of larger numbers than are followed, a number or a root nearer
/// another than the intervals are narrow — those integers to the end.
pub(super) const WAYS: [fn(&NumDef) -> Option<Orient>; 4] = [
    near_sign,
    |e| turn::within(SHORT, || exact_sign::<Int>(e)),
    modular::sign,
    exact_sign::<Int>,
];

/// **The sign of a statement**: its interval's, where that leaves zero out. What it does not tell is
/// the tower's over the integers where no turn is in it; one with a turn is large written out, and is
/// asked in [`WAYS`].
pub(super) fn sign(e: &NumDef) -> Orient {
    let sign = if e.0.turned {
        WAYS.iter().find_map(|way| way(e))
    } else {
        let near = near_sign(e);
        #[cfg(test)]
        if near.is_some() {
            assert_eq!(near, super::untold(|| exact_sign::<BigInt>(e)), "{e:?}");
        }
        near.or_else(|| exact_sign::<BigInt>(e))
    };
    sign.expect("integers held to no number of products do not stop")
}

/// The sign of a statement over these integers, or `None` where they stopped on the way.
pub(super) fn exact_sign<N: Ring>(e: &NumDef) -> Option<Orient> {
    let mut c = Compiler::<N>::default();
    let (n, _) = c.frac(e);
    let sign = c.tower.sign(&n);
    (!N::stopped()).then_some(sign)
}
