//! **An expression as a fraction of two tower elements** — the numerator and a denominator that
//! is always positive, so the expression's sign is the numerator's.
//!
//! - a rational leaf `p/q` is `(p, q)`, `q > 0`;
//! - `±` stands on the two denominators' least common multiple where one is a rational multiple
//!   of the other as an element ([`common_multiple`]), and cross-multiplies elsewhere; `×`
//!   multiplies. A product of positive denominators is positive;
//! - `√(n/d)` is `√(n·d) / d` with `d > 0`, so the generator's radicand is the element `n·d`;
//! - `÷` alone asks a sign — the divisor's numerator — and flips both parts when it is negative;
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

use super::realize::near_sign;
use super::ring::Ring;
use super::roots::{Poly, pprim, ptrim};
use super::tower::{El, Tower, add, neg, same, sub};
use super::{Held, Node, NumDef};
use crate::Orient;
use crate::turn::Int;
use num_bigint::BigInt;
use std::collections::HashMap;

/// A numerator and a positive denominator.
type Frac<N> = (El<N>, El<N>);

/// **The least common multiple of two denominators that differ by a rational factor**:
/// `(s, t, s·a)` with `s·a = t·b`, `s` and `t` positive integers without a common factor. `None`
/// where the elements are not proportional as written.
///
/// The coordinates of one point are sums over one divisor whose rational factors differ, so
/// their denominators meet here where [`same`] tells them apart; a cross product would square
/// the divisor.
///
/// The ratio is read at the last coefficient that is not zero, which the two share if they are
/// proportional: the first may be zero (`6√2`), and an element's tail is not cut. That
/// coefficient may be negative (`2 − √2`), so `s` is made positive; `t` is then positive with it,
/// because both denominators are positive in value. Between two coefficients with turns in them it
/// is the ratio of the numbers, `None` where that is not rational, and not of their integer
/// contents: `u` and `2u` meet at `2u`.
pub(super) fn common_multiple<N: Ring>(a: &El<N>, b: &El<N>) -> Option<(BigInt, BigInt, El<N>)> {
    let last = |x: &El<N>| x.iter().rposition(|c| !c.is_nought());
    let k = last(a).filter(|&k| last(b) == Some(k))?;
    let (s, t) = a[k].ratio(&b[k])?;
    (a[..k].iter().zip(&b[..k]))
        .all(|(x, y)| x.scaled(&s) == y.scaled(&t))
        .then(|| {
            let d = scaled(a, &s);
            (s, t, d)
        })
}

fn scaled<N: Ring>(x: &El<N>, k: &BigInt) -> El<N> {
    x.iter().map(|c| c.scaled(k)).collect()
}

pub(super) struct Compiler<N: Ring = BigInt> {
    pub(super) tower: Tower<N>,
    memo: HashMap<*const Held, Frac<N>>,
}

impl<N: Ring> Default for Compiler<N> {
    fn default() -> Self {
        Compiler {
            tower: Tower::default(),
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
        let f = match &e.0.node {
            Node::Rat(r) => (vec![N::of(r.numer())], vec![N::of(r.denom())]),
            Node::Cos(angle) => (vec![N::two_cos(*angle)], vec![N::of(&2.into())]),
            Node::Add(a, b) | Node::Sub(a, b) => {
                let ((an, ad), (bn, bd)) = (self.frac(a), self.frac(b));
                let op = if matches!(&e.0.node, Node::Add(..)) {
                    add
                } else {
                    sub
                };
                if same(&ad, &bd) {
                    (op(&an, &bn), ad)
                } else if let Some((s, t, d)) = common_multiple(&ad, &bd) {
                    (op(&scaled(&an, &s), &scaled(&bn, &t)), d)
                } else {
                    let t = &self.tower;
                    (op(&t.mul(&an, &bd), &t.mul(&bn, &ad)), t.mul(&ad, &bd))
                }
            }
            Node::Mul(a, b) => {
                let ((an, ad), (bn, bd)) = (self.frac(a), self.frac(b));
                (self.tower.mul(&an, &bn), self.tower.mul(&ad, &bd))
            }
            Node::Div(a, b) => {
                let ((an, ad), (bn, bd)) = (self.frac(a), self.frac(b));
                let (n, d) = (self.tower.mul(&an, &bd), self.tower.mul(&ad, &bn));
                // The divisor is not zero (`NumDef::div`); its sign is the new denominator's.
                if self.tower.sign(&bn) == Orient::Negative {
                    (neg(&n), neg(&d))
                } else {
                    (n, d)
                }
            }
            Node::Sqrt(a) => {
                let (an, ad) = self.frac(a);
                let r = self.tower.mul(&an, &ad);
                (self.tower.root(r), ad)
            }
            Node::Root { coeffs, index, at } => {
                // The storey takes a polynomial of degree two at least in value.
                let poly = self.poly(coeffs);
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
                (self.tower.real_root(monic, *index, poly, at), lead)
            }
        };
        self.memo.insert(key, f.clone());
        f
    }
}

impl<N: Ring> Compiler<N> {
    /// **`Σ coeffs[i]·xⁱ` as a polynomial over this tower**, scaled by a positive element so its
    /// coefficients are elements: denominators cleared, the leading coefficients whose value is
    /// zero dropped, the leading coefficient made positive (the roots and their order are those
    /// of the stated polynomial), the integer content divided out. Empty for the zero polynomial.
    pub(super) fn poly(&mut self, coeffs: &[NumDef]) -> Poly<N> {
        let fracs: Vec<Frac<N>> = coeffs.iter().map(|c| self.frac(c)).collect();
        let t = &self.tower;
        // Aᵢ = nᵢ·Π_{j≠i} dⱼ, as the products of the denominators before and after `i`. Not over
        // their `common_multiple`: on the cylinder pairs' corpus that saves the best row about 1%
        // and costs the worst 12%.
        let one: El<N> = vec![N::unit()];
        let mut after = vec![one.clone(); fracs.len()];
        for i in (1..fracs.len()).rev() {
            after[i - 1] = t.mul(&after[i], &fracs[i].1);
        }
        let mut before = one;
        let mut poly = Vec::with_capacity(fracs.len());
        for ((n, d), rest) in fracs.iter().zip(&after) {
            poly.push(t.mul(&t.mul(n, &before), rest));
            before = t.mul(&before, d);
        }
        let mut poly = ptrim(t, poly);
        if poly.last().is_some_and(|c| t.sign(c) == Orient::Negative) {
            poly = poly.iter().map(|c| neg(c)).collect();
        }
        pprim(poly)
    }
}

/// **The sign of a statement.** One with a turn in it is read as an interval first: written out over
/// the integers with turns, a statement is large, and most of what is asked is not zero. Where the
/// interval does not decide, and for a statement with no turn, the tower answers.
pub(super) fn sign(e: &NumDef) -> Orient {
    if e.0.turned {
        near_sign(e).unwrap_or_else(|| exact_sign::<Int>(e))
    } else {
        exact_sign::<BigInt>(e)
    }
}

pub(super) fn exact_sign<N: Ring>(e: &NumDef) -> Orient {
    let mut c = Compiler::<N>::default();
    let (n, _) = c.frac(e);
    c.tower.sign(&n)
}
