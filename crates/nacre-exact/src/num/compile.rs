//! **An expression as a fraction of two tower elements** — the numerator and a denominator that
//! is always positive, so the expression's sign is the numerator's.
//!
//! - a rational leaf `p/q` is `(p, q)`, `q > 0`;
//! - `±` and `×` cross-multiply, and a product of positive denominators is positive;
//! - `√(n/d)` is `√(n·d) / d` with `d > 0`, so the generator's radicand is the element `n·d`;
//! - `÷` alone asks a sign — the divisor's numerator — and flips both parts when it is negative;
//! - a root of `Σ cᵢxⁱ` is `y / Aₙ`: the coefficients' denominators are cleared to `Σ Aᵢxⁱ` with
//!   `Aₙ > 0`, and `y = Aₙ·x` is the generator — a root, of the same index, of the monic
//!   `yⁿ + Σ Aᵢ·Aₙⁿ⁻¹⁻ⁱ·yⁱ`.
//!
//! Each node is compiled once (the memo is the node's address), so a shared sub-expression costs
//! what one costs. A generator is found by its *compiled definition* — a radical's radicand, a
//! root's monic polynomial and index: `√2` written twice, or `√2` and `√(1+1)`, are one
//! generator, and so are the upper roots of `x² − 2` and of `−x² + 2`. Definitions that are equal
//! or dependent as values under different elements (`√2` and `√8`, `√2` and the root of
//! `x² − 2`) become two generators, which costs a storey and changes no answer.

use super::roots::{Poly, pprim, ptrim};
use super::tower::{El, Tower, add, neg, same, sub};
use super::{Node, NumDef};
use crate::Orient;
use std::collections::HashMap;

/// A numerator and a positive denominator.
type Frac = (El, El);

#[derive(Default)]
pub(super) struct Compiler {
    pub(super) tower: Tower,
    memo: HashMap<*const Node, Frac>,
}

impl Compiler {
    pub(super) fn frac(&mut self, e: &NumDef) -> Frac {
        let key = std::sync::Arc::as_ptr(&e.0);
        if let Some(f) = self.memo.get(&key) {
            return f.clone();
        }
        let f = match &*e.0 {
            Node::Rat(r) => (vec![r.numer().clone()], vec![r.denom().clone()]),
            Node::Add(a, b) | Node::Sub(a, b) => {
                let ((an, ad), (bn, bd)) = (self.frac(a), self.frac(b));
                let op = if matches!(&*e.0, Node::Add(..)) {
                    add
                } else {
                    sub
                };
                if same(&ad, &bd) {
                    (op(&an, &bn), ad)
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
                // The constructor kept only polynomials of degree two at least in value.
                let poly = self.poly(coeffs);
                let lead = poly.last().cloned().unwrap_or_else(|| vec![1.into()]);
                // monic[i] = Aᵢ·Aₙⁿ⁻¹⁻ⁱ, built from the top down.
                let mut monic = Vec::with_capacity(poly.len());
                let mut pw: El = vec![1.into()];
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

impl Compiler {
    /// **`Σ coeffs[i]·xⁱ` as a polynomial over this tower**, scaled by a positive element so its
    /// coefficients are elements: denominators cleared, the leading coefficients whose value is
    /// zero dropped, the leading coefficient made positive (the roots and their order are those
    /// of the stated polynomial), the integer content divided out. Empty for the zero polynomial.
    pub(super) fn poly(&mut self, coeffs: &[NumDef]) -> Poly {
        let fracs: Vec<Frac> = coeffs.iter().map(|c| self.frac(c)).collect();
        let t = &self.tower;
        // Aᵢ = nᵢ·Π_{j≠i} dⱼ, as the products of the denominators before and after `i`.
        let one: El = vec![1.into()];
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

pub(super) fn sign(e: &NumDef) -> Orient {
    let mut c = Compiler::default();
    let (n, _) = c.frac(e);
    c.tower.sign(&n)
}
