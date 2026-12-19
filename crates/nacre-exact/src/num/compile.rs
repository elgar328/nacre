//! **An expression as a fraction of two tower elements** — the numerator and a denominator that
//! is always positive, so the expression's sign is the numerator's.
//!
//! - a rational leaf `p/q` is `(p, q)`, `q > 0`;
//! - `±` and `×` cross-multiply, and a product of positive denominators is positive;
//! - `√(n/d)` is `√(n·d) / d` with `d > 0`, so the generator's radicand is the element `n·d`;
//! - `÷` alone asks a sign — the divisor's numerator — and flips both parts when it is negative.
//!
//! Each node is compiled once (the memo is the node's address), so a shared sub-expression costs
//! what one costs. A generator is found by its *compiled radicand*: `√2` written twice, or `√2`
//! and `√(1+1)`, are one generator. Radicands that are equal or dependent as values under
//! different elements (`√2` and `√8`) become two generators, which costs a storey and changes no
//! answer.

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
        };
        self.memo.insert(key, f.clone());
        f
    }
}

pub(super) fn sign(e: &NumDef) -> Orient {
    let mut c = Compiler::default();
    let (n, _) = c.frac(e);
    c.tower.sign(&n)
}
