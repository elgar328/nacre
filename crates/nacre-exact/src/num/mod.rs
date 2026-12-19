//! **A number that is stated, not computed** — [`NumDef`], an expression over rationals with
//! `+ − × ÷ √`, and the one question asked of it: its sign.
//!
//! A value with a radical in it has no finite spelling in a rational, so a type that stores the
//! *value* has to refuse somewhere — a coefficient outgrows its width, or a root is rounded and
//! the rounding is then somebody's problem. `NumDef` stores the *definition* instead, the way
//! [`crate::CylinderDef`] stores an axis and a radius rather than a mesh: forming one cannot
//! overflow, and what a reader needs is derived from it when the reader asks — an exact sign
//! ([`NumDef::sign`], by the square-root [`tower`]), an order ([`NumDef::cmp_value`]), an interval
//! at any precision ([`NumDef::hp`]) or an `f64` on a named side of it ([`NumDef::lower_f64`],
//! [`NumDef::upper_f64`]).
//!
//! **Which root.** `√` is the non-negative root. Which of two solutions a number is, is the `+`
//! or `−` written in front of it — part of the definition.
//!
//! **No `PartialEq`.** Two expressions can spell one value (`√8` and `2√2`); the equality of
//! values is `cmp_value`, which asks the tower.
//!
//! **What a constructor guarantees.** [`NumDef::sqrt`] refuses a negative radicand and
//! [`NumDef::div`] a zero divisor, each decided exactly, so every `NumDef` is one real number.
//! Operands that are all rational give a rational leaf (a root, when the radicand is a square),
//! and a radicand that is zero gives the leaf zero; nothing else is normalized — whether an
//! expression with radicals happens to be rational is the tower's question, not the spelling's.
//!
//! **Cost.** A sign compiles the expression to a fraction of two tower elements; with `k`
//! distinct radicals under it an element is `2ᵏ` integers. `k` is set by how deep the modelling
//! operations nest radicals, not by how much arithmetic is piled on them.

mod compile;
mod realize;
pub(crate) mod tower;

use crate::{BigRat, Orient, QuadVal, Rat};
use std::sync::Arc;

/// A real number as its definition — see the module's head.
#[doc(hidden)]
#[derive(Clone, Debug)]
pub struct NumDef(Arc<Node>);

#[derive(Debug)]
enum Node {
    Rat(BigRat),
    Add(NumDef, NumDef),
    Sub(NumDef, NumDef),
    Mul(NumDef, NumDef),
    Div(NumDef, NumDef),
    Sqrt(NumDef),
}

impl From<Rat> for NumDef {
    fn from(r: Rat) -> NumDef {
        NumDef::rat(BigRat::from_rat(r))
    }
}

/// `a + b·√c`, the value a [`QuadVal`] spells.
impl From<&QuadVal> for NumDef {
    fn from(q: &QuadVal) -> NumDef {
        let root = match NumDef::from(q.c()).sqrt() {
            Some(root) => root,
            // `QuadVal::new` holds `c ≥ 0`.
            None => NumDef::from(Rat::from_int(0)),
        };
        NumDef::from(q.a()).add(&NumDef::from(q.b()).mul(&root))
    }
}

impl NumDef {
    fn node(n: Node) -> NumDef {
        NumDef(Arc::new(n))
    }

    /// The rational `r`.
    pub fn rat(r: BigRat) -> NumDef {
        NumDef::node(Node::Rat(r))
    }

    /// The rational this is, when it is stated as one — a leaf. An expression with a radical in it
    /// answers `None` even where its value is rational.
    pub fn as_rat(&self) -> Option<&BigRat> {
        match &*self.0 {
            Node::Rat(r) => Some(r),
            _ => None,
        }
    }

    fn both<'a>(&'a self, o: &'a NumDef) -> Option<(&'a BigRat, &'a BigRat)> {
        Some((self.as_rat()?, o.as_rat()?))
    }

    #[allow(clippy::should_implement_trait)]
    pub fn add(&self, o: &NumDef) -> NumDef {
        match self.both(o) {
            Some((a, b)) => NumDef::rat(BigRat(&a.0 + &b.0)),
            None => NumDef::node(Node::Add(self.clone(), o.clone())),
        }
    }

    #[allow(clippy::should_implement_trait)]
    pub fn sub(&self, o: &NumDef) -> NumDef {
        match self.both(o) {
            Some((a, b)) => NumDef::rat(BigRat(&a.0 - &b.0)),
            None => NumDef::node(Node::Sub(self.clone(), o.clone())),
        }
    }

    #[allow(clippy::should_implement_trait)]
    pub fn mul(&self, o: &NumDef) -> NumDef {
        match self.both(o) {
            Some((a, b)) => NumDef::rat(BigRat(&a.0 * &b.0)),
            None => NumDef::node(Node::Mul(self.clone(), o.clone())),
        }
    }

    /// `−self`.
    #[allow(clippy::should_implement_trait)]
    pub fn neg(&self) -> NumDef {
        NumDef::rat(BigRat::zero()).sub(self)
    }

    /// `self / o` — `None` when `o` is zero, decided exactly.
    #[allow(clippy::should_implement_trait)]
    pub fn div(&self, o: &NumDef) -> Option<NumDef> {
        if o.sign() == Orient::Zero {
            return None;
        }
        Some(match self.both(o) {
            Some((a, b)) => NumDef::rat(BigRat(&a.0 / &b.0)),
            None => NumDef::node(Node::Div(self.clone(), o.clone())),
        })
    }

    /// The non-negative root of `self` — `None` when `self` is negative, decided exactly.
    pub fn sqrt(&self) -> Option<NumDef> {
        match self.sign() {
            Orient::Negative => return None,
            Orient::Zero => return Some(NumDef::rat(BigRat::zero())),
            Orient::Positive => {}
        }
        let exact = self.as_rat().and_then(|r| crate::sqrt::exact_root(&r.0));
        Some(match exact {
            Some((n, d)) => NumDef::rat(BigRat(num_rational::Ratio::new_raw(n, d))),
            None => NumDef::node(Node::Sqrt(self.clone())),
        })
    }

    /// The sign of the value, exactly — total, whatever the expression's shape or width.
    pub fn sign(&self) -> Orient {
        match self.as_rat() {
            Some(r) => crate::big_orient(r.numer()),
            None => compile::sign(self),
        }
    }

    /// The order of two values, exactly: `Equal` is the same real number, however each is spelled.
    pub fn cmp_value(&self, o: &NumDef) -> core::cmp::Ordering {
        self.sub(o).sign().into()
    }
}

#[cfg(test)]
#[path = "../tests/num/def.rs"]
mod tests;
