//! **A [`NumDef`] read as an interval** — at arbitrary precision ([`NumDef::hp`]) and as an `f64`
//! on a named side of the value ([`NumDef::lower_f64`], [`NumDef::upper_f64`]).
//!
//! A realization is a cache of the definition: it answers nothing the definition does not, and a
//! reader that needs a *sign* asks [`NumDef::sign`], not an interval's.
//!
//! **Raising the precision here is not deciding a zero.** A root or a quotient cannot be formed
//! while its radicand's or divisor's interval still reaches zero. The constructors have already
//! proved — exactly — that a stored radicand is positive and a stored divisor is not zero, so a
//! narrower interval is certain to clear it, and the working precision is doubled until it does.

use super::{Node, NumDef};
use crate::HpBounded;
use astro_float::BigFloat;
use std::collections::HashMap;
use std::sync::Arc;

/// Past this many bits a value is within `2^-(2²⁰)` of zero without being zero; the interval
/// machine's exponents are not asked to follow it there.
const PREC_CEILING: usize = 1 << 20;

fn hp_at(e: &NumDef, prec: usize, memo: &mut HashMap<*const Node, HpBounded>) -> Option<HpBounded> {
    let key = Arc::as_ptr(&e.0);
    if let Some(v) = memo.get(&key) {
        return Some(v.clone());
    }
    let v = match &*e.0 {
        Node::Rat(r) => HpBounded::of_bigint(r.numer(), prec)
            .div_exact(&HpBounded::of_bigint(r.denom(), prec), prec)?,
        Node::Add(a, b) => hp_at(a, prec, memo)?.add(&hp_at(b, prec, memo)?, prec),
        Node::Sub(a, b) => hp_at(a, prec, memo)?.sub(&hp_at(b, prec, memo)?, prec),
        Node::Mul(a, b) => hp_at(a, prec, memo)?.mul(&hp_at(b, prec, memo)?, prec),
        Node::Div(a, b) => hp_at(a, prec, memo)?.div(&hp_at(b, prec, memo)?, prec)?,
        Node::Sqrt(a) => {
            let x = hp_at(a, prec, memo)?;
            x.mul(&x.inv_sqrt(prec)?, prec)
        }
    };
    memo.insert(key, v.clone());
    Some(v)
}

/// An `f64` at or below `x` (`up` false) or at or above it (`up` true): the nearest `f64`, one
/// step outward. Where the nearest `f64` is not a normal number ([`crate::realize::bigfloat_to_f64`]
/// answers `None`): past the largest `f64` the outward answer is an infinity and the inward one
/// the largest finite value, and near zero the outward answer is the smallest normal value of
/// `x`'s sign and the inward one zero.
fn beside(x: &BigFloat, up: bool) -> f64 {
    if x.is_zero() {
        return 0.0;
    }
    let outward = x.is_positive() == up;
    let sign = if x.is_positive() { 1.0 } else { -1.0 };
    match crate::realize::bigfloat_to_f64(x) {
        Some(f) if up => f.next_up(),
        Some(f) => f.next_down(),
        None => {
            let huge = x.exponent().is_some_and(|e| e > 0);
            match (huge, outward) {
                (true, true) => sign * f64::INFINITY,
                (true, false) => sign * f64::MAX,
                (false, true) => sign * f64::MIN_POSITIVE,
                (false, false) => 0.0,
            }
        }
    }
}

impl NumDef {
    /// The value as an interval at `prec` bits or more. `None` only where the interval machine
    /// cannot follow the value — an exponent past its range, or a radicand or divisor within
    /// `2^-(2²⁰)` of zero. The precision tried starts at one bit at least, so doubling it always
    /// raises it.
    pub fn hp(&self, prec: usize) -> Option<HpBounded> {
        let mut p = prec.max(1);
        loop {
            if let Some(v) = hp_at(self, p, &mut HashMap::new()) {
                return Some(v);
            }
            p = p.checked_mul(2).filter(|&p| p <= PREC_CEILING)?;
        }
    }

    /// The end of the value's interval on one side as an `f64` on that side of it.
    ///
    /// One road: the value is realized at 128 bits and the interval's end moved one step outward
    /// ([`beside`]). A leaf has nothing to round where its rational is a [`crate::Rat`] that is an
    /// `f64`, and is returned as it stands.
    ///
    /// Not an `f64` interval first ([`crate::Bounded`]): that arithmetic charges each rounding
    /// relative to the value, which holds only while every intermediate value stays in the normal
    /// range, and an expression is free to leave it.
    fn f64_end(&self, up: bool) -> f64 {
        let leaf = self.as_rat().and_then(|r| r.narrow());
        if let Some(f) = leaf.and_then(|r| r.as_f64()) {
            return f;
        }
        let ends = self
            .hp(128)
            .and_then(|v| crate::realize::interval_ends(&v.value, v.error));
        match ends {
            Some((lo, hi)) => beside(if up { &hi } else { &lo }, up),
            None => {
                if up {
                    f64::INFINITY
                } else {
                    f64::NEG_INFINITY
                }
            }
        }
    }

    /// **An `f64` at or below the value** — never above it, by however little. Infinite where the
    /// value lies below every `f64`, or cannot be realized at all.
    pub fn lower_f64(&self) -> f64 {
        self.f64_end(false)
    }

    /// **An `f64` at or above the value** — [`NumDef::lower_f64`] on the other side.
    pub fn upper_f64(&self) -> f64 {
        self.f64_end(true)
    }
}

#[cfg(test)]
#[path = "../tests/num/realize.rs"]
mod tests;
