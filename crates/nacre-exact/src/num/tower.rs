//! **The sign of an element of a square-root tower** — integers extended by `√r₀`, then by
//! `√r₁` whose radicand may hold `√r₀`, and so on. One recursion answers for any number of
//! radicals and any nesting; nothing is approximated and nothing overflows.
//!
//! An element over `k` generators is `2ᵏ` integers, the coefficients of the multilinear monomials
//! in `g₀ … g₍ₖ₋₁₎`: index `i` is the product of the generators whose bit is set in `i`. So the
//! upper half of a slice is what multiplies the top generator — `x = P + g·Q` is
//! `x.split_at(len / 2)` — and a shorter slice is an element of a lower storey, read as it stands.
//!
//! **The recursion** (conjugation): with `g = √r`, `r ≥ 0`,
//! - `r = 0` → `sign(P)` (`g·Q` is zero whatever `Q` is);
//! - `sign(Q) = 0` → `sign(P)`; `sign(P) = 0` → `sign(Q)` (`g > 0` here);
//! - the same sign → that sign;
//! - opposite signs → `sign(P) · sign(P² − r·Q²)`, an element one storey down.
//!
//! The branches read the **values'** signs, not the coefficients: an element of a lower storey can
//! be zero with no zero coefficient (`√8 − 2√2`). It leans on `(P + gQ)(P − gQ) = P² − rQ²` alone,
//! an identity of real numbers — so generators that are dependent (`√2` and `√8`) give the right
//! answer too, at the cost of a storey that a cleverer spelling would not have needed.

use crate::{Orient, big_orient};
use core::borrow::Borrow;
use num_bigint::BigInt;
use num_traits::Zero;

/// An element: `2ʲ` coefficients, `j` at most the tower's height.
pub(crate) type El = Vec<BigInt>;

fn orient_mul(x: Orient, y: Orient) -> Orient {
    match (x, y) {
        (Orient::Zero, _) | (_, Orient::Zero) => Orient::Zero,
        (Orient::Positive, Orient::Positive) | (Orient::Negative, Orient::Negative) => {
            Orient::Positive
        }
        _ => Orient::Negative,
    }
}

/// `x` without the storeys it does not use: the shortest prefix whose length is a power of two
/// and beyond which every coefficient is zero.
fn trim<T: Borrow<BigInt>>(x: &[T]) -> &[T] {
    let mut n = x.len();
    while n > 1 && x[n / 2..n].iter().all(|c| c.borrow().is_zero()) {
        n /= 2;
    }
    &x[..n]
}

pub(crate) fn sub(x: &[BigInt], y: &[BigInt]) -> El {
    let mut out = x.to_vec();
    if out.len() < y.len() {
        out.resize(y.len(), BigInt::zero());
    }
    for (o, s) in out.iter_mut().zip(y) {
        *o -= s;
    }
    out
}

/// **What the recursion reads of a tower**: storey `k`'s radicand, an element of the storeys
/// below it, and whether that radicand is zero. The recursion is written once over this, so a
/// tower that is built ([`Tower`]) and one that is only borrowed ([`Radicals`]) are one code.
pub(crate) trait Storeys {
    fn radicand(&self, k: usize) -> &[BigInt];
    fn is_zero(&self, k: usize) -> bool;
}

/// A tower borrowed as its radicands and their zero flags — a caller with a fixed few radicals
/// builds nothing to ask.
struct Radicals<'a, R>(&'a [R], &'a [bool]);

impl<R: AsRef<[BigInt]>> Storeys for Radicals<'_, R> {
    fn radicand(&self, k: usize) -> &[BigInt] {
        self.0[k].as_ref()
    }
    fn is_zero(&self, k: usize) -> bool {
        self.1[k]
    }
}

/// The product of two elements of the tower `s`.
fn mul_in<S, X, Y>(s: &S, x: &[X], y: &[Y]) -> El
where
    S: Storeys,
    X: Borrow<BigInt>,
    Y: Borrow<BigInt>,
{
    let (x, y) = (trim(x), trim(y));
    let n = x.len().max(y.len());
    if n == 1 {
        return vec![x[0].borrow() * y[0].borrow()];
    }
    let h = n / 2;
    let k = n.trailing_zeros() as usize - 1;
    let (x0, x1) = if x.len() == n {
        x.split_at(h)
    } else {
        (x, &x[..0])
    };
    let (y0, y1) = if y.len() == n {
        y.split_at(h)
    } else {
        (y, &y[..0])
    };
    // (x0 + g·x1)(y0 + g·y1) = (x0·y0 + r·x1·y1) + g·(x0·y1 + x1·y0)
    let mut lo = mul_in(s, x0, y0);
    lo.resize(h, BigInt::zero());
    let mut hi = vec![BigInt::zero(); h];
    if !x1.is_empty() && !y1.is_empty() && !s.is_zero(k) {
        let t = mul_in(s, s.radicand(k), &mul_in(s, x1, y1));
        for (a, b) in lo.iter_mut().zip(&t) {
            *a += b;
        }
    }
    if !y1.is_empty() {
        for (a, b) in hi.iter_mut().zip(&mul_in(s, x0, y1)) {
            *a += b;
        }
    }
    if !x1.is_empty() {
        for (a, b) in hi.iter_mut().zip(&mul_in(s, x1, y0)) {
            *a += b;
        }
    }
    lo.extend(hi);
    lo
}

/// The sign of an element of the tower whose radicands are `rad`, `zero[k]` saying whether
/// `rad[k]` is zero.
pub(crate) fn sign_in<R, X>(rad: &[R], zero: &[bool], x: &[X]) -> Orient
where
    R: AsRef<[BigInt]>,
    X: Borrow<BigInt>,
{
    sign_of(&Radicals(rad, zero), x)
}

/// The sign of an element of the tower `s` — the recursion of the module's head.
fn sign_of<S, X>(s: &S, x: &[X]) -> Orient
where
    S: Storeys,
    X: Borrow<BigInt>,
{
    let x = trim(x);
    let n = x.len();
    if n == 1 {
        return big_orient(x[0].borrow());
    }
    let k = n.trailing_zeros() as usize - 1;
    let (p, q) = x.split_at(n / 2);
    if s.is_zero(k) {
        return sign_of(s, p);
    }
    let sq = sign_of(s, q);
    let sp = sign_of(s, p);
    if sq == Orient::Zero {
        return sp;
    }
    if sp == Orient::Zero || sp == sq {
        return sq;
    }
    let rq2 = mul_in(s, s.radicand(k), &mul_in(s, q, q));
    orient_mul(sp, sign_of(s, &sub(&mul_in(s, p, p), &rq2)))
}

/// A tower built a generator at a time: the radicands, each an element over the generators below
/// it, and whether each is zero — asked once, when the generator is added.
#[derive(Default)]
pub(crate) struct Tower {
    rad: Vec<El>,
    zero: Vec<bool>,
}

impl Storeys for Tower {
    fn radicand(&self, k: usize) -> &[BigInt] {
        &self.rad[k]
    }
    fn is_zero(&self, k: usize) -> bool {
        self.zero[k]
    }
}

impl Tower {
    /// How many generators the tower has.
    #[cfg(test)]
    pub(crate) fn height(&self) -> usize {
        self.rad.len()
    }

    /// The generator `√r` as an element — the one already there when a generator has this
    /// radicand, a new one otherwise. `r` is an element over the generators already there and is
    /// not negative.
    pub(crate) fn root(&mut self, r: El) -> El {
        let k = match self.rad.iter().position(|have| trim(have) == trim(&r)) {
            Some(k) => k,
            None => {
                debug_assert!(trim(&r).len() <= 1 << self.rad.len());
                let s = self.sign(&r);
                debug_assert!(s != Orient::Negative, "radicand must be ≥ 0");
                self.rad.push(r);
                self.zero.push(s == Orient::Zero);
                self.rad.len() - 1
            }
        };
        let mut g = vec![BigInt::zero(); 2 << k];
        g[1 << k] = BigInt::from(1);
        g
    }

    pub(crate) fn mul(&self, x: &[BigInt], y: &[BigInt]) -> El {
        mul_in(self, x, y)
    }

    /// The sign of `x`, exactly.
    pub(crate) fn sign(&self, x: &[BigInt]) -> Orient {
        sign_of(self, x)
    }
}

/// Are two elements the same coefficients, whatever storey each was written at?
pub(crate) fn same(x: &[BigInt], y: &[BigInt]) -> bool {
    trim(x) == trim(y)
}

pub(crate) fn add(x: &[BigInt], y: &[BigInt]) -> El {
    let (long, short) = if x.len() >= y.len() { (x, y) } else { (y, x) };
    let mut out = long.to_vec();
    for (o, s) in out.iter_mut().zip(short) {
        *o += s;
    }
    out
}

pub(crate) fn neg(x: &[BigInt]) -> El {
    x.iter().map(|c| -c).collect()
}

#[cfg(test)]
#[path = "../tests/num/tower.rs"]
mod tests;
