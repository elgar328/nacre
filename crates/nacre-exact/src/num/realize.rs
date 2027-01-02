//! **A [`NumDef`] read as an interval** — at arbitrary precision ([`NumDef::hp`]) and as an `f64`
//! on a named side of the value ([`NumDef::lower_f64`], [`NumDef::upper_f64`]) — **and as the
//! `f64` nearest it** ([`NumDef::nearest_f64`]).
//!
//! A realization is a cache of the definition: it answers nothing the definition does not, and a
//! reader that needs a *sign* asks [`NumDef::sign`], which reads an interval first and knows what to
//! do where it tells none.
//!
//! **Raising the precision here is not deciding a zero.** A root or a quotient cannot be formed
//! while its radicand's or divisor's interval still reaches zero. The constructors have already
//! proved — exactly — that a stored radicand is positive and a stored divisor is not zero, so a
//! narrower interval is certain to clear it, and the working precision is doubled until it does.
//!
//! **A polynomial's root is narrowed by intervals** ([`near_root`]), the signs of the polynomial on
//! either side of it being proved ones, **and by exact counts where they do not narrow it**: beside
//! another root, or where it is a repeated one. The counts close its stored interval in to one
//! binade first and then halve it to the precision asked, each step a Sturm count. Either way the
//! realization is the narrowed interval, so its width is relative to the root as a radical's is.
//!
//! **A sign read here is a proof.** [`near_sign`] answers only where the interval leaves zero out,
//! and nothing it cannot tell is worked out exactly for it.

use super::ring::Ring;
use super::roots::{GUARD, Place, Q, Stated, near_root};
use super::{Held, Node, NumDef, Statement};
use crate::memo::{Memo, recall};
use crate::turn::Int;
use crate::{BigRat, HpBounded, Mag, Orient};
use astro_float::BigFloat;
use num_bigint::BigInt;
use std::cell::RefCell;
use std::collections::HashMap;
use std::sync::Arc;

/// Past this many bits a value is within `2^-(2²⁰)` of zero without being zero; the interval
/// machine's exponents are not asked to follow it there.
const PREC_CEILING: usize = 1 << 20;

/// Why a realization did not form at one precision.
enum Miss {
    /// A narrower interval may clear it: try again deeper.
    Deeper,
    /// No precision will: the value lies under the floor the machine follows.
    Never,
}

#[cfg(test)]
thread_local! {
    /// How many times a root was narrowed by counts on this thread.
    static ROOTS_NARROWED: core::cell::Cell<usize> = const { core::cell::Cell::new(0) };
    /// How many nodes' intervals were read on this thread to be held.
    static HELD: core::cell::Cell<usize> = const { core::cell::Cell::new(0) };
}

fn hp_rat(q: &Q, prec: usize) -> Result<HpBounded, Miss> {
    HpBounded::of_bigint(q.numer(), prec)
        .div_exact(&HpBounded::of_bigint(q.denom(), prec), prec)
        .ok_or(Miss::Deeper)
}

/// The root stated by `coeffs` and held alone in `at`, as an interval whose width is relative
/// to the root: the rational interval is narrowed to `2^-prec` of the root's magnitude, and the
/// rounding of its two ends is charged on top.
fn hp_root<N: Ring>(
    coeffs: &[NumDef],
    at: &(BigRat, BigRat),
    prec: usize,
) -> Result<HpBounded, Miss> {
    #[cfg(test)]
    ROOTS_NARROWED.with(|n| n.set(n.get() + 1));
    let stated = Stated::<N>::new(coeffs);
    let rooted = stated.rooted();
    let mut place = rooted
        .binade(&at.0.0, &at.1.0, PREC_CEILING as i64)
        .ok_or(Miss::Never)?;
    let scale = BigInt::from(1) << prec;
    loop {
        match place {
            Place::Point(q) => return hp_rat(&q, prec),
            Place::Open(lo, hi) => {
                // One sign, so the nearer end bounds the root's magnitude from below.
                let (near, width) = (
                    num_traits::Signed::abs(&lo).min(num_traits::Signed::abs(&hi)),
                    &hi - &lo,
                );
                if width.clone() * &scale <= near {
                    let (v, w) = (hp_rat(&lo, prec)?, hp_rat(&width, prec)?);
                    let error = v.error.plus(Mag::above(&w.value)).plus(w.error);
                    return Ok(HpBounded::new(v.value, error));
                }
                place = rooted.halve(lo, hi);
            }
        }
    }
}

/// A root of a stated polynomial and the bits it is asked at. The interval that holds the root alone
/// comes along to be narrowed and is left out of the equality: the polynomial and the index
/// determine it ([`super::roots`] asks one polynomial's roots one way).
struct RootAsked {
    coeffs: Box<[Statement]>,
    index: usize,
    prec: usize,
    at: (Q, Q),
}

impl PartialEq for RootAsked {
    fn eq(&self, o: &RootAsked) -> bool {
        (self.index, self.prec, &self.coeffs) == (o.index, o.prec, &o.coeffs)
    }
}

impl Eq for RootAsked {}

impl std::hash::Hash for RootAsked {
    fn hash<H: std::hash::Hasher>(&self, state: &mut H) {
        (self.index, self.prec, &self.coeffs).hash(state);
    }
}

/// **The root narrowed by intervals alone** ([`near_root`]), as wide as [`hp_root`] gives it — or
/// `None`. Remembered: one root is under many of the statements one model asks about.
fn near_root_of(
    coeffs: &[NumDef],
    index: usize,
    at: &(BigRat, BigRat),
    prec: usize,
) -> Option<HpBounded> {
    thread_local! {
        static NEAR: RefCell<Memo<RootAsked, Option<HpBounded>>> = RefCell::default();
    }
    let asked = RootAsked {
        coeffs: coeffs.iter().cloned().map(Statement).collect(),
        index,
        prec,
        at: (at.0.0.clone(), at.1.0.clone()),
    };
    recall(&NEAR, asked, |q| {
        let mut memo = HashMap::new();
        let mut read = |c: &Statement| hp_at(&c.0, q.prec + GUARD, Roots::Near, &mut memo).ok();
        let coeffs: Vec<HpBounded> = q.coeffs.iter().map(&mut read).collect::<Option<_>>()?;
        near_root(&coeffs, &q.at, q.prec)
    })
}

/// A statement's interval where it takes no exact arithmetic to have one.
pub(super) fn near_value(e: &NumDef, prec: usize) -> Option<HpBounded> {
    hp_at(e, prec, Roots::Near, &mut HashMap::new()).ok()
}

/// The bits a statement's interval is read at before its sign is asked exactly.
const SIGN_PREC: usize = 192;

/// A statement's interval at [`SIGN_PREC`], which its node holds once it is read: a question is put to
/// a difference of two numbers, and the next one to one of them and a third.
fn near(e: &NumDef) -> &Option<HpBounded> {
    (e.0.near).get_or_init(|| {
        #[cfg(test)]
        HELD.with(|n| n.set(n.get() + 1));
        let part = &mut |p: &NumDef| near(p).clone().ok_or(Miss::Never);
        formed(e, SIGN_PREC, Roots::Near, part).ok()
    })
}

/// **The sign of a statement as its interval tells it**, or `None`. Never zero, and no exact
/// arithmetic is asked for: a root that intervals do not narrow leaves the sign untold.
pub(super) fn near_sign(e: &NumDef) -> Option<Orient> {
    #[cfg(test)]
    if super::UNTOLD.get() {
        return None;
    }
    let positive = near(e).as_ref()?.sign()?;
    #[cfg(test)]
    super::answered(0);
    Some(Orient::from_positive(positive))
}

/// How a polynomial's root is read.
#[derive(Clone, Copy)]
enum Roots {
    /// By intervals, or not at all: the reader has another way to its answer.
    Near,
    /// By intervals, and by the exact counts where they do not narrow it: the reader is owed the
    /// value.
    Sure,
}

fn hp_at(
    e: &NumDef,
    prec: usize,
    roots: Roots,
    memo: &mut HashMap<*const Held, HpBounded>,
) -> Result<HpBounded, Miss> {
    let key = Arc::as_ptr(&e.0);
    if let Some(v) = memo.get(&key) {
        return Ok(v.clone());
    }
    let v = formed(e, prec, roots, &mut |p| hp_at(p, prec, roots, memo))?;
    memo.insert(key, v.clone());
    Ok(v)
}

/// A node's interval, from those `part` gives of the statements it is made of.
fn formed(
    e: &NumDef,
    prec: usize,
    roots: Roots,
    part: &mut dyn FnMut(&NumDef) -> Result<HpBounded, Miss>,
) -> Result<HpBounded, Miss> {
    Ok(match &e.0.node {
        Node::Rat(r) => hp_rat(&r.0, prec)?,
        Node::Cos(angle) => angle.cos_sin_hp(prec).0,
        Node::Add(a, b) => part(a)?.add(&part(b)?, prec),
        Node::Sub(a, b) => part(a)?.sub(&part(b)?, prec),
        Node::Mul(a, b) => part(a)?.mul(&part(b)?, prec),
        Node::Div(a, b) => part(a)?.div(&part(b)?, prec).ok_or(Miss::Deeper)?,
        Node::Sqrt(a) => {
            let x = part(a)?;
            x.mul(&x.inv_sqrt(prec).ok_or(Miss::Deeper)?, prec)
        }
        Node::Root { coeffs, index, at } => match (roots, near_root_of(coeffs, *index, at, prec)) {
            (_, Some(v)) => v,
            (Roots::Near, None) => return Err(Miss::Never),
            (Roots::Sure, None) if NumDef::any_turned(coeffs) => hp_root::<Int>(coeffs, at, prec)?,
            (Roots::Sure, None) => hp_root::<BigInt>(coeffs, at, prec)?,
        },
    })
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

/// A finite `f64` as the rational it is.
fn ratio_of_f64(x: f64) -> num_rational::Ratio<BigInt> {
    let bits = x.to_bits();
    let (frac, biased) = (bits & ((1 << 52) - 1), ((bits >> 52) & 0x7ff) as i64);
    // A subnormal has no implicit leading bit and the lowest exponent.
    let (m, e) = if biased == 0 {
        (frac, -1074)
    } else {
        (frac | (1 << 52), biased - 1075)
    };
    let m = if x.is_sign_negative() {
        -BigInt::from(m)
    } else {
        BigInt::from(m)
    };
    let p = BigInt::from(1) << e.unsigned_abs();
    if e >= 0 {
        num_rational::Ratio::from_integer(m * p)
    } else {
        num_rational::Ratio::new(m, p)
    }
}

impl NumDef {
    /// The value as an interval at `prec` bits or more. `None` only where the interval machine
    /// cannot follow the value — an exponent past its range, or a radicand, a divisor or a
    /// polynomial's root within `2^-(2²⁰)` of zero. The precision tried starts at one bit at
    /// least, so doubling it always raises it; a root under that floor is under it at every
    /// precision and is not asked again.
    #[doc(hidden)]
    pub fn hp(&self, prec: usize) -> Option<HpBounded> {
        NumDef::hp_all(core::slice::from_ref(self), prec)?.pop()
    }

    /// **Several values as intervals at `prec` bits or more, read in one walk** — in the order
    /// given. A node the statements share is realized once, a root that only the exact counts
    /// narrow among them.
    /// `None` as [`NumDef::hp`], for any of them.
    #[doc(hidden)]
    pub fn hp_all(xs: &[NumDef], prec: usize) -> Option<Vec<HpBounded>> {
        let mut p = prec.max(1);
        loop {
            let mut memo = HashMap::new();
            let read: Result<Vec<HpBounded>, Miss> = xs
                .iter()
                .map(|x| hp_at(x, p, Roots::Sure, &mut memo))
                .collect();
            match read {
                Ok(v) => return Some(v),
                Err(Miss::Never) => return None,
                Err(Miss::Deeper) => {}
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

    /// The value a finite `f64` is.
    #[doc(hidden)]
    pub fn of_f64(x: f64) -> NumDef {
        NumDef::rat(BigRat(ratio_of_f64(x)))
    }

    /// **Several values to an `f64`'s precision and no further**: each the `f64` nearest the middle
    /// of its interval at `prec` bits, and zero where that interval is not narrow enough beside the
    /// value to give an `f64` its digits, or the value is under the normal numbers. So a zero does
    /// not say the value is none, and what is not zero has the value's sign. `None` as
    /// [`NumDef::hp_all`], or where one is past the largest `f64`.
    #[doc(hidden)]
    pub fn close_f64s<const K: usize>(xs: &[NumDef; K], prec: usize) -> Option<[f64; K]> {
        let hp = NumDef::hp_all(xs, prec)?;
        // The exponents are of mantissas in `[0.5, 1)`, the error's an upper bound.
        let told = |v: &HpBounded| {
            let size = v.value.exponent().filter(|_| !v.value.is_zero());
            size.map(i64::from).is_some_and(|size| {
                let digits = v.error.exp2().is_none_or(|error| error + 53 < size);
                digits && size >= i64::from(f64::MIN_EXP)
            })
        };
        let close: Option<Vec<f64>> = hp
            .iter()
            .map(|v| match told(v) {
                true => crate::realize::bigfloat_to_f64(&v.value),
                false => Some(0.0),
            })
            .collect();
        Some(close?.try_into().expect("one for each"))
    }

    /// **The `f64` nearest the value**, ties to even — `None` where the value is not zero and
    /// that `f64` is not a normal number: no `f64` says it. A value has one answer however it is
    /// stated; a rational's is its own nearest `f64`.
    // The rule is a leaf's (`crate::realize::nearest_normal_f64`).
    //
    // An interval alone cannot give it: a statement may be exactly zero (`√8 − 2√2`), exactly an
    // `f64` (`(√2)²`) or exactly halfway between two, and no precision separates those from
    // their neighbours. So the interval only names the two candidates, and the exact order
    // (`cmp_value`) against the point between them decides — the midpoint of two adjacent
    // `f64`s, or the edge of the normal range's rounding (`(2⁵³ − 1)·2⁻¹⁰⁷⁵` below,
    // `(2⁵⁴ − 1)·2⁹⁷⁰` above). `None` too where the interval machine cannot follow the value
    // (`hp`).
    pub fn nearest_f64(&self) -> Option<f64> {
        use crate::realize::bigfloat_to_f64;
        use core::cmp::Ordering;
        if let Some(r) = self.as_rat() {
            return crate::realize::nearest_normal_f64(r.numer(), r.denom());
        }
        let sign = match self.sign() {
            crate::Orient::Zero => return Some(0.0),
            crate::Orient::Positive => 1.0,
            crate::Orient::Negative => -1.0,
        };
        // The magnitude is read, so the two range edges are one comparison each.
        let mag = if sign > 0.0 { self.clone() } else { self.neg() };
        let mut prec = 128;
        while prec <= PREC_CEILING {
            let v = mag.hp(prec)?;
            let (lo, hi) = crate::realize::interval_ends(&v.value, v.error)?;
            // An end at or below zero says nothing yet: the value is positive.
            let low = if lo.is_positive() && !lo.is_zero() {
                Some(bigfloat_to_f64(&lo))
            } else {
                None
            };
            let huge = |x: &BigFloat| x.exponent().is_some_and(|e| e > 0);
            match (low, bigfloat_to_f64(&hi)) {
                (Some(Some(a)), Some(b)) if a == b => return Some(sign * a),
                (Some(Some(a)), Some(b)) if a.next_up() == b => {
                    let mid = NumDef::rat(BigRat(
                        (ratio_of_f64(a) + ratio_of_f64(b)) / BigInt::from(2),
                    ));
                    let pick = match mag.cmp_value(&mid) {
                        Ordering::Less => a,
                        Ordering::Greater => b,
                        Ordering::Equal if a.to_bits() & 1 == 0 => a,
                        Ordering::Equal => b,
                    };
                    return Some(sign * pick);
                }
                // Wholly outside the range on one side: no precision brings it in.
                (Some(None), None) if huge(&lo) == huge(&hi) => return None,
                // Astride the bottom edge: the subnormal grid's midpoint under `MIN_POSITIVE`.
                (Some(None), Some(b)) if b == f64::MIN_POSITIVE => {
                    let edge = ratio_of_f64(f64::MIN_POSITIVE)
                        - ratio_of_f64(f64::from_bits(1)) / BigInt::from(2);
                    let reaches = mag.cmp_value(&NumDef::rat(BigRat(edge))) != Ordering::Less;
                    return reaches.then_some(sign * f64::MIN_POSITIVE);
                }
                // Astride the top edge: half a step past `MAX`.
                (Some(Some(a)), None) if a == f64::MAX => {
                    let step = ratio_of_f64(f64::MAX) - ratio_of_f64(f64::MAX.next_down());
                    let edge = ratio_of_f64(f64::MAX) + step / BigInt::from(2);
                    let holds = mag.cmp_value(&NumDef::rat(BigRat(edge))) == Ordering::Less;
                    return holds.then_some(sign * f64::MAX);
                }
                _ => prec *= 2,
            }
        }
        None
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
