//! **The real roots of a polynomial read as intervals, told apart without a remainder** — by
//! Descartes' rule of signs, which counts the sign changes along the coefficients.
//!
//! Carried onto `(lo, hi)` as `(0, ∞)`, a polynomial has no root there when its coefficients have
//! no sign change, and exactly one, a simple one, when they have one. Halving an interval that has
//! more ends where the roots are simple. It has no end at a root of higher multiplicity, so a
//! reader with a way that answers there comes here first and goes on when it is told nothing.
//!
//! **A coefficient whose interval holds zero has either sign or none**, so what is counted is the
//! least and the most the changes may be ([`changes`]), and a count is an answer where the two
//! agree. That makes the ends right as well: the first and the last coefficient carried onto an
//! interval are the polynomial's values at its two ends, and one that is not known to be off zero
//! may add a change, so the two do not agree.

use super::roots::{Place, Q};
use crate::HpBounded;
use num_bigint::BigInt;
use num_traits::{One, Zero};

/// **The fewest and the most sign changes along `signs`**, over every way to give the unknown ones
/// a sign. A zero is no sign and adds no change its neighbours do not, so it is between the two.
fn changes(signs: &[Option<bool>]) -> (usize, usize) {
    let known = signs.iter().flatten();
    let least = (known.clone().zip(known.skip(1))).filter(|(a, b)| a != b);
    // The most over the ways that end in a minus and that end in a plus.
    let mut most: [Option<usize>; 2] = [None; 2];
    for s in signs {
        most = [false, true].map(|plus| {
            let (stay, turn) = (most[plus as usize], most[!plus as usize].map(|n| n + 1));
            let best = stay.max(turn).or(Some(0));
            best.filter(|_| s.is_none_or(|s| s == plus))
        });
    }
    (least.count(), most[0].max(most[1]).unwrap_or(0))
}

/// `p(x)` as `p(x + by)`.
fn shift(p: &mut [HpBounded], by: Option<&HpBounded>, prec: usize) {
    for i in 1..p.len() {
        for j in (i..p.len()).rev() {
            let up = by.map_or_else(|| p[j].clone(), |by| p[j].mul(by, prec));
            p[j - 1] = p[j - 1].add(&up, prec);
        }
    }
}

/// `x` as an interval.
pub(super) fn read(x: &Q, prec: usize) -> Option<HpBounded> {
    let [n, d] = [x.numer(), x.denom()].map(|v| HpBounded::of_bigint(v, prec));
    n.div_exact(&d, prec)
}

/// The sign of the polynomial at `x`, where the intervals tell it.
pub(super) fn sign_at(coeffs: &[HpBounded], x: &Q, prec: usize) -> Option<bool> {
    let x = read(x, prec)?;
    let (lead, rest) = coeffs.split_last()?;
    (rest.iter().rev())
        .fold(lead.clone(), |acc, c| acc.mul(&x, prec).add(c, prec))
        .sign()
}

/// Every distinct real root of `x·p(x)` where `zero` and of `p(x)` elsewhere, ascending: each
/// alone in its interval, or named where it is `0` or a point of a halving. `None` where the
/// intervals do not tell every root from the rest, a root of `p` that is not simple among them.
///
/// `p` is `coeffs`, low degree first, read at `prec` bits, and `p(0)` is not zero. `is_root` is
/// asked, exactly, of a point `p` cannot be told from zero at.
pub(super) fn isolated(
    coeffs: &[HpBounded],
    zero: bool,
    prec: usize,
    is_root: &dyn Fn(&Q) -> bool,
) -> Option<Vec<Place>> {
    let near = Near { coeffs, prec };
    let bound = near.bound()?;
    // What is still to be read, the lowest last. Zero that is a root is the end of no interval, so
    // what is about it is cleared.
    let mut ahead = if zero {
        let clear = near.clear_of_zero(&bound)?;
        vec![
            Place::Open(clear.clone(), bound.clone()),
            Place::Point(Q::zero()),
            Place::Open(-bound, -clear),
        ]
    } else {
        vec![Place::Open(-&bound, bound)]
    };
    let known = |x: &Q| sign_at(coeffs, x, prec).is_some();
    // The roots are as many as the degree, so no more intervals than that are halved at one depth
    // for a root's sake; more than so many in all are halved because the coefficients are blunt.
    let mut left = (coeffs.len() - 1) * prec;
    let mut out = vec![];
    while let Some(place) = ahead.pop() {
        let Place::Open(lo, hi) = place else {
            out.push(place);
            continue;
        };
        match near.over(&lo, &hi)? {
            (_, 0) => continue,
            (1, 1) => {
                out.push(Place::Open(lo, hi));
                continue;
            }
            _ => left = left.checked_sub(1)?,
        }
        let mid = (&lo + &hi) / BigInt::from(2);
        if known(&mid) || !is_root(&mid) {
            let cut = beside(&lo, &hi, known)?;
            ahead.push(Place::Open(cut.clone(), hi));
            ahead.push(Place::Open(lo, cut));
        } else {
            let (l, r) = near.alone(&mid, (&hi - &lo) / BigInt::from(8))?;
            ahead.push(Place::Open(r, hi));
            ahead.push(Place::Point(mid));
            ahead.push(Place::Open(lo, l));
        }
    }
    Some(out)
}

/// The middle of `(lo, hi)`, or a point off it where the middle is not `known`: a root there, or
/// nearer than the precision, leaves no sign to halve by. `None` where neither is.
pub(super) fn beside(lo: &Q, hi: &Q, known: impl Fn(&Q) -> bool) -> Option<Q> {
    let mid = (lo + hi) / BigInt::from(2);
    let off = || &mid + (hi - lo) / BigInt::from(8);
    if known(&mid) {
        return Some(mid);
    }
    Some(off()).filter(known)
}

struct Near<'a> {
    coeffs: &'a [HpBounded],
    prec: usize,
}

impl Near<'_> {
    /// The sign changes on `(lo, hi)`: of `(1 + x)ⁿ·p((hi + lo·x)/(1 + x))`.
    fn over(&self, lo: &Q, hi: &Q) -> Option<(usize, usize)> {
        let mut p = self.coeffs.to_vec();
        shift(&mut p, Some(&read(lo, self.prec)?), self.prec);
        let width = read(&(hi - lo), self.prec)?;
        let mut power = width.clone();
        for c in &mut p[1..] {
            *c = c.mul(&power, self.prec);
            power = power.mul(&width, self.prec);
        }
        p.reverse();
        shift(&mut p, None, self.prec);
        Some(changes(&signs(&p)))
    }

    /// A power of two no root is as far from zero as.
    fn bound(&self) -> Option<Q> {
        let minus = HpBounded::of_bigint(&BigInt::from(-1), self.prec);
        let mut mirrored = self.coeffs.to_vec();
        for c in mirrored.iter_mut().skip(1).step_by(2) {
            *c = c.mul(&minus, self.prec);
        }
        (0..self.prec)
            .map(|k| Q::from(BigInt::one() << k))
            .find(|b| {
                [self.coeffs, &mirrored].into_iter().all(|p| {
                    let mut p = p.to_vec();
                    read(b, self.prec).is_some_and(|b| {
                        shift(&mut p, Some(&b), self.prec);
                        changes(&signs(&p)).1 == 0
                    })
                })
            })
    }

    /// `bound` halved until `p` has no root as near zero as that.
    fn clear_of_zero(&self, bound: &Q) -> Option<Q> {
        let mut e = bound.clone();
        for _ in 0..self.prec {
            let (below, above) = (self.over(&-&e, &Q::zero())?, self.over(&Q::zero(), &e)?);
            if below.1 == 0 && above.1 == 0 {
                return Some(e);
            }
            e /= BigInt::from(2);
        }
        None
    }

    /// An interval about the root `x`, `wide` at the most to a side, that holds no other root and in
    /// which `x` is simple.
    fn alone(&self, x: &Q, mut wide: Q) -> Option<(Q, Q)> {
        for _ in 0..self.prec {
            let (l, r) = (x - &wide, x + &wide);
            if self.over(&l, &r)? == (1, 1) {
                return Some((l, r));
            }
            wide /= BigInt::from(2);
        }
        None
    }
}

fn signs(p: &[HpBounded]) -> Vec<Option<bool>> {
    p.iter().map(HpBounded::sign).collect()
}

#[cfg(test)]
#[path = "../tests/num/descartes.rs"]
mod tests;
