//! **The numbers modulo a prime**, and the primes a turn of `n` even steps is a number modulo.

use crate::memo::{Memo, recall};
use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::ToPrimitive;
use std::cell::RefCell;

/// The bits every prime has at least: each is above `2^BITS`.
pub(super) const BITS: i64 = 61;

/// The longest circle a plan is made on: a longer one has more places than are ever asked, and
/// up to here the numbers of this size one past a multiple of `n` hold primes enough.
pub(super) const WIDEST: u64 = 1 << 26;

/// Arithmetic modulo an odd prime between `2^61` and `2^62`. A number is written times `2^64`
/// (Montgomery) and may stand for its residue twice, as `a` or as `a + p`: what goes in and what
/// comes out is below `2p`.
#[derive(Clone, Copy)]
pub(super) struct Field {
    p: u64,
    /// `−1/p` modulo `2^64`.
    back: u64,
    one: u64,
    /// `2^128`: a plain integer times this is the integer as a number here.
    square: u64,
}

impl Field {
    fn new(p: u64) -> Field {
        // Each step doubles the low bits that are right; an odd number is its own inverse to three.
        let mut inverse = p;
        for _ in 0..5 {
            inverse = inverse.wrapping_mul(2u64.wrapping_sub(p.wrapping_mul(inverse)));
        }
        let wide = u128::from(p);
        let one = (1u128 << 64) % wide;
        Field {
            p,
            back: inverse.wrapping_neg(),
            one: one as u64,
            square: (one * one % wide) as u64,
        }
    }

    #[cfg(test)]
    pub(super) fn prime(&self) -> u64 {
        self.p
    }

    #[inline(always)]
    pub(super) fn mul(&self, a: u64, b: u64) -> u64 {
        let t = u128::from(a) * u128::from(b);
        let m = (t as u64).wrapping_mul(self.back);
        ((t + u128::from(m) * u128::from(self.p)) >> 64) as u64
    }

    #[inline(always)]
    pub(super) fn add(&self, a: u64, b: u64) -> u64 {
        let sum = a + b;
        sum.min(sum.wrapping_sub(2 * self.p))
    }

    #[inline(always)]
    pub(super) fn sub(&self, a: u64, b: u64) -> u64 {
        let rest = a.wrapping_sub(b);
        rest.min(rest.wrapping_add(2 * self.p))
    }

    pub(super) fn is_zero(&self, a: u64) -> bool {
        a == 0 || a == self.p
    }

    /// A number below `2p` as a number here.
    pub(super) fn small(&self, v: u64) -> u64 {
        self.mul(v, self.square)
    }

    pub(super) fn of(&self, v: &BigInt) -> u64 {
        let rest = v.mod_floor(&self.p.into()).to_u64();
        self.small(rest.expect("a remainder by a word is a word"))
    }

    pub(super) fn pow(&self, mut base: u64, mut times: u64) -> u64 {
        let mut out = self.one;
        while times > 0 {
            if times & 1 == 1 {
                out = self.mul(out, base);
            }
            base = self.mul(base, base);
            times >>= 1;
        }
        out
    }

    pub(super) fn inverse(&self, a: u64) -> u64 {
        self.pow(a, self.p - 2)
    }

    /// `base` to each of `powers`, which rise by small steps and now and then start over.
    pub(super) fn powers(&self, base: u64, powers: &[u64]) -> Vec<u64> {
        let widest = (powers.windows(2)).map(|w| w[1].saturating_sub(w[0])).max();
        let mut steps = vec![self.one];
        for k in 0..widest.unwrap_or(0) as usize {
            steps.push(self.mul(steps[k], base));
        }
        let mut last: Option<(u64, u64)> = None;
        let each = |&power: &u64| {
            let out = match last {
                Some((was, x)) if was <= power => self.mul(x, steps[(power - was) as usize]),
                _ => self.pow(base, power),
            };
            last = Some((power, out));
            out
        };
        powers.iter().map(each).collect()
    }

    /// Is `p` a prime? Miller and Rabin's test to the first twelve primes as bases, which is no
    /// guess below `3.1e23` (Sorenson and Webster, *Strong pseudoprimes to twelve prime bases*).
    fn is_of_a_prime(&self) -> bool {
        const BASES: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
        if BASES.iter().any(|q| self.p.is_multiple_of(*q)) {
            return false;
        }
        let halvings = (self.p - 1).trailing_zeros();
        BASES.iter().all(|&base| {
            let mut x = self.pow(self.small(base), (self.p - 1) >> halvings);
            if self.is_zero(self.sub(x, self.one)) {
                return true;
            }
            (0..halvings).any(|_| {
                let last = self.is_zero(self.add(x, self.one));
                x = self.mul(x, x);
                last
            })
        })
    }
}

/// The different primes that divide `n`.
fn primes_in(mut n: u64) -> Vec<u64> {
    let mut out = vec![];
    for q in 2.. {
        if q * q > n {
            break;
        }
        if n.is_multiple_of(q) {
            out.push(q);
            while n.is_multiple_of(q) {
                n /= q;
            }
        }
    }
    if n > 1 {
        out.push(n);
    }
    out
}

/// **The circle of `n` even steps**, whose places that no shorter circle has are the conjugates of
/// one turn of it.
#[derive(Clone)]
pub(super) struct Circle {
    pub(super) n: u64,
    /// The primes that divide `n`.
    primes: Vec<u64>,
}

/// A prime one past a multiple of `n`, and a number there of order `n`.
#[derive(Clone, Copy)]
pub(super) struct Split {
    /// The prime is this many times `n`, and one.
    k: u64,
    pub(super) field: Field,
    pub(super) step: u64,
}

impl Circle {
    pub(super) fn of(n: u64) -> Circle {
        Circle {
            n,
            primes: primes_in(n),
        }
    }

    /// One of each pair of conjugates: a place and the one across are read by one real number.
    pub(super) fn half(&self) -> u64 {
        let all = (self.primes.iter()).fold(self.n, |all, q| all / q * (q - 1));
        (all / 2).max(1)
    }

    /// The places of the near half, [`Circle::half`] of them.
    pub(super) fn places(&self) -> impl Iterator<Item = u64> + Clone {
        let fresh = |j: &u64| self.primes.iter().all(|q| !j.is_multiple_of(q));
        (1..).filter(fresh).take(self.half() as usize)
    }

    /// Primes one past a multiple of `n`, each below the one before it.
    pub(super) fn splits(&self) -> impl Iterator<Item = Split> {
        thread_local! {
            static SPLITS: RefCell<Memo<(u64, u64), Split>> = RefCell::default();
        }
        let n = self.n;
        let next = move |k| recall(&SPLITS, (n, k), |&(n, k)| Circle::of(n).split_below(k));
        std::iter::successors(Some(next((1 << 62) / n)), move |s| Some(next(s.k)))
    }

    fn split_below(&self, k: u64) -> Split {
        let n = self.n;
        let odd = (1..k).rev().filter(|k| (k * n).is_multiple_of(2));
        let (k, field) = (odd.map(|k| (k, Field::new(k * n + 1))))
            .find(|(_, field)| field.is_of_a_prime())
            .expect("a prime one past a multiple");
        assert!(field.p >> BITS == 1, "a prime of its bits");
        // Of order n and no less: not one at n/q for any prime q of n.
        let whole = |w: &u64| {
            let at = |q| field.sub(field.pow(*w, n / q), field.one);
            self.primes.iter().all(|q| !field.is_zero(at(q)))
        };
        let step = (2..)
            .map(|g| field.pow(field.small(g), (field.p - 1) / n))
            .find(whole)
            .expect("a prime's numbers are the powers of one");
        Split { k, field, step }
    }
}

#[cfg(test)]
#[path = "../../tests/num/field.rs"]
mod tests;
