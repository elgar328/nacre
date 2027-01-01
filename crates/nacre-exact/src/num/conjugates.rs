//! **A zero at a root, told by the root's conjugates** — for the integers that suppose
//! ([`Ring::SUPPOSES`]), in place of the remainder sequence ([`super::roots::sign_at_root`]).
//!
//! An element over a root storey is `h(y)`, `y` a root of a monic polynomial of degree `d` over the
//! storeys below. Multiplying by `h(y)` is a `d × d` matrix over those storeys, and its
//! characteristic polynomial `χ(t) = Π (t − h(yᵢ))`, `yᵢ` every root of the monic polynomial, is
//! zero at `h(y)`. Where the lowest `m` coefficients of `χ` are zero, `χ(t) = tᵐ·g(t)`; and where
//! `g(h(y))` is not zero, `h(y)` is. The first is asked of the storeys below like any other zero and
//! the second is a sign other than zero, which an interval tells. Nothing is asked of the polynomial: it may
//! have factors, repeated ones too.
//!
//! Each coefficient of `χ` has degree `d` at most in `h`, where a remainder sequence multiplies what it
//! holds by itself at each step. Points and primes are what a proof costs, and they follow that size.

use super::ring::Ring;
use super::roots::{GUARD, RootStorey};
use super::tower::{El, RUNGS, Storeys, add, mul_in, near, neg, sign_of, sub};
use crate::{HpBounded, Orient};
use core::borrow::Borrow;

/// Is `x`, an element that tops out in the root storey `r`, zero? `false` is no answer.
pub(super) fn is_nought<S, X>(s: &S, r: &RootStorey<S::N>, x: &[X]) -> bool
where
    S: Storeys,
    X: Borrow<S::N>,
{
    let chi = characteristic(s, &multiplication(s, r, x));
    let zeros = (chi.iter()).take_while(|c| sign_of(s, c) == Orient::Zero);
    let rest = &chi[zeros.count()..];
    if rest.len() == chi.len() {
        return false;
    }
    if rest.len() == 1 {
        return true;
    }
    let apart = |rung| {
        let (at, prec) = (near(s, x, rung)?, RUNGS[rung] + GUARD);
        let (lead, lower) = rest.split_last()?;
        let mut sum: HpBounded = near(s, lead, rung)?;
        for c in lower.iter().rev() {
            sum = sum.mul(&at, prec).add(&near(s, c, rung)?, prec);
        }
        sum.sign()
    };
    S::N::told(|| (0..RUNGS.len()).find_map(apart)).is_some()
}

/// The matrix that multiplies by `x`: row `i` is `x·yⁱ` as a polynomial in the generator `y`.
fn multiplication<S, X>(s: &S, r: &RootStorey<S::N>, x: &[X]) -> Vec<Vec<El<S::N>>>
where
    S: Storeys,
    X: Borrow<S::N>,
{
    let d = r.monic.len();
    let coefficient = |c: &[X]| c.iter().map(|v| v.borrow().clone()).collect();
    let mut rows: Vec<Vec<El<S::N>>> = vec![x.chunks(x.len() / d).map(coefficient).collect()];
    // yᵈ = −Σ monic[i]·yⁱ.
    for _ in 1..d {
        let Some((top, low)) = rows.last().and_then(|row| row.split_last()) else {
            break;
        };
        let shifted = core::iter::once(vec![S::N::nought()]).chain(low.iter().cloned());
        let reduced = shifted.zip(&r.monic);
        let next = reduced.map(|(c, m)| sub(&c, &mul_in(s, top, m))).collect();
        rows.push(next);
    }
    rows
}

/// **The characteristic polynomial of a matrix**, low degree first and monic, without a division
/// (Berkowitz, *On computing the determinant in small parallel time using a small number of
/// processors*, 1984): each leading square's is a Toeplitz matrix times the one before it.
fn characteristic<S: Storeys>(s: &S, a: &[Vec<El<S::N>>]) -> Vec<El<S::N>> {
    let dot = |x: &[El<S::N>], y: &[El<S::N>]| {
        (x.iter().zip(y)).fold(vec![S::N::nought()], |sum, (x, y)| {
            add(&sum, &mul_in(s, x, y))
        })
    };
    // High degree first, which is how the Toeplitz matrix is written.
    let mut chi = vec![vec![S::N::unit()]];
    for (n, row) in a.iter().enumerate() {
        // The square before this one is bordered by `row` and `column`.
        let mut column: Vec<El<S::N>> = a[..n].iter().map(|above| above[n].clone()).collect();
        let mut toeplitz = vec![vec![S::N::unit()], neg(&row[n])];
        for k in 0..n {
            if k > 0 {
                let square = a[..n].iter();
                column = square.map(|above| dot(&above[..n], &column)).collect();
            }
            toeplitz.push(neg(&dot(&row[..n], &column)));
        }
        // Coefficient `i` is `Σ toeplitz[i − j]·chi[j]`; the last has no `j = i`.
        let coefficient = |i: usize| {
            let from = (i + 1).saturating_sub(chi.len());
            let down: Vec<_> = toeplitz[from..=i].iter().rev().cloned().collect();
            dot(&down, &chi)
        };
        chi = (0..toeplitz.len()).map(coefficient).collect();
    }
    chi.reverse();
    chi
}

#[cfg(test)]
#[path = "../tests/num/conjugates.rs"]
mod tests;
