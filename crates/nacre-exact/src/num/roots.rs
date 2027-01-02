//! **The real roots of a polynomial over a tower** — counted, isolated, narrowed, and the sign of
//! an element at one of them. Every decision (is this leading coefficient zero, what is this
//! value's sign) is the tower's own exact sign one storey down.
//!
//! A polynomial is its coefficients, low degree first, each an element of the tower. The
//! machinery is the signed remainder sequence (Sturm, and Tarski's query for the sign of a second
//! polynomial at a root):
//!
//! - the sequence of `P, P′` counts, between two points that are not roots, the *distinct* real
//!   roots of `P` — the difference of the sign variations at the two points, whatever the roots'
//!   multiplicities;
//! - the sequence of `P, rem(P′·h, P)` gives, over an interval holding one root `α` of `P`, the
//!   sign of `h(α)` as the same difference.
//!
//! **A remainder is a pseudo-remainder with its sign kept.** The coefficients are elements of a
//! ring, not a field, so a division step multiplies the dividend by the divisor's leading
//! coefficient instead of dividing by it; a negative leading coefficient flips the sign once per
//! step, and the result is corrected to a *positive* multiple of the true remainder — all a sign
//! variation reads. The integer content is divided out at each step, which bounds nothing in
//! theory and most of the growth in practice.
//!
//! **Narrowing for good reads counts, not the polynomial's sign.** Which half of an interval holds
//! the root is the Sturm count of each half: a polynomial does not change sign across a root of even
//! multiplicity (`(x² − 2)²`). Before that a reader of the value narrows by the sign of the
//! polynomial read as intervals ([`near_root`]), which costs far less and finds nothing at such a root.
//!
//! **Where a coefficient is no rational leaf, the roots are told apart by intervals first**
//! ([`super::descartes`]), and the polynomial is not written out for it: over a tower the sequence is
//! what a root costs, and writing the coefficients out comes next. Over whole numbers the sequence
//! is cheap, and it is asked at once. What intervals do not tell apart is a root of higher
//! multiplicity, or a pair nearer each other than the intervals are narrow, and the sequence says
//! which.
//!
//! **A repeated root is stated by a polynomial it is a simple root of** (`Rooted::factors`). That is for
//! whoever reads the number after: an interval polynomial has one sign beside a root of even
//! multiplicity, so nothing but the counts would narrow the root, and every question about it, one
//! whose answer is not zero too, would be asked of them.

use super::compile::Compiler;
use super::descartes;
use super::realize::near_value;
use super::ring::Ring;
use super::tower::{El, RUNGS, Storeys, Tower, add, mul_in, neg, sign_of, sub};
use super::{Node, NumDef, Statement};
use crate::memo::{Memo, recall};
use crate::turn::Int;
use crate::{HpBounded, Mag, Orient};
use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::Ratio;
use num_traits::{One, Signed, Zero};
use std::cell::RefCell;

pub(crate) type Q = Ratio<BigInt>;

/// A polynomial over a tower: coefficients low degree first, the leading one not zero in value.
pub(crate) type Poly<N = BigInt> = Vec<El<N>>;

/// **A storey whose generator is a real root.** With `poly = Σ Bᵢxⁱ`, `Bₙ > 0`, the generator is
/// `y = Bₙ·x` for `x` the one root of `poly` in the open interval `at` — a root of the monic
/// `yⁿ + Σ monic[i]·yⁱ`, and its `index`-th distinct real root ascending. `(monic, index)` is
/// what the generator *is*; `poly` and `at` are how its sign questions are asked.
pub(crate) struct RootStorey<N: Ring> {
    pub(super) monic: Poly<N>,
    pub(super) index: usize,
    pub(super) poly: Poly<N>,
    pub(super) at: (Q, Q),
}

/// Where a root was found: at a rational, or alone in an open interval whose ends are not roots.
pub(super) enum Place {
    Point(Q),
    Open(Q, Q),
}

fn scale<N: Ring>(x: &[N], c: &BigInt) -> El<N> {
    x.iter().map(|v| v.scaled(c)).collect()
}

fn pneg<N: Ring>(p: &[El<N>]) -> Poly<N> {
    p.iter().map(|c| neg(c)).collect()
}

/// `p` without the leading coefficients whose *value* is zero.
pub(super) fn ptrim<S: Storeys>(s: &S, mut p: Poly<S::N>) -> Poly<S::N> {
    while p.last().is_some_and(|c| sign_of(s, c) == Orient::Zero) {
        p.pop();
    }
    p
}

/// `p` divided by the greatest integer that divides every coefficient of every element.
pub(super) fn pprim<N: Ring>(mut p: Poly<N>) -> Poly<N> {
    let mut g = BigInt::zero();
    for v in p.iter().flatten() {
        g = v.common(&g);
        if g.is_one() {
            return p;
        }
    }
    if g > BigInt::one() {
        for v in p.iter_mut().flatten() {
            v.shrink(&g);
        }
    }
    p
}

pub(super) fn derivative<N: Ring>(p: &[El<N>]) -> Poly<N> {
    p.iter()
        .enumerate()
        .skip(1)
        .map(|(i, c)| scale(c, &BigInt::from(i)))
        .collect()
}

fn pmul<S: Storeys>(s: &S, a: &[El<S::N>], b: &[El<S::N>]) -> Poly<S::N> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![vec![S::N::nought()]; a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] = add(&out[i + j], &mul_in(s, x, y));
        }
    }
    out
}

/// A positive multiple of the remainder of `a` by `b`, whose leading value is not zero.
fn signed_rem<S: Storeys>(s: &S, mut a: Poly<S::N>, b: &[El<S::N>]) -> Poly<S::N> {
    let Some((lead, tail)) = b.split_last() else {
        return a;
    };
    let lead_negative = sign_of(s, lead) == Orient::Negative;
    let mut flipped = false;
    while a.len() >= b.len() {
        let Some(top) = a.pop() else { break };
        if top.iter().all(Ring::is_nought) {
            continue;
        }
        // a := lead·a − top·x^shift·b, which cancels the term just taken off.
        for c in a.iter_mut() {
            *c = mul_in(s, lead, c);
        }
        let shift = a.len() - tail.len();
        for (i, bc) in tail.iter().enumerate() {
            a[shift + i] = sub(&a[shift + i], &mul_in(s, &top, bc));
        }
        flipped = !flipped;
        a = pprim(a);
    }
    if lead_negative && flipped {
        a = pneg(&a);
    }
    ptrim(s, a)
}

/// The signed remainder sequence of `s0`, `s1`, each member a positive multiple of the true one.
/// Both have leading values that are not zero.
pub(super) fn sturm<S: Storeys>(s: &S, s0: Poly<S::N>, s1: Poly<S::N>) -> Vec<Poly<S::N>> {
    let mut seq = vec![pprim(s0), pprim(s1)];
    loop {
        let n = seq.len();
        if seq[n - 1].is_empty() {
            seq.pop();
            return seq;
        }
        let r = signed_rem(s, seq[n - 2].clone(), &seq[n - 1]);
        seq.push(pneg(&r));
    }
}

/// The sign of `p` at the rational `x`.
fn sign_at<S: Storeys>(s: &S, p: &[El<S::N>], x: &Q) -> Orient {
    let Some((lead, rest)) = p.split_last() else {
        return Orient::Zero;
    };
    // Horner on `denom^deg · p(numer/denom)`; the denominator is positive.
    let (n, d) = (x.numer(), x.denom());
    let mut acc = lead.clone();
    let mut dpow = BigInt::one();
    for c in rest.iter().rev() {
        dpow *= d;
        acc = add(&scale(&acc, n), &scale(c, &dpow));
    }
    sign_of(s, &acc)
}

fn changes(signs: impl Iterator<Item = Orient>) -> usize {
    let (mut prev, mut v) = (Orient::Zero, 0);
    for sg in signs {
        if sg != Orient::Zero {
            if prev != Orient::Zero && sg != prev {
                v += 1;
            }
            prev = sg;
        }
    }
    v
}

fn variations<S: Storeys>(s: &S, seq: &[Poly<S::N>], x: &Q) -> usize {
    changes(seq.iter().map(|p| sign_at(s, p, x)))
}

/// The sign variations of the sequence at `+∞` (`plus`) or `−∞`.
fn variations_inf<S: Storeys>(s: &S, seq: &[Poly<S::N>], plus: bool) -> usize {
    changes(seq.iter().map(|p| {
        let lead = p.last().map_or(Orient::Zero, |c| sign_of(s, c));
        if !plus && p.len() % 2 == 0 {
            -lead
        } else {
            lead
        }
    }))
}

/// **The sign of `h(y)` at a root storey's generator** — `h`'s coefficients are elements of the
/// storeys below, low degree first. Tarski's query, asked in the storey's `x`: `h(y) = h(Bₙ·x)`.
pub(super) fn sign_at_root<S: Storeys>(s: &S, r: &RootStorey<S::N>, h: Poly<S::N>) -> Orient {
    let h = ptrim(s, h);
    // No coefficient left is the zero polynomial; one is an element of the storeys below. (The
    // trim is a shortcut to those two: a leading coefficient that is zero in value is a term the
    // remainder below carries and drops by value.)
    let (Some(lead), Some(constant)) = (r.poly.last(), h.first()) else {
        return Orient::Zero;
    };
    if h.len() == 1 {
        return sign_of(s, constant);
    }
    let mut pw = vec![S::N::unit()];
    let mut hx = Vec::with_capacity(h.len());
    for c in &h {
        hx.push(mul_in(s, c, &pw));
        pw = mul_in(s, &pw, lead);
    }
    let s1 = signed_rem(s, pmul(s, &derivative(&r.poly), &hx), &r.poly);
    if s1.is_empty() {
        return Orient::Zero;
    }
    let seq = sturm(s, r.poly.clone(), s1);
    let (lo, hi) = (variations(s, &seq, &r.at.0), variations(s, &seq, &r.at.1));
    Orient::from(lo.cmp(&hi))
}

fn pow2(e: i64) -> Q {
    let p = BigInt::one() << e.unsigned_abs();
    if e >= 0 {
        Q::from_integer(p)
    } else {
        Q::new(BigInt::one(), p)
    }
}

/// **A polynomial and its root-counting sequence over a tower** — what isolating and narrowing
/// one of its roots asks.
pub(super) struct Rooted<'a, S: Storeys> {
    s: &'a S,
    poly: &'a [El<S::N>],
    seq: Vec<Poly<S::N>>,
    /// How many counts were asked.
    #[cfg(test)]
    asked: core::cell::Cell<usize>,
}

impl<'a, S: Storeys> Rooted<'a, S> {
    /// `poly` has degree one at least and a leading value that is not zero.
    pub(super) fn new(s: &'a S, poly: &'a [El<S::N>]) -> Self {
        #[cfg(test)]
        tests::SEQUENCES.set(tests::SEQUENCES.get() + 1);
        let seq = sturm(s, poly.to_vec(), derivative(poly));
        Rooted {
            s,
            poly,
            seq,
            #[cfg(test)]
            asked: core::cell::Cell::new(0),
        }
    }

    fn is_root(&self, x: &Q) -> bool {
        sign_at(self.s, self.poly, x) == Orient::Zero
    }

    fn var(&self, x: &Q) -> usize {
        variations(self.s, &self.seq, x)
    }

    /// The distinct roots in `(lo, hi)`, neither end a root.
    fn count(&self, lo: &Q, hi: &Q) -> usize {
        #[cfg(test)]
        self.asked.set(self.asked.get() + 1);
        self.var(lo).saturating_sub(self.var(hi))
    }

    /// **The polynomial as factors whose roots are simple** — for each multiplicity the monic
    /// polynomial of the roots that have it, those with no root at all left out. `None` where every
    /// root, a complex one too, is simple. `coeffs` states the polynomial. A quartic with a repeated root falls
    /// into factors of degree two at most, so its roots are quotients and radicals.
    fn factors(&self, coeffs: &[NumDef]) -> Option<Vec<Vec<NumDef>>> {
        if self.seq.last()?.len() == 1 {
            return None;
        }
        let p = monic(coeffs[..self.poly.len()].to_vec())?;
        let slope = (1..).zip(&p[1..]).map(|(i, c)| leaf(i).mul(c)).collect();
        // `held` has each root one time fewer than `p`. It is the last member of the sequence, whose
        // members' degrees are known: no coefficient is asked again whether it is zero.
        let (mut before, mut held) = (p.clone(), monic(slope)?);
        for member in &self.seq[2..] {
            let mut rest = divided(before, &held).1;
            rest.truncate(member.len());
            (before, held) = (held, monic(rest)?);
        }
        // `once` has each root once.
        let mut once = divided(p, &held).0;
        let mut out = vec![];
        while once.len() > 1 {
            // Every root of `held` is one of `once`.
            let more = match (once.len(), held.len()) {
                (2, 2..) => once.clone(),
                (_, 1 | 2) => held.clone(),
                _ => common(once.clone(), held.clone()),
            };
            let done = divided(once, &more).0;
            if done.len() > 1 {
                out.push(done);
            }
            held = divided(held, &more).0;
            once = more;
        }
        Some(out)
    }

    /// How many distinct real roots there are.
    pub(super) fn total(&self) -> usize {
        variations_inf(self.s, &self.seq, false)
            .saturating_sub(variations_inf(self.s, &self.seq, true))
    }

    /// **The `index`-th distinct real root, ascending from 0** — `None` when there are fewer.
    pub(super) fn isolate(&self, index: usize) -> Option<Place> {
        let total = self.total();
        if index >= total {
            return None;
        }
        // A bound that holds every root strictly inside.
        let mut b = Q::one();
        while self.is_root(&b) || self.is_root(&-&b) || self.count(&-&b, &b) != total {
            b *= BigInt::from(2);
        }
        // `below` roots lie under `lo`, and the one sought lies in `(lo, hi)`.
        let (mut lo, mut hi, mut below) = (-&b, b, 0usize);
        let mut at_lo = self.var(&lo);
        loop {
            if at_lo.saturating_sub(self.var(&hi)) == 1 {
                return Some(Place::Open(lo, hi));
            }
            let c = (&lo + &hi) / BigInt::from(2);
            if self.is_root(&c) {
                // The midpoint is a root: fence it off, and it is the answer or a divider.
                let mut e = (&hi - &lo) / BigInt::from(4);
                let (l, r) = loop {
                    let (l, r) = (&c - &e, &c + &e);
                    if !self.is_root(&l) && !self.is_root(&r) && self.count(&l, &r) == 1 {
                        break (l, r);
                    }
                    e /= BigInt::from(2);
                };
                let left = at_lo.saturating_sub(self.var(&l));
                if below + left == index {
                    return Some(Place::Point(c));
                }
                if index < below + left {
                    hi = l;
                } else {
                    below += left + 1;
                    at_lo = self.var(&r);
                    lo = r;
                }
                continue;
            }
            let at_c = self.var(&c);
            let left = at_lo.saturating_sub(at_c);
            if index < below + left {
                hi = c;
            } else {
                below += left;
                lo = c;
                at_lo = at_c;
            }
        }
    }

    /// The half of `(lo, hi)` that holds its one root, or the midpoint when that is the root.
    pub(super) fn halve(&self, lo: Q, hi: Q) -> Place {
        let c = (&lo + &hi) / BigInt::from(2);
        if self.is_root(&c) {
            Place::Point(c)
        } else if self.count(&lo, &c) == 1 {
            Place::Open(lo, c)
        } else {
            Place::Open(c, hi)
        }
    }

    /// **The root of `(lo, hi)` as a rational, when it is one** — for a polynomial whose
    /// coefficients are integers (elements of no storey). With leading coefficient `A > 0`,
    /// `A·x` is a root of a monic integer polynomial, so a rational root is `k/A` for an integer
    /// `k`: the interval is narrowed until `(A·lo, A·hi)` holds one integer at most, and that one
    /// is tried. Otherwise the interval as far as it was narrowed.
    pub(super) fn rational(&self, mut lo: Q, mut hi: Q) -> Place {
        let lead = self.poly.last().and_then(|c| c.first());
        let Some(lead) = lead.and_then(Ring::whole) else {
            return Place::Open(lo, hi);
        };
        loop {
            let k0 = (&lo * lead).floor().to_integer() + 1;
            let k1 = (&hi * lead).ceil().to_integer() - 1;
            if k0 > k1 {
                return Place::Open(lo, hi);
            }
            if k0 == k1 {
                let q = Q::new(k0, lead.clone());
                return if self.is_root(&q) {
                    Place::Point(q)
                } else {
                    Place::Open(lo, hi)
                };
            }
            match self.halve(lo, hi) {
                Place::Open(l, h) => (lo, hi) = (l, h),
                point => return point,
            }
        }
    }

    /// **The root of `(lo, hi)` between two adjacent powers of two** — an interval of one sign
    /// with `|far end| ≤ 2·|near end|`, or the power of two the root is. `None` when the root's
    /// magnitude is below `2^-cap`. The root is not zero.
    ///
    /// The question `|x| < 2ᵉ` is monotone in `e`; it is doubled out from `e = 0` until its
    /// answer changes and bisected between, so the count is `O(log |log₂|x||)` whatever the
    /// interval's width — where halving the interval would take as many steps as the root has
    /// leading zeros.
    pub(super) fn binade(&self, lo: &Q, hi: &Q, cap: i64) -> Option<Place> {
        let zero = Q::zero();
        let (mut lo, mut hi) = (lo.clone(), hi.clone());
        if lo < zero && zero < hi {
            if self.count(&lo, &zero) == 1 {
                hi = zero.clone();
            } else {
                lo = zero.clone();
            }
        }
        let negative = hi <= zero;
        // The magnitude lies in `(a, b)`, `a ≥ 0`.
        let (a, b) = if negative { (-&hi, -&lo) } else { (lo, hi) };
        // Is `|x| < 2ᵉ`? `Err` ends the search: the exponent whose power of two is the root.
        let below = |e: i64| -> Result<bool, Option<i64>> {
            let c = pow2(e);
            if c <= a {
                return Ok(false);
            }
            if c >= b {
                return Ok(true);
            }
            let at = if negative { -c } else { c };
            if self.is_root(&at) {
                return Err(Some(e));
            }
            Ok(if negative {
                self.count(&at, &-&a) == 1
            } else {
                self.count(&a, &at) == 1
            })
        };
        // `|x| ≥ 2^bot` and `|x| < 2^top`, closed in to adjacent exponents.
        let run = || -> Result<(i64, i64), Option<i64>> {
            let (mut bot, mut top);
            if below(0)? {
                (top, bot) = (0, -1);
                while below(bot)? {
                    top = bot;
                    bot *= 2;
                    if -top >= cap {
                        return Err(None);
                    }
                }
            } else {
                (bot, top) = (0, 1);
                while !below(top)? {
                    bot = top;
                    top *= 2;
                }
            }
            while top - bot > 1 {
                let m = bot + (top - bot) / 2;
                if below(m)? {
                    top = m;
                } else {
                    bot = m;
                }
            }
            Ok((bot, top))
        };
        let (bot, top) = match run() {
            Ok(v) => v,
            Err(hit) => {
                return hit.map(|e| Place::Point(if negative { -pow2(e) } else { pow2(e) }));
            }
        };
        if -bot > cap {
            return None;
        }
        let (a, b) = (a.max(pow2(bot)), b.min(pow2(top)));
        Some(if negative {
            Place::Open(-b, -a)
        } else {
            Place::Open(a, b)
        })
    }
}

/// **A stated polynomial compiled over its own tower** — `Σ coeffs[i]·xⁱ` with the coefficients'
/// generators as the storeys, ready to count and narrow its roots.
pub(super) struct Stated<N: Ring> {
    compiler: Compiler<N>,
    poly: Poly<N>,
}

impl<N: Ring> Stated<N> {
    pub(super) fn new(coeffs: &[NumDef]) -> Self {
        let mut compiler = Compiler::default();
        let poly = compiler.poly(coeffs);
        Stated { compiler, poly }
    }

    /// The degree of the polynomial's *value* — `None` for the zero polynomial.
    pub(super) fn degree(&self) -> Option<usize> {
        self.poly.len().checked_sub(1)
    }

    /// The root-counting view; the degree is one at least.
    pub(super) fn rooted(&self) -> Rooted<'_, Tower<N>> {
        Rooted::new(&self.compiler.tower, &self.poly)
    }

    /// The `index`-th of the distinct real roots told apart by counting, for a degree of three at
    /// least. `rational` says whether every coefficient is a rational leaf.
    fn counted(
        &self,
        rooted: &Rooted<'_, Tower<N>>,
        index: usize,
        rational: bool,
    ) -> Option<Place> {
        let (lo, hi) = match rooted.isolate(index)? {
            Place::Open(lo, hi) => (lo, hi),
            point => return Some(point),
        };
        // An interval with one root does not have to be halved onto zero to hold it.
        let zero = || self.compiler.tower.sign(&self.poly[0]) == Orient::Zero;
        Some(if lo.is_negative() && hi.is_positive() && zero() {
            Place::Point(Q::zero())
        } else if rational {
            rooted.rational(lo, hi)
        } else {
            Place::Open(lo, hi)
        })
    }

    /// [`NumDef::root_of`] over these integers.
    fn root(coeffs: &[NumDef], index: usize) -> Option<NumDef> {
        let stated = Self::new(coeffs);
        let degree = stated.degree()?;
        match low_roots(coeffs, degree) {
            Some(all) => all.into_iter().nth(index),
            None => stated.stated(coeffs, Some(index)).pop(),
        }
    }

    /// [`NumDef::real_roots`] over these integers.
    fn roots(coeffs: &[NumDef]) -> Vec<NumDef> {
        let stated = Self::new(coeffs);
        let low =
            (stated.degree()).map_or_else(|| Some(vec![]), |degree| low_roots(coeffs, degree));
        low.unwrap_or_else(|| stated.stated(coeffs, None))
    }

    /// The distinct real roots ascending of a polynomial of degree three at least — all of them, or
    /// the one at `index` — each as the leaf it shows itself to be or as the root's statement.
    fn stated(&self, coeffs: &[NumDef], index: Option<usize>) -> Vec<NumDef> {
        /// Each with its place in the list: all of them, or the one at `index`.
        fn some<T>(all: Vec<T>, index: Option<usize>) -> impl Iterator<Item = (usize, T)> {
            let asked = move |k: &usize| index.is_none_or(|index| index == *k);
            all.into_iter().enumerate().filter(move |(k, _)| asked(k))
        }
        let rooted = self.rooted();
        if let Some(factors) = rooted.factors(coeffs) {
            let roots = |f: &Vec<_>| NumDef::real_roots_uncached(f);
            let mut all: Vec<NumDef> = factors.iter().flat_map(roots).collect();
            all.sort_by(NumDef::cmp_value);
            return some(all, index).map(|(_, x)| x).collect();
        }
        let rational = coeffs.iter().all(|c| c.as_rat().is_some());
        some((0..rooted.total()).collect(), index)
            .filter_map(|(k, _)| Some(state(coeffs, k, self.counted(&rooted, k, rational)?)))
            .collect()
    }
}

/// The `index`-th root of a polynomial of degree three at least, found at this place.
fn state(coeffs: &[NumDef], index: usize, place: Place) -> NumDef {
    match place {
        Place::Point(q) => NumDef::rat(crate::BigRat(q)),
        Place::Open(lo, hi) => NumDef::node(Node::Root {
            coeffs: coeffs.into(),
            index,
            at: (crate::BigRat(lo), crate::BigRat(hi)),
        }),
    }
}

/// **The distinct real roots ascending, told apart with nothing written out**
/// ([`descartes::isolated`]): a coefficient is read as its interval, and whether a point is a root
/// is the sign of a statement. The last of `coeffs` is not zero in value, nor are the first two both.
///
/// One precision and no second: what the first does not tell is nearly always a root of higher
/// multiplicity, which no precision tells.
fn near_places(coeffs: &[NumDef]) -> Option<Vec<Place>> {
    let prec = RUNGS[0] + GUARD;
    let low = coeffs.iter().position(|c| c.sign() != Orient::Zero)?;
    let coeffs = &coeffs[low..];
    let near = coeffs.iter().map(|c| near_value(c, prec));
    let near: Vec<HpBounded> = near.collect::<Option<_>>()?;
    let is_root = |x: &Q| {
        let x = NumDef::rat(crate::BigRat(x.clone()));
        let at = coeffs.iter().rfold(leaf(0), |acc, c| acc.mul(&x).add(c));
        at.sign() == Orient::Zero
    };
    descartes::isolated(&near, low > 0, prec, &is_root)
}

fn leaf(v: i64) -> NumDef {
    NumDef::rat(crate::BigRat(Q::from_integer(v.into())))
}

/// `p` divided by its leading coefficient. `None` where that is zero, or there is none.
fn monic(mut p: Vec<NumDef>) -> Option<Vec<NumDef>> {
    let lead = p.pop()?;
    let mut p: Vec<NumDef> = p.iter().map(|c| c.div(&lead)).collect::<Option<_>>()?;
    p.push(leaf(1));
    Some(p)
}

/// The quotient and the remainder of `a` by the monic `b`, no coefficient asked whether it is zero.
fn divided(mut a: Vec<NumDef>, b: &[NumDef]) -> (Vec<NumDef>, Vec<NumDef>) {
    let mut quotient = vec![];
    while a.len() >= b.len()
        && let Some(top) = a.pop()
    {
        let shift = a.len() + 1 - b.len();
        for (i, c) in b[..b.len() - 1].iter().enumerate() {
            a[shift + i] = a[shift + i].sub(&top.mul(c));
        }
        quotient.push(top);
    }
    quotient.reverse();
    (quotient, a)
}

/// The monic greatest common divisor of two monic polynomials.
fn common(a: Vec<NumDef>, b: Vec<NumDef>) -> Vec<NumDef> {
    let mut rest = divided(a, &b).1;
    while rest.last().is_some_and(|c| c.sign() == Orient::Zero) {
        rest.pop();
    }
    match monic(rest) {
        Some(rest) => common(b, rest),
        None => b,
    }
}

/// The bits past those a root is narrowed to that its polynomial's coefficients are read at.
pub(super) const GUARD: usize = 64;

/// **The one root in `at` of a polynomial read as intervals**, as an interval `2^-prec` of its own
/// size wide — or `None`: an interval polynomial has no sign to narrow by beside a root of even
/// multiplicity, or where it is flatter than its coefficients are narrow. That `at` holds one root is
/// the caller's to know: one that is that narrow already is the answer, and the polynomial is not
/// asked. No exact arithmetic is asked for.
///
/// The narrowing is quadratic (Abbott's interval refinement): each step that finds the root where
/// the chord points looks for twice as many bits, and the signs on either side of it, not the chord,
/// are what says it is there.
pub(super) fn near_root(coeffs: &[HpBounded], at: &(Q, Q), prec: usize) -> Option<HpBounded> {
    let (near, narrow) = nearest_to_root(coeffs, at, prec)?;
    narrow.then_some(near)
}

/// The same root as narrowly as the coefficients tell it, and whether that is as narrowly as
/// [`near_root`] does: one among them that is itself a root is no narrower than what is asked of this
/// one.
pub(super) fn nearest_to_root(
    coeffs: &[HpBounded],
    at: &(Q, Q),
    prec: usize,
) -> Option<(HpBounded, bool)> {
    let within = prec + GUARD;
    // A point is an integer over `den·2ᵉ`. The polynomial is asked at `den` times it, with
    // `denⁿ⁻ⁱ` in its coefficients: the signs and the ratios are the same and no point is rounded.
    let den = at.0.denom().lcm(at.1.denom());
    let stand = HpBounded::of_bigint(&den, within);
    let mut power = HpBounded::of_bigint(&BigInt::one(), within);
    let mut scaled = vec![];
    for c in coeffs.iter().rev() {
        scaled.push(c.mul(&power, within));
        power = power.mul(&stand, within);
    }
    let (lead, rest) = scaled.split_first()?;
    let value = |x: &BigInt, e: usize| {
        #[cfg(test)]
        super::ASKED.set(super::ASKED.get() + 1);
        let x = halved(x, e, within)?;
        let sum = |acc: HpBounded, c: &HpBounded| acc.mul(&x, within).add(c, within);
        Some(rest.iter().fold(lead.clone(), sum))
    };
    let over = |x: &Q| x.numer() * (&den / x.denom());
    let (mut e, mut lo, mut hi) = (0, over(&at.0), over(&at.1));
    let hold = |lo: &BigInt, hi: &BigInt, e: usize| {
        let read = |x: &BigInt| halved(x, e, within)?.div_exact(&stand, within);
        let (v, w) = (read(lo)?, read(&(hi - lo))?);
        let error = v.error.plus(Mag::above(&w.value)).plus(w.error);
        Some(HpBounded::new(v.value, error))
    };
    // How many bits an interval is wider than is asked for, where it leaves zero out.
    let excess = |lo: &BigInt, hi: &BigInt| {
        let near = (lo.is_positive() || hi.is_negative()).then(|| lo.abs().min(hi.abs()))?;
        let width = hi - lo;
        let bits = (width.bits() + prec as u64 + 1).saturating_sub(near.bits());
        Some(if width << prec <= near {
            0
        } else {
            bits.max(1) as usize
        })
    };
    // The interval holds the root and no other, so one as narrow as is asked for is the answer: no
    // sign is asked at ends the coefficients may not tell from the root.
    if excess(&lo, &hi) == Some(0) {
        return Some((hold(&lo, &hi, e)?, true));
    }
    let (mut at_lo, mut at_hi) = (value(&lo, e)?, value(&hi, e)?);
    let below = at_lo.sign()?;
    if at_hi.sign()? == below {
        return None;
    }
    let wide = (&hi - &lo).bits() as usize;
    let mut k = 2;
    let narrow = loop {
        let width = &hi - &lo;
        let left = excess(&lo, &hi);
        // A root this many bits narrower does not reach is left to the exact counts.
        if left == Some(0) || wide + e >= width.bits() as usize + 4 * prec {
            break left == Some(0);
        }
        // The interval is cut in `2ᵏ`, and the signs are asked at the cut the chord points to and at
        // the one beyond it. Where the root is between the two, the next step looks for twice as many
        // bits, and where it is not for half as many, down to the middle of four.
        k = k.min(left.unwrap_or(prec)).max(2);
        let cuts = BigInt::one() << k;
        let m = match k {
            2 => BigInt::from(2),
            _ => chord(&at_lo, &at_hi, k, within).clamp(BigInt::one(), &cuts - 1),
        };
        e += k;
        (lo, hi) = (lo << k, hi << k);
        let from = lo.clone();
        let mut ask = |m: BigInt| {
            let x = &from + &width * m;
            let at_x = value(&x, e)?;
            let side = at_x.sign();
            if side == Some(below) && x > lo {
                (lo, at_lo) = (x, at_x);
            } else if side == Some(!below) && x < hi {
                (hi, at_hi) = (x, at_x);
            }
            Some(side)
        };
        let side = ask(m.clone())?;
        if side != Some(below) {
            ask(&m - 1)?;
        }
        if side != Some(!below) {
            ask(m + 1)?;
        }
        k = match &hi - &lo <= width * 2 {
            true => k * 2,
            false if k > 2 => k / 2,
            // Flatter here than its coefficients are narrow.
            false => break false,
        };
    };
    Some((hold(&lo, &hi, e)?, narrow))
}

/// `x/2ᵉ`, which is not rounded.
fn halved(x: &BigInt, e: usize, prec: usize) -> Option<HpBounded> {
    let mut x = HpBounded::of_bigint(x, prec);
    if !x.value.is_zero() {
        let at = x.value.exponent()?;
        x.value
            .set_exponent(at.checked_sub(i32::try_from(e).ok()?)?);
    }
    Some(x)
}

/// Where the chord between two values of opposite signs crosses zero, in `2⁻ᵏ` of the way. It is a
/// guess that nothing rests on: zero where it is less than one of them or cannot be told.
fn chord(a: &HpBounded, b: &HpBounded, k: usize, prec: usize) -> BigInt {
    let rm = astro_float::RoundingMode::ToEven;
    let way = a.value.div(&a.value.sub(&b.value, prec, rm), prec, rm);
    if way.exponent().is_none_or(|e| i64::from(e) + (k as i64) < 0) {
        return BigInt::zero();
    }
    crate::realize::big_to_ratio(&way)
        .map_or_else(BigInt::zero, |(n, d)| ((n << (k + 1)) + &d) / (d * 2))
}

impl NumDef {
    /// **The `index`-th distinct real root of `Σ coeffs[i]·xⁱ`**, ascending from 0 — `None`
    /// where there is no such number: the polynomial is constant in value (an empty slice and
    /// the zero polynomial included), or has fewer distinct real roots. Both are decided
    /// exactly, so the number returned is one real number like any other.
    ///
    /// The coefficients are any stated numbers — rationals, cosines, radicals, other roots — and are read
    /// by value: a leading coefficient that is zero is no leading coefficient. Roots are counted
    /// without multiplicity, so the index does not move when the polynomial is multiplied by a
    /// constant (a negative one included) or by itself.
    ///
    /// A polynomial of degree one in value gives the quotient `−c₀/c₁`, as [`NumDef::div`] states
    /// it, and one of degree two its radicals, as [`NumDef::sqrt`] states them: the upper root of
    /// `x² − 2` is the statement `√2`, and a root that is zero is the leaf. Past degree two, a
    /// root that shows itself rational is the rational leaf: zero, a root the isolation lands on,
    /// and — when every coefficient is a rational leaf — every rational root. Where a root is a
    /// repeated one, the polynomial is first divided into factors whose roots are simple, and each
    /// root is stated by its factor: both roots of `(x² − 2)²` are radicals. Any other root stays a
    /// root.
    ///
    /// **Cost.** The sign of an expression over one root is cheap, and so is one that mixes several,
    /// where its value is not within about `1e-140` of zero. One that is, or is zero, and mixes two
    /// independent roots is slow, and steeply slower as their degrees grow. So the coordinates of
    /// one point are stated over one root, each an expression in it, and not as a root apiece.
    /// Where a coefficient holds a cosine too, such a value of two quartic roots that is not zero can
    /// take minutes.
    /// Finding a root is quick, whatever angles the coefficients hold, except for a pair of
    /// different roots nearer each other than about `1e-27`: that is slow where the coefficients hold
    /// angles that have little to do with each other, however few hold them. At degree four and
    /// `1e-60` apart it is two seconds for two angles and eight for three.
    ///
    /// ```
    /// use nacre_exact::{NumDef, Rat};
    /// let int = |v| NumDef::from(Rat::from_int(v));
    /// // x³ − 2 has one real root, the cube root of two.
    /// let cbrt = NumDef::root_of(&[int(-2), int(0), int(0), int(1)], 0).expect("one real root");
    /// let cube = cbrt.mul(&cbrt).mul(&cbrt);
    /// assert_eq!(cube.cmp_value(&int(2)), core::cmp::Ordering::Equal);
    /// assert!(NumDef::root_of(&[int(-2), int(0), int(0), int(1)], 1).is_none());
    /// ```
    pub fn root_of(coeffs: &[NumDef], index: usize) -> Option<NumDef> {
        if let Some(all) = NumDef::near_roots(coeffs) {
            return all.into_iter().nth(index);
        }
        if NumDef::any_turned(coeffs) {
            Stated::<Int>::root(coeffs, index)
        } else {
            Stated::<BigInt>::root(coeffs, index)
        }
    }

    /// **Every distinct real root of `Σ coeffs[i]·xⁱ`, ascending** — element `j` is the number
    /// [`NumDef::root_of`] states for index `j`, written the same way, and the length is the
    /// first index it has no root for. Empty where the polynomial is constant in value, the zero
    /// polynomial included.
    ///
    /// The roots are counted and isolated over one reading of the polynomial, where asking
    /// [`NumDef::root_of`] index by index reads it again each time.
    ///
    /// ```
    /// use nacre_exact::{NumDef, Rat};
    /// let int = |v| NumDef::from(Rat::from_int(v));
    /// // (x² − 2)(x − 3): −√2, √2 and 3.
    /// let roots = NumDef::real_roots(&[int(6), int(-2), int(-3), int(1)]);
    /// assert_eq!(roots.len(), 3);
    /// assert_eq!(roots[2].cmp_value(&int(3)), core::cmp::Ordering::Equal);
    /// assert_eq!(roots[0].add(&roots[1]).sign(), nacre_exact::Orient::Zero);
    /// ```
    pub fn real_roots(coeffs: &[NumDef]) -> Vec<NumDef> {
        thread_local! {
            static ROOTS: RefCell<Memo<Vec<Statement>, Vec<NumDef>>> = RefCell::default();
        }
        let question = coeffs.iter().cloned().map(Statement).collect();
        recall(&ROOTS, question, |coeffs: &Vec<Statement>| {
            NumDef::real_roots_uncached(&coeffs.iter().map(|c| c.0.clone()).collect::<Vec<_>>())
        })
    }

    pub(super) fn real_roots_uncached(coeffs: &[NumDef]) -> Vec<NumDef> {
        if let Some(all) = NumDef::near_roots(coeffs) {
            return all;
        }
        if NumDef::any_turned(coeffs) {
            Stated::<Int>::roots(coeffs)
        } else {
            Stated::<BigInt>::roots(coeffs)
        }
    }

    /// The same where intervals tell the roots apart. `None` where they do not, and, unasked, where
    /// every coefficient is a rational leaf: a count over whole numbers is cheaper.
    fn near_roots(coeffs: &[NumDef]) -> Option<Vec<NumDef>> {
        if coeffs.iter().all(|c| c.as_rat().is_some()) {
            return None;
        }
        let Some(degree) = coeffs.iter().rposition(|c| c.sign() != Orient::Zero) else {
            return Some(vec![]);
        };
        if let Some(low) = low_roots(coeffs, degree) {
            return Some(low);
        }
        // Zero as a repeated root is stated apart, as every repeated root is.
        let low = coeffs.iter().position(|c| c.sign() != Orient::Zero);
        if let Some(low @ 2..) = low {
            let mut all = NumDef::real_roots_uncached(&coeffs[low..=degree]);
            let below = all.partition_point(|x| x.sign() == Orient::Negative);
            all.insert(below, leaf(0));
            return Some(all);
        }
        let places = near_places(&coeffs[..=degree])?.into_iter().enumerate();
        Some(
            places
                .map(|(index, place)| state(coeffs, index, place))
                .collect(),
        )
    }
}

/// The distinct real roots ascending of a polynomial of this degree in value, where the arithmetic
/// already states them: to degree two.
fn low_roots(coeffs: &[NumDef], degree: usize) -> Option<Vec<NumDef>> {
    match degree {
        0 => Some(vec![]),
        1 => Some(linear_root(coeffs).into_iter().collect()),
        2 => Some(quadratic_roots(coeffs)),
        _ => None,
    }
}

/// The root of `c₁·x + c₀`: the quotient, which the arithmetic already states.
fn linear_root(coeffs: &[NumDef]) -> Option<NumDef> {
    coeffs[0].neg().div(&coeffs[1])
}

/// **The distinct real roots of `c₂·x² + c₁·x + c₀`, ascending, as radicals** — `c₂` is not zero
/// in value, and coefficients past it are zero in value and unread.
///
/// The arithmetic already states these numbers, so no root storey is built for them:
/// - `c₀ = 0`: zero, as the leaf, and `−c₁/c₂`;
/// - `c₁ = 0`: `±√(−c₀/c₂)`, which makes the upper root of `x² − 2` the statement `√2`;
/// - otherwise, over `D = c₁² − 4c₀c₂`: `t/c₂` and `c₀/t` for `t = −(c₁ + sgn(c₁)·√D)/2`. The two
///   terms of `t` have one sign, so neither root is a difference of near-equal numbers and a
///   root far smaller than the other is as narrow as the larger.
///
/// The order is read off the signs already taken, never compared: `t/c₂ − c₀/t = −sgn(c₁)·√D/c₂`,
/// and `−c₁/c₂` is below zero exactly where `c₁` and `c₂` agree in sign.
fn quadratic_roots(coeffs: &[NumDef]) -> Vec<NumDef> {
    let (c0, c1, c2) = (&coeffs[0], &coeffs[1], &coeffs[2]);
    let (s1, s2) = (c1.sign(), c2.sign());
    let ascending = |below: Option<NumDef>, above: Option<NumDef>| -> Vec<NumDef> {
        let pair = if s1 == s2 {
            [below, above]
        } else {
            [above, below]
        };
        pair.into_iter().flatten().collect()
    };
    if c0.sign() == Orient::Zero {
        if s1 == Orient::Zero {
            return vec![leaf(0)];
        }
        return ascending(c1.neg().div(c2), Some(leaf(0)));
    }
    if s1 == Orient::Zero {
        let Some(root) = c0.neg().div(c2).and_then(|q| q.sqrt()) else {
            return Vec::new();
        };
        return vec![root.neg(), root];
    }
    let disc = c1.mul(c1).sub(&leaf(4).mul(c0).mul(c2));
    let Some(root) = disc.sqrt() else {
        return Vec::new();
    };
    if root.sign() == Orient::Zero {
        return c1.neg().div(&leaf(2).mul(c2)).into_iter().collect();
    }
    let same_signed = if s1 == Orient::Positive {
        c1.add(&root)
    } else {
        c1.sub(&root)
    };
    let Some(t) = same_signed.neg().div(&leaf(2)) else {
        return Vec::new();
    };
    ascending(t.div(c2), c0.div(&t))
}

#[cfg(test)]
#[path = "../tests/num/roots.rs"]
mod tests;
