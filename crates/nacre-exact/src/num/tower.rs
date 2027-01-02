//! **The sign of an element of a tower of real extensions** — the integers extended by one
//! generator, then by another whose definition may hold the first, and so on. One recursion
//! answers for any number of generators and any nesting, and nothing overflows.
//!
//! **The integers** are whole numbers or numbers with the cosines of angles in them ([`Ring`]).
//! Over the latter an element is large, and over either a remainder sequence is long; so where one
//! of the two is in the way, the sign is read from intervals first ([`RUNGS`]): one that leaves zero
//! out tells the sign, and what none tells, a zero among it, the recursion answers. An element of
//! radicals over whole numbers is the recursion's at once.
//!
//! **A generator** is one of two kinds, and a storey is described by its kind
//! ([`Storey`]):
//! - a *radical* `√r`, `r ≥ 0` an element of the storeys below — degree 2;
//! - a *root*: one real root of a polynomial of degree `d ≥ 2` whose coefficients are elements of
//!   the storeys below ([`RootStorey`]) — degree `d`.
//!
//! **An element** over storeys of degrees `d₀ … d₍ₖ₋₁₎` is `Π dᵢ` integers: the coefficients of
//! `1, g, …, g^(d−1)` for the top generator `g`, each an element of the storeys below, one after
//! another. So a shorter slice is an element of a lower storey, read as it stands, and over
//! radicals alone an element is `2ᵏ` integers with `x = P + g·Q` being `x.split_at(len / 2)`.
//! Which storey a length tops out in is the tower's to say ([`Storeys::top`]).
//!
//! **The radical step** (conjugation): with `g = √r`,
//! - `r = 0` → `sign(P)` (`g·Q` is zero whatever `Q` is);
//! - `sign(Q) = 0` → `sign(P)`; `sign(P) = 0` → `sign(Q)` (`g > 0` here);
//! - the same sign → that sign;
//! - opposite signs → `sign(P) · sign(P² − r·Q²)`, an element one storey down.
//!
//! **The root step** is Tarski's query ([`super::roots::sign_at_root`]): the element is a
//! polynomial `h(g)` with coefficients one storey down, and the sign of `h` at the root is a
//! difference of sign variations of a remainder sequence, each of whose decisions is a sign one
//! storey down. The radical step is its closed form for degree 2. A ring that supposes its zeros
//! ([`Ring::SUPPOSES`]) asks whether `h` is zero there and no more ([`super::conjugates`]).
//!
//! Every branch reads the **values'** signs, not the coefficients: an element of a lower storey
//! can be zero with no zero coefficient (`√8 − 2√2`). Both steps lean on identities of real
//! numbers alone — `(P + gQ)(P − gQ) = P² − rQ²`, and the reading of an element as its value
//! being a ring homomorphism — so generators that are dependent (`√2` and `√8`; two roots of one
//! polynomial; one number stated as a radical and as a root) give the right answer too, at the
//! cost of a storey that a cleverer spelling would not have needed.

use super::conjugates;
use super::ring::Ring;
use super::roots::{GUARD, Poly, Q, RootStorey, nearest_to_root, sign_at_root};
use crate::{HpBounded, Orient};
use core::borrow::Borrow;
use num_bigint::BigInt;
use std::cell::OnceCell;

/// An element: as many coefficients as the storeys it reaches multiply to.
pub(crate) type El<N = BigInt> = Vec<N>;

fn orient_mul(x: Orient, y: Orient) -> Orient {
    match (x, y) {
        (Orient::Zero, _) | (_, Orient::Zero) => Orient::Zero,
        (Orient::Positive, Orient::Positive) | (Orient::Negative, Orient::Negative) => {
            Orient::Positive
        }
        _ => Orient::Negative,
    }
}

/// One storey as the recursion reads it.
pub(crate) enum Storey<'a, N: Ring> {
    /// `√rad`, `zero` saying whether `rad` is zero.
    Radical {
        rad: &'a [N],
        zero: bool,
    },
    Root(&'a RootStorey<N>),
}

/// **What the recursion reads of a tower.** The recursion is written once over this, so a tower
/// that is built ([`Tower`]) and one that is only borrowed ([`Radicals`]) are one code.
pub(crate) trait Storeys {
    /// The integers it stands on.
    type N: Ring;
    /// The storey an element of `len > 1` coefficients tops out in, and the length of an element
    /// one storey down.
    fn top(&self, len: usize) -> (usize, usize);
    fn storey(&self, k: usize) -> Storey<'_, Self::N>;
    /// Storey `k`'s generator, worked out at the precision [`RUNGS`] names: a root as narrowly as its
    /// coefficients tell it, and `None` where they do not tell it at all.
    fn near(&self, k: usize, rung: usize) -> Option<HpBounded>;
}

/// A tower of radicals borrowed as its radicands and their zero flags — a caller with a fixed
/// few radicals builds nothing to ask.
struct Radicals<'a, R>(&'a [R], &'a [bool]);

impl<R: AsRef<[BigInt]>> Storeys for Radicals<'_, R> {
    type N = BigInt;
    fn top(&self, len: usize) -> (usize, usize) {
        (len.trailing_zeros() as usize - 1, len / 2)
    }
    fn storey(&self, k: usize) -> Storey<'_, BigInt> {
        Storey::Radical {
            rad: self.0[k].as_ref(),
            zero: self.1[k],
        }
    }
    fn near(&self, _: usize, _: usize) -> Option<HpBounded> {
        None
    }
}

/// `x` without the storeys it does not use: the shortest prefix that is an element and beyond
/// which every coefficient is zero.
fn trim<'x, S: Storeys, T: Borrow<S::N>>(s: &S, x: &'x [T]) -> &'x [T] {
    let mut n = x.len();
    while n > 1 {
        let (_, below) = s.top(n);
        if !x[below..n].iter().all(|c| c.borrow().is_nought()) {
            break;
        }
        n = below;
    }
    &x[..n]
}

pub(crate) fn sub<N: Ring>(x: &[N], y: &[N]) -> El<N> {
    let mut out = x.to_vec();
    if out.len() < y.len() {
        out.resize(y.len(), N::nought());
    }
    for (o, s) in out.iter_mut().zip(y) {
        o.lose(s);
    }
    out
}

/// The product of two elements of the tower `s`.
pub(super) fn mul_in<S, X, Y>(s: &S, x: &[X], y: &[Y]) -> El<S::N>
where
    S: Storeys,
    X: Borrow<S::N>,
    Y: Borrow<S::N>,
{
    let (x, y) = (trim(s, x), trim(s, y));
    let n = x.len().max(y.len());
    if n == 1 {
        return vec![x[0].borrow().times(y[0].borrow())];
    }
    let (k, h) = s.top(n);
    let (rad, zero) = match s.storey(k) {
        Storey::Radical { rad, zero } => (rad, zero),
        Storey::Root(r) => return mul_at_root(s, r, n, h, x, y),
    };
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
    lo.resize(h, S::N::nought());
    let mut hi = vec![S::N::nought(); h];
    if !x1.is_empty() && !y1.is_empty() && !zero {
        let t = mul_in(s, rad, &mul_in(s, x1, y1));
        for (a, b) in lo.iter_mut().zip(&t) {
            a.gain(b);
        }
    }
    if !y1.is_empty() {
        for (a, b) in hi.iter_mut().zip(&mul_in(s, x0, y1)) {
            a.gain(b);
        }
    }
    if !x1.is_empty() {
        for (a, b) in hi.iter_mut().zip(&mul_in(s, x1, y0)) {
            a.gain(b);
        }
    }
    lo.extend(hi);
    lo
}

/// The product of two elements whose top storey is the root storey `r`: an element of `n`
/// coefficients there is a polynomial in the generator with coefficients of `h` each, and the
/// product is reduced by the generator's monic polynomial.
fn mul_at_root<S, X, Y>(
    s: &S,
    r: &RootStorey<S::N>,
    n: usize,
    h: usize,
    x: &[X],
    y: &[Y],
) -> El<S::N>
where
    S: Storeys,
    X: Borrow<S::N>,
    Y: Borrow<S::N>,
{
    let d = n / h;
    // A lower element is the constant polynomial.
    let (xs, ys) = (
        x.chunks(if x.len() == n { h } else { x.len() }),
        y.chunks(if y.len() == n { h } else { y.len() }),
    );
    let mut c = vec![vec![S::N::nought(); h]; 2 * d - 1];
    for (i, a) in xs.enumerate() {
        for (j, b) in ys.clone().enumerate() {
            for (o, v) in c[i + j].iter_mut().zip(&mul_in(s, a, b)) {
                o.gain(v);
            }
        }
    }
    // gᵈ = −Σ monic[i]·gⁱ, taken from the top down.
    while c.len() > d {
        let Some(top) = c.pop() else { break };
        if top.iter().all(Ring::is_nought) {
            continue;
        }
        let base = c.len() - d;
        for (i, m) in r.monic.iter().enumerate() {
            for (o, v) in c[base + i].iter_mut().zip(&mul_in(s, &top, m)) {
                o.lose(v);
            }
        }
    }
    c.concat()
}

/// The sign of an element of the tower of radicals whose radicands are `rad`, `zero[k]` saying
/// whether `rad[k]` is zero.
pub(crate) fn sign_in<R, X>(rad: &[R], zero: &[bool], x: &[X]) -> Orient
where
    R: AsRef<[BigInt]>,
    X: Borrow<BigInt>,
{
    sign_of(&Radicals(rad, zero), x)
}

/// The precisions an element is approximated at before its sign is asked exactly.
pub(super) const RUNGS: [usize; 2] = [128, 512];

/// The value of `x` as an interval at `RUNGS[rung]` bits, or `None` where a generator has none.
/// Nothing exact is asked, so that a ring is asked the same things whether intervals are read or not
/// ([`Ring::told`]).
pub(super) fn near<S, X>(s: &S, x: &[X], rung: usize) -> Option<HpBounded>
where
    S: Storeys,
    X: Borrow<S::N>,
{
    let prec = RUNGS[rung] + GUARD;
    if x.len() == 1 {
        return Some(x[0].borrow().hp(prec));
    }
    let (k, h) = s.top(x.len());
    let mut parts = x.chunks(h).rev();
    let mut acc = near(s, parts.next()?, rung)?;
    let g = s.near(k, rung)?;
    for c in parts {
        acc = acc.mul(&g, prec).add(&near(s, c, rung)?, prec);
    }
    Some(acc)
}

/// The sign of an element of the tower `s` — the recursion of the module's head. Over integers
/// with turns in them ([`Ring::TURNS`]), or where a polynomial's root is among the generators, the
/// element's intervals are asked first.
pub(super) fn sign_of<S, X>(s: &S, x: &[X]) -> Orient
where
    S: Storeys,
    X: Borrow<S::N>,
{
    let x = trim(s, x);
    let n = x.len();
    if n == 1 {
        return x[0].borrow().orient();
    }
    let rooted = || {
        let (k, _) = s.top(n);
        (0..=k).any(|k| matches!(s.storey(k), Storey::Root(_)))
    };
    if S::N::TURNS || rooted() {
        let at = |rung| {
            let positive = near(s, x, rung)?.sign()?;
            #[cfg(test)]
            super::answered(1 + rung);
            Some(positive)
        };
        if let Some(positive) = S::N::told(|| (0..RUNGS.len()).find_map(at)) {
            let sign = Orient::from_positive(positive);
            #[cfg(test)]
            if !S::N::TURNS {
                assert_eq!(sign, super::untold(|| sign_of(s, x)), "{} long", x.len());
            }
            return sign;
        }
        #[cfg(test)]
        super::answered(1 + RUNGS.len());
    }
    let (k, h) = s.top(n);
    let (rad, zero) = match s.storey(k) {
        Storey::Radical { rad, zero } => (rad, zero),
        Storey::Root(r) if S::N::SUPPOSES => {
            if !conjugates::is_nought(s, r, x) {
                S::N::halt();
            }
            return Orient::Zero;
        }
        Storey::Root(r) => {
            let poly = x
                .chunks(h)
                .map(|c| c.iter().map(|v| v.borrow().clone()).collect())
                .collect();
            return sign_at_root(s, r, poly);
        }
    };
    let (p, q) = x.split_at(h);
    if zero {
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
    let rq2 = mul_in(s, rad, &mul_in(s, q, q));
    orient_mul(sp, sign_of(s, &sub(&mul_in(s, p, p), &rq2)))
}

enum Built<N: Ring> {
    Radical { rad: El<N>, zero: bool },
    Root(RootStorey<N>),
}

/// A generator's intervals, one a rung, each worked out when it is first asked for.
type Near = [OnceCell<Option<HpBounded>>; RUNGS.len()];

/// A tower built a generator at a time. Each generator's definition is over the generators
/// already there, and what the recursion will ask of it is settled once, when it is added: a
/// radicand's being zero, a root's isolating interval.
pub(crate) struct Tower<N: Ring = BigInt> {
    storeys: Vec<Built<N>>,
    /// Storey `k`'s generator as an interval.
    near: Vec<Near>,
    /// `sizes[k]` is the length of an element over the first `k` storeys; `sizes[0]` is 1.
    sizes: Vec<usize>,
}

impl<N: Ring> Default for Tower<N> {
    fn default() -> Self {
        Tower {
            storeys: Vec::new(),
            near: Vec::new(),
            sizes: vec![1],
        }
    }
}

impl<N: Ring> Storeys for Tower<N> {
    type N = N;
    fn top(&self, len: usize) -> (usize, usize) {
        let k = self.sizes.partition_point(|&n| n < len);
        debug_assert_eq!(
            self.sizes.get(k),
            Some(&len),
            "a length that is no storey's"
        );
        (k - 1, self.sizes[k - 1])
    }
    fn storey(&self, k: usize) -> Storey<'_, N> {
        match &self.storeys[k] {
            Built::Radical { rad, zero } => Storey::Radical { rad, zero: *zero },
            Built::Root(r) => Storey::Root(r),
        }
    }
    fn near(&self, k: usize, rung: usize) -> Option<HpBounded> {
        let work = || {
            let prec = RUNGS[rung] + GUARD;
            match &self.storeys[k] {
                Built::Radical { zero: true, .. } => Some(N::nought().hp(prec)),
                Built::Radical { rad, .. } => {
                    let r = near(self, rad, rung)?;
                    Some(r.mul(&r.inv_sqrt(prec)?, prec))
                }
                Built::Root(r) => {
                    let poly: Option<Vec<_>> = r.poly.iter().map(|c| near(self, c, rung)).collect();
                    let poly = poly?;
                    // The generator is the root times the leading coefficient.
                    let (root, _) = nearest_to_root(&poly, &r.at, RUNGS[rung])?;
                    Some(root.mul(poly.last()?, prec))
                }
            }
        };
        self.near[k][rung].get_or_init(work).clone()
    }
}

impl<N: Ring> Tower<N> {
    /// How many generators the tower has.
    #[cfg(test)]
    pub(crate) fn height(&self) -> usize {
        self.storeys.len()
    }

    /// Storey `k`'s generator as an element: the coefficient of `g¹` is one.
    fn generator(&self, k: usize) -> El<N> {
        let mut g = vec![N::nought(); self.sizes[k + 1]];
        g[self.sizes[k]] = N::unit();
        g
    }

    fn push(&mut self, storey: Built<N>, degree: usize) -> El<N> {
        let size = self.sizes[self.storeys.len()] * degree;
        self.storeys.push(storey);
        self.near.push(Near::default());
        self.sizes.push(size);
        self.generator(self.storeys.len() - 1)
    }

    /// The generator `√r` as an element — the one already there when a radical has this
    /// radicand, a new one otherwise. `r` is an element over the generators already there and is
    /// not negative.
    pub(crate) fn root(&mut self, r: El<N>) -> El<N> {
        let have = self
            .storeys
            .iter()
            .position(|b| matches!(b, Built::Radical { rad, .. } if same(rad, &r)));
        if let Some(k) = have {
            return self.generator(k);
        }
        let s = self.sign(&r);
        let lost = s == Orient::Negative && !N::halt();
        debug_assert!(!lost, "radicand must be ≥ 0");
        let zero = s == Orient::Zero;
        self.push(Built::Radical { rad: r, zero }, 2)
    }

    /// **The generator that is a real root**, as an element — the one already there when a root
    /// storey has this monic polynomial and this index, a new one otherwise.
    ///
    /// `monic` is the polynomial without its leading one, of degree two at least; the generator
    /// is its `index`-th distinct real root. `poly` and `at` are one statement of it
    /// ([`RootStorey`]) and are kept only for a new generator: `(monic, index)` is the number
    /// itself, so two statements with that pair alike are one generator whatever interval each
    /// isolated its root in.
    pub(crate) fn real_root(
        &mut self,
        monic: Poly<N>,
        index: usize,
        poly: Poly<N>,
        at: (Q, Q),
    ) -> El<N> {
        let alike = |r: &RootStorey<N>| {
            r.index == index
                && r.monic.len() == monic.len()
                && r.monic.iter().zip(&monic).all(|(a, b)| same(a, b))
        };
        let have = self
            .storeys
            .iter()
            .position(|b| matches!(b, Built::Root(r) if alike(r)));
        if let Some(k) = have {
            return self.generator(k);
        }
        let degree = monic.len();
        debug_assert!(degree >= 2, "a root storey has degree two at least");
        self.push(
            Built::Root(RootStorey {
                monic,
                index,
                poly,
                at,
            }),
            degree,
        )
    }

    /// The square of `x`, where `x` is a generator that is a radical.
    pub(super) fn radicand(&self, x: &[N]) -> Option<El<N>> {
        let k = (0..self.storeys.len()).find(|&k| same(&self.generator(k), x))?;
        match &self.storeys[k] {
            Built::Radical { rad, .. } => Some(rad.clone()),
            Built::Root(_) => None,
        }
    }

    pub(crate) fn mul(&self, x: &[N], y: &[N]) -> El<N> {
        mul_in(self, x, y)
    }

    /// The sign of `x`, exactly.
    pub(crate) fn sign(&self, x: &[N]) -> Orient {
        sign_of(self, x)
    }
}

/// Are two elements the same coefficients, whatever storey each was written at? The shorter is a
/// prefix of the longer, whose tail is then all zero.
pub(crate) fn same<N: Ring>(x: &[N], y: &[N]) -> bool {
    let (long, short) = if x.len() >= y.len() { (x, y) } else { (y, x) };
    long[..short.len()] == *short && long[short.len()..].iter().all(Ring::is_nought)
}

pub(crate) fn add<N: Ring>(x: &[N], y: &[N]) -> El<N> {
    let (long, short) = if x.len() >= y.len() { (x, y) } else { (y, x) };
    let mut out = long.to_vec();
    for (o, s) in out.iter_mut().zip(short) {
        o.gain(s);
    }
    out
}

pub(crate) fn neg<N: Ring>(x: &[N]) -> El<N> {
    x.iter().map(Ring::negated).collect()
}

#[cfg(test)]
#[path = "../tests/num/tower.rs"]
mod tests;
