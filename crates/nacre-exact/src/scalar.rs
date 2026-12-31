//! **The number a statement is written in.** A plane's coefficients and a cylinder's axis are
//! rationals, or numbers that hold the cosine of an angle; a kernel is one body over [`Num`] and
//! answers its question for both.
//!
//! [`Rat`] is narrow and checked, so a formula over it may have no value; [`NumDef`] is a
//! definition and always has one. A **sign** has no width either way: its question goes on into
//! [`Num::Whole`], where nothing overflows, and the answer is always there.
//!
//! The component-wise arithmetic, the dot product and the plane through a point have their one home
//! here: `nacre-ops/tests/instruments/vec_arith.rs` catches the ordinary spellings of a copy.

use crate::{NumDef, Orient, Rat, big_orient};
use num_bigint::BigInt;

/// A number a statement is written in: [`Rat`] or [`NumDef`].
pub trait Num: Clone + core::fmt::Debug + 'static {
    /// What a sign is asked over.
    type Whole: Whole;

    fn int(v: i128) -> Self;
    /// `None` where this number cannot hold the sum; so for the two below.
    fn checked_add(&self, o: &Self) -> Option<Self>;
    fn checked_sub(&self, o: &Self) -> Option<Self>;
    fn checked_mul(&self, o: &Self) -> Option<Self>;
    fn orient(&self) -> Orient;
    /// The numbers over one positive denominator: `v = out.0 / out.1`.
    fn lift<const K: usize>(v: &[Self; K]) -> ([W<Self::Whole>; K], W<Self::Whole>);

    fn is_nought(&self) -> bool {
        self.orient() == Orient::Zero
    }
    /// `0 − x`.
    fn negated(&self) -> Option<Self> {
        Self::int(0).checked_sub(self)
    }
}

/// A number with no width and no denominator: [`BigInt`], or a [`NumDef`], which keeps its own.
pub trait Whole: Clone + core::fmt::Debug + 'static {
    fn int(v: i128) -> Self;
    fn plus(&self, o: &Self) -> Self;
    fn minus(&self, o: &Self) -> Self;
    fn times(&self, o: &Self) -> Self;
    fn orient(&self) -> Orient;
}

/// A [`Whole`] with operators, so a kernel's formula reads as one.
#[derive(Clone, Debug)]
pub struct W<E>(pub(crate) E);

impl<E: Whole> W<E> {
    pub(crate) fn int(v: i128) -> Self {
        W(E::int(v))
    }
    pub(crate) fn orient(&self) -> Orient {
        self.0.orient()
    }
    pub(crate) fn is_nought(&self) -> bool {
        self.orient() == Orient::Zero
    }
}

macro_rules! operators {
    ($($op:ident $f:ident $by:ident),*) => {$(
        impl<E: Whole> core::ops::$op<&W<E>> for &W<E> {
            type Output = W<E>;
            #[inline]
            fn $f(self, o: &W<E>) -> W<E> {
                W(self.0.$by(&o.0))
            }
        }
        impl<E: Whole> core::ops::$op<W<E>> for &W<E> {
            type Output = W<E>;
            #[inline]
            fn $f(self, o: W<E>) -> W<E> {
                self.$f(&o)
            }
        }
        impl<E: Whole> core::ops::$op<&W<E>> for W<E> {
            type Output = W<E>;
            #[inline]
            fn $f(self, o: &W<E>) -> W<E> {
                (&self).$f(o)
            }
        }
        impl<E: Whole> core::ops::$op<W<E>> for W<E> {
            type Output = W<E>;
            #[inline]
            fn $f(self, o: W<E>) -> W<E> {
                (&self).$f(&o)
            }
        }
    )*};
}
operators!(Add add plus, Sub sub minus, Mul mul times);

impl Num for Rat {
    type Whole = BigInt;
    #[inline]
    fn int(v: i128) -> Self {
        Rat::from_int(v)
    }
    #[inline]
    fn checked_add(&self, o: &Self) -> Option<Self> {
        Rat::checked_add(*self, *o)
    }
    #[inline]
    fn checked_sub(&self, o: &Self) -> Option<Self> {
        Rat::checked_sub(*self, *o)
    }
    #[inline]
    fn checked_mul(&self, o: &Self) -> Option<Self> {
        Rat::checked_mul(*self, *o)
    }
    #[inline]
    fn orient(&self) -> Orient {
        self.sign()
    }
    #[inline]
    fn is_nought(&self) -> bool {
        self.numer() == 0
    }
    fn lift<const K: usize>(v: &[Self; K]) -> ([W<BigInt>; K], W<BigInt>) {
        let (num, den) = crate::bigkernel::lift(v);
        (num.map(W), W(den))
    }
}

impl Num for NumDef {
    type Whole = NumDef;
    fn int(v: i128) -> Self {
        NumDef::from(Rat::from_int(v))
    }
    fn checked_add(&self, o: &Self) -> Option<Self> {
        Some(self.add(o))
    }
    fn checked_sub(&self, o: &Self) -> Option<Self> {
        Some(self.sub(o))
    }
    fn checked_mul(&self, o: &Self) -> Option<Self> {
        Some(self.mul(o))
    }
    fn orient(&self) -> Orient {
        self.sign()
    }
    fn lift<const K: usize>(v: &[Self; K]) -> ([W<NumDef>; K], W<NumDef>) {
        (v.clone().map(W), W::int(1))
    }
}

impl Whole for BigInt {
    #[inline]
    fn int(v: i128) -> Self {
        BigInt::from(v)
    }
    #[inline]
    fn plus(&self, o: &Self) -> Self {
        self + o
    }
    #[inline]
    fn minus(&self, o: &Self) -> Self {
        self - o
    }
    #[inline]
    fn times(&self, o: &Self) -> Self {
        self * o
    }
    #[inline]
    fn orient(&self) -> Orient {
        big_orient(self)
    }
}

impl Whole for NumDef {
    fn int(v: i128) -> Self {
        Num::int(v)
    }
    fn plus(&self, o: &Self) -> Self {
        self.add(o)
    }
    fn minus(&self, o: &Self) -> Self {
        self.sub(o)
    }
    fn times(&self, o: &Self) -> Self {
        self.mul(o)
    }
    fn orient(&self) -> Orient {
        self.sign()
    }
}

/// `x × y` over whole numbers.
pub(crate) fn whole_cross<E: Whole>(x: &[W<E>; 3], y: &[W<E>; 3]) -> [W<E>; 3] {
    let t = |i: usize, j: usize| &x[i] * &y[j] - &x[j] * &y[i];
    [t(1, 2), t(2, 0), t(0, 1)]
}

/// `x · y` over whole numbers.
pub(crate) fn whole_dot<E: Whole>(x: &[W<E>; 3], y: &[W<E>; 3]) -> W<E> {
    &x[0] * &y[0] + &x[1] * &y[1] + &x[2] * &y[2]
}

/// **Whether two directions are parallel** — `a × b = 0`, exactly and always.
///
/// The cross is homogeneous in each argument, so each vector's own denominator is a positive
/// factor of the result and clearing it cannot move the zero test.
///
/// **A zero vector is parallel to everything**, this predicate included: `0 × b = 0`. Callers
/// that mean "these two span a plane" therefore get the answer they want — a zero direction
/// spans nothing — without a separate zero check.
///
/// The checked cross runs first and an overflow falls through to [`parallel_whole`] — the shape of
/// every sign here: the narrow road answers the common input at a fraction of the cost of lifting
/// it.
pub fn parallel<N: Num>(a: &[N; 3], b: &[N; 3]) -> bool {
    match cross3(a, b) {
        Some(c) => c.iter().all(N::is_nought),
        None => parallel_whole(a, b),
    }
}

/// [`parallel`]'s unbounded arm, always taken — its own function so the differential test can
/// call it on inputs the checked road answers.
pub(crate) fn parallel_whole<N: Num>(a: &[N; 3], b: &[N; 3]) -> bool {
    let (x, y) = (N::lift(a).0, N::lift(b).0);
    whole_cross(&x, &y).iter().all(W::is_nought)
}

/// **The sign of `a · b`** for arrays of any length, exactly and always — [`Orient::Zero`] exactly
/// when they are perpendicular.
///
/// The checked [`dot`] runs first; an overflow falls through to [`dot_sign_whole`], which cannot
/// overflow. A caller that asks only the sign asks this, not [`dot`] and a comparison with zero —
/// that comparison has no answer where the value leaves `i128`.
pub fn dot_sign<N: Num, const K: usize>(a: &[N; K], b: &[N; K]) -> Orient {
    match dot(a, b) {
        Some(d) => d.orient(),
        None => dot_sign_whole(a, b),
    }
}

/// [`dot_sign`]'s unbounded arm, always taken. Bilinear, so each array's positive denominator
/// factors out of the answer and the lift's scales are dropped.
pub(crate) fn dot_sign_whole<N: Num, const K: usize>(a: &[N; K], b: &[N; K]) -> Orient {
    let (x, y) = (N::lift(a).0, N::lift(b).0);
    (x.iter().zip(&y))
        .fold(W::int(0), |sum, (x, y)| sum + x * y)
        .orient()
}

/// **The sign of `(u × v) · m`** — positive when `v` turns counter-clockwise from `u` about `m` by
/// less than a half turn, [`Orient::Zero`] when the three are coplanar (`u ∥ v` included).
/// Exactly and always: the checked product first, then [`turn_sign_whole`].
pub fn turn_sign<N: Num>(u: &[N; 3], v: &[N; 3], m: &[N; 3]) -> Orient {
    match cross3(u, v).and_then(|c| dot(&c, m)) {
        Some(t) => t.orient(),
        None => turn_sign_whole(u, v, m),
    }
}

/// [`turn_sign`]'s unbounded arm, always taken — linear in each of the three, so each one's
/// positive denominator factors out.
pub(crate) fn turn_sign_whole<N: Num>(u: &[N; 3], v: &[N; 3], m: &[N; 3]) -> Orient {
    let (a, b, c) = (N::lift(u).0, N::lift(v).0, N::lift(m).0);
    whole_dot(&whole_cross(&a, &b), &c).orient()
}

/// **Which side of the plane `c·(x, 1) = 0` the point `p` is on** — the sign of
/// `c₀·x + c₁·y + c₂·z + c₃`, for coefficients as they come: any scale, any denominators, a name
/// or a plane nobody canonicalized. [`Orient::Zero`] exactly when `p` is on the plane.
///
/// Total: the dot product of `c` with `(p, 1)`, which is [`dot_sign`]'s question.
pub fn point_side<N: Num>(c: &[N; 4], p: &[N; 3]) -> Orient {
    let [x, y, z] = p.clone();
    dot_sign(c, &[x, y, z, N::int(1)])
}

/// `x·y` for arrays of any length — `None` is overflow, which every reader takes as "not stated".
///
/// The terms are added left to right, so a partial sum that leaves `i128` is `None` even when the
/// whole would fit back in it. The value twin of [`dot_sign`], which answers only the sign and
/// never overflows. A caller that needs the number takes this and handles the `None`; a caller
/// that compares it with zero asks the sign instead.
pub fn dot<N: Num, const K: usize>(x: &[N; K], y: &[N; K]) -> Option<N> {
    let Some(first) = x.first() else {
        return Some(N::int(0));
    };
    // Starting from the first term saves one `Rat` addition, a gcd.
    let mut acc = first.checked_mul(&y[0])?;
    for (k, xk) in x.iter().enumerate().skip(1) {
        acc = acc.checked_add(&xk.checked_mul(&y[k])?)?;
    }
    Some(acc)
}

/// `x × y` — `None` is overflow.
///
/// Exact, so the result is a normal of the plane the two vectors span whenever they are
/// independent; a zero vector back means they are parallel, which [`parallel`] answers at any
/// width.
pub fn cross3<N: Num>(x: &[N; 3], y: &[N; 3]) -> Option<[N; 3]> {
    let t = |i: usize, j: usize| {
        x[i].checked_mul(&y[j])?
            .checked_sub(&x[j].checked_mul(&y[i])?)
    };
    Some([t(1, 2)?, t(2, 0)?, t(0, 1)?])
}

/// `a + b` component-wise — `None` when any component overflows.
///
/// Any length, as the three below: the operations do not care how many components there are, and a
/// rule with a dimension in it would be one with a count.
pub fn vec_add<N: Num, const K: usize>(a: &[N; K], b: &[N; K]) -> Option<[N; K]> {
    let mut out = a.clone();
    for (k, x) in out.iter_mut().enumerate() {
        *x = a[k].checked_add(&b[k])?;
    }
    Some(out)
}

/// `a − b` component-wise — `None` when any component overflows.
pub fn vec_sub<N: Num, const K: usize>(a: &[N; K], b: &[N; K]) -> Option<[N; K]> {
    let mut out = a.clone();
    for (k, x) in out.iter_mut().enumerate() {
        *x = a[k].checked_sub(&b[k])?;
    }
    Some(out)
}

/// `k·v` component-wise — `None` when any component overflows.
pub fn vec_scale<N: Num, const K: usize>(v: &[N; K], k: &N) -> Option<[N; K]> {
    let mut out = v.clone();
    for (i, x) in out.iter_mut().enumerate() {
        *x = v[i].checked_mul(k)?;
    }
    Some(out)
}

/// `−v` component-wise — over [`Rat`], `None` exactly when a component's numerator is `i128::MIN`,
/// whose negation is not an `i128`. `0 − x` fails on the same inputs as `x·(−1)` ([`vec_scale`] by
/// `−1`): both overflow only in the numerator.
pub fn vec_neg<N: Num, const K: usize>(v: &[N; K]) -> Option<[N; K]> {
    let mut out = v.clone();
    for (i, x) in out.iter_mut().enumerate() {
        *x = v[i].negated()?;
    }
    Some(out)
}

/// The plane with normal `n` through `p` as stated — `[n, −n·p]`, the normal neither scaled nor
/// sign-fixed, so the plane's positive side is the one `n` points to. `None` on `i128` overflow.
pub fn plane_coeffs_at<N: Num>(n: &[N; 3], p: &[N; 3]) -> Option<[N; 4]> {
    let [a, b, c] = n.clone();
    Some([a, b, c, dot(n, p)?.negated()?])
}
