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

use crate::cylinder_pair::{self, Frame, PairMeet, Ruling, Rulings};
use crate::num::tower::sign_in;
use crate::quad::{self, CylinderMeet};
use crate::{
    BigRat, Bounded, Cylinder, CylinderRat, HpBounded, MeetPoint, NumDef, Orient, Rat, big_orient,
};
use core::cmp::Ordering;
use num_bigint::BigInt;

mod sealed {
    /// A type no other crate can name.
    #[derive(Debug)]
    pub struct Token;
}

/// A number a statement is written in: [`Rat`] or [`NumDef`], and no other.
pub trait Num: Clone + core::fmt::Debug + Send + Sync + 'static {
    /// Returns a type no other crate can name, so none can implement this trait.
    #[doc(hidden)]
    fn sealed() -> sealed::Token;

    /// What a sign is asked over.
    #[doc(hidden)]
    type Whole: Whole;
    /// What a squared radius is held in, and a cylinder's frame is written in: the square of a
    /// [`Rat`] need not fit one.
    #[doc(hidden)]
    type Square: Field + Send + Sync;
    /// A point three planes meet in, at whatever width it needs.
    #[doc(hidden)]
    type Point: Clone + core::fmt::Debug + 'static;
    /// A plane's name in the world: one per plane, as a value.
    #[doc(hidden)]
    type Name: Clone + core::fmt::Debug + Send + Sync + 'static;

    /// Whether two names are one plane's.
    #[doc(hidden)]
    fn name_same(a: &Self::Name, b: &Self::Name) -> bool;
    /// The name's coefficients, where this number holds them.
    #[doc(hidden)]
    fn name_row(n: &Self::Name) -> Option<&[Self; 4]>;
    /// Which components of the name's normal are zero.
    #[doc(hidden)]
    fn name_zeros(n: &Self::Name) -> [bool; 3];
    /// Which way the name's normal points along `v`.
    #[doc(hidden)]
    fn name_along(n: &Self::Name, v: &[Self; 3]) -> Orient;
    /// The side of the named plane `p` is on.
    #[doc(hidden)]
    fn name_side(n: &Self::Name, p: &[Self; 3]) -> Orient;
    /// The number as an interval at `bits` bits — one with no bound where the interval arithmetic
    /// cannot follow the value, which tells no sign.
    #[doc(hidden)]
    fn near(&self, bits: usize) -> HpBounded;
    /// [`Num::near`] of a squared radius.
    #[doc(hidden)]
    fn square_near(r2: &Self::Square, bits: usize) -> Option<HpBounded> {
        r2.near(bits)
    }
    /// [`Num::near`] of `a + b√c`.
    #[doc(hidden)]
    fn quad_near(q: &quad::QuadVal<Self>, bits: usize) -> Option<HpBounded>;
    /// `a + b√c` written in this number: over [`Rat`] where the root is rational, over a number
    /// that states roots always.
    #[doc(hidden)]
    fn quad_num(q: &quad::QuadVal<Self>) -> Option<Self>;
    /// Where three planes meet, in this number; `None` where they meet in no one point, or this
    /// number does not hold it.
    #[doc(hidden)]
    fn meet(p: [[Self; 4]; 3]) -> Option<[Self; 3]>;

    #[doc(hidden)]
    fn int(v: i128) -> Self;
    /// `None` where this number cannot hold the sum; so for the three below.
    #[doc(hidden)]
    fn checked_add(&self, o: &Self) -> Option<Self>;
    #[doc(hidden)]
    fn checked_sub(&self, o: &Self) -> Option<Self>;
    #[doc(hidden)]
    fn checked_mul(&self, o: &Self) -> Option<Self>;
    /// `None` for a zero divisor too.
    #[doc(hidden)]
    fn checked_div(&self, o: &Self) -> Option<Self>;
    #[doc(hidden)]
    fn orient(&self) -> Orient;
    /// Whether the two are one value, however each is spelled.
    #[doc(hidden)]
    fn same(&self, o: &Self) -> bool;
    /// The two as values.
    #[doc(hidden)]
    fn order(&self, o: &Self) -> Ordering;
    #[doc(hidden)]
    fn of_rat(q: Rat) -> Self;
    /// The number as a [`Rat`], where it is seen to be one.
    #[doc(hidden)]
    fn rat(&self) -> Option<Rat>;
    /// [`Num::rat`] of a squared radius.
    #[doc(hidden)]
    fn square_rat(r2: &Self::Square) -> Option<BigRat>;
    /// The `f64` near the number: a sample or a number to show, never a decision.
    #[doc(hidden)]
    fn to_f64(&self) -> f64;
    /// The number as an interval in `f64`.
    #[doc(hidden)]
    fn bounded(&self) -> Bounded;
    /// The number's square, where a squared radius goes.
    #[doc(hidden)]
    fn squared(&self) -> Self::Square;
    /// The root of a squared radius, where this number holds it.
    #[doc(hidden)]
    fn square_root(r2: &Self::Square) -> Option<Self>;
    /// A number at or above the root and close to it; `None` where `self` is negative.
    #[doc(hidden)]
    fn root_above(&self) -> Option<Self>;
    /// `1/√self`, where this number holds it.
    #[doc(hidden)]
    fn root_recip(&self) -> Option<Self>;
    /// The same direction at the smallest scale this number has for it, which is the vector itself
    /// where there is none; `None` where clearing the denominators leaves this number.
    #[doc(hidden)]
    fn primitive<const K: usize>(v: [Self; K]) -> Option<[Self; K]>;
    /// The numbers over one positive denominator: `v = out.0 / out.1`.
    #[doc(hidden)]
    fn lift<const K: usize>(v: &[Self; K]) -> ([W<Self>; K], W<Self>);
    /// The number over its own positive denominator.
    #[doc(hidden)]
    fn ratio(&self) -> (W<Self>, W<Self>);
    /// The number as a statement that may hold an angle.
    #[doc(hidden)]
    fn stated(&self) -> NumDef;

    /// This number where a squared radius goes.
    #[doc(hidden)]
    fn wide(&self) -> Self::Square;
    /// [`Num::ratio`] of a squared radius.
    #[doc(hidden)]
    fn square_lift(r2: &Self::Square) -> (W<Self>, W<Self>);
    /// The squared radius as this number, where it holds it.
    #[doc(hidden)]
    fn square_num(r2: &Self::Square) -> Option<Self>;

    /// The point `num / den`, `den` nonzero.
    #[doc(hidden)]
    fn point(num: [W<Self>; 3], den: W<Self>) -> Self::Point;
    /// The point at the coordinates `p`.
    #[doc(hidden)]
    fn point_at(p: [Self; 3]) -> Self::Point;
    /// The rational point `p`.
    #[doc(hidden)]
    fn point_of(p: MeetPoint) -> Self::Point;
    /// The point's coordinates over one positive denominator.
    #[doc(hidden)]
    fn point_lift(p: &Self::Point) -> ([W<Self>; 3], W<Self>);
    /// The point's coordinates in this number, where it holds them.
    #[doc(hidden)]
    fn point_nums(p: &Self::Point) -> Option<[Self; 3]>;

    /// [`quad::plane_plane_cylinder`]: a number whose meets are remembered looks them up.
    #[doc(hidden)]
    fn plane_plane_cylinder(
        p: &[Self; 4],
        q: &[Self; 4],
        origin: &[Self; 3],
        dir: &[Self; 3],
        r2: &Self::Square,
    ) -> Option<CylinderMeet<Self>> {
        quad::plane_plane_cylinder_uncached(p, q, origin, dir, r2)
    }
    /// [`cylinder_pair::plane_cylinder_pair`], the same way.
    #[doc(hidden)]
    fn plane_cylinder_pair(
        plane: &[Self; 4],
        c0: &Cylinder<Self>,
        c1: &Cylinder<Self>,
    ) -> PairMeet {
        cylinder_pair::plane_cylinder_pair_uncached(plane, c0, c1)
    }
    /// [`Frame::ruling_of`], looked up first.
    #[doc(hidden)]
    fn ruling_of(frame: &Frame<Self>, p: &[NumDef; 3]) -> (Ruling, NumDef);

    #[doc(hidden)]
    fn is_nought(&self) -> bool {
        self.orient() == Orient::Zero
    }
    /// `0 − x`.
    #[doc(hidden)]
    fn negated(&self) -> Option<Self> {
        Self::int(0).checked_sub(self)
    }
    /// `1/x`; `None` where `x` is zero.
    #[doc(hidden)]
    fn recip(&self) -> Option<Self> {
        Self::int(1).checked_div(self)
    }
    #[doc(hidden)]
    fn noughts<const K: usize>() -> [Self; K] {
        core::array::from_fn(|_| Self::int(0))
    }
    #[doc(hidden)]
    fn lesser(self, o: Self) -> Self {
        if o.order(&self).is_lt() { o } else { self }
    }
    #[doc(hidden)]
    fn greater(self, o: Self) -> Self {
        if o.order(&self).is_gt() { o } else { self }
    }
}

/// Arithmetic that always answers: a number with no width.
#[doc(hidden)]
pub trait Exact: Clone + core::fmt::Debug + 'static {
    fn int(v: i128) -> Self;
    fn plus(&self, o: &Self) -> Self;
    fn minus(&self, o: &Self) -> Self;
    fn times(&self, o: &Self) -> Self;
    fn negated(&self) -> Self;
    fn orient(&self) -> Orient;
    fn order(&self, o: &Self) -> Ordering;
}

/// A number with no width and no denominator: [`BigInt`], or a [`NumDef`], which keeps its own.
#[doc(hidden)]
pub trait Whole: Exact {
    /// Whether the two are one value, as far as that shows without working anything out: `false`
    /// promises nothing.
    fn seen_same(&self, o: &Self) -> bool;
    /// [`Num::to_f64`].
    fn to_f64(&self) -> f64;
    /// [`W::root_sign`].
    fn root_sign<const R: usize, const K: usize>(rad: [&Self; R], x: [&Self; K]) -> Orient;
}

/// A number with no width that divides: [`BigRat`], or a [`NumDef`].
#[doc(hidden)]
pub trait Field: Exact {
    /// `self / o`, `o` not zero.
    fn over(&self, o: &Self) -> Self;
    /// Whether the two are one value, however each is spelled.
    fn same(&self, o: &Self) -> bool;
    fn of_rational(q: &BigRat) -> Self;
    /// The number as a statement.
    fn stated(&self) -> NumDef;
    /// The number as an interval at `bits` bits.
    fn near(&self, bits: usize) -> Option<HpBounded>;
}

/// [`Num::Whole`] with operators, so a kernel's formula reads as one.
#[doc(hidden)]
#[derive(Clone, Debug)]
pub struct W<N: Num>(pub(crate) N::Whole);

impl<N: Num> W<N> {
    #[inline]
    pub(crate) fn int(v: i128) -> Self {
        W(Exact::int(v))
    }
    #[inline]
    pub(crate) fn orient(&self) -> Orient {
        self.0.orient()
    }
    #[inline]
    pub(crate) fn is_nought(&self) -> bool {
        self.orient() == Orient::Zero
    }
    #[inline]
    pub(crate) fn order(&self, o: &Self) -> Ordering {
        self.0.order(&o.0)
    }
    #[inline]
    pub(crate) fn same(&self, o: &Self) -> bool {
        self.order(o) == Ordering::Equal
    }
    #[inline]
    pub(crate) fn seen_same(&self, o: &Self) -> bool {
        self.0.seen_same(&o.0)
    }

    /// **The sign of `Σ x[mask]·Π √rad[i]`**, the product over the bits `i` of `mask` — an element of
    /// the tower of square roots over the radicands, none of them negative. Total, and a radicand of
    /// zero is that root silenced.
    pub(crate) fn root_sign<const R: usize, const K: usize>(
        rad: [&Self; R],
        x: [&Self; K],
    ) -> Orient {
        debug_assert!(
            rad.iter().all(|r| r.orient() != Orient::Negative),
            "a radicand is not negative"
        );
        <N::Whole as Whole>::root_sign(rad.map(|r| &r.0), x.map(|c| &c.0))
    }
}

/// [`Num::Square`] with operators, as [`W`] is.
#[doc(hidden)]
#[derive(Clone, Debug)]
pub struct Q<N: Num>(pub(crate) N::Square);

impl<N: Num> Q<N> {
    #[inline]
    pub(crate) fn of(v: &N) -> Self {
        Q(v.wide())
    }
    #[inline]
    pub(crate) fn int(v: i128) -> Self {
        Q(Exact::int(v))
    }
    #[inline]
    pub(crate) fn zero() -> Self {
        Q::int(0)
    }
    #[inline]
    pub(crate) fn one() -> Self {
        Q::int(1)
    }
    #[inline]
    pub(crate) fn orient(&self) -> Orient {
        self.0.orient()
    }
    #[inline]
    pub(crate) fn is_zero(&self) -> bool {
        self.orient() == Orient::Zero
    }
    #[inline]
    pub(crate) fn order(&self, o: &Self) -> Ordering {
        self.0.order(&o.0)
    }
    #[inline]
    pub(crate) fn same(&self, o: &Self) -> bool {
        self.0.same(&o.0)
    }
    #[inline]
    pub(crate) fn recip(&self) -> Self {
        &Q::one() / self
    }
}

macro_rules! operators {
    ($t:ident: $($op:ident $f:ident $by:ident),*) => {$(
        impl<N: Num> core::ops::$op<&$t<N>> for &$t<N> {
            type Output = $t<N>;
            #[inline]
            fn $f(self, o: &$t<N>) -> $t<N> {
                $t(self.0.$by(&o.0))
            }
        }
        impl<N: Num> core::ops::$op<$t<N>> for &$t<N> {
            type Output = $t<N>;
            #[inline]
            fn $f(self, o: $t<N>) -> $t<N> {
                self.$f(&o)
            }
        }
        impl<N: Num> core::ops::$op<&$t<N>> for $t<N> {
            type Output = $t<N>;
            #[inline]
            fn $f(self, o: &$t<N>) -> $t<N> {
                (&self).$f(o)
            }
        }
        impl<N: Num> core::ops::$op<$t<N>> for $t<N> {
            type Output = $t<N>;
            #[inline]
            fn $f(self, o: $t<N>) -> $t<N> {
                (&self).$f(&o)
            }
        }
    )*
        impl<N: Num> core::ops::Neg for &$t<N> {
            type Output = $t<N>;
            #[inline]
            fn neg(self) -> $t<N> {
                $t(self.0.negated())
            }
        }
        impl<N: Num> core::ops::Neg for $t<N> {
            type Output = $t<N>;
            #[inline]
            fn neg(self) -> $t<N> {
                -&self
            }
        }
    };
}
operators!(W: Add add plus, Sub sub minus, Mul mul times);
operators!(Q: Add add plus, Sub sub minus, Mul mul times, Div div over);

impl Num for Rat {
    fn sealed() -> sealed::Token {
        sealed::Token
    }
    type Whole = BigInt;
    type Square = BigRat;
    type Point = MeetPoint;
    type Name = crate::PlaneName;
    fn name_same(a: &Self::Name, b: &Self::Name) -> bool {
        a == b
    }
    fn name_row(n: &Self::Name) -> Option<&[Self; 4]> {
        n.narrow()
    }
    fn name_zeros(n: &Self::Name) -> [bool; 3] {
        n.normal_zeros()
    }
    fn name_along(n: &Self::Name, v: &[Self; 3]) -> Orient {
        let [a, b, c, _] = n.coeff_ints();
        crate::normal_sense(&[a, b, c], *v)
    }
    fn name_side(n: &Self::Name, p: &[Self; 3]) -> Orient {
        crate::plane_residual_sign(n, *p).cmp(&0).into()
    }
    fn near(&self, bits: usize) -> HpBounded {
        HpBounded::of_rat(*self, bits)
    }
    fn quad_near(q: &quad::QuadVal, bits: usize) -> Option<HpBounded> {
        crate::realize::quad_hp_rat(q, bits)
    }
    fn quad_num(q: &quad::QuadVal) -> Option<Self> {
        q.as_rat()
    }
    fn meet(p: [[Self; 4]; 3]) -> Option<[Self; 3]> {
        crate::three_planes_rat(p)
    }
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
    #[inline]
    fn checked_div(&self, o: &Self) -> Option<Self> {
        Rat::checked_mul(*self, Rat::new(o.denom(), o.numer())?)
    }
    #[inline]
    fn same(&self, o: &Self) -> bool {
        self == o
    }
    #[inline]
    fn order(&self, o: &Self) -> Ordering {
        self.cmp(o)
    }
    #[inline]
    fn of_rat(q: Rat) -> Self {
        q
    }
    #[inline]
    fn rat(&self) -> Option<Rat> {
        Some(*self)
    }
    #[inline]
    fn square_rat(r2: &BigRat) -> Option<BigRat> {
        Some(r2.clone())
    }
    #[inline]
    fn to_f64(&self) -> f64 {
        Rat::to_f64(*self)
    }
    #[inline]
    fn bounded(&self) -> Bounded {
        Bounded::of_rat(*self)
    }
    #[inline]
    fn squared(&self) -> BigRat {
        BigRat::square_of(*self)
    }
    fn square_root(r2: &BigRat) -> Option<Self> {
        crate::sqrt_rat_big(r2)
    }
    fn root_above(&self) -> Option<Self> {
        crate::sqrt_upper_rat(*self)
    }
    fn root_recip(&self) -> Option<Self> {
        crate::inv_sqrt_rat(*self)
    }
    fn primitive<const K: usize>(v: [Self; K]) -> Option<[Self; K]> {
        crate::orient::primitive_rat(v)
    }
    fn lift<const K: usize>(v: &[Self; K]) -> ([W<Rat>; K], W<Rat>) {
        let (num, den) = crate::bigkernel::lift(v);
        (num.map(W), W(den))
    }
    #[inline]
    fn ratio(&self) -> (W<Rat>, W<Rat>) {
        (W(self.numer().into()), W(self.denom().into()))
    }
    fn stated(&self) -> NumDef {
        NumDef::from(*self)
    }
    #[inline]
    fn wide(&self) -> BigRat {
        BigRat::from_rat(*self)
    }
    #[inline]
    fn square_lift(r2: &BigRat) -> (W<Rat>, W<Rat>) {
        (W(r2.numer().clone()), W(r2.denom().clone()))
    }
    #[inline]
    fn square_num(r2: &BigRat) -> Option<Self> {
        r2.narrow()
    }
    fn point(num: [W<Rat>; 3], den: W<Rat>) -> MeetPoint {
        crate::meet::reduced(num.map(|x| x.0), den.0)
    }
    #[inline]
    fn point_at(p: [Rat; 3]) -> MeetPoint {
        MeetPoint::Narrow(p)
    }
    #[inline]
    fn point_of(p: MeetPoint) -> MeetPoint {
        p
    }
    fn point_lift(p: &MeetPoint) -> ([W<Rat>; 3], W<Rat>) {
        let (num, den) = p.lift();
        (num.map(W), W(den))
    }
    fn point_nums(p: &MeetPoint) -> Option<[Rat; 3]> {
        p.narrow().copied()
    }
    fn plane_plane_cylinder(
        p: &[Self; 4],
        q: &[Self; 4],
        origin: &[Self; 3],
        dir: &[Self; 3],
        r2: &BigRat,
    ) -> Option<CylinderMeet> {
        quad::plane_plane_cylinder_recalled(p, q, origin, dir, r2)
    }
    fn plane_cylinder_pair(plane: &[Rat; 4], c0: &CylinderRat, c1: &CylinderRat) -> PairMeet {
        cylinder_pair::plane_cylinder_pair_recalled(plane, c0, c1)
    }
    fn ruling_of(frame: &Frame, p: &[NumDef; 3]) -> (Ruling, NumDef) {
        thread_local!(static RULINGS: Rulings<Rat> = Rulings::default());
        frame.ruling_recalled(&RULINGS, p)
    }
}

impl Num for NumDef {
    fn sealed() -> sealed::Token {
        sealed::Token
    }
    type Whole = NumDef;
    type Square = NumDef;
    type Point = [NumDef; 3];
    type Name = [NumDef; 4];
    fn name_same(a: &Self::Name, b: &Self::Name) -> bool {
        a.iter().zip(b).all(|(x, y)| Num::same(x, y))
    }
    fn name_row(n: &Self::Name) -> Option<&[Self; 4]> {
        Some(n)
    }
    fn name_zeros(n: &Self::Name) -> [bool; 3] {
        core::array::from_fn(|k| n[k].is_nought())
    }
    fn name_along(n: &Self::Name, v: &[Self; 3]) -> Orient {
        dot_sign(normal(n), v)
    }
    fn name_side(n: &Self::Name, p: &[Self; 3]) -> Orient {
        point_side(n, p)
    }
    fn near(&self, bits: usize) -> HpBounded {
        self.hp(bits).unwrap_or_else(|| {
            let nought = HpBounded::of_rat(Rat::from_int(0), bits);
            HpBounded::new(nought.value, crate::Mag::of(f64::INFINITY))
        })
    }
    fn quad_near(q: &quad::QuadVal<NumDef>, bits: usize) -> Option<HpBounded> {
        NumDef::from(q).hp(bits)
    }
    fn quad_num(q: &quad::QuadVal<NumDef>) -> Option<Self> {
        Some(NumDef::from(q))
    }
    fn meet(p: [[Self; 4]; 3]) -> Option<[Self; 3]> {
        crate::three_planes([&p[0], &p[1], &p[2]])
    }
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
    fn checked_div(&self, o: &Self) -> Option<Self> {
        self.div(o)
    }
    fn same(&self, o: &Self) -> bool {
        self.same_statement(o) || self.cmp_value(o) == Ordering::Equal
    }
    fn order(&self, o: &Self) -> Ordering {
        self.cmp_value(o)
    }
    fn of_rat(q: Rat) -> Self {
        NumDef::from(q)
    }
    fn rat(&self) -> Option<Rat> {
        self.as_rat()?.narrow()
    }
    fn square_rat(r2: &NumDef) -> Option<BigRat> {
        r2.as_rat().cloned()
    }
    fn to_f64(&self) -> f64 {
        (self.lower_f64() + self.upper_f64()) / 2.0
    }
    fn bounded(&self) -> Bounded {
        // Under 2⁻²⁰⁰ a product of four such numbers could leave the normal range, which
        // [`Bounded`]'s arithmetic rests on.
        let smallest = 2.0_f64.powi(-200);
        match self.nearest_f64() {
            Some(v) if v == 0.0 || v.abs() >= smallest => Bounded::new(v, Bounded::round_off(v)),
            _ => Bounded::new(0.0, f64::INFINITY),
        }
    }
    fn squared(&self) -> NumDef {
        self.mul(self)
    }
    fn square_root(r2: &NumDef) -> Option<Self> {
        r2.sqrt()
    }
    // A rational as a rational does it, so the two numbers agree where both answer. Any other
    // root is rounded up too: an exact one would be a root over whatever reads the bound.
    fn root_above(&self) -> Option<Self> {
        let above = match self.rat() {
            Some(q) => crate::sqrt_upper_rat(q),
            None => Rat::try_from_f64(self.sqrt()?.upper_f64()),
        };
        above.map(NumDef::from).or_else(|| self.sqrt())
    }
    fn root_recip(&self) -> Option<Self> {
        match self.sign() {
            Orient::Positive => <Self as Num>::int(1).checked_div(&self.sqrt()?),
            _ => None,
        }
    }
    fn primitive<const K: usize>(v: [Self; K]) -> Option<[Self; K]> {
        let small = (|| {
            let mut q = [Rat::from_int(0); K];
            for (q, x) in q.iter_mut().zip(&v) {
                *q = x.rat()?;
            }
            crate::orient::primitive_rat(q)
        })();
        Some(small.map_or(v, |p| p.map(NumDef::from)))
    }
    fn lift<const K: usize>(v: &[Self; K]) -> ([W<NumDef>; K], W<NumDef>) {
        (v.clone().map(W), W::int(1))
    }
    fn ratio(&self) -> (W<NumDef>, W<NumDef>) {
        (W(self.clone()), W::int(1))
    }
    fn stated(&self) -> NumDef {
        self.clone()
    }
    fn wide(&self) -> NumDef {
        self.clone()
    }
    fn square_lift(r2: &NumDef) -> (W<NumDef>, W<NumDef>) {
        r2.ratio()
    }
    fn square_num(r2: &NumDef) -> Option<Self> {
        Some(r2.clone())
    }
    fn point(num: [W<NumDef>; 3], den: W<NumDef>) -> [NumDef; 3] {
        num.map(|x| x.0.div(&den.0).expect("the denominator is not zero"))
    }
    fn point_at(p: [NumDef; 3]) -> [NumDef; 3] {
        p
    }
    fn point_of(p: MeetPoint) -> [NumDef; 3] {
        let (num, den) = p.lift();
        num.map(|x| NumDef::rat(BigRat(num_rational::Ratio::new(x, den.clone()))))
    }
    fn point_lift(p: &[NumDef; 3]) -> ([W<NumDef>; 3], W<NumDef>) {
        Self::lift(p)
    }
    fn point_nums(p: &[NumDef; 3]) -> Option<[NumDef; 3]> {
        Some(p.clone())
    }
    fn ruling_of(frame: &Frame<NumDef>, p: &[NumDef; 3]) -> (Ruling, NumDef) {
        thread_local!(static RULINGS: Rulings<NumDef> = Rulings::default());
        frame.ruling_recalled(&RULINGS, p)
    }
}

impl Exact for BigInt {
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
    fn negated(&self) -> Self {
        -self
    }
    #[inline]
    fn orient(&self) -> Orient {
        big_orient(self)
    }
    #[inline]
    fn order(&self, o: &Self) -> Ordering {
        self.cmp(o)
    }
}

impl Whole for BigInt {
    #[inline]
    fn seen_same(&self, o: &Self) -> bool {
        self == o
    }
    fn to_f64(&self) -> f64 {
        num_traits::ToPrimitive::to_f64(self).expect("a whole number has a nearest `f64`")
    }
    fn root_sign<const R: usize, const K: usize>(rad: [&Self; R], x: [&Self; K]) -> Orient {
        let zero = rad.map(num_traits::Zero::is_zero);
        sign_in(&rad.map(core::slice::from_ref), &zero, &x)
    }
}

impl Exact for BigRat {
    #[inline]
    fn int(v: i128) -> Self {
        BigRat::from_rat(Rat::from_int(v))
    }
    #[inline]
    fn plus(&self, o: &Self) -> Self {
        BigRat(&self.0 + &o.0)
    }
    #[inline]
    fn minus(&self, o: &Self) -> Self {
        BigRat(&self.0 - &o.0)
    }
    #[inline]
    fn times(&self, o: &Self) -> Self {
        BigRat(&self.0 * &o.0)
    }
    #[inline]
    fn negated(&self) -> Self {
        BigRat(-&self.0)
    }
    #[inline]
    fn orient(&self) -> Orient {
        big_orient(self.numer())
    }
    #[inline]
    fn order(&self, o: &Self) -> Ordering {
        self.0.cmp(&o.0)
    }
}

impl Field for BigRat {
    #[inline]
    fn over(&self, o: &Self) -> Self {
        BigRat(&self.0 / &o.0)
    }
    #[inline]
    fn same(&self, o: &Self) -> bool {
        self == o
    }
    #[inline]
    fn of_rational(q: &BigRat) -> Self {
        q.clone()
    }
    #[inline]
    fn stated(&self) -> NumDef {
        NumDef::rat(self.clone())
    }
    fn near(&self, bits: usize) -> Option<HpBounded> {
        let whole = |n: &BigInt| HpBounded::of_bigint(n, bits);
        whole(self.numer()).div_exact(&whole(self.denom()), bits)
    }
}

impl Exact for NumDef {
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
    fn negated(&self) -> Self {
        self.neg()
    }
    fn orient(&self) -> Orient {
        self.sign()
    }
    fn order(&self, o: &Self) -> Ordering {
        self.cmp_value(o)
    }
}

impl Field for NumDef {
    fn over(&self, o: &Self) -> Self {
        self.div(o).expect("the divisor is not zero")
    }
    fn same(&self, o: &Self) -> bool {
        Num::same(self, o)
    }
    fn of_rational(q: &BigRat) -> Self {
        NumDef::rat(q.clone())
    }
    fn stated(&self) -> NumDef {
        self.clone()
    }
    fn near(&self, bits: usize) -> Option<HpBounded> {
        self.hp(bits)
    }
}

impl Whole for NumDef {
    fn seen_same(&self, o: &Self) -> bool {
        self.same_statement(o)
    }
    fn to_f64(&self) -> f64 {
        Num::to_f64(self)
    }
    fn root_sign<const R: usize, const K: usize>(rad: [&Self; R], x: [&Self; K]) -> Orient {
        let root = rad.map(|r| r.sqrt().expect("a radicand is not negative"));
        let mut sum: NumDef = Num::int(0);
        for (mask, c) in x.into_iter().enumerate() {
            let term = (root.iter().enumerate())
                .filter(|(i, _)| mask >> i & 1 == 1)
                .fold(c.clone(), |t, (_, r)| t.mul(r));
            sum = sum.add(&term);
        }
        sum.sign()
    }
}

/// `x × y` over whole numbers.
pub(crate) fn whole_cross<N: Num>(x: &[W<N>; 3], y: &[W<N>; 3]) -> [W<N>; 3] {
    let t = |i: usize, j: usize| &x[i] * &y[j] - &x[j] * &y[i];
    [t(1, 2), t(2, 0), t(0, 1)]
}

/// `x · y` over whole numbers.
pub(crate) fn whole_dot<N: Num>(x: &[W<N>; 3], y: &[W<N>; 3]) -> W<N> {
    &x[0] * &y[0] + &x[1] * &y[1] + &x[2] * &y[2]
}

/// The normal of a plane's coefficients, stated or lifted.
#[inline]
pub(crate) fn normal<T>(c: &[T; 4]) -> &[T; 3] {
    c.first_chunk().expect("three of four")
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
#[inline]
pub fn parallel<N: Num>(a: &[N; 3], b: &[N; 3]) -> bool {
    match cross3(a, b) {
        Some(c) => c.iter().all(N::is_nought),
        None => parallel_whole(a, b),
    }
}

/// Whether two vectors hold the same values.
#[inline]
pub fn same_all<N: Num, const K: usize>(a: &[N; K], b: &[N; K]) -> bool {
    a.iter().zip(b).all(|(x, y)| x.same(y))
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
#[inline]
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
#[inline]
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

/// **Which way `a → b → c` turns in the plane** — [`Orient::Positive`] counter-clockwise, exactly and
/// always: the checked determinant first, then [`orient2d_whole`].
#[inline]
pub fn orient2d<N: Num>(a: &[N; 2], b: &[N; 2], c: &[N; 2]) -> Orient {
    let narrow = || {
        let (u, v) = (vec_sub(b, a)?, vec_sub(c, a)?);
        u[0].checked_mul(&v[1])?
            .checked_sub(&u[1].checked_mul(&v[0])?)
    };
    match narrow() {
        Some(t) => t.orient(),
        None => orient2d_whole(a, b, c),
    }
}

/// [`orient2d`]'s unbounded arm, always taken: each point over its own positive denominator, which
/// multiplies the determinant by a positive number.
pub(crate) fn orient2d_whole<N: Num>(a: &[N; 2], b: &[N; 2], c: &[N; 2]) -> Orient {
    let ((pa, da), (pb, db), (pc, dc)) = (N::lift(a), N::lift(b), N::lift(c));
    let edge = |q: &[W<N>; 2], dq: &W<N>| -> [W<N>; 2] {
        core::array::from_fn(|i| &q[i] * &da - &pa[i] * dq)
    };
    let (u, v) = (edge(&pb, &db), edge(&pc, &dc));
    (&u[0] * &v[1] - &u[1] * &v[0]).orient()
}

/// **Which side of the plane `c·(x, 1) = 0` the point `p` is on** — the sign of
/// `c₀·x + c₁·y + c₂·z + c₃`, for coefficients as they come: any scale, any denominators, a name
/// or a plane nobody canonicalized. [`Orient::Zero`] exactly when `p` is on the plane.
///
/// Total: the dot product of `c` with `(p, 1)`, which is [`dot_sign`]'s question.
#[inline]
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
#[inline]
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
#[inline]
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
#[inline]
pub fn vec_add<N: Num, const K: usize>(a: &[N; K], b: &[N; K]) -> Option<[N; K]> {
    let mut out = a.clone();
    for (k, x) in out.iter_mut().enumerate() {
        *x = a[k].checked_add(&b[k])?;
    }
    Some(out)
}

/// `a − b` component-wise — `None` when any component overflows.
#[inline]
pub fn vec_sub<N: Num, const K: usize>(a: &[N; K], b: &[N; K]) -> Option<[N; K]> {
    let mut out = a.clone();
    for (k, x) in out.iter_mut().enumerate() {
        *x = a[k].checked_sub(&b[k])?;
    }
    Some(out)
}

/// `k·v` component-wise — `None` when any component overflows.
#[inline]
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
#[inline]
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

/// [`plane_coeffs_at`] at the smallest scale the number has for it, its first nonzero coefficient
/// positive — one statement per plane, whatever way and length `n` has, where the number has such a
/// scale.
pub fn plane_through<N: Num>(n: &[N; 3], p: &[N; 3]) -> Option<[N; 4]> {
    let c = N::primitive(plane_coeffs_at(n, p)?)?;
    let first = c.iter().map(N::orient).find(|&o| o != Orient::Zero);
    if first == Some(Orient::Negative) {
        return vec_neg(&c);
    }
    Some(c)
}

#[cfg(test)]
#[path = "tests/turned.rs"]
pub(crate) mod turned;
