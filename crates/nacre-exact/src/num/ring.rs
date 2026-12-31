//! **The integers a tower stands on** — [`Ring`], what the sign machinery asks of a coefficient.
//! [`BigInt`] answers for a statement of rationals, radicals and roots, and [`Int`] for one that
//! holds the cosine of an angle. The machinery is written once over the trait; which of the two a
//! statement is asked over is about cost, and the answers agree.

use crate::turn::Int;
use crate::{Angle, HpBounded, Orient, big_orient};
use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{One, Signed, Zero};

pub(crate) trait Ring: Clone + PartialEq {
    /// May a number hold a turn? Products of such numbers are large, so a sign over them is asked
    /// of intervals first.
    const TURNS: bool;
    fn of(v: &BigInt) -> Self;
    fn nought() -> Self;
    fn unit() -> Self;
    /// `2cos` of an angle a statement holds ([`super::NumDef::cos_sin`]).
    fn two_cos(angle: Angle) -> Self;
    /// The integer this is, where it is one.
    fn whole(&self) -> Option<&BigInt>;
    fn is_nought(&self) -> bool;
    fn orient(&self) -> Orient;
    fn gain(&mut self, o: &Self);
    fn lose(&mut self, o: &Self);
    fn times(&self, o: &Self) -> Self;
    fn negated(&self) -> Self;
    fn scaled(&self, k: &BigInt) -> Self;
    /// The greatest integer that divides both `g` and this.
    fn common(&self, g: &BigInt) -> BigInt;
    /// Divided by an integer that divides it.
    fn shrink(&mut self, k: &BigInt);
    /// The rational ratio of two numbers that are not zero: `(s, t)` without a common factor and
    /// `s > 0`, with `s·self = t·o`.
    fn ratio(&self, o: &Self) -> Option<(BigInt, BigInt)>;
    /// The value at `prec` bits with the error it carries.
    fn hp(&self, prec: usize) -> HpBounded;
}

impl Ring for BigInt {
    const TURNS: bool = false;
    fn of(v: &BigInt) -> Self {
        v.clone()
    }
    fn nought() -> Self {
        Zero::zero()
    }
    fn unit() -> Self {
        One::one()
    }
    fn two_cos(_: Angle) -> Self {
        unreachable!("a statement that holds an angle is asked over the integers with turns")
    }
    fn whole(&self) -> Option<&BigInt> {
        Some(self)
    }
    fn is_nought(&self) -> bool {
        self.is_zero()
    }
    fn orient(&self) -> Orient {
        big_orient(self)
    }
    fn gain(&mut self, o: &Self) {
        *self += o;
    }
    fn lose(&mut self, o: &Self) {
        *self -= o;
    }
    fn times(&self, o: &Self) -> Self {
        self * o
    }
    fn negated(&self) -> Self {
        -self
    }
    fn scaled(&self, k: &BigInt) -> Self {
        self * k
    }
    fn common(&self, g: &BigInt) -> BigInt {
        g.gcd(self)
    }
    fn shrink(&mut self, k: &BigInt) {
        *self /= k;
    }
    fn ratio(&self, o: &Self) -> Option<(BigInt, BigInt)> {
        let g = self.gcd(o);
        let (s, t) = (o / &g, self / &g);
        Some(if s.is_negative() { (-s, -t) } else { (s, t) })
    }
    fn hp(&self, prec: usize) -> HpBounded {
        HpBounded::of_bigint(self, prec)
    }
}

impl Ring for Int {
    const TURNS: bool = true;
    fn of(v: &BigInt) -> Self {
        v.clone().into()
    }
    fn nought() -> Self {
        BigInt::zero().into()
    }
    fn unit() -> Self {
        BigInt::one().into()
    }
    fn two_cos(angle: Angle) -> Self {
        Int::two_cos(angle).expect("the door gave the statement its angle")
    }
    fn whole(&self) -> Option<&BigInt> {
        self.as_whole()
    }
    fn is_nought(&self) -> bool {
        self.is_zero()
    }
    fn orient(&self) -> Orient {
        self.sign()
    }
    fn gain(&mut self, o: &Self) {
        self.add_assign(o);
    }
    fn lose(&mut self, o: &Self) {
        self.sub_assign(o);
    }
    fn times(&self, o: &Self) -> Self {
        self.mul(o)
    }
    fn negated(&self) -> Self {
        self.neg()
    }
    fn scaled(&self, k: &BigInt) -> Self {
        Int::scaled(self, k)
    }
    fn common(&self, g: &BigInt) -> BigInt {
        g.gcd(&self.content())
    }
    fn shrink(&mut self, k: &BigInt) {
        *self = self.over(k);
    }
    fn ratio(&self, o: &Self) -> Option<(BigInt, BigInt)> {
        Int::ratio(self, o)
    }
    fn hp(&self, prec: usize) -> HpBounded {
        Int::hp(self, prec)
    }
}
