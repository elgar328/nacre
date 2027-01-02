//! **The integers a tower stands on** — [`Ring`], what the sign machinery asks of a coefficient.
//! [`BigInt`] answers for a statement of rationals, radicals and roots, and [`Int`] for one that
//! holds the cosine of an angle, as [`super::modular::Image`] does without writing the number out.
//! The machinery is written once over the trait; which of them a statement is asked over is about
//! cost, and the answers agree.

use crate::turn::Int;
use crate::{Angle, HpBounded, Orient, big_orient};
use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{One, Zero};

/// **A ring may stop.** One is asked only for so many products ([`crate::turn::within`]); another
/// takes for zero what it has not proved to be ([`super::modular`]). From then on its numbers mean
/// nothing and a sign is zero: a recursion over them keeps its lengths and ends, and who asked
/// learns of it at the door ([`super::compile::exact_sign`]). In between, only what such a number
/// would break — a division — asks whether it has.
pub(crate) trait Ring: Clone + PartialEq {
    /// May a number hold a turn? Products of such numbers are large, so a sign over them is asked
    /// of intervals first even where no polynomial's root is under it ([`super::tower::sign_of`]).
    const TURNS: bool;
    /// Does it take for zero what it has not proved to be? A zero at a root is then told by the
    /// root's conjugates ([`super::conjugates`]) and not by a remainder sequence, whose numbers grow
    /// at every step: what this ring pays for is how large a number is. Written out, either costs about
    /// what the other does; over whole numbers the sequence is the cheaper by far.
    const SUPPOSES: bool = false;
    /// Is what was worked out since the ring was taken up to be thrown away?
    fn stopped() -> bool {
        false
    }
    /// **A ring that supposes has no answer past this**: one of its zeros gave a shape no true number
    /// gives, or what is asked is more than it tells. Such a ring stops. Says whether the ring is
    /// stopped.
    fn halt() -> bool {
        Self::stopped()
    }
    /// The sign that `ask` reads off intervals, if they tell it. A ring that answers one statement
    /// several times over has the intervals the first time only.
    fn told(ask: impl FnOnce() -> Option<bool>) -> Option<bool> {
        #[cfg(test)]
        if super::UNTOLD.get() {
            return None;
        }
        ask()
    }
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
    fn hp(&self, prec: usize) -> HpBounded {
        HpBounded::of_bigint(self, prec)
    }
}

impl Ring for Int {
    const TURNS: bool = true;
    fn stopped() -> bool {
        crate::turn::spent()
    }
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
    fn hp(&self, prec: usize) -> HpBounded {
        Int::hp(self, prec)
    }
}
