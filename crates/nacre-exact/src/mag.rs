//! [`Mag`] — a non-negative upper bound that does not run out of exponent range — and
//! [`MagLo`], its lower-bound twin.
//!
//! **Why not `f64`.** Every error radius in the judgment path is proportional to `2⁻ᵖʳᵉᶜ`, and the
//! precision ladder climbs. At 2048 bits that factor is `≈1e-617`, which underflows an `f64` to
//! `0` — and a radius of zero says *"this value is exact"*, so the interval declares a sign it has
//! not earned. That is the same failure as a collapsed declare-0 floor, in new clothes. The
//! mantissa needed for a radius is tiny (a handful of bits buys a bound within a percent), but the
//! **exponent** must survive, so this splits them: `m · 2^e` with `e: i64`.
//!
//! **Every operation rounds the way its result bounds.** A bound that rounds to nearest can land
//! on the wrong side of the quantity it bounds, and one such step is enough to turn "cannot
//! decide" into a wrong answer. A [`Mag`] rounds away from zero: each result is inflated by a
//! relative `2·ε`, which covers the `f64` rounding of the bound arithmetic itself. A [`MagLo`]
//! rounds toward zero. The two are separate types so that an upper bound standing where a lower
//! one must — a divisor, the minuend of a difference that has to stay positive, a floor — does not
//! compile.

use astro_float::BigFloat;

/// A non-negative upper bound, `m · 2^e` with `m ∈ [0.5, 1)` when nonzero. A caller reads it
/// ([`Mag::upper_f64`], [`Mag::exp2`], [`Mag::lt`]).
///
/// Comparison and arithmetic are **conservative**: the stored value is never smaller than the
/// quantity it bounds.
// Its arithmetic is the judge's, `#[doc(hidden)]`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Mag {
    m: f64,
    e: i64,
}

/// `x = m · 2^e` with `m ∈ [0.5, 1)`, for finite `x > 0`.
fn frexp(x: f64) -> (f64, i64) {
    debug_assert!(x > 0.0 && x.is_finite());
    let bits = x.to_bits();
    let raw = ((bits >> 52) & 0x7ff) as i64;
    if raw == 0 {
        // Subnormal: scale into the normal range and correct the exponent.
        let (m, e) = frexp(x * 2f64.powi(64));
        (m, e - 64)
    } else {
        // Replace the biased exponent with the one that puts the mantissa in [0.5, 1).
        let m = f64::from_bits((bits & !(0x7ffu64 << 52)) | (1022u64 << 52));
        (m, raw - 1022)
    }
}

/// **The bound of what has none** — an infinite or NaN reading. Its exponent is past every `f64`
/// (so [`Mag::upper_f64`] reads it as infinite, and an allowance built on it proves nothing apart)
/// and far inside `i64`. It absorbs: a sum or product it enters, or a quotient it is the dividend
/// of, is itself, whatever the other operand — except a product with an exact zero, which is zero
/// (an exact quantity's error times anything is none). A lower bound read from it is zero
/// ([`MagLo::fraction_of`], [`MagLo::over`]): what has no bound clears no threshold.
const UNBOUNDED: Mag = Mag { m: 0.5, e: 1 << 40 };

/// One step of relative inflation — enough to absorb the `f64` rounding of a single operation on
/// the mantissa, so a rounded-to-nearest result still bounds the true one.
const UP: f64 = 1.0 + 2.0 * f64::EPSILON;

/// Beyond this exponent gap the smaller addend cannot change the larger mantissa, so the sum is
/// the larger one inflated. Keeps `add` free of `2^-de` underflow.
const GAP: i64 = 60;

/// Exactly `2^k`, built from the exponent field.
///
/// `2f64.powi(k)` with a **runtime** `k` is not a constant fold — it is `__powidf2`, a
/// square-and-multiply loop, which a profile of a rotated boolean found at **2.1% of the whole
/// run** (`Mag`'s arithmetic totalled 7.6%, for a type that is two f64s of bookkeeping). A power of
/// two is one exponent field, so this is a shift and a load.
///
/// Callers stay inside `|k| <= GAP`, far from the subnormal edge, so the result is always normal
/// and always exact — the value is identical to `powi`'s, only cheaper.
#[inline]
fn pow2_f64(k: i64) -> f64 {
    debug_assert!(k.abs() <= GAP, "outside the range that keeps this normal");
    f64::from_bits(((1023 + k) as u64) << 52)
}

/// **`2^e` as an `f64` no smaller than it** — exact over the normal range, built from the exponent
/// field as [`pow2_f64`] is; below that range the smallest normal (`f64::MIN_POSITIVE`), above it
/// infinite (an infinite radius declines, never lies). The floor is there because a subnormal's
/// rounding error is a fixed half step, not a fraction of the value, so the relative arithmetic a
/// reader does with the result (`(… + upper) · (1 + 2ε)`) would not hold there;
/// [`crate::Bounded::round_off`] floors the same way.
///
/// Not `2f64.powi(e)`: with a runtime `e` that is `1 / 2^|e|`, whose denominator is infinite
/// below `2^-1023` — a zero, which says the bound is exact.
fn pow2_upper_f64(e: i64) -> f64 {
    match e {
        e if e < -1022 => f64::MIN_POSITIVE,
        e if e > 1023 => f64::INFINITY,
        e => f64::from_bits(((e + 1023) as u64) << 52),
    }
}

/// **An `f64` no smaller than `|x|`**, read from its exponent (`|x| < 2^exponent`) as
/// [`Mag::upper_f64`] reads a bound: `0.0` for an exact zero, the smallest normal below the normal
/// range, infinite for a value with no exponent (infinite or NaN — it has no bound). The `f64`
/// reading of the bound [`Mag::above`] carries, for the `f64` error arithmetic of the trig and
/// inverse-square-root realizations and of the judge's witness tol.
///
/// Not `Mag::above(x).upper_f64()`: [`Mag::above`] holds `2^exponent` with a mantissa of `0.5`,
/// which [`Mag::upper_f64`] reads as `2^(exponent + 1)` — one octave high for every nonzero `x`.
#[doc(hidden)]
pub fn bigfloat_upper_f64(x: &BigFloat) -> f64 {
    if x.is_zero() {
        return 0.0;
    }
    x.exponent()
        .map_or(f64::INFINITY, |e| pow2_upper_f64(i64::from(e)))
}

impl Mag {
    /// The bound `0` — used only where a quantity is *exactly* representable (a rational read at
    /// enough bits), never as a default.
    pub const ZERO: Mag = Mag { m: 0.0, e: 0 };

    /// Exactly `2^e`.
    #[doc(hidden)]
    pub fn pow2(e: i64) -> Mag {
        Mag { m: 0.5, e: e + 1 }
    }

    /// An upper bound on `|x| · 2^e`, one rounding step above it even where `x` is exact. Zero `x`
    /// gives [`Mag::ZERO`]; an infinite or NaN `x` has no bound, and gives one past every `f64`
    /// ([`Mag::upper_f64`] reads it as infinite) — a zero would say the quantity is exact.
    #[doc(hidden)]
    pub fn scaled(x: f64, e: i64) -> Mag {
        let x = x.abs();
        if x == 0.0 {
            return Mag::ZERO;
        }
        if !x.is_finite() {
            return UNBOUNDED;
        }
        let (m, me) = frexp(x);
        Mag { m, e: me + e }.inflate()
    }

    /// An upper bound on `|x|` — [`Mag::scaled`] at `e = 0`.
    #[doc(hidden)]
    pub fn of(x: f64) -> Mag {
        Mag::scaled(x, 0)
    }

    /// An upper bound on `|x|` from its exponent (`|x| < 2^exponent`) — [`Mag::ZERO`] for an
    /// exact zero, which has no magnitude to bound, and one past every `f64` for a value with no
    /// exponent (infinite or NaN), which has no bound. **The one `Mag` spelling of this reading**
    /// ([`bigfloat_upper_f64`] is its `f64` twin): the interval arithmetic, the trig and the
    /// inverse-square-root realizations all charge their rounding as a multiple of it. (A spelling
    /// without the zero guard charges an exact zero a rounding it never paid.)
    #[doc(hidden)]
    pub fn above(x: &BigFloat) -> Mag {
        match x.exponent() {
            _ if x.is_zero() => Mag::ZERO,
            Some(e) => Mag::pow2(i64::from(e)),
            None => UNBOUNDED,
        }
    }

    /// Is this bound zero? A zero bound asserts exactness, so callers that could be wrong about
    /// that must not produce one.
    pub fn is_zero(self) -> bool {
        self.m == 0.0
    }

    /// Is this the bound of what has none ([`UNBOUNDED`]), or one past it? A sum never falls below
    /// its larger operand, so it stays here without asking; a product or a quotient can, so they
    /// ask before the arithmetic.
    fn is_unbounded(self) -> bool {
        self.e >= UNBOUNDED.e
    }

    /// The least `e` with the bound below `2^e` — the reading `BigFloat::exponent` has of a value.
    pub(crate) fn exponent(self) -> i64 {
        if self.is_zero() { i64::MIN } else { self.e }
    }

    /// Round the mantissa away from zero by one relative step.
    fn inflate(self) -> Mag {
        if self.m == 0.0 {
            return self;
        }
        let m = self.m * UP;
        // The inflation can carry the mantissa to 1.0; renormalize rather than leave it out of range.
        if m >= 1.0 {
            Mag {
                m: m * 0.5,
                e: self.e + 1,
            }
        } else {
            Mag { m, e: self.e }
        }
    }

    /// An upper bound on `self + other`. Named apart from `std::ops::Add` on purpose: this
    /// rounds **away from zero**, which an operator would not lead a reader to expect.
    #[doc(hidden)]
    pub fn plus(self, other: Mag) -> Mag {
        if self.m == 0.0 {
            return other;
        }
        if other.m == 0.0 {
            return self;
        }
        let (big, small) = if self.e >= other.e {
            (self, other)
        } else {
            (other, self)
        };
        if big.e - small.e > GAP {
            return big.inflate();
        }
        let m = big.m + small.m * pow2_f64(small.e - big.e);
        let (nm, ne) = frexp(m);
        Mag {
            m: nm,
            e: ne + big.e,
        }
        .inflate()
    }

    /// An upper bound on `self · other`, rounded away from zero. See [`plus`](Self::plus).
    #[doc(hidden)]
    pub fn times(self, other: Mag) -> Mag {
        if self.m == 0.0 || other.m == 0.0 {
            return Mag::ZERO;
        }
        if self.is_unbounded() || other.is_unbounded() {
            return UNBOUNDED;
        }
        let (m, e) = frexp(self.m * other.m);
        Mag {
            m,
            e: e + self.e + other.e,
        }
        .inflate()
    }

    /// An upper bound on `self / d`, rounded away from zero. The divisor is a [`MagLo`]: dividing
    /// by an upper bound would understate the quotient. `None` when `d` is zero — there is no
    /// bound to give, and returning a large one would be a guess. A dividend with no bound gives
    /// none.
    #[doc(hidden)]
    pub fn over(self, d: MagLo) -> Option<Mag> {
        let d = d.0;
        if d.m == 0.0 {
            return None;
        }
        if self.is_unbounded() {
            return Some(UNBOUNDED);
        }
        if self.m == 0.0 {
            return Some(Mag::ZERO);
        }
        let (m, e) = frexp(self.m / d.m);
        Some(
            Mag {
                m,
                e: e + self.e - d.e,
            }
            .inflate(),
        )
    }

    /// Is this bound strictly below `other`? Two upper bounds compared — the wider of two radii, a
    /// radius against a floor.
    pub fn lt(self, other: Mag) -> bool {
        if self.m == 0.0 {
            return other.m != 0.0;
        }
        if other.m == 0.0 {
            return false;
        }
        (self.e, self.m) < (other.e, other.m)
    }

    /// The base-2 exponent, for reporting. `None` when the bound is zero.
    pub fn exp2(self) -> Option<i64> {
        (self.m != 0.0).then_some(self.e)
    }

    /// **An `f64` no smaller than this bound** — `2^e`, since the mantissa is below one: exact over
    /// the normal range, the smallest normal (`f64::MIN_POSITIVE`) below it, infinite above it.
    /// `0.0` only for the bound zero.
    pub fn upper_f64(self) -> f64 {
        // `pow2_upper_f64` is the reading, and says why it floors.
        self.exp2().map_or(0.0, pow2_upper_f64)
    }
}

/// The next `f64` toward zero from a positive normal `x` — the step [`MagLo`] takes where the
/// nearest-rounded result landed above the true one.
fn step_down(x: f64) -> f64 {
    debug_assert!(x.is_normal() && x > 0.0);
    f64::from_bits(x.to_bits() - 1)
}

/// A non-negative **lower** bound, `m · 2^e` as a [`Mag`] holds it: the stored value is never
/// larger than the quantity it bounds.
///
/// A lower bound stands where an upper one must not — a divisor ([`Mag::over`] takes only this),
/// the minuend of a difference that has to stay positive, a magnitude that has to be shown to clear
/// an error radius — so it is its own type, and the direction does not rest on a variable's name.
/// Every operation rounds toward zero, and only by the step the `f64` arithmetic actually took
/// upward: an exact result (a power of two, a quotient of equals) stays exact.
#[derive(Clone, Copy, Debug, PartialEq)]
#[doc(hidden)]
pub struct MagLo(Mag);

impl MagLo {
    /// The lower bound `0`, true of every magnitude.
    pub const ZERO: MagLo = MagLo(Mag::ZERO);

    /// Exactly `2^e`.
    pub fn pow2(e: i64) -> MagLo {
        MagLo(Mag::pow2(e))
    }

    /// `|x|` exactly — a finite `f64` is its own lower bound. Infinite and NaN `x` give
    /// [`MagLo::ZERO`], which is a lower bound on any magnitude.
    pub fn of(x: f64) -> MagLo {
        let x = x.abs();
        if x == 0.0 || !x.is_finite() {
            return MagLo::ZERO;
        }
        let (m, e) = frexp(x);
        MagLo(Mag { m, e })
    }

    /// **Exactly `size · 2^e`** — a threshold defined as a power-of-two part of a size, as the
    /// coincidence limit is. Scaling by a power of two is exact, so the value is its own lower
    /// bound. It bounds the threshold `size` defines, not the quantity `size` bounds from above;
    /// that is why the one way from a [`Mag`] to a [`MagLo`] takes a power of two and nothing else.
    /// [`MagLo::ZERO`] for a `size` with no bound (an infinite or NaN reading): a threshold read
    /// from it would let every gap through.
    pub fn fraction_of(size: Mag, e: i64) -> MagLo {
        if size.m == 0.0 || size.is_unbounded() {
            return MagLo::ZERO;
        }
        MagLo(Mag {
            m: size.m,
            e: size.e + e,
        })
    }

    /// A lower bound on `|x|` (`|x| ≥ 2^(exponent−1)`), or `None` when `x` is zero.
    ///
    /// Reading the mantissa would tighten this by up to one bit. It is left at the exponent
    /// because the error is in the safe direction — a judgement declines slightly sooner than it
    /// must, and the ladder is what recovers those, not a tighter comparison here.
    pub fn below(x: &BigFloat) -> Option<MagLo> {
        match x.exponent() {
            Some(e) if !x.is_zero() => Some(MagLo::pow2(i64::from(e) - 1)),
            _ => None,
        }
    }

    /// Is this bound zero?
    pub fn is_zero(self) -> bool {
        self.0.is_zero()
    }

    /// The base-2 exponent, for reporting. `None` when the bound is zero.
    pub fn exp2(self) -> Option<i64> {
        self.0.exp2()
    }

    /// The larger of two lower bounds — both hold, so the larger is the tighter.
    pub fn max(self, other: MagLo) -> MagLo {
        if self.0.lt(other.0) { other } else { self }
    }

    /// A lower bound on `self − upper`, or `None` when the difference may not be positive — a
    /// quantity shown to stay away from zero once its error radius `upper` is taken off. The
    /// difference's rounding error is exact (`a ≥ b`, so Fast2Sum's residual is), so the result
    /// steps down only when the difference rounded up.
    pub fn minus(self, upper: Mag) -> Option<MagLo> {
        let (a, b) = (self.0, upper);
        if b.m == 0.0 {
            return (a.m != 0.0).then_some(self);
        }
        if !b.lt(a) {
            return None; // the difference may be zero or negative — no positive lower bound
        }
        let de = a.e - b.e;
        let m = if de > GAP {
            // `upper` is under `2^-60` of `self`'s mantissa — less than its last step, so the
            // difference lies between the mantissa and the `f64` below it.
            step_down(a.m)
        } else {
            let bs = b.m * pow2_f64(-de);
            let m = a.m - bs;
            if m <= 0.0 {
                return None;
            }
            if (a.m - m) - bs < 0.0 {
                step_down(m)
            } else {
                m
            }
        };
        // A step down from `0.5` leaves the mantissa's range; `lt` compares exponents first.
        let (nm, ne) = frexp(m);
        Some(MagLo(Mag { m: nm, e: ne + a.e }))
    }

    /// A lower bound on `self · other`. The product's rounding error is exact in one fused
    /// multiply-add, so the result steps down only when the product rounded up.
    pub fn times(self, other: MagLo) -> MagLo {
        let (a, b) = (self.0, other.0);
        if a.m == 0.0 || b.m == 0.0 {
            return MagLo::ZERO;
        }
        let p = a.m * b.m;
        let p = if a.m.mul_add(b.m, -p) < 0.0 {
            step_down(p)
        } else {
            p
        };
        let (m, e) = frexp(p);
        MagLo(Mag {
            m,
            e: e + a.e + b.e,
        })
    }

    /// A lower bound on `self / upper` — dividing by an upper bound is what keeps the quotient
    /// low. `q·d − a` is exact in one fused multiply-add, so the result steps down only when the
    /// quotient rounded up. `None` when `upper` is zero; [`MagLo::ZERO`] when it has no bound.
    pub fn over(self, upper: Mag) -> Option<MagLo> {
        let (a, d) = (self.0, upper);
        if d.m == 0.0 {
            return None;
        }
        if a.m == 0.0 || d.is_unbounded() {
            return Some(MagLo::ZERO);
        }
        let q = a.m / d.m;
        let q = if q.mul_add(d.m, -a.m) > 0.0 {
            step_down(q)
        } else {
            q
        };
        let (m, e) = frexp(q);
        Some(MagLo(Mag {
            m,
            e: e + a.e - d.e,
        }))
    }

    /// Is this lower bound strictly above `upper`? Then the quantity it bounds is — a magnitude
    /// that clears its error radius.
    pub fn exceeds(self, upper: Mag) -> bool {
        upper.lt(self.0)
    }

    /// Is this lower bound at or above `upper`? Then the quantity `upper` bounds is at most the
    /// one this bounds — a gap proved within a limit.
    pub fn covers(self, upper: Mag) -> bool {
        !self.0.lt(upper)
    }

    /// An `f64` no smaller than this bound's own value — for a reader that holds a quantity
    /// proved below it and wants that quantity's ceiling. [`Mag::upper_f64`]'s reading.
    pub fn upper_f64(self) -> f64 {
        self.0.upper_f64()
    }
}

/// **How far a correctly rounded `f64` can sit from the value it rounds** — `|v| · 2⁻⁵³`, which is
/// at least half an ulp of a normal `v` on either side of a binade edge, floored at the smallest
/// normal as every rounding bound in this kernel is (`Bounded::round_off`): below the range the
/// grid is the subnormals', whose half step `2⁻¹⁰⁷⁵` is fixed rather than relative, and a value
/// rounded to `0.0` would otherwise carry a proven zero. As a [`Mag`], so the bound of a tiny
/// number cannot vanish on the way out. The one rule for every cache number that is a correct
/// rounding: a realized coordinate and each part of a realized surface or edge.
#[doc(hidden)]
pub fn half_ulp(v: f64) -> Mag {
    let relative = Mag::of(v).times(Mag::pow2(-53));
    let floor = Mag::of(f64::MIN_POSITIVE);
    if relative.lt(floor) { floor } else { relative }
}

#[cfg(test)]
#[path = "tests/mag.rs"]
mod tests;
