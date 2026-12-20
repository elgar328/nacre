use super::*;
impl BigRat {
    pub fn from_rat(r: Rat) -> BigRat {
        // A `Rat` is in lowest terms over a positive denominator, which is the form this holds.
        BigRat(Ratio::new_raw(
            num_bigint::BigInt::from(r.numer()),
            num_bigint::BigInt::from(r.denom()),
        ))
    }

    /// `r²`, exactly — the one product this type exists for. Never overflows; `r` in lowest terms
    /// makes `r²` so too.
    pub fn square_of(r: Rat) -> BigRat {
        let (n, d) = (
            num_bigint::BigInt::from(r.numer()),
            num_bigint::BigInt::from(r.denom()),
        );
        BigRat(Ratio::new_raw(&n * &n, &d * &d))
    }

    pub fn zero() -> BigRat {
        BigRat(Ratio::from_integer(num_bigint::BigInt::from(0)))
    }

    pub fn numer(&self) -> &num_bigint::BigInt {
        self.0.numer()
    }

    pub fn denom(&self) -> &num_bigint::BigInt {
        self.0.denom()
    }

    /// The `Rat` this is, when both parts fit `i128` — `None` is width, not a value.
    pub fn narrow(&self) -> Option<Rat> {
        use num_traits::ToPrimitive;
        // Held in lowest terms over a positive denominator, so the parts are the `Rat`'s as they
        // stand.
        let (n, d) = (self.0.numer().to_i128()?, self.0.denom().to_i128()?);
        debug_assert_eq!(Rat::new(n, d).map(|r| (r.numer(), r.denom())), Some((n, d)));
        Some(Rat(Ratio::new_raw(n, d)))
    }

    pub fn is_positive(&self) -> bool {
        self.0.numer().sign() == num_bigint::Sign::Plus
    }

    pub fn is_negative(&self) -> bool {
        self.0.numer().sign() == num_bigint::Sign::Minus
    }

    pub fn is_zero(&self) -> bool {
        self.0.numer().sign() == num_bigint::Sign::NoSign
    }

    /// `self · r`, exactly.
    pub fn mul_rat(&self, r: Rat) -> BigRat {
        BigRat(&self.0 * BigRat::from_rat(r).0)
    }
}

impl From<Rat> for BigRat {
    fn from(r: Rat) -> BigRat {
        BigRat::from_rat(r)
    }
}

/// [`sqrt_rat`] for a wide radicand: the root, when it is rational **and** fits `Rat` —
/// which every stated radius does, its square being what widened.
#[doc(hidden)]
pub fn sqrt_rat_big(v: &BigRat) -> Option<Rat> {
    let (rn, rd) = exact_root(&v.0)?;
    BigRat(Ratio::new_raw(rn, rd)).narrow()
}

/// The exact root of a non-negative wide rational, as `(numerator, denominator)` at any width —
/// `None` when it is irrational (a fraction in lowest terms is a square exactly when both of its
/// parts are) or `v < 0`.
pub(crate) fn exact_root(
    v: &Ratio<num_bigint::BigInt>,
) -> Option<(num_bigint::BigInt, num_bigint::BigInt)> {
    use num_traits::Signed;
    if v.is_negative() {
        return None;
    }
    let (n, d) = (v.numer(), v.denom());
    let (rn, rd) = (n.sqrt(), d.sqrt());
    (&rn * &rn == *n && &rd * &rd == *d).then_some((rn, rd))
}

/// The exact `√v` of a rational, or `None` when it is irrational (or `v < 0`).
///
/// An integer square root, as [`sqrt_rat_big`] takes one — the same question at `Rat`'s
/// width. An `f64` estimate searched over a few neighbours is the rejected alternative: its error
/// grows with the root, past `2⁵⁵` it would leave the ±2 window searched, and it would
/// answer «irrational» for 168 of 20,000 radii written to f64's last digit (measured).
#[doc(hidden)]
pub fn sqrt_rat(v: Rat) -> Option<Rat> {
    let (num, den) = (*v.0.numer(), *v.0.denom());
    if num < 0 {
        return None;
    }
    let root = |x: i128| -> Option<i128> {
        let r = x.isqrt();
        (r * r == x).then_some(r)
    };
    Rat::new(root(num)?, root(den)?)
}

/// A rational at or above `√x`, about as near as an `f64` root — `None` only when `x < 0`.
///
/// The result has about 53 significant bits: it is never below `√x` and exceeds it by less than
/// one part in `2⁵²`. Where `√x` itself has that few bits it is the root exactly
/// (`√(9/4) = 3/2`). Every non-negative `Rat` has one.
#[doc(hidden)]
pub fn sqrt_upper_rat(x: Rat) -> Option<Rat> {
    use num_bigint::BigInt;
    use num_integer::Integer;
    let (n, d) = (BigInt::from(*x.0.numer()), BigInt::from(*x.0.denom()));
    if n.sign() == num_bigint::Sign::Minus {
        return None;
    }
    if n.sign() == num_bigint::Sign::NoSign {
        return Some(x);
    }
    // `u = ⌈√(x·4ᵏ)⌉ / 2ᵏ`, with `k` set from the root's binary exponent so that the integer
    // root has 53 to 54 bits; `u² ≥ ⌈x·4ᵏ⌉ / 4ᵏ ≥ x` by the ceilings alone, with no check. Its
    // parts stay within `2⁶⁴` and `2¹¹⁶` over the whole range of `Rat`. Widening an `f64` root
    // until an `i128` square proves it is the rejected alternative: the widened numerator passes
    // 80 bits and the square overflows for 42 of the integers 1 to 100 (measured).
    let b = n.bits() as i64 - d.bits() as i64;
    let k = 53 - b.div_euclid(2);
    let shift = |v: BigInt, by: i64| {
        v << usize::try_from(by).expect("each shift is a non-negative count of bits")
    };
    let m = if k >= 0 {
        shift(n, 2 * k).div_ceil(&d)
    } else {
        n.div_ceil(&shift(d, -2 * k))
    };
    let mut r = m.sqrt();
    if &r * &r < m {
        r += 1;
    }
    let u = if k >= 0 {
        Ratio::new(r, shift(BigInt::from(1), k))
    } else {
        Ratio::from_integer(shift(r, -k))
    };
    BigRat(u).narrow()
}

/// The exact `1/√v` of a positive rational, or `None` when it is irrational.
///
/// `1/√v = √(1/v)`, so this is [`sqrt_rat`] of the reciprocal — and the test is symmetric
/// under inversion (a fraction in lowest terms is a perfect square exactly when both of its parts
/// are), so nothing is lost by asking it that way round.
///
/// **This branch is why an axis-aligned model pays nothing.** A frame normal of `(0, 0, 1)` has
/// `n·n = 1` and lands here with `1.0`, exactly, without touching arbitrary precision — the same
/// role [`Angle::cos_sin_rat`] plays for a quadrantal rotation.
#[doc(hidden)]
pub fn inv_sqrt_rat(v: Rat) -> Option<Rat> {
    if v <= Rat::from_int(0) {
        return None;
    }
    sqrt_rat(Rat::new(*v.0.denom(), *v.0.numer())?)
}

/// `1/√v` at `prec` bits **with an upper bound on how far it may be from the true value** — the
/// seed for every error radius that a frame's realization grows from.
///
/// The bound is *derived*, term by term, in the shape [`Angle::cos_sin_hp`] uses:
///
/// - `numer`/`denom` enter as `i128`, exactly. Routing them through `f64` would cost a relative
///   `2⁻⁵³` past 2⁵³ that no working precision recovers.
/// - `x = fl(n/d)` is one rounded operation: relative `u = 2⁻ᵖʳᵉᶜ`.
/// - `√` **halves** a relative error (`d√x/√x = ½ · dx/x`), so the argument arrives as `u/2`, and
///   the square root's own realization adds a half-ulp: `u`.
/// - The reciprocal passes relative error through unchanged (`d(1/y)/(1/y) = −dy/y`) and adds its
///   own `u`.
///
/// That totals `2.5u`; the bound below uses `4u`, and
/// `the_inverse_sqrt_bound_holds_against_a_far_deeper_realization` checks it against a far deeper
/// realization rather than trusting the arithmetic or astro-float's rounding contract.
///
/// **Memoized by `(v, prec)`** in [`INV_SQRT`], for the same reason [`TRIG`] exists: a frame's
/// realization asks for the same `n·n` once per coordinate.
///
/// `None` when `v ≤ 0` — there is no frame normal with a non-positive squared length, so that is a
/// broken premise rather than an unusual input.
#[doc(hidden)]
pub fn inv_sqrt_hp(v: Rat, prec: usize) -> Option<HpBounded> {
    if v <= Rat::from_int(0) {
        return None;
    }
    if let Some(hit) = INV_SQRT.with_borrow(|t| t.get(&(v, prec)).cloned()) {
        return Some(hit);
    }
    let out = inv_sqrt_hp_uncached(v, prec);
    INV_SQRT.with_borrow_mut(|t| t.insert((v, prec), out.clone()));
    Some(out)
}

/// An arbitrary-precision integer as a `BigFloat`, **exactly** — the precision is at least the
/// integer's own bit length, so no digit is ever rounded away.
///
/// The wide-frame realization feeds plane data wider than `i128` through this; keeping the
/// conversion exact is what keeps [`inv_sqrt_hp_big`]'s error budget identical to
/// [`inv_sqrt_hp`]'s: every rounding still happens *after* the value has entered whole,
/// exactly as the narrow twin's `i128`s do.
///
/// Built from the integer's words in one pass: the words are the mantissa, padded below with zero
/// words to `max(bits, prec_floor, 128)` bits rounded up to whole words, and astro-float
/// normalizes it. Measured on an 80,001-bit integer (native release): a Horner loop at full width
/// takes 0.18 s — paid on every rung of a wide radicand's climb — and the words under 0.1 ms.
#[doc(hidden)]
pub fn bigint_to_bigfloat(x: &num_bigint::BigInt, prec_floor: usize) -> BigFloat {
    use astro_float::{Exponent, WORD_BIT_SIZE, Word};
    let bits = x.magnitude().bits() as usize;
    let p = bits.max(prec_floor).max(128);
    let sign = match x.sign() {
        num_bigint::Sign::NoSign => return BigFloat::from_i128(0, p),
        num_bigint::Sign::Minus => astro_float::Sign::Neg,
        num_bigint::Sign::Plus => astro_float::Sign::Pos,
    };
    // Least significant first, as astro-float reads them. `Word` is `u32` on 32-bit targets (wasm,
    // where this kernel ships) and `u64` elsewhere, so the 32-bit digits are packed per word; the
    // widening is a no-op where `Word` is `u32`, which clippy on a 64-bit host cannot see.
    #[allow(clippy::useless_conversion)]
    let value: Vec<Word> = x
        .magnitude()
        .to_u32_digits()
        .chunks(WORD_BIT_SIZE / 32)
        .map(|c| {
            c.iter().rev().fold(0, |acc: Word, d| {
                acc.checked_shl(32).unwrap_or(0) | Word::from(*d)
            })
        })
        .collect();
    let mut words = vec![0; p.div_ceil(WORD_BIT_SIZE) - value.len()];
    words.extend_from_slice(&value);
    // The mantissa reads as `0.words`, so the integer the value words spell needs `2^(their bits)`.
    let e = (value.len() * WORD_BIT_SIZE) as Exponent;
    BigFloat::from_words(&words, sign, e)
}

/// [`inv_sqrt_hp`] for a squared length wider than `i128` — the wide-frame twin.
///
/// Same ladder, same derived bound: the integer enters **exactly** ([`bigint_to_bigfloat`] at
/// its own bit length), the square root rounds once (halving the incoming relative error, which
/// is zero here) and the reciprocal rounds once — under the narrow twin's `4u`, which is kept
/// for symmetry rather than tightened.
///
/// **Uncached** — the wide population is a fraction of a percent of pushes and the memo key
/// would be a `BigInt`; measured before optimizing, per the cache philosophy.
#[doc(hidden)]
pub fn inv_sqrt_hp_big(v: &num_bigint::BigInt, prec: usize) -> Option<HpBounded> {
    if v.sign() != num_bigint::Sign::Plus {
        return None;
    }
    let ip = prec.max(128);
    let x = bigint_to_bigfloat(v, ip);
    let one = BigFloat::from_i128(1, ip);
    let z = one.div(&x.sqrt(prec, HP_RM), prec, HP_RM);
    let u = Mag::pow2(-(prec as i64));
    let rel = u.times(Mag::of(4.0));
    let error = Mag::above(&z).times(rel);
    Some(HpBounded::new(z, error))
}

/// [`inv_sqrt_hp`] without the memo — the evaluation itself, kept separate so no `INV_SQRT`
/// borrow is held across the arbitrary-precision work.
fn inv_sqrt_hp_uncached(v: Rat, prec: usize) -> HpBounded {
    // As `i128`, not through `f64`: the loss would happen before astro-float saw the value.
    let ip = prec.max(128);
    let n = BigFloat::from_i128(*v.0.numer(), ip);
    let d = BigFloat::from_i128(*v.0.denom(), ip);
    let one = BigFloat::from_i128(1, ip);
    let x = n.div(&d, prec, HP_RM);
    let z = one.div(&x.sqrt(prec, HP_RM), prec, HP_RM);
    let u = Mag::pow2(-(prec as i64));
    // `½ + 1 + 1 = 2.5`, rounded up. Relative, so it is scaled by the result's magnitude below.
    let rel = u.times(Mag::of(4.0));
    let error = Mag::above(&z).times(rel); // `|x| < 2^exponent`
    HpBounded::new(z, error)
}

/// **`1/√v` as the `f64` nearest the true value**, or `None` when `v ≤ 0`.
///
/// **The exact branch runs first** ([`inv_sqrt_rat`]) and covers every axis-aligned frame,
/// plus the Pythagorean ones a CAD user actually draws — a `(3, 4, 0)` normal has `n·n = 25` and
/// `1/|n| = 1/5`. Only a genuinely irrational length reaches the ladder.
///
/// **Exact does not mean free of rounding**: `1/5` is exactly rational and still not an `f64`,
/// so that branch returns the *nearest* f64 to a known-exact value. [`inv_sqrt_error_of`] reports
/// what that rounding cost, and returns a literal zero only where there was none.
///
/// **The ladder decides it** (`ladder_f64`). What reaches it is irrational — [`inv_sqrt_rat`] takes
/// every rational root of a `Rat` — so it is never a rounding boundary, and `1/√v` of a `Rat` lies
/// in `[2⁻⁶⁴, 2⁶⁴]`, far inside `f64`'s normal range. Its square `d/n` has terms of at most 127
/// bits, so the separation bound (`separation_cap`) proves 256 bits decide it.
///
/// **Correct rounding is what keeps debug and release the same.** The value is a function of `v`
/// alone, whatever route or precision computed it; a value that depended on the computation would
/// let two builds disagree by an ulp, which is the failure `f64::sin` shows (`sin 27°`, see
/// [`Angle::cos_sin_f64`]).
#[doc(hidden)]
pub fn inv_sqrt_f64(v: Rat) -> Option<f64> {
    if v <= Rat::from_int(0) {
        return None;
    }
    if let Some(r) = inv_sqrt_rat(v) {
        return Some(r.to_f64());
    }
    if let Some(hit) = F64_INV_SQRT.with_borrow(|m| m.get(&v).copied()) {
        return Some(hit);
    }
    // Outside the borrow: the realization below takes `INV_SQRT`'s in turn.
    let out = inv_sqrt_f64_uncached(v);
    F64_INV_SQRT.with_borrow_mut(|m| m.insert(v, out));
    Some(out)
}

/// [`inv_sqrt_f64`]'s general branch without the memo or the exact test.
fn inv_sqrt_f64_uncached(v: Rat) -> f64 {
    let cap = separation_cap(u64::from(v.bit_width()));
    let [z] = ladder_f64(cap, |prec| inv_sqrt_hp(v, prec).map(|z| [z]))
        .expect("v > 0 checked by the caller, and 1/√v of a Rat is normal");
    z
}

/// **`√v` as the `f64` nearest the true value**, or `None` when `v < 0` — the f64 realization of
/// a radius stated as its square, at any width.
///
/// The twin of [`inv_sqrt_f64`]: the exact branch runs first — every rational root, at any width
/// (every radius a user writes as a decimal lands here, and comes back as the nearest `f64` to the
/// rational it is) — and only an irrational root reaches the ladder (`ladder_f64`), which
/// decides it: an irrational number is never a rounding boundary, and the separation bound
/// (`separation_cap`) proves the depth its radicand's width earns is enough. `None`, too, for a
/// nonzero root whose nearest `f64` is not normal, on either road: no `f64` says it.
#[doc(hidden)]
pub fn sqrt_f64(v: &BigRat) -> Option<f64> {
    if v.is_negative() {
        return None;
    }
    if let Some((rn, rd)) = exact_root(&v.0) {
        return nearest_normal_f64(&rn, &rd);
    }
    let cap = separation_cap(v.numer().bits().max(v.denom().bits()));
    let [z] = ladder_f64(cap, |prec| sqrt_hp_big(v, prec).map(|z| [z]))?;
    Some(z)
}

/// **The unit direction of an integer vector, each component the `f64` nearest `nₖ/|n|`**, or
/// `None` for the zero vector — the realization of a plane's normal from its name.
///
/// The twin of [`sqrt_f64`], under the same correct-rounding contract, so the answer is unique and
/// asking at more bits cannot move it. The exact branch runs first: when `n·n` is a perfect square
/// every component is a rational, rounded once (`nearest_normal_f64`) — an axis-aligned or
/// Pythagorean normal never touches arbitrary precision. Otherwise `1/|n|` is realized on the
/// ladder (`ladder_f64`) — through the memoized [`inv_sqrt_hp`] where `n·n` fits `Rat`, and
/// [`inv_sqrt_hp_big`] where it does not — and each product rounded; with `n·n` not a square, a
/// nonzero component is irrational and a zero one is an exact zero, so the ladder decides both, at
/// the depth the separation bound (`separation_cap`) proves for `nₖ²/(n·n)`: `n·n`'s width.
/// `None`, too, where a nonzero component's nearest `f64` is not normal, on either road.
///
/// **A zero component is `+0.0`.** The sign of the vector belongs to the integers handed in, so
/// a caller that turns the direction negates them before asking — negating the `f64` afterwards
/// would write `-0.0`, a different bit pattern for the same value.
#[doc(hidden)]
pub fn unit_vector_f64(n: &[num_bigint::BigInt; 3]) -> Option<[f64; 3]> {
    use num_traits::ToPrimitive;
    let nn = &n[0] * &n[0] + &n[1] * &n[1] + &n[2] * &n[2];
    if nn.sign() == num_bigint::Sign::NoSign {
        return None;
    }
    let root = nn.sqrt();
    if &root * &root == nn {
        let c = |k: usize| nearest_normal_f64(&n[k], &root);
        return Some([c(0)?, c(1)?, c(2)?]);
    }
    let inv = |prec: usize| match nn.to_i128() {
        Some(v) => inv_sqrt_hp(Rat::from_int(v), prec),
        None => inv_sqrt_hp_big(&nn, prec),
    };
    ladder_f64(separation_cap(nn.bits()), |prec| {
        let s = inv(prec)?;
        Some(core::array::from_fn(|k| {
            HpBounded::of_bigint(&n[k], prec).mul(&s, prec)
        }))
    })
}

/// **How far the `1/√v` the caller was handed sits from the true one** — measured against an
/// arbitrary-precision realization, the twin of [`Angle::cos_sin_error_of`].
///
/// **The caller passes the value in rather than letting this re-realize it**, for the same
/// reason the trig one does: the consumer is a frame's `tol`, which must bound the error in the
/// `coord_approx` it wrote from *its* `inv_sqrt_f64` result. An error measured against a second,
/// independent realization would bound a number nobody stored.
///
/// **Exactly zero only when the exact value is also *dyadic*, which is not the same thing
/// as being exact.** [`Angle::cos_sin_error_of`] can return a flat `0` for its exact family
/// because `{0, ±1}` are f64 values; `1/√v` cannot. A **Pythagorean** normal like `(3, 4, 0)` has
/// `n·n = 25` and an exactly rational `1/|n| = 1/5` — which is *not* an f64, so the realization
/// still rounds. Copying the trig zero here would report `0` for a real `2⁻⁵³` error, which
/// `the_inverse_sqrt_realization_error_covers_the_error_that_is_there` checks. So the exact
/// branch **measures the rational's own rounding** instead, in exact arithmetic, and reaches `0`
/// where it genuinely belongs: an axis-aligned frame, whose `1/|n|` is `1`, `½`, `¼`, …
///
/// Callers rely on that zero: a frame whose realization carries no error also performs no rounding
/// downstream, which is what keeps an axis-aligned sketch at tol 0.
///
/// The reading is at octave granularity, so it can sit up to 2× above the true error —
/// conservative in the sound direction, and still a measurement. `None` when `v ≤ 0`.
#[doc(hidden)]
pub fn inv_sqrt_error_of(v: Rat, f: f64) -> Option<f64> {
    if v <= Rat::from_int(0) {
        return None;
    }
    // The claim is made of *this* value, not of `v`: what a caller depends on is "the number I
    // am holding is the realization of the true `1/√v`", and only comparing says that.
    //
    // The gap is taken in **exact rational arithmetic** — `try_from_f64` is exact, so `f − r` is
    // exact and its being zero is a fact rather than a measurement below some resolution. That is
    // what lets an axis-aligned frame reach a literal `0.0`; going through `inv_sqrt_hp`
    // would hand it the realization's own `2⁻¹²⁴` radius and no exact route would ever be taken.
    if let Some(r) = inv_sqrt_rat(v)
        && r.to_f64() == f
    {
        let d = Rat::try_from_f64(f).and_then(|fr| fr.checked_sub(r))?;
        if d == Rat::from_int(0) {
            return Some(0.0);
        }
        // `to_f64` rounds to nearest, so nudge up to keep the bound above the truth.
        return Some(d.to_f64().abs() * (1.0 + 2.0 * f64::EPSILON));
    }
    const P: usize = 128; // the hp radius is then ~2⁻¹²⁸ against an ε-scale quantity
    let HpBounded {
        value: h,
        error: rad,
    } = inv_sqrt_hp(v, P)?;
    let diff = BigFloat::from_f64(f, P).sub(&h, P, HP_RM);
    let mag = crate::bigfloat_upper_f64(&diff);
    // Rounded up, for the reason `Angle::cos_sin_error_of_uncached` spells out: when `|diff|` is
    // itself a power of two the octave bound has no slack, and `mag + rad` would round back down
    // to `mag` in f64 — short by the radius.
    Some((mag + rad.upper_f64()) * (1.0 + 2.0 * f64::EPSILON))
}

/// Greatest common divisor of two magnitudes, Euclid. `gcd(0, 0) == 0`.
pub(super) fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}
