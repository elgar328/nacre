//! Exact arithmetic for the nacre kernel — rational values, the names and motions a model is
//! stated in, and the exact sign a sketch asks of its points.
//!
//! - **Values.** [`Rat`] is a rational scalar: a fixed-width `Ratio<i128>` whose arithmetic is
//!   checked, so an overflow is an answer (`None`) the caller sees, never a panic or a silent
//!   wrap. A value the user typed stays what they typed — `1.1` is `11/10`, and `1.1 × 7` is
//!   exactly `7.7` ([`Rat::from_decimal`]). [`Angle`] is rational degrees, normalized mod 360
//!   with exact accumulation, so a full turn lands back on exactly `0`; the quarter turns have
//!   exact cosines and sines ([`Angle::cos_sin_rat`]), and every angle realizes as `f64`
//!   ([`Angle::cos_sin_f64`]). [`BigRat`] holds a square too wide for `Rat` (a cylinder's `r²`).
//! - **Names and motions.** A plane's canonical name ([`PlaneName`]), a cylinder's statement
//!   ([`CylinderRat`]), and the exact rigid motions ([`Isometry`], [`Rotation`] about an
//!   [`Axis`]).
//! - **A sketch's sign.** [`orient2d_rat`] answers which side of a line a rational point is on
//!   ([`Orient`]); [`Mag`] is the upper bound a cache or a judgement reports its width in.

// The rest of the crate — the exact predicates, the realization machinery and the tower of
// real extensions — is plumbing between the kernel's layers, `#[doc(hidden)]`.

#![cfg_attr(not(test), deny(clippy::print_stdout, clippy::print_stderr))]
#[doc(hidden)]
pub mod bounded;
#[doc(hidden)]
pub mod cylinder_pair;
mod mag;
#[doc(hidden)]
pub mod quad;
pub use bounded::{Bounded, HpBounded, cross3_hp, dot3_hp, rat_to_bigfloat};
pub use mag::{Mag, MagLo, bigfloat_upper_f64, half_ulp};
/// The `num-bigint` crate, whose `BigInt` a wide [`PlaneName`] and a [`BigRat`] carry.
pub use num_bigint;
pub use quad::{
    QuadVal, biquad_sign, cylinder_radial_side, cylinders_clear, cylinders_nested,
    exceeds_root_sum, segment_meets_cylinder,
};

use num_rational::Ratio;
use num_traits::{CheckedAdd, CheckedDiv, CheckedMul, CheckedSub};

use astro_float::{BigFloat, Consts, RoundingMode};
use std::cell::RefCell;
use std::collections::HashMap;

mod angle;
mod axis_affine;
mod bigkernel;
mod chain_fold;
mod cylinder;
mod frame;
mod isometry;
mod meet;
mod memo;
mod num;
mod orient;
mod plane_name;
mod rat;
mod realize;
mod rigid;
mod scalar;
mod sqrt;
#[doc(hidden)]
pub mod turn;
mod winding;

pub use axis_affine::*;
pub(crate) use bigkernel::*;
pub use chain_fold::*;
pub use cylinder::*;
pub use frame::*;
pub use isometry::*;
pub use meet::*;
pub use num::NumDef;
#[doc(hidden)]
pub use num::{
    cylinder_radial_side as cylinder_radial_side_stated, plane_side as plane_side_stated,
    ruling_side as ruling_side_stated,
};
pub use orient::*;
pub use plane_name::*;
pub use rat::*;
pub use realize::*;
pub use rigid::*;
pub use scalar::Num;
#[doc(hidden)]
pub use scalar::{
    Exact, Field, cross3, dot, dot_sign, orient2d, parallel, plane_coeffs_at, plane_through,
    point_side, same_all, turn_sign, vec_add, vec_neg, vec_scale, vec_sub,
};
pub use sqrt::*;
pub use winding::*;

/// Rounding for the high-precision realization layer (astro-float).
///
/// **There is no default precision here, on purpose.** A fixed one would be a hand-picked depth
/// waiting to be wired into a judgement whose precision belongs to the *model*
/// (`nacre_judge::precision_for`). Callers pass `prec`.
///
/// Public because the judge (`nacre-judge`) rounds with it too — one mode in two places is one
/// more thing that can drift.
#[doc(hidden)]
pub const HP_RM: RoundingMode = RoundingMode::ToEven;

thread_local! {
    /// Transcendental-constant cache (π, …) for the high-precision layer.
    ///
    /// **Constants, not results.** `astro_float::Consts` holds `pi/e/ln2/ln10/tenpowers` and
    /// nothing else, and `cos`/`sin` take it only to reach π (degrees → radians, and argument
    /// reduction). So it saves computing π once per call — a real saving, and orthogonal to
    /// [`TRIG`] below, which is what saves the *evaluation*.
    static HP_CONSTS: RefCell<Consts> = RefCell::new(Consts::new().expect("astro-float consts"));

    /// **Realized `cos`/`sin` per `(angle, precision)`** — see [`Angle::cos_sin_hp`].
    ///
    /// A rotation's realization asks for the *same* angle once per point: a 60-fin fold evaluated
    /// **29,037 of them for 112 distinct `(angle, prec)` pairs**, and a solid turned 4,200 times
    /// re-evaluated its one angle 4,200 times per point. astro-float's `cos`/`sin` run Ziv's loop
    /// (a series, then a retry at more bits when the value sits too close to a rounding boundary),
    /// which is what that repetition was paying for — measured, **22% of a rotated boolean**.
    ///
    /// **The key is a value, not a handle**, which is what makes a process-wide memo sound here:
    /// `Angle` is an exact rational number of degrees, so two models asking for the same angle are
    /// asking the same question. (A cache keyed by a `Handle` could not be shared this way — a
    /// handle is an index into *one* model's store.) And the result is a pure function of the key,
    /// so the memo cannot move an answer; only how often Ziv's loop runs. `prec` is *in* the key,
    /// so a model whose judging precision grows simply lands on a different entry rather than
    /// reading one realized at the wrong depth.
    static TRIG: RefCell<HashMap<(Angle, usize), CosSinHp>> = RefCell::new(HashMap::new());

    /// **How far an `f64` cos/sin pair lands from the truth** — see
    /// [`Angle::cos_sin_error_of`].
    ///
    /// **No precision in the key, and that is the point.** [`TRIG`] is keyed by
    /// `(angle, precision)` because it holds a value *realized at* a depth. This holds how wrong
    /// the **f64** realization is, and f64 has one precision. The `P` used to measure it says how
    /// finely the answer is read, not what the answer is.
    ///
    /// **The realized pair is in the key, not just the angle.** The quantity is how far *this
    /// `(cos, sin)`* sits from the truth, so the pair that was measured is part of the question.
    /// The kernel realizes an angle by one route ([`Angle::cos_sin_f64`], correctly rounded, so its
    /// pair is unique), and keying on the pair keeps the answer about the pair a caller holds
    /// rather than about the route — a second entry under one angle would mean a caller holds a
    /// pair that route did not give.
    static F64_ERR: RefCell<HashMap<RealizedAt, (f64, f64)>> = RefCell::new(HashMap::new());

    /// **The f64 realization of an angle, keyed by the angle alone** — see [`Angle::cos_sin_f64`].
    ///
    /// Unlike [`F64_ERR`], the pair is *not* in the key, and it must not be: the value here **is**
    /// the pair, and it is the correctly rounded one, which is unique. This memo therefore cannot
    /// change an answer — it only stops the arbitrary-precision realization from running per vertex.
    ///
    /// **Measured, which is why it is here**: one realization costs ~32µs against
    /// libm's 22ns, and `Isometry::point_approx` runs per vertex.
    static F64_TRIG: RefCell<HashMap<Angle, (f64, f64)>> = RefCell::new(HashMap::new());

    /// **Realized `1/√v` per `(rational, precision)`** — see [`inv_sqrt_hp`].
    ///
    /// The same argument that makes [`TRIG`] sound applies unchanged: the key is a *value*, not a
    /// handle, so two models asking for the same squared length are asking the same question; the
    /// result is a pure function of the key, so the memo cannot move an answer; and `prec` is in
    /// the key, so a model judged more deeply lands on a different entry rather than reading one
    /// realized too shallowly.
    static INV_SQRT: RefCell<HashMap<(Rat, usize), HpBounded>> =
        RefCell::new(HashMap::new());

    /// **The f64 realization of `1/√v`, keyed by the rational alone** — see [`inv_sqrt_f64`].
    ///
    /// As with [`F64_TRIG`], the value is the correctly rounded one, which is unique, so this memo
    /// is a cost question only.
    static F64_INV_SQRT: RefCell<HashMap<Rat, f64>> = RefCell::new(HashMap::new());

    /// How many answers [`ladder_f64`] decided at 256 bits, and how many past 256 — counts, so a
    /// test reads its own work as the difference across it. **Read by tests**: a checker that never
    /// fires is indistinguishable from one that is not running. Its only readers are this crate's
    /// unit tests, so a product build carries none of it.
    #[cfg(test)]
    static LADDER_CLIMBED: RefCell<(usize, usize)> = const { RefCell::new((0, 0)) };
}

/// One `(angle, precision)` realization: `(cos, sin, |Δcos|, |Δsin|)`.
type CosSinHp = (HpBounded, HpBounded);

/// An angle **together with one f64 realization of it** — `(angle, cos.to_bits(), sin.to_bits())`.
/// The bits, not the floats, because the key has to be `Hash` and `Eq`.
type RealizedAt = (Angle, u64, u64);

/// A rational scalar (exact, tol 0). Arithmetic returns `None` on i128 overflow
/// so the caller sees the overflow explicitly and decides — declines, or takes a
/// wider road — while the definition (the op-log of input rationals) is preserved. Overflow is far
/// from normal use — adversarial coprime-denominator
/// accumulation reaches it near the i128 ceiling (~122 bits).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Rat(Ratio<i128>);

/// **A rational of any width** — the truth's spelling for a quantity that is the *square* of a
/// stated number: a cylinder's `r²`. Every `Rat` has a square, and this is where it fits when
/// `i128` does not (a 16-digit decimal below `1e-4` has a denominator whose square leaves `i128`),
/// so a statement is never refused for its square being wide. Lowest terms, positive denominator
/// (`Ratio`'s invariant). [`BigRat::narrow`] reads it as a `Rat` when it fits.
// A storage and door type: the exact predicates lift to `BigInt` anyway and take it directly;
// the few `Rat` arithmetic sites on a squared radius ask `BigRat::narrow` and decline exactly
// where `r·r` would overflow.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct BigRat(Ratio<num_bigint::BigInt>);

/// A *direction* angle in degrees, kept normalized to `[0, 360)` exactly
/// (rational). Accumulation is exact: turning by a rational angle repeatedly and
/// completing a full turn lands back on exactly `0` — no f64 drift. `cos`/`sin`
/// realization crosses into f64: the irrational-realization boundary, past which a
/// *judgement* realizes at arbitrary precision instead.
/// The angle stays exact; only its realized coordinate carries tol.
///
/// This is the direction type: it keeps no turn count. A multi-turn *amount* (helix
/// pitch × turns, a revolve past 360°) must preserve its turns, so it cannot be an
/// `Angle`; nothing in the kernel states one.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Angle(Rat); // invariant: 0 <= inner < 360

#[cfg(test)]
#[path = "tests/lib/mod.rs"]
mod tests;

#[cfg(test)]
mod symprobe {
    use crate::{Angle, Rat};
    #[test]
    #[ignore = "probe"]
    fn measure_mirror_pairs() {
        let a = |d: i128| Angle::from_deg(Rat::from_int(d)).unwrap();
        for (x, y) in [(72i128, 288i128), (9, 351), (117, 243), (45, 315)] {
            let (cx, sx) = a(x).cos_sin_f64();
            let (cy, sy) = a(y).cos_sin_f64();
            println!(
                "[sym] {x} vs {y}: cos equal {}  sin negated {}   ({cx:.20e} / {cy:.20e})",
                cx == cy,
                sx == -sy
            );
        }
    }
}
