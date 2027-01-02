//! The toleranced point + its `orient3d` judgment.
//!
//! A point whose truth is not an `f64` — a rational that does not fit, a turn off the quarter
//! turns, a frame whose `1/√` is irrational — cannot be held exactly, but its f64 realization carries a **direction-wise xyz tol** that soundly
//! bounds the error, accumulated step by step as the definition is carried through a
//! chain of motions ([`MoveNode`]) — each step's tol is [`Bounded`]'s for its own
//! arithmetic. [`orient3d_judge`]
//! consumes that tol: an f64 determinant filter with a sound error bound
//! ([`orient3d_iv`]) decides the easy cases, the ambiguous ones **escalate**
//! to astro-float from the point definitions, and one whose interval still straddles zero is
//! **normalized into the distance it stands for** and held against the operation's coincidence
//! limit ([`ProofStandard`]): below it the coincidence is proved, above it the judgement climbs to
//! the precision the shortfall names, and past the cap it is reported ([`Decision`]) instead of
//! assumed. This is the judgment **layer only** — wired into the boolean (`nacre-ops`' `tolerant`
//! module is the seam). The plane-arrangement predicates are routed in [`crate::predicate`] by name
//! and motion, not tol: what the planes' names or a predicate's own exact shortcut answer is
//! answered there; the rest comes here, tol-0 points included, except `planes_parallel`, which
//! never comes here. A direct `orient3d` the interval filter leaves open, whose four
//! points share one motion and whose bases are `f64`s, is answered exactly on the pre-motion
//! coordinates (`shared_base`, `nacre_predicates::orient3d`).
//!
//! Soundness is tested against astro-float ground truth over random heterogeneous-rotation
//! configs — `orient3d_iv_soundness` (the determinant interval) and
//! `tol_bounds_error_over_random_chains` (every motion node's tol, frames included): the bound never
//! under-estimates the true error.

use astro_float::BigFloat;
use nacre_exact::{
    Angle, Axis, Bounded, HpBounded, Mag, MagLo, Orient, Rat, WideFrame, bigfloat_upper_f64,
};
#[cfg(feature = "parallel")]
use std::sync::{Arc as HpRc, OnceLock as HpOnce};
#[cfg(not(feature = "parallel"))]
use std::{cell::OnceCell as HpOnce, rc::Rc as HpRc};

mod chain;
mod coord;
mod det3;
mod frames;
mod indirect;
mod orient3d;
mod policy;
mod witness;

pub use chain::*;
pub use coord::*;
pub use det3::*;
pub use frames::*;
pub use indirect::*;
pub use orient3d::*;
pub use policy::*;
pub use witness::*;

/// Shared, lazily-initialized cell for the memoized high-precision realization.
///
/// Under `parallel` it is `Arc<OnceLock>` — `Send + Sync`. **What needs that is the shared
/// borrow**: the boolean hands every worker the same `&[WorkingPlane]`, so `WitnessPoint` must be `Sync`
/// or the plane table cannot cross the closure at all. The cache being shared rather than
/// per-thread is the second benefit: a hot definition point is realized once for all workers.
/// Two workers racing to fill one cell compute the same value and one wins, so the answer
/// does not depend on who did.
///
/// Otherwise it is `Rc<OnceCell>` — single-threaded, no atomic overhead. `get_or_init` has
/// the identical signature on both, so the consumer ([`WitnessPoint::coord_hp`]) is unchanged.
type HpCell = HpRc<HpOnce<(usize, [HpBounded; 3])>>;

/// One motion in a point's definition. `Rotate` turns about `axis` (the line through the
/// rational `pivot`) by the rational `angle` — `pivot = [0,0,0]` is the origin-pivot case.
/// Motions do not commute, so the chain's **order is the definition**.
/// **`Frame` is the large variant and it is boxed nowhere.** It holds four rational vectors and
/// three rational lengths against `Rotate`'s one vector — but a `MoveNode` lives in a shared
/// `Rc<[MoveNode]>` that the judgment path clones by refcount, and a chain is a handful of nodes
/// per point at most. Boxing would trade a flat read for a pointer chase on the hot path to save
/// bytes nothing is short of.
#[allow(clippy::large_enum_variant)]
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum MoveNode {
    Rotate {
        axis: Axis,
        angle: Angle,
        pivot: [Rat; 3],
    },
    /// An exact rational translation. Realized by adding the offset — see
    /// [`WitnessPoint::coord_hp_uncached`].
    Translate { offset: [Rat; 3] },
    /// An exact reflection in `axis = offset` (`x ↦ 2·offset − x` on that axis).
    ///
    /// **Improper** (`det = −1`): unlike the other two it negates a determinant of its images.
    /// A judgement that cancels a shared motion out of a determinant must bring the pre-motion
    /// data into the same handedness first — see [`shared_base`].
    Mirror { axis: Axis, offset: Rat },
    /// A change of basis **into a plane's own frame**: the point's coordinates are read as
    /// `(u, v, w)` there and carried out into the frame the plane lives in.
    ///
    /// ```text
    /// ŵ = n / |n|        û = u_raw / |u_raw|        v̂ = ŵ × û
    /// out = origin + u·û + v·v̂ + w·ŵ
    /// ```
    ///
    /// **Every input is exact and rational; the only irrational step is dividing by a
    /// length.** `u_raw` is `ẑ × n` (or `ŷ × n`), which is *already in the plane* — the cross
    /// product is perpendicular to both its arguments, so the projection a general `ref_dir`
    /// would need is not here, and `u_raw` need not be a unit vector for the frame to be exact.
    /// So the whole realization is **two `1/√(rational)` scalars** — three where `v̂` fits, see
    /// below — ([`nacre_exact::inv_sqrt_f64`]), which is why this can be judged at all.
    ///
    /// **`v̂` is exact where it fits, and that matters.** Realizing it as `ŵ × û` in f64 costs two
    /// roundings that do not cancel — a wall whose `v` is exactly `ẑ` came out three ulps short,
    /// which is a frame that is not quite orthonormal. `n ⊥ u_raw` by construction, so
    /// `|v_raw|² = |n|²·|u_raw|²` exactly, and one inverse square root of a rational lands it on
    /// the nose — where that product fits `i128`. Where it does not, [`nacre_exact::PlaneFrame`]'s
    /// `v` is `None` and the realization takes `v̂ = ŵ × û`: two roundings, sound, a step down in
    /// accuracy rather than a refusal.
    ///
    /// **Proper** (`det = +1`), so it contributes nothing to a chain's mirror parity.
    Frame { frame: nacre_exact::PlaneFrame },
    /// [`MoveNode::Frame`] for a plane whose exact data does not fit `Rat` — a `Wide`
    /// name, or a narrow one whose squared lengths overflow `i128`. Same realization shape,
    /// arbitrary-precision integers instead: **nothing here can overflow**, so unlike
    /// `PlaneFrame` there is no partial (`v: None`) form.
    ///
    /// This variant is why `MoveNode` is not `Copy` — `BigInt` owns heap. The chain is
    /// shared by `Rc`, so nothing hot copies nodes.
    ///
    /// **Proper** (`det = +1`), like [`MoveNode::Frame`].
    FrameWide(WideFrame),
    /// [`MoveNode::Frame`] for a plane that has **no name at all** — a mixed-frame datum, whose
    /// exact world coefficients are irrational so neither exact vessel can hold them. The node
    /// carries the plane's three defining points instead (exact each in its own frame), and the
    /// basis is *judged*: derived as intervals at whatever precision the realization runs at.
    /// See [`FrameThrough`].
    ///
    /// **Proper** (`det = +1`) — `v̂ = ŵ × û` by construction, like the other frame nodes, so
    /// [`chain_parity`]'s mirrors-only count stays correct.
    ///
    /// Boxed: the three points dwarf every other variant.
    FrameThrough(Box<FrameThrough>),
}

/// A high-precision interval narrowed to an `f64` interval — how a wide or judged frame's
/// realization reaches the f64 cache.
///
/// When the interval decides its `f64`, every value in it rounds to `v`, the truth among them, so
/// the error is the rounding's alone: [`Bounded::round_off`], half an ulp floored at the smallest
/// normal — the floor also covers a value just under the range that rounds up to `MIN_POSITIVE`.
/// The interval's own radius is not charged on top; it is inside that proof. An exact input that is
/// its own `f64` keeps a zero radius, as [`Bounded::of_rat`] gives one: a frame's exact zero
/// component (`ẑ × n` has one) then stays exact through `in_frame`'s shortcuts.
///
/// An undecided interval flushes to zero with its whole reach charged, `radius + |value|`, the
/// `f64` sum rounded up as the other bounds read off an exponent are. The road reaches it with
/// components whose interval holds zero — a true zero carried with a radius.
fn narrow_hp(x: &HpBounded) -> Bounded {
    match nacre_exact::round_to_f64(&x.value, x.error) {
        Some(v) => {
            let exact = x.error.is_zero() && x.value == BigFloat::from_f64(v, 64);
            Bounded::new(v, if exact { 0.0 } else { Bounded::round_off(v) })
        }
        None => Bounded::new(
            0.0,
            (x.error.upper_f64() + bigfloat_upper_f64(&x.value)) * (1.0 + 2.0 * f64::EPSILON),
        ),
    }
}

/// **How often a judgement had to climb, and how far.**
///
/// Every production escalation goes through [`escalate`], so one place here answers "what
/// fraction of judgements the f64 filter could not settle" and "what they cost" without
/// instrumentation scattered across the predicates.
///
/// **A test build's instrument** (`test-util`): its only readers are measurements in another
/// crate's integration tests, so a product build carries none of it — the counters nor the adds.
/// That the path is cheap (it has already decided to realize in arbitrary precision) is not the
/// question; nothing in a product reads what it would count.
#[cfg(any(test, feature = "test-util"))]
pub mod climb_census {
    use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

    /// Judgements that reached [`super::escalate`] at all.
    pub static CLIMBS: AtomicU64 = AtomicU64::new(0);
    /// Sum of the precisions those judgements finished at — divide by `CLIMBS` for the mean.
    pub static BITS: AtomicU64 = AtomicU64::new(0);
    /// Judgements the budget could not settle.
    pub static EXHAUSTED: AtomicU64 = AtomicU64::new(0);

    /// `(climbs, bits, exhausted)` — read, and reset so the next window is its own.
    pub fn take() -> (u64, u64, u64) {
        (
            CLIMBS.swap(0, Relaxed),
            BITS.swap(0, Relaxed),
            EXHAUSTED.swap(0, Relaxed),
        )
    }
}

#[cfg(test)]
#[path = "../tests/frame3/mod.rs"]
mod tests;
