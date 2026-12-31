//! Plumbing between the kernel's layers: everything here is `#[doc(hidden)]`.
//!
//! [`QuadVal`] — a quadratic algebraic scalar `a + b·√c` (`c ≥ 0`), and the exact sign tower over
//! it. Everything but the interval road is one body over [`Num`], the number the planes and the
//! cylinder are written in; what is said of overflow below is said of `Rat`.
//!
//! **Why this type exists.** The intersection line of two planes meets a cylinder where a quadratic
//! `As² + Bs + C = 0` over the statements' numbers vanishes, so every coordinate of a
//! plane·plane·cylinder vertex is `a + b√c` with one shared radical. Point-versus-plane signs
//! close over [`QuadVal::sign`] (one radical); the circular order of events on a cylinder face
//! compares points born of *different* cutting planes — different discriminants — and closes
//! over [`biquad_sign`] (the 4-term element of ℚ(√u,√v)). Both reduce to signs without a radical
//! by the classic recursion; no general algebraic-number machinery is needed.
//!
//! **The sign tower is total.** Sign is the heart of judgment, so it must not refuse on
//! overflow: denominators are cleared and the recursion runs in `BigInt` ("integers, not
//! rationals" — the `three_planes_big` precedent; the lcm itself is a `BigInt`, so there is no
//! failure point). The *value* arithmetic (`checked_add`/`checked_mul`…) stays in checked
//! `Rat` and answers `None` on overflow — the caller sees it, exactly as with `Rat` itself.
//!
//! **No `PartialEq`.** `1 + 2√2` and `1 + 1√8` are one value in two spellings, and collapsing
//! the spelling needs the square-free part of `c` — a factorization, whose cost is unbounded.
//! Value order and equality are the sign tower's job ([`QuadVal::cmp_value`], which answers across
//! two spellings — subtracting two of them is the same-radical arithmetic below, and refuses);
//! structural equality is deliberately not offered until a consumer needs it by name.

use crate::memo::{Memo, recall};
use crate::scalar::{
    Num, W, cross3, dot, dot_sign, normal, parallel, plane_coeffs_at, vec_add, vec_scale, vec_sub,
    whole_cross, whole_dot,
};
use crate::{BigRat, HpBounded, Orient, Rat, off_axis, off_axis_scaled};
use num_bigint::BigInt;
use std::cell::RefCell;

/// A quadratic algebraic scalar `a + b·√c`, exact.
///
/// Invariants (kept by the constructors and every operation):
/// - `c ≥ 0` — a negative radicand means the value does not exist (a missed intersection has
///   no coordinates), so it is unrepresentable here; [`QuadVal::new`] refuses it.
/// - `b == 0 ⇔ c == 0` — a vanishing radical part is stored in one spelling (hygiene; this
///   does **not** make structural equality value equality, see the module docs).
///
/// Arithmetic is same-radical only: ℚ(√c) is closed under `+`/`−`/`×`, and mixing radicals is
/// a caller bug (debug-asserted, `None` in release) — "same" is the spelling, so `√c` and
/// `√(k²c)` mix too. A value with no radical (`c == 0`) is compatible with every radical. Two values that may
/// spell different radicals are compared by [`QuadVal::cmp_value`], or by [`biquad_sign`] on the
/// caller's own bilinear form.
#[derive(Clone, Copy, Debug)]
#[doc(hidden)]
pub struct QuadVal<N = Rat> {
    a: N,
    b: N,
    c: N,
}

impl<N: Num> QuadVal<N> {
    /// The checked constructor — `None` for `c < 0` (the value would not be real).
    pub fn new(a: N, b: N, c: N) -> Option<Self> {
        let rooted = match c.orient() {
            Orient::Negative => return None,
            Orient::Zero => false,
            Orient::Positive => !b.is_nought(),
        };
        Some(if rooted {
            QuadVal { a, b, c }
        } else {
            QuadVal::plain(a)
        })
    }

    /// A number, embedded (`a + 0·√0`).
    pub fn plain(a: N) -> Self {
        QuadVal {
            a,
            b: N::int(0),
            c: N::int(0),
        }
    }

    /// The part `a` without the radical.
    pub fn a(&self) -> N {
        self.a.clone()
    }

    /// The radical coefficient `b` (zero iff the value is spelled without a radical).
    pub fn b(&self) -> N {
        self.b.clone()
    }

    /// The radicand `c` (non-negative; zero iff the value is spelled without a radical).
    pub fn c(&self) -> N {
        self.c.clone()
    }

    /// The shared radical two operands agree on — `None` when they genuinely differ (a caller
    /// bug: same-radical arithmetic is this type's contract). An operand without a radical
    /// (`c = 0`) is compatible with anything.
    fn common_radical(&self, rhs: &Self) -> Option<N> {
        if self.c.is_nought() {
            Some(rhs.c.clone())
        } else if rhs.c.is_nought() || self.c.same(&rhs.c) {
            Some(self.c.clone())
        } else {
            debug_assert!(
                false,
                "same-radical arithmetic mixed √{:?} with √{:?}",
                self.c, rhs.c
            );
            None
        }
    }

    /// Exact addition; `None` on `Rat` overflow or a radical mismatch.
    pub fn checked_add(&self, rhs: &Self) -> Option<Self> {
        let c = self.common_radical(rhs)?;
        QuadVal::new(self.a.checked_add(&rhs.a)?, self.b.checked_add(&rhs.b)?, c)
    }

    /// Exact subtraction; `None` on `Rat` overflow or a radical mismatch.
    pub fn checked_sub(&self, rhs: &Self) -> Option<Self> {
        let c = self.common_radical(rhs)?;
        QuadVal::new(self.a.checked_sub(&rhs.a)?, self.b.checked_sub(&rhs.b)?, c)
    }

    /// Exact negation; `None` on overflow. Checked, not infallible: a reduced `Ratio` can hold
    /// `i128::MIN` (measured: `Rat::from_int(i128::MIN)` is a legal reduced value whose negation
    /// overflows), so claiming otherwise would be a panic path dressed as a proof.
    pub fn checked_neg(&self) -> Option<Self> {
        QuadVal::new(self.a.negated()?, self.b.negated()?, self.c.clone())
    }

    /// Exact multiplication within one radical:
    /// `(a₁+b₁√c)(a₂+b₂√c) = (a₁a₂ + b₁b₂c) + (a₁b₂ + a₂b₁)√c`.
    /// `None` on `Rat` overflow or a radical mismatch.
    pub fn checked_mul(&self, rhs: &Self) -> Option<Self> {
        let c = self.common_radical(rhs)?;
        let a = self
            .a
            .checked_mul(&rhs.a)?
            .checked_add(&self.b.checked_mul(&rhs.b)?.checked_mul(&c)?)?;
        let b = self
            .a
            .checked_mul(&rhs.b)?
            .checked_add(&rhs.a.checked_mul(&self.b)?)?;
        QuadVal::new(a, b, c)
    }

    /// Exact scaling by a number without a radical; `None` on overflow.
    pub fn scaled(&self, k: &N) -> Option<Self> {
        QuadVal::new(
            self.a.checked_mul(k)?,
            self.b.checked_mul(k)?,
            self.c.clone(),
        )
    }

    /// The exact sign — total ([`Num::Whole`] cannot overflow and `c ≥ 0` by invariant).
    pub fn sign(&self) -> Orient {
        // A value with no radical has `a`'s sign, and nothing is lifted. This is the common case
        // (every plane-named corner the mixed-ring parity evaluates), and `integerize` would
        // otherwise build four `BigInt`s to learn that `b·√c` is zero.
        if self.b.is_nought() {
            return self.a.orient();
        }
        // Integerize the radical first: √(p/q) = √(p·q)/q, folding 1/q into b.
        let (big_a, big_b, big_c) = integerize(&self.a, &self.b, &self.c);
        sign1_int(&big_a, &big_b, &big_c)
    }

    /// **The order of two values, whatever radicals they spell** — `sign(self − other)`.
    ///
    /// One radical (the same `c`, or either value without one) is a subtraction and
    /// [`QuadVal::sign`]. Two spellings — of one radical (`√c` and `√(k²c)`, the same number) or of
    /// two — are `(a₁ − a₂) + b₁√c₁ − b₂√c₂`, the element [`biquad_sign`] closes, so the answer never
    /// depends on how the radicals were written. `None` is checked-`Rat` overflow only.
    ///
    /// A named method, not `Ord`: the order can fail, and a comparison a sort rides into must not.
    pub fn cmp_value(&self, other: &Self) -> Option<core::cmp::Ordering> {
        let sign = if self.b.is_nought() || other.b.is_nought() || self.c.same(&other.c) {
            self.checked_sub(other)?.sign()
        } else {
            biquad_sign(
                self.a.checked_sub(&other.a)?,
                self.b.clone(),
                other.b.negated()?,
                N::int(0),
                self.c.clone(),
                other.c.clone(),
            )?
        };
        Some(sign.into())
    }
}

impl QuadVal {
    /// [`QuadVal::plain`] of a rational.
    pub fn from_rat(a: Rat) -> Self {
        QuadVal::plain(a)
    }

    /// [`QuadVal::scaled`] by a rational.
    pub fn checked_mul_rat(&self, k: Rat) -> Option<QuadVal> {
        self.scaled(&k)
    }

    /// The value as a rational **when it is one**: `b = 0`, or `c` a perfect square (then
    /// `a + b·√c` exactly). `None` is an irrational value, not a failure.
    ///
    /// Judged on the **value**, never on `b == 0` alone: a perfect-square discriminant leaves
    /// `b ≠ 0` with a rational sum — a branch corner where a wall through the axis meets the rim,
    /// for one (such a corner is read by comparing values, the same rule).
    pub fn as_rat(&self) -> Option<Rat> {
        if self.b == Rat::from_int(0) {
            return Some(self.a);
        }
        let k = crate::sqrt_rat(self.c)?;
        (self.a).checked_add(Rat::checked_mul(self.b, k)?)
    }

    /// `a + b·√c` in plain `f64` — three roundings compose, so no nearest-`f64` promise;
    /// consumers that need a certified value go through the sign tower.
    ///
    /// **Witnesses, seeds and display only — never a decision.** Deciding on two of these
    /// hands the answer to `f64` rounding, which is what [`QuadVal::sign`] exists to take back. A
    /// seed is checked exactly before it is believed (`rational_between` verifies its midpoint
    /// against both ends); a witness location is drawn for a human and asserted only
    /// approximately.
    pub fn to_f64_approx(&self) -> f64 {
        self.a.to_f64() + self.b.to_f64() * self.c.to_f64().sqrt()
    }
}

/// `a + b·√c` with the radicand made an integer and all denominators cleared — the exact
/// integer triple whose sign equals the value's. Scaling by a positive rational preserves
/// sign, so: fold `1/q` (from `√(p/q) = √(pq)/q`) into `b`, then multiply through by the
/// (positive) product of the remaining denominators.
fn integerize<N: Num>(a: &N, b: &N, c: &N) -> (W<N>, W<N>, W<N>) {
    // √(p/q) = √(p·q) / q  (q > 0 — [`Num::ratio`] keeps denominators positive).
    let (cp, cq) = c.ratio();
    let big_c = &cp * &cq;
    // b/q √(pq): the radical's denominator joins b's.
    let ((an, ad), (bn, bd_raw)) = (a.ratio(), b.ratio());
    let bd = bd_raw * cq;
    // Multiply through by ad·bd (> 0): A = an·bd, B = bn·ad.
    (an * &bd, bn * ad, big_c)
}

/// One coordinate of a plane·plane·cylinder point, **exactly**: `(a + b·√c) / d` with `d > 0`.
///
/// **Integers, not `Rat` — and that is the whole design.** The point is
/// `line.base() + s·line.dir()`, and building that in `QuadVal` over `Rat` can overflow `i128` on the
/// way in. Every comparison below would then decline for a reason that has nothing to do with the
/// geometry, which is the one thing this file exists to prevent. So the coordinate is carried to
/// [`Num::Whole`] before anything is multiplied.
///
/// **Not [`integerize`].** That one scales by a *positive* factor to make the radicand integral,
/// which preserves the **sign** and not the value — fine inside one sign question, useless for
/// comparing two numbers built independently. This keeps `d` so the value survives.
struct AxisCoord<N: Num> {
    a: W<N>,
    b: W<N>,
    c: W<N>,
    d: W<N>,
}

/// The coordinate of `line.base() + s·line.dir()` on `axis`, exact.
///
/// `√(cn/cd) = √(cn·cd)/cd` folds the radicand's denominator into `b`, so the radicand comes out
/// integral (`c`) and everything else rides one positive denominator.
fn axis_coord<N: Num>(line: &MeetLine<N>, s: &QuadVal<N>, axis: usize) -> AxisCoord<N> {
    // Every consumer below divides by `d` or clears it as a positive factor, so its sign is
    // load-bearing. It holds because [`Num::ratio`] keeps denominators positive — said here because
    // this is where it is relied on.
    let (base_n, base_d) = line.base[axis].ratio();
    let (dir_n, dir_d) = line.dir[axis].ratio();
    let (a_n, a_d) = s.a.ratio();
    let (b_n, b_d) = s.b.ratio();
    let (c_n, c_d) = s.c.ratio();
    // base/base_d + (a_n/a_d)·(dir_n/dir_d)  +  (b_n/b_d)·(dir_n/dir_d)/c_d · √(c_n·c_d)
    let d = &base_d * &a_d * &dir_d * &b_d * &c_d;
    let a = &base_n * (&a_d * &dir_d * &b_d * &c_d) + &a_n * &dir_n * (&base_d * &b_d * &c_d);
    let b = &b_n * &dir_n * (&base_d * &a_d);
    debug_assert!(d.orient() == Orient::Positive, "a denominator is positive");
    AxisCoord {
        a,
        b,
        c: c_n * c_d,
        d,
    }
}

/// **The point of a plane·plane·cylinder crossing in plain `f64`** — for witnesses and display,
/// never a decision (see [`QuadVal::to_f64_approx`]).
///
/// Total: the exact coordinate is built in `BigInt`, so there is no width at which this stops
/// answering. A caller that assembled the same expression in `QuadVal` would lose the point
/// instead.
///
/// **And the division cannot go to `inf/inf`.** That is the worry worth checking: both parts
/// are `BigInt` and `f64` runs out at `10^308`. It cannot happen *because of the input type* —
/// every part comes from a `Rat` (i128, under `10^38`), and the products here reach at most five
/// of them, so nothing exceeds about `10^190`. ⇒ the bound is the argument type's, not this
/// function's: an input carrying `BigInt` coefficients would break it, and the `expect` below is
/// where that would be heard rather than silently returning `NaN`.
#[doc(hidden)]
pub fn branch_point_approx(line: &MeetLine, s: &QuadVal) -> [f64; 3] {
    core::array::from_fn(|axis| {
        let k = axis_coord(line, s, axis);
        let f = |x: &BigInt| -> f64 {
            use num_traits::ToPrimitive;
            x.to_f64()
                .expect("a coordinate built from `Rat` parts stays inside f64's range")
        };
        (f(&k.a.0) + f(&k.b.0) * f(&k.c.0).sqrt()) / f(&k.d.0)
    })
}

/// **Which side of a plane·plane·cylinder point a three-plane point lies on, along one axis** —
/// `Positive` when the three-plane point's coordinate is the larger. Exact and **total**.
///
/// The two vertices an arrangement holds are named in different worlds: a
/// three-plane node is a point ([`Num::Point`]: over `Rat` a [`crate::MeetPoint`], `Narrow` or
/// `Wide`), a branch node is
/// `a + b√c`. `loop_winding` needs the lexicographically least node of a ring, so it must compare
/// across them — and this is that comparison, reduced to one first-storey sign:
/// `sign((m/dm) − (a + b√c)/d) = sign((m·d − a·dm) + (−b·dm)√c)` since both denominators are
/// positive.
///
/// **The caller supplies the point.** How it was solved is not this predicate's business —
/// in the population that reaches here, every plane class carries a canonical name (the cylinder
/// gate demands `base_rat`), so [`crate::three_planes_big`] answers; a caller without one would
/// need a door onto the integer core, and none is opened until such a caller exists.
///
/// **What this rests on: exact plane coefficients.** A rotated plane has them in [`crate::NumDef`]
/// and no rational name; the cylinder gate refuses it upstream (`wp.rotated`, and a class with no
/// `base_rat`), so the boolean asks this of rational planes only.
#[doc(hidden)]
pub fn cmp_coord_meet_branch<N: Num>(
    m: &N::Point,
    line: &MeetLine<N>,
    s: &QuadVal<N>,
    axis: usize,
) -> Orient {
    let (mm, dm) = N::point_lift(m);
    let k = axis_coord(line, s, axis);
    sign1_int(&(&mm[axis] * &k.d - &k.a * &dm), &(-(&k.b * &dm)), &k.c)
}

/// **The order of two plane·plane·cylinder points along one axis** — `Positive` when the first is
/// the larger. Exact and **total**.
///
/// **Same radical first, because it is cheaper — not because it is safer.** Two crossings of one
/// segment with one circle are the two roots of a single quadratic, so they share a radicand and
/// the difference stays on the first storey; that is also the pair an arc split meets most often.
/// Different radicands (two different segments cutting one circle, or two circles) — or one spelled
/// two ways — land on the second storey, and `biquad_sign_int` answers there without declining
/// either — the `None` on its public entry is a *domain* answer (a negative radicand), which a
/// discriminant cannot be.
#[doc(hidden)]
pub fn cmp_coord_branch<N: Num>(
    first: (&MeetLine<N>, &QuadVal<N>),
    second: (&MeetLine<N>, &QuadVal<N>),
    axis: usize,
) -> Orient {
    let p = axis_coord(first.0, first.1, axis);
    let q = axis_coord(second.0, second.1, axis);
    let a = &p.a * &q.d - &q.a * &p.d;
    let (b, c) = (&p.b * &q.d, -(&q.b * &p.d));
    if p.c.seen_same(&q.c) {
        return sign1_int(&a, &(b + c), &p.c);
    }
    biquad_sign_int(&a, &b, &c, &W::int(0), &p.c, &q.c)
}

/// `sign(A + B·√C)`, `C ≥ 0` — one storey of the tower ([`W::root_sign`]), whose ladder it is: a zero
/// radicand first (`B·√0 = 0` whatever `B` is), and on opposite signs `sign(A) · sign(A² − B²·C)`
/// — the comparison alone does not carry the answer's sign (`A < 0`, `B > 0`, `A² < B²C` is a
/// *positive* value while `A² − B²C` is negative).
pub(crate) fn sign1_int<N: Num>(a: &W<N>, b: &W<N>, c: &W<N>) -> Orient {
    W::root_sign([c], [a, b])
}

/// `sign(A + B√u + C√v + D√(u·v))` for `u, v ≥ 0` — the second storey of the
/// tower, the sign a circular-order comparison on a cylinder face reduces to (two points born
/// of different cutting planes carry different discriminants).
///
/// `None` iff a radicand is negative (no such real value — the caller asked about a point
/// that does not exist). Otherwise total: the recursion runs in [`Num::Whole`].
///
/// The element is `P + √v·Q` with `P = A + B√u`, `Q = C + D√u` — two storeys of the tower
/// ([`W::root_sign`]), `√u` below `√v`.
#[doc(hidden)]
pub fn biquad_sign<N: Num>(a: N, b: N, c: N, d: N, u: N, v: N) -> Option<Orient> {
    if u.orient() == Orient::Negative || v.orient() == Orient::Negative {
        // A domain answer, not a caller bug (the `QuadVal::new` contract): a negative
        // radicand means the value asked about does not exist.
        return None;
    }
    // Integerize both radicals: √(pu/qu) = √(pu·qu)/qu folds 1/qu into b and d; likewise v.
    // √(u·v) integerizes consistently: √(U·V)/(qu·qv) with U = pu·qu, V = pv·qv.
    let ((up, uq), (vp, vq)) = (u.ratio(), v.ratio());
    let (big_u, big_v) = (&up * &uq, &vp * &vq);
    // Coefficient denominators after folding: a/1, b/qu, c/qv, d/(qu·qv) — then clear the
    // rational denominators by the (positive) product of all four.
    let ((an, ad), (bn, bd), (cn, cd), (dn, dd)) = (a.ratio(), b.ratio(), c.ratio(), d.ratio());
    let (bd, cd, dd) = (bd * &uq, cd * &vq, dd * &uq * &vq);
    let big_a = &an * &bd * &cd * &dd;
    let big_b = &bn * &ad * &cd * &dd;
    let big_c = &cn * &ad * &bd * &dd;
    let big_d = &dn * &ad * &bd * &cd;
    Some(biquad_sign_int(
        &big_a, &big_b, &big_c, &big_d, &big_u, &big_v,
    ))
}

/// **`√a > √b + √c`** for non-negative `a`, `b`, `c` — the one comparison the strip decomposition and
/// the reach comparison both reduce to, in the scale their caller already works in: the strict
/// reading of [`sqrt_root_sum`].
///
/// **It takes the first term squared** because that is how both callers hold it: the strip's
/// `U` is known through `U²` and a separate sign, and a rational `g` squares exactly. Taking
/// `√a` rather than `g` is what lets the two share this line at all.
pub(crate) fn sqrt_exceeds_root_sum<N: Num>(a: &W<N>, b: &W<N>, c: &W<N>) -> bool {
    sqrt_root_sum(a, b, c) == Orient::Positive
}

/// `sign(√a − √b − √c)`, `a, b, c ≥ 0` — the boundary **named**: `Zero` is `√a = √b + √c`, so a
/// caller that needs the closed reading and one that needs the open one read the same answer.
///
/// Three generators of the tower ([`W::root_sign`]); a zero radicand is that generator silenced
/// (`c = 0` leaves `a` against `b`).
pub(crate) fn sqrt_root_sum<N: Num>(a: &W<N>, b: &W<N>, c: &W<N>) -> Orient {
    // The coefficients of g₀, g₁ and g₂.
    let (o, p, m) = (W::int(0), W::int(1), W::int(-1));
    W::root_sign([a, b, c], [&o, &p, &m, &o, &m, &o, &o, &o])
}

/// **Is `g` beyond the sum of two roots?** — `g > √p + √q` exactly, for `p, q ≥ 0`.
///
/// The proposition two bounded reaches ask of each other: each end of a reach is a rational base
/// and a radical, so "these two intervals are disjoint" is a gap against *two* roots, not one.
/// `nacre-ops`' cylinder gate is the caller.
///
/// **No new algebra**: it is [`biquad_sign`] with the coefficients this shape fixes —
/// `sign(g − √p − √q)`, whose `√(p·q)` coefficient is zero. The degenerate `q = 0` (one root, the
/// question a rational interval asks) falls out of that function's own `√v` guard, so there is no
/// second spelling here and no branch to keep in step.
///
/// `None` only if a radicand is negative — the value asked about is not real.
#[doc(hidden)]
pub fn exceeds_root_sum<N: Num>(g: N, p: N, q: N) -> Option<bool> {
    if p.orient() == Orient::Negative || q.orient() == Orient::Negative {
        return None; // a negative radicand: the value asked about is not real
    }
    if g.orient() != Orient::Positive {
        return Some(false); // no sum of roots is below a non-positive number
    }
    // One positive scale for all three, so `√(k·g²) > √(k·p) + √(k·q)` is the same question.
    let ((gn, gd), (pn, pd), (qn, qd)) = (g.ratio(), p.ratio(), q.ratio());
    // Scaling all three by `K = gd²·pd·qd` keeps the question: `√(K·g²) > √(K·p) + √(K·q)`.
    Some(sqrt_exceeds_root_sum(
        &(&gn * &gn * &pd * &qd),
        &(&pn * &qd * (&gd * &gd)),
        &(&qn * &pd * (&gd * &gd)),
    ))
}

fn biquad_sign_int<N: Num>(a: &W<N>, b: &W<N>, c: &W<N>, d: &W<N>, u: &W<N>, v: &W<N>) -> Orient {
    // (A + B√u) + √v·(C + D√u): two generators, √u below √v.
    W::root_sign([u, v], [a, b, c, d])
}

// ──────────────────── plane · plane · cylinder ────────────────────
//
// Pure numeric, handle-ignorant: planes arrive as `[N; 4]` (n·x + d = 0), the cylinder as its raw
// fields. The producers in topo/ops translate their handles down to these values.

type V3<N = Rat> = [N; 3];

fn is_zero3<N: Num>(x: &V3<N>) -> bool {
    x.iter().all(N::is_nought)
}

/// The line two intersecting planes share — the structure a
/// plane·plane·cylinder point rides ("point = line + parameter"): holding the point this way
/// makes "all three coordinates share one radical" structural instead of an invariant to
/// police, and lets `plane_side` collapse to one `QuadVal` multiply-add.
///
/// Only [`plane_plane_cylinder`] constructs one. `base` is derived deterministically (Cramer
/// against the auxiliary plane `ℓ·x = 0`, i.e. the point of the line closest to the origin),
/// so recomputing the meet reproduces the same parameters `s` bit-for-bit; the *order* of the
/// two roots along `dir` is base-independent either way.
#[derive(Clone, Debug)]
#[doc(hidden)]
pub struct MeetLine<N = Rat> {
    base: V3<N>,
    dir: V3<N>,
}

impl<N: Num> MeetLine<N> {
    /// A point of the line, exact.
    pub fn base(&self) -> V3<N> {
        self.base.clone()
    }

    /// The line's direction `n₁ × n₂`, raw (unnormalized), exact.
    pub fn dir(&self) -> V3<N> {
        self.dir.clone()
    }

    /// The line's point at parameter `t`, `base + t·dir`, exact; `None` on overflow.
    pub fn point_at(&self, t: N) -> Option<V3<N>> {
        vec_add(&self.base, &vec_scale(&self.dir, &t)?)
    }

    /// The line's point at a root `s` of a meet, `base + s·dir`, as stated numbers — unbounded,
    /// where [`MeetLine::point_at`] is not.
    pub fn stated_at(&self, s: &QuadVal<N>) -> [crate::NumDef; 3] {
        let s = crate::NumDef::from(s);
        core::array::from_fn(|k| self.base[k].stated().add(&self.dir[k].stated().mul(&s)))
    }
}

/// What two planes and a cylinder share — every outcome has its own name, no silent
/// fallback. `Pair`'s parameters are in ascending order along [`MeetLine::dir`] (`A > 0` by
/// Cauchy–Schwarz once the degenerate arms are peeled off, so the ordering is well-defined).
#[derive(Clone, Debug)]
#[doc(hidden)]
pub enum CylinderMeet<N = Rat> {
    /// The planes are one plane (proportional 4-vectors) — their meet is a plane, not a line.
    /// Reachable: a nameless/`Through` population can hold one geometric plane as two handles.
    CoincidentPlanes,
    /// Parallel and distinct — no line at all.
    ParallelPlanes,
    /// The line is parallel to the axis and lies **on** the cylinder — a ruling; the meet is
    /// the whole line, not points.
    OnRuling(MeetLine<N>),
    /// Parallel to the axis, off the surface (inside or outside) — no intersection.
    AxisParallelMiss(MeetLine<N>),
    /// The line crosses the cylinder's ambient quadric nowhere (negative discriminant).
    Miss(MeetLine<N>),
    /// Tangent — a double root, with no radical.
    Tangent { line: MeetLine<N>, s: N },
    /// Two points, `s[0] < s[1]` along `dir`.
    Pair {
        line: MeetLine<N>,
        s: [QuadVal<N>; 2],
    },
}

/// **Which crossing of a plane pair's line with a cylinder a point is.** The line `p ∩ q` meets a
/// cylinder in at most two points, ordered by their parameter along `ℓ = n_p × n_q` — the order of
/// [`plane_plane_cylinder`]'s `Pair` for the planes in that order: `Lo` the smaller, `Hi` the
/// larger, `Double` the one point of a tangency. Reversing `ℓ` — swapping the planes, or negating
/// either normal — trades `Lo` and `Hi` ([`QuadRoot::canonical`]).
///
/// The derived `Ord` is `Lo < Hi < Double`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[doc(hidden)]
pub enum QuadRoot {
    /// The smaller parameter along the meet-line direction.
    Lo,
    /// The larger parameter.
    Hi,
    /// **A tangency: the two roots coincide, so there is one point.**
    ///
    /// A stored variant, not just a solver's report: spelling a tangency `Lo` would leave `Lo`
    /// meaning either "the smaller of two" or "the only one", and then nothing holding a name
    /// could tell whether a re-sort should toggle it.
    Double,
}

impl QuadRoot {
    /// **The name the same point takes once the two planes are swapped.**
    ///
    /// Not "the other root" — the *other name for this point*, which is what a swap needs. For a
    /// genuine pair the swap sends `lo ↦ −hi` and `hi ↦ −lo` (see [`Self::canonical`]), so the
    /// two names trade places. For a tangency `s = mid` and the swap sends `mid ↦ −mid` along
    /// `ℓ ↦ −ℓ`: **the point goes to itself**, so its name does too.
    #[inline]
    pub fn flipped(self) -> QuadRoot {
        match self {
            QuadRoot::Lo => QuadRoot::Hi,
            QuadRoot::Hi => QuadRoot::Lo,
            QuadRoot::Double => QuadRoot::Double,
        }
    }

    /// **The one place "which root is it, once the pair is put in canonical order" is answered.**
    ///
    /// A name that stores its two planes ascending defines its root against the meet line
    /// `ℓ = n₁ × n₂` of *that* order. So anything holding a solver's `(pair, root)` in some other
    /// order has to restate the root — and the restatement is a
    /// **derivation, not a convention**. Swapping the two planes in
    /// [`plane_plane_cylinder`] sends `ℓ ↦ −ℓ` while `base` is invariant (the
    /// Cramer system's row swap and its row-2 sign change cancel in numerator and denominator
    /// alike), leaves `a`, `c` and the discriminant alone and sends `b ↦ −b`. So the roots become
    /// `lo′ = −hi` and `hi′ = −lo`, and `base + lo′·(−ℓ) = base + hi·ℓ`: the swapped `Lo` and the
    /// original `Hi` are **the same point**.
    ///
    /// **A tangency is the exception, and it is not written here.** With `disc = 0` there is
    /// one point and the swap fixes it, so its name must not change — which is exactly what
    /// [`Self::flipped`] already says about [`QuadRoot::Double`]. The exception lives in the
    /// primitive, so this function has no special case to get wrong.
    ///
    /// **The rule this states is not about swapping — it is about `ℓ`.** `Lo`/`Hi` are the
    /// order along `ℓ`, so *anything* that reverses `ℓ` trades the two names, and the swap is
    /// only the case this function can see. Negating either normal is another: the plane is the
    /// same set, and `plane_plane_cylinder` fixes the base by `{n₁·x = −d₁, n₂·x = −d₂, ℓ·x = 0}`
    /// — a condition `−ℓ` satisfies identically — so the base does not move and `ℓ` alone
    /// reverses. ⇒ **flip once per reversal; an even number is no flip at all.**
    #[inline]
    pub fn canonical<T: Ord>(pair: [T; 2], root: QuadRoot) -> ([T; 2], QuadRoot) {
        let [first, second] = pair;
        if second < first {
            ([second, first], root.flipped())
        } else {
            ([first, second], root)
        }
    }

    /// **The name the same point takes along another pair holding its line** — kept where the two
    /// pairs' directions `ℓ` agree, [`Self::flipped`] where they oppose. Two pairs of planes holding
    /// one line have parallel `ℓ`, and `plane_plane_cylinder` fixes the base by `ℓ·x = 0`, which a
    /// parallel `ℓ` satisfies identically: the base is one point, and the order along the line is
    /// the order along either direction or its reverse. [`Self::canonical`] is the case where the
    /// other pair is this one swapped.
    #[inline]
    pub fn along(self, agrees: bool) -> QuadRoot {
        if agrees { self } else { self.flipped() }
    }

    /// **The crossing this name means**, in the meet its two classes' statements solve to (in
    /// the name's order) — `None` where the meet does not hold it: a `Double` of a pair, a `Lo`
    /// or `Hi` of a tangency, or a meet with no crossing.
    pub fn crossing<N: Num>(self, meet: &CylinderMeet<N>) -> Option<(MeetLine<N>, QuadVal<N>)> {
        match (meet, self) {
            (CylinderMeet::Pair { line, s }, QuadRoot::Lo) => Some((line.clone(), s[0].clone())),
            (CylinderMeet::Pair { line, s }, QuadRoot::Hi) => Some((line.clone(), s[1].clone())),
            (CylinderMeet::Tangent { line, s }, QuadRoot::Double) => {
                Some((line.clone(), QuadVal::plain(s.clone())))
            }
            _ => None,
        }
    }
}

/// **Which of wall `w`'s rulings of cylinder `def` a point of the cylinder lies on** — the point
/// `base + s·dir` of a meet line ([`plane_plane_cylinder`]'s), and the sign of `(x − o)·(m × n_w)`:
/// the side of the plane through the axis with normal `m × n_w`, `0` on that plane. A wall that cuts
/// the cylinder within its radius does so in two rulings, symmetric about that plane, so the sign
/// tells them apart; a wall tangent to the cylinder touches it in one ruling, on that plane — `0`.
///
/// **Asked of the point, never read off a pierce name's root.** The root says which crossing along
/// the name's own pair's line the point is, and that is a ruling of `w` only when the name pairs
/// `w` — read off a name of any other pair it is wrong.
///
/// `None` is checked-`Rat` overflow only.
#[doc(hidden)]
pub fn ruling_side_signed<N: Num>(
    w: &[N; 4],
    def: &crate::Cylinder<N>,
    at: (&MeetLine<N>, &QuadVal<N>),
) -> Option<i8> {
    // `m × n_w` is across the axis already: its own off-axis part.
    side_of_axis_plane(&cross3(&def.dir(), normal(w))?, &def.origin(), at)
}

/// **The side of the plane through the axis `o + s·m` with normal `v⊥`** — `v` with its part
/// along `m` taken off — of a point `base + s·dir` of a meet line: the sign of `v⊥ · (x − o)`, `0`
/// on that plane. Any point of the axis serves as `o`.
///
/// For a point `x` of the cylinder, `v⊥ · (x − o) = v · g` with `g = (x − o)⊥` the radial vector
/// from the axis, so this is the sign of `v` against the radius at `x` — whatever plane `x` lies in,
/// because the axial part of `x − o` drops against `v⊥`. That is what makes one predicate serve a
/// circle (its plane across the axis) and an ellipse (a plane oblique to it) alike: a section's
/// points differ by their height along the axis, and the height is the part this does not read.
/// The radial reading of a section's point and its tangent ([`ccw_tangent_side`]) both come here,
/// and so does [`ruling_side_signed`] (`v = m × n_w`, already off the axis).
///
/// `None` is checked-`Rat` overflow only.
#[doc(hidden)]
pub fn axial_side<N: Num>(
    v: &[N; 3],
    o: &[N; 3],
    m: &[N; 3],
    at: (&MeetLine<N>, &QuadVal<N>),
) -> Option<i8> {
    side_of_axis_plane(&off_axis(v, m)?, o, at)
}

/// [`axial_side`] for a normal `w` already across the axis: the plane through `o` with normal `w`.
fn side_of_axis_plane<N: Num>(
    w: &[N; 3],
    o: &[N; 3],
    at: (&MeetLine<N>, &QuadVal<N>),
) -> Option<i8> {
    Some(plane_side(&plane_coeffs_at(w, o)?, at.0, at.1).signum())
}

/// **Which way a plane section of the cylinder runs at one of its points, against a direction
/// `d`** — the sign of `T · d`, where `T` is the section's tangent at `x = base + s·dir` travelling
/// counter-clockwise about the axis `m`, and the section is the cylinder's meet with a plane of
/// normal `n` (`n · m ≠ 0`); `0` where `T ⊥ d`.
///
/// The section's tangent at `x` is perpendicular to the plane's normal and to the surface normal
/// `g = (x − o)⊥`, so it is along `n × g`, and counter-clockwise about `m` it is
/// `T = sign(n·m)·(n × g)` (`(n × g)·(m × g) = (n·m)|g|²` — it agrees with the circle's
/// counter-clockwise tangent `m × g` exactly when `n·m > 0`). Then `T · d = sign(n·m)·(d × n) · g`,
/// and the last factor is [`axial_side`] of `d × n`. Across the axis (`n ∥ m`) this is the sign of
/// `d · (m × (x − c))`, a circle's own tangent. The sign of `n` cancels, so either facing serves.
///
/// `None` for a plane along the axis (`n · m = 0` — it meets the cylinder in rulings, not a
/// section) or checked-`Rat` overflow.
#[doc(hidden)]
pub fn ccw_tangent_side<N: Num>(
    n: &[N; 3],
    d: &[N; 3],
    o: &[N; 3],
    m: &[N; 3],
    at: (&MeetLine<N>, &QuadVal<N>),
) -> Option<i8> {
    let tilt = match dot_sign(n, m).signum() {
        0 => return None,
        s => s,
    };
    Some(tilt * axial_side(&cross3(d, n)?, o, m, at)?)
}

/// Where about a generator [`section_height_order`] looks: on it, or just after it
/// counter-clockwise about the axis — the way [`circular_order_about_seam`] counts θ — or just
/// before.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[doc(hidden)]
pub enum Toward {
    Before,
    At,
    After,
}

/// What [`section_height_order`] says of two plane sections.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[doc(hidden)]
pub enum SectionOrder {
    /// The first section's height against the second's along the axis `m`; `Equal` exactly when
    /// the two planes are one plane, or, asked [`Toward::At`] a generator, when the sections meet
    /// on it.
    Ordered(core::cmp::Ordering),
    /// Asked at no generator, though the two sections cross on the cylinder: the order changes
    /// around it, so there is no one answer — the caller left out a crossing it should have asked
    /// at.
    Crosses,
}

/// **Which of two plane sections of a cylinder is higher along its axis, beside one generator.**
///
/// On the cylinder every plane `L` not along the axis is a graph over θ: the generator through a
/// point `x` meets it at height `s_L = −L(x)/(n_L·m)` above `x`. The difference of two heights is
/// `R(x)/((n_P·m)(n_Q·m))` with `R = (n_P·m)·Q − (n_Q·m)·P`, whose normal is perpendicular to `m`:
/// `R` is the plane along the axis
/// through `P ∩ Q`, constant along every generator, zero exactly on the generators where the two
/// sections cross. So `sign(s_P − s_Q) = sign(R(x))·sign(n_P·m)·sign(n_Q·m)` at **any** point `x` of
/// the generator, and the sense of either plane cancels.
///
/// The answer just after or before the generator `at` (CGAL's `Compare_y_at_x_right`):
/// - `R(at) ≠ 0` — the sections are apart there and stay so nearby.
/// - `R(at) = 0`, they meet on it: the sign of `dR/dθ = n_R·(m × g) = g·(n_R × m)` decides — the
///   side of the plane through the axis with normal `n_R × m`, the reading [`axial_side`] makes —
///   negated before the generator.
/// - `dR/dθ = 0` too — `R` touches the cylinder along this generator: `R(θ) = R(o) + n_R·g(θ)`, and
///   at the touch `R''` is `R(o)`, the sign on both sides alike (an even zero, so not negated).
///
/// [`Toward::At`] reads the first arm alone: on the generator itself two sections that meet there
/// are level.
///
/// With no generator (`at = None`) the sections must not cross anywhere: then `R` misses the
/// cylinder or touches it, the whole cylinder lies on the axis point `o`'s side of it, and `R(o)`'s
/// sign answers. Where `R` does cut it — `R(o)² < r²·|n_R|²` — the answer is [`SectionOrder::Crosses`].
/// Two planes with parallel normals give `n_R = 0`: `R` is the constant `R(o)`, zero only for one
/// plane, and two planes across the axis compare as their axis parameters do.
///
/// Exact — it does not overflow. `None` is a plane along the axis only: its section is rulings,
/// not a graph.
#[doc(hidden)]
pub fn section_height_order<N: Num>(
    p: &[N; 4],
    q: &[N; 4],
    def: &crate::Cylinder<N>,
    at: Option<(&MeetLine<N>, &QuadVal<N>)>,
    toward: Toward,
) -> Option<SectionOrder> {
    let SectionPair {
        r,
        r_o,
        o,
        o_den,
        mi,
        tilt,
    } = SectionPair::of(p, q, def)?;
    let nr = normal(&r);
    let of = |s: i8| SectionOrder::Ordered((s * tilt).cmp(&0));
    let Some(at) = at else {
        return Some(match meet_of(nr, &r_o, &o_den, def) {
            SectionMeet::Cross => SectionOrder::Crosses,
            _ => of(r_o.orient().signum()),
        });
    };
    if nr.iter().all(W::is_nought) {
        return Some(of(r_o.orient().signum()));
    }
    let over_one = |x: W<N>| (x, W::int(1));
    match plane_side_big(&r.clone().map(over_one), at.0, at.1) {
        Orient::Zero if toward != Toward::At => {}
        o => return Some(of(o.signum())),
    }
    // `dR/dθ = n_R·(m × g) = g·(n_R × m)`: the side of the plane through the axis with normal
    // `w = n_R × m` (already across the axis), which [`axial_side`] reads for a narrow `w`.
    let w = whole_cross(nr, &mi);
    let through = (-whole_dot(&w, &o), o_den);
    let [w0, w1, w2] = w.map(over_one);
    let slope = plane_side_big(&[w0, w1, w2, through], at.0, at.1).signum();
    if slope != 0 {
        return Some(of(if toward == Toward::After {
            slope
        } else {
            -slope
        }));
    }
    // `R` touches the cylinder along this generator, so the axis lies off it: `R(o) ≠ 0`.
    debug_assert!(
        !r_o.is_nought(),
        "a plane along the axis touching the cylinder passes off the axis"
    );
    Some(of(r_o.orient().signum()))
}

/// **How two plane sections of a cylinder meet**: nowhere, touching at one generator, crossing at
/// two — or not at all apart, being one plane.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[doc(hidden)]
pub enum SectionMeet {
    Same,
    Apart,
    Touch,
    Cross,
}

/// **Where two plane sections of a cylinder meet** — the generators the line of their planes
/// pierces the cylinder along: none, one (a touch) or two. Exact; `None` only for a plane along
/// the axis, whose section is no graph over θ — the section readers lean on that `None`, and the
/// shape of the line of any two planes is [`line_meet_shape`]'s.
#[doc(hidden)]
pub fn section_meet<N: Num>(
    p: &[N; 4],
    q: &[N; 4],
    def: &crate::Cylinder<N>,
) -> Option<SectionMeet> {
    let sp = SectionPair::of(p, q, def)?;
    Some(meet_of(normal(&sp.r), &sp.r_o, &sp.o_den, def))
}

/// Two plane sections, both not along the axis, held as the one plane [`section_height_order`]
/// reads them through: `R = (n_P·m)·Q − (n_Q·m)·P`, along the axis through `P ∩ Q`. Every factor is
/// cleared of its denominators by a positive multiple, which scales `R`, its normal and `R(o)` by
/// positive factors and leaves every sign read off them; the arithmetic runs in [`Num::Whole`], since
/// `R`'s coefficients are products of the two planes' and checked `Rat` would put a width limit
/// inside a shape question (a bored cube scaled to `1e23` overflows it).
struct SectionPair<N: Num> {
    r: [W<N>; 4],
    /// `o_den·R(o)`, `o` the axis point.
    r_o: W<N>,
    o: [W<N>; 3],
    o_den: W<N>,
    mi: [W<N>; 3],
    /// `sign(n_P·m)·sign(n_Q·m)`.
    tilt: i8,
}

impl<N: Num> SectionPair<N> {
    fn of(p: &[N; 4], q: &[N; 4], def: &crate::Cylinder<N>) -> Option<Self> {
        let ((pi, _), (qi, _), (mi, _)) = (N::lift(p), N::lift(q), N::lift(&def.dir()));
        let (o, o_den) = N::lift(&def.origin());
        let (pm, qm) = (whole_dot(normal(&pi), &mi), whole_dot(normal(&qi), &mi));
        let tilt = pm.orient().signum() * qm.orient().signum();
        if tilt == 0 {
            return None;
        }
        let r: [W<N>; 4] = core::array::from_fn(|k| &pm * &qi[k] - &qm * &pi[k]);
        let r_o = whole_dot(normal(&r), &o) + &r[3] * &o_den;
        Some(Self {
            r,
            r_o,
            o,
            o_den,
            mi,
            tilt,
        })
    }
}

/// [`section_meet`] off `R`: with parallel normals `R` is the constant `R(o)` — one plane where
/// that is zero, apart otherwise; else `R` meets the cylinder as the axis lies nearer to it than
/// `r`, `R(o)² < r²·|n_R|²` (scaled by `o_den²` and `r²`'s denominator), touches it at equality.
fn meet_of<N: Num>(
    nr: &[W<N>; 3],
    r_o: &W<N>,
    o_den: &W<N>,
    def: &crate::Cylinder<N>,
) -> SectionMeet {
    if nr.iter().all(W::is_nought) {
        return if r_o.is_nought() {
            SectionMeet::Same
        } else {
            SectionMeet::Apart
        };
    }
    let (r2n, r2d) = N::square_lift(def.squared_radius());
    let reach = whole_dot(nr, nr);
    match (r_o * r_o * r2d).order(&(r2n * reach * o_den * o_den)) {
        core::cmp::Ordering::Less => SectionMeet::Cross,
        core::cmp::Ordering::Equal => SectionMeet::Touch,
        core::cmp::Ordering::Greater => SectionMeet::Apart,
    }
}

/// **How the line of two planes meets a cylinder's lateral surface, as a shape** — the
/// [`CylinderMeet`] arms without their values. A shape is a sign question, so it is answered at
/// any width ([`line_meet_shape`]); the values (the line's base point, the roots) are carried only
/// where checked `Rat` holds them ([`line_meet_exact`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[doc(hidden)]
pub enum LineShape {
    /// [`CylinderMeet::CoincidentPlanes`].
    CoincidentPlanes,
    /// [`CylinderMeet::ParallelPlanes`].
    ParallelPlanes,
    /// [`CylinderMeet::OnRuling`].
    OnRuling,
    /// [`CylinderMeet::AxisParallelMiss`].
    AxisParallelMiss,
    /// [`CylinderMeet::Miss`].
    Miss,
    /// [`CylinderMeet::Tangent`].
    Tangent,
    /// [`CylinderMeet::Pair`].
    Pair,
}

impl LineShape {
    /// The shape of a meet the checked road stated.
    pub fn of<N>(meet: &CylinderMeet<N>) -> LineShape {
        match meet {
            CylinderMeet::CoincidentPlanes => LineShape::CoincidentPlanes,
            CylinderMeet::ParallelPlanes => LineShape::ParallelPlanes,
            CylinderMeet::OnRuling(_) => LineShape::OnRuling,
            CylinderMeet::AxisParallelMiss(_) => LineShape::AxisParallelMiss,
            CylinderMeet::Miss(_) => LineShape::Miss,
            CylinderMeet::Tangent { .. } => LineShape::Tangent,
            CylinderMeet::Pair { .. } => LineShape::Pair,
        }
    }
}

/// **How the line `p ∩ q` meets cylinder `def`, as a shape, exact at any width.**
///
/// The question [`section_meet`] answers for two planes off the axis, taken over every pair: the
/// line lies in a plane `R` that runs along the axis — the [`SectionPair`]'s `R` where neither
/// plane does, the plane itself where one does — and `R` cuts the cylinder in two rulings, touches
/// it along one or misses it ([`meet_of`]); a line in `R` not along the axis crosses each ruling
/// once. Where both planes run along the axis the line does too, and it is on the surface exactly
/// when its distance to the axis is the radius. Parallel normals are one plane or no line. All in
/// [`Num::Whole`] — [`plane_plane_cylinder`] is the checked filter in front of it
/// ([`line_meet_exact`]).
#[doc(hidden)]
pub fn line_meet_shape<N: Num>(p: &[N; 4], q: &[N; 4], def: &crate::Cylinder<N>) -> LineShape {
    let ((pi, _), (qi, _), (mi, _)) = (N::lift(p), N::lift(q), N::lift(&def.dir()));
    let (o, o_den) = N::lift(&def.origin());
    let (np, nq) = (normal(&pi), normal(&qi));
    let l = whole_cross(np, nq);
    if l.iter().all(W::is_nought) {
        // Parallel normals: one plane iff the full 4-vectors are proportional, cross-multiplied
        // against a nonzero normal component (a plane's contract).
        let i = (0..3)
            .find(|&k| !pi[k].is_nought())
            .expect("a plane has a nonzero normal");
        return if (&pi[3] * &qi[i]).same(&(&qi[3] * &pi[i])) {
            LineShape::CoincidentPlanes
        } else {
            LineShape::ParallelPlanes
        };
    }
    let (pm, qm) = (whole_dot(np, &mi), whole_dot(nq, &mi));
    let r: [W<N>; 4] = match (pm.is_nought(), qm.is_nought()) {
        (false, false) => core::array::from_fn(|k| &pm * &qi[k] - &qm * &pi[k]),
        (true, false) => pi,
        (false, true) => qi,
        (true, true) => {
            // The line runs along the axis. Its point nearest the origin is
            // `X = (−d_p·(n_q × ℓ) − d_q·(ℓ × n_p)) / |ℓ|²`; with `w = X − o` over the common
            // denominator `|ℓ|²·o_den`, it is on the surface iff `|w × m|² = r²·|m|²`.
            let (a, b) = (whole_cross(nq, &l), whole_cross(&l, np));
            let ll = whole_dot(&l, &l);
            let w: [W<N>; 3] =
                core::array::from_fn(|k| (-&pi[3] * &a[k] - &qi[3] * &b[k]) * &o_den - &o[k] * &ll);
            let wm = whole_cross(&w, &mi);
            let den = &ll * &o_den;
            let (r2n, r2d) = N::square_lift(def.squared_radius());
            let reach = r2n * whole_dot(&mi, &mi) * &den * &den;
            return if (whole_dot(&wm, &wm) * r2d).same(&reach) {
                LineShape::OnRuling
            } else {
                LineShape::AxisParallelMiss
            };
        }
    };
    let nr = normal(&r);
    let r_o = whole_dot(nr, &o) + &r[3] * &o_den;
    match meet_of(nr, &r_o, &o_den, def) {
        SectionMeet::Cross => LineShape::Pair,
        SectionMeet::Touch => LineShape::Tangent,
        SectionMeet::Apart => LineShape::Miss,
        // `R`'s normal is nonzero: `pm·n_q − qm·n_p` with the normals not parallel, or a plane's.
        SectionMeet::Same => unreachable!("a plane holding the line has a nonzero normal"),
    }
}

/// **The exact meet of the line `p ∩ q` with cylinder `def`** — [`plane_plane_cylinder`] where
/// checked `Rat` holds its values, and where it does not, the meet's shape alone
/// ([`line_meet_shape`]), which a reader that needs no value answers from. The checked road is the
/// filter and the total shape runs behind it only; debug builds check that the two give one
/// shape wherever the checked road answers.
#[doc(hidden)]
pub fn line_meet_exact<N: Num>(
    p: &[N; 4],
    q: &[N; 4],
    def: &crate::Cylinder<N>,
) -> Result<CylinderMeet<N>, LineShape> {
    match plane_plane_cylinder(p, q, &def.origin(), &def.dir(), def.squared_radius()) {
        Some(meet) => {
            debug_assert_eq!(
                LineShape::of(&meet),
                line_meet_shape(p, q, def),
                "the checked meet and the exact shape disagree"
            );
            Ok(meet)
        }
        None => Err(line_meet_shape(p, q, def)),
    }
}

/// The exact meet of two planes and a cylinder's lateral surface.
///
/// `dir`/`r2` are the cylinder's **raw** axis direction and **squared** radius
/// ([`crate::Cylinder`]'s fields — the truth holds `r²`, which is rational for every circle through
/// rational points); preconditions `dir ≠ 0`, `r2 > 0` are the caller's (doc + debug_assert —
/// this pure-numeric door is outside the constructor's guard).
///
/// `None` means checked-`Rat` overflow — an honest decline, never a wrong variant.
#[doc(hidden)]
pub fn plane_plane_cylinder<N: Num>(
    p1: &[N; 4],
    p2: &[N; 4],
    origin: &V3<N>,
    dir: &V3<N>,
    r2: &N::Square,
) -> Option<CylinderMeet<N>> {
    N::plane_plane_cylinder(p1, p2, origin, dir, r2)
}

/// [`plane_plane_cylinder`] over rationals, looked up first.
pub(crate) fn plane_plane_cylinder_recalled(
    p1: &[Rat; 4],
    p2: &[Rat; 4],
    origin: &V3,
    dir: &V3,
    r2: &BigRat,
) -> Option<CylinderMeet> {
    /// Two planes, the axis (a point and a direction) and the squared radius.
    type Question = ([[Rat; 4]; 2], [V3; 2], BigRat);
    thread_local! {
        static MEETS: RefCell<Memo<Question, Option<CylinderMeet>>> = RefCell::default();
    }
    recall(
        &MEETS,
        ([*p1, *p2], [*origin, *dir], r2.clone()),
        |([p1, p2], [origin, dir], r2)| plane_plane_cylinder_uncached(p1, p2, origin, dir, r2),
    )
}

/// [`plane_plane_cylinder`], worked out.
pub(crate) fn plane_plane_cylinder_uncached<N: Num>(
    p1: &[N; 4],
    p2: &[N; 4],
    origin: &V3<N>,
    dir: &V3<N>,
    r2: &N::Square,
) -> Option<CylinderMeet<N>> {
    debug_assert!(!is_zero3(dir), "cylinder axis must be nonzero");
    debug_assert!(
        N::square_orient(r2) == Orient::Positive,
        "cylinder squared radius must be positive"
    );
    let (n1, n2) = (normal(p1), normal(p2));
    let l = cross3(n1, n2)?;
    if is_zero3(&l) {
        // Parallel normals: coincident iff the full 4-vectors are proportional. Cross-multiply
        // against a nonzero normal component (both normals are nonzero — a plane's contract).
        let i = (0..3)
            .find(|&k| !n1[k].is_nought())
            .expect("a plane has a nonzero normal");
        let coincident = p2[3].checked_mul(&n1[i])?.same(&p1[3].checked_mul(&n2[i])?);
        return Some(if coincident {
            CylinderMeet::CoincidentPlanes
        } else {
            CylinderMeet::ParallelPlanes
        });
    }
    // Deterministic base: Cramer for { n₁·x = −d₁, n₂·x = −d₂, ℓ·x = 0 }. The system's
    // determinant is ℓ·(n₁×n₂) = |ℓ|² > 0.
    let det = dot(&l, &l)?;
    let rhs = [p1[3].negated()?, p2[3].negated()?, N::int(0)];
    let col = |k: usize| -> V3<N> { [n1[k].clone(), n2[k].clone(), l[k].clone()] };
    let det3 = |c0: &V3<N>, c1: &V3<N>, c2: &V3<N>| -> Option<N> { dot(c0, &cross3(c1, c2)?) };
    let mut base = [N::int(0), N::int(0), N::int(0)];
    for (k, out) in base.iter_mut().enumerate() {
        // Replace column k by the rhs (columns here are the rows' k-th entries).
        let cols: [V3<N>; 3] = core::array::from_fn(|j| if j == k { rhs.clone() } else { col(j) });
        *out = det3(&cols[0], &cols[1], &cols[2])?.checked_div(&det)?;
    }
    line_cylinder(&base, &l, (origin, dir, r2))
}

/// **Where the line `base + s·along` meets a cylinder's lateral surface** — what
/// [`plane_plane_cylinder`] answers for two planes, of a line in hand. The cylinder is its axis (a
/// point and a direction) and its squared radius. `None` means checked-`Rat` overflow.
#[doc(hidden)]
pub fn line_cylinder<N: Num>(
    base: &V3<N>,
    along: &V3<N>,
    (origin, dir, r2): (&V3<N>, &V3<N>, &N::Square),
) -> Option<CylinderMeet<N>> {
    let line = MeetLine {
        base: base.clone(),
        dir: along.clone(),
    };
    let [a, b, c] = line_cylinder_quadratic(&line, origin, dir, r2)?;

    if a.is_nought() {
        // ℓ ∥ axis: substituting ℓ = k·m makes B vanish identically — checked, not assumed.
        debug_assert!(
            b.is_nought(),
            "A = 0 forces B = 0 for a line parallel to the axis"
        );
        return Some(if c.is_nought() {
            CylinderMeet::OnRuling(line)
        } else {
            CylinderMeet::AxisParallelMiss(line)
        });
    }
    debug_assert!(
        a.orient() == Orient::Positive,
        "A = |ℓ|²|m|² − (ℓ·m)² is nonnegative (Cauchy–Schwarz)"
    );
    let disc = b
        .checked_mul(&b)?
        .checked_sub(&N::int(4).checked_mul(&a)?.checked_mul(&c)?)?;
    let crosses = disc.orient();
    if crosses == Orient::Negative {
        return Some(CylinderMeet::Miss(line));
    }
    let two_a = N::int(2).checked_mul(&a)?;
    let mid = b.negated()?.checked_div(&two_a)?;
    if crosses == Orient::Zero {
        return Some(CylinderMeet::Tangent { line, s: mid });
    }
    let half = N::int(1).checked_div(&two_a)?;
    let lo = QuadVal::new(mid.clone(), half.negated()?, disc.clone())?;
    let hi = QuadVal::new(mid, half, disc)?;
    Some(CylinderMeet::Pair { line, s: [lo, hi] })
}

/// **The line `base + s·dir` against the cylinder about `origin + t·axis` of squared radius `r2`** —
/// the coefficients `[A, B, C]` of `A·s² + B·s + C = |w|²|m|² − (w·m)² − r²|m|²`, `w` the point's
/// offset from `origin` and `m` the axis: zero on the cylinder, negative inside its radius,
/// positive outside. The one spelling of that quadratic — [`plane_plane_cylinder`] solves it, and
/// [`radial_side_signed`] evaluates it at a point of a line that need not be the cylinder's meet.
///
/// `None` means checked-`Rat` overflow, or a squared radius too wide for `Rat`.
fn line_cylinder_quadratic<N: Num>(
    line: &MeetLine<N>,
    origin: &V3<N>,
    axis: &V3<N>,
    r2: &N::Square,
) -> Option<[N; 3]> {
    let m = axis;
    let w0 = vec_sub(&line.base, origin)?;
    let mm = dot(m, m)?;
    let ll = dot(&line.dir, &line.dir)?;
    let lm = dot(&line.dir, m)?;
    let w0m = dot(&w0, m)?;
    let w0l = dot(&w0, &line.dir)?;
    let w0w0 = dot(&w0, &w0)?;
    let a = ll.checked_mul(&mm)?.checked_sub(&lm.checked_mul(&lm)?)?;
    let b = N::int(2).checked_mul(&w0l.checked_mul(&mm)?.checked_sub(&w0m.checked_mul(&lm)?)?)?;
    let c = w0w0
        .checked_mul(&mm)?
        .checked_sub(&w0m.checked_mul(&w0m)?)?
        .checked_sub(&N::square_num(r2)?.checked_mul(&mm)?)?; // a wide square declines here, as `r·r` did
    Some([a, b, c])
}

/// **Which side of cylinder `def`'s lateral surface the point `base + s·dir` lies on** —
/// [`Orient::Negative`] inside its radius, [`Orient::Zero`] on the surface, [`Orient::Positive`]
/// outside: the sign of [`line_cylinder_quadratic`] of the point's own line against `def`, at `s`.
/// The line is any meet line the point lies on — a pierce point of another cylinder is asked
/// against this one here, one `a + b√c` sign. [`cylinder_radial_side`] is the same question of a
/// point stated by its coordinates.
///
/// `None` means checked-`Rat` overflow, or a squared radius too wide for `Rat`.
#[doc(hidden)]
pub fn radial_side_signed<N: Num>(
    def: &crate::Cylinder<N>,
    (line, s): (&MeetLine<N>, &QuadVal<N>),
) -> Option<Orient> {
    let [a, b, c] = line_cylinder_quadratic(line, &def.origin(), &def.dir(), def.squared_radius())?;
    let v = s
        .checked_mul(s)?
        .scaled(&a)?
        .checked_add(&s.scaled(&b)?)?
        .checked_add(&QuadVal::plain(c))?;
    Some(v.sign())
}

/// **[`plane_plane_cylinder`] with interval planes** — the line `p₁ ∩ p₂` and its quadratic against
/// the cylinder, for a plane whose coefficients are known only to an interval (one with no world
/// statement, met through its witness triangle).
///
/// **The same conventions, so a name means the same point under either number**: the line runs
/// along `n₁ × n₂`, its base is the Cramer solution with `ℓ·x = 0`, and the roots are ordered along
/// that direction (`Lo` = `mid − √disc / 2A`). The caller passes the coefficients in the order the
/// name's canonical pair takes, exactly as it does for the exact solve.
///
/// `None` where the line cannot be formed — `|ℓ|²` not proved positive (the planes may be
/// parallel), or a divisor the precision cannot keep from zero. An interval proves `≠`, never `=`,
/// so there is no `OnRuling`/`Tangent` answer here: the caller asks [`LineQuadHp::root`], which
/// declines unless the line provably crosses the surface twice.
#[doc(hidden)]
pub fn plane_plane_cylinder_hp(
    p1: &[HpBounded; 4],
    p2: &[HpBounded; 4],
    origin: &V3,
    dir: &V3,
    r2: &BigRat,
    prec: usize,
) -> Option<LineQuadHp> {
    use crate::{cross3_hp, dot3_hp};
    let rat = |r: Rat| HpBounded::of_rat(r, prec);
    let zero = rat(Rat::from_int(0));
    let ([n1 @ .., d1], [n2 @ .., d2]) = (p1, p2);
    let l = cross3_hp(n1, n2, prec);
    let det = dot3_hp(&l, &l, prec);
    if det.sign() != Some(true) {
        return None;
    }
    let rhs = [zero.sub(d1, prec), zero.sub(d2, prec), zero.clone()];
    let col = |k: usize| [n1[k].clone(), n2[k].clone(), l[k].clone()];
    let mut base = [zero.clone(), zero.clone(), zero.clone()];
    for (k, out) in base.iter_mut().enumerate() {
        // Replace column k by the rhs (columns here are the rows' k-th entries).
        let cols: [[HpBounded; 3]; 3] =
            core::array::from_fn(|j| if j == k { rhs.clone() } else { col(j) });
        *out = dot3_hp(&cols[0], &cross3_hp(&cols[1], &cols[2], prec), prec).div(&det, prec)?;
    }
    let m = dir.map(rat);
    let o = origin.map(rat);
    let r2 = HpBounded::of_bigint(r2.numer(), prec)
        .div(&HpBounded::of_bigint(r2.denom(), prec), prec)?;
    let w0 = [
        base[0].sub(&o[0], prec),
        base[1].sub(&o[1], prec),
        base[2].sub(&o[2], prec),
    ];
    let (mm, ll, lm) = (
        dot3_hp(&m, &m, prec),
        dot3_hp(&l, &l, prec),
        dot3_hp(&l, &m, prec),
    );
    let (w0m, w0l, w0w0) = (
        dot3_hp(&w0, &m, prec),
        dot3_hp(&w0, &l, prec),
        dot3_hp(&w0, &w0, prec),
    );
    let a = ll.mul(&mm, prec).sub(&lm.mul(&lm, prec), prec);
    let b = rat(Rat::from_int(2)).mul(&w0l.mul(&mm, prec).sub(&w0m.mul(&lm, prec), prec), prec);
    let c = w0w0
        .mul(&mm, prec)
        .sub(&w0m.mul(&w0m, prec), prec)
        .sub(&r2.mul(&mm, prec), prec);
    Some(LineQuadHp {
        base,
        dir: l,
        a,
        b,
        c,
    })
}

/// The line and quadratic [`plane_plane_cylinder_hp`] forms: `base + s·dir` meets the cylinder where
/// `A·s² + B·s + C = 0`.
#[derive(Clone, Debug)]
#[doc(hidden)]
pub struct LineQuadHp {
    pub base: [HpBounded; 3],
    pub dir: [HpBounded; 3],
    pub a: HpBounded,
    pub b: HpBounded,
    pub c: HpBounded,
}

impl LineQuadHp {
    /// The discriminant `B² − 4AC`.
    pub fn disc(&self, prec: usize) -> HpBounded {
        let four = HpBounded::of_rat(Rat::from_int(4), prec);
        self.b
            .mul(&self.b, prec)
            .sub(&four.mul(&self.a, prec).mul(&self.c, prec), prec)
    }

    /// **The point at one root** — `hi` the larger along `dir` (`Hi`), else `Lo`. `None` unless
    /// `A > 0` and the discriminant `> 0` are both proved: a tangency or an axis-parallel line is a
    /// statement an interval cannot make.
    pub fn root(&self, hi: bool, prec: usize) -> Option<[HpBounded; 3]> {
        if self.a.sign() != Some(true) {
            return None;
        }
        let disc = self.disc(prec);
        if disc.sign() != Some(true) {
            return None;
        }
        let two_a = HpBounded::of_rat(Rat::from_int(2), prec).mul(&self.a, prec);
        let zero = HpBounded::of_rat(Rat::from_int(0), prec);
        let mid = zero.sub(&self.b, prec).div(&two_a, prec)?;
        let half = disc.mul(&disc.inv_sqrt(prec)?, prec).div(&two_a, prec)?;
        let s = if hi {
            mid.add(&half, prec)
        } else {
            mid.sub(&half, prec)
        };
        let at = |k: usize| self.base[k].add(&self.dir[k].mul(&s, prec), prec);
        Some([at(0), at(1), at(2)])
    }
}

/// The **radial side** of a cylinder's lateral surface a point lies on — negative
/// inside, zero on the surface, positive outside. Exact and **total**:
/// `sign(|w|²|m|² − (w·m)² − r²|m|²)` with `w = p − origin` — the same constant term the meet
/// quadratic carries, scaled by the positive `|m|²` so no normalization is needed.
/// Preconditions `dir ≠ 0`, `r2 > 0` as in [`plane_plane_cylinder`] (the radius arrives squared).
///
/// This is the "axis distance² vs r²" question the cylinder population gate and the circle
/// containment tests ask; the axial (z-range) half of point-vs-cylinder-solid is
/// [`plane_side`]-against-the-caps, deliberately separate.
///
/// **It cannot answer `None` on overflow.** The expression is one sign, and a sign has no width
/// — only a road to it can. Denominators are cleared once and the arithmetic runs in
/// [`Num::Whole`], so a caller's decline means the geometry (a point on
/// the surface), never the arithmetic. The scales are **carried, not dropped**: the `r²|m|²` term
/// makes the expression inhomogeneous in `w`, so `w`'s denominator `Dw` and the squared radius'
/// `S` ride in — `sign(S(|W|²|M|² − (W·M)²) − R|M|²Dw²)` for `r² = R/S`, with `Dm²` cancelling as
/// a positive factor.
#[doc(hidden)]
pub fn cylinder_radial_side<N: Num>(
    p: &V3<N>,
    origin: &V3<N>,
    dir: &V3<N>,
    r2: &N::Square,
) -> Orient {
    debug_assert!(!is_zero3(dir), "cylinder axis must be nonzero");
    debug_assert!(
        N::square_orient(r2) == Orient::Positive,
        "cylinder squared radius must be positive"
    );
    // `sign(dist² − r²)`: `sign(num·S − R·den)` for `r² = R/S`.
    let (num, den) = radial_dist2_int(p, origin, dir);
    let (rn, rd) = N::square_lift(r2);
    (num * rd - rn * den).orient()
}

/// **Does a segment come within `r` of a cylinder's axis?** (`r2 = r²`) — exact, and total at any
/// width.
///
/// The segment must lie in a plane **perpendicular to the axis**, which is what makes this a
/// three-sign question instead of a general line–line distance: `dist(q, axis)² = |q−o|² −
/// ((q−o)·m)²/(m·m)`, and along such a segment the second term is **constant** (its difference is
/// `d·m = 0`). So the minimum of `dist²` sits where `|q−o|²` is smallest — at `s* = −(w₀·d)/(d·d)`
/// clamped to `[0,1]` — and the two clamped ends are the endpoints, which
/// [`cylinder_radial_side`] already answers.
///
/// **No circle centre is formed.** Asking the axis directly avoids computing `o + t·m` for the
/// plane's own axis parameter, which is a multiplication that can overflow — a width ceiling
/// inside a question about *shape*. The caller passes the axis it already has.
///
/// **Preconditions** (both `debug_assert`ed): `p0 ≠ p1`, and `(p1−p0)·m = 0`. A zero-length
/// segment makes the comparison `0 vs 0` and would answer "meets", which is a degeneracy, not a
/// verdict; a segment that is not perpendicular to the axis breaks the constant-term argument
/// this rests on.
#[doc(hidden)]
pub fn segment_meets_cylinder<N: Num>(
    p0: &V3<N>,
    p1: &V3<N>,
    origin: &V3<N>,
    dir: &V3<N>,
    r2: &N::Square,
) -> bool {
    debug_assert!(
        p0.iter().zip(p1).any(|(x, y)| !x.same(y)),
        "a zero-length segment has no distance to give"
    );
    // Either endpoint already inside (or on) the cylinder settles it — and that is exactly the
    // question `cylinder_radial_side` answers, so it is asked rather than re-derived.
    for p in [p0, p1] {
        if cylinder_radial_side(p, origin, dir, r2) != Orient::Positive {
            return true;
        }
    }
    // Otherwise the segment meets the cylinder only if its **interior** dips inside: the foot of
    // the perpendicular must lie between the ends, and the distance there must not exceed `r`.
    // One common denominator `dd` for all three points, so the differences below are exact.
    let ([a, b, oi], dd) = lift_points([p0, p1, origin]);
    let less =
        |x: &[W<N>; 3], y: &[W<N>; 3]| -> [W<N>; 3] { core::array::from_fn(|i| &x[i] - &y[i]) };
    let (w0, w1, dv) = (less(&a, &oi), less(&b, &oi), less(&b, &a));
    // `s* ∈ [0,1]` ⟺ `w₀·d ≤ 0 ≤ w₁·d` (because `w₁ = w₀ + d`).
    let (m, _dm) = N::lift(dir);
    // The perpendicularity contract, checked on the **lifted numbers**. Spelling it in `Rat`
    // needs a subtraction that can overflow, and the obvious `unwrap_or(0)` there makes the
    // assertion pass *vacuously* on exactly the inputs it exists to catch — a check that measures
    // nothing is worse than none.
    debug_assert!(
        whole_dot(&dv, &m).is_nought(),
        "the segment must lie in a plane perpendicular to the axis"
    );
    let (w0d, w1d) = (whole_dot(&w0, &dv), whole_dot(&w1, &dv));
    if w0d.orient() == Orient::Positive || w1d.orient() == Orient::Negative {
        return false; // the nearest point of the segment is an end, and both are outside
    }
    let (rn, rd) = N::square_lift(r2);
    let (ww, dvdv, mm) = (whole_dot(&w0, &w0), whole_dot(&dv, &dv), whole_dot(&m, &m));
    let w0m = whole_dot(&w0, &m);
    // `dist²_min ≤ r²` with `r² = rn/rd`, multiplied through by `dd²·(d·d)·(m·m)·rd > 0`:
    //   rd·[ |w₀|²(d·d)(m·m) − (w₀·d)²(m·m) − (w₀·m)²(d·d) ]  ≤  rn·dd²·(d·d)(m·m)
    let lhs = &rd * (&ww * &dvdv * &mm - &w0d * &w0d * &mm - &w0m * &w0m * &dvdv);
    let rhs = &rn * (&dd * &dd) * &dvdv * &mm;
    lhs.order(&rhs).is_le()
}

/// Three points over one positive denominator.
fn lift_points<N: Num>(p: [&V3<N>; 3]) -> ([[W<N>; 3]; 3], W<N>) {
    let all: [N; 9] = core::array::from_fn(|i| p[i / 3][i % 3].clone());
    let (w, d) = N::lift(&all);
    let [a, b, c, e, f, g, h, i, j] = w;
    ([[a, b, c], [e, f, g], [h, i, j]], d)
}

/// **`dist(p, axis)²` as an exact fraction `(num, den)`**, `den > 0`:
/// `|w|²|m|² − (w·m)²` over `|m|²·Dw²`, with `w = p − origin` lifted over one common denominator so
/// the subtraction is exact without a `Rat` step that could overflow. Every radial question below
/// compares this against a squared radius, or against a sum of the roots of two.
fn radial_dist2_int<N: Num>(p: &V3<N>, origin: &V3<N>, dir: &V3<N>) -> (W<N>, W<N>) {
    let (w, dw) = offset(p, origin);
    let (m, _dm) = N::lift(dir);
    let (ww, mm, wm) = (whole_dot(&w, &w), whole_dot(&m, &m), whole_dot(&w, &m));
    (&ww * &mm - &wm * &wm, &mm * (&dw * &dw))
}

/// `p − o` over one positive denominator — formed there, so there is no subtraction that could
/// overflow.
fn offset<N: Num>(p: &V3<N>, o: &V3<N>) -> ([W<N>; 3], W<N>) {
    let ((p, dp), (o, d_o)) = (N::lift(p), N::lift(o));
    (
        core::array::from_fn(|i| &p[i] * &d_o - &o[i] * &dp),
        dp * d_o,
    )
}

/// **Is `p` on the line through `origin` along `dir`?** — `(p − origin) × dir = 0`, exact and total,
/// the difference never formed in `Rat`.
pub(crate) fn on_axis<N: Num>(p: &V3<N>, origin: &V3<N>, dir: &V3<N>) -> bool {
    let ((w, _), (m, _)) = (offset(p, origin), N::lift(dir));
    whole_cross(&w, &m).iter().all(W::is_nought)
}

/// **Three radicands on one scale**: `dist² = num/den` and the two squared radii `a`, `b`,
/// each multiplied by `L² = (den·Ad·Bd)²` so that `√x·L = √(x·L²)` — the step that lets
/// [`sqrt_root_sum`] compare `√dist²` with `√a ± √b` without a radical ever being formed.
fn root_scale<N: Num>(num: &W<N>, den: &W<N>, a: &N::Square, b: &N::Square) -> (W<N>, W<N>, W<N>) {
    let ((an, ad), (bn, bd)) = (N::square_lift(a), N::square_lift(b));
    (
        num * den * (&ad * &ad) * (&bd * &bd),
        &an * &ad * (den * den) * (&bd * &bd),
        &bn * &bd * (den * den) * (&ad * &ad),
    )
}

/// `sign(√dist² − (√a + √b))` — the axis distance against a **radius sum** whose two radii are
/// stated as squares: `Positive` clear of the sum, `Zero` at it, `Negative` inside it —
/// [`sqrt_root_sum`]'s answer.
fn root_sum_side<N: Num>(num: &W<N>, den: &W<N>, a: &N::Square, b: &N::Square) -> Orient {
    let (x, aa, bb) = root_scale(num, den, a, b);
    sqrt_root_sum(&x, &aa, &bb)
}

/// **Whether two cylinders stand clear of each other** — [`Orient::Positive`] when their
/// lateral surfaces cannot meet, `Zero` at tangency, `Negative` when they overlap. Exact,
/// total, and **asks nothing of the caller**: any pair of axes, however oriented.
///
/// One proposition, two arithmetics, because the distance between two lines is written
/// differently depending on whether they are parallel:
///
/// * **parallel** — the distance from `b`'s origin to `a`'s axis, the quantity
///   [`cylinder_radial_side`] already evaluates, against the **radius sum**.
/// * **otherwise** — the common perpendicular: `d = |W·C| / (Dw·|C|)` with `W = o_b − o_a` and
///   `C = m_a × m_b`, so `d² = (W·C)² / (Dw²·(C·C))`. Crossing axes (`W·C = 0`) fall out as
///   distance zero, which is a refusal, as it should be.
///
/// The direction vectors' own denominators **cancel** in that ratio, and so does their
/// magnitude — no normalization, and the numerators alone carry the answer (the same reason
/// [`radial_dist2_int`] drops `_dm`).
///
/// **The radii arrive as squares, so `r_a + r_b` is `√a + √b` and is never formed.** Both
/// branches compare the distance with that sum through [`sqrt_root_sum`] — one subtraction and
/// one squaring in [`Num::Whole`] — which is also what keeps an `i128` ceiling out of a question that
/// has no width.
///
/// Why this is one function rather than a parallel-only one plus a precondition: a caller that has
/// to establish "these are parallel" would answer the *other* case by refusing it, turning a limit
/// of the arithmetic into a limit of the kernel — a drill crossing a bore at a safe distance would
/// be declined as "touching".
///
/// This is a statement about two **infinite surfaces**, and a sufficient condition only: the
/// gate asks it first, and a pair it cannot clear is then asked about its faces — each lateral
/// face's reach against the other's, along each axis and along this same common perpendicular, or
/// one face lying inside the other cylinder (`nacre-ops`, `planes::pieces_clear`). Two studs
/// crossing through a cube clear along an axis while their axes meet at a point.
///
/// **The face test's third direction is this branch with extents.** Give it a whole circle and
/// no span and `planes::separated` along `C` reduces to `|W·C| > (r_a + r_b)|C|`, which is the
/// line below; a face that reaches less than its circle — a fillet's quarter — then clears where
/// the surface cannot. Same question, one rung down, and `nacre-ops` freezes the agreement.
#[doc(hidden)]
pub fn cylinders_clear<N: Num>(
    o_a: &V3<N>,
    m_a: &V3<N>,
    r2_a: &N::Square,
    o_b: &V3<N>,
    m_b: &V3<N>,
    r2_b: &N::Square,
) -> Orient {
    debug_assert!(
        !is_zero3(m_a) && !is_zero3(m_b),
        "cylinder axis must be nonzero"
    );
    debug_assert!(
        [r2_a, r2_b].map(N::square_orient) == [Orient::Positive; 2],
        "cylinder squared radii must be positive"
    );
    if parallel(m_a, m_b) {
        let (num, den) = radial_dist2_int(o_b, o_a, m_a);
        return root_sum_side(&num, &den, r2_a, r2_b);
    }
    skew_axes_clear((o_a, m_a, r2_a), (o_b, m_b, r2_b))
}

/// **Is one of two parallel cylinders strictly inside the other?** — the sign of the axis distance
/// against the radius **difference** `|r_a − r_b|`: `Negative` when one infinite surface lies
/// strictly inside the other (a pin in a bore, a smaller pin on a boss), so the two never meet;
/// `Zero` is an internal tangency (they touch along one line); `Positive` is neither, and says
/// nothing on its own. The second sufficient clearance for a parallel pair beside
/// [`cylinders_clear`]'s `dist > r_a + r_b`; the caller establishes parallelism. With the radii
/// stated as squares, `|√a − √b|` is `√big − √small`, so `dist < |r_a − r_b|` reads
/// `√big > √dist² + √small` — [`sqrt_root_sum`] again, the other way round, the difference never
/// formed.
#[doc(hidden)]
pub fn cylinders_nested<N: Num>(
    o_a: &V3<N>,
    m_a: &V3<N>,
    r2_a: &N::Square,
    o_b: &V3<N>,
    r2_b: &N::Square,
) -> Orient {
    debug_assert!(!is_zero3(m_a), "cylinder axis must be nonzero");
    debug_assert!(
        [r2_a, r2_b].map(N::square_orient) == [Orient::Positive; 2],
        "cylinder squared radii must be positive"
    );
    let (num, den) = radial_dist2_int(o_b, o_a, m_a);
    let ((an, ad), (bn, bd)) = (N::square_lift(r2_a), N::square_lift(r2_b));
    let (big, small) = if (an * bd).order(&(bn * ad)).is_ge() {
        (r2_a, r2_b)
    } else {
        (r2_b, r2_a)
    };
    let (x, bb, ss) = root_scale(&num, &den, big, small);
    -sqrt_root_sum(&bb, &x, &ss)
}

/// [`cylinders_clear`]'s non-parallel branch: the common-perpendicular distance against the
/// radius sum, the radii as squares.
fn skew_axes_clear<N: Num>(
    (o_a, m_a, r2_a): (&V3<N>, &V3<N>, &N::Square),
    (o_b, m_b, r2_b): (&V3<N>, &V3<N>, &N::Square),
) -> Orient {
    let (w, dw) = offset(o_b, o_a);
    // `C = m_a × m_b`, numerators only — the two denominators cancel in `|W·C| / |C|`.
    let c = whole_cross(&N::lift(m_a).0, &N::lift(m_b).0);
    let (wc, cc) = (whole_dot(&w, &c), whole_dot(&c, &c));
    // `d² = (W·C)² / (Dw²·|C|²)`, against `√a + √b`.
    root_sum_side(&(&wc * &wc), &(&dw * &dw * &cc), r2_a, r2_b)
}

/// The side of `plane` a line-point lies on — `n·p + d = (n·base + d) + s·(n·dir)`, then the sign
/// tower. Exact and **total**.
///
/// **The arithmetic runs in [`Num::Whole`], and that is the point.** In checked `Rat` the value would
/// answer `None` on overflow, putting a width limit inside a *shape* question — the thing this
/// crate exists to keep out. Its consumers are the arrangement's containment tests, where a decline
/// is not a smaller answer but a refused solid.
///
/// Denominators are cleared as positive factors, so only the numerator's sign survives:
/// `sign(P + Q·√c)` with `P`, `Q` fractions becomes `sign1_int` on
/// `(P.num·Q.den·c.den, Q.num·P.den, c.num·c.den)` — the same `√(p/q) = √(pq)/q` fold
/// [`integerize`] uses.
#[doc(hidden)]
pub fn plane_side<N: Num>(plane: &[N; 4], line: &MeetLine<N>, s: &QuadVal<N>) -> Orient {
    plane_side_big(&core::array::from_fn(|k| plane[k].ratio()), line, s)
}

/// A number as `(numerator, denominator)`, the denominator positive — [`Num::ratio`] gives it so,
/// and every step of [`plane_side_big`] preserves it.
type Over<N> = (W<N>, W<N>);

/// [`plane_side`] for a plane whose coefficients are already wide — the same tower, so a plane
/// built from other planes' products answers without first fitting `Rat`.
fn plane_side_big<N: Num>(plane: &[Over<N>; 4], line: &MeetLine<N>, s: &QuadVal<N>) -> Orient {
    let mul = |a: &Over<N>, b: &Over<N>| -> Over<N> { (&a.0 * &b.0, &a.1 * &b.1) };
    let add = |a: &Over<N>, b: &Over<N>| -> Over<N> { (&a.0 * &b.1 + &b.0 * &a.1, &a.1 * &b.1) };
    let dot = |v: &V3<N>| -> Over<N> {
        let [x, y, z] = [0, 1, 2].map(|i| mul(&plane[i], &v[i].ratio()));
        add(&add(&x, &y), &z)
    };
    // P = (n·base + d) + s.a·(n·dir),  Q = s.b·(n·dir),  radicand s.c
    let dir_term = dot(&line.dir);
    let p = add(
        &add(&dot(&line.base), &plane[3]),
        &mul(&s.a.ratio(), &dir_term),
    );
    let r = mul(&s.b.ratio(), &dir_term);
    let (cn, cd) = s.c.ratio();
    sign1_int(&(&p.0 * &r.1 * &cd), &(&r.0 * &p.1), &(&cn * &cd))
}

/// Where a point sits on the seam-cut circle `(0, 2π)` — the four classes the circular order
/// speaks in, declared in that order. `θ` is measured right-handed about the axis from the seam
/// (`+e₁`, the axis-perpendicular part of `ref_dir`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum SeamClass {
    /// On the seam generator itself (θ = 0): the chart's cut, and the first place of the order.
    /// [`circular_order_about_seam`] orders the open chart and answers this class by name.
    Seam,
    /// θ ∈ (0, π): the `w·e₂ > 0` half.
    Upper,
    /// θ = π exactly.
    Pi,
    /// θ ∈ (π, 2π).
    Lower,
}

/// **The class of a point off the axis**, from the signs of its components along `e₂` and along
/// `e₁` — `None` where both are zero, which is the axis and no point of the surface.
pub(crate) fn seam_class(along_e2: Orient, along_e1: Orient) -> Option<SeamClass> {
    Some(match (along_e2, along_e1) {
        (Orient::Positive, _) => SeamClass::Upper,
        (Orient::Negative, _) => SeamClass::Lower,
        (Orient::Zero, Orient::Positive) => SeamClass::Seam,
        (Orient::Zero, Orient::Negative) => SeamClass::Pi,
        (Orient::Zero, Orient::Zero) => return None,
    })
}

/// The circular order of two cylinder-surface points about the seam — the comparator a
/// sweep about the seam sorts with.
///
/// **The API shape is a candidate** (the math is not): the return type and calling
/// convention are the sweep's to finalize; what is fixed here is the class ladder and the
/// sign conventions, property-locked below.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[doc(hidden)]
pub enum SeamOrder {
    /// At least one point lies on the seam generator (θ = 0) — outside the chart's total
    /// order, answered by name; the rank a cyclic order gives it is [`SeamOrder::seam_first`]'s.
    SeamIncident { first: bool, second: bool },
    /// Both points are chart-interior; their order along θ ∈ (0, 2π).
    Ordered(core::cmp::Ordering),
}

impl SeamOrder {
    /// **The cyclic order, read with the seam point first** — the one rule every consumer that
    /// orders points around a circle reads.
    ///
    /// θ ∈ (0, 2π) leaves the seam point out because it is the chart's cut, which is a fact about
    /// the chart, not about the circle: a cyclic order tolerates one cut anywhere, so the point
    /// at θ = 0 simply comes first, and two seam points are one place. A span that runs across
    /// the seam (its `lo` after its `hi`) then holds the seam point, and one that does not
    /// leaves it out — the same comparisons as any other point.
    pub fn seam_first(self) -> core::cmp::Ordering {
        use core::cmp::Ordering;
        match self {
            Self::Ordered(o) => o,
            Self::SeamIncident {
                first: true,
                second: true,
            } => Ordering::Equal,
            Self::SeamIncident { first: true, .. } => Ordering::Less,
            Self::SeamIncident { .. } => Ordering::Greater,
        }
    }
}

/// Compare two points of the cylinder's surface by their angle θ ∈ (0, 2π) about the seam.
///
/// Each point is a line-parameter pair from [`plane_plane_cylinder`] against the **same**
/// cylinder (`origin`/`dir`/`ref_dir` raw — the caller's [`crate::Cylinder`] fields;
/// points on the surface are a precondition, debug-asserted).
///
/// The two predicates (no chart-`t` arithmetic — its value drags norm radicals in):
/// - class: `sign(w·e₂)` splits upper/lower; on the boundary, `sign(w·e₁)` splits seam / π,
///   where `e₁ = (m·m)·ref − (ref·m)·m` (the axis-perpendicular part of `ref_dir`, scaled
///   positive-rationally) and `e₂ = m × e₁`;
/// - within one open half: `sign((w₁×w₂)·m)` — positive ⇔ θ₁ < θ₂ (right-handed, |Δθ| < π).
///
/// `None` on checked-`Rat` overflow (honest decline).
#[doc(hidden)]
pub fn circular_order_about_seam<N: Num>(
    origin: &V3<N>,
    dir: &V3<N>,
    ref_dir: &V3<N>,
    first: (&MeetLine<N>, &QuadVal<N>),
    second: (&MeetLine<N>, &QuadVal<N>),
) -> Option<SeamOrder> {
    let m = dir;
    // e₁ = (m·m)·ref − (ref·m)·m: no root in it, ⊥ m, positively proportional to the unit e₁.
    let e1 = off_axis_scaled(ref_dir, m)?;
    // `ref_dir ∥ axis` pins no seam — the constructor forbids it, but this pure-numeric
    // door sits outside that guard, and without the check it would fall through to the
    // off-surface assert with the wrong diagnosis.
    if is_zero3(&e1) {
        debug_assert!(false, "ref_dir parallel to the axis pins no seam");
        return None;
    }
    let e2 = cross3(m, &e1)?;

    // w(s)·e as a QuadVal: (u·e) + s·(ℓ·e), u = base − origin.
    let dot_w = |(line, s): (&MeetLine<N>, &QuadVal<N>), e: &V3<N>| -> Option<QuadVal<N>> {
        let u = vec_sub(&line.base, origin)?;
        QuadVal::plain(dot(&u, e)?).checked_add(&s.scaled(&dot(&line.dir, e)?)?)
    };
    let class = |p: (&MeetLine<N>, &QuadVal<N>)| -> Option<SeamClass> {
        let class = seam_class(dot_w(p, &e2)?.sign(), dot_w(p, &e1)?.sign());
        // No class: w's ⊥-part vanishes, so the point is on the axis, not the surface.
        debug_assert!(
            class.is_some(),
            "circular order asked about a point off the surface"
        );
        class
    };
    let (c1, c2) = (class(first)?, class(second)?);
    if c1 == SeamClass::Seam || c2 == SeamClass::Seam {
        return Some(SeamOrder::SeamIncident {
            first: c1 == SeamClass::Seam,
            second: c2 == SeamClass::Seam,
        });
    }
    use core::cmp::Ordering;
    if c1 != c2 {
        return Some(SeamOrder::Ordered(c1.cmp(&c2)));
    }
    if c1 == SeamClass::Pi {
        return Some(SeamOrder::Ordered(Ordering::Equal));
    }
    // Same open half: sign((w₁×w₂)·m) — the axial parts cancel algebraically, and within one
    // half |Δθ| < π, so this sign is the angle order. With wᵢ = uᵢ + sᵢℓᵢ the triple product
    // expands to k₀ + k₁s₁ + k₂s₂ + k₃s₁s₂ (kⱼ without a radical), and s₁s₂ opens into the 4-term
    // ℚ(√c₁,√c₂) element the biquadratic sign closes.
    let (l1, s1) = first;
    let (l2, s2) = second;
    let u1 = vec_sub(&l1.base, origin)?;
    let u2 = vec_sub(&l2.base, origin)?;
    let trip = |x: &V3<N>, y: &V3<N>| -> Option<N> { dot(&cross3(x, y)?, m) };
    let k0 = trip(&u1, &u2)?;
    let k1 = trip(&l1.dir, &u2)?;
    let k2 = trip(&u1, &l2.dir)?;
    let k3 = trip(&l1.dir, &l2.dir)?;
    let (a1, b1) = (&s1.a, &s1.b);
    let (a2, b2) = (&s2.a, &s2.b);
    let big_a = k0
        .checked_add(&k1.checked_mul(a1)?)?
        .checked_add(&k2.checked_mul(a2)?)?
        .checked_add(&k3.checked_mul(a1)?.checked_mul(a2)?)?;
    let big_b = b1.checked_mul(&k1.checked_add(&k3.checked_mul(a2)?)?)?;
    let big_c = b2.checked_mul(&k2.checked_add(&k3.checked_mul(a1)?)?)?;
    let big_d = k3.checked_mul(b1)?.checked_mul(b2)?;
    let cross_sign = biquad_sign(big_a, big_b, big_c, big_d, s1.c.clone(), s2.c.clone())?;
    Some(SeamOrder::Ordered(Ordering::from(cross_sign).reverse()))
}

/// **The points `meet` puts on the cylinder, in seam-first order about it** — the order
/// [`circular_order_about_seam`] reads, the seam point first ([`SeamOrder::seam_first`]).
///
/// `origin`/`dir`/`ref_dir` are the cylinder `meet` was solved against, raw. A `Pair`
/// gives its two points ranked, a `Tangent` its one point, and every other meet none. `None` on
/// checked-`Rat` overflow.
#[doc(hidden)]
pub fn seam_ranked<N: Num>(
    meet: CylinderMeet<N>,
    origin: &V3<N>,
    dir: &V3<N>,
    ref_dir: &V3<N>,
) -> Option<Vec<(MeetLine<N>, QuadVal<N>)>> {
    Some(match meet {
        CylinderMeet::Tangent { line, s } => vec![(line, QuadVal::plain(s))],
        CylinderMeet::Pair { line, s } => {
            let order =
                circular_order_about_seam(origin, dir, ref_dir, (&line, &s[0]), (&line, &s[1]))?;
            // Two crossings at one angle would share a ruling, and a line holding two points of
            // one ruling is that ruling — `OnRuling`, not a `Pair`.
            debug_assert_ne!(
                order.seam_first(),
                core::cmp::Ordering::Equal,
                "two crossings of one line share an angle about the axis"
            );
            let [lo, hi] = s;
            match order.seam_first() {
                core::cmp::Ordering::Greater => vec![(line.clone(), hi), (line, lo)],
                _ => vec![(line.clone(), lo), (line, hi)],
            }
        }
        _ => Vec::new(),
    })
}

#[cfg(test)]
#[path = "tests/quad.rs"]
mod tests;
