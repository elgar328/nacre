//! Plumbing between the kernel's layers: everything here is `#[doc(hidden)]`.
//!
//! [`QuadVal`] — a quadratic algebraic scalar `a + b·√c` (a, b, c rational, c ≥ 0), and the
//! exact sign tower over it.
//!
//! **Why this type exists.** The intersection line of two rational planes meets a rational
//! cylinder where a rational quadratic `As² + Bs + C = 0` vanishes, so every coordinate of a
//! plane·plane·cylinder vertex is `a + b√c` with one shared radical. Point-versus-plane signs
//! close over [`QuadVal::sign`] (one radical); the circular order of events on a cylinder face
//! compares points born of *different* cutting planes — different discriminants — and closes
//! over [`biquad_sign`] (the 4-term element of ℚ(√u,√v)). Both reduce to rational sign
//! questions by the classic recursion; no general algebraic-number machinery is needed.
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

use crate::{BigRat, HpBounded, MeetPoint, Orient, Rat, cross3_rat, dot3_rat};
use num_bigint::BigInt;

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
/// `√(k²c)` mix too. A rational (`c == 0`) is compatible with every radical. Two values that may
/// spell different radicals are compared by [`QuadVal::cmp_value`], or by [`biquad_sign`] on the
/// caller's own bilinear form.
#[derive(Clone, Copy, Debug)]
#[doc(hidden)]
pub struct QuadVal {
    a: Rat,
    b: Rat,
    c: Rat,
}

impl QuadVal {
    /// The checked constructor — `None` for `c < 0` (the value would not be real).
    pub fn new(a: Rat, b: Rat, c: Rat) -> Option<Self> {
        let zero = Rat::from_int(0);
        if c < zero {
            return None;
        }
        if b == zero || c == zero {
            return Some(QuadVal {
                a,
                b: zero,
                c: zero,
            });
        }
        Some(QuadVal { a, b, c })
    }

    /// A rational, embedded (`a + 0·√0`).
    pub fn from_rat(a: Rat) -> Self {
        let zero = Rat::from_int(0);
        QuadVal {
            a,
            b: zero,
            c: zero,
        }
    }

    /// The rational part `a`.
    pub fn a(&self) -> Rat {
        self.a
    }

    /// The radical coefficient `b` (zero iff the value is rational).
    pub fn b(&self) -> Rat {
        self.b
    }

    /// The radicand `c` (non-negative; zero iff the value is rational).
    pub fn c(&self) -> Rat {
        self.c
    }

    /// The shared radical two operands agree on — `None` when they genuinely differ (a caller
    /// bug: same-radical arithmetic is this type's contract). A rational operand (c = 0) is
    /// compatible with anything.
    fn common_radical(&self, rhs: &QuadVal) -> Option<Rat> {
        let zero = Rat::from_int(0);
        if self.c == zero {
            Some(rhs.c)
        } else if rhs.c == zero || self.c == rhs.c {
            Some(self.c)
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
    pub fn checked_add(&self, rhs: &QuadVal) -> Option<QuadVal> {
        let c = self.common_radical(rhs)?;
        QuadVal::new(self.a.checked_add(rhs.a)?, self.b.checked_add(rhs.b)?, c)
    }

    /// Exact subtraction; `None` on `Rat` overflow or a radical mismatch.
    pub fn checked_sub(&self, rhs: &QuadVal) -> Option<QuadVal> {
        let c = self.common_radical(rhs)?;
        QuadVal::new(self.a.checked_sub(rhs.a)?, self.b.checked_sub(rhs.b)?, c)
    }

    /// Exact negation; `None` on overflow. Checked, not infallible: a reduced `Ratio` can hold
    /// `i128::MIN` (measured: `Rat::from_int(i128::MIN)` is a legal reduced value whose negation
    /// overflows), so claiming otherwise would be a panic path dressed as a proof.
    pub fn checked_neg(&self) -> Option<QuadVal> {
        let zero = Rat::from_int(0);
        QuadVal::new(zero.checked_sub(self.a)?, zero.checked_sub(self.b)?, self.c)
    }

    /// Exact multiplication within one radical:
    /// `(a₁+b₁√c)(a₂+b₂√c) = (a₁a₂ + b₁b₂c) + (a₁b₂ + a₂b₁)√c`.
    /// `None` on `Rat` overflow or a radical mismatch.
    pub fn checked_mul(&self, rhs: &QuadVal) -> Option<QuadVal> {
        let c = self.common_radical(rhs)?;
        let a = self
            .a
            .checked_mul(rhs.a)?
            .checked_add(self.b.checked_mul(rhs.b)?.checked_mul(c)?)?;
        let b = self
            .a
            .checked_mul(rhs.b)?
            .checked_add(rhs.a.checked_mul(self.b)?)?;
        QuadVal::new(a, b, c)
    }

    /// Exact scaling by a rational; `None` on overflow.
    pub fn checked_mul_rat(&self, k: Rat) -> Option<QuadVal> {
        QuadVal::new(self.a.checked_mul(k)?, self.b.checked_mul(k)?, self.c)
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
        self.a.checked_add(self.b.checked_mul(k)?)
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

    /// The exact sign — total (the BigInt core cannot overflow and `c ≥ 0` by invariant).
    pub fn sign(&self) -> Orient {
        // A rational value's sign is `a`'s — no radical, no BigInt. This is the common case
        // (every plane-named corner the mixed-ring parity evaluates), and `integerize` would
        // otherwise build four BigInts to learn that `b·√c` is zero.
        if self.b == Rat::from_int(0) {
            return match self.a.cmp(&Rat::from_int(0)) {
                core::cmp::Ordering::Greater => Orient::Positive,
                core::cmp::Ordering::Less => Orient::Negative,
                core::cmp::Ordering::Equal => Orient::Zero,
            };
        }
        // Integerize the radical first: √(p/q) = √(p·q)/q, folding 1/q into b.
        let (big_a, big_b, big_c) = integerize(self.a, self.b, self.c);
        sign1_int(&big_a, &big_b, &big_c)
    }

    /// **The order of two values, whatever radicals they spell** — `sign(self − other)`.
    ///
    /// One radical (the same `c`, or either value rational) is a subtraction and [`QuadVal::sign`].
    /// Two spellings — of one radical (`√c` and `√(k²c)`, the same number) or of two — are
    /// `(a₁ − a₂) + b₁√c₁ − b₂√c₂`, the element [`biquad_sign`] closes, so the answer never
    /// depends on how the radicals were written. `None` is checked-`Rat` overflow only.
    ///
    /// A named method, not `Ord`: the order can fail, and a comparison a sort rides into must not.
    pub fn cmp_value(&self, other: &QuadVal) -> Option<core::cmp::Ordering> {
        let zero = Rat::from_int(0);
        let sign = if self.b == zero || other.b == zero || self.c == other.c {
            self.checked_sub(other)?.sign()
        } else {
            biquad_sign(
                self.a.checked_sub(other.a)?,
                self.b,
                zero.checked_sub(other.b)?,
                zero,
                self.c,
                other.c,
            )?
        };
        Some(match sign {
            Orient::Negative => core::cmp::Ordering::Less,
            Orient::Zero => core::cmp::Ordering::Equal,
            Orient::Positive => core::cmp::Ordering::Greater,
        })
    }
}

/// `a + b·√c` with the radicand made an integer and all denominators cleared — the exact
/// integer triple whose sign equals the value's. Scaling by a positive rational preserves
/// sign, so: fold `1/q` (from `√(p/q) = √(pq)/q`) into `b`, then multiply through by the
/// (positive) product of the remaining denominators.
fn integerize(a: Rat, b: Rat, c: Rat) -> (BigInt, BigInt, BigInt) {
    debug_assert!(c >= Rat::from_int(0), "QuadVal invariant: c ≥ 0");
    // √(p/q) = √(p·q) / q  (q > 0 — `Ratio` keeps denominators positive).
    let (cp, cq) = (BigInt::from(c.numer()), BigInt::from(c.denom()));
    let big_c = &cp * &cq;
    // b/q √(pq): the radical's denominator joins b's.
    let (an, ad) = (BigInt::from(a.numer()), BigInt::from(a.denom()));
    let (bn, bd_raw) = (BigInt::from(b.numer()), BigInt::from(b.denom()));
    let bd = bd_raw * cq;
    // Multiply through by ad·bd (> 0): A = an·bd, B = bn·ad.
    (an * &bd, bn * ad, big_c)
}

/// One coordinate of a plane·plane·cylinder point, **exactly**: `(a + b·√c) / d` with `d > 0`.
///
/// **Integers, not `Rat` — and that is the whole design.** The point is
/// `line.base() + s·line.dir()`, and building that in `QuadVal` (which is `Rat`-backed) can
/// overflow `i128` on the way in. Every comparison below would then decline for a reason that has
/// nothing to do with the geometry, which is the one thing this file exists to prevent. So the
/// coordinate is carried to `BigInt` before anything is multiplied.
///
/// **Not [`integerize`].** That one scales by a *positive* factor to make the radicand integral,
/// which preserves the **sign** and not the value — fine inside one sign question, useless for
/// comparing two numbers built independently. This keeps `d` so the value survives.
struct AxisCoord {
    a: BigInt,
    b: BigInt,
    c: BigInt,
    d: BigInt,
}

/// The coordinate of `line.base() + s·line.dir()` on `axis`, exact.
///
/// `√(cn/cd) = √(cn·cd)/cd` folds the radicand's denominator into `b`, so the radicand comes out
/// integral (`c`) and everything else rides one positive denominator.
fn axis_coord(line: &MeetLine, s: &QuadVal, axis: usize) -> AxisCoord {
    // Every consumer below divides by `d` or clears it as a positive factor, so its sign is
    // load-bearing. It holds because `Ratio` keeps denominators positive — said here because this
    // is where it is relied on.
    let big = |r: Rat| (BigInt::from(r.numer()), BigInt::from(r.denom()));
    let (base_n, base_d) = big(line.base()[axis]);
    let (dir_n, dir_d) = big(line.dir()[axis]);
    let (a_n, a_d) = big(s.a());
    let (b_n, b_d) = big(s.b());
    let (c_n, c_d) = big(s.c());
    // base/base_d + (a_n/a_d)·(dir_n/dir_d)  +  (b_n/b_d)·(dir_n/dir_d)/c_d · √(c_n·c_d)
    let d = &base_d * &a_d * &dir_d * &b_d * &c_d;
    let a = &base_n * (&a_d * &dir_d * &b_d * &c_d) + &a_n * &dir_n * (&base_d * &b_d * &c_d);
    let b = &b_n * &dir_n * (&base_d * &a_d);
    debug_assert!(
        d.sign() == num_bigint::Sign::Plus,
        "a denominator is positive"
    );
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
        (f(&k.a) + f(&k.b) * f(&k.c).sqrt()) / f(&k.d)
    })
}

/// **Which side of a plane·plane·cylinder point a three-plane point lies on, along one axis** —
/// `Positive` when the three-plane point's coordinate is the larger. Exact and **total**.
///
/// The two vertices an arrangement holds are named in different worlds: a
/// three-plane node is a rational point ([`MeetPoint`], `Narrow` or `Wide`), a branch node is
/// `a + b√c`. `loop_winding` needs the lexicographically least node of a ring, so it must compare
/// across them — and this is that comparison, reduced to one first-storey sign:
/// `sign((m/dm) − (a + b√c)/d) = sign((m·d − a·dm) + (−b·dm)√c)` since both denominators are
/// positive.
///
/// **The caller supplies the `MeetPoint`.** How it was solved is not this predicate's business —
/// in the population that reaches here, every plane class carries a canonical name (the cylinder
/// gate demands `base_rat`), so [`crate::three_planes_big`] answers; a caller without one would
/// need a door onto the integer core, and none is opened until such a caller exists.
///
/// **What this rests on: rational plane coefficients.** An arbitrarily rotated plane has
/// irrational coefficients and no rational name, and then there is nothing to lift. That case does
/// not arise here because the cylinder gate refuses it upstream (`wp.rotated`, and a class with no
/// `base_rat`), so this is the exact fast road **for the rational population** — not a universal
/// comparison. When rotation opens the answer is the toleranced ladder in `nacre-judge`,
/// which escalates precision and abstains *by name* rather than guessing, not this function
/// stretched to fit.
#[doc(hidden)]
pub fn cmp_coord_meet_branch(m: &MeetPoint, line: &MeetLine, s: &QuadVal, axis: usize) -> Orient {
    let (mm, dm) = m.lift();
    let k = axis_coord(line, s, axis);
    sign1_int(&(&mm[axis] * &k.d - &k.a * &dm), &(-(&k.b * &dm)), &k.c)
}

/// **The order of two plane·plane·cylinder points along one axis** — `Positive` when the first is
/// the larger. Exact and **total**.
///
/// **Same radical first, because it is cheaper — not because it is safer.** Two crossings of one
/// segment with one circle are the two roots of a single quadratic, so they share a radicand and
/// the difference stays on the first storey; that is also the pair an arc split meets most often.
/// Different radicands (two different segments cutting one circle, or two circles) land on the
/// second storey, and `biquad_sign_int` answers there without declining either — the `None` on its
/// public entry is a *domain* answer (a negative radicand), which a discriminant cannot be.
#[doc(hidden)]
pub fn cmp_coord_branch(
    first: (&MeetLine, &QuadVal),
    second: (&MeetLine, &QuadVal),
    axis: usize,
) -> Orient {
    let p = axis_coord(first.0, first.1, axis);
    let q = axis_coord(second.0, second.1, axis);
    let a = &p.a * &q.d - &q.a * &p.d;
    let (b, c) = (&p.b * &q.d, -(&q.b * &p.d));
    if p.c == q.c {
        return sign1_int(&a, &(b + c), &p.c);
    }
    biquad_sign_int(&a, &b, &c, &BigInt::from(0), &p.c, &q.c)
}

fn sign_big(x: &BigInt) -> Orient {
    match x.sign() {
        num_bigint::Sign::Plus => Orient::Positive,
        num_bigint::Sign::Minus => Orient::Negative,
        num_bigint::Sign::NoSign => Orient::Zero,
    }
}

fn orient_mul(x: Orient, y: Orient) -> Orient {
    match (x, y) {
        (Orient::Zero, _) | (_, Orient::Zero) => Orient::Zero,
        (Orient::Positive, Orient::Positive) | (Orient::Negative, Orient::Negative) => {
            Orient::Positive
        }
        _ => Orient::Negative,
    }
}

/// `sign(A + B·√C)` for integers, `C ≥ 0` — the base of the tower.
///
/// Case ladder (each case *first* — the order is load-bearing):
/// - `C = 0` → `sign(A)` (`B·√0 = 0` whatever `B` is — answering `sign(B)` here would be
///   wrong).
/// - `B = 0` → `sign(A)`; `A = 0` → `sign(B)` (√C > 0 here).
/// - same sign → that sign.
/// - opposite signs → `sign(A) · sign(A² − B²·C)`: the comparison alone does not carry the
///   answer's sign (A < 0, B > 0, A² < B²C is a *positive* value while A² − B²C is negative —
///   the product is what points the right way).
pub(crate) fn sign1_int(a: &BigInt, b: &BigInt, c: &BigInt) -> Orient {
    use num_bigint::Sign::NoSign;
    debug_assert!(c.sign() != num_bigint::Sign::Minus, "radicand must be ≥ 0");
    if c.sign() == NoSign || b.sign() == NoSign {
        return sign_big(a);
    }
    if a.sign() == NoSign {
        return sign_big(b);
    }
    let (sa, sb) = (sign_big(a), sign_big(b));
    if sa == sb {
        return sa;
    }
    orient_mul(sa, sign_big(&(a * a - b * b * c)))
}

/// `sign(A + B√u + C√v + D√(u·v))` for rationals with `u, v ≥ 0` — the second storey of the
/// tower, the sign a circular-order comparison on a cylinder face reduces to (two points born
/// of different cutting planes carry different discriminants).
///
/// `None` iff a radicand is negative (no such real value — the caller asked about a point
/// that does not exist). Otherwise total: the recursion runs in `BigInt`.
///
/// Recursion: write the element as `P + √v·Q` with `P = A + B√u`, `Q = C + D√u` — then
/// - `sign(Q) = 0` → `sign(P)`; `sign(P) = 0` → `sign(Q)` (√v > 0 when it matters);
/// - same sign → that sign;
/// - opposite → `sign(P) · sign(P² − v·Q²)`, where `P² − vQ² ∈ ℚ(√u)` exactly:
///   `(A²+B²u − v(C²+D²u)) + (2AB − 2vCD)·√u` — one more [`sign1_int`] call.
#[doc(hidden)]
pub fn biquad_sign(a: Rat, b: Rat, c: Rat, d: Rat, u: Rat, v: Rat) -> Option<Orient> {
    let zero = Rat::from_int(0);
    if u < zero || v < zero {
        // A domain answer, not a caller bug (the `QuadVal::new` contract): a negative
        // radicand means the value asked about does not exist.
        return None;
    }
    // Integerize both radicals: √(pu/qu) = √(pu·qu)/qu folds 1/qu into b and d; likewise v.
    // √(u·v) integerizes consistently: √(U·V)/(qu·qv) with U = pu·qu, V = pv·qv.
    let (up, uq) = (BigInt::from(u.numer()), BigInt::from(u.denom()));
    let (vp, vq) = (BigInt::from(v.numer()), BigInt::from(v.denom()));
    let (big_u, big_v) = (&up * &uq, &vp * &vq);
    // Coefficient denominators after folding: a/1, b/qu, c/qv, d/(qu·qv) — then clear the
    // rational denominators by the (positive) product of all four.
    let (an, ad) = (BigInt::from(a.numer()), BigInt::from(a.denom()));
    let (bn, bd) = (BigInt::from(b.numer()), BigInt::from(b.denom()) * &uq);
    let (cn, cd) = (BigInt::from(c.numer()), BigInt::from(c.denom()) * &vq);
    let (dn, dd) = (BigInt::from(d.numer()), BigInt::from(d.denom()) * &uq * &vq);
    let big_a = &an * &bd * &cd * &dd;
    let big_b = &bn * &ad * &cd * &dd;
    let big_c = &cn * &ad * &bd * &dd;
    let big_d = &dn * &ad * &bd * &cd;
    Some(biquad_sign_int(
        &big_a, &big_b, &big_c, &big_d, &big_u, &big_v,
    ))
}

/// **`√a > √b + √c`** for non-negative integers — the one comparison the strip decomposition and
/// the reach comparison both reduce to, in the scale their caller already works in.
///
/// `√a > √b + √c  ⟺  a − b − c > 0  ∧  (a − b − c)² > 4bc` — one subtraction and one squaring,
/// no radical ever formed. A zero radicand falls out of the same line (`c = 0` leaves `a > b`).
///
/// **It takes the first term squared** because that is how both callers hold it: the strip's
/// `U` is known through `U²` and a separate sign, and a rational `g` squares exactly. Taking
/// `√a` rather than `g` is what lets the two share this line at all.
pub(crate) fn sqrt_exceeds_root_sum(a: &BigInt, b: &BigInt, c: &BigInt) -> bool {
    sqrt_root_sum_cmp(a, b, c, true)
}

/// [`sqrt_exceeds_root_sum`] with the boundary **named** — `√a > √b + √c` when `strict`,
/// `√a ≥ √b + √c` when not.
///
/// Both readings come from the one identity, and a caller that needs the non-strict form is
/// asking the negation of a strict one somewhere else (`√x + √y > √z` is `!(√z ≥ √x + √y)`).
/// Writing the boundary as an argument keeps that pair from drifting into two spellings.
pub(crate) fn sqrt_root_sum_cmp(a: &BigInt, b: &BigInt, c: &BigInt, strict: bool) -> bool {
    use num_bigint::Sign;
    debug_assert!(a.sign() != Sign::Minus, "a radicand is not negative");
    debug_assert!(b.sign() != Sign::Minus, "a radicand is not negative");
    debug_assert!(c.sign() != Sign::Minus, "a radicand is not negative");
    let t = a - b - c;
    let rhs = BigInt::from(4) * b * c;
    let sq = &t * &t;
    if strict {
        t.sign() == Sign::Plus && sq > rhs
    } else {
        t.sign() != Sign::Minus && sq >= rhs
    }
}

/// **Is `g` beyond the sum of two roots?** — `g > √p + √q` exactly, for `p, q ≥ 0`.
///
/// The proposition two bounded reaches ask of each other: each end of a reach is a rational base
/// and a radical, so "these two intervals are disjoint" is a gap against *two* roots, not one.
/// `nacre-ops`' cylinder gate is the caller ([`crate::Rat`] units throughout).
///
/// **No new algebra**: it is [`biquad_sign`] with the coefficients this shape fixes —
/// `sign(g − √p − √q)`, whose `√(p·q)` coefficient is zero. The degenerate `q = 0` (one root, the
/// question a rational interval asks) falls out of that function's own `√v` guard, so there is no
/// second spelling here and no branch to keep in step.
///
/// `None` only if a radicand is negative — the value asked about is not real.
#[doc(hidden)]
pub fn exceeds_root_sum(g: Rat, p: Rat, q: Rat) -> Option<bool> {
    let zero = Rat::from_int(0);
    if p < zero || q < zero {
        return None; // a negative radicand: the value asked about is not real
    }
    if g <= zero {
        return Some(false); // no sum of roots is below a non-positive number
    }
    // One positive scale for all three, so `√(k·g²) > √(k·p) + √(k·q)` is the same question.
    let lift = |x: Rat| (BigInt::from(x.numer()), BigInt::from(x.denom()));
    let (gn, gd) = lift(g);
    let (pn, pd) = lift(p);
    let (qn, qd) = lift(q);
    // Scaling all three by `K = gd²·pd·qd` keeps the question: `√(K·g²) > √(K·p) + √(K·q)`.
    Some(sqrt_exceeds_root_sum(
        &(&gn * &gn * &pd * &qd),
        &(&pn * &qd * (&gd * &gd)),
        &(&qn * &pd * (&gd * &gd)),
    ))
}

fn biquad_sign_int(
    a: &BigInt,
    b: &BigInt,
    c: &BigInt,
    d: &BigInt,
    u: &BigInt,
    v: &BigInt,
) -> Orient {
    use num_bigint::Sign::NoSign;
    // √v degenerate: the element is P = A + B√u.
    if v.sign() == NoSign {
        return sign1_int(a, b, u);
    }
    // P = A + B√u, Q = C + D√u.
    let sp = sign1_int(a, b, u);
    let sq = sign1_int(c, d, u);
    if sq == Orient::Zero {
        return sp;
    }
    if sp == Orient::Zero {
        return sq;
    }
    if sp == sq {
        return sp;
    }
    // Opposite signs: compare P² against v·Q² inside ℚ(√u).
    // P² − vQ² = (A² + B²u − v(C² + D²u)) + (2AB − 2vCD)√u.
    let r_rat = a * a + b * b * u - v * (c * c + d * d * u);
    let r_rad = BigInt::from(2) * (a * b - v * c * d);
    orient_mul(sp, sign1_int(&r_rat, &r_rad, u))
}

// ──────────────────── plane · plane · cylinder ────────────────────
//
// Pure numeric, handle-ignorant: planes arrive as
// `[Rat; 4]` (n·x + d = 0), the cylinder as its raw rational fields. The producers in
// topo/ops translate their handles down to these values.

type V3 = [Rat; 3];

fn sub3(x: &V3, y: &V3) -> Option<V3> {
    Some([
        x[0].checked_sub(y[0])?,
        x[1].checked_sub(y[1])?,
        x[2].checked_sub(y[2])?,
    ])
}

fn is_zero3(x: &V3) -> bool {
    let zero = Rat::from_int(0);
    x.iter().all(|c| *c == zero)
}

/// Exact rational division by a **positive** divisor; `None` for a zero divisor or overflow.
///
/// The positivity is load-bearing, not cosmetic: `Rat::new(denom, numer)` with a negative
/// `numer` normalizes the sign by negating both parts *inside* `Ratio`, which is unchecked —
/// at `numer = i128::MIN` that negation panics. Every call site divides by `|ℓ|²` or `2A`
/// (both positive), and the assert keeps the next caller honest.
fn rat_div(x: Rat, y: Rat) -> Option<Rat> {
    debug_assert!(y > Rat::from_int(0), "rat_div is for positive divisors");
    x.checked_mul(Rat::new(y.denom(), y.numer())?)
}

/// The rational line two intersecting planes share — the structure a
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
pub struct MeetLine {
    base: V3,
    dir: V3,
}

impl MeetLine {
    /// A point of the line, exact.
    pub fn base(&self) -> V3 {
        self.base
    }

    /// The line's direction `n₁ × n₂`, raw (unnormalized), exact.
    pub fn dir(&self) -> V3 {
        self.dir
    }

    /// The line's point at parameter `t`, `base + t·dir`, exact; `None` on overflow.
    pub fn point_at(&self, t: Rat) -> Option<V3> {
        let mut p = [Rat::from_int(0); 3];
        for (k, out) in p.iter_mut().enumerate() {
            *out = self.base[k].checked_add(t.checked_mul(self.dir[k])?)?;
        }
        Some(p)
    }
}

/// What two planes and a cylinder share — every outcome has its own name, no silent
/// fallback. `Pair`'s parameters are in ascending order along [`MeetLine::dir`] (`A > 0` by
/// Cauchy–Schwarz once the degenerate arms are peeled off, so the ordering is well-defined).
#[derive(Clone, Debug)]
#[doc(hidden)]
pub enum CylinderMeet {
    /// The planes are one plane (proportional 4-vectors) — their meet is a plane, not a line.
    /// Reachable: a nameless/`Through` population can hold one geometric plane as two handles.
    CoincidentPlanes,
    /// Parallel and distinct — no line at all.
    ParallelPlanes,
    /// The line is parallel to the axis and lies **on** the cylinder — a ruling; the meet is
    /// the whole line, not points.
    OnRuling(MeetLine),
    /// Parallel to the axis, off the surface (inside or outside) — no intersection.
    AxisParallelMiss(MeetLine),
    /// The line crosses the cylinder's ambient quadric nowhere (negative discriminant).
    Miss(MeetLine),
    /// Tangent — a double root, rational.
    Tangent { line: MeetLine, s: Rat },
    /// Two points, `s[0] < s[1]` along `dir`.
    Pair { line: MeetLine, s: [QuadVal; 2] },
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
    pub fn crossing(self, meet: &CylinderMeet) -> Option<(MeetLine, QuadVal)> {
        match (meet, self) {
            (CylinderMeet::Pair { line, s }, QuadRoot::Lo) => Some((line.clone(), s[0])),
            (CylinderMeet::Pair { line, s }, QuadRoot::Hi) => Some((line.clone(), s[1])),
            (CylinderMeet::Tangent { line, s }, QuadRoot::Double) => {
                Some((line.clone(), QuadVal::from_rat(*s)))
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
pub fn ruling_side_signed(
    w: &[Rat; 4],
    def: &crate::CylinderDef,
    at: (&MeetLine, &QuadVal),
) -> Option<i8> {
    let (o, m) = (def.origin(), def.dir());
    let n = [w[0], w[1], w[2]];
    // `m × n_w` is across the axis already: its own off-axis part.
    side_of_axis_plane(&crate::cross3_rat(&m, &n)?, &o, at)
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
pub fn axial_side(
    v: &[Rat; 3],
    o: &[Rat; 3],
    m: &[Rat; 3],
    at: (&MeetLine, &QuadVal),
) -> Option<i8> {
    side_of_axis_plane(&crate::off_axis_rat(v, m)?, o, at)
}

/// [`axial_side`] for a normal `w` already across the axis: the plane through `o` with normal `w`.
fn side_of_axis_plane(w: &[Rat; 3], o: &[Rat; 3], at: (&MeetLine, &QuadVal)) -> Option<i8> {
    let d = Rat::from_int(0).checked_sub(crate::dot3_rat(w, o)?)?;
    Some(match plane_side(&[w[0], w[1], w[2], d], at.0, at.1) {
        Orient::Positive => 1,
        Orient::Negative => -1,
        Orient::Zero => 0,
    })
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
pub fn ccw_tangent_side(
    n: &[Rat; 3],
    d: &[Rat; 3],
    o: &[Rat; 3],
    m: &[Rat; 3],
    at: (&MeetLine, &QuadVal),
) -> Option<i8> {
    let nm = crate::dot3_rat(n, m)?;
    let tilt = match nm.cmp(&Rat::from_int(0)) {
        std::cmp::Ordering::Greater => 1,
        std::cmp::Ordering::Less => -1,
        std::cmp::Ordering::Equal => return None,
    };
    Some(tilt * axial_side(&crate::cross3_rat(d, n)?, o, m, at)?)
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
pub fn section_height_order(
    p: &[Rat; 4],
    q: &[Rat; 4],
    def: &crate::CylinderDef,
    at: Option<(&MeetLine, &QuadVal)>,
    toward: Toward,
) -> Option<SectionOrder> {
    let SectionPair {
        r,
        nr,
        r_o,
        o,
        o_den,
        mi,
        tilt,
    } = SectionPair::of(p, q, def)?;
    let zero = BigInt::from(0);
    let sign = |x: &BigInt| -> i8 {
        match x.cmp(&zero) {
            core::cmp::Ordering::Greater => 1,
            core::cmp::Ordering::Less => -1,
            core::cmp::Ordering::Equal => 0,
        }
    };
    let of = |s: i8| SectionOrder::Ordered((s * tilt).cmp(&0));
    let Some(at) = at else {
        return Some(match meet_of(&nr, &r_o, &o_den, def) {
            SectionMeet::Cross => SectionOrder::Crosses,
            _ => of(sign(&r_o)),
        });
    };
    if nr.iter().all(|c| *c == zero) {
        return Some(of(sign(&r_o)));
    }
    let one = BigInt::from(1);
    let rq: [BigQ; 4] = core::array::from_fn(|k| (r[k].clone(), one.clone()));
    match plane_side_big(&rq, at.0, at.1) {
        Orient::Positive => return Some(of(1)),
        Orient::Negative => return Some(of(-1)),
        Orient::Zero if toward == Toward::At => return Some(of(0)),
        Orient::Zero => {}
    }
    // `dR/dθ = n_R·(m × g) = g·(n_R × m)`: the side of the plane through the axis with normal
    // `w = n_R × m` (already across the axis), which [`axial_side`] reads for a narrow `w`.
    let dot = |a: &[BigInt], b: &[BigInt]| -> BigInt { (0..3).map(|k| &a[k] * &b[k]).sum() };
    let w = [
        &nr[1] * &mi[2] - &nr[2] * &mi[1],
        &nr[2] * &mi[0] - &nr[0] * &mi[2],
        &nr[0] * &mi[1] - &nr[1] * &mi[0],
    ];
    let through_axis: [BigQ; 4] = [
        (w[0].clone(), one.clone()),
        (w[1].clone(), one.clone()),
        (w[2].clone(), one.clone()),
        (-dot(&w, &o), o_den.clone()),
    ];
    let slope = match plane_side_big(&through_axis, at.0, at.1) {
        Orient::Positive => 1,
        Orient::Negative => -1,
        Orient::Zero => 0,
    };
    if slope != 0 {
        return Some(of(if toward == Toward::After {
            slope
        } else {
            -slope
        }));
    }
    // `R` touches the cylinder along this generator, so the axis lies off it: `R(o) ≠ 0`.
    debug_assert!(
        r_o != zero,
        "a plane along the axis touching the cylinder passes off the axis"
    );
    Some(of(sign(&r_o)))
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
pub fn section_meet(p: &[Rat; 4], q: &[Rat; 4], def: &crate::CylinderDef) -> Option<SectionMeet> {
    let sp = SectionPair::of(p, q, def)?;
    Some(meet_of(&sp.nr, &sp.r_o, &sp.o_den, def))
}

/// Two plane sections, both not along the axis, held as the one plane [`section_height_order`]
/// reads them through: `R = (n_P·m)·Q − (n_Q·m)·P`, along the axis through `P ∩ Q`. Every factor is
/// cleared of its denominators by a positive multiple, which scales `R`, its normal and `R(o)` by
/// positive factors and leaves every sign read off them; the arithmetic runs in `BigInt`, since
/// `R`'s coefficients are products of the two planes' and checked `Rat` would put a width limit
/// inside a shape question (a bored cube scaled to `1e23` overflows it).
struct SectionPair {
    r: [BigInt; 4],
    nr: [BigInt; 3],
    /// `o_den·R(o)`, `o` the axis point.
    r_o: BigInt,
    o: [BigInt; 3],
    o_den: BigInt,
    mi: [BigInt; 3],
    /// `sign(n_P·m)·sign(n_Q·m)`.
    tilt: i8,
}

impl SectionPair {
    fn of(p: &[Rat; 4], q: &[Rat; 4], def: &crate::CylinderDef) -> Option<Self> {
        let zero = BigInt::from(0);
        let (pi, qi, mi) = (int_scaled(p), int_scaled(q), int_scaled(&def.dir()));
        let (o, o_den) = int_scaled_with(&def.origin());
        let dot = |a: &[BigInt], b: &[BigInt]| -> BigInt { (0..3).map(|k| &a[k] * &b[k]).sum() };
        let (pm, qm) = (dot(&pi, &mi), dot(&qi, &mi));
        if pm == zero || qm == zero {
            return None;
        }
        let r: [BigInt; 4] = core::array::from_fn(|k| &pm * &qi[k] - &qm * &pi[k]);
        let nr = [r[0].clone(), r[1].clone(), r[2].clone()];
        let r_o = dot(&nr, &o) + &r[3] * &o_den;
        let positive = |x: &BigInt| *x > zero;
        let tilt = if positive(&pm) == positive(&qm) {
            1
        } else {
            -1
        };
        Some(Self {
            r,
            nr,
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
fn meet_of(
    nr: &[BigInt; 3],
    r_o: &BigInt,
    o_den: &BigInt,
    def: &crate::CylinderDef,
) -> SectionMeet {
    let zero = BigInt::from(0);
    if nr.iter().all(|c| *c == zero) {
        return if *r_o == zero {
            SectionMeet::Same
        } else {
            SectionMeet::Apart
        };
    }
    let (r2n, r2d) = (def.r2().numer(), def.r2().denom());
    let reach: BigInt = nr.iter().map(|c| c * c).sum();
    match (r_o * r_o * r2d).cmp(&(r2n * reach * o_den * o_den)) {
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
    pub fn of(meet: &CylinderMeet) -> LineShape {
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
/// `BigInt` — [`plane_plane_cylinder`] is the checked filter in front of it
/// ([`line_meet_exact`]).
#[doc(hidden)]
pub fn line_meet_shape(p: &[Rat; 4], q: &[Rat; 4], def: &crate::CylinderDef) -> LineShape {
    let zero = BigInt::from(0);
    let (pi, qi, mi) = (int_scaled(p), int_scaled(q), int_scaled(&def.dir()));
    let (o, o_den) = int_scaled_with(&def.origin());
    let dot = |a: &[BigInt], b: &[BigInt]| -> BigInt { (0..3).map(|k| &a[k] * &b[k]).sum() };
    let cross = |a: &[BigInt], b: &[BigInt]| -> [BigInt; 3] {
        [
            &a[1] * &b[2] - &a[2] * &b[1],
            &a[2] * &b[0] - &a[0] * &b[2],
            &a[0] * &b[1] - &a[1] * &b[0],
        ]
    };
    let l = cross(&pi, &qi);
    if l.iter().all(|c| *c == zero) {
        // Parallel normals: one plane iff the full 4-vectors are proportional, cross-multiplied
        // against a nonzero normal component (a plane's contract).
        let i = (0..3)
            .find(|&k| pi[k] != zero)
            .expect("a plane has a nonzero normal");
        return if &pi[3] * &qi[i] == &qi[3] * &pi[i] {
            LineShape::CoincidentPlanes
        } else {
            LineShape::ParallelPlanes
        };
    }
    let (pm, qm) = (dot(&pi, &mi), dot(&qi, &mi));
    let r: [BigInt; 4] = match (pm == zero, qm == zero) {
        (false, false) => core::array::from_fn(|k| &pm * &qi[k] - &qm * &pi[k]),
        (true, false) => pi.clone(),
        (false, true) => qi.clone(),
        (true, true) => {
            // The line runs along the axis. Its point nearest the origin is
            // `X = (−d_p·(n_q × ℓ) − d_q·(ℓ × n_p)) / |ℓ|²`; with `w = X − o` over the common
            // denominator `|ℓ|²·o_den`, it is on the surface iff `|w × m|² = r²·|m|²`.
            let (a, b) = (cross(&qi, &l), cross(&l, &pi));
            let ll = dot(&l, &l);
            let w: [BigInt; 3] =
                core::array::from_fn(|k| (-&pi[3] * &a[k] - &qi[3] * &b[k]) * &o_den - &o[k] * &ll);
            let wm = cross(&w, &mi);
            let den = &ll * &o_den;
            let (r2n, r2d) = (def.r2().numer(), def.r2().denom());
            return if dot(&wm, &wm) * r2d == r2n * dot(&mi, &mi) * &den * &den {
                LineShape::OnRuling
            } else {
                LineShape::AxisParallelMiss
            };
        }
    };
    let nr = [r[0].clone(), r[1].clone(), r[2].clone()];
    let r_o = dot(&nr, &o) + &r[3] * &o_den;
    match meet_of(&nr, &r_o, &o_den, def) {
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
/// filter and the `BigInt` shape runs behind it only; debug builds check that the two give one
/// shape wherever the checked road answers.
#[doc(hidden)]
pub fn line_meet_exact(
    p: &[Rat; 4],
    q: &[Rat; 4],
    def: &crate::CylinderDef,
) -> Result<CylinderMeet, LineShape> {
    match plane_plane_cylinder(p, q, &def.origin(), &def.dir(), def.r2()) {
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

/// `v` times the product of its denominators — a positive multiple, all integers.
fn int_scaled<const N: usize>(v: &[Rat; N]) -> [BigInt; N] {
    int_scaled_with(v).0
}

/// [`int_scaled`] and the positive factor it multiplied by.
fn int_scaled_with<const N: usize>(v: &[Rat; N]) -> ([BigInt; N], BigInt) {
    let den: BigInt = v.iter().map(|r| BigInt::from(r.denom())).product();
    (
        core::array::from_fn(|k| BigInt::from(v[k].numer()) * &den / BigInt::from(v[k].denom())),
        den,
    )
}

/// The exact meet of two planes and a cylinder's lateral surface.
///
/// `dir`/`r2` are the cylinder's **raw** rational axis direction and **squared** radius
/// (`CylinderDef`'s fields — the truth holds `r²`, which is rational for every circle through
/// rational points); preconditions `dir ≠ 0`, `r2 > 0` are the caller's (doc + debug_assert —
/// this pure-numeric door is outside `CylinderDef::new`'s guard).
///
/// `None` means checked-`Rat` overflow — an honest decline, never a wrong variant.
#[doc(hidden)]
pub fn plane_plane_cylinder(
    p1: &[Rat; 4],
    p2: &[Rat; 4],
    origin: &V3,
    dir: &V3,
    r2: &BigRat,
) -> Option<CylinderMeet> {
    let zero = Rat::from_int(0);
    debug_assert!(!is_zero3(dir), "cylinder axis must be nonzero");
    debug_assert!(r2.is_positive(), "cylinder squared radius must be positive");
    let n1 = [p1[0], p1[1], p1[2]];
    let n2 = [p2[0], p2[1], p2[2]];
    let l = cross3_rat(&n1, &n2)?;
    if is_zero3(&l) {
        // Parallel normals: coincident iff the full 4-vectors are proportional. Cross-multiply
        // against a nonzero normal component (both normals are nonzero — a plane's contract).
        let i = (0..3)
            .find(|&k| n1[k] != zero)
            .expect("a plane has a nonzero normal");
        let coincident = p2[3].checked_mul(n1[i])? == p1[3].checked_mul(n2[i])?;
        return Some(if coincident {
            CylinderMeet::CoincidentPlanes
        } else {
            CylinderMeet::ParallelPlanes
        });
    }
    // Deterministic base: Cramer for { n₁·x = −d₁, n₂·x = −d₂, ℓ·x = 0 }. The system's
    // determinant is ℓ·(n₁×n₂) = |ℓ|² > 0.
    let det = dot3_rat(&l, &l)?;
    let rhs = [zero.checked_sub(p1[3])?, zero.checked_sub(p2[3])?, zero];
    let col = |k: usize| -> [Rat; 3] { [n1[k], n2[k], l[k]] };
    let det3 = |c0: &V3, c1: &V3, c2: &V3| -> Option<Rat> { dot3_rat(c0, &cross3_rat(c1, c2)?) };
    let mut base = [zero; 3];
    for (k, out) in base.iter_mut().enumerate() {
        // Replace column k by the rhs (columns here are the rows' k-th entries).
        let cols: [V3; 3] = core::array::from_fn(|j| if j == k { rhs } else { col(j) });
        *out = rat_div(det3(&cols[0], &cols[1], &cols[2])?, det)?;
    }
    let line = MeetLine { base, dir: l };
    let [a, b, c] = line_cylinder_quadratic(&line, origin, dir, r2)?;

    if a == zero {
        // ℓ ∥ axis: substituting ℓ = k·m makes B vanish identically — checked, not assumed.
        debug_assert!(
            b == zero,
            "A = 0 forces B = 0 for a line parallel to the axis"
        );
        return Some(if c == zero {
            CylinderMeet::OnRuling(line)
        } else {
            CylinderMeet::AxisParallelMiss(line)
        });
    }
    debug_assert!(
        a > zero,
        "A = |ℓ|²|m|² − (ℓ·m)² is nonnegative (Cauchy–Schwarz)"
    );
    let disc = b
        .checked_mul(b)?
        .checked_sub(Rat::from_int(4).checked_mul(a)?.checked_mul(c)?)?;
    if disc < zero {
        return Some(CylinderMeet::Miss(line));
    }
    let two_a = Rat::from_int(2).checked_mul(a)?;
    let mid = rat_div(zero.checked_sub(b)?, two_a)?;
    if disc == zero {
        return Some(CylinderMeet::Tangent { line, s: mid });
    }
    let half = rat_div(Rat::from_int(1), two_a)?;
    let lo = QuadVal::new(mid, zero.checked_sub(half)?, disc)?;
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
fn line_cylinder_quadratic(
    line: &MeetLine,
    origin: &V3,
    axis: &V3,
    r2: &BigRat,
) -> Option<[Rat; 3]> {
    let m = axis;
    let w0 = sub3(&line.base, origin)?;
    let mm = dot3_rat(m, m)?;
    let ll = dot3_rat(&line.dir, &line.dir)?;
    let lm = dot3_rat(&line.dir, m)?;
    let w0m = dot3_rat(&w0, m)?;
    let w0l = dot3_rat(&w0, &line.dir)?;
    let w0w0 = dot3_rat(&w0, &w0)?;
    let a = ll.checked_mul(mm)?.checked_sub(lm.checked_mul(lm)?)?;
    let b =
        Rat::from_int(2).checked_mul(w0l.checked_mul(mm)?.checked_sub(w0m.checked_mul(lm)?)?)?;
    let c = w0w0
        .checked_mul(mm)?
        .checked_sub(w0m.checked_mul(w0m)?)?
        .checked_sub(r2.narrow()?.checked_mul(mm)?)?; // a wide square declines here, as `r·r` did
    Some([a, b, c])
}

/// **Which side of cylinder `def`'s lateral surface the point `base + s·dir` lies on** —
/// [`Orient::Negative`] inside its radius, [`Orient::Zero`] on the surface, [`Orient::Positive`]
/// outside: the sign of [`line_cylinder_quadratic`] of the point's own line against `def`, at `s`.
/// The line is any meet line the point lies on — a pierce point of another cylinder is asked
/// against this one here, one `a + b√c` sign. [`cylinder_radial_side`] is the same question of a
/// rational point.
///
/// `None` means checked-`Rat` overflow, or a squared radius too wide for `Rat`.
#[doc(hidden)]
pub fn radial_side_signed(
    def: &crate::CylinderDef,
    (line, s): (&MeetLine, &QuadVal),
) -> Option<Orient> {
    let [a, b, c] = line_cylinder_quadratic(line, &def.origin(), &def.dir(), def.r2())?;
    let v = s
        .checked_mul(s)?
        .checked_mul_rat(a)?
        .checked_add(&s.checked_mul_rat(b)?)?
        .checked_add(&QuadVal::from_rat(c))?;
    Some(v.sign())
}

/// What two cylinders' equations share when one is subtracted from the other.
#[derive(Clone, Debug, PartialEq, Eq)]
#[doc(hidden)]
pub enum RadicalPlane {
    /// The axes are parallel and apart: every point on both cylinders lies on this plane
    /// `[a, b, c, d]` (`a·x + b·y + c·z + d = 0`), so the cylinders' common points are the
    /// plane's meet with either one.
    Plane([Rat; 4]),
    /// The axes are not parallel; the difference keeps its quadratic terms.
    NotParallel,
    /// The axes lie on one line: the cylinders are concentric — two different radii share no
    /// point, and one radius is one surface.
    Coaxial,
}

/// **The radical plane of two cylinders with parallel axes.**
///
/// Each cylinder is given as [`plane_plane_cylinder`] takes it — a point on the axis, the raw
/// rational axis direction and the **squared** radius. The returned plane holds every point the
/// two lateral surfaces share, so a plane crossing both axes meets them in the points
/// `plane_plane_cylinder(that plane, the radical plane, either cylinder)` gives.
///
/// `None` means checked-`Rat` overflow, or a squared radius too wide for `Rat`.
#[doc(hidden)]
pub fn radical_plane(
    o1: &V3,
    m1: &V3,
    r2_1: &BigRat,
    o2: &V3,
    m2: &V3,
    r2_2: &BigRat,
) -> Option<RadicalPlane> {
    debug_assert!(
        !is_zero3(m1) && !is_zero3(m2),
        "cylinder axes must be nonzero"
    );
    if !is_zero3(&cross3_rat(m1, m2)?) {
        return Some(RadicalPlane::NotParallel);
    }
    // With one direction `m` for both (parallel axes have one projector), a cylinder is
    // `F(p) = |p − o|²(m·m) − ((p − o)·m)² − r²(m·m) = 0`, and
    // `F₁ − F₂ = −2·(n·p) + K` with `d = o₁ − o₂`, `n = (m·m)·d − (d·m)·m` (the part of `d`
    // across the axis) and `K = (m·m)(|o₁|² − |o₂|²) − (d·m)·((o₁ + o₂)·m) − (m·m)(r₁² − r₂²)`.
    // So the plane is `n·p − K/2 = 0`; `n = 0` exactly when `d` runs along the axis.
    let m = m1;
    let d = sub3(o1, o2)?;
    let mm = dot3_rat(m, m)?;
    let dm = dot3_rat(&d, m)?;
    let mut n = [Rat::from_int(0); 3];
    for (k, out) in n.iter_mut().enumerate() {
        *out = mm.checked_mul(d[k])?.checked_sub(dm.checked_mul(m[k])?)?;
    }
    if is_zero3(&n) {
        return Some(RadicalPlane::Coaxial);
    }
    let sum = [
        o1[0].checked_add(o2[0])?,
        o1[1].checked_add(o2[1])?,
        o1[2].checked_add(o2[2])?,
    ];
    let k = mm
        .checked_mul(dot3_rat(o1, o1)?.checked_sub(dot3_rat(o2, o2)?)?)?
        .checked_sub(dm.checked_mul(dot3_rat(&sum, m)?)?)?
        .checked_sub(mm.checked_mul(r2_1.narrow()?.checked_sub(r2_2.narrow()?)?)?)?;
    let half_k = k.checked_mul(Rat::new(1, 2)?)?;
    Some(RadicalPlane::Plane([
        n[0],
        n[1],
        n[2],
        Rat::from_int(0).checked_sub(half_k)?,
    ]))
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

/// The **radial side** of a cylinder's lateral surface a rational point lies on — negative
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
/// — only a road to it can. Denominators are cleared once and the arithmetic runs in `BigInt`, so
/// a caller's decline means the geometry (a point on
/// the surface), never the arithmetic. The scales are **carried, not dropped**: the `r²|m|²` term
/// makes the expression inhomogeneous in `w`, so `w`'s denominator `Dw` and the squared radius'
/// `S` ride in — `sign(S(|W|²|M|² − (W·M)²) − R|M|²Dw²)` for `r² = R/S`, with `Dm²` cancelling as
/// a positive factor.
#[doc(hidden)]
pub fn cylinder_radial_side(p: &V3, origin: &V3, dir: &V3, r2: &BigRat) -> Orient {
    debug_assert!(!is_zero3(dir), "cylinder axis must be nonzero");
    debug_assert!(r2.is_positive(), "cylinder squared radius must be positive");
    radial_side_int(p, origin, dir, r2)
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
pub fn segment_meets_cylinder(p0: &V3, p1: &V3, origin: &V3, dir: &V3, r2: &BigRat) -> bool {
    use num_bigint::BigInt;
    use num_integer::Integer;
    debug_assert!(p0 != p1, "a zero-length segment has no distance to give");
    // Either endpoint already inside (or on) the cylinder settles it — and that is exactly the
    // question `cylinder_radial_side` answers, so it is asked rather than re-derived.
    for p in [p0, p1] {
        if cylinder_radial_side(p, origin, dir, r2) != Orient::Positive {
            return true;
        }
    }
    // Otherwise the segment meets the cylinder only if its **interior** dips inside: the foot of
    // the perpendicular must lie between the ends, and the distance there must not exceed `r`.
    let lift = |v: &V3| -> ([BigInt; 3], BigInt) {
        let den: [BigInt; 3] = core::array::from_fn(|i| BigInt::from(v[i].denom()));
        let d = den.iter().fold(BigInt::from(1), |l, x| l.lcm(x));
        (
            core::array::from_fn(|i| BigInt::from(v[i].numer()) * (&d / &den[i])),
            d,
        )
    };
    let (a, da) = lift(p0);
    let (b, db) = lift(p1);
    let (oi, doo) = lift(origin);
    // One common denominator `dd` for all three points, so the differences below are exact.
    let dd = da.lcm(&db).lcm(&doo);
    let at = |v: &[BigInt; 3], den: &BigInt| -> [BigInt; 3] {
        let k = &dd / den;
        core::array::from_fn(|i| &v[i] * &k)
    };
    let (a, b, oi) = (at(&a, &da), at(&b, &db), at(&oi, &doo));
    let w0: [BigInt; 3] = core::array::from_fn(|i| &a[i] - &oi[i]);
    let w1: [BigInt; 3] = core::array::from_fn(|i| &b[i] - &oi[i]);
    let dv: [BigInt; 3] = core::array::from_fn(|i| &b[i] - &a[i]);
    let dot = |x: &[BigInt; 3], y: &[BigInt; 3]| -> BigInt {
        (0..3).map(|i| &x[i] * &y[i]).sum::<BigInt>()
    };
    // `s* ∈ [0,1]` ⟺ `w₀·d ≤ 0 ≤ w₁·d` (because `w₁ = w₀ + d`).
    let (m, _dm) = lift(dir);
    // The perpendicularity contract, checked on the **lifted integers**. Spelling it in `Rat`
    // needs a subtraction that can overflow, and the obvious `unwrap_or(0)` there makes the
    // assertion pass *vacuously* on exactly the inputs it exists to catch — a check that measures
    // nothing is worse than none.
    debug_assert!(
        dot(&dv, &m) == BigInt::from(0),
        "the segment must lie in a plane perpendicular to the axis"
    );
    let (f0, f1) = (dot(&w0, &dv), dot(&w1, &dv));
    if f0 > BigInt::from(0) || f1 < BigInt::from(0) {
        return false; // the nearest point of the segment is an end, and both are outside
    }
    let (rn, rd): (BigInt, BigInt) = (r2.numer().clone(), r2.denom().clone());
    let (ww, dvdv, mm) = (dot(&w0, &w0), dot(&dv, &dv), dot(&m, &m));
    let (w0d, w0m) = (dot(&w0, &dv), dot(&w0, &m));
    // `dist²_min ≤ r²` with `r² = rn/rd`, multiplied through by `dd²·(d·d)·(m·m)·rd > 0`:
    //   rd·[ |w₀|²(d·d)(m·m) − (w₀·d)²(m·m) − (w₀·m)²(d·d) ]  ≤  rn·dd²·(d·d)(m·m)
    let lhs = &rd * (&ww * &dvdv * &mm - &w0d * &w0d * &mm - &w0m * &w0m * &dvdv);
    let rhs = &rn * (&dd * &dd) * &dvdv * &mm;
    lhs <= rhs
}

/// **`dist(p, axis)²` as an exact integer fraction `(num, den)`**, `den > 0`:
/// `|w|²|m|² − (w·m)²` over `|m|²·Dw²`, with `w = p − origin` lifted over one common denominator so
/// the subtraction is exact without a `Rat` step that could overflow. Every radial question below
/// compares this against a squared radius, or against a sum of the roots of two.
fn radial_dist2_int(p: &V3, origin: &V3, dir: &V3) -> (BigInt, BigInt) {
    use num_integer::Integer;
    let lift = |v: &V3| -> ([BigInt; 3], BigInt) {
        let den: [BigInt; 3] = core::array::from_fn(|i| BigInt::from(v[i].denom()));
        let d = den.iter().fold(BigInt::from(1), |l, x| l.lcm(x));
        (
            core::array::from_fn(|i| BigInt::from(v[i].numer()) * (&d / &den[i])),
            d,
        )
    };
    let (pi, dp) = lift(p);
    let (oi, doo) = lift(origin);
    let dw = &dp * &doo;
    let w: [BigInt; 3] = core::array::from_fn(|i| &pi[i] * &doo - &oi[i] * &dp);
    let (m, _dm) = lift(dir);
    let ww: BigInt = (0..3).map(|i| &w[i] * &w[i]).sum();
    let mm: BigInt = (0..3).map(|i| &m[i] * &m[i]).sum();
    let wm: BigInt = (0..3).map(|i| &w[i] * &m[i]).sum();
    (&ww * &mm - &wm * &wm, &mm * (&dw * &dw))
}

/// **Is `p` on the line through `origin` along `dir`?** — [`radial_dist2_int`]'s numerator at zero:
/// exact and total, the difference never formed in `Rat`.
pub(crate) fn on_axis(p: &V3, origin: &V3, dir: &V3) -> bool {
    use num_traits::Zero;
    radial_dist2_int(p, origin, dir).0.is_zero()
}

fn sign_of(x: &BigInt) -> Orient {
    match x.sign() {
        num_bigint::Sign::Minus => Orient::Negative,
        num_bigint::Sign::NoSign => Orient::Zero,
        num_bigint::Sign::Plus => Orient::Positive,
    }
}

/// [`cylinder_radial_side`]'s body: `sign(dist² − r²)` in integers, `sign(num·S − R·den)` for
/// `r² = R/S`.
fn radial_side_int(p: &V3, origin: &V3, dir: &V3, r2: &BigRat) -> Orient {
    let (num, den) = radial_dist2_int(p, origin, dir);
    sign_of(&(&num * r2.denom() - r2.numer() * &den))
}

/// **Three radicands on one integer scale**: `dist² = num/den` and the two squared radii `a`, `b`,
/// each multiplied by `L² = (den·Ad·Bd)²` so that `√x·L = √(x·L²)` — the step that lets
/// [`sqrt_root_sum_cmp`] compare `√dist²` with `√a ± √b` without a radical ever being formed.
fn root_scale(num: &BigInt, den: &BigInt, a: &BigRat, b: &BigRat) -> (BigInt, BigInt, BigInt) {
    let (an, ad) = (a.numer(), a.denom());
    let (bn, bd) = (b.numer(), b.denom());
    (
        num * den * (ad * ad) * (bd * bd),
        an * ad * (den * den) * (bd * bd),
        bn * bd * (den * den) * (ad * ad),
    )
}

/// `sign(√dist² − (√a + √b))` — the axis distance against a **radius sum** whose two radii are
/// stated as squares: `Positive` clear of the sum, `Zero` at it, `Negative` inside it. Two
/// readings of [`sqrt_root_sum_cmp`] (strict, then closed) name the boundary.
fn root_sum_side(num: &BigInt, den: &BigInt, a: &BigRat, b: &BigRat) -> Orient {
    let (x, aa, bb) = root_scale(num, den, a, b);
    if sqrt_root_sum_cmp(&x, &aa, &bb, true) {
        Orient::Positive
    } else if sqrt_root_sum_cmp(&x, &aa, &bb, false) {
        Orient::Zero
    } else {
        Orient::Negative
    }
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
/// branches compare the distance with that sum through [`sqrt_root_sum_cmp`] — one subtraction and
/// one squaring in integers — which is also what keeps an `i128` ceiling out of a question that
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
pub fn cylinders_clear(
    o_a: &V3,
    m_a: &V3,
    r2_a: &BigRat,
    o_b: &V3,
    m_b: &V3,
    r2_b: &BigRat,
) -> Orient {
    debug_assert!(
        !is_zero3(m_a) && !is_zero3(m_b),
        "cylinder axis must be nonzero"
    );
    debug_assert!(
        r2_a.is_positive() && r2_b.is_positive(),
        "cylinder squared radii must be positive"
    );
    if crate::parallel_rat(m_a, m_b) {
        let (num, den) = radial_dist2_int(o_b, o_a, m_a);
        return root_sum_side(&num, &den, r2_a, r2_b);
    }
    skew_axes_clear(o_a, m_a, r2_a, o_b, m_b, r2_b)
}

/// **Is one of two parallel cylinders strictly inside the other?** — the sign of the axis distance
/// against the radius **difference** `|r_a − r_b|`: `Negative` when one infinite surface lies
/// strictly inside the other (a pin in a bore, a smaller pin on a boss), so the two never meet;
/// `Zero` is an internal tangency (they touch along one line); `Positive` is neither, and says
/// nothing on its own. The second sufficient clearance for a parallel pair beside
/// [`cylinders_clear`]'s `dist > r_a + r_b`; the caller establishes parallelism. With the radii
/// stated as squares, `|√a − √b|` is `√big − √small`, so `dist < |r_a − r_b|` reads
/// `√big > √dist² + √small` — [`sqrt_root_sum_cmp`] again, the difference never formed.
#[doc(hidden)]
pub fn cylinders_nested(o_a: &V3, m_a: &V3, r2_a: &BigRat, o_b: &V3, r2_b: &BigRat) -> Orient {
    debug_assert!(!is_zero3(m_a), "cylinder axis must be nonzero");
    debug_assert!(
        r2_a.is_positive() && r2_b.is_positive(),
        "cylinder squared radii must be positive"
    );
    let (num, den) = radial_dist2_int(o_b, o_a, m_a);
    let (big, small) = if r2_a >= r2_b {
        (r2_a, r2_b)
    } else {
        (r2_b, r2_a)
    };
    let (x, bb, ss) = root_scale(&num, &den, big, small);
    if sqrt_root_sum_cmp(&bb, &x, &ss, true) {
        Orient::Negative
    } else if sqrt_root_sum_cmp(&bb, &x, &ss, false) {
        Orient::Zero
    } else {
        Orient::Positive
    }
}

/// [`cylinders_clear`]'s non-parallel branch: the common-perpendicular distance against the
/// radius sum, in `BigInt`, the radii as squares.
fn skew_axes_clear(o_a: &V3, m_a: &V3, r2_a: &BigRat, o_b: &V3, m_b: &V3, r2_b: &BigRat) -> Orient {
    use num_bigint::BigInt;
    use num_integer::Integer;
    let lift = |v: &V3| -> ([BigInt; 3], BigInt) {
        let den: [BigInt; 3] = core::array::from_fn(|i| BigInt::from(v[i].denom()));
        let d = den.iter().fold(BigInt::from(1), |l, x| l.lcm(x));
        (
            core::array::from_fn(|i| BigInt::from(v[i].numer()) * (&d / &den[i])),
            d,
        )
    };
    // `W = o_b − o_a` over one common denominator, as `radial_side_int` forms it.
    let (bi, db) = lift(o_b);
    let (ai, da) = lift(o_a);
    let dw = &db * &da;
    let w: [BigInt; 3] = core::array::from_fn(|i| &bi[i] * &da - &ai[i] * &db);
    // `C = m_a × m_b`, numerators only — the two denominators cancel in `|W·C| / |C|`.
    let (ma, _) = lift(m_a);
    let (mb, _) = lift(m_b);
    let c = [
        &ma[1] * &mb[2] - &ma[2] * &mb[1],
        &ma[2] * &mb[0] - &ma[0] * &mb[2],
        &ma[0] * &mb[1] - &ma[1] * &mb[0],
    ];
    let wc: BigInt = (0..3).map(|i| &w[i] * &c[i]).sum();
    let cc: BigInt = (0..3).map(|i| &c[i] * &c[i]).sum();
    // `d² = (W·C)² / (Dw²·|C|²)`, against `√a + √b`.
    root_sum_side(&(&wc * &wc), &(&dw * &dw * &cc), r2_a, r2_b)
}

/// The side of `plane` a line-point lies on — `n·p + d = (n·base + d) + s·(n·dir)`, then the sign
/// tower. Exact and **total**.
///
/// **The arithmetic runs in `BigInt`, and that is the point.** In checked `Rat` the value would
/// answer `None` on overflow, putting a width limit inside a *shape* question — the thing this
/// crate exists to keep out. Its consumers are the arrangement's containment tests, where a decline
/// is not a smaller answer but a refused solid.
///
/// Denominators are cleared as positive factors, so only the numerator's sign survives:
/// `sign(P + Q·√c)` with `P`, `Q` rational becomes `sign1_int` on
/// `(P.num·Q.den·c.den, Q.num·P.den, c.num·c.den)` — the same `√(p/q) = √(pq)/q` fold
/// [`integerize`] uses.
#[doc(hidden)]
pub fn plane_side(plane: &[Rat; 4], line: &MeetLine, s: &QuadVal) -> Orient {
    plane_side_big(&plane.map(big_q), line, s)
}

/// An exact rational as `(numerator, denominator)`, the denominator positive — `Ratio` keeps it
/// so, and every step of [`plane_side_big`] preserves it.
type BigQ = (BigInt, BigInt);

fn big_q(r: Rat) -> BigQ {
    (BigInt::from(r.numer()), BigInt::from(r.denom()))
}

/// [`plane_side`] for a plane whose coefficients are already wide — the same tower, so a plane
/// built from other planes' products answers without first fitting `Rat`.
fn plane_side_big(plane: &[BigQ; 4], line: &MeetLine, s: &QuadVal) -> Orient {
    let mul = |a: &BigQ, b: &BigQ| -> BigQ { (&a.0 * &b.0, &a.1 * &b.1) };
    let add = |a: &BigQ, b: &BigQ| -> BigQ { (&a.0 * &b.1 + &b.0 * &a.1, &a.1 * &b.1) };
    let dot = |v: &V3| -> BigQ {
        (0..3).fold((BigInt::from(0), BigInt::from(1)), |acc, i| {
            add(&acc, &mul(&plane[i], &big_q(v[i])))
        })
    };
    // P = (n·base + d) + s.a·(n·dir),  Q = s.b·(n·dir),  radicand s.c
    let dir_term = dot(&line.dir);
    let p = add(
        &add(&dot(&line.base), &plane[3]),
        &mul(&big_q(s.a()), &dir_term),
    );
    let r = mul(&big_q(s.b()), &dir_term);
    let (cn, cd) = big_q(s.c());
    sign1_int(&(&p.0 * &r.1 * &cd), &(&r.0 * &p.1), &(&cn * &cd))
}

/// Where a point sits on the seam-cut circle `(0, 2π)` — the four classes the circular order
/// speaks in. `θ` is measured right-handed about the axis from the seam (`+e₁`, the
/// axis-perpendicular part of `ref_dir`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SeamClass {
    /// On the seam generator itself (θ = 0) — **outside** the chart, surfaced by name.
    Seam,
    /// θ ∈ (0, π): the `w·e₂ > 0` half.
    Upper,
    /// θ = π exactly.
    Pi,
    /// θ ∈ (π, 2π).
    Lower,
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
/// cylinder (`origin`/`dir`/`ref_dir` raw rational — the caller's `CylinderDef` fields;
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
pub fn circular_order_about_seam(
    origin: &V3,
    dir: &V3,
    ref_dir: &V3,
    first: (&MeetLine, &QuadVal),
    second: (&MeetLine, &QuadVal),
) -> Option<SeamOrder> {
    let m = dir;
    // e₁ = (m·m)·ref − (ref·m)·m: rational, ⊥ m, positively proportional to the unit e₁.
    let mm = dot3_rat(m, m)?;
    let rm = dot3_rat(ref_dir, m)?;
    let mut e1 = [Rat::from_int(0); 3];
    for (k, out) in e1.iter_mut().enumerate() {
        *out = mm
            .checked_mul(ref_dir[k])?
            .checked_sub(rm.checked_mul(m[k])?)?;
    }
    // `ref_dir ∥ axis` pins no seam — `CylinderDef::new` forbids it, but this pure-numeric
    // door sits outside that guard, and without the check it would fall through to the
    // off-surface assert with the wrong diagnosis.
    if is_zero3(&e1) {
        debug_assert!(false, "ref_dir parallel to the axis pins no seam");
        return None;
    }
    let e2 = cross3_rat(m, &e1)?;

    // w(s)·e as a QuadVal: (u·e) + s·(ℓ·e), u = base − origin.
    let dot_w = |(line, s): (&MeetLine, &QuadVal), e: &V3| -> Option<QuadVal> {
        let u = sub3(&line.base, origin)?;
        QuadVal::from_rat(dot3_rat(&u, e)?)
            .checked_add(&s.checked_mul_rat(dot3_rat(&line.dir, e)?)?)
    };
    let class = |p: (&MeetLine, &QuadVal)| -> Option<SeamClass> {
        Some(match dot_w(p, &e2)?.sign() {
            Orient::Positive => SeamClass::Upper,
            Orient::Negative => SeamClass::Lower,
            Orient::Zero => match dot_w(p, &e1)?.sign() {
                Orient::Positive => SeamClass::Seam,
                Orient::Negative => SeamClass::Pi,
                Orient::Zero => {
                    // w ⊥-part vanishes: the point is on the axis, not the surface.
                    debug_assert!(false, "circular order asked about a point off the surface");
                    return None;
                }
            },
        })
    };
    let (c1, c2) = (class(first)?, class(second)?);
    if c1 == SeamClass::Seam || c2 == SeamClass::Seam {
        return Some(SeamOrder::SeamIncident {
            first: c1 == SeamClass::Seam,
            second: c2 == SeamClass::Seam,
        });
    }
    use core::cmp::Ordering;
    let rank = |c: SeamClass| match c {
        SeamClass::Upper => 0u8,
        SeamClass::Pi => 1,
        SeamClass::Lower => 2,
        SeamClass::Seam => unreachable!("surfaced above"),
    };
    if c1 != c2 {
        return Some(SeamOrder::Ordered(rank(c1).cmp(&rank(c2))));
    }
    if c1 == SeamClass::Pi {
        return Some(SeamOrder::Ordered(Ordering::Equal));
    }
    // Same open half: sign((w₁×w₂)·m) — the axial parts cancel algebraically, and within one
    // half |Δθ| < π, so this sign is the angle order. With wᵢ = uᵢ + sᵢℓᵢ the triple product
    // expands to k₀ + k₁s₁ + k₂s₂ + k₃s₁s₂ (rational kⱼ), and s₁s₂ opens into the 4-term
    // ℚ(√c₁,√c₂) element the biquadratic sign closes.
    let (l1, s1) = first;
    let (l2, s2) = second;
    let u1 = sub3(&l1.base, origin)?;
    let u2 = sub3(&l2.base, origin)?;
    let trip = |x: &V3, y: &V3| -> Option<Rat> { dot3_rat(&cross3_rat(x, y)?, m) };
    let k0 = trip(&u1, &u2)?;
    let k1 = trip(&l1.dir, &u2)?;
    let k2 = trip(&u1, &l2.dir)?;
    let k3 = trip(&l1.dir, &l2.dir)?;
    let (a1, b1, rad1) = (s1.a(), s1.b(), s1.c());
    let (a2, b2, rad2) = (s2.a(), s2.b(), s2.c());
    let big_a = k0
        .checked_add(k1.checked_mul(a1)?)?
        .checked_add(k2.checked_mul(a2)?)?
        .checked_add(k3.checked_mul(a1)?.checked_mul(a2)?)?;
    let big_b = b1.checked_mul(k1.checked_add(k3.checked_mul(a2)?)?)?;
    let big_c = b2.checked_mul(k2.checked_add(k3.checked_mul(a1)?)?)?;
    let big_d = k3.checked_mul(b1)?.checked_mul(b2)?;
    let cross_sign = biquad_sign(big_a, big_b, big_c, big_d, rad1, rad2)?;
    Some(SeamOrder::Ordered(match cross_sign {
        Orient::Positive => Ordering::Less,
        Orient::Negative => Ordering::Greater,
        Orient::Zero => Ordering::Equal,
    }))
}

/// **The points `meet` puts on the cylinder, in seam-first order about it** — the order
/// [`circular_order_about_seam`] reads, the seam point first ([`SeamOrder::seam_first`]).
///
/// `origin`/`dir`/`ref_dir` are the cylinder `meet` was solved against, raw rational. A `Pair`
/// gives its two points ranked, a `Tangent` its one point, and every other meet none. `None` on
/// checked-`Rat` overflow.
#[doc(hidden)]
pub fn seam_ranked(
    meet: CylinderMeet,
    origin: &V3,
    dir: &V3,
    ref_dir: &V3,
) -> Option<Vec<(MeetLine, QuadVal)>> {
    Some(match meet {
        CylinderMeet::Tangent { line, s } => vec![(line, QuadVal::from_rat(s))],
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
