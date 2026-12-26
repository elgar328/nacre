//! **The order of heights on one ruling**: a plane's section against a crossing of the second
//! cylinder ([`Pair::section_beside_branch`]), a stated height against one
//! ([`Pair::height_beside_branch`]), and two crossings of two second cylinders
//! ([`Pair::branch_beside_branch`]).
//!
//! **A section against a branch.** Over the ruling `(a, b)` the second cylinder is
//! `F = q₂z² + q₁z + q₀` with `q₂ > 0`, and its two heights are `(−q₁/2 ± √Δ)/q₂` for
//! `Δ = (q₁/2)² − q₂q₀`. A plane across the axis is one height `z` there. With
//! `g = q₂z + q₁/2`, the side of the middle the plane is on, the branch of sign `σ` is at
//! `g = σ√Δ`, and `q₂·F(z) = g² − Δ`. So a plane on the other side of the middle from the branch
//! is on that side of the branch, and on the branch's own side it is beyond the branch where
//! `F(z) > 0`. No root is taken: `g` is linear in `(a, b)`, `F(z)` and `Δ` are quadratic.
//!
//! **Beside a ruling** the same signs are read a step along: the first derivative about the axis
//! that is not zero. `d/dθ` turns `a` into `−E₂b` and `b` into `E₁a`, up to one positive factor. A
//! linear form in the cosine and the sine is zero where it and its first two derivatives are, and
//! a quadratic one where it and its first four are.

use super::chart::NEAR_WORK_BITS;
use super::{Frame, Pair, Q, Ruling, rat_leaf};
use crate::quad::Toward;
use crate::{HpBounded, NumDef, Orient, Rat};
use core::cmp::Ordering;
use num_bigint::BigInt;
use num_traits::Zero;

/// A polynomial in the place `(a, b)` of a ruling: the coefficients of `1, a, b, a², ab, b²`.
#[derive(Clone, Debug)]
pub(super) struct Conic(pub(super) [Q; 6]);

impl Conic {
    /// `Σ g(i, j)·xᵢxⱼ` at `x = (1, a, b)`, for `g` symmetric.
    fn symmetric(g: impl Fn(usize, usize) -> Q) -> Conic {
        let two = Q::from_integer(BigInt::from(2));
        Conic([
            g(0, 0),
            &two * g(0, 1),
            &two * g(0, 2),
            g(1, 1),
            &two * g(1, 2),
            g(2, 2),
        ])
    }

    pub(super) fn linear(g: impl Fn(usize) -> Q) -> Conic {
        Conic([g(0), g(1), g(2), Q::zero(), Q::zero(), Q::zero()])
    }

    pub(super) fn at(&self, ruling: &Ruling) -> NumDef {
        let [one, a, b, aa, ab, bb] = &self.0;
        let (x, y) = (ruling.a(), ruling.b());
        let over_a = rat_leaf(a).add(&rat_leaf(aa).mul(x));
        let over_b = rat_leaf(b)
            .add(&rat_leaf(ab).mul(x))
            .add(&rat_leaf(bb).mul(y));
        rat_leaf(one).add(&over_a.mul(x)).add(&over_b.mul(y))
    }

    /// The sign the ruling's reading gives, where it gives one.
    pub(super) fn read(&self, ruling: &Ruling) -> Option<Orient> {
        let bits = NEAR_WORK_BITS;
        let [x, y] = ruling.near()?;
        let whole = |n: &BigInt| HpBounded::of_bigint(n, bits);
        let leaf = |k: usize| whole(self.0[k].numer()).div_exact(&whole(self.0[k].denom()), bits);
        let over_a = leaf(1)?.add(&leaf(3)?.mul(x, bits), bits);
        let over_b = leaf(2)?
            .add(&leaf(4)?.mul(x, bits), bits)
            .add(&leaf(5)?.mul(y, bits), bits);
        leaf(0)?
            .add(&over_a.mul(x, bits), bits)
            .add(&over_b.mul(y, bits), bits)
            .sign()
            .map(Orient::from_positive)
    }

    /// The derivative about the axis, times `√(E₁E₂)`.
    pub(super) fn turned(&self, frame: &Frame) -> Conic {
        let [_, a, b, aa, ab, bb] = &self.0;
        let (ee1, ee2) = (&frame.ee1, &frame.ee2);
        let two = Q::from_integer(BigInt::from(2));
        Conic([
            Q::zero(),
            b * ee1,
            -a * ee2,
            ab * ee1,
            two * (bb * ee1 - aa * ee2),
            -ab * ee2,
        ])
    }

    /// The sign on the ruling, or just past it or just before. Beside a ruling, zero says the
    /// polynomial is zero on every ruling.
    fn sign(&self, frame: &Frame, ruling: &Ruling, toward: Toward) -> Orient {
        let mut form = self.clone();
        // An odd derivative has the other sign before the ruling.
        let mut other_way = false;
        for _ in 0..=4 {
            let sign = form.read(ruling).unwrap_or_else(|| form.at(ruling).sign());
            if sign != Orient::Zero || toward == Toward::At {
                return if other_way { -sign } else { sign };
            }
            form = form.turned(frame);
            if form.0.iter().all(Q::is_zero) {
                break;
            }
            other_way ^= toward == Toward::Before;
        }
        Orient::Zero
    }
}

/// A height against the upper crossing or the lower, by its side of the middle of the two and the
/// sign of the form there: a height on the other side of the middle is on that side of the branch;
/// on the branch's own side, or on the middle — which is not outside — it is beyond the branch where
/// it is outside the second cylinder, and short of it inside.
fn beside(upper: bool, from_middle: Orient, form: impl FnOnce() -> Orient) -> Ordering {
    if from_middle == -Orient::from_positive(upper) {
        return from_middle.into();
    }
    let side = form();
    if upper { side } else { -side }.into()
}

impl Pair {
    /// `q₀`: the form at height zero.
    pub(super) fn at_zero(&self) -> Conic {
        Conic::symmetric(|i, j| self.form[i][j].clone())
    }

    /// `F` on a plane across the axis stated over the frame, times `p₃²`: `z` from the plane turns
    /// each basis vector into `p₃·vᵢ − pᵢ·m`.
    pub(super) fn on_plane(&self, p: &[Q; 4]) -> Conic {
        let f = &self.form;
        Conic::symmetric(|i, j| {
            &p[3] * (&p[3] * &f[i][j] - &p[i] * &f[3][j] - &p[j] * &f[i][3])
                + &p[i] * &p[j] * &f[3][3]
        })
    }

    /// `Δ`: positive where the ruling cuts the second cylinder twice, zero where it touches it —
    /// and everywhere where the axes are parallel.
    fn discriminant(&self) -> Conic {
        let f = &self.form;
        Conic::symmetric(|i, j| &f[3][i] * &f[3][j] - &f[3][3] * &f[i][j])
    }

    /// **Is the section `plane` cuts on the first cylinder above a crossing of the second, on the
    /// ruling `at` or just beside it** — the upper crossing or the lower, `toward` as
    /// [`crate::quad::section_height_order`] has it. `Equal` on the ruling is one point, and beside
    /// it a plane that holds that crossing's curve.
    ///
    /// `None` where there is no height to compare: the plane runs along the axis, the axes are
    /// parallel, or the rulings there do not reach the second cylinder. A ruling that touches has
    /// one crossing, which is both. Exact and total.
    pub fn section_beside_branch(
        &self,
        plane: &[Rat; 4],
        upper: bool,
        at: &Ruling,
        toward: Toward,
    ) -> Option<Ordering> {
        let p = self.frame.plane(plane);
        let q2 = &self.form[3][3];
        if p[3].is_zero() || q2.is_zero() {
            return None;
        }
        let sign = |form: &Conic| form.sign(&self.frame, at, toward);
        match sign(&self.discriminant()) {
            Orient::Positive => {}
            Orient::Zero if toward == Toward::At => {}
            Orient::Zero | Orient::Negative => return None,
        }
        let steep = q2 / &p[3];
        let from_middle = sign(&Conic::linear(|i| &self.form[3][i] - &steep * &p[i]));
        Some(beside(upper, from_middle, || sign(&self.on_plane(&p))))
    }

    /// **Is the height `z` on the ruling `at` above the upper crossing there, or the lower** —
    /// [`Pair::section_beside_branch`] for a height that is stated. `None` where the axes are
    /// parallel or the ruling does not reach the second cylinder. Exact, and no root is taken.
    pub fn height_beside_branch(&self, z: &NumDef, upper: bool, at: &Ruling) -> Option<Ordering> {
        let q2 = &self.form[3][3];
        if q2.is_zero() || self.discriminant().sign(&self.frame, at, Toward::At) == Orient::Negative
        {
            return None;
        }
        Some(beside(upper, self.steepness(at, z).sign(), || {
            let half = self.row(3, at);
            let over = half.add(&half).add(&rat_leaf(q2).mul(z));
            self.at_zero().at(at).add(&over.mul(z)).sign()
        }))
    }

    /// The height of the upper crossing or the lower on the ruling, along the first axis from its
    /// origin in lengths of its stated direction. `None` where there is none: the ruling does not
    /// reach the second cylinder, or is parallel to its axis. A ruling that touches has one
    /// crossing, which is both.
    pub fn height_on(&self, upper: bool, at: &Ruling) -> Option<NumDef> {
        let mut heights = self.heights(at)?.into_iter();
        if upper {
            heights.next_back()
        } else {
            heights.next()
        }
    }

    /// **The height of one crossing against another's, on one ruling**: this pair's upper or lower
    /// crossing and `other`'s, the two over one first cylinder as stated. Exact.
    ///
    /// `None` where either has no height there ([`Pair::height_on`]).
    ///
    /// Over a ruling between two events each height is one radical, and their sign costs less than
    /// reading the ruling does. Over an event's own ruling, whose numbers are radicals, the heights
    /// are nested; the comparison is the same.
    pub fn branch_beside_branch(
        &self,
        upper: bool,
        other: &Pair,
        other_upper: bool,
        at: &Ruling,
    ) -> Option<Ordering> {
        debug_assert!(
            self.frame == other.frame,
            "two pairs over one first cylinder"
        );
        let height = self.height_on(upper, at)?;
        Some(height.cmp_value(&other.height_on(other_upper, at)?))
    }
}
