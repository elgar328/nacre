//! **What two cylinders share**: its points on a plane ([`plane_cylinder_pair`]), and the curve
//! itself ([`pair_curve`]) — each point stated exactly, in one order.
//!
//! The order is the first cylinder's chart order: the angle about its axis, the seam first, and
//! at one angle the height along its stated axis direction. Nothing here asks how the two axes
//! lie to each other.
//!
//! **The frame.** With the first cylinder's origin `O`, axis `m`, `e₁` the part of its `ref_dir`
//! across the axis and `e₂ = m × e₁`, a point is `O + a·e₁ + b·e₂ + z·m` and the cylinder is
//! `E₁a² + E₂b² = r²` (`Eᵢ = |eᵢ|²`). The second cylinder is one quadratic form in `(1, a, b, z)`.
//! All of it is in the numbers the cylinders are stated in ([`Frame`], [`Pair`]): rationals, or
//! numbers that may hold an angle ([`Num`]). Points and heights take roots, and are [`NumDef`]s.
//!
//! **Heights on one ruling.** [`Pair::section_beside_branch`] and [`Pair::branch_beside_branch`]
//! say which of two curves of the first cylinder is higher on a ruling, or just beside it.
//!
//! **Two statements.** The answers are read on the first cylinder as stated. [`chart_ranks`] and
//! [`restate()`] say which point and which piece is which where the two are exchanged or stated
//! another way.
//!
//! **The pair without a plane.** [`pair_curve`] reads what the two share by
//! themselves: the rulings of parallel axes, or a curve as its smooth pieces and the points
//! that are its vertices, in the same chart order. [`PairCurve::place`] says where on a piece a
//! point is, and [`PairCurve::stretch`] what the piece runs through between two; [`Pair::runs`]
//! which way a piece runs against the two cylinders' outsides.
//!
//! **Three cylinders.** [`triple_points`] is what a third shares with the two.

mod chart;
mod curve;
mod height;
mod place;
mod plane;
mod restate;
mod triple;

pub(crate) use chart::Rulings;
pub use chart::{Frame, Ruling};
pub use curve::{
    AnchorAt, Arc, ArcEnd, Branch, CurvePoint, PairCurve, Piece, PieceEnds, PointKind, pair_curve,
};
pub use place::{PiecePlace, PlaceKind, Stretch};
pub use plane::{PairMeet, plane_cylinder_pair};
pub(crate) use plane::{plane_cylinder_pair_recalled, plane_cylinder_pair_uncached};
pub use restate::{Restated, chart_ranks, exchanged, restate};
pub use triple::triple_points;

use height::Conic;

use crate::scalar::{Field, Q};
use crate::{Cylinder, Num, NumDef, Orient, Rat};

type V3<N> = [Q<N>; 3];

#[inline]
fn q<N: Num>(x: N) -> Q<N> {
    Q::of(&x)
}

#[inline]
fn as_def<N: Num>(x: &Q<N>) -> NumDef {
    x.0.stated()
}

fn dot<N: Num>(a: &V3<N>, b: &V3<N>) -> Q<N> {
    &a[0] * &b[0] + &a[1] * &b[1] + &a[2] * &b[2]
}

fn cross<N: Num>(a: &V3<N>, b: &V3<N>) -> V3<N> {
    [
        &a[1] * &b[2] - &a[2] * &b[1],
        &a[2] * &b[0] - &a[0] * &b[2],
        &a[0] * &b[1] - &a[1] * &b[0],
    ]
}

/// `s·u − t·v`.
fn comb<N: Num>(s: &Q<N>, u: &V3<N>, t: &Q<N>, v: &V3<N>) -> V3<N> {
    core::array::from_fn(|k| s * &u[k] - t * &v[k])
}

/// `Σ p[i]·xⁱ` at a stated `x`.
fn at<N: Num>(p: &[Q<N>], x: &NumDef) -> NumDef {
    let mut coeffs = p.iter().rev();
    let Some(top) = coeffs.next() else {
        return as_def(&Q::<N>::zero());
    };
    coeffs.fold(as_def(top), |acc, c| acc.mul(x).add(&as_def(c)))
}

fn poly_mul<N: Num>(a: &[Q<N>], b: &[Q<N>]) -> Vec<Q<N>> {
    let mut out = vec![Q::zero(); (a.len() + b.len()).saturating_sub(1)];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] = &out[i + j] + x * y;
        }
    }
    out
}

/// `s·a + t·b`.
fn poly_comb<N: Num>(s: &Q<N>, a: &[Q<N>], t: &Q<N>, b: &[Q<N>]) -> Vec<Q<N>> {
    (0..a.len().max(b.len()))
        .map(|k| {
            let term = |c: &Q<N>, p: &[Q<N>]| p.get(k).map_or_else(Q::zero, |x| c * x);
            term(s, a) + term(t, b)
        })
        .collect()
}

/// **Two cylinders in the frame of the first**: the module doc's frame, and the second cylinder
/// as one form over it. A plane's conic, a ruling's heights and the height where a ruling
/// touches are readings of that form.
#[derive(Clone, Debug)]
pub struct Pair<N: Num = Rat> {
    frame: Frame<N>,
    /// The first origin from the second, and the second axis.
    w0: V3<N>,
    mb: V3<N>,
    /// The second squared radius.
    rb2: Q<N>,
    /// Symmetric: `Σ form[i][j]·xᵢxⱼ` at `x = (1, a, b, z)` is `|w|²|m′|² − (w·m′)² − r′²|m′|²`
    /// for the point's offset `w` from the second origin and the second axis `m′` — zero on the
    /// second cylinder. `form[3][3] = |m × m′|²`, zero exactly where the axes are parallel, and
    /// the rest of its row is zero with it.
    form: [[Q<N>; 4]; 4],
}

impl<N: Num> Pair<N> {
    /// The frame of the first cylinder.
    pub fn frame(&self) -> &Frame<N> {
        &self.frame
    }

    /// The point of the upper crossing or the lower on the ruling ([`Pair::height_on`]).
    pub fn point_on(&self, upper: bool, at: &Ruling) -> Option<[NumDef; 3]> {
        Some(self.frame.point(at, &self.height_on(upper, at)?))
    }

    pub fn new(c0: &Cylinder<N>, c1: &Cylinder<N>) -> Pair<N> {
        let frame = Frame::new(c0);
        let w0 = comb(&Q::one(), &frame.o, &Q::one(), &c1.origin().map(q));
        let mb = c1.dir().map(q);
        let mbmb = dot(&mb, &mb);
        let basis = [&w0, &frame.e1, &frame.e2, &frame.m];
        let along = basis.map(|v| dot(v, &mb));
        let mut form = [(); 4].map(|()| [(); 4].map(|()| Q::zero()));
        for i in 0..4 {
            for j in i..4 {
                form[i][j] = &mbmb * dot(basis[i], basis[j]) - &along[i] * &along[j];
                form[j][i] = form[i][j].clone();
            }
        }
        let rb2 = Q(c1.squared_radius().clone());
        form[0][0] = &form[0][0] - &rb2 * &mbmb;
        Pair {
            frame,
            w0,
            mb,
            rb2,
            form,
        }
    }

    /// `form[i]` against `(1, a, b, 0)`.
    fn row(&self, i: usize, at: &Ruling) -> NumDef {
        as_def(&self.form[i][0])
            .add(&as_def(&self.form[i][1]).mul(at.a()))
            .add(&as_def(&self.form[i][2]).mul(at.b()))
    }

    /// **The heights at which a ruling meets the second cylinder**, ascending:
    /// the roots of the form as a quadratic in `z`. `None` where the whole ruling lies in it,
    /// which parallel axes alone allow.
    fn heights(&self, at: &Ruling) -> Option<Vec<NumDef>> {
        let q0 = self.at_zero().at(at);
        let q2 = &self.form[3][3];
        if q2.is_zero() {
            // The coefficient of `z` is zero with it: the ruling is in the cylinder or clear of it.
            return (q0.sign() != Orient::Zero).then(Vec::new);
        }
        let half = self.row(3, at);
        Some(NumDef::real_roots(&[q0, half.add(&half), as_def(q2)]))
    }

    /// `(q₁/2) + q₂·z`, half the derivative of the form along the ruling: at a height of the second
    /// cylinder, positive at the upper of the two and negative at the lower.
    fn steepness(&self, at: &Ruling, z: &NumDef) -> NumDef {
        self.row(3, at).add(&as_def(&self.form[3][3]).mul(z))
    }

    /// `L = u·(m × m′)` for the ruling's foot `u` from the second origin ([`PairCurve`]).
    fn offset(&self) -> Conic<N> {
        let c = cross(&self.frame.m, &self.mb);
        let along = [&self.w0, &self.frame.e1, &self.frame.e2].map(|v| dot(v, &c));
        Conic::linear(|i| along[i].clone())
    }

    /// The height midway between the two of [`Pair::heights`]: the height of a ruling that
    /// touches, where the two are one. Nothing is decided here — the caller knows it touches.
    /// The axes are not parallel.
    fn middle(&self, at: &Ruling) -> NumDef {
        self.row(3, at).mul(&as_def(&-self.form[3][3].recip()))
    }
}

#[cfg(test)]
#[path = "../tests/cylinder_pair/mod.rs"]
mod tests;
