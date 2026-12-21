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
//! All of it is rational ([`Pair`]).
//!
//! **The pair without a plane.** [`pair_curve`] reads what the two share by
//! themselves: the rulings of parallel axes, or a curve as its smooth pieces and the points
//! that are its vertices, in the same chart order.

mod chart;
mod curve;
mod plane;

pub use chart::Ruling;
pub use curve::{
    AnchorAt, Arc, ArcEnd, Branch, CurvePoint, PairCurve, Piece, PieceEnds, PointKind, pair_curve,
};
pub use plane::{PairMeet, plane_cylinder_pair};

use crate::{BigRat, CylinderRat, NumDef, Orient, Rat};
use num_bigint::BigInt;
use num_traits::{One, Zero};

type Q = num_rational::Ratio<BigInt>;
type V3 = [Q; 3];

fn q(r: Rat) -> Q {
    BigRat::from_rat(r).0
}

fn rat_leaf(x: &Q) -> NumDef {
    NumDef::rat(BigRat(x.clone()))
}

fn dot(a: &V3, b: &V3) -> Q {
    &a[0] * &b[0] + &a[1] * &b[1] + &a[2] * &b[2]
}

fn cross(a: &V3, b: &V3) -> V3 {
    [
        &a[1] * &b[2] - &a[2] * &b[1],
        &a[2] * &b[0] - &a[0] * &b[2],
        &a[0] * &b[1] - &a[1] * &b[0],
    ]
}

/// `s·u − t·v`.
fn comb(s: &Q, u: &V3, t: &Q, v: &V3) -> V3 {
    core::array::from_fn(|k| s * &u[k] - t * &v[k])
}

/// `Σ p[i]·xⁱ` at a stated `x`.
fn at(p: &[Q], x: &NumDef) -> NumDef {
    let mut coeffs = p.iter().rev();
    let Some(top) = coeffs.next() else {
        return rat_leaf(&Q::zero());
    };
    coeffs.fold(rat_leaf(top), |acc, c| acc.mul(x).add(&rat_leaf(c)))
}

fn poly_mul(a: &[Q], b: &[Q]) -> Vec<Q> {
    let mut out = vec![Q::zero(); (a.len() + b.len()).saturating_sub(1)];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] += x * y;
        }
    }
    out
}

/// `s·a + t·b`.
fn poly_comb(s: &Q, a: &[Q], t: &Q, b: &[Q]) -> Vec<Q> {
    (0..a.len().max(b.len()))
        .map(|k| {
            let term = |c: &Q, p: &[Q]| p.get(k).map_or_else(Q::zero, |x| c * x);
            term(s, a) + term(t, b)
        })
        .collect()
}

/// **Two cylinders in the frame of the first**: the module doc's frame, and the second cylinder
/// as one form over it. A plane's conic, a ruling's heights and the height where a ruling
/// touches are readings of that form.
struct Pair {
    o: V3,
    m: V3,
    e1: V3,
    e2: V3,
    /// `E₁` and `E₂`.
    ee1: Q,
    ee2: Q,
    /// The first cylinder's squared radius.
    r2: Q,
    /// The first origin from the second, and the second axis.
    w0: V3,
    mb: V3,
    /// Symmetric: `Σ form[i][j]·xᵢxⱼ` at `x = (1, a, b, z)` is `|w|²|m′|² − (w·m′)² − r′²|m′|²`
    /// for the point's offset `w` from the second origin and the second axis `m′` — zero on the
    /// second cylinder. `form[3][3] = |m × m′|²`, zero exactly where the axes are parallel, and
    /// the rest of its row is zero with it.
    form: [[Q; 4]; 4],
}

impl Pair {
    fn new(c0: &CylinderRat, c1: &CylinderRat) -> Pair {
        let (o, m, f) = (c0.origin().map(q), c0.dir().map(q), c0.ref_dir().map(q));
        let e1 = comb(&dot(&m, &m), &f, &dot(&f, &m), &m);
        let e2 = cross(&m, &e1);
        let w0 = comb(&Q::one(), &o, &Q::one(), &c1.origin().map(q));
        let mb = c1.dir().map(q);
        let mbmb = dot(&mb, &mb);
        let basis = [&w0, &e1, &e2, &m];
        let along = basis.map(|v| dot(v, &mb));
        let mut form: [[Q; 4]; 4] = Default::default();
        for i in 0..4 {
            for j in i..4 {
                form[i][j] = &mbmb * dot(basis[i], basis[j]) - &along[i] * &along[j];
                form[j][i] = form[i][j].clone();
            }
        }
        form[0][0] -= &c1.r2().0 * &mbmb;
        Pair {
            ee1: dot(&e1, &e1),
            ee2: dot(&e2, &e2),
            r2: c0.r2().0.clone(),
            o,
            m,
            e1,
            e2,
            w0,
            mb,
            form,
        }
    }

    /// The point `O + a·e₁ + b·e₂ + z·m`.
    fn point(&self, a: &NumDef, b: &NumDef, z: &NumDef) -> [NumDef; 3] {
        core::array::from_fn(|i| {
            rat_leaf(&self.o[i])
                .add(&rat_leaf(&self.e1[i]).mul(a))
                .add(&rat_leaf(&self.e2[i]).mul(b))
                .add(&rat_leaf(&self.m[i]).mul(z))
        })
    }

    /// `form[i]` against `(1, a, b, 0)`.
    fn row(&self, i: usize, a: &NumDef, b: &NumDef) -> NumDef {
        rat_leaf(&self.form[i][0])
            .add(&rat_leaf(&self.form[i][1]).mul(a))
            .add(&rat_leaf(&self.form[i][2]).mul(b))
    }

    /// **The heights at which the ruling through `(a, b)` meets the second cylinder**, ascending:
    /// the roots of the form as a quadratic in `z`. `None` where the whole ruling lies in it,
    /// which parallel axes alone allow.
    fn heights(&self, a: &NumDef, b: &NumDef) -> Option<Vec<NumDef>> {
        // The two halves of the form agree, so each cross term is stated once, doubled.
        let f = &self.form;
        let twice = |x: &Q| rat_leaf(&(x + x));
        let over_a = twice(&f[0][1]).add(&rat_leaf(&f[1][1]).mul(a));
        let over_b = twice(&f[0][2])
            .add(&twice(&f[1][2]).mul(a))
            .add(&rat_leaf(&f[2][2]).mul(b));
        let q0 = rat_leaf(&f[0][0]).add(&over_a.mul(a)).add(&over_b.mul(b));
        let q2 = &self.form[3][3];
        if q2.is_zero() {
            // The coefficient of `z` is zero with it: the ruling is in the cylinder or clear of it.
            return (q0.sign() != Orient::Zero).then(Vec::new);
        }
        let half = self.row(3, a, b);
        Some(NumDef::real_roots(&[q0, half.add(&half), rat_leaf(q2)]))
    }

    /// The height midway between the two of [`Pair::heights`]: the height of a ruling that
    /// touches, where the two are one. Nothing is decided here — the caller knows it touches.
    /// The axes are not parallel.
    fn middle(&self, a: &NumDef, b: &NumDef) -> NumDef {
        self.row(3, a, b).mul(&rat_leaf(&-self.form[3][3].recip()))
    }
}

#[cfg(test)]
#[path = "../tests/cylinder_pair/mod.rs"]
mod tests;
