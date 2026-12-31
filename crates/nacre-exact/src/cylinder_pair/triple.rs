//! The points three cylinders share ([`triple_points`]).
//!
//! **One number carries them.** Over the first cylinder's frame each of the other two is a
//! quadratic in the height, `p₂z² + p₁(a, b)z + p₀(a, b)`, and a ruling carries a shared point
//! only where the two have a root in common: where their resultant is zero. On the first cylinder
//! `a² = (r² − E₂b²)/E₁`, so every polynomial in `(a, b)` is `u(b) + a·v(b)`, and the resultant is
//! zero only where its norm `u² − a²v²` is — a polynomial in `b` alone, of degree eight at most.
//! Its real roots are the candidates, and none is missed.
//!
//! **At a root `b`.** Where `v ≠ 0` the ruling is `a = −u/v`, and it is one of the cylinder: the
//! norm says so. Where `v = 0`, `u` is too, and both `a = ±√(a²)` are — or neither, `b` past the
//! cylinder.
//!
//! **The height.** `p₂·r − r₂·p` is linear in `z` and zero at a common root: its zero is the
//! height. Where it is zero whole, the two quadratics have the same roots — or one of them has no
//! `z` in it, a cylinder along the first that holds the ruling — and every root of the one that
//! has `z` is a point.

use super::{Frame, Pair, Q, Ruling, as_def, at, poly_comb, poly_mul};
use crate::{Cylinder, Num, NumDef, Orient};

/// A polynomial on the first cylinder: `u(b) + a·v(b)`.
struct OnCylinder<N: Num>([Vec<Q<N>>; 2]);

impl<N: Num> OnCylinder<N> {
    /// `s·x + t·y`.
    fn comb(s: &Q<N>, x: &Self, t: &Q<N>, y: &Self) -> Self {
        OnCylinder([0, 1].map(|i| poly_comb(s, &x.0[i], t, &y.0[i])))
    }

    /// `x·y`, for `a2` the polynomial `a²` is.
    fn mul(&self, other: &Self, a2: &[Q<N>]) -> Self {
        let ([u, v], [x, y]) = (&self.0, &other.0);
        let sum = |p: &[Q<N>], q: &[Q<N>]| poly_comb(&Q::one(), p, &Q::one(), q);
        OnCylinder([
            sum(&poly_mul(u, x), &poly_mul(&poly_mul(v, y), a2)),
            sum(&poly_mul(u, y), &poly_mul(v, x)),
        ])
    }

    fn at(&self, ruling: &Ruling) -> NumDef {
        let [u, v] = &self.0;
        at(u, ruling.b()).add(&at(v, ruling.b()).mul(ruling.a()))
    }
}

/// The second cylinder of `pair` as a quadratic in the height over the first: the coefficients of
/// `1` and `z`, and of `z²`, which is a number.
fn quadratic<N: Num>(pair: &Pair<N>, a2: &[Q<N>]) -> ([OnCylinder<N>; 2], Q<N>) {
    let m = &pair.form;
    let two = Q::one() + Q::one();
    let constant = [m[0][0].clone(), &two * &m[0][2], m[2][2].clone()];
    (
        [
            OnCylinder([
                poly_comb(&Q::one(), &constant, &m[1][1], a2),
                vec![&two * &m[0][1], &two * &m[1][2]],
            ]),
            OnCylinder([
                vec![&two * &m[3][0], &two * &m[3][2]],
                vec![&two * &m[3][1]],
            ]),
        ],
        m[3][3].clone(),
    )
}

/// **The points the three cylinders share**, each once, in no order anything reads. Exact; the
/// arithmetic is unbounded.
///
/// `None` where there is no list to give: the axes are parallel, and what the three share is whole
/// rulings, if anything. Three surfaces whose axes are not all parallel share no curve: a line would
/// run along every axis; an ellipse is on two cylinders at most; and where the curve of two is of
/// degree four, the quadrics through it are the combinations of the two, no third a cylinder.
pub fn triple_points<N: Num>(
    c0: &Cylinder<N>,
    c1: &Cylinder<N>,
    c2: &Cylinder<N>,
) -> Option<Vec<[NumDef; 3]>> {
    let pairs = [Pair::new(c0, c1), Pair::new(c0, c2)];
    let frame: &Frame<N> = &pairs[0].frame;
    let a2 = [
        &frame.r2 / &frame.ee1,
        Q::zero(),
        -(&frame.ee2 / &frame.ee1),
    ];
    let [([p0, p1], p2), ([r0, r1], r2)] = [&pairs[0], &pairs[1]].map(|p| quadratic(p, &a2));
    if p2.is_zero() && r2.is_zero() {
        return None;
    }
    let less = -Q::one();
    // `p₂·r − r₂·p = l₀ + l₁z`, and the resultant `l₀² − l₁(p₁r₀ − r₁p₀)`.
    let l0 = OnCylinder::comb(&p2, &r0, &-&r2, &p0);
    let l1 = OnCylinder::comb(&p2, &r1, &-&r2, &p1);
    let across = OnCylinder::comb(&Q::one(), &p1.mul(&r0, &a2), &less, &r1.mul(&p0, &a2));
    let common = OnCylinder::comb(&Q::one(), &l0.mul(&l0, &a2), &less, &l1.mul(&across, &a2));
    let [u, v] = &common.0;
    let norm = poly_comb(
        &Q::one(),
        &poly_mul(u, u),
        &less,
        &poly_mul(&poly_mul(v, v), &a2),
    );
    if norm.iter().all(Q::is_zero) {
        return None;
    }
    let with_z = if p2.is_zero() { &pairs[1] } else { &pairs[0] };
    let stated: Vec<NumDef> = norm.iter().map(as_def).collect();
    let mut out = Vec::new();
    for b in NumDef::real_roots(&stated) {
        let rulings = match at(u, &b).neg().div(&at(v, &b)) {
            Some(a) => vec![a],
            None => match at(&a2, &b).sqrt() {
                None => continue,
                Some(a) if a.sign() == Orient::Zero => vec![a],
                Some(a) => vec![a.neg(), a],
            },
        };
        for a in rulings {
            let ruling = Ruling::new(a, b.clone());
            let heights = match l0.at(&ruling).neg().div(&l1.at(&ruling)) {
                Some(z) => vec![z],
                None => with_z.heights(&ruling).unwrap_or_default(),
            };
            out.extend(heights.iter().map(|z| frame.point(&ruling, z)));
        }
    }
    Some(out)
}
