//! **The points a plane and two cylinders share**, each stated exactly, in one order.
//!
//! The order is the first cylinder's chart order: the angle about its axis, the seam first, and
//! at one angle the height along its stated axis direction. Nothing here asks how the two axes
//! lie to each other.
//!
//! **The frame.** With the first cylinder's origin `O`, axis `m`, `e₁` the part of its `ref_dir`
//! across the axis and `e₂ = m × e₁`, a point is `O + a·e₁ + b·e₂ + z·m` and the cylinder is
//! `E₁a² + E₂b² = r²` (`Eᵢ = |eᵢ|²`). All of it is rational.
//!
//! **One coordinate carries the order.** The second cylinder, with `z` taken from the plane, is
//! a conic `G(a, b) = g₂b² + g₁(a)·b + g₀(a)`; where the plane runs along the axis and has no `z`
//! to give, `G` is the plane itself. On the first cylinder `b² = −c/E₂` with `c = E₁a² − r²`, so
//! `G = 0` reads `h + E₂g₁·b = 0` for `h = E₂g₀ − g₂c`, and a shared point's `a` is a root of
//! `R(a) = h² + g₁²·c·E₂`, of degree four at most. Its distinct real roots, ascending, are the
//! candidates; each is one stated number, and `b` and `z` are expressions over it.
//!
//! **At a root `a`.** `−c/E₂` negative: no point, the root is off the cylinder. Zero: `b = 0`,
//! the seam (`a > 0`) or the ruling opposite it. Positive: `b = −h/(E₂g₁)` where `g₁(a) ≠ 0`,
//! and both `b = ±√(−c/E₂)` where it is zero — the one place a root sits under `b`, and there
//! `a` is a root of a polynomial of degree two at most.
//!
//! **The order.** The seam; the half `b > 0` by `a` descending; the opposite ruling; the half
//! `b < 0` by `a` ascending. Two roots are never compared: their index is their order.
//!
//! **The height.** A plane across the axis gives `z` from `(a, b)`. A plane along it holds the
//! whole ruling at `(a, b)`, and the second cylinder cuts that ruling in the roots of a quadratic
//! in `z`, the lower first.
//!
//! **No point to name.** `R` zero as a polynomial: the plane holds a whole curve of the pair. A
//! ruling the plane holds lying whole in the second cylinder — which parallel axes alone allow.

use crate::{BigRat, CylinderRat, NumDef, Orient, Rat};
use num_bigint::BigInt;
use num_traits::{One, Zero};

/// What a plane and two cylinders have in common.
#[derive(Clone, Debug)]
pub enum PairMeet {
    /// The points, in the chart order of the first cylinder.
    Points(Vec<[NumDef; 3]>),
    /// The plane holds a whole curve of the pair: there is no point to name.
    Curve,
}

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

/// `u·x` for a rational `u` and a stated `x`.
fn dot_stated(u: &V3, x: &[NumDef; 3]) -> NumDef {
    rat_leaf(&u[0])
        .mul(&x[0])
        .add(&rat_leaf(&u[1]).mul(&x[1]))
        .add(&rat_leaf(&u[2]).mul(&x[2]))
}

/// Where about the first cylinder's axis a point is: the keys of the chart order.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Sector {
    Seam,
    Upper,
    Opposite,
    Lower,
}

/// **The points `plane`, `c0` and `c1` share, in `c0`'s chart order** — the angle about its axis,
/// the seam first, and at one angle the height along its stated axis direction.
///
/// `plane` is `[n, d]` for `n·x + d = 0`, `n` not zero. Coordinates are in the frame the three
/// are stated in. Exact and total: the arithmetic is unbounded, and every branch is a sign the
/// number machine decides.
pub fn plane_cylinder_pair(plane: &[Rat; 4], c0: &CylinderRat, c1: &CylinderRat) -> PairMeet {
    let (o, m, f) = (c0.origin().map(q), c0.dir().map(q), c0.ref_dir().map(q));
    let e1 = comb(&dot(&m, &m), &f, &dot(&f, &m), &m);
    let e2 = cross(&m, &e1);
    let (ee1, ee2) = (dot(&e1, &e1), dot(&e2, &e2));
    let n: V3 = [q(plane[0]), q(plane[1]), q(plane[2])];
    // The plane over the frame: `p₀ + p₁a + p₂b + p₃z = 0`.
    let (p0, p1, p2, p3) = (
        dot(&n, &o) + q(plane[3]),
        dot(&n, &e1),
        dot(&n, &e2),
        dot(&n, &m),
    );
    // The second cylinder as a form: `β(w, w) = r²|m′|²` for `w` from its origin, where
    // `β(u, v) = |m′|²(u·v) − (u·m′)(v·m′)`.
    let (mb, w0) = (
        c1.dir().map(q),
        comb(&Q::one(), &o, &Q::one(), &c1.origin().map(q)),
    );
    let mbmb = dot(&mb, &mb);
    let beta = |u: &V3, v: &V3| &mbmb * dot(u, v) - dot(u, &mb) * dot(v, &mb);
    let k = &c1.r2().0 * &mbmb;

    let two = Q::from_integer(BigInt::from(2));
    // `c = E₁a² − r²`.
    let c = [-c0.r2().0.clone(), Q::zero(), ee1.clone()];
    let across = !p3.is_zero();
    let (g2, g1, g0) = if across {
        // `z` from the plane turns each frame vector into `p₃·u − p·m`: the conic times `p₃²`.
        let (s0, s1, s2) = (
            comb(&p3, &w0, &p0, &m),
            comb(&p3, &e1, &p1, &m),
            comb(&p3, &e2, &p2, &m),
        );
        (
            beta(&s2, &s2),
            vec![&two * beta(&s2, &s0), &two * beta(&s1, &s2)],
            vec![
                beta(&s0, &s0) - &k * &p3 * &p3,
                &two * beta(&s1, &s0),
                beta(&s1, &s1),
            ],
        )
    } else {
        (Q::zero(), vec![p2.clone()], vec![p0.clone(), p1.clone()])
    };
    // `h = E₂g₀ − g₂c`, and `R = h² + g₁²·c·E₂`.
    let h = poly_comb(&ee2, &g0, &-g2, &c);
    let r = poly_comb(
        &Q::one(),
        &poly_mul(&h, &h),
        &ee2,
        &poly_mul(&poly_mul(&g1, &g1), &c),
    );
    if r.iter().all(Q::is_zero) {
        return PairMeet::Curve;
    }
    let stated: Vec<NumDef> = r.iter().map(rat_leaf).collect();
    let roots = NumDef::real_roots(&stated);

    // The points of the first cylinder on the conic, as `(a, b)`, keyed by the chart order.
    let (zero, inv_ee2) = (rat_leaf(&Q::zero()), rat_leaf(&ee2.recip()));
    let mut on_rim: Vec<((Sector, usize), NumDef, NumDef)> = Vec::new();
    for (j, a) in roots.iter().enumerate() {
        // `b² = −c/E₂`: a root that makes it negative is off the cylinder.
        let Some(root) = at(&c, a).neg().mul(&inv_ee2).sqrt() else {
            continue;
        };
        if root.sign() == Orient::Zero {
            let sector = if a.sign() == Orient::Positive {
                Sector::Seam
            } else {
                Sector::Opposite
            };
            on_rim.push(((sector, j), a.clone(), zero.clone()));
            continue;
        }
        // The quotient is refused exactly where `g₁` is zero at this root, and there the conic
        // holds both points of the cylinder over `a`.
        match at(&h, a).neg().div(&at(&g1, a).mul(&rat_leaf(&ee2))) {
            Some(b) if b.sign() == Orient::Negative => {
                on_rim.push(((Sector::Lower, j), a.clone(), b));
            }
            // Descending in `a`.
            Some(b) => on_rim.push(((Sector::Upper, usize::MAX - j), a.clone(), b)),
            None => {
                on_rim.push(((Sector::Upper, usize::MAX - j), a.clone(), root.clone()));
                on_rim.push(((Sector::Lower, j), a.clone(), root.neg()));
            }
        }
    }
    on_rim.sort_by_key(|(key, ..)| *key);

    let world = |a: &NumDef, b: &NumDef, z: &NumDef| -> [NumDef; 3] {
        core::array::from_fn(|i| {
            rat_leaf(&o[i])
                .add(&rat_leaf(&e1[i]).mul(a))
                .add(&rat_leaf(&e2[i]).mul(b))
                .add(&rat_leaf(&m[i]).mul(z))
        })
    };
    let mut points = Vec::new();
    if across {
        let inv = rat_leaf(&(-p3.recip()));
        for (_, a, b) in &on_rim {
            let z = rat_leaf(&p0)
                .add(&rat_leaf(&p1).mul(a))
                .add(&rat_leaf(&p2).mul(b))
                .mul(&inv);
            points.push(world(a, b, &z));
        }
        return PairMeet::Points(points);
    }
    // The plane holds the ruling at `(a, b)`; the second cylinder over it is
    // `q₂z² + q₁z + q₀` with `q₂ = β(m, m)`, `q₁ = 2β(m, u)`, `q₀ = β(u, u) − r²|m′|²` for the
    // ruling's foot `u = w₀ + a·e₁ + b·e₂`.
    let q2 = beta(&m, &m);
    let lin = comb(&mbmb, &m, &dot(&m, &mb), &mb);
    for (_, a, b) in &on_rim {
        let u: [NumDef; 3] = core::array::from_fn(|i| {
            rat_leaf(&w0[i])
                .add(&rat_leaf(&e1[i]).mul(a))
                .add(&rat_leaf(&e2[i]).mul(b))
        });
        let (uu, um) = (
            u[0].mul(&u[0]).add(&u[1].mul(&u[1])).add(&u[2].mul(&u[2])),
            dot_stated(&mb, &u),
        );
        let q0 = rat_leaf(&mbmb)
            .mul(&uu)
            .sub(&um.mul(&um))
            .sub(&rat_leaf(&k));
        if q2.is_zero() {
            // Parallel axes: `q₁` is zero with `q₂`, and the ruling is in the second cylinder or
            // clear of it.
            if q0.sign() == Orient::Zero {
                return PairMeet::Curve;
            }
            continue;
        }
        let q1 = rat_leaf(&two).mul(&dot_stated(&lin, &u));
        let disc = q1
            .mul(&q1)
            .sub(&rat_leaf(&(Q::from_integer(BigInt::from(4)) * &q2)).mul(&q0));
        let Some(root) = disc.sqrt() else {
            continue;
        };
        // `q₂ > 0`, so the lower root takes the minus.
        let half = rat_leaf(&(&two * &q2).recip());
        if root.sign() == Orient::Zero {
            points.push(world(a, b, &q1.neg().mul(&half)));
        } else {
            points.push(world(a, b, &q1.neg().sub(&root).mul(&half)));
            points.push(world(a, b, &q1.neg().add(&root).mul(&half)));
        }
    }
    PairMeet::Points(points)
}

#[cfg(test)]
#[path = "tests/cylinder_pair.rs"]
mod tests;
