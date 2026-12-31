//! The points a plane and two cylinders share ([`plane_cylinder_pair`]).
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
//! in `z` ([`Pair::heights`]), the lower first.
//!
//! **No point to name.** `R` zero as a polynomial: the plane holds a whole curve of the pair. A
//! ruling the plane holds lying whole in the second cylinder — which parallel axes alone allow.

use super::{Pair, Q, Ruling, as_def, at, poly_comb, poly_mul};
use crate::memo::{Memo, recall};
use crate::quad::{SeamClass, seam_class};
use crate::{Cylinder, CylinderRat, Num, NumDef, Orient, Rat};
use std::cell::RefCell;

/// What a plane and two cylinders have in common.
#[derive(Clone, Debug)]
pub enum PairMeet {
    /// The points, in the chart order of the first cylinder.
    Points(Vec<[NumDef; 3]>),
    /// The plane holds a whole curve of the pair: there is no point to name.
    Curve,
}

/// **The points `plane`, `c0` and `c1` share, in `c0`'s chart order** — the angle about its axis,
/// the seam first, and at one angle the height along its stated axis direction.
///
/// `plane` is `[n, d]` for `n·x + d = 0`, `n` not zero. Coordinates are in the frame the three
/// are stated in. Exact and total: the arithmetic is unbounded, and every branch is a sign the
/// number machine decides.
pub fn plane_cylinder_pair<N: Num>(plane: &[N; 4], c0: &Cylinder<N>, c1: &Cylinder<N>) -> PairMeet {
    N::plane_cylinder_pair(plane, c0, c1)
}

pub(crate) fn plane_cylinder_pair_recalled(
    plane: &[Rat; 4],
    c0: &CylinderRat,
    c1: &CylinderRat,
) -> PairMeet {
    type Question = ([Rat; 4], [CylinderRat; 2]);
    thread_local! {
        static MEETS: RefCell<Memo<Question, PairMeet>> = RefCell::default();
    }
    let question = (*plane, [c0.clone(), c1.clone()]);
    recall(&MEETS, question, |(plane, [c0, c1])| {
        plane_cylinder_pair_uncached(plane, c0, c1)
    })
}

pub(crate) fn plane_cylinder_pair_uncached<N: Num>(
    plane: &[N; 4],
    c0: &Cylinder<N>,
    c1: &Cylinder<N>,
) -> PairMeet {
    let pair = Pair::new(c0, c1);
    meet_on(&pair, &pair.frame.plane(plane))
}

/// [`plane_cylinder_pair`] for a plane stated over the frame: `p₀ + p₁a + p₂b + p₃z = 0`.
pub(super) fn meet_on<N: Num>(pair: &Pair<N>, p: &[Q<N>; 4]) -> PairMeet {
    let frame = &pair.frame;
    // `c = E₁a² − r²`.
    let c = [-frame.r2.clone(), Q::zero(), frame.ee1.clone()];
    let across = !p[3].is_zero();
    let (g2, g1, g0) = if across {
        let [one, a, b, aa, ab, bb] = pair.on_plane(p).0;
        (bb, vec![b, ab], vec![one, a, aa])
    } else {
        (
            Q::zero(),
            vec![p[2].clone()],
            vec![p[0].clone(), p[1].clone()],
        )
    };
    // `h = E₂g₀ − g₂c`, and `R = h² + g₁²·c·E₂`.
    let h = poly_comb(&frame.ee2, &g0, &-g2, &c);
    let r = poly_comb(
        &Q::one(),
        &poly_mul(&h, &h),
        &frame.ee2,
        &poly_mul(&poly_mul(&g1, &g1), &c),
    );
    if r.iter().all(Q::is_zero) {
        return PairMeet::Curve;
    }
    let stated: Vec<NumDef> = r.iter().map(as_def).collect();
    let roots = NumDef::real_roots(&stated);

    // The points of the first cylinder on the conic, by their rulings, keyed by the chart order.
    let (zero, inv_ee2) = (as_def(&Q::<N>::zero()), as_def(&frame.ee2.recip()));
    let mut on_rim: Vec<((SeamClass, usize), Ruling)> = Vec::new();
    for (j, a) in roots.iter().enumerate() {
        // `b² = −c/E₂`: a root that makes it negative is off the cylinder.
        let Some(root) = at(&c, a).neg().mul(&inv_ee2).sqrt() else {
            continue;
        };
        if root.sign() == Orient::Zero {
            // `a` is not zero where `b` is: the point is on the circle.
            let Some(sector) = seam_class(Orient::Zero, a.sign()) else {
                continue;
            };
            on_rim.push(((sector, j), Ruling::new(a.clone(), zero.clone())));
            continue;
        }
        // The quotient is refused exactly where `g₁` is zero at this root, and there the conic
        // holds both points of the cylinder over `a`.
        match at(&h, a).neg().div(&at(&g1, a).mul(&as_def(&frame.ee2))) {
            Some(b) if b.sign() == Orient::Negative => {
                on_rim.push(((SeamClass::Lower, j), Ruling::new(a.clone(), b)));
            }
            // Descending in `a`.
            Some(b) => on_rim.push((
                (SeamClass::Upper, usize::MAX - j),
                Ruling::new(a.clone(), b),
            )),
            None => {
                let below = Ruling::new(a.clone(), root.neg());
                on_rim.push((
                    (SeamClass::Upper, usize::MAX - j),
                    Ruling::new(a.clone(), root),
                ));
                on_rim.push(((SeamClass::Lower, j), below));
            }
        }
    }
    on_rim.sort_by_key(|(key, ..)| *key);

    let mut points = Vec::new();
    if across {
        let inv = as_def(&-p[3].recip());
        for (_, at) in &on_rim {
            let z = as_def(&p[0])
                .add(&as_def(&p[1]).mul(at.a()))
                .add(&as_def(&p[2]).mul(at.b()))
                .mul(&inv);
            points.push(frame.point(at, &z));
        }
        return PairMeet::Points(points);
    }
    // The plane holds the whole ruling.
    for (_, at) in &on_rim {
        let Some(heights) = pair.heights(at) else {
            return PairMeet::Curve;
        };
        points.extend(heights.iter().map(|z| frame.point(at, z)));
    }
    PairMeet::Points(points)
}
